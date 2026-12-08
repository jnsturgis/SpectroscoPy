# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""
One spectrum: the numbers, what they mean, and what has been done to them.

A Spectrum is two arrays -- x and y -- together with enough about them that
nothing downstream has to guess. It knows what technique produced it, what its
axes are in, what the sample was, and every step of processing it has been
through.

    >>> import spectroscopy as spc
    >>> spectrum = spc.datasets.load('ethanol')
    >>> spectrum.technique
    'FTIR'
    >>> processed = spectrum.crop(1000, 1800).baseline_correct('rubberband')
    >>> [step.name for step in processed.history]
    ['crop', 'baseline_correct']

You get one either by reading a file -- spc.read("sample.dpt") works out the
format for itself -- or by building it from arrays you already have, with
Spectrum(x, y, technique='CD'). Setting the technique fills in sensible axis
labels and units, and a file that states its own units is always believed in
preference to those defaults.

Processing does not change the spectrum you started with. Cropping returns a
new spectrum, so operations chain and you can always go back to what you
loaded. You can assign to .x and .y directly if you must, but nothing then
records that you did, which is the reason to prefer the methods.

Units convert with .to(). Some of those conversions are not simple scalings:
nanometres to wavenumbers is a reciprocal, so the axis reverses and an evenly
spaced grid stops being evenly spaced; absorbance to transmittance is not a
unit change at all but a different quantity. Both are handled, which is the
point of asking for them by name.

Anything else you know about the sample goes in .metadata, an ordinary
dictionary. The handful of names the library itself looks for -- path length,
concentration, temperature and so on -- are agreed in the metadata module,
because a spectrum saved as .spy stores that dictionary as it stands, so those
names become part of the file.

.history is the reason to save as .spy rather than as a text file. It holds
every step, with the numbers each one used -- including the ones you chose by
eye, like the factor a water subtraction needed. A year later the figure can
still say how it was made.
"""

# pylint: disable=W0511, W0107
import copy
import operator
import os
import warnings
from typing import TYPE_CHECKING

import numpy as np
from scipy.interpolate import CubicSpline

import spectroscopy.messages
import spectroscopy.units as units
from spectroscopy.history import ProcessingStep, describe_operand
from spectroscopy.peaks import PeakTable
from spectroscopy.processing import common

# Annotation only: fit_peaks imports it lazily, which keeps the two modules
# acyclic (fitting imports lineshapes, and lineshapes imports nothing of ours).
if TYPE_CHECKING:
    from spectroscopy.fitting import FitResult

#: The one name this module exports. Everything below -- the lookup tables, the
#: label helper, the imports above -- is implementation. Without this list,
#: ``from .spectra import *`` in the package __init__ re-exported all of it,
#: including ``os``, ``copy``, ``np`` and ``CubicSpline``, which made
#: ``spectroscopy.np`` a public name the 1.0 freeze would have promised to keep.
#: See roadmap section 14.2.
__all__ = ['Spectrum']


#: Extension -> file type, and the set of known types. Both are now *derived*
#: from the format registry rather than maintained here. There used to be four
#: hand-kept tables (these two plus the match statements in reload() and
#: save()); they drifted apart, which is what defect D5 was. Registering a
#: reader is now the only step needed to teach Spectrum a new format.
#:
#: The registry is imported inside each function rather than at the top of this
#: module, and that placement is structural: ``io.registry`` imports Spectrum
#: and SpectrumCollection at *its* top, because reading a file means building
#: them. A module-level import here would close that loop and the package would
#: stop importing. Every use of the registry below is deferred for that reason.
def _file_exts():
    from spectroscopy.io import registry  # noqa: PLC0415
    return registry.known_extensions()


def _known_file_types():
    from spectroscopy.io import registry  # noqa: PLC0415
    return registry.known_types()
#: Rendering of each unit for a matplotlib axis label. An empty string means
#: dimensionless, so the label is just the quantity with no parentheses.
UNIT_LABELS = {
    'cm^-1':         r'cm$^{-1}$',
    'nm':            'nm',
    'um':            r'$\mu$m',
    'eV':            'eV',
    'absorbance':    '',
    'transmittance': '',
    'absorptance':   '',
    '%absorptance':  '%',
    '%T':            '%',
    'counts':        'counts',
    'a.u.':          'a.u.',
    'mdeg':          'mdeg',
    'deg':           'deg',
    'deg cm^2 dmol^-1': r'deg cm$^2$ dmol$^{-1}$',
    'delta epsilon': r'M$^{-1}$ cm$^{-1}$',
    '':              '',
}

#: Per-technique axis defaults. Quantity and unit are stored separately so the
#: unit is machine readable -- 'cm^-1' vs 'nm' is what makes a future .to("nm")
#: possible, and it is what stops nm/cm^-1 confusion silently producing a
#: plausible-looking wrong plot (roadmap section 2.2).
KNOWNSPECTYPES = {
    'FTIR':         {'x_quantity': 'Wavenumber',   'x_unit': 'cm^-1',
                     'y_quantity': 'Absorbance',   'y_unit': 'absorbance'},
    'ATR-FTIR':     {'x_quantity': 'Wavenumber',   'x_unit': 'cm^-1',
                     'y_quantity': 'Absorbance',   'y_unit': 'absorbance'},
    'UV-Vis':       {'x_quantity': 'Wavelength',   'x_unit': 'nm',
                     'y_quantity': 'Absorbance',   'y_unit': 'absorbance'},
    'Raman':        {'x_quantity': 'Raman shift',  'x_unit': 'cm^-1',
                     'y_quantity': 'Signal',       'y_unit': 'a.u.'},
    'Fluorescence': {'x_quantity': 'Wavelength',   'x_unit': 'nm',
                     'y_quantity': 'Fluorescence', 'y_unit': 'a.u.'},
    # Circular dichroism. The instrument reports millidegrees; mean residue
    # ellipticity and delta-epsilon are derived quantities needing the
    # sample's concentration, path length and residue count, so they are not
    # what a file arrives in. Not in REVERSED_AXIS_TECHNIQUES: CD is plotted
    # short-to-long wavelength like any other UV spectrum.
    'CD':           {'x_quantity': 'Wavelength',   'x_unit': 'nm',
                     'y_quantity': 'Ellipticity',  'y_unit': 'mdeg'},
}

#: Techniques whose x axis is conventionally plotted high-to-low.
REVERSED_AXIS_TECHNIQUES = ('FTIR', 'ATR-FTIR', 'Raman')

#: The quantity a unit implies, used to relabel an axis after conversion so a
#: wavelength axis taken to cm^-1 does not stay called 'Wavelength'.
QUANTITY_FOR_X_UNIT = {
    'nm': 'Wavelength', 'um': 'Wavelength',
    'cm^-1': 'Wavenumber', 'eV': 'Photon energy',
}
QUANTITY_FOR_Y_UNIT = {
    'absorbance': 'Absorbance',
    'transmittance': 'Transmittance',
    '%T': 'Transmittance',
    'absorptance': 'Absorptance',
    '%absorptance': 'Absorptance',
}


def _looks_like_data(args):
    """True when ``args`` is the ``Spectrum(x, y, ...)`` form.

    Exactly two positional arguments, both sized, neither a string, a path or
    a Spectrum. A Spectrum has ``__len__`` too, which is why it is excluded
    explicitly rather than by luck of branch ordering.
    """
    if len(args) != 2:
        return False
    return all(
        not isinstance(a, (str, bytes, os.PathLike, Spectrum))
        and hasattr(a, '__len__')
        for a in args
    )


def _matching_indices(have, wanted):
    """
    Where to find each wanted x among the ones measured, or None.

    Returns None as soon as any wanted position was not measured, because the
    point of asking is to find out whether anything needs estimating at all.
    """
    have = np.asarray(have, dtype=float)
    wanted = np.asarray(wanted, dtype=float)
    if not len(wanted) or not len(have):
        return None

    order = np.argsort(have)
    ordered = have[order]
    nearest = np.clip(np.searchsorted(ordered, wanted), 0, len(ordered) - 1)
    below = np.clip(nearest - 1, 0, len(ordered) - 1)
    pick = np.where(np.abs(ordered[nearest] - wanted)
                    <= np.abs(ordered[below] - wanted), nearest, below)
    scale = max(float(np.max(np.abs(have))), 1.0)
    if not np.all(np.abs(ordered[pick] - wanted) <= 1e-9 * scale):
        return None
    return order[pick]


def compose_label(quantity, unit):
    """Build an axis label from a quantity and a unit, e.g. 'Wavenumber (cm^-1)'."""
    rendered = UNIT_LABELS.get(unit, unit)
    return f"{quantity} ({rendered})" if rendered else str(quantity)

def _infer_file_type( name ):
    """Work out if possible from the file extension the possible file types."""
    from spectroscopy.io import registry  # noqa: PLC0415
    return registry.infer_file_type(name)



def _region_mask(x, region):
    low, high = region
    low, high = min(low, high), max(low, high)
    return (x >= low) & (x <= high)


def _sorted_xy(x, y):
    """x ascending, for interpolation and integration."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x, kind='stable')
    return x[order], y[order]


def _line(x, y, baseline):
    """The straight line through the spectrum at baseline=(low, high), or None."""
    if baseline is None:
        return None
    low, high = baseline
    y_low, y_high = np.interp([low, high], x, y)
    if low == high:
        raise ValueError("baseline needs two different x values")
    return lambda at: y_low + (np.asarray(at) - low) * (y_high - y_low) / (high - low)


def _fit_reference_factor(x, y, reference, region, baseline_order):
    """
    Least-squares scale factor for ``reference`` against ``y`` over
    ``region``, with an optional polynomial baseline fitted alongside.

    Returns (factor, details) where details records what was fitted, for the
    history.
    """
    if region is None:
        raise ValueError(
            "factor='fit' needs region=(low, high): a range where the sample "
            "has no bands of its own and the reference does")
    ranges = [region] if np.ndim(region) == 1 else list(region)
    mask = np.zeros(len(x), dtype=bool)
    for low, high in ranges:
        low, high = min(low, high), max(low, high)
        mask |= (x >= low) & (x <= high)

    order = -1 if baseline_order is None else int(baseline_order)
    columns = 1 + (order + 1)
    if mask.sum() < columns + 2:
        raise ValueError(
            f"region {region} holds {int(mask.sum())} points, too few to fit "
            f"a factor and a baseline of order {baseline_order}")

    xs = x[mask]
    centred = (xs - xs.mean()) / (np.ptp(xs) or 1.0)
    design = np.column_stack(
        [reference[mask]] + [centred ** k for k in range(order + 1)])
    target = y[mask]
    coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
    residual = target - design @ coefficients
    dof = max(len(target) - columns, 1)
    variance = float(residual @ residual) / dof
    try:
        covariance = variance * np.linalg.inv(design.T @ design)
        stderr = float(np.sqrt(covariance[0, 0]))
    except np.linalg.LinAlgError:
        stderr = float('nan')

    factor = float(coefficients[0])
    # A factor near zero is a legitimate answer (a nearly dry film); only one
    # clearly below zero says the region is wrong.
    if factor < -2 * stderr:
        warnings.warn(
            f"the fitted reference factor is {factor:.3g}: the reference does "
            f"not explain the sample in {region}. Check that the region holds "
            "a band of the reference and none of the sample.",
            RuntimeWarning, stacklevel=3)
    return factor, {
        "fitted": True,
        "factor_stderr": stderr,
        "region": [tuple(float(v) for v in r) for r in ranges],
        "baseline_order": baseline_order,
        "rms_residual": float(np.sqrt(np.mean(residual ** 2))),
    }


class Spectrum:
    """A class for spectra."""

    def __init__(self, *args, **kwargs):
        """Initialize a Spectrum object.

        Several forms, distinguished by what is passed:

        ``Spectrum()``
            An empty spectrum.

        ``Spectrum(x, y, **options)``
            **From data.** ``x`` and ``y`` are sequences of equal length --
            arrays, lists, anything ``numpy.asarray`` accepts. See below
            for the options.

        ``Spectrum(path)``
            Read a file, inferring the format from its extension. Prefer
            ``read``, which is explicit about doing I/O and takes the
            format as a named argument.

        ``Spectrum(path, name)``
            Read ``name`` from directory ``path``, inferring the format.

            .. warning::

               These two arguments are a **directory and a filename**, not a
               filename and a format. Until 0.1.1 this docstring claimed the
               latter, and ``Spectrum("ethanol.jdx", "jcamp")`` raised
               ``TypeError: Unknown filetype unknown`` as a result. Use
               ``Spectrum.read("ethanol.jdx", "jcamp")`` for that.

        ``Spectrum(path, name, file_type)``
            As above with the format given explicitly.

        ``Spectrum(other)``
            A deep copy of another spectrum.

        Parameters
        ----------
        x, y : array_like
            The axis and the intensities, of equal length. Data form only.
        technique : str, optional
            One of the known techniques (``"ATR-FTIR"``, ``"Raman"`` ...).
            Sets the conventional axis quantities and units for it.
        x_quantity, x_unit, y_quantity, y_unit : str, optional
            Set explicitly, and take precedence over ``technique``. Passing
            any of them marks the units authoritative, so a later
            ``set_type`` will not quietly relabel them.
        name : str, optional
            A label for the spectrum. Defaults to ``"unnamed"``.
        metadata : dict, optional
            Copied, not referenced.
        history : list of ProcessingStep, optional
            For rebuilding a spectrum whose provenance is already known -- a
            reader, or a round-trip through a file. Building from arrays does
            not itself record a step: creating data is not processing it.

        Raises
        ------
        ValueError
            If ``x`` and ``y`` differ in length, or either is not 1-D.
        TypeError
            If the arguments match none of the forms above.

        Examples
        --------
        >>> import numpy as np
        >>> x = np.linspace(900, 1800, 901)
        >>> s = Spectrum(x, np.exp(-((x - 1650) / 40) ** 2),
        ...              technique="ATR-FTIR", name="synthetic")
        >>> len(s)
        901
        """
        if kwargs and not _looks_like_data(args):
            raise TypeError(
                "keyword arguments are only accepted by the data form, "
                "Spectrum(x, y, ...); got "
                f"{', '.join(sorted(kwargs))}"
            )

        if len(args) == 0 :
            self._init_blank()

        elif _looks_like_data(args):
            self._init_blank()
            self._init_from_data(args[0], args[1], **kwargs)

        elif isinstance(args[0], Spectrum ) :
            # This is the copy method - initiate from another Spectrum()
            other = args[0]
            self.name        = str(other.name)
            self.fileinfo    = {'PATH':'','NAME':'','TYPE':'csv'}
            self._set_axes(other.x_quantity, other.x_unit,
                           other.y_quantity, other.y_unit)
            self._x_label_override = other._x_label_override
            self._y_label_override = other._y_label_override
            # _technique, not the property: the setter applies the
            # technique's default axes, which would overwrite the ones just
            # copied from `other` on the line above.
            self._technique  = other._technique
            self.units_from_file = other.units_from_file
            self.history     = list(other.history)
            self.x      = np.copy(other.x)
            self.y      = np.copy(other.y)
            # deepcopy, not a bare assignment: this constructor is what every
            # arithmetic operator uses to build its result, so sharing the dict
            # meant `avg = (a+b)/2; avg.metadata['sample'] = "avg"` silently
            # renamed a as well (defect D2). Deep rather than shallow because
            # values can be containers -- e.g. metadata['file_header'] from the
            # .dpt reader -- and because this branch is documented above as
            # "a deepcopy of the original".
            self.metadata    = copy.deepcopy(other.metadata)

        elif isinstance(args[0], (str, os.PathLike)) :
            # This is the open method - initialize from a file
            # First parse the args to get filetype and full filename
            # Len 1: filename - infer type from 1
            # Len 2: path, filename - infer type  from 2
            # Len 3: path, filename, type
            args = tuple(os.fspath(a) if isinstance(a, os.PathLike) else a
                         for a in args)

            self._init_blank()
            self.name        = args[0]

            if len(args) == 3:
                self.fileinfo['PATH'] = args[0]
                self.fileinfo['NAME'] = args[1]
                self.fileinfo['TYPE'] = args[2]
                self.name             = args[1]
            elif len(args) == 2:
                self.fileinfo['PATH'] = args[0]
                self.fileinfo['NAME'] = args[1]
                self.fileinfo['TYPE'] = _infer_file_type(args[0]+args[1])
                self.name             = args[1]
            elif len(args) == 1:
                self.fileinfo['NAME'] = args[0]
                self.fileinfo['TYPE'] = _infer_file_type(args[0])

            # Now read the file according to type, asking the registry each
            # time rather than a table captured at import. A format registered
            # afterwards -- which is the whole point of register_reader being a
            # decorator anyone can use -- would otherwise be inferred correctly
            # and then rejected here. Two module-level snapshots, FILE_EXTS and
            # KNOWNFILETYPES, used to sit at the top of this module and had
            # exactly that fault; they were removed with the import cycle.
            if self.fileinfo['TYPE'] in _known_file_types():
                self.reload()
            else:
                raise TypeError(
                    f"Unknown filetype {self.fileinfo['TYPE']!r} for "
                    f"{self.fileinfo['NAME']}; known types are "
                    f"{', '.join(_known_file_types())}"
                )
        else :
            raise TypeError("Unknown spectrum initializer")
        # TODO Should finish by checking that we have a well formed Spectrum()
        pass

##=============================================================================
#
#   Some Magic Dunder methods
#
#   Not comparison operations (does not make sense)
#   Not floordiv, mod or power operators
#
#   TODO add an iterator method for point in spectrum.
#
##=============================================================================

    def _init_blank(self) -> None:
        """The default state every constructor form starts from."""
        self.name        = 'unnamed'
        self.fileinfo    = {'PATH':'','NAME':'','TYPE':'csv'}
        self._set_axes('Wavelength', 'nm', 'Absorbance', 'absorbance')
        self._technique  = None
        self.history     = []
        self.x      = np.empty(1)
        self.y      = np.empty(1)
        self.metadata    = {}

    def _init_from_data(self, x, y, *, technique=None,
                        x_quantity=None, x_unit=None,
                        y_quantity=None, y_unit=None,
                        name=None, metadata=None, history=None) -> None:
        """Populate from arrays. See ``__init__`` for the arguments."""
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        if x.ndim != 1 or y.ndim != 1:
            raise ValueError(
                f"x and y must be one-dimensional; got {x.ndim}-D and {y.ndim}-D. "
                "A collection of spectra is a SpectrumCollection."
            )
        if len(x) != len(y):
            raise ValueError(
                f"x and y must be the same length; got {len(x)} and {len(y)}"
            )
        self.x, self.y = x, y

        if technique is not None:
            self.set_type(technique)

        # Explicit axis arguments win over the technique's conventions, and
        # mark the units authoritative -- otherwise a later set_type() would
        # treat them as defaults and quietly relabel the axis.
        axes = (x_quantity, x_unit, y_quantity, y_unit)
        if any(a is not None for a in axes):
            self._set_axes(
                x_quantity if x_quantity is not None else self.x_quantity,
                x_unit if x_unit is not None else self.x_unit,
                y_quantity if y_quantity is not None else self.y_quantity,
                y_unit if y_unit is not None else self.y_unit,
            )
            self.units_from_file = True

        if name is not None:
            self.name = name
        if metadata is not None:
            self.metadata = copy.deepcopy(dict(metadata))
            # set_type() records the technique here too; keep them consistent.
            if technique is not None:
                self.metadata['spec_type'] = technique
        if history is not None:
            self.history = list(history)

    @classmethod
    def read(cls, path, file_type=None) -> "Spectrum":
        """Read a spectrum from a file.

        The explicit form of ``Spectrum(path)``: it says that it does I/O, and
        it takes the format as a named argument rather than as the third of
        three positional strings.

        Parameters
        ----------
        path : str or path-like
            The file to read.
        file_type : str, optional
            One of the registered formats (``"dpt"``, ``"jcamp"``, ``"csv"``,
            ``"spy"`` ...). Inferred from the extension when omitted.

        Returns
        -------
        Spectrum

        Examples
        --------
        >>> from spectroscopy import datasets
        >>> s = Spectrum.read(datasets.path('ethanol'))
        >>> len(s) > 0
        True

        See Also
        --------
        SpectrumCollection.from_files : many files at once.
        """
        path = os.fspath(path)
        if file_type is None:
            return cls(path)
        directory, filename = os.path.split(path)
        return cls(directory, filename, file_type)

    def __str__(self) -> str:       # Users string version of object
        return f"Spectrum :{self.name} {self.y_label} vs {self.x_label}"

    def __repr__(self) -> str:      # Developper string version of object
        span = f"{self.x[0]:g}-{self.x[-1]:g}" if len(self.x) else "empty"
        technique = f" {self.technique}" if self.technique else ""
        steps = f", {len(self.history)} steps" if self.history else ""
        return (f"<Spectrum {self.name!r}{technique}: {len(self)} points, "
                f"{span} {self.x_unit}{steps}>")

    def __len__(self) -> int:       # Length of object
        return len(self.x)

##=============================================================================
#
#   Axes: quantity + unit are the stored truth, labels are derived.
#
#   A label may still be set directly -- the csv reader does exactly that with
#   whatever text the file's header row contained -- in which case the override
#   wins until set_type() replaces it.
#
##=============================================================================

    def _set_axes(self, x_quantity, x_unit, y_quantity, y_unit) -> None:
        """Set both axes' quantity and unit, clearing any label overrides."""
        self.x_quantity = x_quantity
        self.x_unit = x_unit
        self.y_quantity = y_quantity
        self.y_unit = y_unit
        self._x_label_override = None
        self._y_label_override = None
        #: True once a reader has established units from the file's own
        #: metadata, which set_type() then leaves alone.
        self.units_from_file = False

    @property
    def x_label(self) -> str:
        """Display label for the x axis."""
        if self._x_label_override is not None:
            return self._x_label_override
        return compose_label(self.x_quantity, self.x_unit)

    @x_label.setter
    def x_label(self, value) -> None:
        self._x_label_override = value

    @property
    def y_label(self) -> str:
        """Display label for the y axis."""
        if self._y_label_override is not None:
            return self._y_label_override
        return compose_label(self.y_quantity, self.y_unit)

    @y_label.setter
    def y_label(self, value) -> None:
        self._y_label_override = value

    @property
    def path(self):
        """Where this spectrum was read from, or None if built in memory."""
        name = self.fileinfo.get('NAME')
        if not name:
            return None
        return os.path.join(self.fileinfo.get('PATH', ''), name)

    @property
    def reversed_x(self) -> bool:
        """Whether this technique is conventionally plotted high-to-low."""
        return self.technique in REVERSED_AXIS_TECHNIQUES

    @property
    def technique(self):
        """
        What produced this spectrum: 'ATR-FTIR', 'UV-Vis', 'CD' and so on.

        Setting it does more than record the name -- the axis quantities and
        units follow, so an infrared spectrum stops being labelled in
        nanometres. That is why assigning to it is safe and why there is no
        separate string to keep in step.

        Use set_type when you want to force the units as well; this is the
        short form for the ordinary case.
        """
        return self._technique

    @technique.setter
    def technique(self, value):
        if value is None:
            self._technique = None
            self.metadata.pop('spec_type', None)
            return
        self.set_type(value)

##=============================================================================
#
#   Provenance. Every operation that returns a new Spectrum records what it
#   did and with which parameters, so a chain built interactively can later be
#   turned back into a runnable Pipeline (roadmap section 2.3).
#
##=============================================================================

    def _derive(self, y=None, x=None, step=None, name=None) -> "Spectrum":
        """
        Build a new Spectrum from this one, optionally with new data, and
        append ``step`` to its history. The single funnel for every non-mutating
        operation, so nothing can quietly skip the history.
        """
        result = Spectrum(self)
        if x is not None:
            result.x = np.asarray(x)
        if y is not None:
            result.y = np.asarray(y)
        if name is not None:
            result.name = name
        if step is not None:
            result.history = list(result.history) + [step]
        return result

    def with_y(self, y, step, **parameters) -> "Spectrum":
        """
        A copy of this spectrum with new y values, and ``step`` recorded in
        its history.

        For operations the library does not provide, so they still leave a
        trace: ``s.with_y(np.clip(s.y, 0, None), 'clip_negative')``, or
        subtracting a baseline computed elsewhere. ``parameters`` are stored
        with the step.
        """
        y = np.asarray(y)
        if y.shape != self.y.shape:
            raise ValueError(
                f"with_y needs {self.y.shape[0]} values, one per x point; got "
                f"shape {y.shape}"
            )
        return self._derive(y=y, step=ProcessingStep(str(step), parameters))

    def _arithmetic(self, other, operation, symbol, reflected=False):
        """Shared body for the arithmetic dunders, including history."""
        if isinstance(other, Spectrum):
            if len(other) != len(self):
                raise ValueError(
                    f"cannot combine spectra of different lengths "
                    f"({len(self)} and {len(other)}); resample one onto the "
                    f"other's axis first, e.g. b = b.resample(a.x)"
                )
            # Equal length is not the same as equal axis. Warn rather than
            # raise: spectra from one instrument routinely differ in the last
            # decimal, and refusing those would break real workflows. The
            # tolerance is loose enough for float noise, tight enough to catch
            # genuinely different axes (defect D3).
            if len(self) and not np.allclose(self.x, other.x, rtol=1e-6, atol=0.0):
                worst = np.max(np.abs(self.x - other.x))
                warnings.warn(
                    f"combining spectra sampled at different x positions "
                    f"(largest difference {worst:g} {self.x_unit}); the result "
                    f"keeps this spectrum's axis. Resample first to be sure: "
                    f"other.resample(self.x)",
                    RuntimeWarning, stacklevel=3,
                )
            operand_y = other.y
        elif isinstance(other, (int, float)):
            operand_y = other
        else:
            raise TypeError(spectroscopy.messages.SPEC_MATH_ERR)

        y = operation(operand_y, self.y) if reflected else operation(self.y, operand_y)
        step = ProcessingStep(symbol, {"operand": describe_operand(other),
                                       "reflected": reflected})
        return self._derive(y=y, step=step)

    def __add__(self, other):
        return self._arithmetic(other, operator.add, "add")

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other ):
        return self._arithmetic(other, operator.sub, "subtract")

    def __rsub__(self, other ):
        return self._arithmetic(other, operator.sub, "subtract", reflected=True)

    def __neg__(self):
        return 0.0 - self

    def __pos__(self):
        return self + 0.0

    def __mul__(self, other):
        return self._arithmetic(other, operator.mul, "multiply")

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        return self._arithmetic(other, operator.truediv, "divide")

    def __rtruediv__(self, other):
        return self._arithmetic(other, operator.truediv, "divide", reflected=True)

##=============================================================================
#
#   Some samples that manipulate the data.
#
##=============================================================================
    def subtract_reference(self, other, factor=1.0, *, region=None,
                           baseline_order=1) -> "Spectrum":
        """
        Subtract a scaled reference spectrum, returning a new Spectrum.

        The scale factor is the point of this method. Across the notebooks the
        reference subtraction is always written ``sample - 0.995 * buffer``,
        with the multiplier tuned by eye per sample and kept in a bare list
        positionally aligned to a file list. Passing it here means it lands in
        ``.history`` as a recorded parameter instead.

        Parameters
        ----------
        other : Spectrum
            The reference (buffer, water, water vapour, PEG ...).
        factor : float or ``'fit'``
            Scaling applied to ``other`` before subtraction. ``'fit'`` finds
            it by least squares over ``region``: the factor that makes the
            sample and the scaled reference agree where only the reference
            contributes. The fitted value, its standard error and the region
            are recorded in the history.
        region : (low, high) or list of (low, high), required with ``'fit'``
            Where to fit: a stretch where the sample itself has no bands but
            the reference does, e.g. the water combination band at
            1900-2400 cm-1 for an ATR spectrum of a protein in water.
            Several ranges may be given. Bounds are order-insensitive.
        baseline_order : int or None, default 1
            With ``'fit'``, a polynomial of this order is fitted alongside the
            factor, so a small offset or slope between the two spectra does
            not bias it. ``None`` fits the factor alone. The polynomial is
            only used for fitting; it is not subtracted.

        Returns
        -------
        Spectrum
            A new spectrum; the original is untouched.

        Examples
        --------
        >>> dry = film.subtract_reference(water, factor='fit',    # doctest: +SKIP
        ...                               region=(1900, 2400))
        >>> dry.history[-1].params['factor']                     # doctest: +SKIP
        0.734
        """
        if not isinstance(other, Spectrum):
            raise TypeError(spectroscopy.messages.SPEC_MATH_ERR)
        if len(other) != len(self):
            raise ValueError(
                f"reference has {len(other)} points but the spectrum has "
                f"{len(self)}; resample it first, e.g. ref.resample(spec.x)"
            )

        details = {}
        if isinstance(factor, str):
            if factor != 'fit':
                raise ValueError(
                    f"factor must be a number or 'fit', got {factor!r}")
            factor, details = _fit_reference_factor(
                self.x, self.y, other.y, region, baseline_order)
        elif region is not None:
            raise ValueError("region is only used with factor='fit'")

        result = self._derive(
            y=self.y - factor * other.y,
            step=ProcessingStep("subtract_reference", {
                "reference": describe_operand(other),
                "factor": float(factor),
                **details,
            }),
        )

        own = self.metadata.get('reference')
        theirs = other.metadata.get('reference')
        their_sample = other.metadata.get('sample')
        if own == theirs:
            # Same reference on both sides: it cancels, and what is left is
            # this sample relative to the other one.
            result.metadata['reference'] = their_sample
        elif own is None:
            result.metadata['reference'] = their_sample
        else:
            result.metadata['reference'] = f"{their_sample} + {own} - {theirs}"
        return result

    def level(self, region) -> "Spectrum":
        """
        Shift the spectrum so its mean over ``region`` is zero.

        For a region with no bands -- 3800-4000 cm-1 on an ATR spectrum --
        this removes the small offset that drifts between scans. That offset
        is often slightly negative, which is enough for NMF to refuse the
        data. Unlike a baseline correction it changes nothing but the offset.

        Parameters
        ----------
        region : (low, high)
            Bounds are order-insensitive.
        """
        mask = _region_mask(self.x, region)
        if not mask.any():
            raise ValueError(
                f"level region {region} selects no points; the spectrum spans "
                f"{self.x.min():g} to {self.x.max():g} {self.x_unit}")
        offset = float(np.mean(self.y[mask]))
        return self._derive(
            y=self.y - offset,
            step=ProcessingStep("level", {"region": [float(v) for v in region],
                                          "offset": offset}))

    # -- band metrics --------------------------------------------------------

    def band_height(self, centre, baseline=None, *, search=None) -> float:
        """
        The height of a band at ``centre``.

        Parameters
        ----------
        centre : float
            Where to read the band, in x units.
        baseline : (low, high), optional
            Subtract a straight line drawn between the spectrum's values at
            ``low`` and ``high``, evaluated at the band. Without it the raw y
            value is returned.
        search : float, optional
            Take the largest value within +/- ``search`` of ``centre``
            instead of the value at ``centre``, for a band that moves a
            little between spectra.
        """
        x, y = _sorted_xy(self.x, self.y)
        position = float(centre)
        if search is not None:
            window = (x >= centre - search) & (x <= centre + search)
            if not window.any():
                raise ValueError(f"no points within {search} of {centre}")
            line = _line(x, y, baseline)
            corrected = y[window] - (line(x[window]) if line else 0.0)
            best = int(np.argmax(corrected))
            return float(corrected[best])
        value = float(np.interp(position, x, y))
        line = _line(x, y, baseline)
        return value - (float(line(position)) if line else 0.0)

    def band_area(self, low, high, baseline='linear') -> float:
        """
        The integrated area of a band between ``low`` and ``high``.

        Parameters
        ----------
        low, high : float
            Integration limits, order-insensitive.
        baseline : ``'linear'`` or None
            ``'linear'`` (the default) subtracts the straight line joining the
            spectrum's values at the two limits, which is the usual band-area
            convention. None integrates the raw values.

        The area is in y-unit x x-unit, and positive for a band that points up
        whichever way round the x axis runs.
        """
        low, high = min(low, high), max(low, high)
        x, y = _sorted_xy(self.x, self.y)
        inside = (x > low) & (x < high)
        xs = np.concatenate([[low], x[inside], [high]])
        ys = np.interp(xs, x, y)
        if baseline == 'linear':
            ys = ys - np.interp(xs, [low, high], [ys[0], ys[-1]])
        elif baseline is not None:
            raise ValueError(f"baseline must be 'linear' or None, got {baseline!r}")
        return float(np.sum(np.diff(xs) * (ys[1:] + ys[:-1]) / 2.0))

    def similarity(self, other, region=None, *, method='correlation',
                   derivative=0, window_length=11) -> float:
        """
        A number for "are these two spectra the same shape?".

        Parameters
        ----------
        other : Spectrum
            Interpolated onto this spectrum's x values if they differ.
        region : (low, high), optional
            Compare only this range.
        method : ``'correlation'`` or ``'overlap'``
            ``'correlation'`` is Pearson's r: insensitive to scale and offset,
            1 for identical shapes. ``'overlap'`` is the normalised dot
            product (cosine similarity): insensitive to scale but not offset.
        derivative : 0 or 2
            Compare second derivatives instead, which removes baselines and
            sharpens overlapping bands -- the usual way to compare a component
            alone with the same component in a mixture.
        window_length : int
            Savitzky-Golay window for the derivative, in points.
        """
        if not isinstance(other, Spectrum):
            raise TypeError("similarity compares two Spectrum objects")
        x = np.asarray(self.x, dtype=float)
        a = np.asarray(self.y, dtype=float)
        if len(other) == len(self) and np.allclose(other.x, x):
            b = np.asarray(other.y, dtype=float)
        else:
            ox, oy = _sorted_xy(other.x, other.y)
            b = np.interp(x, ox, oy, left=np.nan, right=np.nan)
        if derivative:
            if derivative != 2:
                raise ValueError("derivative must be 0 or 2")
            a = common.derivative(a, order=2, window_length=window_length)
            b = common.derivative(b, order=2, window_length=window_length)
        mask = np.isfinite(a) & np.isfinite(b)
        if region is not None:
            mask &= _region_mask(x, region)
        if mask.sum() < 3:
            raise ValueError("fewer than 3 points in common to compare")
        a, b = a[mask], b[mask]
        if method == 'correlation':
            a, b = a - a.mean(), b - b.mean()
        elif method != 'overlap':
            raise ValueError(
                f"method must be 'correlation' or 'overlap', got {method!r}")
        norm = float(np.sqrt(np.sum(a * a) * np.sum(b * b)))
        return float(np.sum(a * b) / norm) if norm else float('nan')

##=============================================================================
#
#   Processing. Each of these returns a NEW Spectrum and records a step.
#
##=============================================================================

    def to_mean_residue_ellipticity(self, concentration=None,
                                    path_length=None, residues=None,
                                    ) -> "Spectrum":
        """
        Convert an ellipticity spectrum from millidegrees to **mean residue
        ellipticity**, ``deg cm^2 dmol^-1``.

        This is the conversion ``spectroscopy.units`` cannot express, and
        the reason it is a named method rather than a spelling of ``to``:
        every other y conversion is a function of ``y`` alone, and this one
        needs three facts about the sample that no spectrum carries in its
        numbers::

            [theta] = theta_obs / (10 * l * C * n)

        with ``theta_obs`` in millidegrees, ``l`` the path length in cm, ``C``
        the molar concentration and ``n`` the number of residues **per chain
        of the construct you measured** -- including any tag or expression
        scar, because the spectrophotometer sees those residues too.

        Parameters
        ----------
        concentration : float
            Molar concentration of chains. Taken from
            ``metadata['concentration']`` when omitted.
        path_length : float
            Cell path length in **cm**. Far-UV CD is usually run in 1 mm or
            0.5 mm cells, so this is the number most often mis-entered by a
            factor of ten. From ``metadata['path_length']`` when omitted.
        residues : int
            Residues per chain. From ``metadata['n_residues']`` when omitted.

        Raises
        ------
        ValueError
            If any of the three is missing. **They are not defaulted**, and
            that is the whole point: a path length silently assumed to be
            1 cm turns a correct spectrum into one ten or twenty times too
            small, and the result looks entirely reasonable -- it is simply a
            different protein's worth of helix.

        Notes
        -----
        A worked example, so the factors can be checked rather than trusted.
        AqpZ measured at 20 uM in a 0.5 mm cell, 243 residues including a
        12-residue N-terminal extension, reading -65.2 mdeg at 222 nm::

            [theta]222 = -65.2 / (10 * 0.05 * 20e-6 * 243) = -26 800

        against -39 082 for a fully helical chain of that length, so 69%
        helix -- where the crystal structure, diluted by the same extension,
        gives 73%.
        """
        from spectroscopy.history import ProcessingStep  # noqa: PLC0415

        settings = {
            'concentration': concentration if concentration is not None
                             else self.metadata.get('concentration'),
            'path_length': path_length if path_length is not None
                           else self.metadata.get('path_length'),
            'n_residues': residues if residues is not None
                          else self.metadata.get('n_residues'),
        }
        missing = [name for name, value in settings.items() if value is None]
        if missing:
            raise ValueError(
                f"mean residue ellipticity needs {', '.join(missing)}, which "
                f"is not in the metadata and was not given. These are not "
                f"defaulted on purpose: a wrong path length or residue count "
                f"scales the answer and leaves a spectrum that still looks "
                f"like a protein. Pass them, or set them in metadata."
            )
        for name, value in settings.items():
            if float(value) <= 0:
                raise ValueError(f"{name} must be positive, got {value!r}")

        divisor = (10.0 * float(settings['path_length'])
                   * float(settings['concentration'])
                   * float(settings['n_residues']))
        result = self._derive(
            y=np.asarray(self.y, dtype=float) / divisor,
            step=ProcessingStep('to_mean_residue_ellipticity', dict(settings)))
        result.y_quantity = 'Mean residue ellipticity'
        result.y_unit = 'deg cm^2 dmol^-1'
        return result

    def to(self, x_unit=None, y_unit=None) -> "Spectrum":
        """
        Convert to different axis units, returning a new Spectrum.

        ``spectrum.to("nm")`` and ``spectrum.to(y_unit="%T")`` are the two
        everyday forms; both axes can be converted at once.

        A reciprocal x conversion (nm to cm^-1, or either to eV) reverses the
        ordering of the axis, so the points are re-sorted ascending and y is
        reordered with them -- otherwise every later interpolation, hull and
        crop would be working on a descending axis.

        The quantity name is updated along with the unit where the pairing is
        unambiguous, so a wavelength axis converted to cm^-1 is relabelled
        'Wavenumber' rather than staying 'Wavelength (cm^-1)'.
        """
        if x_unit is None and y_unit is None:
            raise ValueError("to() needs an x_unit, a y_unit, or both")

        result = Spectrum(self)
        step_params = {}

        if x_unit is not None and x_unit != self.x_unit:
            converted, flipped = units.convert_x(self.x, self.x_unit, x_unit)
            result.x = converted
            result.y = np.copy(self.y)
            if flipped:
                order = np.argsort(converted)
                result.x = converted[order]
                result.y = result.y[order]
            result.x_unit = x_unit
            result.x_quantity = QUANTITY_FOR_X_UNIT.get(x_unit, self.x_quantity)
            result._x_label_override = None
            step_params.update({"x_unit": x_unit, "from_x_unit": self.x_unit})

        if y_unit is not None and y_unit != self.y_unit:
            result.y = units.convert_y(result.y, self.y_unit, y_unit)
            result.y_unit = y_unit
            result.y_quantity = QUANTITY_FOR_Y_UNIT.get(y_unit, self.y_quantity)
            result._y_label_override = None
            step_params.update({"y_unit": y_unit, "from_y_unit": self.y_unit})

        if not step_params:
            return result            # already in the requested units
        result.history = list(result.history) + [ProcessingStep("to", step_params)]
        return result

    def crop(self, x_min=None, x_max=None) -> "Spectrum":
        """
        Restrict the spectrum to an x range, returning a new Spectrum.

        Bounds are order-insensitive, so ``crop(1800, 900)`` and
        ``crop(900, 1800)`` agree -- FTIR ranges get quoted both ways.

        This replaces the four-line boolean-mask idiom that appears in 19
        notebooks, and unlike that idiom it cannot leave x and y out of step.
        """
        low = -np.inf if x_min is None else min(x_min, x_max if x_max is not None else x_min)
        high = np.inf if x_max is None else max(x_max, x_min if x_min is not None else x_max)
        if x_min is not None and x_max is not None:
            low, high = min(x_min, x_max), max(x_min, x_max)

        mask = (self.x >= low) & (self.x <= high)
        if not mask.any():
            raise ValueError(
                f"crop({x_min}, {x_max}) selects no points; the spectrum spans "
                f"{self.x.min():g} to {self.x.max():g} {self.x_unit}"
            )
        return self._derive(
            x=self.x[mask], y=self.y[mask],
            step=ProcessingStep("crop", {"x_min": x_min, "x_max": x_max}),
        )

    def clip(self, region) -> "Spectrum":
        """
        Deprecated alias for ``crop`` taking a boolean mask. To be removed.

        The old version mutated in place and returned None, which made it
        impossible to record in history; it is now non-mutating like everything
        else. Prefer ``crop(x_min, x_max)``.

        It does **not** do what ``numpy.clip`` does (bound the y values). For
        that, use ``s.with_y(np.clip(s.y, low, high), 'clip')``.
        """
        warnings.warn("Spectrum.clip() is deprecated: it selects x points (use "
                      "crop(x_min, x_max)); it does not bound y values like "
                      "numpy.clip (use with_y(np.clip(s.y, lo, hi), 'clip')).",
                      DeprecationWarning, stacklevel=2)
        mask = np.asarray(region, dtype=bool)
        return self._derive(
            x=self.x[mask], y=self.y[mask],
            step=ProcessingStep("clip", {"n_selected": int(mask.sum())}),
        )

    def smooth(self, method='savgol', parameters=None, *,
               window_length=15, polyorder=3) -> "Spectrum":
        """
        Return a smoothed copy.

        Parameters
        ----------
        method : str
            ``'savgol'`` (aliases ``'SG'``, ``'savitzky-golay'``) or
            ``'moving_average'``.
        parameters : sequence, optional
            Legacy positional form, ``[polyorder, window_length]``. Note the
            order is the reverse of scipy's; it is accepted for the existing
            notebooks and normalised into keywords before being recorded.
        """
        if parameters is not None:
            polyorder, window_length = parameters[0], parameters[1]

        y = common.smooth(self.y, method=method,
                          window_length=window_length, polyorder=polyorder)
        canonical = 'savgol' if str(method).lower() in (
            'savgol', 'sg', 'savitzky-golay', 'savitsky-golay') else str(method).lower()
        return self._derive(
            y=y, name=f"{self.name} smooth",
            step=ProcessingStep("smooth", {
                "method": canonical,
                "window_length": int(window_length),
                "polyorder": int(polyorder),
            }),
        )

    def derivative(self, order=2, *, window_length=11, polyorder=3) -> "Spectrum":
        """Savitzky-Golay derivative, as a new Spectrum."""
        y = common.derivative(self.y, order=order,
                              window_length=window_length, polyorder=polyorder)
        return self._derive(
            y=y, name=f"{self.name} d{order}",
            step=ProcessingStep("derivative", {
                "order": int(order),
                "window_length": int(window_length),
                "polyorder": int(polyorder),
            }),
        )

    def normalize(self, method='max', window=None) -> "Spectrum":
        """
        Rescale, returning a new Spectrum.

        ``method`` is one of ``max``, ``area``, ``minmax``, ``vector``, ``snv``.
        ``window`` is an optional ``(low, high)`` x range over which the scaling
        factor is computed -- e.g. ``normalize('max', (1050, 1080))`` for the
        glycan band.
        """
        y = common.normalize(self.x, self.y, method=method, window=window)
        return self._derive(
            y=y,
            step=ProcessingStep("normalize", {
                "method": str(method).lower(),
                "window": list(window) if window is not None else None,
            }),
        )

    def baseline(self, method='rubberband', parameters=None, *,
                 return_points=False, **kwargs) -> "Spectrum":
        """
        Construct a baseline as a new Spectrum -- it is *not* subtracted.

        Kept in this form deliberately: it is useful to
        plot a baseline next to the data, and ``spectrum - spectrum.baseline()``
        reads well. Use ``baseline_correct`` when you want the corrected
        spectrum and a history entry describing the correction.

        Methods
        -------
        ``rubberband`` (aliases ``RB``, ``hull``)
            Convex-hull lower envelope. With ``return_points=True`` you also get
            the anchor points back, which can be adjusted and handed to the
            polynomial method as guide points.
        ``poly`` (alias ``POLY``)
            Give ``points=[...]`` to fit a polynomial of ``degree`` through the
            spectrum's values at those guide positions -- the everyday form --
            or ``coefficients=[...]`` to evaluate a polynomial you already know.
            The legacy positional ``baseline('POLY', [a, b, c])`` still means
            coefficients.
        ``als`` (alias ``asls``)
            Asymmetric least squares; ``lam`` sets smoothness, ``p`` asymmetry.
        """
        canonical = common.BASELINE_ALIASES.get(str(method).lower())
        if canonical is None:
            raise ValueError(
                f"Unknown baseline method {method!r}; "
                f"try 'rubberband', 'poly' or 'als'."
            )
        if parameters is not None and canonical == 'poly':
            kwargs.setdefault('coefficients', parameters)

        # Which hull arc is the baseline depends on which way the bands point:
        # absorbance rises from a baseline near zero, transmittance dips from
        # one near 100%. Taking the lower hull of a transmittance spectrum
        # traces the tips of the absorption bands, which is meaningless.
        if canonical == 'rubberband':
            kwargs.setdefault('side', common.baseline_side_for(self.y_unit))

        anchors = None
        if canonical == 'rubberband':
            if return_points:
                base, anchor_x, anchor_y = common.rubberband_baseline(
                    self.x, self.y, return_points=True, side=kwargs['side'])
                anchors = (anchor_x, anchor_y)
            else:
                base = common.rubberband_baseline(self.x, self.y,
                                                  side=kwargs['side'])
        else:
            base = common.baseline(self.x, self.y, method=canonical, **kwargs)

        recorded = {"method": canonical}
        recorded.update({k: (list(v) if isinstance(v, (list, tuple, np.ndarray)) else v)
                         for k, v in kwargs.items()})
        result = self._derive(
            y=base, name=f"{self.name} baseline",
            step=ProcessingStep("baseline", recorded),
        )
        return (result, *anchors) if anchors is not None else result

    def baseline_correct(self, method='rubberband', parameters=None,
                         mode=None, **kwargs) -> "Spectrum":
        """
        Remove a baseline, returning the corrected spectrum.

        Same arguments as ``baseline``. This is the form that records the
        *correction* in history -- doing ``s - s.baseline()`` by hand records
        only an anonymous subtraction, which would not replay.

        Parameters
        ----------
        mode : {'subtract', 'divide'}, optional
            How to remove it. Absorbance is additive, so the baseline is
            subtracted; transmittance is multiplicative, so it is divided out
            and the result is a corrected transmittance still referenced to 1.
            Chosen from the y unit when not given.
        """
        base = self.baseline(method, parameters, **kwargs)
        canonical = common.BASELINE_ALIASES.get(str(method).lower(), method)

        if mode is None:
            mode = ('divide'
                    if common.baseline_side_for(self.y_unit) == 'upper'
                    else 'subtract')
        if mode == 'divide':
            with np.errstate(divide='ignore', invalid='ignore'):
                corrected = np.where(base.y != 0, self.y / base.y, np.nan)
        elif mode == 'subtract':
            corrected = self.y - base.y
        else:
            raise ValueError(
                f"mode must be 'subtract' or 'divide', not {mode!r}")

        # A subtractive baseline is supposed to sit *under* the data. If the
        # result is negative over much of the range, it did not -- almost
        # always because the guide points were not in baseline regions, or a
        # too-flexible polynomial bowed above the data between them. Saying so
        # beats letting someone carry a systematically depressed spectrum into
        # an integration.
        if mode == 'subtract' and len(corrected):
            span = float(np.nanmax(corrected) - np.nanmin(corrected))
            if span > 0:
                below = float(np.mean(corrected < -0.01 * span))
                if below > 0.25:
                    warnings.warn(
                        f"the baseline sits above the data over "
                        f"{100 * below:.0f}% of the range, so the corrected "
                        f"spectrum is mostly negative. Check that the guide "
                        f"points are in genuinely flat regions, or lower the "
                        f"polynomial degree.",
                        RuntimeWarning, stacklevel=2)

        recorded = {"method": canonical, "mode": mode}
        recorded.update({k: (list(v) if isinstance(v, (list, tuple, np.ndarray)) else v)
                         for k, v in kwargs.items()})
        if parameters is not None and canonical == 'poly':
            recorded.setdefault('coefficients', list(parameters))
        return self._derive(
            y=corrected,
            step=ProcessingStep("baseline_correct", recorded),
        )

    def find_peaks(self, method='second_derivative', *, troughs=None,
                   relative=False, **kwargs) -> PeakTable:
        """
        Detect peaks and return a ``PeakTable``.

        By default this works on the inverted second derivative, which is what
        every peak-picking cell in the notebooks does, so that shoulders on a
        broad band are found as well as maxima. Extra keywords (``height``,
        ``distance``, ``prominence``, ``width``) go to scipy's find_peaks.

        **The search direction follows the y unit.** Bands in transmittance,
        ``%T`` and reflectance are minima, so those spectra are searched
        downward without being asked; absorbance-like units are searched
        upward. Signed units -- dichroism, anisotropy -- are searched **both
        ways**, because for those a band pointing down is not a failure to
        point up. Pass ``troughs=`` to override, including ``troughs='both'``,
        which is what a difference spectrum wants: there bands go both ways
        and the unit still just says ``absorbance``, so only you know.
        ``result.properties['direction_from']`` says whether the direction came
        from the unit, from you, or was assumed.

        Getting this wrong used to be silent: searching a transmission
        spectrum upward finds the two inflection points that flank each band
        rather than the band, so one band at 1100 cm-1 came back as a pair at
        1086 and 1114.

        Unlike the old ``peaks`` stub, the result is a return value rather
        than something written into ``metadata``: analysis results and
        acquisition facts do not belong in the same dictionary.

        Note that ``height``/``prominence`` apply to the *detection signal*,
        which for the default method is the second derivative and so is orders
        of magnitude smaller than the spectrum. Pass ``relative=True`` to give
        them as fractions of that signal's range instead -- see
        ``spectroscopy.processing.common.detect_peaks``.
        """
        indices, properties = common.detect_peaks(
            self.x, self.y, method=method, troughs=troughs,
            relative=relative, y_unit=self.y_unit, **kwargs)
        return PeakTable(
            position=self.x[indices],
            height=self.y[indices],
            index=indices,
            prominence=properties.get('prominences'),
            width=properties.get('widths'),
            kind={'both': 'both', 'down': 'trough'}.get(
                properties['direction'], 'peak'),
            sign=properties['sign'],
            x_unit=self.x_unit, y_unit=self.y_unit,
            source=self.name,
            properties=properties,
        )

    def fit_peaks(self, positions=None, *, model='voigt', n_peaks=None,
                  **kwargs) -> "FitResult":
        """
        Decompose this spectrum into overlapping components.

        ``find_peaks`` answers "where are the maxima". This answers the
        question a crowded band actually poses -- "how much of each overlapping
        component is in here" -- and it is the quantity that band-ratio and
        secondary-structure work report.

        Parameters
        ----------
        positions : array_like, optional
            Starting positions, one per component. When omitted they are found
            with ``find_peaks`` using the second-derivative method, which
            is the right default: overlapping bands have no maxima of their
            own, so detecting on the spectrum itself finds too few.
        model : {'voigt', 'gaussian', 'lorentzian'}, default 'voigt'
            Pseudo-Voigt by default: a fixed pure shape can be wrong by
            tens of percentage points in composition while still fitting
            with R^2 > 0.97. See ``spectroscopy.fitting.fit_components``.
        n_peaks : int, optional
            With ``positions`` omitted, keep only the strongest this many.
        **kwargs
            Passed to ``spectroscopy.fitting.fit_components`` --
            ``fwhm``, ``position_tolerance``, ``max_fwhm``, ``non_negative``.

        Returns
        -------
        FitResult

        Notes
        -----
        Fit a band that still sits on a background and the background ends up
        inside the component areas. Crop and baseline-correct first.

        Examples
        --------
        >>> import numpy as np
        >>> from spectroscopy.lineshapes import gauss
        >>> x = np.linspace(1600, 1700, 201)
        >>> y = gauss(x, 1652, 12, 1.0) + gauss(x, 1630, 14, 0.6)
        >>> fit = Spectrum(x, y).fit_peaks([1630, 1652])
        >>> len(fit)
        2
        """
        from spectroscopy.fitting import fit_components  # pylint: disable=C0415

        # Positions come out right either way now that detection follows the
        # unit, but areas do not. Beer-Lambert is linear in absorbance, so a
        # component area or a band ratio taken on transmittance is not a
        # quantity with a meaning -- and it will still fit beautifully, which
        # is the trap (see roadmap sections 19-20). Warn rather than convert:
        # silently changing what was fitted is its own kind of wrong.
        if units.is_valley_pointing(self.y_unit):
            warnings.warn(
                f"fitting a spectrum in {self.y_unit!r}: component areas and "
                f"band ratios are not linear in this unit, so the areas this "
                f"returns are not proportional to concentration. Convert "
                f"first with .to(y_unit='absorbance') if the amounts matter. "
                f"Positions are unaffected.",
                UserWarning, stacklevel=2,
            )

        if positions is None:
            found = self.find_peaks(method='second_derivative')
            if n_peaks is not None:
                found = found.strongest(n_peaks).sorted_by_position()
            if not len(found):
                raise ValueError(
                    "no starting positions found automatically; pass "
                    "positions= explicitly, or check that the spectrum has "
                    "been cropped to the band of interest"
                )
            positions = found.position

        result = fit_components(self.x, self.y, positions, model=model, **kwargs)
        result.x_unit = self.x_unit
        result.y_unit = self.y_unit
        result.source = self.name
        return result

##=============================================================================
#
#   Presentation
#
##=============================================================================

    def plot(self, ax=None, *args, **kwargs):
        """
        Plot on a matplotlib axes.

        A thin delegator to ``spectroscopy.viz.plot``, which sets the axis
        labels from this spectrum and reverses x for the techniques that are
        quoted high-to-low. Keeping the drawing in the viz layer is review
        crossing C2; ``ax`` stays first and optional so existing notebook calls
        (``spectrum.plot(ax)``) are unchanged.
        """
        from spectroscopy import viz  # pylint: disable=C0415
        return viz.plot(self, ax, *args, **kwargs)

##=============================================================================
#
#   Resampling
#
##=============================================================================

    def resample(self, x_values, method='savgol', window=5, order=3) -> "Spectrum":
        """
        Work out what the spectrum would read at a different set of x values.

        Needed before arithmetic between spectra that were not measured at the
        same points -- different instrument settings, or different machines --
        and done for you by anything that fits one spectrum against another.

        By default it fits a cubic through the five nearest measured points and
        reads the answer off that. Five points is the smallest window a cubic
        can use, so it is the least this can do while still being a fit rather
        than a curve threaded through every point.

        That matters mostly when your data is worse than you think. A spline is
        obliged to pass through every value it is given, so a cosmic ray, or two
        x values that round to nearly the same number with different y, force it
        into an excursion that carries into the neighbouring region. On a real
        pathology -- three points 0.002 nm apart in data bounded by 1.02 -- a
        spline returned 1.46 and this returns 1.00. Nobody inspects their file
        for near-duplicate x values first, which is the argument for the safer
        default rather than the more accurate one.

        ``method='spline'`` gives the cubic spline through every point, which
        reproduces your measured values exactly. Use it when you know the data
        is clean and you want the values you have returned untouched.

        Widening ``window`` rejects more noise, and a five-point window rejects
        very little -- five points fitting four coefficients leaves one degree
        of freedom to average with, worth about a fifth of the error whatever
        the noise level. Real noise rejection wants one to four times the number
        of points across one of your bands, wider when noisier. That number is
        yours to supply: it depends on your sampling interval against your band
        width, and neither is recoverable from an array of numbers. If noise
        reduction is what you are after, ``smooth`` is the honest place to ask
        for it.

        Both methods will return values outside the range you measured, and both
        are guessing when they do.
        """
        x_values = np.asarray(x_values, dtype=float)

        if method not in ('savgol', 'spline'):
            raise ValueError(
                f"resample method must be 'savgol' or 'spline', got {method!r}"
            )
        if method == 'savgol' and int(window) <= int(order):
            raise ValueError(
                f"a window of {window} points cannot support a polynomial of "
                f"order {order}; it needs at least {int(order) + 1}"
            )

        # Asked only for values it already has -- the same axis, or a stretch
        # of it, which is what putting two spectra on a common axis usually
        # amounts to. Nothing needs working out, and a method that answered by
        # fitting would return something slightly different from what was
        # measured for no reason at all. Estimating is for the points that
        # were not measured.
        taken = _matching_indices(self.x, x_values)
        if taken is not None:
            return self._derive(
                x=np.array(x_values), y=np.asarray(self.y)[taken],
                step=ProcessingStep("resample", {
                    "n_points": int(len(x_values)),
                    "x_min": float(x_values.min()) if len(x_values) else None,
                    "x_max": float(x_values.max()) if len(x_values) else None,
                    "method": "measured",
                }),
            )

        if method == 'spline':
            values = CubicSpline(self.x, self.y)(x_values)
            recorded = {"method": "cubic_spline"}
        else:
            # A short spectrum is not a mistake, so the order drops to what the
            # points can carry rather than refusing.
            fitted_order = min(int(order), max(1, len(self) - 1))
            values = common.local_polynomial(self.x, self.y, x_values,
                                             int(window), fitted_order)
            recorded = {"method": "savgol", "window": int(window),
                        "order": fitted_order}

        return self._derive(
            x=x_values, y=values,
            step=ProcessingStep("resample", {
                "n_points": int(len(x_values)),
                "x_min": float(x_values.min()) if len(x_values) else None,
                "x_max": float(x_values.max()) if len(x_values) else None,
                **recorded,
            }),
        )

#
#   Some gui functions to implement
#
##=============================================================================

#   save_as( new_filename: str)
#   save()

#   edit_metadata()
#   fit_components()
#   adjust_components()
#   display()

    def set_sample( self, info ) -> None:
        """
        Set the information string about the sample in the metadata.
        """
        self.metadata['sample'] = info

    def set_reference( self, ref_name ) -> None:
        """
        Set the information string about the reference in the metadata.
        """
        self.metadata['reference'] = ref_name

    def set_parameter(self, value, name=None, unit=None) -> None:
        """
        Record the **continuous** condition this spectrum was measured at.

        ``sample`` is categorical -- two spectra either are the same sample or
        are not. A titration, a melt or a dilution series is not like that: the
        spectra differ along an axis with an order and a distance, and the
        analysis needs the number, not a label. -120 mV, 37 C, 5 uM.

        The value goes in ``metadata['parameter']`` and stays there, so that
        anything reading a collection knows where to look without being told;
        ``name`` and ``unit`` are stored alongside as labels for axes and
        reports, not as lookup keys.

        Parameters
        ----------
        value : float
            The condition. Must be a real number -- that is the whole point of
            this being separate from ``set_sample``.
        name : str, optional
            What it is: ``'potential'``, ``'temperature'``, ``'concentration'``.
        unit : str, optional
            What it is in: ``'mV'``, ``'C'``, ``'uM'``.
        """
        try:
            value = float(value)
        except (TypeError, ValueError) as error:
            raise TypeError(
                f"parameter must be a number, got {value!r}. For a categorical "
                f"label use set_sample() instead -- the difference matters "
                f"because a parameter gets sorted and fitted along, and a "
                f"sample name does not."
            ) from error
        self.metadata['parameter'] = value
        if name is not None:
            self.metadata['parameter_name'] = name
        if unit is not None:
            self.metadata['parameter_unit'] = unit

    # -- aliases -----------------------------------------------------------
    #
    # Names a reader is likely to reach for first. Each forwards to the
    # canonical spelling rather than duplicating it, and they cost nothing to
    # keep: the guessability audit of 2026-08-05 found these to be the guesses
    # people and code-writing assistants actually make.

    def get_info(self) -> str:
        """Alias for ``describe``."""
        return self.describe()

    def normalise(self, method='max', window=None) -> "Spectrum":
        """Alias for ``normalize``, for British spelling."""
        return self.normalize(method, window)

    def write(self, filename, file_type='spy', **kwargs) -> None:
        """Alias for ``save_as``, symmetrical with ``read``."""
        return self.save_as(filename, file_type, **kwargs)

    def set_type( self, spec_type, force_units=False ) -> None:
        """
        Set the technique, and with it the default axis quantities and units.

        Units the file itself declared are **kept**, not overwritten. A JCAMP
        file that says ``##YUNITS=TRANSMITTANCE`` holds transmittance; calling
        ``set_type('FTIR')`` should not relabel it as absorbance just because
        absorbance is the usual FTIR ordinate. Getting that wrong mislabels a
        figure and makes ``to`` silently do the wrong thing.

        Pass ``force_units=True`` to override anyway -- useful when a file's
        own metadata is known to be wrong.
        """
        if spec_type not in KNOWNSPECTYPES:
            raise TypeError(
                f"Unknown spectrum type {spec_type}; "
                f"known types are {', '.join(KNOWNSPECTYPES)}"
            )
        self._technique = spec_type
        self.metadata['spec_type'] = spec_type

        if self.units_from_file and not force_units:
            return

        data = KNOWNSPECTYPES[spec_type]
        self._set_axes(data['x_quantity'], data['x_unit'],
                       data['y_quantity'], data['y_unit'])

    def describe( self ) -> str:
        """
        Information about the spectrum as a (multiline) string.

        Named to sit beside ``describe_history``; ``get_info`` remains as
        an alias.
        """
        spec_type = self.technique or self.metadata.get('spec_type')
        sample    = self.metadata.get('sample')
        reference = self.metadata.get('reference')
        info = ""
        if spec_type:
            info = info + spec_type + ' spectrum'
        if sample:
            info = f'{info} of {sample} '
        if reference:
            info = f'{info} - {reference}'
        info = f'{info}\n{self.y_label} vs {self.x_label}'
        info = f'{info}\n{len(self)} points'
        if len(self):
            info = f'{info}, {self.x.min():g} to {self.x.max():g} {self.x_unit}'
        if self.history:
            info = f'{info}\nhistory:'
            for number, step in enumerate(self.history, start=1):
                info = f'{info}\n  {number}. {step}'
        info = f'{info}\n{self.metadata}'
        return info

    def describe_history( self ) -> str:
        """The processing history as a numbered, human-readable list."""
        if not self.history:
            return "No processing recorded."
        return "\n".join(f"{n}. {step}" for n, step in enumerate(self.history, 1))

##=============================================================================
#
#   Here are the routines to interface to different file formats and returned
#   data structures.
#
#   TODO: Populate the data structure properly from the dictionary
#
##=============================================================================
    def reload(self) -> None:
        """
        Load (or re-load) this spectrum from the file named in ``fileinfo``.

        Dispatch, encoding detection and the multi-spectrum question all live
        in ``spectroscopy.io.registry`` now; this is a thin adapter that
        keeps the existing in-place semantics.
        """
        from spectroscopy.io import registry  # noqa: PLC0415

        filename = os.path.join(self.fileinfo['PATH'], self.fileinfo['NAME'])
        spectra = registry.read_spectra(filename, self.fileinfo['TYPE'])

        if len(spectra) != 1:
            raise ValueError(
                f"{self.fileinfo['NAME']} holds {len(spectra)} spectra; use "
                f"spectroscopy.io.read_spectra() to load them all"
            )

        # Copy everything the reader produced except the file bookkeeping,
        # which this object already owns. Deliberately not an explicit list of
        # attribute names: such a list has to be updated whenever the data
        # model grows a field, and one that silently falls out of step is what
        # defect D5 was.
        loaded = spectra[0]
        for attribute, value in vars(loaded).items():
            if attribute != 'fileinfo':
                setattr(self, attribute, value)

    def save_as(self, filename, file_type = 'spy', **kwargs) -> None:
        """
        Set the path name and type for the spectrum and then save the
        spectrum in the designated spot.

        Extra keywords go to the writer, so the options a format offers are
        reachable from here rather than only from
        ``spectroscopy.io.write_spectrum``::

            spectrum.save_as("pour_chloe.csv", "csv", decimal=',')
        """
        self.fileinfo['PATH'],self.fileinfo['NAME'] = os.path.split(filename)
        self.fileinfo['TYPE'] = file_type
        self.save(**kwargs)

    def save(self, **kwargs) -> None:
        """
        Write the spectrum to the file described by ``fileinfo``.

        The registry resolves the format *before* opening the file, so an
        unwritable type raises instead of truncating the target to nothing --
        destroying the file it was asked to write.
        """
        from spectroscopy.io import registry  # noqa: PLC0415

        filename = os.path.join(self.fileinfo['PATH'], self.fileinfo['NAME'])
        registry.write_spectrum(self, filename, self.fileinfo['TYPE'], **kwargs)
