# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""
Bugs and API gaps found by the first real use of 0.20.0: an ATR-FTIR analysis
of drying peptidoglycan / AglQ films (December 2026). One test per item, named
after the behaviour rather than the report.
"""

import warnings

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from spectroscopy import Spectrum, SpectrumCollection, viz  # noqa: E402
from spectroscopy.processing import common  # noqa: E402


def _band(x, centre, width, height=1.0):
    return height * np.exp(-((x - centre) / width) ** 2)


def _series(n=6):
    x = np.linspace(900.0, 1800.0, 451)
    spectra = [Spectrum(x, _band(x, 1650, 15, 1 + i), technique='ATR-FTIR',
                        name=f"scan {i}") for i in range(n)]
    return SpectrumCollection(spectra)


# -- bugs ------------------------------------------------------------------

def test_als_baseline_does_not_warn_about_sparse_formats():
    from scipy.sparse import SparseEfficiencyWarning
    y = _band(np.linspace(0, 100, 400), 50, 5) + 0.01 * np.arange(400) / 400
    with warnings.catch_warnings():
        warnings.simplefilter('error', SparseEfficiencyWarning)
        common.als_baseline(y, niter=3)


def test_given_colours_draw_solid_lines():
    """A colour ramp over many scans must not turn dashed at the fifth."""
    collection = _series(12)
    ramp = plt.cm.viridis(np.linspace(0, 1, len(collection)))
    ax = viz.plot_collection(collection, colors=ramp)
    assert {line.get_linestyle() for line in ax.get_lines()} == {'-'}


def test_an_asked_for_line_style_still_wins_over_the_colour_default():
    ax = viz.plot_collection(_series(3), colors=['k'], ls='--')
    assert {line.get_linestyle() for line in ax.get_lines()} == {'--'}


def test_no_second_derivative_peaks_at_the_crop_edges():
    """The derivative kinks half a window in from each end; that is not a band."""
    x = np.linspace(900.0, 1800.0, 451)
    rng = np.random.default_rng(0)
    y = _band(x, 1650, 15) + 0.002 * rng.standard_normal(len(x))
    indices, _ = common.detect_peaks(x, y, window_length=11)
    assert indices.min() > 5 and indices.max() < len(x) - 6
    assert any(abs(x[i] - 1650) < 3 for i in indices)


def test_nmf_iterations_can_be_set():
    pytest.importorskip('sklearn')
    from spectroscopy.processing import multivariate
    result = multivariate.decompose(_series(), method='nmf', n_components=2,
                                    max_iter=50)
    assert result is not None


# -- API gaps ----------------------------------------------------------------

def test_a_collection_takes_a_boolean_mask():
    collection = _series(6)
    mask = np.array([False, True, False, True, True, False])
    chosen = collection[mask]
    assert isinstance(chosen, SpectrumCollection)
    assert [s.name for s in chosen] == ['scan 1', 'scan 3', 'scan 4']


def test_a_collection_takes_a_list_of_indices_in_order():
    chosen = _series(6)[[4, 0]]
    assert [s.name for s in chosen] == ['scan 4', 'scan 0']
    assert [s.name for s in _series(6).take([2])] == ['scan 2']


def test_a_mask_of_the_wrong_length_is_refused():
    with pytest.raises(IndexError, match='one entry per spectrum'):
        _ = _series(6)[np.array([True, False])]


def test_one_index_is_still_one_spectrum():
    assert isinstance(_series(3)[1], Spectrum)


def test_with_y_records_the_step():
    spectrum = _series(1)[0]
    clipped = spectrum.with_y(np.clip(spectrum.y - 0.5, 0, None), 'clip_negative',
                              lower=0)
    assert clipped.y.min() == 0
    assert clipped.history[-1].name == 'clip_negative'
    assert spectrum.y.min() < 0.5              # the original is untouched


def test_with_y_refuses_the_wrong_length():
    spectrum = _series(1)[0]
    with pytest.raises(ValueError, match='one per x point'):
        spectrum.with_y(spectrum.y[:-1], 'oops')


def test_clip_says_it_is_not_numpy_clip():
    spectrum = _series(1)[0]
    with pytest.warns(DeprecationWarning, match='numpy.clip'):
        spectrum.clip(spectrum.x < 1500)
