# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""
Where the file formats are listed.

One table says what can be read and written, and everything else follows from
it: which extensions belong to which format, what spc.read() will accept, and
what describe_formats() prints. If you are opening a file you want spc.read();
this module is for adding a format that is not here yet.

Adding one means writing a function and decorating it::

    @register_reader('dpt', extensions=['.dpt'], description='Bruker OPUS')
    def read(handle, spectrum, **kwargs):
        ...

and that is the whole job -- nothing else has to be told. Formats that hold
several spectra in one file say so, and formats that also carry facts about the
set as a whole register a second writer for it.

Reading a file means building a Spectrum, so this module imports the data model
at the top like any other dependency. That was not always so: Spectrum used to
import the registry back, and the loop was held open only by keeping these two
imports inside a function -- a constraint nothing enforced and nothing declared
at the point where breaking it would break the package. The dependency now runs
one way, io -> core, and a reader may import Spectrum wherever it likes.
"""

from __future__ import annotations

import os
from collections.abc import Callable
from dataclasses import dataclass, field

from spectroscopy.collection import SpectrumCollection
from spectroscopy.spectra import Spectrum

__all__ = [
    'FormatEntry', 'register_reader', 'register_writer',
    'register_collection_writer',
    'read_spectrum', 'read_spectra', 'write_spectrum', 'write_collection',
    'infer_file_type', 'known_types', 'known_extensions', 'describe_formats',
]

#: Byte-order marks that identify a text encoding, longest first so that
#: UTF-32's BOM is not mistaken for UTF-16's.
_BOMS = (
    (b'\xff\xfe\x00\x00', 'utf-32-le'),
    (b'\x00\x00\xfe\xff', 'utf-32-be'),
    (b'\xef\xbb\xbf',     'utf-8-sig'),
    (b'\xff\xfe',         'utf-16-le'),
    (b'\xfe\xff',         'utf-16-be'),
)

#: Tried in order when there is no BOM. latin-1 last because it maps every
#: byte and so can never itself fail -- it is the backstop, not a guess.
_FALLBACK_ENCODINGS = ('utf-8', 'latin-1')


@dataclass
class FormatEntry:
    """One registered format."""

    name: str
    extensions: tuple = ()
    reader: Callable | None = None
    writer: Callable | None = None
    description: str = ''
    #: True when the reader returns a list of Spectrum rather than filling one.
    multi: bool = False
    #: Writes a whole SpectrumCollection to one file, set-level facts and all.
    #: Separate from ``writer`` because writing one spectrum and writing a set
    #: are different operations even in a format that can hold either: a set
    #: has a name, a provenance and a licence of its own, and there is nowhere
    #: to put them in a file that describes one spectrum.
    collection_writer: Callable | None = None
    #: Opened in binary mode. Text formats sniff an encoding first; a
    #: binary one must not, and would be corrupted by the attempt.
    binary: bool = False
    #: Default keyword arguments handed to the reader/writer.
    defaults: dict = field(default_factory=dict)

    @property
    def readable(self) -> bool:
        """True if files of this format can be opened."""
        return self.reader is not None

    @property
    def writable(self) -> bool:
        """True if spectra can be saved in this format."""
        return self.writer is not None


#: name -> FormatEntry. The single source of truth.
REGISTRY: dict[str, FormatEntry] = {}


def _entry(name) -> FormatEntry:
    return REGISTRY.setdefault(name, FormatEntry(name=name))


def register_reader(name, extensions=(), description='', multi=False,
                    binary=False, **defaults):
    """Decorator registering a read function for a format."""
    def decorate(function):
        entry = _entry(name)
        entry.reader = function
        entry.multi = multi
        entry.binary = binary
        entry.extensions = tuple(dict.fromkeys(entry.extensions + tuple(extensions)))
        entry.description = description or entry.description
        entry.defaults = {**entry.defaults, **defaults}
        return function
    return decorate


def register_writer(name, extensions=(), description=''):
    """Decorator registering a write function for a format."""
    def decorate(function):
        entry = _entry(name)
        entry.writer = function
        entry.extensions = tuple(dict.fromkeys(entry.extensions + tuple(extensions)))
        entry.description = description or entry.description
        return function
    return decorate


def register_collection_writer(name, extensions=(), description=''):
    """
    Decorator registering a *collection* write function for a format.

    Only a format with room for the set's own facts can have one. Everything
    else stores one spectrum, and a set written into it would either lose all
    but one or produce something no reader could take apart.
    """
    def decorate(function):
        entry = _entry(name)
        entry.collection_writer = function
        entry.extensions = tuple(dict.fromkeys(entry.extensions + tuple(extensions)))
        entry.description = description or entry.description
        return function
    return decorate


def known_types(readable=None, writable=None):
    """Registered format names, optionally filtered by capability."""
    names = []
    for name, entry in sorted(REGISTRY.items()):
        if readable is not None and entry.readable != readable:
            continue
        if writable is not None and entry.writable != writable:
            continue
        names.append(name)
    return tuple(names)


def known_extensions():
    """Which format each file extension belongs to."""
    mapping = {}
    for entry in REGISTRY.values():
        for extension in entry.extensions:
            mapping.setdefault(extension.lower(), entry.name)
    return mapping


#: The first four bytes of every Bruker OPUS file.
_OPUS_MAGIC_BYTES = b'\x0a\x0a\xfe\xfe'


def infer_file_type(path):
    """
    Format name implied by a path's extension, or ``'unknown'``.

    OPUS numbers its files rather than typing them (``sample.0``,
    ``sample.0000`` for a repeated measurement), so any file starting with
    OPUS's magic number is OPUS whatever its extension -- including a binary
    that was saved by hand with a ``.dpt`` name.
    """
    if _starts_with(path, _OPUS_MAGIC_BYTES):
        return 'opus'
    _, extension = os.path.splitext(os.fspath(path))
    if extension[1:].isdigit():
        return 'unknown'
    return known_extensions().get(extension.lower(), 'unknown')


def _starts_with(path, magic):
    try:
        with open(path, 'rb') as handle:
            return handle.read(len(magic)) == magic
    except OSError:
        return False


def describe_formats():
    """A human-readable table of what is supported -- handy in a notebook."""
    lines = [f"{'format':<8} {'r/w':<4} {'extensions':<22} description"]
    for name in known_types():
        entry = REGISTRY[name]
        flags = ('r' if entry.readable else '-') + ('w' if entry.writable else '-')
        lines.append(f"{name:<8} {flags:<4} {', '.join(entry.extensions):<22} "
                     f"{entry.description}")
    return "\n".join(lines)


def _lookup(file_type, path, need):
    """Resolve a format name, falling back to the path's extension."""
    name = file_type or infer_file_type(path)
    entry = REGISTRY.get(name)
    if entry is None:
        raise TypeError(
            f"Unknown filetype {name!r} for {os.path.basename(str(path))}; "
            f"known types are {', '.join(known_types())}"
        )
    if need == 'read' and not entry.readable:
        raise ValueError(f"Format {name!r} cannot be read (no reader registered)")
    if need == 'write' and not entry.writable:
        raise ValueError(
            f"Cannot write {name!r} files; writable types are "
            f"{', '.join(known_types(writable=True))}"
        )
    return entry


def detect_encoding(path):
    """
    Work out how to decode a text file.

    Checks for a byte-order mark first -- the AKTA chromatography exports are
    UTF-16-LE with a BOM, and reading them as UTF-8 produces nonsense rather
    than an error. Otherwise tries UTF-8 then latin-1, because vendor files
    from older instruments carry latin-1 bytes in comment fields and refusing
    a file whose numbers are perfectly readable helps nobody.
    """
    with open(path, 'rb') as raw:
        head = raw.read(4)
    for bom, encoding in _BOMS:
        if head.startswith(bom):
            return encoding

    for encoding in _FALLBACK_ENCODINGS:
        try:
            with open(path, encoding=encoding) as handle:
                handle.read(4096)
            return encoding
        except UnicodeDecodeError:
            continue
    return _FALLBACK_ENCODINGS[-1]


def _open(path, encoding=None):
    return open(path, encoding=encoding or detect_encoding(path))


def read_spectra(path, file_type=None, **kwargs):
    """
    Read a file and return a ``SpectrumCollection``.

    Every format goes through here, including the single-spectrum ones -- a
    file holding one spectrum is just a collection of length 1. That matters
    because several real formats hold many: Chloe's excitation-emission export
    is 173 columns, and a JCAMP compound file has children.
    """
    entry = _lookup(file_type, path, 'read')
    arguments = {**entry.defaults, **kwargs}
    encoding = arguments.pop('encoding', None)

    opener = (open(path, 'rb') if entry.binary
              else _open(path, encoding))
    with opener as handle:
        if entry.multi:
            result = entry.reader(handle, **arguments)
        else:
            spectrum = Spectrum()
            entry.reader(handle, spectrum, **arguments)
            result = [spectrum]

    # A collection format returns the set itself, name, info and class
    # included; there would be no point in one that handed back a bare list
    # and let this function throw the set-level facts away.
    loaded = result if isinstance(result, SpectrumCollection) else None
    spectra = list(result)

    directory, filename = os.path.split(os.fspath(path))
    for spectrum in spectra:
        spectrum.fileinfo = {'PATH': directory + os.sep if directory else '',
                             'NAME': filename, 'TYPE': entry.name}
        if spectrum.name in ('unnamed', '', None):
            spectrum.name = filename
    if loaded is not None:
        loaded.fileinfo = {'PATH': directory + os.sep if directory else '',
                           'NAME': filename, 'TYPE': entry.name}
        return loaded
    return SpectrumCollection(spectra, name=filename)


def read_spectrum(path, file_type=None, **kwargs):
    """
    Read a file expected to hold a single spectrum.

    Raises if the file turns out to hold several, naming
    ``read_spectra`` -- silently returning the first would be the kind of
    quiet wrong this library exists to remove.
    """
    spectra = read_spectra(path, file_type, **kwargs)
    if len(spectra) != 1:
        raise ValueError(
            f"{os.path.basename(str(path))} holds {len(spectra)} spectra; "
            f"use read_spectra() to get them all"
        )
    return spectra[0]


def write_spectrum(spectrum, path, file_type=None, **kwargs):
    """
    Write a spectrum.

    The format is resolved **before** the file is opened. ``open(..., 'w')``
    truncates immediately, so validating afterwards would already have
    destroyed the target.
    """
    entry = _lookup(file_type, path, 'write')
    arguments = {**entry.defaults, **kwargs}
    arguments.pop('encoding', None)
    with open(path, 'w', encoding='utf-8') as handle:
        entry.writer(handle, spectrum, **arguments)


def write_collection(collection, path, file_type=None, **kwargs):
    """
    Write a whole collection to one file.

    Only a format that is *about* a set can do this. Everything else stores one
    spectrum, and writing a hundred and twenty-eight of them into a file whose
    format has room for one would either lose a hundred and twenty-seven or
    produce something no reader could take apart -- so it raises, naming what
    to do instead.
    """
    entry = _lookup(file_type, path, 'write')
    if entry.collection_writer is None:
        able = [n for n in known_types()
                if REGISTRY[n].collection_writer is not None]
        raise ValueError(
            f"{entry.name!r} stores one spectrum, so it has nowhere to put "
            f"what is true of a set of {len(collection)} -- its name, where it "
            f"came from, the terms it arrived under. Save as "
            f"{' or '.join(repr(n) for n in able)}, or write the spectra "
            f"individually in a loop over write_spectrum(), in which case none "
            f"of the set-level facts are saved anywhere."
        )
    arguments = {**entry.defaults, **kwargs}
    arguments.pop('encoding', None)
    with open(path, 'w', encoding='utf-8') as handle:
        entry.collection_writer(handle, collection, **arguments)


def read_collection(path, file_type=None, **kwargs):
    """
    Read a file as a ``SpectrumCollection``.

    An alias for ``read_spectra`` under the name people reach for when
    what they saved was a set. Both work on either kind of file: a
    one-spectrum format loads as a collection of one, which is the honest
    answer rather than an error.
    """
    return read_spectra(path, file_type, **kwargs)
