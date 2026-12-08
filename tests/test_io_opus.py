# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""
Native Bruker OPUS files.

No real OPUS file is committed, so these tests build small ones with the same
layout: a directory of typed blocks, parameter blocks, float32 data, and a
text history. The layout and block types were checked against 266 real files
(2026-12-08).
"""

import struct

import numpy as np
import pytest

import spectroscopy as spc
from spectroscopy.io import registry
from spectroscopy.io.opus import read_opus

AS_SAVED = 0x40000000
AB, AB_PARAMS = 0x100F, 0x101F
SCSM, SCSM_PARAMS = 0x0407, 0x0417
SCRF, SCRF_PARAMS = 0x040B, 0x041B
SAMPLE = 0xA0
HISTORY = 0x40680000


def _parameters(**values):
    out = b''
    for name, value in values.items():
        key = name.encode().ljust(4, b'\0')
        if isinstance(value, int):
            out += key + struct.pack('<HH', 0, 2) + struct.pack('<i', value)
        elif isinstance(value, float):
            out += key + struct.pack('<HH', 1, 4) + struct.pack('<d', value)
        else:
            text = value.encode('latin-1') + b'\0'
            text = text.ljust(len(text) + len(text) % 2, b'\0')
            out += key + struct.pack('<HH', 2, len(text) // 2) + text
    return out + b'END\0' + struct.pack('<HH', 0, 0)


def _opus_file(path, blocks):
    """Write ``blocks`` [(type, bytes)] as an OPUS file."""
    header = 24
    directory = 12 * len(blocks)
    offset = header + directory
    entries, payload = b'', b''
    for block_type, data in blocks:
        data = data.ljust(len(data) + (-len(data)) % 4, b'\0')
        entries += struct.pack('<III', block_type, len(data) // 4, offset)
        payload += data
        offset += len(data)
    raw = (struct.pack('<Id3I', 0xFEFE0A0A, 920622.0, header, 40, len(blocks))
           + entries + payload)
    path.write_bytes(raw)
    return path


def _spectrum_blocks(block_type, params_type, y, first=4000.0, last=900.0):
    return [(block_type, np.asarray(y, dtype='<f4').tobytes()),
            (params_type, _parameters(NPT=len(y), FXV=first, LXV=last, CSF=1.0))]


X = np.linspace(4000.0, 900.0, 200)
MEASURED = np.exp(-((X - 1650) / 30) ** 2) + 0.01 * np.sin(X / 3)   # "vapour"
PROCESSED = np.exp(-((X - 1650) / 30) ** 2)

HISTORY_TEXT = (b'\x00\x05Operator:Administrator\x00\x07Repeated Measurements'
                b'\x00\x03Atmospheric Compensation\x09ScSm->AB\x00\x01'
                b'Compensated Gases: H2O, CO2\x00\x00')


@pytest.fixture
def processed_file(tmp_path):
    """An ATR measurement, then atmospheric compensation inside OPUS."""
    blocks = [(SAMPLE | AS_SAVED, _parameters(SNM='AglQ',
                                             SFM='ATR Diamant 3 reflexions'))]
    blocks += _spectrum_blocks(SCSM | AS_SAVED, SCSM_PARAMS | AS_SAVED,
                               np.full(200, 2.0))
    blocks += _spectrum_blocks(SCRF | AS_SAVED, SCRF_PARAMS | AS_SAVED,
                               np.full(200, 3.0))
    blocks += _spectrum_blocks(AB | AS_SAVED, AB_PARAMS | AS_SAVED, MEASURED)
    blocks += _spectrum_blocks(AB, AB_PARAMS, PROCESSED)
    blocks += [(HISTORY, HISTORY_TEXT)]
    return _opus_file(tmp_path / 'AglQ.0000', blocks)


@pytest.fixture
def plain_file(tmp_path):
    """Measured and saved, nothing done to it; transmission accessory."""
    blocks = [(SAMPLE | AS_SAVED, _parameters(SNM='film', SFM='Transmission'))]
    blocks += _spectrum_blocks(AB | AS_SAVED, AB_PARAMS | AS_SAVED, MEASURED)
    return _opus_file(tmp_path / 'film.0', blocks)


def test_a_numbered_extension_is_recognised_by_content(processed_file, tmp_path):
    assert registry.infer_file_type(processed_file) == 'opus'
    text = tmp_path / 'notes.0001'
    text.write_text('not a spectrum', encoding='utf-8')
    assert registry.infer_file_type(text) == 'unknown'


def test_a_binary_misnamed_as_dpt_is_still_read_as_opus(processed_file, tmp_path):
    misnamed = tmp_path / 'eau2.0.dpt'
    misnamed.write_bytes(processed_file.read_bytes())
    assert spc.read(misnamed).metadata['opus_version'] == 'processed'


def test_read_returns_the_processed_spectrum_by_default(processed_file):
    spectrum = spc.read(processed_file)
    assert spectrum.metadata['opus_version'] == 'processed'
    assert np.allclose(spectrum.y, PROCESSED, atol=1e-6)
    assert spectrum.name == 'AglQ [AB]'


def test_the_measured_spectrum_is_still_there(processed_file):
    measured = spc.read(processed_file, version='measured')
    assert measured.metadata['opus_version'] == 'measured'
    assert np.allclose(measured.y, MEASURED, atol=1e-6)
    both = registry.read_spectra(processed_file, 'opus', version='all')
    assert sorted(s.name for s in both) == ['AglQ [AB, measured]',
                                            'AglQ [AB, processed]']


def test_an_unprocessed_file_needs_no_choice(plain_file):
    spectrum = spc.read(plain_file)
    assert spectrum.metadata['opus_version'] == 'measured'
    assert np.allclose(spectrum.y, MEASURED, atol=1e-6)


def test_the_axis_keeps_the_file_order_like_a_dpt(processed_file):
    spectrum = spc.read(processed_file)
    assert spectrum.x[0] == pytest.approx(4000.0)
    assert spectrum.x[-1] == pytest.approx(900.0)
    assert spectrum.reversed_x


def test_the_accessory_sets_the_technique(processed_file, plain_file):
    assert spc.read(processed_file).technique == 'ATR-FTIR'
    assert spc.read(plain_file).technique == 'FTIR'


def test_the_reference_channel_is_called_scrf(processed_file):
    reference = read_opus(processed_file, block='ScRf')[0]
    assert reference.name == 'AglQ [ScRf]'
    assert reference.y_unit == 'a.u.'
    assert np.allclose(reference.y, 3.0)
    assert np.allclose(read_opus(processed_file, block='ScSm')[0].y, 2.0)


def test_the_history_is_opus_own_text(processed_file):
    history = spc.read(processed_file).metadata['opus_history']
    assert 'Atmospheric Compensation' in history
    assert 'Compensated Gases: H2O, CO2' in history.splitlines()


def test_an_unknown_version_is_refused(processed_file):
    with pytest.raises(ValueError, match="'processed', 'measured' or 'all'"):
        read_opus(processed_file, version='latest')


def test_a_folder_of_numbered_files_reads_as_a_collection(processed_file,
                                                         plain_file):
    collection = spc.SpectrumCollection.from_files(
        str(processed_file.parent / '*.0*'))
    assert len(collection) == 2
