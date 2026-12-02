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


# -- D13: reference subtraction with a fitted factor --------------------------

def _wet_film(true_factor, offset=0.0, slope=0.0, seed=1):
    """A protein band (1650) on water: water has a band at 2130 as well."""
    x = np.linspace(1000.0, 2600.0, 801)
    water = _band(x, 1640, 40, 1.0) + _band(x, 2130, 150, 0.15)
    protein = _band(x, 1655, 25, 0.4) + _band(x, 1545, 30, 0.25)
    rng = np.random.default_rng(seed)
    y = (protein + true_factor * water + offset + slope * (x - 1800) / 800
         + 0.0005 * rng.standard_normal(len(x)))
    return (Spectrum(x, y, technique='ATR-FTIR', name='film'),
            Spectrum(x, water, technique='ATR-FTIR', name='water'),
            protein)


def test_a_fitted_factor_recovers_the_true_one():
    film, water, protein = _wet_film(0.73, offset=0.004, slope=0.003)
    dry = film.subtract_reference(water, factor='fit', region=(1900, 2400))
    step = dry.history[-1]
    assert step.params['factor'] == pytest.approx(0.73, abs=0.01)
    assert step.params['fitted'] is True
    assert 0 < step.params['factor_stderr'] < 0.01
    # what is left in amide I is the protein, give or take the offset
    band = (film.x > 1600) & (film.x < 1700)
    assert np.allclose(dry.y[band], protein[band], atol=0.02)


def test_without_a_baseline_term_an_offset_biases_the_factor():
    film, water, _ = _wet_film(0.73, offset=0.02)
    plain = film.subtract_reference(water, factor='fit', region=(1900, 2400),
                                    baseline_order=None)
    with_baseline = film.subtract_reference(water, factor='fit',
                                            region=(1900, 2400))
    error = lambda s: abs(s.history[-1].params['factor'] - 0.73)  # noqa: E731
    assert error(with_baseline) < error(plain)


def test_several_regions_can_be_fitted_together():
    film, water, _ = _wet_film(0.5)
    dry = film.subtract_reference(water, factor='fit',
                                  region=[(1900, 2400), (1750, 1800)])
    assert dry.history[-1].params['factor'] == pytest.approx(0.5, abs=0.01)
    assert len(dry.history[-1].params['region']) == 2


def test_a_collection_fits_one_factor_per_spectrum():
    films = [_wet_film(f, seed=i)[0] for i, f in enumerate((0.2, 0.5, 0.9))]
    water = _wet_film(0.0)[1]
    dry = SpectrumCollection(films).subtract_reference(
        water, factor='fit', region=(1900, 2400))
    factors = [s.history[-1].params['factor'] for s in dry]
    assert factors == pytest.approx([0.2, 0.5, 0.9], abs=0.01)


def test_fit_needs_a_region():
    film, water, _ = _wet_film(0.5)
    with pytest.raises(ValueError, match='region'):
        film.subtract_reference(water, factor='fit')
    with pytest.raises(ValueError, match="only used with factor='fit'"):
        film.subtract_reference(water, factor=0.5, region=(1900, 2400))
    with pytest.raises(ValueError, match="'fit'"):
        film.subtract_reference(water, factor='auto')


def test_a_region_without_the_reference_warns():
    film, water, _ = _wet_film(0.5)
    inverted = Spectrum(film.x, -film.y, technique='ATR-FTIR')
    with pytest.warns(RuntimeWarning, match='fitted reference factor'):
        inverted.subtract_reference(water, factor='fit', region=(1900, 2400))


def test_a_fitted_subtraction_survives_a_spy_round_trip(tmp_path):
    film, water, _ = _wet_film(0.73)
    dry = film.subtract_reference(water, factor='fit', region=(1900, 2400))
    path = tmp_path / 'dry.spy'
    dry.write(path)
    again = Spectrum.read(path)
    assert again.history[-1].params['factor'] == pytest.approx(
        dry.history[-1].params['factor'])


# -- C12: levelling ---------------------------------------------------------

def test_level_zeroes_the_mean_over_the_region():
    x = np.linspace(900.0, 4000.0, 1551)
    spectrum = Spectrum(x, _band(x, 1650, 20) - 0.004, technique='ATR-FTIR')
    levelled = spectrum.level((3800, 4000))
    flat = (x >= 3800)
    assert abs(levelled.y[flat].mean()) < 1e-12
    assert levelled.history[-1].name == 'level'
    assert levelled.history[-1].params['offset'] == pytest.approx(-0.004)
    assert levelled.y.max() == pytest.approx(1.0, abs=1e-3)     # band unchanged


def test_levelling_lets_nmf_accept_slightly_negative_atr_data():
    pytest.importorskip('sklearn')
    from spectroscopy.processing import multivariate
    x = np.linspace(900.0, 4000.0, 600)
    films = SpectrumCollection([
        Spectrum(x, a * _band(x, 1650, 20) + (1 - a) * _band(x, 1050, 30) - 0.003,
                 technique='ATR-FTIR', name=f"s{i}")
        for i, a in enumerate(np.linspace(0.1, 0.9, 6))])
    with pytest.raises(ValueError, match='level'):
        multivariate.decompose(films, method='nmf', n_components=2)
    multivariate.decompose(films.level((3800, 4000)), method='nmf',
                           n_components=2)


# -- D14: band metrics --------------------------------------------------------

def test_band_area_of_a_gaussian_on_a_slope():
    x = np.linspace(1500.0, 1800.0, 1501)
    width = 15.0
    y = _band(x, 1650, width, 2.0) + 0.001 * (x - 1500)
    spectrum = Spectrum(x, y, technique='ATR-FTIR')
    expected = 2.0 * width * np.sqrt(np.pi)
    assert spectrum.band_area(1580, 1720) == pytest.approx(expected, rel=1e-3)
    assert spectrum.band_area(1720, 1580) == pytest.approx(expected, rel=1e-3)


def test_band_area_does_not_depend_on_axis_direction():
    x = np.linspace(1800.0, 1500.0, 1501)                 # descending, like FTIR
    spectrum = Spectrum(x, _band(x, 1650, 15), technique='ATR-FTIR')
    assert spectrum.band_area(1580, 1720) > 0


def test_band_height_with_and_without_a_baseline():
    x = np.linspace(1500.0, 1800.0, 1501)
    y = _band(x, 1650, 15, 1.0) + 0.5 + 0.001 * (x - 1650)
    spectrum = Spectrum(x, y, technique='ATR-FTIR')
    assert spectrum.band_height(1650) == pytest.approx(1.5, abs=1e-3)
    assert spectrum.band_height(1650, baseline=(1550, 1750)) == pytest.approx(
        1.0, abs=1e-3)


def test_band_height_can_search_for_a_band_that_moves():
    x = np.linspace(1500.0, 1800.0, 1501)
    spectrum = Spectrum(x, _band(x, 1656, 15), technique='ATR-FTIR')
    assert spectrum.band_height(1650) < 0.9
    assert spectrum.band_height(1650, search=10) == pytest.approx(1.0, abs=1e-3)


def test_band_trace_follows_the_parameter():
    x = np.linspace(1500.0, 1800.0, 601)
    times = [0.0, 5.0, 10.0, 20.0]
    spectra = []
    for t in times:
        s = Spectrum(x, _band(x, 1640, 20, np.exp(-t / 10)), technique='ATR-FTIR')
        s.metadata['parameter'] = t
        spectra.append(s)
    t, heights = SpectrumCollection(spectra).band_trace(
        'height', 1640, baseline=(1550, 1750))
    assert list(t) == times
    assert heights == pytest.approx(np.exp(-np.array(times) / 10), abs=1e-3)
    _, areas = SpectrumCollection(spectra).band_trace('area', 1580, 1700)
    assert np.all(np.diff(areas) < 0)
    with pytest.raises(ValueError, match="'height' or 'area'"):
        SpectrumCollection(spectra).band_trace('width', 1640)


# -- D21: similarity ----------------------------------------------------------

def test_identical_shapes_score_one_whatever_the_scale():
    x = np.linspace(1500.0, 1800.0, 601)
    a = Spectrum(x, _band(x, 1650, 15), technique='ATR-FTIR')
    b = Spectrum(x, 3 * _band(x, 1650, 15) + 0.2, technique='ATR-FTIR')
    assert a.similarity(b) == pytest.approx(1.0)
    assert a.similarity(b, method='overlap') < 0.99      # overlap sees the offset


def test_a_shifted_band_scores_lower():
    x = np.linspace(1500.0, 1800.0, 601)
    a = Spectrum(x, _band(x, 1650, 15), technique='ATR-FTIR')
    near = Spectrum(x, _band(x, 1655, 15), technique='ATR-FTIR')
    far = Spectrum(x, _band(x, 1680, 15), technique='ATR-FTIR')
    assert 1 > a.similarity(near) > a.similarity(far)


def test_second_derivative_similarity_ignores_a_baseline():
    x = np.linspace(1500.0, 1800.0, 601)
    a = Spectrum(x, _band(x, 1650, 15), technique='ATR-FTIR')
    tilted = Spectrum(x, _band(x, 1650, 15) + 0.01 * (x - 1500) ** 1.5 / 100,
                      technique='ATR-FTIR')
    assert a.similarity(tilted, derivative=2) > a.similarity(tilted)
    assert a.similarity(tilted, derivative=2) > 0.98


def test_similarity_interpolates_a_different_axis_and_respects_region():
    x = np.linspace(1500.0, 1800.0, 601)
    other_x = np.linspace(1450.0, 1850.0, 333)
    a = Spectrum(x, _band(x, 1650, 15) + _band(x, 1550, 10), technique='ATR-FTIR')
    b = Spectrum(other_x, _band(other_x, 1650, 15), technique='ATR-FTIR')
    assert a.similarity(b, region=(1600, 1700)) == pytest.approx(1.0, abs=1e-3)
    assert a.similarity(b) < 0.95
