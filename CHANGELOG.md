# Changelog

Releases are on PyPI as `spectroscopy`. Numbering starts at 0.20.0; see
`packaging/RELEASING.md` for why.

## 0.21.0 (2026-12-02)

From the first real analysis run on 0.20.0, an ATR-FTIR study of drying
peptidoglycan and AglQ films.

### New
- `subtract_reference(ref, factor='fit', region=...)` fits the scale factor by
  least squares, with an optional polynomial baseline (`baseline_order=1`).
  The factor, its standard error, the region and the residual are recorded in
  the history. On a collection, each spectrum gets its own factor.
- `SpectrumCollection` accepts `c[mask]` and `c[[i, j]]`, and has `take()`.
- `Spectrum.with_y(y, step)` wraps a y array you computed yourself and records
  a step in the history.
- `level(region)` subtracts the mean over a band-free range, e.g. before NMF on
  ATR spectra, which can be slightly negative.
- `band_height(centre, baseline=(low, high), search=...)` and
  `band_area(low, high)`, plus `SpectrumCollection.band_trace('height'|'area',
  ...)` returning values against the collection's parameter.
- `Spectrum.similarity(other, region=, method='correlation'|'overlap',
  derivative=0|2)`.

### Fixed
- `als_baseline` no longer raises `SparseEfficiencyWarning` on every call.
- `plot_collection` and `stack` draw solid lines when you pass `colors=`.
- Second-derivative peak finding no longer reports the artefact half a window
  in from each end of a cropped spectrum.
- `from_ftir` caps its default derivative window at 12 cm⁻¹, so 2 cm⁻¹ data no
  longer triggers the window warning on every fit. The warning text now says
  what it tests.
- NMF defaults to `max_iter=10000`. Estimator options are passed through and
  now documented.
- `__version__` from a git checkout reads `0.0.0+git.<describe>`, not
  `0.0.0+unknown`.
- The `Spectrum.clip` deprecation warning says it is not `numpy.clip`.

## 0.20.0 (2026-11-24)

First release on PyPI under the name `spectroscopy`. `from_ftir` warns on every
call that it is experimental.
