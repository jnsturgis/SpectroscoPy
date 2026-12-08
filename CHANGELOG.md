# Changelog

Releases are on PyPI as `spectroscopy`. Numbering starts at 0.20.0; see
`packaging/RELEASING.md` for why.

## 0.22.0 (2026-12-08)

### OPUS binary files
- Files with any numeric extension (`AglQ.0000`, as a repeated measurement
  names them) are recognised as OPUS by their content.
- A file processed inside OPUS (atmospheric compensation, subtraction) holds
  the spectrum twice. `spc.read` now returns the processed one, matching what
  OPUS displays and what a `.dpt` export usually holds, instead of refusing
  with "holds 2 spectra". `version='measured'` or `'all'` gets the others.
  `metadata['opus_version']` records which one you have.
- The x axis keeps the file's order, and the technique comes from the
  recorded accessory (`ATR-FTIR` for an ATR crystal), so a binary and its
  `.dpt` export give the same Spectrum.
- Fixed: the reference single channel was labelled `IgSm`; it is `ScRf`.
- Fixed: `opus_history` held the file's block directory, not OPUS's history.
  It is now OPUS's log, one entry per line.

### Documentation
- The `subtract_reference` example read the fitted factor from
  `history[-1].parameters`; the attribute is `history[-1].params`.
- The API reference now has a page for each file-format module
  (`spectroscopy.io.opus`, `.jcamp`, `.dpt`, `.csv`, `.spc`, `.spy`,
  `.table`), so reader options such as `read_opus`'s `version=` and `block=`
  are documented there.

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
