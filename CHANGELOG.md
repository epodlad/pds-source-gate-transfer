# Changelog

## Unreleased — Paper II revision (AAS80409)

- Added `analysis/additional/`: the cusp phase test, EUVI temperature and node spectra, the basal red-noise test and the Appendix A.3 power check. These are the additional analyses reported in Paper II.
- Added Paper II documentation: `RESULTS.md`, `figures/README.md`, updated `README.md` and `REPRODUCIBILITY.md`.
- Updated `manuscript/data_availability.tex` to the Data and software section of the revised manuscript.
- The CI workflow checks the 13 frozen programs, the 66 release files and the replay of eight programs on each pull request.
- Frozen programs, release assets and history are unchanged.

## 1.0.0 — 2026-08-25

- Initial archived release of the PDS source-gate-transfer analysis code.
- Preserved all frozen scientific Python programs unchanged.
- Included compact scientific CSV, JSON, and NPZ data products.
- Added citation metadata, software documentation, data documentation, and validation checks.
- Added the `Pillow` dependency required by one archived analysis script.
- Added the BSD 3-Clause software license.
- No scientific algorithm, event selection, threshold, model grid, or frozen numerical result was changed.