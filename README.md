# A Coronal Clock for Periodic Density Structures in the Solar Wind

This repository supports Paper II, *A Coronal Clock for Periodic Density Structures in the Solar Wind: A Rhythm at the Streamer Base and Standing-Shock Candidates*. The study follows a streamer observed by STEREO-A on 11–14 January 2008. It compares EUVI brightness at the base with the arrival times of density peaks in COR2 and uses COR1 polarization sequences to measure front motion and crossing patterns.

## Start here

| To reproduce | Start with |
|---|---|
| The 12-event catalog and Table 5 | [Event table](data/all12_events.csv) |
| The COR1 event maps, frozen node-order test and shifted-pair controls | [Reproduction steps](REPRODUCIBILITY.md) and [input manifest](data/cor1-release/input_paths.json) |
| The EUVI periods, conditional noise test and historical phase result | [Reproduction steps](REPRODUCIBILITY.md) |
| Each figure, including schematics and observation panels | [Figure inputs and scripts](figures/README.md) |
| Additional tests: temperature, node spectra, red noise, cusp phase and Appendix A.3 | [Additional analyses](analysis/additional/README.md) |

## Observations

| Input | Measurements |
|---|---|
| EUVI 171 and 195 Å | East-limb brightness and path sensitivity. The additional temperature test combines both channels. |
| COR1 L0/seq, nearest native detector pixel | Frame-by-frame X contrast and projected front speed. Each of the 352 triplets has three polarizer exposures. |
| COR1 L0/seq, bilinearly sampled `fitpol` sector | Event maps, radial peak matching, frozen node timing and additional cusp-phase test. Both reductions start from SECCHI Level 0.5 exposures. COR1 Level 1 was used only for comparison. |
| COR2 | 21 archived peak times at 3 solar radii, including the 12 strongest events. Public COR2 images also support an independently defined detection score. |
| Helioviewer COR1-A, source 28 | Reconstruction of eight arrays in the historical transport map from uncalibrated 8-bit total brightness. |
| WISPR-I, LASCO and COR2 | Projected ray geometry. The three WISPR-I exposures in Figure 7 come from the Level 3 archive on 18 January 2021. |

Mission data are available for [EUVI](https://doi.org/10.48322/260z-fs61), [COR1](https://doi.org/10.48322/9fer-5m90), [COR2](https://doi.org/10.48322/qfy4-7q03) and [WISPR-I](https://wispr.nrl.navy.mil/data/rel/fits/L3/orbit07/20210118/).

## Releases

- The [COR1 and analysis release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/data-cubes-20080111-14-v1) contains derived cubes, event maps, reference results and a revision ZIP with image-processing code and tables.
- The [EUVI FITS release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/euvi-20080111-14-reconstruction-v1) includes six FITS archives and a manifest of 716 exposures. Use the [east-limb release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/euvi-20080111-14-east-limb-v1) for the registered streamer paths and diagnostic cubes.
- Cite the [software version](https://doi.org/10.5281/zenodo.22087646) and the [derived-data version](https://doi.org/10.5281/zenodo.24604508). Each distribution has its own file inventory and checksums.

The archived EUVI result gives a phase-vector length of 0.066 for 21 arrivals at a delay of 107.3 min, with circular-shift p = 0.911. The original numerical phase series, the original continuous COR2 detection score and the original COR2 download site are unavailable. The input and result tables identify which quantities can be recalculated from exposures and which can be checked against archived values.

