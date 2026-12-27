# A Coronal Clock for Periodic Density Structures in the Solar Wind

Periodic density structures (PDS) in the slow solar wind can pass a fixed point at intervals of about 90 or 120 min. What sets this interval? We test whether a periodic signal at the base of a streamer can time their release. Paper II follows a streamer observed by STEREO-A on 11–14 January 2008. We ask whether the density peaks seen by COR2 at three solar radii arrive at a preferred phase of the EUVI brightness variation at the base, after allowing for travel time. Between these heights, we use COR1 images to measure front motion and look for crossing fronts that could mark standing shocks.

## Start here

Download the code and data for the revised paper: [Zenodo v1.5](https://doi.org/10.5281/zenodo.24953787).

The original submission is preserved in the [version 1.0.0 source](https://github.com/epodlad/pds-source-gate-transfer/tree/v1.0.0) and its software DOI. For the revised paper, use the programs and tables in this checkout and the data releases below. All 13 frozen programs are byte-identical to commit `ac647082f39b49408435d2980985379d9e93d4b5`. Eight of them are replayed in the COR1 release check. The top-level `checksums.sha256` is a historical file inventory. For current checks, follow [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

| Figure or result in the revised paper | Script or instructions | Scientific input |
|---|---|---|
| Fig. 1, physical picture | Schematic of the physical picture; its labels give values from the paper. | Figure 1 caption |
| Figs. 2–4, experiment, path and basal spectra | [Figure scripts and input table](analysis/figures/README.md) | COR2 peak catalog, archived phase summary, EUVI brightness and COR1 sampling path |
| Figs. 5–7, crossing fronts, width and native frames | [Figure scripts](analysis/figures/README.md) and [frozen replay](REPRODUCIBILITY.md) | COR1 Level 0.5 fitpol maps for Figs. 5–6 and native-pixel contrast for Fig. 7 |
| Figs. 8–9, ray geometry and front speed | [Figure scripts](analysis/figures/README.md) | WISPR-I ray fits and COR1 native-pixel tracks |
| Figs. 10–11, method schematics | [Figure scripts](analysis/figures/README.md) | Saved schematic geometry and the fixed example in Fig. 11 |
| Table 5 and quantitative results | [Result index](RESULTS.md) and [reproduction commands](REPRODUCIBILITY.md) | [12-event table](data/all12_events.csv) and [release inputs](data/cor1-release/input_paths.json) |
| Five exploratory tests | [Code, inputs and reference results](analysis/additional/README.md) | EUVI temperature, COR1 node spectra, basal red noise, cusp phase and [native-frame node passage](analysis/additional/node_passage/README.md) |

## Observations

| Input | Measurements |
|---|---|
| EUVI 171 and 195 Å | East-limb brightness and path sensitivity. The additional temperature test combines both channels. |
| COR1 L0/seq, nearest native detector pixel | Frame-by-frame X contrast and projected front speed. Each of the 352 triplets has three polarizer exposures. |
| COR1 L0/seq, bilinearly sampled `fitpol` sector | Event maps, radial peak matching, frozen node timing and additional cusp-phase test. Both reductions start from SECCHI Level 0.5 exposures. COR1 Level 1 was used only for comparison. |
| COR2 | 21 archived peak times at 3 solar radii, including the 12 strongest events. Public COR2 images also support an independently defined detection score. |
| Helioviewer COR1-A, source 28 | Reconstruction of eight arrays in the historical transport map from uncalibrated 8-bit total brightness. |
| WISPR-I, LASCO and COR2 | Projected ray geometry. The three WISPR-I exposures in Figure 8 come from the Level 3 archive on 18 January 2021. |

Mission data are available for [EUVI](https://doi.org/10.48322/260z-fs61), [COR1](https://doi.org/10.48322/9fer-5m90), [COR2](https://doi.org/10.48322/qfy4-7q03) and [WISPR-I](https://wispr.nrl.navy.mil/data/rel/fits/L3/orbit07/20210118/).

For the LASCO/COR2 ray comparison on 13 November 2012 (14:00–22:00 UT), the [LASCO C2 archive](https://lasco-www.nrl.navy.mil/lz/level_05/121113/c2/) holds the images. Its [exposure list](https://lasco-www.nrl.navy.mil/lz/level_05/121113/c2/img_hdr.txt) gives the FITS filename and time for each frame. The [revision ZIP](https://github.com/epodlad/pds-source-gate-transfer/releases/download/data-cubes-20080111-14-v1/revision_code_and_tables.zip) includes the fitted positions in `AAS80409_revision/nozzle_test/fan_checks/archived_geometry.json`. The exact LASCO exposure used for the fit is undocumented.

## Releases

- The [COR1 and analysis release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/data-cubes-20080111-14-v1) contains derived cubes, event maps, reference results and a revision ZIP with image-processing code and tables.
- The [EUVI FITS release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/euvi-20080111-14-reconstruction-v1) includes six FITS archives and a manifest of 716 exposures. Use the [east-limb release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/euvi-20080111-14-east-limb-v1) for the registered streamer paths and diagnostic cubes. [Zenodo v1.5](https://doi.org/10.5281/zenodo.24953787) also contains the derived EUVI cubes from both releases and the east-limb paths and brightness series, without the raw FITS exposures.
- Cite the [software version](https://doi.org/10.5281/zenodo.22087646) and the [derived-data version](https://doi.org/10.5281/zenodo.24953787). Each distribution has its own file inventory and checksums.

The archived EUVI result gives a phase-vector length of 0.066 for 21 arrivals at a delay of 107.3 min, with circular-shift p = 0.911. The original numerical phase series, the original continuous COR2 detection score and the original COR2 download site are unavailable. The input and result tables identify which quantities can be recalculated from exposures and which can be checked against archived values.

