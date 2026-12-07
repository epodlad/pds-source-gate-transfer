# Rebuild the figures in Paper II

**Figure 1.** Schematic of the physical picture; its labels give values from the paper. Figures 2–11 are drawn with Python and Matplotlib. NumPy and SciPy handle numerical arrays, Pillow reads image rasters and PyMuPDF reads the original vector geometry and checks the finished PDFs.

From the repository root, using Python 3.12:

```bash
python -m pip install -r analysis/figures/requirements.txt
python analysis/figures/code/build.py
```

The PDFs are written to `analysis/figures/figures/`. The builder checks page sizes, embedded fonts, minimum font size and absence of PDF document or XMP metadata. See `checks/verification.csv` for the results and `checks/radial_x_profiles.csv` for the Fig. 5 profiles. To draw one figure, run its script directly. The table names files in `inputs/` unless a repository path is given.

| Figure | Script | Input files | What is plotted |
|---|---|---|---|
| 1 | No script supplied | None | Physical picture and an illustrative transport model |
| 2 | `code/fig02.py` | `archived_exposures.csv`, `archived_phase_summary.json` | A and D include sketches. B–C use the 21 archived COR2 peaks. D reports the archived measurement separately. |
| 3 | `code/fig03.py` | `observing_path.pdf` | The two original brightness rasters and vector paths for EUVI and COR1, with their coordinate scales. |
| 4 | `code/fig04.py` | `height_power_ratio.csv`, `fig3_power_spectra.csv`, `stroke_171_spectra.csv` | A evaluates the radial cutoff equation. B plots the two saved height-ratio curves. C–D show the EUVI Fourier spectra. |
| 5 | `code/fig05.py`, `code/x_contrast.py` | [Maps](../../data/two_event_maps.npz), [fit results](../../data/spatial_expanding_results.json) | Model-aligned COR1 Level 0.5 fitpol maps and radial contrast profiles. Each fitted score is checked against the archive. |
| 6 | `code/fig06.py` | [Width results](../../data/spatial_expanding_results.json), `sequence_grid.json` | Probabilities for the three width laws and counts of 0, 0 and 2 out of 131 shifted pairs. |
| 7 | `code/fig07.py` | `x_series.csv` | Native-pixel X contrast in the 28 event-9 frames at the two indicated radii. |
| 8 | `code/fig08.py` | `wispr_camera_images.pdf`, `wispr_e7_vertex_metrics.json` | Nozzle sketches, three WISPR-I camera images with fitted rays, and their pairwise intersections. |
| 9 | `code/fig09.py` | `fig08_front_peaks.pdf`, `front_summary.json`, `fig8_displayed_endpoints.csv` | Native-pixel COR1 maps and two displayed brightness traces. The projected speed is 19.325 km/s if the three peaks trace one front. |
| 10 | `code/fig10.py` | `method_train_1col.pdf` | The original method schematic. Arrows measure time intervals. Table 5 counts peaks matched in radius. |
| 11 | `code/fig11.py` | `method_xcross_1col.pdf` | The fixed schematic example, X template and comparison strips. |

## Where the numbers come from

To regenerate the seven plotting tables derived directly from the release, download `revision_code_and_tables.zip` and `euvi171_lower_resonator_results.json` into one directory. Run `python analysis/figures/code/prepare_release_inputs.py /path/to/assets /path/to/output`. It checks both source digests and writes the catalog, phase summary, native contrast and front files, both spectrum tables and the WISPR intersection table.

- The [data-cubes release](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/data-cubes-20080111-14-v1) contains `revision_code_and_tables.zip`. Its `AAS80409_revision/cor2_recovery/results/` supplies the exposure catalog. The four fields in the phase summary come from the `brightness_1.10_1.20R` row of the release file `euvi171_lower_resonator_results.json`. The individual historical EUVI phases are unavailable.
- The same ZIP supplies the Fig. 4 EUVI time series in `EUVI_path_sensitivity/results/stroke_171_timeseries.csv`. Following `stroke_scan.summarize`, put the 358 times on the 360-slot, 10-minute grid by linear interpolation and discard the first slot. For each of the 18 resulting series use a Hann-window periodogram with linear detrending and sampling frequency 0.1 per minute. The nonzero bins are saved in `fig3_power_spectra.csv`. The renderer checks the maximum in 80–130 min at each of the nine positions against `stroke_171_spectra.csv`. The six height ratios in panel B were read from the two earlier vector curves using their vertical scale.
- The Fig. 5 helper uses the area scaling, Gaussian arm sampling, sidebands and minimum contrast of the two arms from the [frozen spatial-expansion program](../frozen_programs/analyze_spatially_expanding_ridge_20080113.py). The angular mask and sampling constants come from the [event-9 program](../frozen_programs/analyze_event09_2d_xfront_20080113.py). The Fig. 6 grid records the offsets, anchor jitter and speed interval of the frozen timing analysis.
- The native-pixel tables `x_series.csv` and `front_summary.json` come from `cor1_l0/expected/` in the release ZIP. Fig. 9 uses the two 28-point vector traces at 2.15 and 2.25 solar radii. These agree with the corresponding [native COR1 samples](../additional/node_passage/inputs/native_maps.npz) to within 0.000004 in standardized brightness.
- The WISPR intersection coordinates come from the `wispr` rows of `AAS80409_revision/nozzle_test/fan_checks/archived_geometry.json` in the release ZIP. The projected intersections and their componentwise median use detector pixels and the solar radius recorded for each exposure.
- The five one-page PDF inputs retain only the individual figure artwork used by these scripts. They preserve the detector rasters, registered paths, plotted scales or synthetic diagram coordinates needed for rendering. To repeat the measurements from mission data, use the [reduction instructions](../../REPRODUCIBILITY.md).

The results and their uncertainty are listed in the [result index](../../RESULTS.md). PDF bytes and text placement can vary with font files and rendering software.
