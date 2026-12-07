# Reproducing the Paper II measurements

The commands below use Bash, Python 3.12 and a fresh output directory. Sections 1–7 use the published code, data cubes and tables. The last section identifies additional calculations and their inputs. [The result index](RESULTS.md) gives the expected values. [The figure index](figures/README.md) lists the scientific inputs for each panel.

## 1. Set up a working copy

```bash
git clone https://github.com/epodlad/pds-source-gate-transfer.git
cd pds-source-gate-transfer
R=$(pwd)
W=$(mktemp -d)
A="$W/assets"
mkdir -p "$A" "$W/results"
python3.12 -m venv "$W/venv"
source "$W/venv/bin/activate"
python -m pip install -r "$R/requirements.txt"
python -m pip install numpy==2.3.5 scipy==1.17.0 matplotlib==3.10.8 requests
python "$R/tests/validate_archive.py"
```

The audited source commit is `ac647082f39b49408435d2980985379d9e93d4b5`. An archived run can use a separate checkout at that commit. Check the original 13 program digests and the set of filenames before running them.

```bash
git -C "$R" show ac647082f39b49408435d2980985379d9e93d4b5:checksums.sha256   | awk '$2 ~ /^\.\/analysis\/frozen_programs\//' > "$W/frozen.sha256"
test "$(wc -l < "$W/frozen.sha256")" -eq 13
(cd "$R" && sha256sum --check "$W/frozen.sha256")
git -C "$R" diff --exit-code ac647082f39b49408435d2980985379d9e93d4b5 HEAD -- analysis/frozen_programs
```

Download the public GitHub release assets with `gh release download data-cubes-20080111-14-v1 --repo epodlad/pds-source-gate-transfer --dir "$A"`. The browser download page is an alternative. Unauthenticated downloads from the public API are also possible.

```bash
(cd "$A" && sha256sum --check "$R/data/cor1-release/github_checksums.sha256")
unzip -q "$A/revision_code_and_tables.zip" -d "$W/revision"
U="$W/revision/EUVI_path_sensitivity"
N="$W/revision/cor1_l0"
C="$W/revision/AAS80409_revision/cor2_recovery"
```

For Zenodo v1.3 (24604508), use `data/cor1-release/zenodo_checksums.sha256` to check all 65 downloads. Keep the two distributions in separate directories. Source archives and several packaging files differ. Use the named version DOI to retrieve a particular release. The concept DOI resolves to the current version.

For [Zenodo v1.5 (24953787)](https://doi.org/10.5281/zenodo.24953787), run `md5sum` on each of the 67 downloads and compare the result with the MD5 listed for that file. The v1.3 list covers 64 unchanged files in v1.5. The v1.5 file list includes the repository ZIP. The record description gives its Git commit. To check the two new EUVI archives, extract `euvi-east-limb-v1_assets.zip` and `euvi-reconstruction-v1_derived.zip` into separate directories and run `sha256sum --check SHA256SUMS.txt` in each.

## 2. Frozen COR1 results and control pairs

```bash
python "$R/analysis/reproduction/replay.py" "$A" "$W/full" --all
python "$R/analysis/reproduction/pair_counts.py"   "$R/data/spatial_expanding_pair_null.csv" "$A/pds_20080113_two_event_representation_pair_null.csv"
python "$R/analysis/reproduction/width_aeff.py" "$A" "$W/width"
```

The replay requires a new output directory. It stages the 12 mapped inputs, runs eight frozen programs and compares their output JSON with the references. The default without `--all` runs two programs. The repository contains 13 frozen programs in total. The tolerance for the JSON comparison is `atol=1e-10` and `rtol=1e-8`. The pair counts are 0, 0 and 2 out of 131 for the three width laws. The separate X-contrast count is 1 out of the same 131. Each empirical probability uses `(k+1)/132`.

```bash
python - "$A" <<'PY'
from pathlib import Path
import json, sys
d = json.loads((Path(sys.argv[1]) / "pds_20080113_node_activation_order_results_no_BH.json").read_text())
for event in ("event9", "event12"):
    print(event, d["fixed_candidates"][event]["nodes_rsun"])
    nodes = d["events"][event]["bff"]["nodes"]
    times = [row["activation_min_from_t0"] for row in nodes]
    print([round(b-a, 1) for a, b in zip(times, times[1:])])
PY
```

These are nominal template radii. The event-9 BFF intervals use model-aligned contrast maxima. Neither event met the complete sequence-quality criterion. Event 9 was identified after the 12-event scan.

## 3. Check Table 5 and the historical EUVI result

```bash
python - "$R" "$A" <<'PY'
from pathlib import Path
import csv, json, sys
root, assets = map(Path, sys.argv[1:])
with (root/"data/all12_events.csv").open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 12
for row in rows:
    counts = [round(144*float(row[k])-1) for k in
              ("strict_cell_stat_p_raw", "best_ridge_p_raw", "common_ridge_p_raw")]
    print(row["event_number"], row["strict_matched_peak_count"], counts)
d = json.loads((assets/"euvi171_lower_resonator_results.json").read_text())
r = next(row for row in d["metrics"] if row["metric"] == "brightness_1.10_1.20R")
for key in ("dominant_period_filter_matched_min", "p_red_noise_filter_matched",
            "q_BH_red_noise_filter_matched", "source_to_3R_delay_min",
            "phase_vector_R", "p_phase_circular_shift", "n_events"):
    print(key, r[key])
PY
```

For event 9 the three counts are 3, 69 and 36. For event 12 they are 14, 4 and 119. In the first statistic, peaks match in radius within 0.10 solar radii. Each event is compared with 143 control times. The three statistics measure radial peak count and regularity, the best path score, and the common path score.

The original narrow-strip values are 128.2143 min, band p = 0.027865, adjusted q = 0.334378, and phase-vector length 0.066414 for 21 arrivals at 107.25375 min (circular-shift p = 0.911111). This command reads the archived values. The exact numerical EUVI input series is unavailable. The digitized plotted curve and the east-limb FITS reconstruction have distinct provenance.

## 4. EUVI aperture and noise tests

To recompute the nine-position spectra and Appendix A.1 from the released brightness series:

```bash
PYTHONPATH="$U/code" python - "$A" "$W/results" <<'PY'
from pathlib import Path
import sys
from stroke_scan import summarize
a, out = map(Path,sys.argv[1:])
summarize(a/"stroke_171_timeseries.csv",out/"stroke_171_spectra.csv")
PY
python "$U/code/path_nulls.py" "$A/fits_path_timeseries.csv" "$W/results/fits_conditional_nulls.csv"
```

All nine `strip` entries give 87.56098 min. At 171 Å, `centreline_lower` gives 19,979 exceedances and `centreline_centre` gives 19,990 out of 20,000. The empirical probabilities include the observed sample in the numerator and denominator.

For a new extraction from all 716 EUVI exposures, download the six mission-FITS ZIP files and the two public eastern-path series. Supply the east-limb CSVs to `direct_fits_paths.py` alongside its path and frame manifests.

```bash
(cd "$W" && python "$U/code/fetch_fits.py")
gh release download euvi-20080111-14-east-limb-v1 --repo epodlad/pds-source-gate-transfer   --pattern 'east_brightness_*.csv' --dir "$U/inputs"
mkdir -p "$W/direct" "$W/stroke"
python "$U/code/direct_fits_paths.py" "$U/inputs" "$W/fits_zips" "$W/direct"
python "$U/code/stroke_scan.py" "$U/inputs" "$W/fits_zips" "$W/stroke"
python "$U/code/path_nulls.py" "$W/direct/fits_path_timeseries.csv" "$W/direct/conditional.csv"
```

The first EUVI release supplies the raw FITS archives. The later east-limb release supplies the geometry for this streamer. At 1.15 solar radii the primary phase analysis uses the original narrow strip. The wide-strip peak is a separate measurement.

## 5. Native COR1 exposures and independent COR2 detection

From the public SSC L0/seq archive, use 1,056 polarizer exposures. The initial geometric sampling uses the nearest pixel on each exposure. The 60-hour core contains 240 of the 352 triplets. The following commands download and hash the mission files, make the two proxies and run the fixed native-frame checks in the extracted ZIP.

```bash
(
  cd "$N"
  python fetch_cor1.py inputs --manifest raw_manifest.csv
  python reduce_native.py inputs raw_manifest.csv path_cor1.csv checks
  python compare_l0.py
  python extra_checks.py
  python overview.py . figures
  python plot_level0.py
)
```

Compare `checks/fits_sha256.csv` with `expected/fits_sha256.csv` by filename and SHA-256. Use `checks/x_series.csv` and `checks/x_summary.json` for the maximum in each 28-frame window. Use `checks/front_summary.json` for the three-peak measurement. The event-9 native maxima are 11:35, 14:20, 15:35 and 12:35 UT in order of nominal radius. A different sequence at 2.15, 2.20 and 2.25 solar radii peaks at 18:20, 18:50 and 19:20 UT. Its projected speed is 19.325 km/s if all three peaks trace one front. It occurs in two overlapping event windows and is counted once.

For the independent coronagraph catalog:

```bash
(
  cd "$C"
  mkdir -p rerun
  python archive.py fits-cache rerun/frames.csv
  python archive.py fits-cache rerun/padding.csv --padding
  python extract.py fits-cache rerun/frames.csv rerun/padding.csv rerun/sector.npz
  python compare.py rerun/sector.npz ../../COR1_height_recovery/source/ridge_onset_results.json rerun/frames.csv rerun/results
)
```

The original continuous COR2 score and its original download site are unavailable. The 21 peak times and their sampled scores survive. The repeat reduction uses public SSC images and an independently defined score. Its comparison to the original catalog is in `matching_counts.csv`.

## 6. Historical transport map, thermal cutoff and ray geometry

```bash
H="$W/hv"
D="results/pds_20080111_14_nonlinear"
mkdir -p "$H/$D"
cp "$R/analysis/frozen_programs/analyze_pds_nonlinear_transport_20080111_14.py" "$H/"
cp "$A/cor1a_hv_polar_sector_15min_reconstruction.npz" "$H/$D/cor1a_hv_polar_sector_15min.npz"
(cd "$H" && OPENBLAS_NUM_THREADS=1 python analyze_pds_nonlinear_transport_20080111_14.py)
python "$R/analysis/reproduction/compare_transport_maps.py"   "$A/pds_20080111_14_nonlinear_transport_maps.npz" "$H/$D/pds_20080111_14_nonlinear_transport_maps.npz"
PYTHONPATH="$U/code" python -c 'from pathlib import Path; import sys; from physical_checks import cutoff; cutoff(Path(sys.argv[1]))' "$W/results"
python "$W/revision/AAS80409_revision/nozzle_test/fan_checks/recheck.py"
```

All eight historical transport arrays should agree, including missing pixels. The two Helioviewer filenames in the GitHub release contain identical bytes. The original sector-cube checksum is unavailable. The X-front and node-order analyses use the separate Level-0 fitpol cube.

The cutoff is a model calculation using local gravity, temperature, mean particle mass and the ratio of specific heats. Select radius 1.15, inclination 0 and temperature 1.0 MK in `cutoff_grid.csv`. The result is 91.8 min. The ray check starts from archived intersections, and reproduces the projected WISPR offsets and spreads.

## 7. Appendix A.3 finite-sample check

The calculation draws independent Gaussian travel-time deviations for 21 arrivals. Set the detection threshold using independent uniform phases. The same code is in `analysis/additional/appendix_a3/power_check.py`. It uses 500,000 samples in each case and prints the threshold and four detection fractions. There are no observation files. Different seeds give slightly different final digits.

```bash
python - <<'PY'
import numpy as np
rng = np.random.default_rng(20261205)
def lengths(spread):
    out = []
    for _ in range(50):
        shape = (10000, 21)
        x = (rng.uniform(-np.pi, np.pi, shape) if spread is None
             else rng.normal(0, 2*np.pi*spread, shape))
        out.append(np.hypot(np.cos(x).mean(axis=1), np.sin(x).mean(axis=1)))
    return np.concatenate(out)
threshold = np.quantile(lengths(None), .95)
print(threshold)
for spread in (.20, .24, .30, .40):
    print(spread, (lengths(spread) > threshold).mean())
PY
```

Expected threshold 0.3753. Expected fractions are approximately 0.810, 0.456, 0.149 and 0.055. This is a power calculation for independent arrivals. The observed EUVI phase test described in step 3 of this guide uses circular shifts of the EUVI series.

## 8. Additional analyses

The additional analyses are in [`analysis/additional/`](analysis/additional/README.md). Each folder downloads its public inputs and checks their SHA-256 digests. They are separate from the frozen programs.

- **Temperature and node spectra.** From `analysis/additional/streamer_diagnostics/`: `python -m pip install -r requirements.txt`, `python code/fetch_inputs.py`, `python code/temperature.py`, `python code/background.py` and `OPENBLAS_NUM_THREADS=1 python code/nodes.py`. See `results/temperature_by_radius.csv` (T50) and `results/node_spectra.csv`. At 1.15 solar radii the total and flank-subtracted medians are 1.37 and 1.57 MK. No node spectrum survives the 84 comparisons.
- **Cusp phase.** From `analysis/additional/phase_cusp/`, run `python -I phase_test.py "$A/cor1a_level0_fitpol_sector_15min.npz" "$W/results/cusp_phase.json"` and read key `2.5_(80, 130)`. The input is the public fitpol cube and the times of the 12 strongest outer peaks are fixed. At 2.5 solar radii, the global p over delays of 0–360 min is 0.602 for the 80–130 min band and 0.611 for the 70–140 min band.
- **Basal red-noise test.** From `analysis/additional/red_noise/`: `python -m pip install -r requirements.txt` and `python exploratory_peak_test.py --inputs inputs --out exploratory_results --jobs 2`. The program downloads the east-limb cubes and paths and fits a smooth power-law-plus-white-noise background (Auchère et al. 2016), then searches 30–180 min. This statistic differs from the conditional AR(1) calculation in Appendix A.1. Local peaks appear near 42, 88 and 128 min (near 42 min at all three heights in the 171 Å streamer strip), but no peak is globally significant. `python verify_exploratory.py` runs the numerical checks.


## 9. Draw Figures 2–11 and check the node-passage result

From the repository root in a Python 3.12 environment:

```bash
python -m pip install -r analysis/figures/requirements.txt
python analysis/figures/code/build.py
(cd analysis/additional/node_passage && python passage.py && python plot_passage.py)
git diff --exit-code -- analysis/additional/node_passage/results/result.json analysis/additional/node_passage/results/controls.csv
```

The figure check writes the size, minimum text size, font embedding and metadata status of each PDF to `analysis/figures/checks/verification.csv`. The joint passage search finds 94 of 131 control windows at least as strong as event 9. [Figure inputs](analysis/figures/README.md) · [Passage test and input preparation](analysis/additional/node_passage/README.md)
