# Streamer diagnostics: EUVI temperature and node spectra

Additional analyses for Paper II. Use Python 3.12 and run from this folder.

```sh
python -m pip install -r requirements.txt
python code/fetch_inputs.py
OPENBLAS_NUM_THREADS=1 python code/temperature.py
OPENBLAS_NUM_THREADS=1 python code/background.py
OPENBLAS_NUM_THREADS=1 python code/systematics.py
OPENBLAS_NUM_THREADS=1 python code/nodes.py
```

`code/input_index.csv` gives the public URL, size and SHA-256 of each input. `fetch_inputs.py` checks the digests, unpacks a read-only copy of the frozen modules from the published release and unpacks the parsed headers of the 716 EUVI exposures (`code/headers.zip`). To read fresh headers from NASA, run `code/headers.py` with an empty `input/headers` folder. No raw exposure is redistributed.

- `temperature.py` writes the 195/171 temperature for 3,938 paired measurements. `background.py` repeats it after flank subtraction, with block-bootstrap intervals at 1.10, 1.15 and 1.20 solar radii. `systematics.py` varies the aperture and the relative response. At 1.15 solar radii the medians are 1.37 MK (total) and 1.57 MK (flank-subtracted); see `results/temperature_by_radius.csv`, column `T50`.
- `nodes.py` writes 21 seven-hour contrast curves and 84 band-level tests (`results/node_spectra.csv`). The strongest candidates are 43.5 min (event 9, 1.775 solar radii) and 84.5 min (event 12, 2.700 solar radii). None survives the correction for 84 comparisons.

The files in `results/` are reference outputs.
