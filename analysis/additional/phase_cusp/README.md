# Phase test with the cusp height as reference (additional analysis)

Input: `cor1a_level0_fitpol_sector_15min.npz` from the release `data-cubes-20080111-14-v1`
(SHA-256 6e95e152e1a8eae7df1f020a08b75db5e3897a89bf515c76b37a20cbf2e9449a).

Reference series: COR1-A total brightness, mean over PA 177-183 deg, at 1.8, 2.0, 2.25, 2.5 (cusp) and 2.75 R_sun;
6-h running-mean detrending; FFT band 70-140 or 80-130 min; Hilbert phase.
Events: the 12 strongest outer peaks at 3 R_sun (frozen table all12_events.csv).
Statistic: length R of the mean phase vector at t - delay, delay 0-360 min (15-min steps);
global p from 2000 circular shifts of the reference phase, maximized over the same delays.

Result: no preferred phase from any reference height. At the cusp (2.5 R_sun): 80-130 min band, Rmax=0.412, global p=0.602 (value quoted in the paper); 70-140 min band, Rmax=0.517, global p=0.611. Both p values include the search over 25 delays (0-360 min, step 15 min).
Positive control at 3.0 R_sun, delay 0: R=0.58, p=0.018.

Run: `python -I phase_test.py cor1a_level0_fitpol_sector_15min.npz [output.json]` ; `python -I control.py cor1a_level0_fitpol_sector_15min.npz`
