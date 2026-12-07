# Does a structure cross the four nodes of event 9?

**Exploratory result.** Brightenings occur between the nodes, but the native frames do not resolve a common outward ridge in tB and pB. The best joint full-chain track was matched or exceeded in 94 of 131 shifted windows. Omitting all controls that share event frames gives 76 of 106. Localized brightenings at all four sites were matched or exceeded in 21 of 131 windows. These data do not distinguish passage from pulsing in place.

| Search | Controls at least as strong | Rank (k+1)/132 |
|---|---:|---:|
| Full chain, tB | 55/131 | 0.424 |
| Full chain, pB | 85/131 | 0.652 |
| Full chain, same track in both proxies | 94/131 | 0.720 |
| Best adjacent link in both proxies, searching all three links in each control | 89/131 | 0.682 |
| Fixed path through the four frozen BFF times, both proxies | 102/131 | 0.780 |
| Four localized brightenings, both proxies | 21/131 | 0.167 |

In the middle third of each successive gap, the largest tB changes occur at 09:50, 14:50 and 11:50 UT. The pB maxima occur at 09:35, 09:50 and 12:20 UT. These are independently measured window maxima. They do not identify a common feature. The best complete trial slopes were 69 km/s in tB, 77 km/s in pB and 34 km/s jointly. No speed cleared the control threshold. A physical speed and its uncertainty are therefore unconstrained. Cadence-only ranges for individual trial slopes are provided in the JSON.

## Data and test

The 28 event frames run from 08:50 to 15:35 UT on 13 January 2008. All 1,056 original COR1-A L0/seq FITS files (352 polarizer triplets, including controls and padding) matched the release checksums. The native-grid reduction reproduced all 112 archived event-9 X-contrast values and the Fig. 9 front reference strength. Circles show native X maxima. Diamonds show separately derived BFF times. The inclined dashed line is the best joint trial.

Following Fig. 9, average across ±2.5° of the streamer path, take a three-bin radial median, subtract the value four frames earlier and divide by 1.4826 times the temporal MAD of differences in the 240-frame core. Search trial starts every 5 min and projected speeds from 20 to 100 km/s. The 405 min between the first and last samples permits full-chain trials from 31 km/s. Each adjacent link admits the entire speed range.

A track must brighten at the nodes and through three successive bands in every gap. Its score is the weakest band-averaged brightness change or excess over the ±30 min temporal shoulders, across both proxies. Each control repeats the entire search using the early, event-9 anchor of one archived pair. The localized test allows each node its own time and compares it with both radial flanks. Full scoring details are in the opening documentation of `passage.py`.

The controls overlap and event 9 was chosen after the 12-event scan. Ranks describe this record. The cadence, line-of-sight blending, weak contrast and variable speed can hide a passage. The localized test does not measure a pulsation period.

## Reproduce

Run `python passage.py` and `python plot_passage.py` in this directory (NumPy, Matplotlib, PyMuPDF). The compact native maps and timing marks are in `inputs/`. The PDF, event scores, 131 control rows and independent band maxima are in `results/`.

To rebuild the inputs from FITS, follow the release's native COR1 instructions through `reduce_native.py`, then run:

```sh
python prepare_inputs.py PATH/cor1_l0 PATH/spatial_expanding_pair_null.csv PATH/pds_20080113_node_activation_order_results_no_BH.json
```

[Release and reduction code](https://github.com/epodlad/pds-source-gate-transfer/releases/tag/data-cubes-20080111-14-v1) · [Archived time-shift pairs](https://raw.githubusercontent.com/epodlad/pds-source-gate-transfer/757dfb662520468e8c7c07ba57289363b7eaa8fe/data/spatial_expanding_pair_null.csv) · [Mission FITS](https://stereo-ssc.nascom.nasa.gov/pub/ins_data/secchi/L0/a/seq/cor1/)
