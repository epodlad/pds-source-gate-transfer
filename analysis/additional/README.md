# Additional analyses for Paper II

These analyses are reported in Paper II as additional or exploratory. They are separate from the frozen programs in `analysis/frozen_programs/`, which are unchanged. The folders below give the inputs, the calculation and its expected result. The Appendix A.3 simulation uses a fixed random seed.

| Folder | Paper II result | Run | Expected |
|---|---|---|---|
| `phase_cusp/` | Phase test with the cusp height (2.5 solar radii) as reference | `python -I phase_test.py "$A/cor1a_level0_fitpol_sector_15min.npz" "$W/results/cusp_phase.json"`; key `2.5_(80, 130)` | Global p = 0.602 (80–130 min) and 0.611 (70–140 min) |
| `streamer_diagnostics/` | EUVI 195/171 temperature; spectra of node activity | See its README | 1.37 and 1.57 MK at 1.15 solar radii; no node spectrum survives 84 comparisons |
| `red_noise/` | Base rhythm against a smooth red-noise background | `python exploratory_peak_test.py --inputs inputs --out exploratory_results --jobs 2` | Local peaks near 42, 88 and 128 min; none globally significant (30–180 min search) |
| `appendix_a3/` | Appendix A.3, detection power of the phase test | `python -I power_check.py` | Threshold 0.3753; fractions 0.810, 0.456, 0.149, 0.055 |
| [node_passage/](node_passage/README.md) | Passage across the four event-9 nodes | From that folder run `python passage.py` and `python plot_passage.py` | The joint full-chain score is matched or exceeded in 94/131 shifted windows (76/106 excluding overlap). A common passing track remains unresolved. |
