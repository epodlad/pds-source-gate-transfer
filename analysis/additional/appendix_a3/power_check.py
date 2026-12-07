"""Appendix A.3: detection power of the phase test for 21 independent arrivals.

Gaussian travel-time scatter (in units of the period) versus a uniform-phase null.
Prints the 95th-percentile threshold of the phase-vector length and the
fraction of simulated sets above it. Seed 20261205, 500,000 sets per case.
Expected: threshold 0.3753; fractions 0.810, 0.456, 0.149, 0.055.
"""
import numpy as np

rng = np.random.default_rng(20261205)


def lengths(spread):
    out = []
    for _ in range(50):
        shape = (10000, 21)
        x = (rng.uniform(-np.pi, np.pi, shape) if spread is None
             else rng.normal(0, 2 * np.pi * spread, shape))
        out.append(np.hypot(np.cos(x).mean(axis=1), np.sin(x).mean(axis=1)))
    return np.concatenate(out)


threshold = np.quantile(lengths(None), .95)
print(f"threshold {threshold:.4f}")
for spread in (.20, .24, .30, .40):
    print(f"sigma/P = {spread:.2f}: detection fraction {(lengths(spread) > threshold).mean():.5f}")
