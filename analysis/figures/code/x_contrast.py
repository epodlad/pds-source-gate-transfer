"""Figure 5 scoring functions from the frozen spatial-expansion and event-9 programs.

Only the numerical functions are needed to draw the radial profiles.
"""
import numpy as np

PA_OFFSETS = np.arange(-12.0, 12.1, 1.0)
ARM_MASK = (np.abs(PA_OFFSETS) >= 2.0) & (np.abs(PA_OFFSETS) <= 8.0)
SIDEBAND_RSUN = 0.10
MIN_ARM_SAMPLES = 8
BASE_SIGMA_RSUN = 0.025
MAX_SIGMA_RSUN = 0.075
GAUSSIAN_U = np.linspace(-3.0, 3.0, 13)
GAUSSIAN_W = np.exp(-0.5 * GAUSSIAN_U**2)
pa_offsets = PA_OFFSETS


def area_ratio_at(radius, area):
    radius = np.asarray(radius, float)
    scheme = area["scheme"]
    if scheme == "fixed":
        return np.ones_like(radius)
    if scheme == "spherical":
        return np.square(radius / area["nodes"][0])
    ratio = np.interp(
        radius,
        area["nodes"],
        area["area_ratio"],
        left=area["area_ratio"][0],
        right=area["area_ratio"][-1],
    )
    spherical = np.square(radius / area["nodes"][0])
    return np.where(np.isfinite(ratio) & (ratio > 0), ratio, spherical)


def sigma_r_at(radius, area):
    ratio = np.maximum(area_ratio_at(radius, area), 1e-6)
    return np.clip(BASE_SIGMA_RSUN * np.sqrt(ratio), BASE_SIGMA_RSUN, MAX_SIGMA_RSUN)


def radial_sample(map2d, radii, targets, pa_indices):
    """Vectorized linear interpolation along radius at fixed PA indices."""
    targets = np.asarray(targets, float)
    pidx = np.broadcast_to(np.asarray(pa_indices, int), targets.shape)
    step = float(np.nanmedian(np.diff(radii)))
    position = (targets - radii[0]) / step
    valid = np.isfinite(position) & (position >= 0) & (position <= len(radii) - 1)
    lo_raw = np.floor(np.where(valid, position, 0.0)).astype(int)
    lo = np.clip(lo_raw, 0, len(radii) - 1)
    hi = np.clip(lo + 1, 0, len(radii) - 1)
    weight = position - lo_raw
    values = (1.0 - weight) * map2d[lo, pidx] + weight * map2d[hi, pidx]
    values[~valid] = np.nan
    return values


def gaussian_radial_mean(map2d, radii, centers, sigma, pa_indices):
    centers = np.asarray(centers, float)
    sigma = np.asarray(sigma, float)
    targets = centers[:, None] + sigma[:, None] * GAUSSIAN_U[None, :]
    pidx = np.broadcast_to(np.asarray(pa_indices, int)[:, None], targets.shape)
    values = radial_sample(map2d, radii, targets, pidx)
    weights = np.broadcast_to(GAUSSIAN_W[None, :], values.shape).copy()
    weights[~np.isfinite(values)] = 0.0
    denominator = np.sum(weights, axis=1)
    numerator = np.nansum(values * weights, axis=1)
    output = np.full(len(centers), np.nan)
    good = denominator > 0
    output[good] = numerator[good] / denominator[good]
    return output


def expanding_diagonal_response(map2d, radii, vertex, signed_slope, area):
    pa_indices = np.flatnonzero(ARM_MASK)
    q = PA_OFFSETS[pa_indices]
    target = float(vertex) + float(signed_slope) * q
    sigma = sigma_r_at(target, area)
    side_distance = np.maximum(SIDEBAND_RSUN, 3.0 * sigma)
    line = gaussian_radial_mean(map2d, radii, target, sigma, pa_indices)
    side_plus = gaussian_radial_mean(
        map2d, radii, target + side_distance, sigma, pa_indices
    )
    side_minus = gaussian_radial_mean(
        map2d, radii, target - side_distance, sigma, pa_indices
    )
    valid = np.isfinite(line) & np.isfinite(side_plus) & np.isfinite(side_minus)
    if np.sum(valid) < MIN_ARM_SAMPLES:
        return np.nan
    contrast = line[valid] - 0.5 * (side_plus[valid] + side_minus[valid])
    return float(np.mean(contrast))


def expanding_x_response(maps, radii, geometry_row, area):
    vertex = float(geometry_row["vertex_radius_rsun"])
    slope = float(geometry_row["absolute_slope_rsun_per_degree"])
    values = {}
    for product, map2d in maps.items():
        positive = expanding_diagonal_response(map2d, radii, vertex, slope, area)
        negative = expanding_diagonal_response(map2d, radii, vertex, -slope, area)
        values[product] = min(positive, negative) if (
            np.isfinite(positive) and np.isfinite(negative)
        ) else np.nan
    coherent = min(values.values()) if all(np.isfinite(list(values.values()))) else np.nan
    return values, coherent
