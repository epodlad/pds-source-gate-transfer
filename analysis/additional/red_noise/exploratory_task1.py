"""Exploratory: matched EUVI streamer and outside strips, 2008-01-11 to 14.

Run: python exploratory_euvi.py --inputs inputs --out exploratory_results
Missing inputs are downloaded, SHA-256 verified. Requires Python 3.10+ and
numpy, scipy, matplotlib, pandas, Pillow. Times and gaps are fixed by the data.
No paper or frozen-program inputs are written. See the accompanying README.
"""
import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from PIL import Image
from scipy import signal

REPO = "https://github.com/epodlad/pds-source-gate-transfer"
RELEASE = REPO + "/releases/download/euvi-20080111-14-east-limb-v1/"
STATIC = ("https://raw.githubusercontent.com/epodlad/pds-source-gate-transfer/"
          "757dfb662520468e8c7c07ba57289363b7eaa8fe/recovery/euvi_east_20080111_14/")
FILES = {
    "euvi171_east_limb_diagnostic.npz": (RELEASE, "50d16e445650e03be4a06b85bfb2c02d78a28f1fbb77b53064f9515fe19dbe24"),
    "euvi195_east_limb_diagnostic.npz": (RELEASE, "060c53fc44fa02571a2668675b61e22bdc2a2f9493f236bf1a0924accd05d07d"),
    "path_171.csv": (RELEASE, "51ab639a62ce178bad5a1561702ed6a094bf4c8d9f726ef292493a4eccc76c1f"),
    "path_195.csv": (RELEASE, "320b12cbb5149a223d44e506db33df716ac6713ffa06233df87485135a17bb6c"),
    "euvi171_lower_resonator_test.png": (STATIC, "98e5fcf598e3156d1f8f29f7e88785f37e5539e525bdb0290f5c27610ef8b061"),
    "euvi195_lower_resonator_test.png": (STATIC, "0f537a60109878bfc57052a54c55784efeb1d86f26a0796be7e82897bfd38ec0"),
}
CHANNELS = (171, 195)
RADII = (1.10, 1.15, 1.20)
PERIODS = (45, 88, 128)
BANDWIDTHS = (.05, .10, .15)
FILTERS = ("Gaussian", "Butterworth")
PATHS = ("streamer", "outside_north")
COLORS = {"streamer": "#00706a", "outside_north": "#a44926"}
LABELS = {"streamer": "Streamer", "outside_north": "Outside, north"}
DT = 10.0  # min
SEED = 80409138


def verified_inputs(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for name, (base, expected) in FILES.items():
        path = folder / name
        if not path.exists():
            with urlopen(base + name, timeout=90) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Incorrect downloaded SHA-256: {name}")
            path.write_bytes(data)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Incorrect local SHA-256: {name}")


def geometry(folder):
    """Digitize only the outlines; the streamer centre is the archived CSV curve."""
    geometry_rows = []
    tick_r = np.arange(11, 18) / 10
    tick_y = [530.5, 450.5, 371.5, 292.5, 212.5, 133.5, 54.5]
    image_rows = np.rint(np.polyval(np.polyfit(tick_r, tick_y, 1), RADII)).astype(int)
    for wave, x0, x1 in [(171, 122.5, 1914.5), (195, 138.5, 1880.5)]:
        path = pd.read_csv(folder / f"path_{wave}.csv")
        rgb = np.asarray(Image.open(folder / f"euvi{wave}_lower_resonator_test.png").convert("RGB"))
        for radius, y in zip(RADII, image_rows):
            r, g, b = rgb[y].T
            x = np.arange(r.size)
            in_panel = (x > x0) & (x < x1)
            edge = []
            for color in [(r < 70) & (g > 180) & (b > 180),
                          (r < 80) & (g > 200) & (b < 80)]:
                pixels = x[in_panel & color]
                if not pixels.size or np.ptp(pixels) > 15:
                    raise ValueError(f"Ambiguous boundary at {wave} Å, {radius}")
                edge.append(100 + (np.median(pixels)-x0)*140/(x1-x0))
            center = np.interp(radius, path.radius_Rsun, path.code_angle_deg)
            if not edge[0] < center-2.5 < center+2.5 < edge[1]:
                raise ValueError("The nominal streamer strip is not inside the outline")
            geometry_rows.append(dict(wave_A=wave, radius_Rsun=radius, north_deg=edge[0],
                                      south_deg=edge[1], streamer_deg=center))
    geom = pd.DataFrame(geometry_rows)
    geom["outside_north_deg"] = geom.groupby("radius_Rsun")["north_deg"].transform("min") - 5
    return geom


def extract(folder, geom):
    result = {}
    for wave in CHANNELS:
        with np.load(folder / f"euvi{wave}_east_limb_diagnostic.npz") as cube:
            frames = cube["intensity_dn_per_s"]
            angles = cube["archived_code_angle_deg"]
            times = cube["time_utc"].astype("datetime64[ms]")
            minutes = (times-times[0])/np.timedelta64(1, "m")
            slots = np.rint(minutes/DT).astype(int)
            grid = np.arange(slots[-1]+1)
            if (np.max(np.abs(slots*DT-minutes)) > .01 or np.min(np.diff(slots)) < 1
                    or np.max(np.diff(slots)) > 2 or (len(times), len(grid)) != (358, 360)):
                raise ValueError("Unexpected cadence or gaps")
            for row in geom[geom.wave_A == wave].itertuples():
                j = np.flatnonzero(np.isclose(cube["radius_rsun"], row.radius_Rsun)).item()
                for path in PATHS:
                    center = getattr(row, path + "_deg")
                    sample_angles = center + np.linspace(-2.5, 2.5, 21)
                    if sample_angles.min() < angles[0] or sample_angles.max() > angles[-1]:
                        raise ValueError("Strip exceeds the cube's angular coverage")
                    measured = np.array([np.interp(sample_angles, angles, frame).mean()
                                         for frame in frames[:, j, :]])
                    if not np.all(np.isfinite(measured)):
                        raise ValueError("Nonfinite measured intensity")
                    filled = np.interp(grid, slots, measured)
                    result[wave, row.radius_Rsun, path] = dict(
                        mean=float(measured.mean()), series=signal.detrend(filled),
                        measured=np.isin(grid, slots), raw=filled, center=center,
                        start=str(times[0]), elapsed_h=grid*DT/60)
    return result


def surrogates(series, count, rng):
    observed = np.fft.rfft(series)
    spectra = np.empty((1+count, observed.size), dtype=complex)
    spectra[0] = observed
    spectra[1:, 0] = observed[0]
    spectra[1:, 1:-1] = abs(observed[1:-1]) * np.exp(
        1j*rng.uniform(0, 2*np.pi, size=(count, observed.size-2)))
    spectra[1:, -1] = observed[-1] * rng.choice([-1, 1], count)
    np.testing.assert_allclose(np.max(abs(abs(spectra)-abs(observed))), 0, atol=1e-8)
    return spectra


def transfer(freq, period, halfwidth, kind):
    f0 = 1/period
    if kind == "Gaussian":
        delta = (freq/f0 - 1)/halfwidth
        response = np.exp(-.5*np.log(2)*delta**2)
    else:
        sos = signal.butter(4, [f0*(1-halfwidth), f0*(1+halfwidth)],
                            btype="bandpass", fs=1/DT, output="sos")
        _, h = signal.sosfreqz(sos, worN=freq, fs=1/DT)
        response = abs(h)
    response[0] = 0
    return response


def persistence(filtered, period):
    # Exclude four cycles at each end. The lower quartile summarizes sustained amplitude.
    guard = int(np.ceil(4*period/DT))
    length = int(np.ceil(3*period/DT))
    interior = filtered[:, guard:-guard]
    sums = np.pad(np.cumsum(interior**2, axis=1), ((0, 0), (1, 0)))
    local_rms = np.sqrt(np.maximum(0, (sums[:, length:] - sums[:, :-length])/length))
    return np.quantile(local_rms, .25, axis=1)


def tail_p(values):
    observed = values[0]
    # Include mathematical ties despite FFT roundoff (especially for full-record RMS).
    tolerance = 1e-12*max(abs(observed), 1e-12)
    return (1 + np.count_nonzero(values[1:] >= observed-tolerance)) / len(values)


def holm(p):
    p = np.asarray(p)
    order = np.argsort(p)
    result = np.empty_like(p)
    result[order] = np.minimum(1, np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
    return result


def analyze(series, geometry_table, count):
    rows, reference = [], {}
    for (wave, radius, path), item in series.items():
        rng = np.random.default_rng([SEED, wave, int(round(radius*100)), PATHS.index(path)])
        spectra = surrogates(item["series"], count, rng)
        freq = np.fft.rfftfreq(len(item["series"]), DT)
        g = geometry_table[(geometry_table.wave_A == wave) &
                           (geometry_table.radius_Rsun == radius)].iloc[0]
        for period in PERIODS:
            for width in BANDWIDTHS:
                for kind in FILTERS:
                    response = transfer(freq, period, width, kind)
                    filtered = np.fft.irfft(spectra*response, n=len(item["series"]), axis=1)
                    rms = np.sqrt(np.mean(filtered**2, axis=1))
                    np.testing.assert_allclose(rms, rms[0], rtol=8e-13)
                    p_rms = tail_p(rms)
                    if p_rms != 1:
                        raise ArithmeticError("The conditional RMS test must tie")
                    amp = persistence(filtered, period)
                    lo, med, hi = np.quantile(amp[1:], [.025,.5,.975])
                    rows.append(dict(label="exploratory", channel_A=wave, path=path,
                                     height_Rsun=radius, band_min=period, filter=kind,
                                     half_bandwidth_pct_frequency=int(round(100*width)),
                                     band_rms_DN_s=rms[0], rms_pct_mean=100*rms[0]/item["mean"],
                                     p_band_rms=p_rms, persist_DN_s=amp[0],
                                     null_persist_q025_DN_s=lo, null_persist_median_DN_s=med,
                                     null_persist_q975_DN_s=hi, p_persist=tail_p(amp),
                                     n_surrogates=count, center_code_deg=item["center"],
                                     north_edge_code_deg=g.north_deg, south_edge_code_deg=g.south_deg,
                                     full_strip_width_deg=5.0, measured_slots=358, total_slots=360))
                    if width == .10 and kind == "Gaussian":
                        l, u = np.quantile(filtered[1:], [.025,.975], axis=0)
                        reference[wave, radius, path, period] = (filtered[0], l, u)
    data = pd.DataFrame(rows)
    keys = ["channel_A", "path", "height_Rsun", "band_min"]
    groups = data.groupby(keys)["p_persist"].max().rename("p_persist_all6").reset_index()
    groups["p_persist_all6_holm36"] = holm(groups.p_persist_all6)
    groups["stable_persistence"] = np.where(groups.p_persist_all6_holm36 < .05, "yes", "no")
    groups["stable_band_rms"] = "no"
    return data.merge(groups, on=keys, validate="many_to_one"), reference


def spectrum_plot(series, out):
    with PdfPages(out / "exploratory_spectra.pdf") as pdf:
        for zoom in (True, False):
            xlim = (30,180) if zoom else (20,3600)
            fig, axes = plt.subplots(3, 2, figsize=(11.5, 9.0), sharex=True, sharey="row")
            fig.subplots_adjust(left=.095, right=.97, top=.87, bottom=.12, hspace=.25, wspace=.12)
            fig.suptitle("Brightness spectra on and outside the streamer", x=.095, y=.98,
                         ha="left", fontsize=18, fontweight="bold")
            fig.text(.095, .925, "Exploratory  |  STEREO-A / SECCHI EUVI  |  11–14 January 2008  |  " + ("Target periods" if zoom else "Full spectrum"),
                     color="#3f4e54", fontsize=11)
            for i, radius in enumerate(RADII):
                for j, wave in enumerate(CHANNELS):
                    ax = axes[i,j]
                    for period in PERIODS:
                        ax.axvspan(period/1.10, period/.90, color="#eae6d9", alpha=.78, lw=0)
                        ax.axvline(period, color="#a09273", lw=.65, dashes=(2,3))
                    for path in PATHS:
                        v = series[wave, radius, path]["series"]
                        f, power = signal.periodogram(v, fs=1000/(DT*60), detrend=False, scaling="density")
                        period_grid = (1000/60)/f[1:]
                        keep = (period_grid >= xlim[0]) & (period_grid <= xlim[1])
                        ax.loglog(period_grid[keep], power[1:][keep], color=COLORS[path], lw=.92,
                                  marker="." if zoom else None, ms=2.2, label=LABELS[path])
                    ax.set_title(f"{wave} Å    ·    {radius:.2f} "+r"$R_\odot$", loc="left", fontsize=11)
                    ax.grid(axis="y", alpha=.18)
                    ax.set_xlim(*xlim)
                    if j == 0:
                        ax.set_ylabel(r"PSD [(DN/s)$^2$/mHz]")
                    if i == 2:
                        ax.set_xlabel("Period [min]")
                        ticks = [30,45,60,88,128,180] if zoom else [20,45,88,128,300,1000,3600]
                        ax.set_xticks(ticks, [str(t) for t in ticks], fontsize=8)
                        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            handles = [Line2D([], [], color=COLORS[p], lw=2, label=LABELS[p]) for p in PATHS]
            handles += [Patch(facecolor="#eae6d9", label="45, 88, 128 min (±10% in frequency)")]
            fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(.98,.923), ncol=3, frameon=False, fontsize=9)
            fig.text(.095,.034,"One-sided periodograms of detrended 60 h series. The random-phase surrogates have exactly these same spectra.", fontsize=9)
            pdf.savefig(fig)
            plt.close(fig)


def series_plot(series, reference, out):
    with PdfPages(out / "exploratory_filtered_series.pdf") as pdf:
        for wave in CHANNELS:
            for radius in RADII:
                fig, axes = plt.subplots(3, 2, figsize=(11.5, 8.3), sharex=True, sharey="row")
                fig.subplots_adjust(left=.087, right=.97, top=.835, bottom=.13, hspace=.26, wspace=.10)
                fig.suptitle(f"Filtered brightness at {radius:.2f} "+r"$R_\odot$"+f"  ·  EUVI {wave} Å",
                             x=.087, y=.97, ha="left", fontsize=18, fontweight="bold")
                fig.text(.087,.902,"Exploratory  |  11–14 January 2008  |  Gaussian filter, ±10% in frequency",
                         color="#3f4e54", fontsize=10)
                for i, period in enumerate(PERIODS):
                    for j, path in enumerate(PATHS):
                        ax = axes[i,j]
                        item = series[wave, radius, path]
                        h = item["elapsed_h"]
                        obs, lo, hi = reference[wave,radius,path,period]
                        ax.fill_between(h, lo, hi, color="#dee5ec", lw=0)
                        ax.axhline(0, color="#7d8c93", lw=.5)
                        edge = int(np.ceil(4*period/DT))
                        for a,b in [(h[0],h[edge]),(h[-1-edge],h[-1])]:
                            ax.axvspan(a,b,color="#f7e9c9",alpha=.46,lw=0)
                        ax.plot(h,obs,color=COLORS[path],lw=.95)
                        if i==0:
                            ax.set_title(LABELS[path],loc="left", fontsize=12, color=COLORS[path])
                        if j==0:
                            ax.set_ylabel(f"{period} min\nDN/s")
                        ax.set_xlim(0,60)
                        ax.set_xticks(np.arange(0,61,12))
                        if i==2:
                            ax.set_xlabel(f"Hours after {item['start'][11:19]} UT, 11 Jan")
                        ax.grid(axis="y", alpha=.13)
                fig.text(.087,.052,"Grey: pointwise 95% random-phase envelope. Gold: ends excluded from the persistence test. Individual crossings are not detections.",fontsize=9)
                pdf.savefig(fig)
                plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=Path("inputs"))
    parser.add_argument("--out", type=Path, default=Path("exploratory_results"))
    parser.add_argument("--surrogates", type=int, default=4095)
    args = parser.parse_args()
    if args.surrogates < 1000:
        parser.error("Use at least 1,000 surrogates")
    verified_inputs(args.inputs)
    args.out.mkdir(parents=True, exist_ok=True)
    geom = geometry(args.inputs)
    series = extract(args.inputs, geom)
    data, reference = analyze(series, geom, args.surrogates)
    data.to_csv(args.out / "exploratory_band_amplitudes.csv", index=False, float_format="%.11g")
    spectrum_plot(series, args.out)
    series_plot(series, reference, args.out)
    print(geom.to_string(index=False))
    print("Wrote", len(data), "settings for", len(series), "series.")


if __name__ == "__main__":
    main()
