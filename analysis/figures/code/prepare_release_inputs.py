"""Rebuild compact plotting tables from the two published release assets."""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.signal import periodogram


def checked(assets, name, digest):
    data = (assets / name).read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {name}")
    return data


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_spectra(content, path):
    rows = list(csv.DictReader(io.StringIO(content.decode("utf-8"))))
    times = np.array([row["utc"] for row in rows], dtype="datetime64[ms]")
    slots = np.rint((times - times[0]) / np.timedelta64(10, "m")).astype(int)
    assert len(np.unique(slots)) == len(rows) == 358
    assert (slots[0], slots[-1]) == (0, 359)
    names = [f"{method}_{k}" for method in ("narrow", "strip") for k in range(9)]
    powers = []
    for name in names:
        values = [float(row[name]) for row in rows]
        regular = np.interp(np.arange(360), slots, values)[1:]
        frequencies, power = periodogram(regular, fs=0.1, window="hann", detrend="linear")
        powers.append(power[1:])
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["period_min", *names])
        writer.writerows(zip(1 / frequencies[1:], *powers))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assets", type=Path, help="directory with the public release downloads")
    parser.add_argument("output", type=Path, help="directory for the seven output tables")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    package = checked(args.assets, "revision_code_and_tables.zip",
                      "79ebf05bc1999a9bb08963690b4ffab589e7c1901a39cfaebde2bc5ede24ec45")
    summary = checked(args.assets, "euvi171_lower_resonator_results.json",
                      "a878708f61161413a90d585547475e892802c843490c5f4b8a5a769ccf49f2eb")
    row = next(r for r in json.loads(summary)["metrics"] if r["metric"] == "brightness_1.10_1.20R")
    fields = ("phase_vector_R", "p_phase_circular_shift", "source_to_3R_delay_min", "n_events")
    write_json(args.output / "archived_phase_summary.json", {key: row[key] for key in fields})
    with zipfile.ZipFile(io.BytesIO(package)) as archive:
        for member in ("AAS80409_revision/cor2_recovery/results/archived_exposures.csv",
                       "cor1_l0/expected/x_series.csv", "cor1_l0/expected/front_summary.json",
                       "EUVI_path_sensitivity/results/stroke_171_spectra.csv"):
            (args.output / Path(member).name).write_bytes(archive.read(member))
        write_spectra(archive.read("EUVI_path_sensitivity/results/stroke_171_timeseries.csv"),
                      args.output / "fig3_power_spectra.csv")
        records = json.loads(archive.read("AAS80409_revision/nozzle_test/fan_checks/archived_geometry.json"))
        frames = []
        for frame in records["wispr"]:
            points = frame["pair_xy"]
            frames.append({
                "n_rays": frame["n_rays"], "sun_pixel": frame["sun_pixel"],
                "solar_radius_pix_mean": frame["solar_radius_pix"],
                "median_intersection_pixel": np.median(points, axis=0).tolist(),
                "pair_intersections": [{"x": x, "y": y} for x, y in points],
            })
        write_json(args.output / "wispr_e7_vertex_metrics.json", frames)


if __name__ == "__main__":
    main()
