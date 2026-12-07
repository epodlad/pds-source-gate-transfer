"""Prepare the small ridge-analysis inputs after running the release's native COR1 reduction."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = np.datetime64("2008-01-11T00:00:00")
NODE_RADII = np.array([1.775, 2.125, 2.500, 2.825])


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def prepare(reduction, pair_csv, activation_json, output):
    output.mkdir(parents=True, exist_ok=True)
    reference = reduction / "expected"
    checks = reduction / "checks"
    expected = {r["filename"]: r["sha256"] for r in rows(reference / "fits_sha256.csv")}
    actual = {r["filename"]: r["sha256"] for r in rows(checks / "fits_sha256.csv")}
    assert len(actual) == 1056 and actual == expected
    assert sha256(pair_csv.read_bytes()).hexdigest() == "67144f98656b8c12d63ff58eba003cb8b10346d8c699b1561036e5c5e290633b"
    assert sha256(activation_json.read_bytes()).hexdigest() == "0c6ed2ac7f21682e2152afdf9aec0ebbdb4e53791f04e32feecdecbadb797d6a"
    with np.load(checks / "path_series.npz") as data:
        times = data["time"].astype("datetime64[ms]")
        rad = data["r"]
        selected = np.flatnonzero((rad >= 1.6) & (rad <= 3.0))
        core = (times >= np.datetime64("2008-01-11T12")) & (times < np.datetime64("2008-01-14T00"))
        assert core.sum() == 240 and len(times) == 352
        assert np.allclose(np.diff(times) / np.timedelta64(1, "m"), 15., atol=.05)
        products = []
        for proxy in ("tb", "pb"):
            source = data["registered_centre_" + proxy]
            # Identical order of operations to methods/track.py:radial_profiles.
            raw = np.stack([np.median(source[:, j-1:j+2], axis=1) for j in selected], axis=1)
            diff = np.full_like(raw, np.nan)
            diff[4:] = raw[4:] - raw[:-4]
            subset = diff[core]
            mad = np.median(np.abs(subset - np.median(subset, axis=0)), axis=0)
            assert np.all(mad > 0)
            products.append(diff / (1.4826 * mad))
    r = rad[selected]
    maps = np.array(products)
    front = json.loads((reference / "front_summary.json").read_text())["candidates"][0]
    scores = []
    for k, proxy in enumerate(("tb", "pb")):
        for t, radius in zip(front["times"][proxy], (2.15, 2.20, 2.25)):
            i, = np.flatnonzero(times == np.datetime64(t))
            j, = np.flatnonzero(np.isclose(r, radius))
            assert maps[k, i, j] > max(maps[k, i-1, j], maps[k, i+1, j])
            scores.append(maps[k, i, j])
    np.testing.assert_allclose(min(scores), front["strength"], atol=1e-8, rtol=0)
    anchors = rows(reduction / "anchors.csv")
    anchor = next(float(v["minute"]) for v in anchors if v["strong_event"] == "9")
    minutes = (times - BASE) / np.timedelta64(1, "m")
    event = (minutes >= anchor - 420) & (minutes < anchor)
    xs = [row for row in rows(reference / "x_series.csv") if row["event"] == "9"]
    native = []
    for node in NODE_RADII:
        records = [row for row in xs if float(row["node"]) == node]
        np.testing.assert_array_equal(np.array([row["utc"] for row in records], dtype="datetime64[ms]"), times[event])
        peak = max(records, key=lambda a: float(a["statistic"]))
        native.append({"radius": node, "utc": peak["utc"], "contrast": float(peak["statistic"])})
    bff = json.loads(activation_json.read_text())["events"]["event9"]["bff"]["nodes"]
    np.testing.assert_allclose(NODE_RADII, [item["radius_rsun"] for item in bff])
    pairs = np.array([[float(row[k]) for k in ("early_anchor_min", "late_anchor_min")] for row in rows(pair_csv)])
    assert pairs.shape == (131, 2) and len(np.unique(pairs[:, 0])) == 131
    np.testing.assert_allclose(pairs[:,1] - pairs[:,0], 360.)
    np.savez_compressed(output / "native_maps.npz", utc=times, radius=r, tb=maps[0], pb=maps[1])
    metadata = dict(event_anchor_min=anchor, nodes=NODE_RADII.tolist(), native_maxima=native,
                    bff_utc=[row["activation_utc"] for row in bff], control_anchor_pairs_min=pairs.tolist(),
                    raw_fits_sha256_matches=len(actual), replayed_reference_strength=min(scores))
    (output / "anchors.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cor1_l0", type=Path)
    cli.add_argument("pair_csv", type=Path)
    cli.add_argument("activation_json", type=Path)
    cli.add_argument("--out", type=Path, default=HERE / "inputs")
    args = cli.parse_args()
    prepare(args.cor1_l0, args.pair_csv, args.activation_json, args.out)
