"""Exploratory searches on unsheared native-frame maps.

## How a trial earns its score

* Search straight outward paths at 20–100 km/s in 1 km/s steps, starting every 5 min. Both endpoints must lie in the 28-frame map. A full 1.050 R☉ transit fits only at 31–100 km/s. All three individual links cover the entire proposed speed range. Sub-frame interpolation evaluates a trial between measurements.
* Along a track, measure the scaled brightness change and its excess over the mean 30 min earlier and later at the same radius. Use the available side at a window edge. Sample both quantities along the trial by linear interpolation on the 15-min grid. For each node average the radii within 0.05 R☉, clipped to the trial span. Split the remaining radial samples in each gap into three contiguous groups and average within each group. Each trial scores its weakest group, quantity and proxy. Thus a bright spot at a single node cannot carry the whole track. The primary statistic is the highest joint score over all complete tracks. The separate tB and pB searches use the identical rule within each proxy.
* Also scan each adjacent link separately. For a link identified after scanning, compare with the best of all three links in each control. As a secondary check, evaluate one piecewise-linear track through the four archived BFF marks and shift those same offsets with each control anchor.
* To test for localized brightenings, allow each node its own time. Compare its central band (±0.025 R☉) with both flanks (0.075–0.15 R☉ away). At each frame require positive change, positive temporal excess, and a brighter center than either flank in both proxies. Take each node's best score, then the weakest of the four. This tests spatial localization during this window. Repeated pulsing at a particular period would require a separate test.
"""
from pathlib import Path
import csv
import json
import numpy as np

HERE = Path(__file__).resolve().parent
RSUN_KM = 695700.
FRAME_MIN = 15.
WINDOW_FRAMES = 28
BANDS = .05
PRODUCTS = ("tb", "pb", "joint")


def shoulders(window):
    """Difference from the mean at ±30 min; use the available side at a window edge."""
    count = np.zeros((1, WINDOW_FRAMES, 1))
    values = np.zeros_like(window)
    for offset in (-2, 2):
        a, b = (slice(2, None), slice(None, -2)) if offset < 0 else (slice(None, -2), slice(2, None))
        values[:, a] += window[:, b]
        count[:, a] += 1
    return window - values / count


class TrackGrid:
    """Every admissible straight outward track across a specified set of nodes."""
    def __init__(self, radius, nodes):
        self.nodes = np.asarray(nodes)
        self.radial = np.flatnonzero((radius >= nodes[0]-1e-8) & (radius <= nodes[-1]+1e-8))
        r = radius[self.radial]
        self.names, self.groups = [], []
        for i, node in enumerate(nodes):
            self.names.append(f"node {node:.3f}")
            self.groups.append(np.flatnonzero(abs(r-node) <= BANDS+1e-8))
            if i+1 == len(nodes):
                continue
            inside = np.flatnonzero((r > node+BANDS+1e-8) & (r < nodes[i+1]-BANDS-1e-8))
            for third, group in enumerate(np.array_split(inside, 3), start=1):
                assert group.size
                self.names.append(f"gap {node:.3f}-{nodes[i+1]:.3f}, third {third}")
                self.groups.append(group)
        launch, speed = np.meshgrid(np.arange(0, 406, 5.), np.arange(20.,101.))
        end = launch + (r[-1]-r[0])*RSUN_KM / (speed*60.)
        allowed = end <= (WINDOW_FRAMES-1)*FRAME_MIN + 1e-9
        self.launch = launch[allowed]
        self.speed = speed[allowed]
        delay = (r - r[0])*RSUN_KM / (self.speed[:,None]*60.)
        time = np.clip((self.launch[:,None]+delay)/FRAME_MIN, 0, WINDOW_FRAMES-1)
        self.left = np.minimum(time.astype(int), WINDOW_FRAMES-2)
        self.fraction = time-self.left

    def components(self, data, left_index, fraction):
        left = data[:, left_index, self.radial]
        right = data[:, left_index+1, self.radial]
        along = left + fraction * (right-left)
        return np.stack([along[:,:,g].mean(axis=-1) for g in self.groups], axis=-1)

    def fixed_bff(self, window, prominence, radius, arrivals_in_frames):
        track = np.interp(radius[self.radial], self.nodes, arrivals_in_frames)[None, :]
        assert track.min() >= 0 and track.max() <= WINDOW_FRAMES-1
        left = np.minimum(track.astype(int), WINDOW_FRAMES-2)
        raw, excess = [self.components(data,left,track-left)[:,0,:] for data in (window,prominence)]
        return dict(score=float(min(raw.min(),excess.min())), band_names=self.names,
                    brightness=raw.tolist(), temporal_excess=excess.tolist())

    def scan(self, window, prominence, detail=False):
        components = [self.components(data,self.left,self.fraction) for data in (window,prominence)]
        minimum = np.minimum(components[0].min(axis=-1),components[1].min(axis=-1))
        scores = np.vstack([minimum, minimum.min(axis=0)])
        best = scores.argmax(axis=1)
        result = {}
        for k, proxy in enumerate(PRODUCTS):
            i = best[k]
            speed = self.speed[i]
            length = (self.nodes[-1]-self.nodes[0])*RSUN_KM
            transit = length/(speed*60.)
            row = dict(score=float(scores[k,i]), speed_km_s=float(speed),
                       start_offset_min=float(self.launch[i]), transit_min=float(transit))
            if detail:
                row["profile_by_km_s"] = {str(int(v)):float(scores[k,self.speed==v].max())
                                           for v in np.unique(self.speed)}
                row["cadence_only_speed_range"] = [length/(60*(transit+FRAME_MIN)), length/(60*(transit-FRAME_MIN))]
                row["bands"] = {name: {proxy_name: {"brightness": float(components[0][j,i,b]),
                     "temporal_excess": float(components[1][j,i,b])} for j,proxy_name in enumerate(PRODUCTS[:2])}
                     for b,name in enumerate(self.names)}
            result[proxy] = row
        return result


def localization(window, prominent, radius, nodes):
    """Independent stationary-site comparison; event-specific phase is not imposed."""
    best = []
    for node in nodes:
        centre = abs(radius-node) <= .02500001
        bands = [(radius >= node-.15000001) & (radius <= node-.07499999),
                 (radius >= node+.07499999) & (radius <= node+.15000001)]
        raw = window[:,:,centre].mean(axis=-1)
        flank = np.maximum(*[window[:,:,g].mean(axis=-1) for g in bands])
        strength = np.minimum.reduce([raw, prominent[:,:,centre].mean(axis=-1), raw-flank]).min(axis=0)
        idx = int(strength.argmax())
        best.append(dict(radius=float(node), frame=idx, score=float(strength[idx]),
                         tb_brightness=float(raw[0,idx]), pb_brightness=float(raw[1,idx])))
    return dict(score=min(i["score"] for i in best), nodes=best)


def summarize(value, controls):
    k = sum(s >= value for s in controls)
    return dict(at_least_as_strong=int(k), total=len(controls), rank_plus_one=(1+k)/(1+len(controls)))


def analyze(input_dir, out):
    out.mkdir(exist_ok=True, parents=True)
    metadata = json.loads((input_dir/"anchors.json").read_text())
    nodes = np.asarray(metadata["nodes"])
    with np.load(input_dir/"native_maps.npz") as data:
        time, radius = data["utc"], data["radius"]
        maps = np.stack([data["tb"], data["pb"]])
    mins = (time - np.datetime64("2008-01-11T00:00"))/np.timedelta64(1,"m")
    event = metadata["event_anchor_min"]
    early = [v[0] for v in metadata["control_anchor_pairs_min"]]
    grids = {"chain":TrackGrid(radius,nodes)}
    grids.update({f"link{i+1}":TrackGrid(radius,nodes[i:i+2]) for i in range(len(nodes)-1)})
    bff_utc = np.array([s.removesuffix("Z") for s in metadata["bff_utc"]],dtype="datetime64[s]")
    bff_offsets = (bff_utc-np.datetime64("2008-01-11T00:00"))/np.timedelta64(1,"m")-event
    events, controls, control_rows = {}, [], []
    for number,anchor in enumerate([event,*early]):
        indices = np.flatnonzero((mins >= anchor-420) & (mins < anchor))
        assert len(indices) == WINDOW_FRAMES and np.all(np.diff(indices)==1)
        block = maps[:,indices]
        assert np.isfinite(block).all()
        excess = shoulders(block)
        scores = {name:grid.scan(block,excess,detail=(number==0)) for name,grid in grids.items()}
        bff_frames = (anchor+bff_offsets-mins[indices[0]])/FRAME_MIN
        scores["bff_path"] = grids["chain"].fixed_bff(block,excess,radius,bff_frames)
        scores["local"] = localization(block,excess,radius,nodes)
        if number==0:
            events = scores
            event_frames = indices
        else:
            controls.append(scores)
            row = dict(early_anchor_min=anchor, late_anchor_min=metadata["control_anchor_pairs_min"][number-1][1],
                       start_utc=str(time[indices[0]]),end_utc=str(time[indices[-1]]),
                       overlaps_event_frames=bool(np.intersect1d(indices,event_frames).size))
            for group in grids:
                for proxy in PRODUCTS:
                    row[f"{group}_{proxy}"] = scores[group][proxy]["score"]
            row["max_link_joint"] = max(scores[k]["joint"]["score"] for k in grids if k!="chain")
            row["fixed_bff_joint"] = scores["bff_path"]["score"]
            row["local_joint"] = scores["local"]["score"]
            control_rows.append(row)
    for name in grids:
        for proxy in PRODUCTS:
            rec = events[name][proxy]
            rec["control_rank"] = summarize(rec["score"],[x[name][proxy]["score"] for x in controls])
            if name!="chain":
                rec["across_three_links"] = summarize(rec["score"],[
                    max(x[g][proxy]["score"] for g in grids if g!="chain") for x in controls])
            reference = [max(x[g][proxy]["score"] for g in grids if g!="chain")
                         for x in controls] if name!="chain" else [x[name][proxy]["score"] for x in controls]
            rec["speeds_above_control_threshold_km_s"] = [
                int(v) for v,score in rec["profile_by_km_s"].items()
                if score > 0 and summarize(score,reference)["rank_plus_one"] <= .05]
    events["bff_path"]["control_rank"] = summarize(events["bff_path"]["score"],[r["fixed_bff_joint"] for r in control_rows])
    bands_out = []
    observed = maps[:,event_frames]
    chain = grids["chain"]
    for name,group in zip(chain.names,chain.groups):
        rr=chain.radial[group]
        means = observed[:,:,rr].mean(axis=-1)
        row = dict(band=name, r_low=radius[rr[0]], r_high=radius[rr[-1]])
        for i,proxy in enumerate(PRODUCTS[:2]):
            frame=int(means[i].argmax())
            row[proxy+"_peak_utc"]=str(time[event_frames[frame]])
            row[proxy+"_peak_change"]=float(means[i,frame])
        bands_out.append(row)
    with (out/"band_maxima.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=bands_out[0]);writer.writeheader();writer.writerows(bands_out)
    local = events["local"]
    local["control_rank"] = summarize(local["score"],[c["local"]["score"] for c in controls])
    events["chain"]["joint"]["nonoverlap_sensitivity"] = summarize(events["chain"]["joint"]["score"],
                       [r["chain_joint"] for r in control_rows if not r["overlaps_event_frames"]])
    events["first_utc"],events["last_utc"] = str(time[event_frames[0]]),str(time[event_frames[-1]])
    with (out/"controls.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=control_rows[0]);writer.writeheader();writer.writerows(control_rows)
    (out/"result.json").write_text(json.dumps(events,indent=2,allow_nan=False)+"\n")
    return events


if __name__=="__main__":
    analyze(HERE/"inputs", HERE/"results")
