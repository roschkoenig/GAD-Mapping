"""One-off generator for notebooks/bursts_by_region.ipynb."""
import json
from pathlib import Path


def md(s: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": [s]}


def code(s: str) -> dict:
    return {
        "cell_type": "code",
        "metadata": {},
        "source": [s],
        "outputs": [],
        "execution_count": None,
    }


cells = []

cells.append(
    md(
        """# Step 2: Functional bursts & regional onset hotspots

This notebook teaches **where** spontaneous network bursts start in the brain, aggregated by **Pajevic atlas region**.

## Learning objectives

1. Inspect population calcium dynamics and understand what the Dryad `activity` matrix contains.
2. Build a **network activity trace** and tune a burst detector (amplitude, duration, merge gap).
3. Define a **resting threshold** to identify neurons that cross early during each burst.
4. Map **onset hotspots** by region and in 3D space.

## Prerequisites

- Step 1 ([`explore.ipynb`](explore.ipynb)) passed: coordinates validated in ZBB space.
- `data/raw/Fish_1.mat` and `data/atlas/region_labels.tif` (Pajevic) present.

## Important caveat

These are **wild-type** fish from Zylbertal & Bianco (2023). Bursts are large spontaneous events in the **optic tectum**, not seizures. Parameters here are for **learning and exploration** — they will be tightened for epileptic ALDH7A1 data later.
"""
    )
)

cells.append(
    code(
        """from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import tifffile as tiff
from IPython.display import display

import ipywidgets as widgets
from ipywidgets import VBox, Layout
from IPython.display import display as ipy_display

sns.set_theme(style="whitegrid", context="notebook")

REPO_ROOT = Path.cwd().resolve()
if not (REPO_ROOT / "AGENT.md").exists() and (REPO_ROOT.parent / "AGENT.md").exists():
    REPO_ROOT = REPO_ROOT.parent

_src = str(REPO_ROOT / "src")
if _src not in sys.path:
    sys.path.insert(0, _src)

from fish_io import load_fish_mat
from atlas_view import (
    PLANE_NAMES,
    ZBB_AXIS_NAMES,
    extract_slab_projection,
    fish_bbox_um,
    fish_slice_indices,
    format_region_name,
    prepare_plane_display,
    sample_region_at_coords,
    show_atlas_plane,
    plane_limits_from_bbox,
)

RAW_DIR = REPO_ROOT / "data" / "raw"
ATLAS_DIR = REPO_ROOT / "data" / "atlas"
FISH_FILE = "Fish_1.mat"

AXIS_PERM = (2, 1, 0)
AXIS_FLIP = (False, False, False)
ZBB2_VOXEL_SPACING_UM = (1.0, 1.0, 1.0)

print(f"Repo root: {REPO_ROOT}")
"""
    )
)

cells.append(
    md(
        """## Student parameters

Edit **`PARAMS`** below for lab reports, or use the sliders. After changing values, run **Run → Run All Below This Cell**.

| Parameter | What it controls | Too high → | Too low → |
|-----------|------------------|------------|-----------|
| `neuron_z_threshold` | When a single neuron counts as "active" (on z-scored trace) | Few neurons active; missed onsets | Noise counted as activity |
| `network_peak_sd` | Burst threshold: mean + N×SD of network trace | Fewer, only largest bursts | Many false bursts |
| `min_burst_duration_s` | Minimum sustained network elevation (AGENT.md: 5 s default) | Misses short events | Keeps brief noise |
| `merge_gap_s` | Merge bursts closer than this (AGENT.md: 30 s) | Separate episodes merged | One event split into many |
| `onset_earliest_frac` | Onset cohort = earliest fraction of recruitment window | Smaller, stricter onset set | More neurons called "onset" |
| `min_onset_neurons` | Drop burst if too few early crossers | Stricter bursts kept | Noisy small bursts kept |
"""
    )
)

cells.append(
    code(
        """PARAMS = {
    "baseline_percentile": 8,
    "baseline_window_s": 60.0,
    "neuron_z_threshold": 2.0,
    "network_peak_sd": 3.0,
    "min_burst_duration_s": 5.0,
    "merge_gap_s": 30.0,
    "onset_earliest_frac": 0.10,
    "min_onset_neurons": 5,
    "min_participation_frac": 0.02,
}

style = {"description_width": "200px"}
layout = Layout(width="500px")

w_neuron_z = widgets.FloatSlider(
    value=PARAMS["neuron_z_threshold"], min=0.5, max=5.0, step=0.1,
    description="neuron_z_threshold", style=style, layout=layout,
)
w_peak_sd = widgets.FloatSlider(
    value=PARAMS["network_peak_sd"], min=1.0, max=6.0, step=0.25,
    description="network_peak_sd", style=style, layout=layout,
)
w_min_dur = widgets.FloatSlider(
    value=PARAMS["min_burst_duration_s"], min=1.0, max=20.0, step=0.5,
    description="min_burst_duration_s", style=style, layout=layout,
)
w_merge = widgets.FloatSlider(
    value=PARAMS["merge_gap_s"], min=5.0, max=60.0, step=5.0,
    description="merge_gap_s", style=style, layout=layout,
)
w_onset_frac = widgets.FloatSlider(
    value=PARAMS["onset_earliest_frac"], min=0.02, max=0.30, step=0.02,
    description="onset_earliest_frac", style=style, layout=layout,
)
w_min_onset = widgets.IntSlider(
    value=PARAMS["min_onset_neurons"], min=1, max=30, step=1,
    description="min_onset_neurons", style=style, layout=layout,
)


def sync_params_from_widgets(*_):
    PARAMS["neuron_z_threshold"] = w_neuron_z.value
    PARAMS["network_peak_sd"] = w_peak_sd.value
    PARAMS["min_burst_duration_s"] = w_min_dur.value
    PARAMS["merge_gap_s"] = w_merge.value
    PARAMS["onset_earliest_frac"] = w_onset_frac.value
    PARAMS["min_onset_neurons"] = w_min_onset.value


for w in (w_neuron_z, w_peak_sd, w_min_dur, w_merge, w_onset_frac, w_min_onset):
    w.observe(sync_params_from_widgets, names="value")

ipy_display(VBox([
    widgets.HTML("<b>Adjust sliders, then re-run cells below.</b>"),
    w_neuron_z, w_peak_sd, w_min_dur, w_merge, w_onset_frac, w_min_onset,
]))
sync_params_from_widgets()
print("Current PARAMS:", PARAMS)
"""
    )
)

cells.append(md("## Helper functions\n\nBurst detection and onset logic (pedagogical — not yet in `src/`)."))

cells.append(
    code(
        """def apply_coord_transform(coords_um: np.ndarray, perm: tuple[int, ...], flip: tuple[bool, bool, bool]) -> np.ndarray:
    out = coords_um[:, perm]
    for axis, do_flip in enumerate(flip):
        if do_flip:
            out = out.copy()
            out[:, axis] = -out[:, axis]
    return out


def detect_bursts(
    network_trace: np.ndarray,
    t: np.ndarray,
    peak_sd: float,
    min_duration_s: float,
    merge_gap_s: float,
) -> pd.DataFrame:
    trace = np.asarray(network_trace, dtype=float)
    t = np.asarray(t, dtype=float)
    threshold = trace.mean() + peak_sd * trace.std()
    above = trace >= threshold
    bursts = []
    i = 0
    while i < len(above):
        if not above[i]:
            i += 1
            continue
        j = i
        while j < len(above) and above[j]:
            j += 1
        start_s, end_s = t[i], t[j - 1]
        dur = end_s - start_s
        if dur >= min_duration_s:
            seg = trace[i:j]
            bursts.append({
                "start_s": start_s,
                "end_s": end_s,
                "duration_s": dur,
                "peak_frac": float(seg.max()),
                "start_idx": i,
                "end_idx": j - 1,
            })
        i = j
    if not bursts:
        return pd.DataFrame(columns=["burst_id", "start_s", "end_s", "duration_s", "peak_frac", "start_idx", "end_idx"])

    df = pd.DataFrame(bursts)
    merged = [df.iloc[0].to_dict()]
    for _, row in df.iloc[1:].iterrows():
        prev = merged[-1]
        if row["start_s"] - prev["end_s"] < merge_gap_s:
            prev["end_s"] = row["end_s"]
            prev["duration_s"] = prev["end_s"] - prev["start_s"]
            prev["end_idx"] = row["end_idx"]
            prev["peak_frac"] = max(prev["peak_frac"], row["peak_frac"])
        else:
            merged.append(row.to_dict())
    out = pd.DataFrame(merged)
    out.insert(0, "burst_id", range(1, len(out) + 1))
    return out


def first_crossing_frames(Z: np.ndarray, threshold: float, frame_start: int, frame_end: int) -> np.ndarray:
    seg = Z[:, frame_start : frame_end + 1] >= threshold
    out = np.full(Z.shape[0], -1, dtype=int)
    hits = seg.any(axis=1)
    out[hits] = frame_start + np.argmax(seg[hits], axis=1)
    return out


def compute_onset_counts(
    Z: np.ndarray,
    bursts: pd.DataFrame,
    z_threshold: float,
    earliest_frac: float,
    min_onset_neurons: int,
) -> tuple[np.ndarray, pd.DataFrame]:
    n_neurons = Z.shape[0]
    onset_count = np.zeros(n_neurons, dtype=int)
    records = []
    for _, burst in bursts.iterrows():
        i0, i1 = int(burst["start_idx"]), int(burst["end_idx"])
        first_cross = first_crossing_frames(Z, z_threshold, i0, i1)
        recruited = first_cross >= 0
        if recruited.sum() < min_onset_neurons:
            records.append({"burst_id": burst["burst_id"], "n_onset": 0, "skipped": True})
            continue
        t_first = first_cross[recruited].astype(float)
        t_last = first_cross[recruited].max()
        t_span = max(t_last - t_first.min(), 1.0)
        cutoff = t_first.min() + earliest_frac * t_span
        onset_mask = recruited & (first_cross.astype(float) <= cutoff)
        onset_count[onset_mask] += 1
        records.append({
            "burst_id": burst["burst_id"],
            "n_recruited": int(recruited.sum()),
            "n_onset": int(onset_mask.sum()),
            "skipped": False,
        })
    return onset_count, pd.DataFrame(records)
"""
    )
)

cells.append(md("## Load data & assign Pajevic regions"))

cells.append(
    code(
        """sync_params_from_widgets()

fish_path = RAW_DIR / FISH_FILE
if not fish_path.exists():
    raise FileNotFoundError(f"Missing {fish_path}")

fish = load_fish_mat(fish_path)
coords = fish["coords"]
F = fish["F"].astype(np.float32)
t_activity = fish["t_activity"]
frame_rate = fish["frame_rate"]
ot_cells = fish.get("OT_cells")

if t_activity is None:
    t_activity = np.arange(F.shape[1], dtype=float) / frame_rate

coords_atlas = apply_coord_transform(coords, AXIS_PERM, AXIS_FLIP)
n_neurons, n_frames = F.shape
duration_s = float(t_activity[-1] - t_activity[0])

region_labels_path = ATLAS_DIR / "region_labels.tif"
if not region_labels_path.exists():
    raise FileNotFoundError(f"Missing {region_labels_path}")

region_labels = tiff.imread(region_labels_path)
neuron_region_ids = sample_region_at_coords(region_labels, coords_atlas)
labeled_frac = float((neuron_region_ids > 0).mean())

elavl3_path = ATLAS_DIR / "elavl3.tif"
elavl3 = tiff.imread(elavl3_path) if elavl3_path.exists() else None
atlas_shape = elavl3.shape if elavl3 is not None else (420, 616, 1030)
voxel_spacing_um = np.array(ZBB2_VOXEL_SPACING_UM, dtype=float)

summary = pd.DataFrame([
    {"metric": "neurons", "value": n_neurons},
    {"metric": "frames", "value": n_frames},
    {"metric": "frame_rate_hz", "value": frame_rate},
    {"metric": "duration_s", "value": duration_s},
    {"metric": "labeled_neuron_frac", "value": labeled_frac},
    {"metric": "F_nonzero_frac", "value": float((F > 0).mean())},
])
display(summary)
print(f"Pajevic labels: {labeled_frac * 100:.1f}% neurons with region_id > 0")
"""
    )
)

cells.append(
    md(
        """## What is in `F`?

The Dryad file stores **deconvolved activity** (sparse events), not continuous raw fluorescence.

For this dataset we **z-score each neuron's trace across the session**. Future ALDH7A1 raw fluorescence will use rolling-percentile ΔF/F (see [AGENT.md](../AGENT.md)).
"""
    )
)

cells.append(
    code(
        """fig, axes = plt.subplots(1, 2, figsize=(11, 3.5))

axes[0].hist(F[F > 0].ravel(), bins=80, color="steelblue", alpha=0.85)
axes[0].set_xlabel("F (nonzero values)")
axes[0].set_ylabel("count")
axes[0].set_title("Activity amplitudes (nonzero only)")

total_act = F.sum(axis=1)
order = np.argsort(total_act)
example_ids = [int(order[len(order) // 4]), int(order[len(order) // 2]), int(order[3 * len(order) // 4])]
labels = ["quiet", "medium", "active"]
zoom_s = 120.0
zoom_mask = t_activity <= t_activity[0] + zoom_s

for nid, lab in zip(example_ids, labels):
    axes[1].plot(t_activity[zoom_mask], F[nid, zoom_mask], alpha=0.8, label=f"neuron {nid} ({lab})")
axes[1].set_xlabel("time (s)")
axes[1].set_ylabel("F")
axes[1].set_title(f"Example traces (first {zoom_s:.0f} s)")
axes[1].legend(fontsize=8)
plt.tight_layout()
plt.show()
"""
    )
)

cells.append(md("## Session z-score\n\nPer-neuron z-scoring makes quiet and active neurons comparable for the network trace."))

cells.append(
    code(
        """F_mean = F.mean(axis=1, keepdims=True)
F_std = F.std(axis=1, keepdims=True)
F_std[F_std < 1e-9] = 1.0
Z = ((F - F_mean) / F_std).astype(np.float32)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.5))
for nid, lab in zip(example_ids, labels):
    axes[0].plot(t_activity[zoom_mask], F[nid, zoom_mask], alpha=0.7, label=lab)
    axes[1].plot(t_activity[zoom_mask], Z[nid, zoom_mask], alpha=0.7, label=lab)
axes[0].set_title("Raw F (zoom)")
axes[1].set_title("Session z-score Z (zoom)")
for ax in axes:
    ax.set_xlabel("time (s)")
    ax.legend(fontsize=8)
plt.tight_layout()
plt.show()
"""
    )
)

cells.append(md("### Optional: ΔF/F demo (for future raw fluorescence)"))

cells.append(
    code(
        """demo_id = example_ids[2]
trace = F[demo_id]
win = max(int(PARAMS["baseline_window_s"] * frame_rate), 10)
baseline = pd.Series(trace).rolling(win, center=True, min_periods=1).quantile(
    PARAMS["baseline_percentile"] / 100.0
).values
baseline = np.maximum(baseline, 1e-9)
dff = (trace - baseline) / baseline

fig, ax = plt.subplots(figsize=(10, 3))
ax.plot(t_activity[zoom_mask], trace[zoom_mask], label="F", alpha=0.6)
ax.plot(t_activity[zoom_mask], baseline[zoom_mask], label=f"{PARAMS['baseline_percentile']}th pct baseline", color="orange")
ax2 = ax.twinx()
ax2.plot(t_activity[zoom_mask], dff[zoom_mask], color="green", alpha=0.5, label="ΔF/F")
ax.set_xlabel("time (s)")
ax.set_title(f"ΔF/F demo — neuron {demo_id} (first {zoom_s:.0f} s)")
ax.legend(loc="upper left", fontsize=8)
plt.tight_layout()
plt.show()
"""
    )
)

cells.append(md("## Network activity trace\n\nAt each frame: fraction of neurons with `Z >= neuron_z_threshold`."))

cells.append(
    code(
        """sync_params_from_widgets()
z_thr = PARAMS["neuron_z_threshold"]

active_mask = Z >= z_thr
network_trace = active_mask.mean(axis=0)

fig, ax = plt.subplots(figsize=(12, 3))
step = max(1, len(t_activity) // 8000)
ax.plot(t_activity[::step], network_trace[::step], color="0.2", lw=0.6, alpha=0.9)
roll_win = int(5 * frame_rate)
roll = pd.Series(network_trace).rolling(roll_win, center=True, min_periods=1).mean()
ax.plot(t_activity[::step], roll.values[::step], color="crimson", lw=1.2, label=f"{roll_win / frame_rate:.0f} s rolling mean")
ax.set_xlabel("time (s)")
ax.set_ylabel("fraction active")
ax.set_title(f"Network activity (Z ≥ {z_thr})")
ax.legend()
plt.tight_layout()
plt.show()

print(f"Network trace: mean={network_trace.mean():.4f}, std={network_trace.std():.4f}, max={network_trace.max():.4f}")
"""
    )
)

cells.append(md("## Burst detection"))

cells.append(
    code(
        """sync_params_from_widgets()

bursts = detect_bursts(
    network_trace,
    t_activity,
    peak_sd=PARAMS["network_peak_sd"],
    min_duration_s=PARAMS["min_burst_duration_s"],
    merge_gap_s=PARAMS["merge_gap_s"],
)

threshold = network_trace.mean() + PARAMS["network_peak_sd"] * network_trace.std()

fig, axes = plt.subplots(2, 1, figsize=(12, 5), sharex=False, gridspec_kw={"height_ratios": [1, 1.2]})
step = max(1, len(t_activity) // 8000)
axes[0].plot(t_activity[::step], network_trace[::step], color="0.25", lw=0.5)
axes[0].axhline(threshold, color="crimson", ls="--", lw=1, label=f"threshold (mean + {PARAMS['network_peak_sd']} SD)")
for _, b in bursts.iterrows():
    axes[0].axvspan(b["start_s"], b["end_s"], color="orange", alpha=0.25)
axes[0].set_ylabel("fraction active")
axes[0].set_title(f"Detected bursts: {len(bursts)}")
axes[0].legend(loc="upper right")

if len(bursts):
    best = bursts.loc[bursts["peak_frac"].idxmax()]
    pad = 30.0
    zm = (t_activity >= best["start_s"] - pad) & (t_activity <= best["end_s"] + pad)
    axes[1].plot(t_activity[zm], network_trace[zm], color="0.2")
    axes[1].axhline(threshold, color="crimson", ls="--")
    axes[1].axvspan(best["start_s"], best["end_s"], color="orange", alpha=0.3)
    axes[1].set_xlabel("time (s)")
    axes[1].set_title(f"Zoom: burst #{int(best['burst_id'])} (largest peak)")
else:
    axes[1].text(
        0.5, 0.5, "No bursts — try lowering network_peak_sd or min_burst_duration_s",
        ha="center", va="center", transform=axes[1].transAxes, color="crimson",
    )
    axes[1].set_axis_off()

plt.tight_layout()
plt.show()

if len(bursts):
    display(bursts[["burst_id", "start_s", "end_s", "duration_s", "peak_frac"]])
else:
    print("No bursts detected with current PARAMS.")
"""
    )
)

cells.append(md("## Onset localization"))

cells.append(
    code(
        """sync_params_from_widgets()

if len(bursts) == 0:
    onset_count = np.zeros(n_neurons, dtype=int)
    onset_log = pd.DataFrame()
    print("Skipping onset analysis — no bursts.")
else:
    onset_count, onset_log = compute_onset_counts(
        Z,
        bursts,
        z_threshold=PARAMS["neuron_z_threshold"],
        earliest_frac=PARAMS["onset_earliest_frac"],
        min_onset_neurons=PARAMS["min_onset_neurons"],
    )
    kept = onset_log[~onset_log["skipped"]]
    print(f"Bursts used for onset: {len(kept)} / {len(bursts)}")
    display(onset_log.head(10))
"""
    )
)

cells.append(
    code(
        """if len(bursts) and len(onset_log) and (~onset_log["skipped"]).any():
    best_id = int(bursts.loc[bursts["peak_frac"].idxmax(), "burst_id"])
    row = bursts[bursts["burst_id"] == best_id].iloc[0]
    i0, i1 = int(row["start_idx"]), int(row["end_idx"])
    first_cross = first_crossing_frames(Z, PARAMS["neuron_z_threshold"], i0, i1)
    recruited_idx = np.flatnonzero(first_cross >= 0)
    if recruited_idx.size > 0:
        order = recruited_idx[np.argsort(first_cross[recruited_idx])]
        max_show = min(80, len(order))
        order = order[:max_show]
        t0 = t_activity[i0]
        rel_t = t_activity[i0 : i1 + 1] - t0
        raster = Z[order][:, i0 : i1 + 1] >= PARAMS["neuron_z_threshold"]
        t_first = first_cross[order].astype(float)
        cutoff = t_first.min() + PARAMS["onset_earliest_frac"] * max(t_first.max() - t_first.min(), 1)

        fig, ax = plt.subplots(figsize=(10, 5))
        ax.imshow(
            raster, aspect="auto", cmap="Greys", interpolation="nearest",
            extent=[rel_t[0], rel_t[-1], max_show, 0],
        )
        ax.axvline(cutoff - t0, color="crimson", lw=2, label="onset window cutoff")
        ax.set_xlabel("time since burst start (s)")
        ax.set_ylabel("recruited neurons (sorted by first cross)")
        ax.set_title(f"Burst #{best_id}: who fired first? (showing {max_show} neurons)")
        ax.legend()
        plt.tight_layout()
        plt.show()
"""
    )
)

cells.append(md("## Onset counts by region"))

cells.append(
    code(
        """onset_df = pd.DataFrame({
    "neuron_idx": np.arange(n_neurons),
    "region_id": neuron_region_ids,
    "onset_count": onset_count,
})
onset_df = onset_df[onset_df["region_id"] > 0]

onset_by_region = (
    onset_df.groupby("region_id", as_index=False)
    .agg(n_neurons=("neuron_idx", "count"), onset_events=("onset_count", "sum"))
)
n_bursts_used = max(int((~onset_log["skipped"]).sum()) if len(onset_log) else 0, 1)
onset_by_region["onset_rate"] = onset_by_region["onset_events"] / (
    onset_by_region["n_neurons"] * n_bursts_used
)
onset_by_region["region_name"] = onset_by_region["region_id"].map(lambda r: format_region_name(int(r)))
onset_by_region = onset_by_region.sort_values("onset_rate", ascending=False)

fig, axes = plt.subplots(1, 2, figsize=(12, 4))
top_n = 15
top_raw = onset_by_region.sort_values("onset_events", ascending=False).head(top_n)
top_rate = onset_by_region.head(top_n)

axes[0].barh(top_raw["region_name"].str[:20], top_raw["onset_events"], color="steelblue")
axes[0].set_title("Raw onset assignments (top regions)")
axes[0].set_xlabel("total onset events")
axes[0].invert_yaxis()

axes[1].barh(top_rate["region_name"].str[:20], top_rate["onset_rate"], color="darkorange")
axes[1].set_title("Onset rate (events / neuron / burst)")
axes[1].set_xlabel("onset_rate")
axes[1].invert_yaxis()
plt.tight_layout()
plt.show()

display(onset_by_region.head(12))
"""
    )
)

cells.append(md("## Burst × region heatmap"))

cells.append(
    code(
        """if len(bursts) == 0:
    print("No bursts — skip heatmap.")
else:
    top_regions = onset_by_region.head(20)["region_id"].tolist()
    region_to_neurons = {int(rid): np.flatnonzero(neuron_region_ids == rid) for rid in top_regions}
    heat = np.zeros((len(top_regions), len(bursts)))
    for j, (_, burst) in enumerate(bursts.iterrows()):
        i0, i1 = int(burst["start_idx"]), int(burst["end_idx"])
        seg = active_mask[:, i0 : i1 + 1]
        for i, rid in enumerate(top_regions):
            idx = region_to_neurons[int(rid)]
            if idx.size:
                heat[i, j] = seg[idx].any(axis=1).mean()

    fig, ax = plt.subplots(figsize=(max(8, len(bursts) * 0.35), 6))
    im = ax.imshow(heat, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1)
    ax.set_yticks(range(len(top_regions)))
    ax.set_yticklabels([format_region_name(int(r))[:22] for r in top_regions], fontsize=8)
    ax.set_xticks(range(len(bursts)))
    ax.set_xticklabels([f"B{int(b)}" for b in bursts["burst_id"]], rotation=45, ha="right")
    ax.set_xlabel("burst")
    ax.set_title("Fraction of each region's neurons active during burst")
    fig.colorbar(im, ax=ax, label="participation frac")
    plt.tight_layout()
    plt.show()
"""
    )
)

cells.append(md("## Spatial onset hotspot map"))

cells.append(
    code(
        """if elavl3 is None:
    print("elavl3.tif missing — skip spatial map.")
else:
    fish_lo, fish_hi = fish_bbox_um(coords_atlas, margin_um=40.0)
    slice_indices = fish_slice_indices(coords_atlas)
    half_width_vox = 20
    plane_tolerance_um = 20.0
    vmax = max(float(onset_count.max()), 1)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    sc = None
    for col, fixed_axis in enumerate(range(3)):
        huc_slab, row_axis, col_axis = extract_slab_projection(
            elavl3, fixed_axis, slice_indices[fixed_axis], half_width_vox
        )
        fixed_um = slice_indices[fixed_axis] * voxel_spacing_um[fixed_axis]
        near = np.abs(coords_atlas[:, fixed_axis] - fixed_um) <= plane_tolerance_um
        c_near = coords_atlas[near]
        counts_near = onset_count[near]

        ax = axes[col]
        display_bg, xs, ys, flips = prepare_plane_display(
            huc_slab, c_near, row_axis, col_axis, atlas_shape, voxel_spacing_um, fixed_axis
        )
        show_atlas_plane(ax, display_bg, atlas_shape, row_axis, col_axis, cmap="gray")
        sc = ax.scatter(xs, ys, c=counts_near, s=8, cmap="hot", vmin=0, vmax=vmax, alpha=0.85, linewidths=0)
        x_lo, x_hi, y_lo, y_hi = plane_limits_from_bbox(
            fish_lo, fish_hi, row_axis, col_axis, atlas_shape, voxel_spacing_um, **flips
        )
        ax.set_xlim(x_lo, x_hi)
        ax.set_ylim(y_lo, y_hi)
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"{PLANE_NAMES[fixed_axis]} @ {ZBB_AXIS_NAMES[fixed_axis]}={fixed_um:.0f} µm")
    if sc is not None:
        fig.colorbar(sc, ax=axes, label="onset count", fraction=0.02, pad=0.02)
    fig.suptitle(f"Onset hotspot map ({n_bursts_used} bursts)", y=1.02)
    plt.tight_layout()
    plt.show()
"""
    )
)

cells.append(md("### Sanity check: OT_cells mask"))

cells.append(
    code(
        """if ot_cells is not None and len(onset_by_region):
    ot_mask = np.zeros(n_neurons, dtype=bool)
    ot_mask[ot_cells] = True
    top5 = onset_by_region.head(5)["region_id"].tolist()
    rows = []
    for rid in top5:
        in_reg = neuron_region_ids == rid
        rows.append({
            "region_id": int(rid),
            "region_name": format_region_name(int(rid)),
            "frac_in_OT_cells": float((ot_mask & in_reg).sum() / max(in_reg.sum(), 1)),
            "n_neurons": int(in_reg.sum()),
        })
    display(pd.DataFrame(rows))
"""
    )
)

cells.append(
    md(
        """## Interpretation & next steps

**What hotspots mean:** Regions where neurons repeatedly cross threshold *early* during network bursts. This is spatial epidemiology — an initiation bias — not proof of causality.

**Try this:** Lower `network_peak_sd` to 2.0 and re-run from the network trace cell.

**Step 3 (future):** GAD2 enrichment vs onset rate by region ([AGENT.md](../AGENT.md)).

**Homework:** Repeat on `Fish_2.mat` … `Fish_5.mat`.
"""
    )
)

nb = {
    "nbformat": 4,
    "nbformat_minor": 5,
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.11.0"},
    },
    "cells": cells,
}

out = Path("notebooks/bursts_by_region.ipynb")
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(nb, indent=1))
print(f"Wrote {out} ({len(cells)} cells)")
