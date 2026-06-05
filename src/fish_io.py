"""Load calcium-imaging fish data from Dryad .mat files."""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
from scipy import sparse
from scipy.io import loadmat


def is_mat_file(path: Path) -> bool:
    """Return True if path looks like a MATLAB .mat file (v5 or v7.3 HDF5)."""
    with path.open("rb") as handle:
        header = handle.read(128)
    return (
        header.startswith(b"MATLAB")
        or header[124:128] == b"IM"
        or header.startswith(b"\x89HDF")
        or b"MATLAB 7.3" in header
    )


def _load_fish_v73(path: Path) -> dict:
    """Load Zylbertal Dryad MATLAB v7.3 (HDF5) fish files."""
    with h5py.File(path, "r") as f:
        top_keys = [k for k in f.keys() if not k.startswith("#")]
        if "ZBB_x" in f and "activity" in f:
            x = np.asarray(f["ZBB_x"]).squeeze()
            y = np.asarray(f["ZBB_y"]).squeeze()
            z = np.asarray(f["ZBB_z"]).squeeze()
            coords = np.column_stack([x, y, z]).astype(float)

            act = f["activity"]
            data = np.asarray(act["data"]).squeeze()
            ir = np.asarray(act["ir"]).squeeze()
            jc = np.asarray(act["jc"]).squeeze()
            n_neurons = len(jc) - 1

            t_activity = np.asarray(f["t_activity"]).squeeze().astype(float)
            n_frames = int(t_activity.size) if t_activity.size else int(ir.max()) + 1

            activity = sparse.csc_matrix(
                (data, ir, jc), shape=(n_frames, n_neurons)
            ).toarray()
            f_traces = activity.T.astype(float)

            frame_rate = None
            if t_activity.size > 1:
                dt = np.diff(t_activity)
                frame_rate = float(1.0 / np.median(dt))

            ot_cells = None
            if "OT_cells" in f:
                ot_cells = np.asarray(f["OT_cells"]).squeeze()
                if ot_cells.size and ot_cells.min() >= 1:
                    ot_cells = ot_cells.astype(int) - 1

            return {
                "coords": coords,
                "F": f_traces,
                "frame_rate": frame_rate,
                "t_activity": t_activity,
                "OT_cells": ot_cells,
                "mat_keys": top_keys,
            }

        raise KeyError(
            f"Unrecognised v7.3 .mat layout in {path.name}. "
            f"Top-level keys: {top_keys}"
        )


def _load_fish_v5(path: Path) -> dict:
    """Load legacy MATLAB v5 .mat files with coords and F arrays."""
    raw = loadmat(path, squeeze_me=True, struct_as_record=False)
    mat_keys = [k for k in raw if not k.startswith("__")]

    def extract(key: str) -> np.ndarray:
        if key in raw:
            return np.asarray(raw[key])
        for name, value in raw.items():
            if name.startswith("__"):
                continue
            if hasattr(value, "_fieldnames") and key in getattr(value, "_fieldnames", []):
                return np.asarray(getattr(value, key))
        raise KeyError(f"Could not find {key!r} in .mat file. Keys: {mat_keys}")

    coords = extract("coords").astype(float)
    f_traces = extract("F").astype(float)

    frame_rate = None
    for candidate in ("fr", "frame_rate", "Fs", "fps"):
        try:
            frame_rate = float(extract(candidate))
            break
        except KeyError:
            continue

    return {
        "coords": coords,
        "F": f_traces,
        "frame_rate": frame_rate,
        "t_activity": None,
        "OT_cells": None,
        "mat_keys": mat_keys,
    }


def _is_mat_v73(path: Path) -> bool:
    with path.open("rb") as handle:
        header = handle.read(128)
    return b"MATLAB 7.3" in header or header.startswith(b"\x89HDF")


def load_fish_mat(path: Path) -> dict:
    """Load a fish .mat file into coords, F, and metadata.

    Supports Dryad v7.3 HDF5 files (ZBB_x/y/z + sparse activity) and legacy
    v5 files with dense coords/F arrays.
    """
    path = Path(path)
    if _is_mat_v73(path):
        return _load_fish_v73(path)
    return _load_fish_v5(path)
