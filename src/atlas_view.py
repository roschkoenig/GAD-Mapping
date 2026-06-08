"""2D atlas views and µm→voxel mapping for ZBB-aligned atlases."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import tifffile as tiff

# Larval ZBB after perm (2,1,0): axis0=ZBB_z (dv), axis1=ZBB_y (lr), axis2=ZBB_x (ap)
ZBB_AXIS_NAMES = ("ZBB_z", "ZBB_y", "ZBB_x")
PLANE_NAMES = {0: "axial", 1: "sagittal", 2: "coronal"}

# ZBB2 HuC-Cer / Zylbertal coords: 1 µm per voxel index (Tabor 2019; validated on Fish_1).
ZBB2_VOXEL_SPACING_UM = np.array([1.0, 1.0, 1.0], dtype=float)


def as_voxel_spacing_um(
    spacing: float | tuple[float, float, float] | np.ndarray,
) -> np.ndarray:
    """Normalise scalar or per-axis spacing to a length-3 float array."""
    if np.isscalar(spacing):
        return np.full(3, float(spacing), dtype=float)
    arr = np.asarray(spacing, dtype=float).reshape(-1)
    if arr.size != 3:
        raise ValueError(f"Expected 3 spacing values, got {arr.size}")
    return arr


def read_voxel_spacing_um(
    path: Path,
    default: float | tuple[float, float, float] | np.ndarray = ZBB2_VOXEL_SPACING_UM,
) -> np.ndarray:
    """Read per-axis voxel spacing from TIFF metadata, else use ZBB2 default."""
    default_arr = as_voxel_spacing_um(default)
    with tiff.TiffFile(path) as tf:
        page = tf.pages[0]
        desc = page.description or ""
        match = re.search(r"spacing\s*=\s*([0-9.]+)", desc, flags=re.IGNORECASE)
        if match:
            return np.full(3, float(match.group(1)), dtype=float)
        match = re.search(r"voxel\s*size\s*[:=]\s*([0-9.]+)", desc, flags=re.IGNORECASE)
        if match:
            return np.full(3, float(match.group(1)), dtype=float)
    return default_arr.copy()


def coords_um_to_voxel(
    coords_um: np.ndarray,
    spacing_um: float | tuple[float, float, float] | np.ndarray,
    shape: tuple[int, ...],
) -> tuple[np.ndarray, np.ndarray]:
    """Convert atlas µm coordinates to voxel indices with per-axis spacing."""
    spacing = as_voxel_spacing_um(spacing_um)
    vox = np.round(coords_um / spacing).astype(int)
    in_bounds = (
        (vox[:, 0] >= 0)
        & (vox[:, 0] < shape[0])
        & (vox[:, 1] >= 0)
        & (vox[:, 1] < shape[1])
        & (vox[:, 2] >= 0)
        & (vox[:, 2] < shape[2])
    )
    return vox, in_bounds


def atlas_extent_um(
    shape: tuple[int, ...],
    spacing_um: float | tuple[float, float, float] | np.ndarray,
) -> np.ndarray:
    spacing = as_voxel_spacing_um(spacing_um)
    return np.array(shape, dtype=float) * spacing


def plane_row_col_axes(fixed_axis: int) -> tuple[int, int]:
    """Return (row_axis, col_axis) matching numpy imshow on an orthogonal slice."""
    if fixed_axis == 0:
        return 1, 2
    if fixed_axis == 1:
        return 0, 2
    return 0, 1


def extract_plane(
    volume: np.ndarray, fixed_axis: int, slice_idx: int
) -> tuple[np.ndarray, int, int]:
    """Orthogonal slice with imshow rows=row_axis, columns=col_axis."""
    if fixed_axis == 0:
        image = volume[slice_idx, :, :]
    elif fixed_axis == 1:
        image = volume[:, slice_idx, :]
    else:
        image = volume[:, :, slice_idx]
    row_axis, col_axis = plane_row_col_axes(fixed_axis)
    return image, row_axis, col_axis


def extract_slab_projection(
    volume: np.ndarray,
    fixed_axis: int,
    center_idx: int,
    half_width_vox: int,
) -> tuple[np.ndarray, int, int]:
    """Max-intensity projection over a thin slab centred on center_idx."""
    lo = max(0, center_idx - half_width_vox)
    hi = min(volume.shape[fixed_axis], center_idx + half_width_vox + 1)
    if fixed_axis == 0:
        image = np.max(volume[lo:hi, :, :], axis=0)
    elif fixed_axis == 1:
        image = np.max(volume[:, lo:hi, :], axis=1)
    else:
        image = np.max(volume[:, :, lo:hi], axis=2)
    row_axis, col_axis = plane_row_col_axes(fixed_axis)
    return image, row_axis, col_axis


def max_projection_plane(volume: np.ndarray, proj_axis: int) -> tuple[np.ndarray, int, int]:
    """Max-intensity projection with the same row/col convention as extract_plane."""
    image = np.max(volume, axis=proj_axis)
    row_axis, col_axis = plane_row_col_axes(proj_axis)
    return image, row_axis, col_axis


def coords_to_plane_xy(
    coords_atlas: np.ndarray,
    row_axis: int,
    col_axis: int,
    atlas_shape: tuple[int, ...],
    spacing_um: float | tuple[float, float, float] | np.ndarray,
    *,
    flip_x: bool = False,
    flip_y: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Map atlas µm coordinates to imshow pixel x (columns) and y (rows)."""
    spacing = as_voxel_spacing_um(spacing_um)
    x = coords_atlas[:, col_axis] / spacing[col_axis]
    y = coords_atlas[:, row_axis] / spacing[row_axis]
    if flip_x:
        x = atlas_shape[col_axis] - 1 - x
    if flip_y:
        y = atlas_shape[row_axis] - 1 - y
    return x, y


def plane_voxel_extent(
    atlas_shape: tuple[int, ...], row_axis: int, col_axis: int
) -> tuple[float, float, float, float]:
    """Matplotlib imshow extent (left, right, bottom, top) for voxel-index overlays."""
    n_rows = atlas_shape[row_axis]
    n_cols = atlas_shape[col_axis]
    return (-0.5, n_cols - 0.5, -0.5, n_rows - 0.5)


def show_atlas_plane(
    ax,
    image: np.ndarray,
    atlas_shape: tuple[int, ...],
    row_axis: int,
    col_axis: int,
    *,
    cmap: str = "gray",
    vmin: float | None = None,
    vmax: float | None = None,
) -> None:
    """Draw an atlas slice/MIP with scatter-aligned voxel coordinates."""
    ax.imshow(
        image,
        cmap=cmap,
        origin="lower",
        aspect="equal",
        extent=plane_voxel_extent(atlas_shape, row_axis, col_axis),
        vmin=vmin,
        vmax=vmax,
    )
    left, right, bottom, top = plane_voxel_extent(atlas_shape, row_axis, col_axis)
    ax.set_xlim(left, right)
    ax.set_ylim(bottom, top)


def fish_bbox_um(
    coords_atlas: np.ndarray, margin_um: float = 40.0
) -> tuple[np.ndarray, np.ndarray]:
    """Return (lo, hi) per atlas axis for the fish coordinate bounding box."""
    lo = coords_atlas.min(axis=0) - margin_um
    hi = coords_atlas.max(axis=0) + margin_um
    return lo, hi


def fish_slice_indices(coords_atlas: np.ndarray) -> list[int]:
    """Per-axis slice indices at the fish coordinate median (µm = voxels at 1 µm)."""
    return [int(round(np.median(coords_atlas[:, axis]))) for axis in range(3)]


def orient_plane_image(
    image: np.ndarray, *, flip_x: bool = False, flip_y: bool = False
) -> np.ndarray:
    """Flip a 2D atlas panel for display; must be paired with matching coord flips."""
    out = image
    if flip_y:
        out = np.flipud(out)
    if flip_x:
        out = np.fliplr(out)
    return out


def prepare_plane_display(
    image: np.ndarray,
    coords_atlas: np.ndarray,
    row_axis: int,
    col_axis: int,
    atlas_shape: tuple[int, ...],
    spacing_um: float | tuple[float, float, float] | np.ndarray,
    plane_idx: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict[str, bool]]:
    """Return image and scatter x/y with paired orientation flips for one plane."""
    flips = PLANE_DISPLAY_FLIPS[plane_idx]
    display_image = orient_plane_image(
        image, flip_x=flips["flip_x"], flip_y=flips["flip_y"]
    )
    xs, ys = coords_to_plane_xy(
        coords_atlas,
        row_axis,
        col_axis,
        atlas_shape,
        spacing_um,
        flip_x=flips["flip_x"],
        flip_y=flips["flip_y"],
    )
    return display_image, xs, ys, flips


def plane_limits_from_bbox(
    lo_um: np.ndarray,
    hi_um: np.ndarray,
    row_axis: int,
    col_axis: int,
    atlas_shape: tuple[int, ...],
    spacing_um: float | tuple[float, float, float] | np.ndarray,
    *,
    flip_x: bool = False,
    flip_y: bool = False,
) -> tuple[float, float, float, float]:
    """Axis limits (x_lo, x_hi, y_lo, y_hi) for imshow row/col axes from a 3D bbox."""
    spacing = as_voxel_spacing_um(spacing_um)
    x_lo = float(lo_um[col_axis] / spacing[col_axis])
    x_hi = float(hi_um[col_axis] / spacing[col_axis])
    y_lo = float(lo_um[row_axis] / spacing[row_axis])
    y_hi = float(hi_um[row_axis] / spacing[row_axis])
    if flip_x:
        limit = atlas_shape[col_axis] - 1
        x_lo, x_hi = limit - x_hi, limit - x_lo
    if flip_y:
        limit = atlas_shape[row_axis] - 1
        y_lo, y_hi = limit - y_hi, limit - y_lo
    return x_lo, x_hi, y_lo, y_hi


def upsample_region_labels(
    region_labels: np.ndarray, target_shape: tuple[int, ...]
) -> np.ndarray:
    """Nearest-neighbour upsample of half-res region IDs (Pajevic or Z-Brain) to HuC-Cer grid."""
    factors = [t / s for t, s in zip(target_shape, region_labels.shape)]
    if all(abs(f - 2.0) < 1e-6 for f in factors):
        out = region_labels
        for axis in range(3):
            out = np.repeat(out, 2, axis=axis)
        return out
    from scipy.ndimage import zoom

    return zoom(region_labels, factors, order=0)


def sample_region_at_coords(
    region_labels: np.ndarray,
    coords_atlas_um: np.ndarray,
) -> np.ndarray:
    """Sample half-resolution region IDs at full-res atlas coordinates.

    Works for ZBB2 ``anatomy/pajevic1.tif`` (uint16, primary) or ``anatomy/z-brain.tif``
    (uint8, optional). Both are 2× downsampled vs HuC-Cer on the same ZBB grid.
    """
    idx = np.round(coords_atlas_um / 2.0).astype(int)
    max_idx = np.array(region_labels.shape) - 1
    idx = np.clip(idx, 0, max_idx)
    return region_labels[idx[:, 0], idx[:, 1], idx[:, 2]]


def load_zbb_region_names(anatomy_txt: Path) -> dict[int, str]:
    """Parse ZBB2 anatomy.txt (tab-separated) into {region_id: structure_name}.

    Names apply to Z-Brain region IDs in ``zbrain_region_labels.tif``, not Pajevic IDs.
    """
    names: dict[int, str] = {}
    for line in anatomy_txt.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith("Brain Region"):
            continue
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        try:
            names[int(parts[-1])] = parts[1].strip()
        except ValueError:
            continue
    return names


def format_region_name(
    region_id: int,
    names: dict[int, str] | None = None,
) -> str:
    """Human-readable label for a region ID (Pajevic or Z-Brain)."""
    if region_id == 0:
        return "background"
    if names and int(region_id) in names:
        return names[int(region_id)]
    return f"region {int(region_id)}"


# Image and scatter flips must be applied together (see prepare_plane_display).
# Sagittal/coronal flip_y so dorsal ZBB_z is at the top of the panel.
PLANE_DISPLAY_FLIPS: dict[int, dict[str, bool]] = {
    0: {"flip_x": False, "flip_y": False},
    1: {"flip_x": False, "flip_y": True},
    2: {"flip_x": False, "flip_y": True},
}
