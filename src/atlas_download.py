"""Download ZBB2 and UCL atlas volumes for the GAD-Mapping pipeline."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Literal

import numpy as np
import requests
import tifffile as tiff
from PIL import Image
from remotezip import RemoteZip
from scipy.ndimage import zoom

ZBB2_ZIP_URL = "https://zenodo.org/api/records/2560759/files/zbb2.zip/content"

ZBB2_MEMBERS = {
    "elavl3": "stack_images/Transgenic/HuC-Cer.tif",
    "region_labels": "anatomy/pajevic1.tif",
    "zbrain_region_labels": "anatomy/z-brain.tif",
    "anatomy_txt": "anatomy.txt",
    "anti_gad67": "stack_images/Misc/anti-gad67.tif",
}

GAD2_MONTAGE_URL = "http://zebrafishucl.org/s/gad2_Montage.png"
GAD2_MONTAGE_PAGE = "http://zebrafishucl.org/fluorescent-ish/gad1a-fish-jmr9x-l2lcg"

# From zbb_defaults.txt in the ZBB2 bundle (channels=10, scale=0.5).
ZBB_MONTAGE_COLS = 10
ZBB_MONTAGE_SCALE = 0.5

# HuC-Cer slice shape in ZBB2 (Y, X) — used to infer UCL montage tile geometry.
ZBB_SLICE_SHAPE_YX = (616, 1030)

DOWNLOAD_HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
        "AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
    ),
    "Accept": "*/*",
}


@dataclass
class Gad2Provenance:
    source: Literal["manual", "ucl_montage"]
    montage_url: str | None
    montage_shape: tuple[int, int] | None
    volume_shape_before_resample: tuple[int, ...] | None
    volume_shape: tuple[int, ...]
    zbb_montage_cols: int
    zbb_montage_scale: float
    note: str


@dataclass
class RegionLabelsProvenance:
    source: Literal["pajevic1", "z-brain"]
    zbb2_member: str
    volume_shape: tuple[int, ...]
    dtype: str
    note: str


def region_labels_needs_refresh(
    dest: Path, provenance_path: Path, expected_source: Literal["pajevic1", "z-brain"]
) -> bool:
    """Return True if region_labels.tif should be re-fetched (legacy z-brain swap)."""
    if not dest.exists():
        return True
    if provenance_path.exists():
        prov = json.loads(provenance_path.read_text())
        return prov.get("source") != expected_source
    # Pre-provenance installs saved z-brain (uint8) as region_labels.tif.
    vol = tiff.imread(dest)
    if expected_source == "pajevic1" and vol.dtype == np.uint8:
        print(
            f"Replacing legacy z-brain {dest.name} (uint8) with Pajevic parcellation "
            "(pajevic1.tif)."
        )
        return True
    return False


def extract_zbb2_member(member: str, dest: Path, zip_url: str = ZBB2_ZIP_URL) -> None:
    """Pull one file from the Zenodo ZBB2 zip without downloading the full archive."""
    if dest.exists():
        print(f"Already present: {dest} ({dest.stat().st_size / 1e6:.1f} MB)")
        return
    print(f"Fetching {member} from ZBB2 (selective download from Zenodo)...")
    with RemoteZip(zip_url) as zf:
        info = zf.getinfo(member)
        print(
            f"  compressed {info.compress_size / 1e6:.1f} MB"
            f" → uncompressed {info.file_size / 1e6:.1f} MB"
        )
        with zf.open(member) as src:
            dest.write_bytes(src.read())
    print(f"Wrote {dest}")


def download_gad2_montage(dest: Path, url: str = GAD2_MONTAGE_URL) -> None:
    if dest.exists():
        print(f"Already present: {dest} ({dest.stat().st_size / 1e6:.1f} MB)")
        return
    print(f"Downloading gad2 montage from UCL ({url})...")
    resp = requests.get(url, headers=DOWNLOAD_HEADERS, timeout=120, allow_redirects=True)
    resp.raise_for_status()
    dest.write_bytes(resp.content)
    print(f"Wrote {dest} ({dest.stat().st_size / 1e6:.1f} MB)")


def montage_png_to_volume(
    montage_path: Path,
    n_cols: int = ZBB_MONTAGE_COLS,
    slice_shape_yx: tuple[int, int] = ZBB_SLICE_SHAPE_YX,
) -> tuple[np.ndarray, dict]:
    """Split a ZBB-style PNG montage into a Z-stack (row-major grid).

    Returns the volume and a small metadata dict describing the inferred grid.
    """
    montage = np.array(Image.open(montage_path).convert("L"))
    height, width = montage.shape
    if width % n_cols != 0:
        raise ValueError(
            f"Montage width {width} is not divisible by n_cols={n_cols}. "
            "Adjust ZBB_MONTAGE_COLS or convert manually in Fiji."
        )
    tile_w = width // n_cols
    if height % tile_w == 0:
        tile_h = tile_w
        n_rows = height // tile_h
        tile_mode = "square"
    else:
        target_tile_h = tile_w * (slice_shape_yx[0] / slice_shape_yx[1])
        row_candidates = [n for n in range(1, height + 1) if height % n == 0]
        n_rows = min(row_candidates, key=lambda n: abs(height / n - target_tile_h))
        tile_h = height // n_rows
        tile_mode = "rectangular"
    slices: list[np.ndarray] = []
    for row in range(n_rows):
        for col in range(n_cols):
            y0, y1 = row * tile_h, (row + 1) * tile_h
            x0, x1 = col * tile_w, (col + 1) * tile_w
            slices.append(montage[y0:y1, x0:x1])
    meta = {
        "montage_shape_yx": (height, width),
        "grid_cols": n_cols,
        "grid_rows": n_rows,
        "tile_shape_yx": (tile_h, tile_w),
        "tile_mode": tile_mode,
        "n_slices": n_cols * n_rows,
    }
    print(
        f"  montage grid {n_cols}×{n_rows} ({meta['n_slices']} slices), "
        f"tile {tile_w}×{tile_h} px ({tile_mode})"
    )
    return np.stack(slices, axis=0), meta


def upscale_montage_volume(volume: np.ndarray, scale: float = ZBB_MONTAGE_SCALE) -> np.ndarray:
    """Undo ZBB browser downscaling (default 0.5) before resampling to HuC-Cer grid."""
    if scale <= 0 or scale >= 1:
        return volume
    factor = 1.0 / scale
    upscaled = zoom(volume, (1.0, factor, factor), order=1)
    print(f"  upscaled montage stack {volume.shape} → {upscaled.shape} (1/{scale} undo)")
    return upscaled.astype(volume.dtype)


def resample_to_shape(volume: np.ndarray, target_shape: tuple[int, ...]) -> np.ndarray:
    if volume.shape == target_shape:
        return volume
    factors = tuple(t / g for t, g in zip(target_shape, volume.shape))
    print(f"  resampling {volume.shape} → {target_shape}")
    return zoom(volume, factors, order=1).astype(volume.dtype)


def build_gad2_from_montage(
    montage_path: Path,
    dest_tif: Path,
    elavl3_path: Path,
    provenance_path: Path | None = None,
) -> Gad2Provenance:
    """Build gad2.tif from the UCL PNG montage and write provenance metadata."""
    volume, grid_meta = montage_png_to_volume(montage_path)
    volume = upscale_montage_volume(volume)
    target_shape = tiff.imread(elavl3_path).shape
    shape_before = volume.shape
    volume = resample_to_shape(volume, target_shape)
    tiff.imwrite(dest_tif, volume)

    provenance = Gad2Provenance(
        source="ucl_montage",
        montage_url=GAD2_MONTAGE_URL,
        montage_shape=tuple(grid_meta["montage_shape_yx"]),
        volume_shape_before_resample=shape_before,
        volume_shape=volume.shape,
        zbb_montage_cols=ZBB_MONTAGE_COLS,
        zbb_montage_scale=ZBB_MONTAGE_SCALE,
        note=(
            "UCL publishes only a ZBB browser PNG montage for gad2 FISH, not the full "
            "morphed 3D TIFF. This volume is reconstructed from that preview (100 slices "
            f"at scale {ZBB_MONTAGE_SCALE}), upscaled, and resampled to the HuC-Cer grid. "
            "For a native full-resolution GAD-family map in ZBB space, use anti_gad67.tif "
            "(immunostaining; different target) from the ZBB2 bundle."
        ),
    )
    if provenance_path is not None:
        provenance_path.write_text(json.dumps(asdict(provenance), indent=2))
    return provenance


def download_atlas(
    atlas_dir: Path,
    *,
    include_region_labels: bool = True,
    include_zbrain_labels: bool = True,
    include_anatomy_txt: bool = True,
    include_anti_gad67: bool = True,
    force_rebuild_gad2: bool = False,
) -> dict[str, Path | Gad2Provenance | RegionLabelsProvenance | None]:
    """Download / build all atlas files. Returns paths and provenance metadata."""
    atlas_dir.mkdir(parents=True, exist_ok=True)

    elavl3_path = atlas_dir / "elavl3.tif"
    region_labels_path = atlas_dir / "region_labels.tif"
    zbrain_labels_path = atlas_dir / "zbrain_region_labels.tif"
    anatomy_path = atlas_dir / "anatomy.txt"
    anti_gad67_path = atlas_dir / "anti_gad67.tif"
    gad2_montage_path = atlas_dir / "gad2_montage.png"
    gad2_path = atlas_dir / "gad2.tif"
    gad2_provenance_path = atlas_dir / "gad2_provenance.json"
    region_provenance_path = atlas_dir / "region_labels_provenance.json"

    extract_zbb2_member(ZBB2_MEMBERS["elavl3"], elavl3_path)

    region_provenance: RegionLabelsProvenance | None = None
    if include_region_labels:
        if region_labels_needs_refresh(region_labels_path, region_provenance_path, "pajevic1"):
            region_labels_path.unlink(missing_ok=True)
            extract_zbb2_member(ZBB2_MEMBERS["region_labels"], region_labels_path)
        vol = tiff.imread(region_labels_path)
        region_provenance = RegionLabelsProvenance(
            source="pajevic1",
            zbb2_member=ZBB2_MEMBERS["region_labels"],
            volume_shape=tuple(int(x) for x in vol.shape),
            dtype=str(vol.dtype),
            note=(
                "Pajevic computationally defined regions in ZBB space (Tabor et al. 2019). "
                "Dense parcellation (~350 labels at half resolution) for neuron assignment. "
                "Use zbrain_region_labels.tif + anatomy.txt for curated Z-Brain structure names."
            ),
        )
        region_provenance_path.write_text(json.dumps(asdict(region_provenance), indent=2))

    if include_zbrain_labels:
        extract_zbb2_member(ZBB2_MEMBERS["zbrain_region_labels"], zbrain_labels_path)

    if include_anatomy_txt:
        extract_zbb2_member(ZBB2_MEMBERS["anatomy_txt"], anatomy_path)

    if include_anti_gad67:
        extract_zbb2_member(ZBB2_MEMBERS["anti_gad67"], anti_gad67_path)

    provenance: Gad2Provenance | None = None
    if gad2_path.exists() and not force_rebuild_gad2:
        print(f"Already present: {gad2_path} (manual or prior build — not overwriting)")
        if gad2_provenance_path.exists():
            provenance = Gad2Provenance(**json.loads(gad2_provenance_path.read_text()))
    else:
        download_gad2_montage(gad2_montage_path)
        if not elavl3_path.exists():
            raise FileNotFoundError(
                f"Need {elavl3_path} before building gad2.tif from the UCL montage."
            )
        print(f"Building {gad2_path.name} from UCL montage...")
        provenance = build_gad2_from_montage(
            gad2_montage_path,
            gad2_path,
            elavl3_path,
            gad2_provenance_path,
        )
        print(f"Wrote {gad2_path} with shape {provenance.volume_shape}")
        print(f"  provenance: {gad2_provenance_path}")

    return {
        "elavl3": elavl3_path,
        "region_labels": region_labels_path if include_region_labels else None,
        "zbrain_region_labels": zbrain_labels_path if include_zbrain_labels else None,
        "anatomy_txt": anatomy_path if include_anatomy_txt else None,
        "anti_gad67": anti_gad67_path if include_anti_gad67 else None,
        "gad2": gad2_path,
        "gad2_provenance": provenance,
        "region_labels_provenance": region_provenance,
    }
