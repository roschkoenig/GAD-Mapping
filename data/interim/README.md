# Interim outputs (`data/interim/`)

Per-fish processed tables written by **Step 2** (`notebooks/bursts_by_region.ipynb`) and consumed by **Step 3** (`notebooks/gad2_vs_onset.ipynb`). Fish-specific folders are gitignored; this file documents the layout.

## Layout

```
data/interim/
├── Fish_1/
│   ├── onset_by_region.parquet   # or .csv if pyarrow unavailable
│   ├── neuron_onset.parquet
│   ├── bursts.parquet
│   ├── run_meta.json
│   └── enrichment_vol.npy      # Step 3 cache (optional)
├── Fish_2/
│   └── … same filenames …
└── Fish_5/
```

The **folder name** (`Fish_1`, etc.) is the fish ID. Filenames are identical across fish; the path disambiguates.

## Files

| File | Written by | Purpose |
|------|------------|---------|
| `onset_by_region` | Step 2 | Regional onset aggregates (`region_id`, `onset_events`, `onset_rate`, `region_name`, …) — y-axis for GAD correlation |
| `neuron_onset` | Step 2 | Per-neuron onset counts and Z-Brain coords (`neuron_idx`, `region_id`, `onset_count`, `ZBB_x/y/z`) |
| `bursts` | Step 2 | Detected burst events (QC / audit trail) |
| `run_meta.json` | Step 2 | Provenance: source `.mat`, `fish_id`, `PARAMS`, axis transforms, burst counts, `saved_at`, `notebook` |
| `enrichment_vol.npy` | Step 3 | Cached gad2/elavl3 voxel enrichment (~450 MB float32); safe to delete and recompute |

Tables are saved as **Parquet** when `pyarrow` is installed; otherwise **CSV**. Only one format is kept per table (stale alternates are removed on save).

## Multi-fish workflow

1. In Step 2, set `FISH_FILE` to `Fish_N.mat` and run through the save cell → `data/interim/Fish_N/`.
2. In Step 3, set `FISH_ID = "Fish_N"` (must match an existing interim folder with `run_meta.json`).
3. Step 3 validates that `run_meta["fish_id"]` matches `FISH_ID`.

Re-running Step 2 for the same fish **overwrites** that folder silently.

## `run_meta.json` fields

- `fish_file`, `fish_id` — source identity
- `PARAMS` — burst-detection parameters used
- `n_neurons`, `n_bursts_used`, `n_bursts_detected`
- `axis_perm`, `axis_flip`, `voxel_spacing_um` — coordinate transforms
- `table_format`, `saved_files` — which table files were written
- `saved_at` — ISO-8601 UTC timestamp
- `notebook` — producing notebook filename
- `shuffle_null` — (Step 2) temporal shuffle results: observed vs null regional HHI, burst counts, `p_hhi`
