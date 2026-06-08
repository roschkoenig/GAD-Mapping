# GAD-Mapping

Mapping seizure-onset spatial patterns against GAD2 expression in larval zebrafish, using Zylbertal & Bianco (2023) calcium imaging data registered to the **Zebrafish Brain Browser (ZBB)** reference frame.

**Status:** first beta — end-to-end proof of principle on wild-type validation fish (Fish_1). Step 2 includes a **temporal shuffle null**; Step 3 includes a **spin-test null**. Multi-fish replication (Fish_2–5) is homework.

See [AGENT.md](AGENT.md) for pipeline design, data sources, and implementation guidance.

**Atlas files** (downloaded via `src/atlas_download.py` or the Step 1 notebook):

| File | Source | Role |
|------|--------|------|
| `data/atlas/elavl3.tif` | ZBB2 HuC-Cer | Cell-density reference |
| `data/atlas/gad2.tif` | UCL FISH montage | GAD2 expression (preview quality) |
| `data/atlas/region_labels.tif` | ZBB2 `pajevic1.tif` | **Primary** region parcellation (~99% neuron coverage) |
| `data/atlas/zbrain_region_labels.tif` | ZBB2 `z-brain.tif` | Optional named Z-Brain regions |
| `data/atlas/anatomy.txt` | ZBB2 | Z-Brain region ID → structure name |

**Notebooks:**

| Notebook | Step |
|----------|------|
| [`notebooks/explore.ipynb`](notebooks/explore.ipynb) | Atlas download, coordinate QC |
| [`notebooks/bursts_by_region.ipynb`](notebooks/bursts_by_region.ipynb) | Burst detection, regional onset hotspots, temporal shuffle null |
| [`notebooks/gad2_vs_onset.ipynb`](notebooks/gad2_vs_onset.ipynb) | GAD2 enrichment vs onset, spin-test null |

**Null models (beta):**

| Test | Notebook | Question |
|------|----------|----------|
| Temporal shuffle | Step 2 | Does regional onset clustering need real cross-neuron timing? |
| Spin test | Step 3 | Is GAD–onset alignment stronger than smoothness alone explains? |

Interim outputs per fish live under `data/interim/<fish_id>/` — see [`data/interim/README.md`](data/interim/README.md).
