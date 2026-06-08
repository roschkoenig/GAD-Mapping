# AGENT.md — Seizure Onset vs. GAD2 Expression in Larval Zebrafish

This file tells an AI coding agent how to think about this codebase, not just what to build. Read it before writing any code, and re-read the relevant section whenever you are about to make a non-trivial decision.

---

## What this pipeline is actually doing

The scientific question is: when a large, synchronised calcium event sweeps through a zebrafish brain, do the neurons that fire first tend to sit in regions that normally express high levels of GAD2?

GAD2 (glutamate decarboxylase 2, also called GAD65) is an enzyme that synthesises GABA. In the disease model this project is built around — vitamin B6-dependent epilepsy caused by ALDH7A1 loss — the cofactor pyridoxal phosphate (PLP) is depleted, which cripples GAD2 function and therefore GABA synthesis. The hypothesis is that brain regions with the highest normal GAD2 expression are the most vulnerable to this depletion, and therefore the most likely to become hyperexcitable and initiate a seizure.

The pipeline has to bridge two completely different data types to test this: time-series calcium imaging (which tells you about dynamics) and a static volumetric gene expression atlas (which tells you about molecular anatomy). The bridging is only possible because both datasets are registered to the same reference brain coordinate space. That registration is the load-bearing architectural fact of the whole analysis. Every design decision downstream flows from it.

---

## The data and what it actually contains

**Calcium imaging data** (`data/raw/Fish_1.mat` … `Fish_5.mat`):

These are from Zylbertal & Bianco (2023), wild-type larval zebrafish imaged with light-sheet microscopy. Dryad files are MATLAB v7.3 (HDF5): coordinates in `ZBB_x` / `ZBB_y` / `ZBB_z` (µm, ZBB space), fluorescence in sparse `activity` (reconstructed to `F`, neurons × frames), timing in `t_activity`, and optic-tectum indices in `OT_cells`. Use `src/fish_io.py` to load. These fish are wild-type and not epileptic — you will not find seizures here. What you will find are large spontaneous network bursts in the optic tectum. These are the events to use for pipeline development and validation. The thresholds you set here are deliberately permissive; they will be tightened when Jade's ALDH7A1 fish data arrives.

**Gene expression atlas** (`data/atlas/`):

All atlas volumes must be in the **Zebrafish Brain Browser (ZBB)** reference frame — the same space as the imaging `coords`. Do **not** download atlas volumes from mapzebrain.org for this pipeline. mapzebrain is cross-linked to ZBB but serves data through its own portal and coordinate packaging; mixing mapzebrain-native stacks with ZBB coords risks silent misregistration.

Sources (all ZBB-aligned):

- **Primary bundle:** [ZBB2 desktop bundle on Zenodo](https://zenodo.org/records/2560759) (Tabor et al. 2019, ~5.9 GB) — registered average transgenic stacks and Z-Brain anatomical masks transformed to ZBB space (Marquart et al. 2016).
- **GAD marker (gad2 FISH):** morphed to ZBB from [Zebrafish UCL](http://zebrafishucl.org/fluorescent-ish/gad1a-fish-jmr9x-l2lcg) (Bianco lab; separate from the ZBB2 bundle). Saved as `gad2.tif`. **UCL does not publish the full morphed 3D stack** — only a PNG montage for ZBB browser viewing (~100 slices at 0.5× scale). `src/atlas_download.py` reconstructs `gad2.tif` from that preview; see `data/atlas/gad2_provenance.json`. For a native full-resolution volume on the HuC-Cer grid, use `anti_gad67.tif` from ZBB2 (anti-GAD67 immunostaining — related but not gad2 RNA) or request the original morphed stack from the Bianco lab.
- **Optional full-res GAD67 proxy:** `anti_gad67.tif` from ZBB2 `stack_images/Misc/anti-gad67.tif` (420×616×1030, same grid as HuC-Cer).
- **Cell-density reference:** **HuC-Cer** pan-neuronal line from ZBB2 (Marquart et al. 2015). Saved as `elavl3.tif` for pipeline filename compatibility — this is a HuC-Cer cell-density proxy in ZBB space, not HCR elavl3 RNA and not an elavl3:GCaMP transgenic line.
- **Region labels (primary):** Pajevic computationally defined regions from ZBB2 `anatomy/pajevic1.tif`, morphed to ZBB space. Saved as `region_labels.tif`. This is the default parcellation for neuron assignment and region-level analysis — it labels ~99% of imaged neurons vs ~50% for the simplified Z-Brain mask. Region IDs are numeric (`region 123`); structure names are in the ZBB2 supplementary materials (Tabor et al. 2019 eLife Supp file 4), not in `anatomy.txt`.
- **Region labels (optional, named):** Simplified Z-Brain anatomical masks from ZBB2 `anatomy/z-brain.tif`. Saved as `zbrain_region_labels.tif`. Use with `anatomy.txt` when you need biologist-friendly names (e.g. “Optic tectum - stratum periventriculare”). Sparse (~50% of neurons unlabeled) — do not use as the primary assignment volume.
- **Zylbertal OT mask:** Dryad `OT_cells` is a **manual SPV ROI**, not Z-Brain or Pajevic region IDs. Use only as a coarse optic-tectum sanity check, not ground truth for parcellation.

**The coordinate system is everything.** Both datasets must be in the same ZBB space in µm. If at any point coordinates seem off (neurons landing outside the atlas volume, enrichment scores all near zero), the first thing to check is whether the coordinate axes are in the same order and orientation between the imaging and atlas data.

---

## How to think about the signal processing

Raw fluorescence `F` is not what you want. You want ΔF/F — the fractional change from a local baseline. The baseline should be estimated as a rolling low-percentile (8th percentile over a 60-second window), not a session mean, because the session mean is contaminated by the very events you are trying to detect. After ΔF/F, detrend linearly to remove photobleaching, then z-score per neuron so that neurons with different baseline variability are comparable.

The z-scored traces are what everything downstream operates on.

---

## How to think about event detection

You are not doing single-neuron spike detection. You are detecting population-level events. The right unit is the network activity trace: at each timeframe, what fraction of neurons are above their individual z-score threshold? This collapses the full neuron × time matrix into a single time series that captures collective behaviour.

A high-amplitude prolonged event (HAPE) is a sustained elevation of this network activity trace above its own baseline. Three criteria jointly define an event: the peak must exceed mean + 3 SD of the network activity distribution; the event must last at least 5 seconds (single-frame artefacts are excluded); and adjacent events separated by less than 30 seconds are merged into one (they are part of the same episode).

These numbers are starting points. In wild-type fish, genuine large bursts are rare and obvious. In epileptic fish they will be more frequent and larger. Do not over-tune these parameters to the validation data — the goal is a detector that would generalise.

---

## How to think about onset localisation

For each HAPE, you want to identify which neurons were the first movers — the ones that crossed their individual resting threshold earliest in the pre-event window. The logic is that seizures have an initiation zone, and the neurons in that zone should show excess above threshold slightly before the rest of the network.

The key subtlety here is that "first" is relative to the recruitment window of the whole event, not an absolute time. You identify the neuron that crossed threshold earliest and the neuron that crossed threshold latest (among all recruited neurons), and define the onset cohort as neurons that crossed within the earliest 10% of that window. This is robust to variation in seizure duration across events.

This gives you, for each HAPE, a set of onset neuron indices. Across all HAPEs in a recording, you accumulate onset counts per neuron: how many times was this neuron in the onset cohort? This onset count vector, combined with the spatial coordinates of each neuron, constitutes your empirical onset map.

---

## How to think about the atlas query

The GAD2 TIFF is a 3D intensity map in atlas voxel space. You need to sample it at the coordinates of each neuron. The steps are: convert neuron coordinates from µm to voxel indices (divide by voxel size, round to integer, clip to volume bounds), then index into the TIFF stack.

Before sampling, compute a GAD2 enrichment score rather than raw intensity. Divide the smoothed GAD2 volume by the smoothed cell-density volume (HuC-Cer, saved as `elavl3.tif`), then z-score the ratio across all brain voxels. This normalisation answers the right question: is this region GAD2-enriched beyond what its cellular density would predict? Regions that simply have lots of neurons will score near zero on this metric; regions that are genuinely GABAergic-dense relative to their size will score high.

Light Gaussian smoothing (sigma ~2 µm) before the division is appropriate because individual atlas voxels are noisy, and you are making claims at the level of brain regions, not individual voxels.

---

## How to think about the correlation

You have two vectors per fish: onset counts per neuron and GAD2 enrichment per neuron. Use Spearman rank correlation, not Pearson, because onset counts are discrete and skewed (most neurons have count zero, a few have high counts). The Spearman correlation is robust to this distributional asymmetry.

The more interpretable analysis, and the one you should prioritise for figures, is at the region level: aggregate neurons into Pajevic regions (from `region_labels.tif`), compute mean onset rate and mean GAD2 enrichment per region, and plot region-level scatter. Optionally map region IDs to Z-Brain structure names via nearest-neighbour lookup in `zbrain_region_labels.tif` for figure labels. This is interpretable to a biologist in a way that neuron-level scatter is not — you can say "region X shows both high GAD2 and high onset frequency" rather than just reporting a correlation coefficient.

---

## How to think about the null models

Two null models serve distinct purposes and both are required.

**Temporal shuffle:** Randomly circularly shift each neuron's time series by an independent random lag. *(Implemented in `notebooks/bursts_by_region.ipynb` — 100 permutations, regional HHI metric, saved in `run_meta.json` as `shuffle_null`.)* This preserves the autocorrelation structure of each neuron's trace (and therefore its individual burst statistics) but destroys the temporal coordination between neurons. Re-running the full pipeline on shuffled data tests whether the spatial clustering of onset neurons is a consequence of genuine temporal coordination, not an artefact of the detection method. If HAPEs and spatially clustered onsets emerge even in shuffled data, your detector is finding structure in noise.

**Spin test:** Randomly rotate the GAD2 regional map in 3D, reassign rotated region centroids to their nearest original region, and recompute the correlation. This preserves the spatial autocorrelation structure of the GAD2 map (adjacent regions stay similar to each other) but breaks its specific alignment with the onset map. It tests whether the observed correlation is above what any two spatially smooth brain maps would show just by virtue of being smooth. This is the critical test — without it, you cannot claim that the correlation is specific to GAD2 rather than being an artefact of spatial smoothness. Do 1000 permutations. Report the spin-corrected p-value alongside the Spearman r.

**Within-fish replication:** This is not a null model but a replication test. Run the full analysis on each fish independently and report the distribution of correlation coefficients. A consistent direction of effect across all five fish is strong evidence; an effect driven by one outlier fish is not.

---

## What can go wrong and how to catch it

**Coordinate mismatch.** If neuron coordinates are not in the same space as the atlas, the sampled GAD2 values will be meaningless. Check this early by loading one fish's coordinates and the HuC-Cer cell-density TIFF (`elavl3.tif`), converting coordinates to voxels, and visually confirming that the neuron cloud falls within the labelled brain volume. If neurons land in background voxels or outside the volume boundary, something is wrong with the coordinate transform.

**Baseline contamination.** If the session has many large bursts, the rolling percentile baseline can be pulled upward, making ΔF/F underestimate burst amplitude. Use a long enough window (60 s) and a low enough percentile (8th) to make this unlikely, but check by plotting a few individual neuron traces with the estimated baseline overlaid.

**Over-merging events.** If the minimum inter-event interval is too long, distinct seizure episodes get merged into one. If it is too short, a single prolonged event gets fragmented into many. Visualise the network activity trace with detected events marked before accepting any parameter set.

**Empty onset cohort.** If fewer than 5 neurons cross threshold in the pre-event window of a given HAPE, discard that event from the onset analysis. This happens legitimately for very fast events where the temporal resolution of the imaging doesn't resolve the recruitment sequence. It should not happen for the majority of events.

**Atlas resolution.** ZBB2 HuC-Cer and Zylbertal imaging `coords` use **1 µm per voxel index** on each axis (validated by in-brain registration on `Fish_1.mat`). Do not use 0.8 µm — that was a Z-Brain legacy value and scales overlays incorrectly. Pajevic and Z-Brain region masks in ZBB2 are downsampled 2× (`region_labels.tif`, `zbrain_region_labels.tif`); sample at `coords / 2` into the half-res grid. Double-check spacing if you swap atlas sources.

---

## What this pipeline is not

It is not a seizure classifier. It is not designed to distinguish seizure types, grade severity, or predict outcomes. It is a spatial epidemiology tool: given a set of large network events, where do they tend to start, and does that location correlate with a molecular marker?

It is also not a causal demonstration. Even a perfect positive correlation between GAD2-enriched regions and onset frequency would not prove that GAD2 depletion causes ictogenesis in those regions — it would be consistent with the hypothesis and motivate further experiments (e.g., targeted optogenetic manipulation). The pipeline produces the correlation; the biology produces the interpretation.

---

## Repository layout

```
seizure_onset_gad2/
├── AGENT.md                  ← this file
├── environment.yml
├── data/
│   ├── raw/                  # .mat files from Dryad
│   ├── interim/              # computed ΔF/F, z-scores, per-fish processed outputs
│   └── atlas/                # ZBB2 + UCL gad2 FISH: gad2.tif, elavl3.tif, region_labels.tif (Pajevic), zbrain_region_labels.tif, anatomy.txt
├── src/
│   ├── atlas_download.py     # selective ZBB2 zip extract + UCL gad2 montage builder
│   ├── fish_io.py            # load_fish_mat() for Dryad v7.3 and legacy .mat files
│   ├── io.py                 # load_fish(), load_atlas_tiff() (planned)
│   ├── preprocess.py         # compute_dff(), detrend_zscore()
│   ├── detect.py             # network_activity(), detect_hapes(), merge_events()
│   ├── onset.py              # resting_threshold(), find_onset_neurons(), build_onset_map()
│   ├── atlas.py              # compute_enrichment(), coords_to_voxel(), sample_at_coords()
│   ├── correlate.py          # neuron_level_correlation(), region_level_analysis()
│   └── nulls.py              # temporal_shuffle_null(), spin_test_3d()
├── scripts/
│   └── run_pipeline.py       # end-to-end run for one fish, saves results to interim/
├── notebooks/
│   ├── explore.ipynb           # Step 1: atlas QC, coordinate validation
│   ├── bursts_by_region.ipynb  # Step 2: burst detection, onset hotspots → saves data/interim/
│   └── gad2_vs_onset.ipynb     # Step 3: GAD2/elavl3 enrichment vs onset + spin test
└── results/
    └── figures/
```

All functions in `src/` should be stateless, take numpy arrays as inputs, and return numpy arrays or dataframes. No file I/O inside functions in `src/`. File I/O belongs in `scripts/` and `notebooks/`.

---

## External dependencies and versions

```yaml
name: seizure_gad2
channels: [conda-forge]
dependencies:
  - python=3.11
  - numpy>=1.26
  - scipy>=1.12
  - pandas>=2.1
  - matplotlib>=3.8
  - seaborn>=0.13
  - tifffile>=2024.1
  - scikit-image>=0.22
  - jupyterlab>=4.0
```

No deep learning frameworks are needed. No GPU is needed. The heaviest computation is the spin test (1000 rotations × region reassignment), which runs in a few minutes on CPU.

---

## Key references

- Zylbertal A & Bianco IH (2023). eLife 12:e78381 — source of the validation dataset
- Zylbertal A & Bianco IH (2023). Dryad doi:10.5061/dryad.q573n5tm5 — the actual data files
- Marquart GD et al. (2016). GigaScience — ZBB / Z-Brain bridging; ANTs registration to ZBB coordinates
- Tabor KM et al. (2019). eLife 8:e42687 — ZBB2 desktop bundle; Pajevic + Z-Brain parcellations; Zenodo doi:10.5281/zenodo.2560759
- Marquart GD et al. (2015). Front Neural Circuits — HuC-Cer pan-neuronal line in ZBB
- Alexander-Bloch AF et al. (2018). NeuroImage 182 — the spin test; read this before implementing the null model
- Burrows DRW, Rosch RE et al. (2023). J Neurosci 43(18):3259 — zebrafish seizure dynamics at single-cell resolution; the closest prior work methodologically
- Shainer I et al. (2023). Science Advances — mapzebrain atlas (related resource; **not** used for atlas downloads here)
