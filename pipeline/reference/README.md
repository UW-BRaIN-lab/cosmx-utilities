# Stage 4 reference profiles

InSituType (stage 4b) types cells semi-supervised against a genes × cell-types
reference profile matrix, restricted to the CosMx panel genes. One reference per
study; pick it at submit time with `REFERENCE_BASENAME`.

## GBM — CZI GBmap

We use the **CZI GBmap** "core" atlas at **annotation
level 4** (the finest level: 54 cell types — e.g. `AC-like`, `MES-like_hypoxia_MHC`,
`NPC-like_neural`, `TAM`/`Mono` subsets, `Oligodendrocyte`, `Endothelial`, lymphoid
subsets), values = **raw average expression** per cell type.

### Files

- `gbmap_level4_panel.csv` — the GBmap level-4 reference **restricted to the CosMx 6k
  panel genes**. Genes are the row index (HGNC symbols), cell types are columns. This
  is the committed, reproducible artifact and the input to `R/insitutype_typing.R`.

The full ~28k-gene GBmap export is **not** committed (~23 MB; mixes HGNC symbols and
Ensembl IDs). The committed CSV is the panel-restricted subset only.

- `gene_signatures.csv` — gene-signature modules (`module,gene`) for the Stage-5 Phase-2
  continuum-vs-hybrid scoring (`python/insitucnv_hybrid_continuum.py`): the four Neftel GBM
  malignant-state modules (AC/MES/OPC/NPC-like) + Cycling. The two axes (AC↔MES, OPC↔NPC) let the
  script test within-axis co-expression (continuum) vs cross-axis co-expression (two-state hybrid).
  Canonical literature signatures intersected with the CosMx 6k panel (off-panel genes dropped).

- `gbm_synaptic_channel_genes.csv` — a curated **neuronal-excitability / synaptic** gene
  panel for the GBM glioma-neuron-synapse question (ion channels, glutamatergic + GABAergic
  machinery, synaptic adhesion, gap junctions, the Neftel malignant states, proliferation,
  neuron spillover tracers), grouped by `module` / `submodule`. GBM-only: `MES_like`,
  `NPC_like`, `AC_like` and `OPC_like` are glioblastoma cell states and mean nothing in the
  retina cohort. Feeds `marker_pseudobulk.py --genes-csv` to draw a fixed-gene heatmap over
  Leiden clusters or cell types instead of data-driven top-N markers. `on_panel` records
  membership in `cosmx_6k_panel_genes.txt`: **75 of 106 are on the 6k panel; the other 31
  cannot be measured in the GBM cohort at all** (notably SCN3A, KCNH1/KCNH2, KCNJ10 and
  SLC12A5/KCC2 — so the NKCC1/KCC2 ratio is not computable and the Nav-alpha module is down
  to SCN2A/SCN8A). The compute step re-derives this check from the data and writes the
  skipped genes to `genes_missing.csv`.

### Provenance / how to regenerate

Source (local, not in this repo):
`~/keene-lab/GBM/GBmap/core_GBmap_results/core_GBmap_gene_by_annotation_level_4_raw_avg_expression.csv`

Restrict to the CosMx panel (run once, locally):

```bash
uv run python pipeline/python/prep_insitutype_reference.py \
    --reference-csv ~/keene-lab/GBM/GBmap/core_GBmap_results/core_GBmap_gene_by_annotation_level_4_raw_avg_expression.csv \
    --panel-h5ad <a per-slide stage-1 .h5ad or the stage-3a combined_qc.h5ad> \
    --output pipeline/reference/gbmap_level4_panel.csv
```

Then upload to Kopah so the Slurm typing job can stage it:

```bash
set -a; source pipeline/.env; set +a
AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID" \
AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY" \
S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL" \
    s5cmd cp pipeline/reference/gbmap_level4_panel.csv \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/reference/gbmap_level4_panel.csv"
```

The other GBmap annotation granularities (`..._by_cell_type_...`, `..._level_3_...`)
exist in the same source directory; swap the `--reference-csv` to retype at a coarser level.

## GBM — per-FOV donor / block / region annotations

`gbm_fov_annotations.csv` — one row per (Slide, FOV) with `Case`, `Block` and `Region`
across 64 slides and 38 cases (12,746 rows). `gbm_slide_name_crosswalk.csv` maps the
annotation file's `Canonical_slide_name` to `AtoMx_flatfile_folder`, which is the slide
token in our stage-1 cell ids (`<slide>_F<fov>_C<cell>`), so the join key is
`f"{folder}:F{fov}"`.

**A slide is not a donor.** Two tissue pieces from two different cases are mounted per
CosMx slide, and this cohort's FOV numbering runs continuously 1–200 across both, so the
pieces cannot be separated from the cell ids alone — only from this reference. Any
per-donor analysis must join it; `python/fov_annotations.py` (`load_fov_annotations`,
`annotate_cells`) does, and defaults to these two files;
`python/program_gap_by_group.py --group-by case` uses it the same way.

Postmortem regions are `Tumor bulk`, `Infiltrating edge` and `Contralateral uninvolved`.
Two more were added on 2026-11-23 with seven slides (lines 11427+ of the source sheet):

- `Surgical`: six slides of resected specimens, two cases per slide. Every one of those
  12 cases is also a postmortem case, and surgical tissue carries its own batch effect, so
  stage 3a gives these cells a PCA batch of their own (`<Case>_Surgical`, controlled by
  `SPLIT_BATCH_REGIONS`, on by default) instead of the patient's. Case + Block can repeat
  between surgical and postmortem tissue by coincidence (7488 A3, 7560 A2), so tell them
  apart by Region, never by Case + Block alone.
- `Nerve`: FOVs 55–120 of `7706-A7 plus nerves` (FOVs 1–54 are 7706 A7, contralateral
  uninvolved). They are not GBM study tissue, and `Case`, `Block` and `Region` all read
  `Nerve`. Drop them at stage 3a with `EXCLUDE_REGIONS=Nerve`.

Because of `Nerve`, `Case` and `Block` are read as text everywhere: a column that is a
number on some slides and text on others cannot be written to `.h5ad`.

The seven new slides were exported from AtoMx on 2026-11-23 as `Remaining-cohort part4
(11.22.26)`. AtoMx stripped spaces, hyphens and dots from the folder names
(`NP17-01317 A2 NP19-00472 A3` → `NP1701317A2NP1900472A3`), and the flat-file metadata carries
`Case`/`Block`/`Region`, including `Nerve` on 7706-A7 FOVs 55–120. One export name has a double
space (`NP21.11263.E3  NP21.11311.A3`), recorded as `Name_matches_canonical = no`.

Source of truth is `~/keene-lab/GBM/AtoMx annotations/` (`CosMx-GBM-annotations.csv`,
`CosMx-GBM-slide-name-crosswalk.csv`), whose `ANNOTATIONS-CHANGELOG.md` carries the full
version history and the curation traps — orientation half-swaps corrected on three slides,
irregular FOV ranges that are **not** a blanket 1–100 / 101–200 split, and known upstream
export gaps. Re-copy from there if that reference is revised, and keep `add-annotations.R`'s
`SLIDE_NAME_ALIASES` in sync with the crosswalk.

Two differences from the source files: the upstream annotation CSV is UTF-8-BOM and the
committed copy is plain UTF-8 (readers use `utf-8-sig`, which handles both), and the
crosswalk's `S3_flatfiles_path` column is **dropped** — it hardcodes a bucket name, and
every path in this repo is built from `$KOPAH_BUCKET` / `$KOPAH_PREFIX` instead.

## Retina / brain / optic nerve — combined ocular atlas

The retina study is 12 slides, **one donor per slide**, each carrying a cross-section of
**retina + optic nerve + brain**. Its reference is correspondingly a *combined* atlas —
**HRCA v2** (retina) + **Monavarfeshani** (posterior eye / optic nerve) + **Allen Brain
Cell Atlas** (cortex) — built with `pipeline/reference_builder/`
(`examples/retina_brain_ocular.R`), which rescales each source independently and prefixes
type names per source (`HRCA_`, `Mona_`, `Allen_`).

### Files

- `retina_combined_panel.csv` — the combined atlas restricted to the panel and with
  reviewed duplicate merges applied: **5,993 genes × 64 cell types** (97.1% of the 6,175
  panel genes are in the atlas; 68 raw types → 64).
- `retina_type_merges.csv` — the reviewed merge/drop spec: which duplicate source types
  collapse, and which taxonomy QC categories are dropped. See the section below.
- `retina_refit_panel.csv` — the refit reference: the panel with BOTH specs applied,
  **5,993 genes x 36 cell types**. This is what stages 73/74/80 read for the refit
  (`REFERENCE_BASENAME=retina_refit_panel.csv`), and it must be uploaded to Kopah under
  `${KOPAH_PREFIX}/reference/` before any of them runs. Rebuild it with the command in
  "The refit spec" below whenever the spec changes.
- `retina_type_merges_refit.csv` — the SECOND spec, for the refit: the whole 64-type list
  with every type kept, merged or dropped on the record, each row carrying who decided it
  and why. Applied to the 64-type panel it gives **53 types**. See the section below.
- `retina_hierarchy.json` — the InSituTree cell-type hierarchy over those 64 types
  (11 top-level branches, depth 4). Named types only — de novo leaves get added after
  triage, in lockstep with the CosMx-scale profile matrix.
- `cosmx_6k_panel_genes.txt` — the 6,175 gene probes of the **Human RNA 6k Discovery**
  panel, one per line. Derived from an exprMat header with `fov`/`cell_ID` and the
  `Negative*` (20) / `SystemControl*` (324) control probes dropped. Lets
  `prep_insitutype_reference.py` panel-restrict a reference *before* stage 1 exists.
  The GBM and retina studies run the same panel, so this file serves both.

### Provenance / how to regenerate

Source (local, not in this repo):
`~/keene-lab/retina-brain/HRCA-Monavarfeshani-Allen-combined-profile.csv`
(21,040 genes × 68 types).

Two steps — panel-restrict, then apply the reviewed merges:

```bash
uv run python pipeline/python/prep_insitutype_reference.py \
    --reference-csv ~/keene-lab/retina-brain/HRCA-Monavarfeshani-Allen-combined-profile.csv \
    --panel-genes pipeline/reference/cosmx_6k_panel_genes.txt \
    --output pipeline/reference/retina_combined_panel.csv
```

```bash
uv run python pipeline/python/merge_reference_types.py \
    --reference pipeline/reference/retina_combined_panel.csv \
    --spec pipeline/reference/retina_type_merges.csv \
    --output pipeline/reference/retina_combined_panel.csv
```

Marker sanity check on the result (all top-ranked in the expected type): RHO → rod,
NEFL → ganglion, MBP/PLP1 → oligodendrocyte, AQP4 → astrocyte, SLC17A7 → cortical
excitatory, GAD1 → interneuron, P2RY12 → microglia, MLANA → melanocyte,
CLDN5 → endothelium.

### Duplicate source types: what was merged, what competes, and why

Because each source atlas is prefixed rather than merged, one biological cell type recurs
once **per source**. Whether that split is worth keeping is a **signal-to-noise** question,
not a cosine question — two profiles at cosine 0.99 can still differ on a few high-count
genes, and two at 0.95 can differ only on genes that are near-zero in a real cell. So each
duplicate group was scored by *how many expected counts of a 400-count cell sit on genes
that differ ≥2× between copies*:

| group | copies | min cosine | discriminating counts / 400 | decision |
|---|---|---|---|---|
| oligodendrocyte | Mona / Allen | 0.9860 | **10** | **merged** → `Oligodendrocyte` |
| OPC | Mona / Allen | 0.9813 | **7** | **merged** → `OPC` |
| vSMC | Mona / Allen | 0.8777 | 42 | compete |
| microglia | HRCA / Mona / Allen | 0.9609 | 58 | compete |
| fibroblast | Mona / Allen | 0.9130 | 62 | compete |
| endothelial | Mona / Allen | 0.8542 | 64 | compete |
| pericyte | Mona / Allen | 0.8418 | 69 | compete |
| Schwann (myelinating vs not) | Mona | 0.9599 | 100 | compete |
| pigment epithelium | HRCA / Mona | 0.9561 | 108 | compete |
| astrocyte | HRCA / Mona / Allen | 0.9625 | **117** | compete |

Only oligodendrocyte and OPC are genuinely indistinguishable at CosMx depth; keeping those
apart just halves a large population by dataset provenance. The merge spec is
`retina_type_merges.csv`, applied by `python/merge_reference_types.py`.

**The surviving duplicates are confounded, and the reference cannot un-confound them.**
The astrocyte triple has plenty of discriminating signal, but inspect what carries it:

- **NEAT1** is the single largest discriminator (Mona 7.9 / HRCA 4.2 / Allen 1.6 expected
  counts per cell). Per-source means over *all* types are 4.62 / 1.83 / 0.71 — a
  **dataset-wide offset**, not astrocyte biology. NEAT1 is nuclear-retained, so this is
  the single-nucleus-vs-whole-cell assay signature.
- **SLC1A2** is 5.6 in Allen astrocytes and 0.1 in HRCA/Mona. A 56× gap on a core
  pan-astrocyte transporter is hard to read as regional tuning; GJA1 and AQP4 lean the
  same way (Allen 2–4× higher) while GFAP is even across all three.
- **GPC5 / NRXN1** (4.6 / 5.2 in Allen, ~0 elsewhere) plausibly *are* real cortical
  astrocyte identity — both are documented cortical astrocyte genes, and ambient neuronal
  contamination does not explain them (SNAP25 is 0.1 in Allen astrocytes vs 0.9 in Allen
  neurons).

So a real source-level technical offset sits on top of a possibly-real regional signal,
and the reference alone cannot separate them. That has two consequences:

1. **Do not read a flat InSituType astrocyte-copy call as regional identity.** Diagnostic:
   if copy assignment tracks `Region`, the distinction is plausibly real; if it tracks
   **cell area / total counts / nuclear fraction**, it is the NEAT1 assay offset sorting
   cells by segmentation quality. Only the second failure mode looks like success.

   ⚠ `79_atlas_duplicates.sh` ran the FIRST half of that test and the copies do track
   `Region` — HRCA astrocyte 60% retina, Allen 98% gray matter, Mona 61% optic nerve
   (2026-11-09). **The second half has not been run**, and the two are not independent here:
   regions differ in depth (gray matter 578 median counts against retina 448), so an offset
   that sorts cells by depth would also look regional. Test copy assignment against
   `total_counts` and `qc_area` WITHIN one region before calling the astrocyte split
   biology.
2. **The regional question is better answered downstream, on our own tissue.** "Do optic
   nerve astrocytes differ from brain astrocytes?" is a differential-expression test across
   `Region` *within* the astrocyte call — which uses our tissue rather than three labs'
   protocols, has real spatial ground truth, and can discover regional programs instead of
   being limited to what those atlases captured.

### Fine types within a source are also unresolvable at 6k depth

OFF- vs ON-midget ganglion = **0.9985**, cone vs S-cone = 0.9955, H1 vs H2 horizontal =
0.9953, Allen upper- vs deep-layer IT = **0.9969**. Unlike the cross-source duplicates
these are genuine biology from a single dataset, with no inter-atlas confound — they are
simply hard to call on ~400 counts.

### The refit spec: 64 → 53, and what is still pending

`retina_type_merges_refit.csv` is applied to the already-merged 64-type panel, so the chain
is three steps rather than two — panel-restrict, the original duplicate merges, then this:

```bash
uv run python pipeline/python/merge_reference_types.py \
    --reference pipeline/reference/retina_combined_panel.csv \
    --spec pipeline/reference/retina_type_merges_refit.csv \
    --require-complete \
    --output pipeline/reference/retina_refit_panel.csv
```

`--require-complete` is the point of the file: every one of the 64 types has a row, so a type
cannot be forgotten, and `keep` rows record the decision to leave one alone. The extra
`status`, `decided_by` and `note` columns are ignored by the script and carried for the reader.

| decided | types | source |
|---|---|---|
| lymphoid dropped (T, B, NK) | 3 | SME 2026-11-10 — H&E on every case, no concerning inflammation |
| hippocampus + both spiny-neuron types dropped | 3 | SME — blocks are cortex and subcortical white matter only |
| 4 cortical excitatory → `Excitatory neuron` | 4→1 | SME — "excitatory neuron is sufficient, without the deep vs superficial labelling" |
| `HRCA_microglial cell`, `Mona_fibroblast` dropped | 2 | `79_atlas_duplicates.sh` |
| 27 retinal types -> 10 | 17 | retina specialist 2026-11-25 |

The retinal collapse, as she approved it: `Cone photoreceptor` (2), `Midget bipolar cell`
(2), `Cone bipolar cell` (10), `Amacrine cell` (4), `Horizontal cell` (2), `Midget ganglion
cell` (2), `Parasol ganglion cell` (2); `HRCA_retinal rod cell`, `HRCA_rod bipolar cell` and
`HRCA_retinal ganglion cell` keep their own columns. The last is HRCA's catch-all for
ganglion cells that are neither midget nor parasol, so folding it into either would assert a
subtype it does not claim.

She asked first whether collapsing loses the per-cell expression data. It does not — the
collapse changes which label a cell is assigned, not what was measured in it — and that
answer is what the approval rests on.

**64 -> 36 types.** Measured on the collapsed reference, pairs at cosine >= 0.99 fall from
**29 to 5**, and the >= 0.98 band from 131 to 18.

⚠ **Three groups stay above 0.99, and they are not all ours to fix:**

| group | cosine | whose call |
|---|---|---|
| `HRCA_retinal ganglion cell` / `Midget ganglion cell` / `Parasol ganglion cell` | 0.9944-0.9965 | hers: midget and parasol stay apart. Dropping the catch-all would not dissolve it either, since midget-parasol is 0.9944 on its own |
| `Midget bipolar cell` / `Cone bipolar cell` | 0.9946 | hers: her table keeps midget bipolars separate from the diffuse/other group |
| `Allen_CGE interneuron` / `Allen_MGE interneuron` | 0.9909 | **ours, and never asked** — the neuropathologist settled excitatory granularity and was not asked about the inhibitory trio |

So the one-arm-captures-the-pinning failure can still recur inside those three. The way to
settle it is `77_reference_calibration.sh` on the refit: if midget and parasol ganglion split
927-vs-0 the way OFF and ON midget did, that measurement is a far better basis for going back
to her than asking again now.

**13 rows are still `pending`**, all ours: the cortical inhibitory trio, the two smooth-muscle
copies, pericyte, endothelium, the Schwann pair and the Mona pigment pair. They carry `keep`,
so the spec is applicable as it stands.

⚠ **The unweighted mean is right for cross-atlas duplicates and biased for this merge.**
Averaging columns is well defined when the copies are one cell type rescaled per source, which
is what the original spec does. `Excitatory neuron` is different: it collapses four *distinct*
Allen types with real and unequal abundances in tissue, where the correct profile is the
abundance-weighted mean. An unweighted mean over-weights the rare class (deep-layer
near-projecting) against the common one (upper-layer IT). The fix is to relabel upstream and
re-derive with `getRNAprofiles()` from the raw atlas H5ADs — see RETINA_TYPING.md for where
those live — or to pass per-source cell counts as weights. Until one of those happens, the
merged excitatory profile is approximate, and it is the only within-source merge in the spec.

### Why the hierarchy, and what it is for

With 64 near-collinear types competing flat, the EM is confident about none of them and
low-count cells fall through into the de novo sink — the mechanism behind the 66–74%
single-cluster collapse in the AtoMx Refit=FALSE calls. `retina_hierarchy.json` addresses
that, but note **what** it buys, which is not "collapsing the astrocytes":

- The **broad call is made first and is robust** — `Astrocyte` vs `Retinal_neuron` vs
  `Vascular` is an easy decision even at 400 counts.
- The **hard call is deferred to its own node, with a readable posterior.** The astrocyte
  triple only ever competes against itself; ON- vs OFF-midget only inside
  `Ganglion → Midget_ganglion`. If those posteriors come out near-uniform, that *is* the
  finding — the distinction is unsupported at this depth, and you collapse to the parent
  without ever having corrupted the broad call. Averaging up front commits to that
  conclusion before there is any evidence for it.
- Cells that fit nothing surface as **low posterior**, not as a de novo cluster.

The shape is 11 top-level branches over 64 leaves, depth 4:

```
Retinal_neuron (27)  Photoreceptor · Bipolar{Rod,Midget,Diffuse,Other} ·
                     Amacrine · Horizontal · Ganglion{Midget,Parasol,Other}
Cortical_neuron (10) Excitatory · Inhibitory · Striatal
Vascular (6)         Endothelial · Mural
Myeloid (4)          microglia ×3 + macrophage
Astrocyte (3) · Oligodendrocyte_lineage (3) · Lymphoid (3) · Pigmented (3)
Peripheral_glia (2) · Fibroblast (2) · Mueller_glia (1)
```

Single-leaf branches (`Mueller_glia`) mirror the GBM hierarchy's proven
`"Neuron": ["Neuron"]`. If `runInSituTree` objects to the depth-4 sub-branches, flatten
`Bipolar` and `Ganglion` to single nodes first — that costs only the isolation of the
hardest pairs.

**The hierarchy currently covers the 64 named types only.** InSituTree does no platform
rescaling, so its `--reference` must be CosMx-scale profiles from one InSituType
`RESCALE=true` run (`python/prep_insitutree_profiles.py`), and the kept de novo leaves must
be added to the hierarchy **in lockstep** with that profile matrix. Until then this file is
not runnable against `85_insitutree.sh`.
