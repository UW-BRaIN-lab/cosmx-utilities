# Retina / brain / optic-nerve cell typing — run book

Semi-supervised InSituType typing of the retina study on Hyak Klone, using the same
stage-1 → stage-4 machinery as the GBM cohort. This file is the run sequence; the
reference itself (and an important caveat about it) is documented in
`pipeline/reference/README.md`.

## Study design

12 slides, **one donor per slide**. Every slide carries a cross-section of **retina +
optic nerve + brain**, so the reference is a *combined* ocular/brain atlas
(`retina_combined_panel.csv`, 5,993 genes × 64 types) rather than a single-tissue one.
Duplicate source types were reviewed by a count-discrimination test: oligodendrocyte and
OPC were merged (only 10 and 7 of 400 expected counts distinguish the copies), the rest
compete, and the Allen `Splatter`/`Miscellaneous` QC categories were dropped as
generic-neuron attractors. See `pipeline/reference/README.md`.

The flat-file metadata has a per-cell **`Region`** column — `Retina`, `Optic nerve`,
`Gray matter`, `White matter`, `Adjacent soft tissue` — which stage 1 carries into `obs`
for free. Two consequences worth holding onto:

- **`Region` is biology, not batch.** The PCA/QC batch is the donor, and since one donor
  == one slide, `BATCH_COL=slide_id`.
- **`Region` is the typing validation axis.** Retinal types must land in `Retina`, Allen
  cortical types in `Gray`/`White matter`, and Mona optic-nerve types in `Optic nerve`.
  A retinal rod call in cortex is a typing failure you can see without any ground truth.

Per-region sequencing depth differs a lot, and the optic nerve is the shallowest —
median counts / genes per cell on `eyes7517`:

| Region | cells | median counts | median genes |
|---|---|---|---|
| White matter | 29,834 | 420 | 319 |
| Optic nerve | 21,002 | **318** | 248 |
| Retina | 8,428 | 630 | 460 |
| Gray matter | 6,040 | 693 | 499 |
| Adjacent soft tissue | 1,032 | 153 | 122 |

Scale: ~66k cells/slide → **~900k cells**, ~840k after QC. That is well under the 2.33M
Wenyu cohort that `80_insitutype.sh` typed in one job, so this study needs **no anchor
stage and no sharding** — a single flat fit is fine.

## Setup (once)

Run from a **separate Klone checkout with its own `pipeline/.env`** — the slurm scripts
`source pipeline/.env` with `set -a`, so anything defined there beats a submit-time
`VAR=... sbatch ...`. This is the same isolation the full-cohort run used.

```bash
cd ~
git clone git@github.com:UW-BRaIN-lab/cosmx-utilities.git cosmx-utilities-retina
cd cosmx-utilities-retina
cp pipeline/.env.example pipeline/.env
```

Then set in `pipeline/.env` (on top of the Kopah keys and `APPTAINER_*` paths):

```ini
SOURCE_S3_PREFIX=CosMx-retina/CosMx-retina-brain-segmentation-test-4.1.26
KOPAH_PREFIX=cosmx-retina
MANIFEST=/mmfs1/home/emilyek/cosmx-utilities-retina/pipeline/manifest_retina.csv
BATCH_COL=slide_id
BATCH_VARIABLE=slide_id
COHORT=
MIN_GENE_COUNTS=50
MAX_AREA=50000
MAX_NEGPROBE_PROP=0.1
REFERENCE_BASENAME=retina_combined_panel.csv
QC_COLOR=slide_id,Region,leiden
```

`MAX_AREA=50000` is the one QC threshold that differs from GBM: retinal/optic-nerve glia
are genuinely large (median 10,086 px), and GBM's `30000` discards 3.6% of cells against
`50000`'s 0.9%, while still catching merged-segment doublets.

Kopah layout, following the existing convention (raw flat files sit outside
`KOPAH_PREFIX` because `migrate_s3_to_kopah.py` mirrors the source key):

| what | Kopah location |
|---|---|
| raw flat files | `s3://brainlabkg/CosMx-retina/CosMx-retina-brain-segmentation-test-4.1.26/…` |
| pipeline outputs | `s3://brainlabkg/cosmx-retina/{anndata,stage3,stage4}/` |
| reference | `s3://brainlabkg/cosmx-retina/reference/retina_combined_panel.csv` |

## Stage 0 — migrate + stage the reference

Build the manifest (12 rows). Manifests are generated, not committed — note the
`--export-batch` filter, without which the prefix yields each slide **twice** (it holds an
initial segmentation and a resegmentation side by side, plus a norefit export):

```bash
uv run python pipeline/python/build_manifest.py \
    --source-bucket keene-cosmx-data \
    --source-prefix CosMx-retina/CosMx-retina-brain-segmentation-test-4.1.26 \
    --export-batch Resegmentationcosmxretinabrain22626_01_04_2026_15_10_18_504 \
    --output pipeline/manifest_retina.csv
```

Mirror the flat files S3 → Kopah (skips the ~640 MB/slide `_tx_file` by default). No
`--manifest` flag needed — `build_manifest.py --output` and `migrate_s3_to_kopah.py
--manifest` both default to `$MANIFEST`, which `.env` sets:

```bash
uv run python pipeline/python/migrate_s3_to_kopah.py --dry-run
```

```bash
uv run python pipeline/python/migrate_s3_to_kopah.py
```

Stage the reference:

```bash
set -a; source pipeline/.env; set +a
AWS_ACCESS_KEY_ID="$KOPAH_ACCESS_KEY_ID" \
AWS_SECRET_ACCESS_KEY="$KOPAH_SECRET_ACCESS_KEY" \
S3_ENDPOINT_URL="$KOPAH_ENDPOINT_URL" \
    s5cmd cp pipeline/reference/retina_combined_panel.csv \
        "s3://${KOPAH_BUCKET}/${KOPAH_PREFIX}/reference/retina_combined_panel.csv"
```

The hierarchy JSON is read from the repo, not Kopah, so it needs no upload.

## Stage 1 — flat files → per-slide AnnData

12 slides, so override the array (the `#SBATCH --array=1-57` in the file is for GBM):

```bash
sbatch --array=1-12 pipeline/slurm/10_flatfiles_to_anndata.sh
```

## Stage 3a — concatenate + QC

```bash
sbatch pipeline/slurm/20_concat_qc.sh
```

Check in the log: `Cohort filter DISABLED`, ~840k of ~900k cells kept, and **12
`slide_id` batches**.

## Stage 3b/3c — batch-corrected PCA + Leiden

**Run these.** InSituType does not read the PCA, so it is tempting to skip them, but the
cost is larger than it looks:

- `40_cluster.sh` (3c) stages 3b's `embedding.h5`, so skipping 3b skips 3c as well — no
  Leiden, no UMAP, no `cosmx_clustered.h5ad`.
- `90_write_celltypes.sh` stages `cosmx_clustered.h5ad`, so without 3b/3c there is **no
  `cosmx_typed.h5ad`** at the end — nothing with `cell_type` in `obs` for Napari or any
  spatial work. (`81_diagnose_typing.sh` deliberately reads `combined_qc.h5ad` plus the
  result h5 instead, so the diagnostics do not depend on this — but that routes around the
  gap rather than closing it.)
- What they provide is the **reference-free** evidence this study most needs: a Leiden ×
  `cell_type` crosstab (`85d`) checks that the typing respects unsupervised structure,
  which matters precisely because a 64-type collinear reference leaves the EM unconfident.
  A UMAP coloured by `Region` is also the most direct read on whether retina / optic nerve
  / brain separate at all, and `QC_COLOR=slide_id` shows whether the 12 donors mix.

`BATCH_VARIABLE` (3b, R) must match `BATCH_COL` (3a, Python) — both are set in `.env`
above so they cannot drift:

```bash
sbatch pipeline/slurm/30_pearson_pca.sh
```

```bash
sbatch pipeline/slurm/40_cluster.sh
```

⚠️ 3b needs `APPTAINER_SCPEARSON`, and `scpearsonpca.sif` was **purged** from
`/gscratch/glioblastoma/$USER/containers/` in the August 2026 cleanup. Check first, and
rebuild if absent — `scpearsonpca.def` is pinned (dated Posit snapshot + commit SHA), so
the rebuild is reproducible; the build command is in its header and takes ~20–40 min on a
login node.

Aside on method: scPearsonPCA exists rather than rapids-singlecell's
`normalize_pearson_residuals` because at ~8M cells the rapids path densifies an
n_cells × n_genes residual matrix that will not fit a 46GB L40S. At retina's ~840k × 2000
HVGs (~6.7GB dense) that constraint does not bind — but swapping methods would need new
code and would make retina-vs-GBM comparison murkier, so rebuild the pinned container.

## Stage 4a — InSituType input

```bash
sbatch pipeline/slurm/70_prep_insitutype.sh
```

Produces `cosmx-retina/stage4/insitutype_input.h5` (gene counts CSC + per-cell negprobe
mean). Everything below reads that one file.

## Stage 4a′ — gene selection (FAQ pruning)

The 6k FAQ recommends typing on a well-chosen 3,000–5,000 gene subset. `INPUT_KEY` is
what points 73/74 at a plain stage-4a input instead of the full-cohort anchor.

⚠️ **`73`/`74` default `STAGE4_DIR` to `stage4_anchor`**, not `stage4` like `70`/`80` — they
were written for the full-cohort anchor workflow. `INPUT_KEY` redirects only the *input*, so
their **outputs** still land under `stage4_anchor/`. Either set `STAGE4_DIR=stage4` in `.env`
so all four stages agree, or take the `stage4_anchor/` path when passing `KEEP_GENES` on to
`74` and `80`. Check with `s5cmd ls "s3://$KOPAH_BUCKET/$KOPAH_PREFIX/"` rather than
assuming.

```bash
INPUT_KEY=stage4/insitutype_input.h5 sbatch pipeline/slurm/73_select_genes.sh
```

Read `gene_selection_summary.txt` in the job output. If the kept union is outside
3,000–5,000, sweep and resubmit — e.g. to keep fewer genes:

```bash
INPUT_KEY=stage4/insitutype_input.h5 BG_MULT=5 REF_QUANTILE=0.6 \
    sbatch pipeline/slurm/73_select_genes.sh
```

Expect a *different* number than the ~4,375 from the earlier flat-file diagnostic: that
used max-enrichment across data clusters, this uses the FAQ union (above-background OR
informative in ≥1 reference profile).

## Stage 4a″ — de novo K sweep

`insitutype()` picks K by minimum AIC on only a **2,000-cell** subset, which is how the
GBM pilot's `10:20` returned 20 — the ceiling, not an optimum. Sweep it explicitly, and
run it **twice** to see whether pruning moves K (it did for GBM: 22 → 27, because the
per-cluster AIC penalty is `2 × n_genes`):

```bash
INPUT_KEY=stage4/insitutype_input.h5 sbatch pipeline/slurm/74_choose_k.sh
```

```bash
INPUT_KEY=stage4/insitutype_input.h5 \
    KEEP_GENES=stage4/gene_selection/kept_genes.txt \
    K_SWEEP_OUT=k_sweep_pruned \
    sbatch pipeline/slurm/74_choose_k.sh
```

Confirm in `k_sweep_summary.txt` that the minimum is **interior** (not `CENSORED` at the
range edge); widen `K_SWEEP_RANGE` if it isn't. Defaults are the validated fast ones
(`K_SWEEP_SUBSET=10000`, `K_SWEEP_REPS=2`) — the 20000/3 combination takes ~11 h and
dies at walltime without writing anything.

## Stage 4b — semi-supervised InSituType

Pass the chosen K as a **single value, not a range**: a range makes `insitutype()` re-run
its own 2,000-cell K selection, which is the flaw the sweep exists to avoid.

```bash
N_CLUSTS=<K from the pruned sweep> \
    KEEP_GENES=stage4/gene_selection/kept_genes.txt \
    sbatch pipeline/slurm/80_insitutype.sh
```

`RESCALE=true` / `REFIT=false` are the defaults and are what we want: rescale gives the
gentle platform correction (and the `$profiles` that InSituTree will later need), refit
is the aggressive variant we avoid.

## After the fit — triage before anything else

**1–2 are one job.** `81_diagnose_typing.sh` reads the stage-4b result and the stage-3a
AnnData directly, so it runs the moment `80` finishes — no 3b/3c, no writeback needed:

```bash
HIERARCHY_BASENAME=retina_hierarchy.json sbatch pipeline/slurm/81_diagnose_typing.sh
```

1. **Spatial concordance** — modal `Region` and its share per type, plus the same
   aggregated by source atlas (HRCA types should concentrate in `Retina`, Allen in
   `Gray`/`White matter`, Mona in `Optic nerve`). It flags **spatially diffuse** types —
   modal share under 40% with ≥1000 cells — which is what a low-signal catch-all looks
   like, and the quantitative form of the neuropathologist's "cells inappropriately
   everywhere".
2. **Sibling adjudication** — for every terminal competition node in the hierarchy, the
   normalized mutual information of the sibling choice against `Region` versus against
   `qc_area` / `total_counts` / `qc_genes_detected` (quantile-binned to the same
   cardinality so the numbers are comparable). `Region` higher → real regional biology,
   keep the split. Technical higher → the assay offset sorting cells by segmentation
   quality, collapse that node to its parent. It also reports NEAT1 fold-change across
   siblings and which sibling carries it, since NEAT1 is the direct assay-offset probe.

   **Read both numbers, not just the region one.** A node whose siblings sort by cell area
   still yields a confident, spatially-structured-looking call, because segmentation
   quality itself varies by tissue. That is the failure mode that looks like success.
3. **De novo characterisation** — `pipeline/python/inspect_denovo_profiles.py` on the
   result's `/profiles`: per de novo cluster, top specific markers, nearest named type by
   cosine, and size. Expect at least one flat low-signal sink; the question is how much
   smaller it is than the 66–74% seen in the AtoMx Refit=FALSE calls.
4. **Marker heatmap** — `profile_marker_inputs.py` (compute on Klone) then
   `marker_heatmap.R` (render on the Mac — the InSituType SIF has no ComplexHeatmap).

## Stage 4c — write cell types back

```bash
sbatch pipeline/slurm/90_write_celltypes.sh
```

Produces `cosmx-retina/stage4/cosmx_typed.h5ad` — `combined_qc` obs plus `cell_type` and
`insitutype_prob` — which is the artifact downstream spatial work and Napari re-colouring
read. Requires 3b/3c (it stages `cosmx_clustered.h5ad`).

## Stage 4d — InSituTree

`pipeline/reference/retina_hierarchy.json` is already built: 11 top-level branches over
the 64 named types, depth 4. Two things must happen before `85_insitutree.sh` can run:

1. **CosMx-scale profiles.** InSituTree does no platform rescaling, so its `--reference`
   must come from the `RESCALE=true` InSituType run above, via
   `python/prep_insitutree_profiles.py` — not from `retina_combined_panel.csv`.
2. **De novo leaves added in lockstep.** Every hierarchy leaf must be a column of that
   profile matrix and vice versa, so the kept de novo clusters from triage need leaves
   (a `Low_signal` branch for the sink, and whichever real programs survive).

Then:

```bash
TREE_PROFILES_BASENAME=retina_insitutree_profiles.csv     HIERARCHY_BASENAME=retina_hierarchy.json     sbatch --account=glioblastoma --partition=gpu-l40s --qos=gpu-l40s     pipeline/slurm/85_insitutree.sh
```

What the hierarchy is *for* is worth being precise about: it does not decide that the
three astrocyte copies are one thing. It makes the broad call first (robust at 400 counts),
then defers the hard call to its own node where you can read the posterior — and a
near-uniform posterior there is itself the answer. See
`pipeline/reference/README.md`.

Note the **regional astrocyte question is not answered by the typing at all**. Call
astrocytes as one population, then test differential expression across `Region` within
them: that uses our own tissue instead of three labs' protocols, has real spatial ground
truth, and can discover regional programs rather than being limited to the atlases.

## ⚠ KNOWN CONTAMINATION — must be revisited before anything is published

**`denovo_fibroblast`'s profile carries ~9% ciliary body and cornea.** Accepted deliberately
on 2026-11-04 to get an exploratory InSituTree run out; it is not a finished result.

The SME excluded 57 FOVs on `uwa7761eyes` (2–15, 24–33, 36–68) as ciliary body / cornea,
tissue no type in the HRCA + Monavarfeshani + Allen reference covers. Stage 1 predates that
exclusion, so those cells went through QC and typing carrying the stale AtoMx `Region`
(which labels them `Retina`). Measured against the stitched Napari metadata:

| | |
|---|---|
| cells in those 57 FOVs | 15,384 (14,433 typed) |
| of them called `a` | 64.5% |
| `a` cells inside those FOVs | 9,304 — **9.1% of `a` cohort-wide**, 72% of `a` on that slide |

`denovo_fibroblast` is derived from `a`, so roughly a tenth of its profile is that tissue.
Because the profile is frozen into the InSituTree reference, the contamination then competes
at the TOP node against `/Fibroblast`, `/Pigmented` and `/Vascular/Mural` for the whole
cohort — not only on that donor.

**Why no flag fixes it.** `prep_insitutree_profiles.py` never reads cells; it takes the
already-aggregated `/profiles` matrix out of the InSituType result, where the mean over `a`
was computed when InSituType ran. `--fov-annotations` on stage 70 keeps those cells out of
the InSituTree *run*, which is worth doing on its own — InSituTree has no de novo escape
hatch and would otherwise force all 14,433 into some leaf, most likely the Fibroblast and
Pigmented leaves whose counts are the agreed test of whether `denovo_fibroblast` is right.
But the *profile* is upstream of both.

**To clear it, one of:**

1. Re-run stages 1 → 4 with `--fov-annotations` + `--exclude-regions EXCLUDE_not_in_atlas`.
   Clean, and necessary anyway if `uwa7761eyes` is dropped entirely. Note that de novo
   letters are arbitrary per run — every letter-keyed decision and table has to be re-mapped
   by profile cosine afterwards.
2. Recompute the `denovo_fibroblast` column from cells, filtered, instead of from
   `/profiles`. Gate it on the scale check this file's sibling script warns about:
   recompute `a` UNFILTERED first and confirm it reproduces `/profiles['a']`, since every
   column of the InSituTree matrix must share one scaling or the per-branch likelihoods are
   incomparable.

### What the 2026-11-04 re-run with the exclusion showed

Stage 70 dropped **14,433 cells (1.7% of 849,510), leaving 835,077**, and `82` was re-run
against the filtered cohort. Two independent confirmations that the exclusion hit the right
cells: `a` fell 102,468 → 93,164, a drop of **9,304**, matching the count measured separately
from the stitched Napari metadata; and the cohort's dominant region flipped from Retina 23.3%
to Gray matter 23.5%, which is what must happen when 14,433 cells wrongly labelled Retina go.

**The ciliary cells were spread across `a`, not concentrated.** Leiden component 11 (3,960
cells, 581 median counts — the deepest) vanished entirely; component 5 lost 3,224; every other
component lost a few hundred. Component 22 lost only 48 of 6,338 and is **not** ciliary.

**`a` is a low-signal population almost throughout.** Against a cohort median of 369 counts,
after the exclusion exactly ONE of its nine components sits above cohort depth:

| component | % of `a` | median counts | vs cohort | nearest (cosine) | runner-up gap |
|---|---|---|---|---|---|
| 5 | 51.2 | 190 | 51% | Mona_fibroblast (0.670) | 0.012 |
| 4 | 9.9 | 218 | 59% | Mona_fibroblast (0.771) | 0.004 |
| 0 | 9.7 | 101 | 27% | Mona_fibroblast (0.715) | 0.006 |
| 3 | 7.1 | 236 | 64% | Mona_pericyte (0.666) | 0.007 |
| **22** | 6.8 | **447** | **121%** | Mona_fibroblast (0.635) | 0.004 |
| 6 | 6.4 | 234 | 63% | HRCA_microglial (0.580) | 0.000 |
| 2 | 3.1 | 209 | 57% | HRCA_microglial (0.688) | 0.009 |
| 1 | 2.9 | 256 | 69% | Mona_endothelium (0.689) | 0.006 |
| 7 | 1.0 | 124 | 34% | Mona_fibroblast (0.708) | 0.006 |

**Do not read the `nearest` column as a branch assignment for `a`.** Every runner-up gap above
is ≤0.012, and in each case the two types sit under DIFFERENT top-level branches (fibroblast vs
pericyte vs microglia). That is the top of a flat distribution, not a discrimination — which is
what cells at 27–69% of cohort depth should produce. A tie WITHIN a branch is fine and expected,
since the reference is collinear there by design (component 3's pericyte-vs-smooth-muscle,
component 12 of `o`'s H1-vs-H2 horizontal).

**Consequence: `denovo_fibroblast` was NOT built this round.** A leaf built from `a`'s
fibroblast-nearest components would be dominated by component 5 — half of `a`, at half cohort
depth — on a 0.012 margin over pericyte. `a` gets no leaf until this is resolved; see the
component 22 question below.

### Component 22 — a candidate the decomposition surfaced

6,290 cells, 6.8% of `a`, and the only component at or above cohort depth (447 counts, 331
genes vs 369/288). Region-coherent at 84.8% retina, and 91.8% of its Leiden cluster is `a`, so
it is a tight population rather than a slice of a larger one. Its best reference match is only
0.635, with pericyte 0.004 behind.

**Colouring it in Napari.** `pipeline/reference/napari_splits_retina.csv` breaks it out as its
own value so the neuropathologist can see it rather than read about it:

```
label,column,values,new_name
a,leiden,22,a_deep_retinal
```

Pass it to the metadata writer with `--split-spec`, and point `--combined-h5ad` at
**`cosmx_clustered.h5ad`**, not `combined_qc.h5ad` — the split needs `obs['leiden']`, which
only the clustered file carries:

```
uv run python scripts/celltypes-to-napari-metadata.py \
    --typing-h5 insitutree_result.h5 \
    --combined-h5ad cosmx_clustered.h5ad \
    --split-spec pipeline/reference/napari_splits_retina.csv \
    --column insitutree --out-dir retina_napari_insitutree \
    --merge-into retina_napari_metadata_merged
```

This rides along with the single deferred `_metadata.csv` regeneration that will also carry
the InSituTree calls and the corrected `uwa7761eyes` Region — one new file, not three.

A split that matches no cell is a FATAL error, not a warning. The whole point is to make a
population visible; one that silently moves nothing leaves it indistinguishable from the
cluster around it, and the output looks entirely normal to whoever opens it.

Deep AND matching nothing is the combination that separates a population the atlases lack from
a flat low-signal pool: a faint cluster matches nothing BECAUSE it is faint, and this one is not
faint. It is the strongest candidate in `a` for the sclera / choroidal stroma that §02 of the
review page originally asked the neuropathologist about. Not named or given a leaf without her
— flagged for the next review.

**Read any InSituTree result from this run with the 57 FOVs filtered out at analysis time**
— one slide, a known FOV list — or the Fibroblast and Pigmented leaf counts will look
inflated for a reason that has nothing to do with the hierarchy working.

Related and also open: correcting `Region` in the pipeline at all requires re-running stage 1,
and `--exclude-regions` drops those cells *before* QC stats, HVG and PCA, which changes the
clustering and the fit. So it has to happen before InSituTree, not after.

## De novo leaves in the hierarchy — RUN AND VALIDATED, awaiting neuropathology sign-off

The 2026-11-04 sign-off dissolved ten de novo letters on the premise that the hierarchy would
absorb them into the named types they resembled. The first InSituTree run shows it does not,
for a reason that was measurable beforehand: **those branches' named profiles never fit this
data.**

| branch | its named leaves won | the de novo letter won | ratio |
|---|---|---|---|
| Retinal_neuron/Ganglion/Other_ganglion | 132 | `n` 15,039 | **113.9x** |
| Cortical_neuron/Excitatory | 244 | `c,i,k` 23,352 | **95.7x** |
| Cortical_neuron/Inhibitory | 222 | `r,q` 8,483 | **38.2x** |
| Vascular/Endothelial | 2,224 | `j` 44,513 | **20.0x** |
| Myeloid | 2,821 | `f` 48,058 | **17.0x** |
| Oligodendrocyte_lineage | 15,723 | `h,d` 169,620 | **10.8x** |
| *Astrocyte — already has de novo leaves* | *6,052* | *`m,s` 147,183* | *24.3x* |

Counts are from the flat InSituType run, where all 83 types competed freely. Forcing cells to
choose among profiles that lost by these margins does not produce a cautious answer — it
produces a confident wrong one: `Allen_Deep-layer near-projecting`, a rare L5/L6 subset, took
**99.5%** of its branch at a posterior of 1.000.

**Do not use the posterior to catch this.** Every contest in that run returned a median
posterior of 1.000 at the theoretical maximum against chance. A multinomial likelihood over a
few hundred counts and thousands of genes saturates, so the posterior is 1.0 whether the call
is right or wrong — including through any `--min-prob` filter. The flat-run count is the test
that works; `86_insitutree_resolution.sh` with `FLAT_RESULT_BASENAME` computes it.

**The control is in the same run.** `Astrocyte` is this proposal already implemented, and it is
the healthiest node in the tree: 55.5 / 35.5 between its two de novo leaves, both populations
surviving. At 24.3x it sits in the middle of the table, so there is no line that includes
Excitatory and excludes Oligodendrocyte_lineage.

**Prepared, not applied.** The current `retina_stage4.csv` and `retina_hierarchy.json` are left
alone so the 66-leaf run stays reproducible. The proposal is a parallel pair:

```
DENOVO_ANNOTATIONS=retina_stage4_denovo_leaves.csv \
  HIERARCHY_BASENAME=retina_hierarchy_denovo_leaves.json \
  TREE_PROFILES_BASENAME=retina_insitutree_profiles_denovo_leaves.csv \
  sbatch pipeline/slurm/83_prep_insitutree_profiles.sh
```

then 85 with the same `HIERARCHY_BASENAME` and that `TREE_PROFILES_BASENAME`. **76 leaves,
76 columns, lockstep verified locally.** 12 letters kept, 7 dropped — `a` (low signal), `o`
(components span several branches), `g`/`b`/`l` (stress state), `e` (incoherent), `p` (9 cells).

**Naming:** annotation first, number last, matching `denovo_astrocyte_1`; numbered only where a
branch takes more than one, so a unique leaf is not `_1` with no sibling. The finer identity
(`r` is SST+, `d` is newly-formed oligodendrocyte) stays in the annotations CSV rather than in
a type name that every downstream table would inherit as a claim.

**This reverses part of her decision, so it is her call.** The justification is new information
— the tree demonstrably mis-assigned those cells — which is what warrants reopening it. One
caveat to put to her honestly: a de novo profile wins back the cells it was fit to, so this
re-derives the InSituType partition rather than testing it. The evidence that these are real
populations remains the markers and regional distribution, not their size in the tree.

### Which hierarchy is which

Four leaf sets now exist and the numbers get mixed up, so count them from the file rather
than from memory. **Only two have ever been fitted.**

| name | file | leaves | de novo leaves | fitted? |
|---|---|---|---|---|
| **66** | `reference/retina_hierarchy.json` | 66 | 2 (the astrocyte split) | **yes** — Napari column `insitutree_66` |
| **75** | `reference/retina_hierarchy_75_as_run.json` | 75 | 11 | **yes** — Napari column `insitutree_75`, the one the SME prefers |
| **73** | `reference/retina_hierarchy_denovo_leaves.json` | 73 | 9 | no — 75 with the three excitatory leaves merged to one |
| **70** | `reference/retina_hierarchy_denovo_leaves_no_lymphoid.json` | 70 | 9 | no — 73 with the Lymphoid branch removed |

**66 → 75 is purely additive: +9 leaves, 0 removed, 0 moved to a different parent.** Every
one of the 66 leaves survives in the same place. The nine are
`denovo_cortical_excitatory_1/_2/_3` under `Cortical_neuron/Excitatory`,
`denovo_cortical_inhibitory_1/_2` under `Cortical_neuron/Inhibitory`, `denovo_microglia`
under `Myeloid`, `denovo_oligodendrocyte_1/_2` under `Oligodendrocyte_lineage`, and
`denovo_endothelium` under `Vascular/Endothelial`. So "66 vs 75" is not a different tree —
it is the same tree asked whether nine brain populations the references do not carry should
exist. All nine are brain, none retinal, which is why the retina looks near-identical in
Napari between the two columns and the brain does not.

73 and 70 are proposals built from what the 75-leaf run showed. 70 is the candidate for
the refit: it carries both corrections the review earned (merge the excitatory trio the
panel cannot resolve, drop the lymphoid attractors), and it is what "70 leaves" in the
rebuild plan means. It has never been run.

**`retina_hierarchy_75_as_run.json` is RECONSTRUCTED, not recovered.** The `_denovo_leaves`
file was edited in place when the excitatory trio was merged, so the file that actually
produced `insitutree_75` was destroyed. This one is the 73-leaf successor with
`denovo_cortical_excitatory` split back into `_1`/`_2`/`_3` under the same parent, and it
is verified: its 75 leaves match the 75 distinct labels in the Napari `insitutree_75`
column exactly. Commit the leaf set alongside any run that is going to be reviewed, so the
next one does not need this.

Three labels in both Napari columns are branch names rather than leaf names — `Rod_bipolar`,
`Other_ganglion`, `Mueller_glia`. Those are the three singleton branches; InSituTree reports
the branch. It happens identically in both runs and is not a difference between them.

### Result of the 75-leaf run (2026-11-05)

Ran as `stage4_insitutree_denovo_leaves` so the 66-leaf result stays intact for comparison.
**It worked, on the specific predictions:**

| branch | fold before | fold after |
|---|---|---|
| Cortical_neuron/Excitatory | 193.5x | **2.0x** |
| Cortical_neuron/Inhibitory | 75.9x | **1.8x** |
| Oligodendrocyte_lineage | 16.7x | **1.5x** |
| Vascular/Endothelial | 18.6x | **1.1x** |
| Myeloid | 12.1x | **0.8x** |

`Allen_Deep-layer near-projecting` fell from **46,975 to below 9,173**, and the three de novo
excitatory leaves hold **46,152** between them. `Allen_Committed oligodendrocyte precursor`
fell **83,497 -> 16,666**, a plausible size for a transitional state.

**The circularity concern did NOT materialise.** Named leaves still win substantial cells in
direct competition with de novo profiles: OPC 70,076, the two fibroblasts 53,445, rod 40,973,
the two pericytes 28,562, Committed OPC 16,666, RPE 16,537, OFF midget ganglion 13,320,
Oligodendrocyte 11,057, Allen_endothelial 9,173. If these had gone to zero the tree would
have been relabelling the InSituType partition and contributing nothing.

**Read the de novo leaves' own counts as circular, though.** `denovo_oligodendrocyte_1` at
165,060 against `h`'s 157,522 in the flat run says nothing new -- a profile wins back the
cells it was fit to. The evidence these are real populations stays the markers and regional
distribution. The *informative* column is the named one above.

### The rule for reading a high fold

**A SINGLE-leaf node with a high fold is a correct absorption** -- there is no arbitrary
choice available. `Mueller_glia` at 26.1x (19,360 cells) is Müller glia coming out of `o`, as
§11 predicted; `n` went to `HRCA_OFF midget ganglion cell`, which AtoMx independently calls
96% OFF-midget. **A MULTI-leaf node with a high fold is the suspect case**: the winner is
whichever profile is least unlike, and nothing says it is right.

### Do NOT collapse these to node level — an earlier draft of this file said to, wrongly

Two different questions were being conflated:

- **Does any leaf profile fit these cells?** Measured by the flat-run count — how a profile
  fared when all 83 types competed. This is what the fold flags.
- **Can the leaves be told apart from each other?** Measured by `merge_reference_types.py`'s
  test: expected counts of a 400-count cell on genes differing >=2x between a pair. Precedent
  from that file: astrocyte **117/400** kept separate, oligodendrocyte **10/400** merged.

They are orthogonal, and cosine answers neither — on this 6k panel in log space every pair
sits at 0.91–0.999, and RPE-vs-melanocyte (0.943) scores as *more similar* than two copies
of fibroblast (0.913).

Run against the flagged nodes, the second test says **keep almost every distinction**:

| pair | counts/400 | |
|---|---|---|
| RPE vs melanocyte | **212.9** | the most separable pair in the hierarchy |
| RPE vs Mona pigmented epithelial | 182.9 | likely ciliary-body epithelium, not a duplicate |
| Myeloid: microglia vs macrophage | 149.2 | |
| Oligodendrocyte_lineage, median of 3 pairs | 132.9 | |
| Endothelium: Mona vs Allen | 131.7 | |
| Fibroblast: Mona vs Allen | 129.7 | ocular vs brain perivascular — not interchangeable |
| Lymphoid: NK vs B | 127.6 | |
| Diffuse_bipolar, 15 pairs | ~99–112 | despite cosines of 0.98–0.995 |
| Cortical Excitatory, median of 10 | 65.0 | |
| Lymphoid: T vs NK | 45.9 | marginal |
| **Parasol ganglion: OFF vs ON** | **32.7** | marginal |
| **Midget ganglion: OFF vs ON** | **4.9** | **below the merge precedent — collapse it** |

**So the only merge the data supports is ON/OFF midget ganglion**, and `Parasol_ganglion` at
32.7 is worth a second look. Everything else stays split.

That has a direct consequence: `n` was absorbed into `HRCA_OFF midget ganglion cell`, and
AtoMx independently calls those cells 96% OFF-midget — but **OFF vs ON is not separable at
this depth (4.9/400)**, so report it as *midget ganglion cell*. The absorption is right; the
ON/OFF half of the label is not.

**`Lymphoid` remains the one real problem**, and it is not a merge question — its three leaves
are perfectly separable (NK vs B 127.6). 11,910 cells called T/NK/B in retina and brain
parenchyma is implausible, no de novo letter is lymphoid, and the leaves are distinguishable,
so this is cells being sent to the WRONG BRANCH at the top level. It needs its own look, not a
relabelling.

### The three cortical excitatory leaves are ONE population — merged

`c`, `k` and `i` partitioned one cortical population by DEPTH, not by biology. The three de
novo leaves hold 40,040 cells of Leiden 16 between them (87% of that cluster) and sit at 913,
1,778 and 1,820 median counts against a cohort median of 369.

| test | result |
|---|---|
| discriminating counts, `_2` vs `_3` | **4.0/400** — below the oligodendrocyte merge precedent |
| `_1` vs `_3` | 20.7/400 — the same as ON/OFF midget ganglion, which we merge |
| `_1` vs `_2` | 73.9/400, but only 11.4 of it in the top 8 genes |
| what those genes are | TUBA1B, MAP1B, YWHAG, HSP90AA1, TUBB2A — cytoskeletal/housekeeping |
| top-expressed genes, all three | identical: NRGN, SNAP25, UBB, BASP1, ALDOA, CALM3 |
| every laminar marker | **0.00–0.16 counts**; all of them together total 0.5–0.8/400 |
| CUX2, FEZF2 | **not on the panel** |

So the panel cannot resolve cortical layers at all, and three numbered leaves would invite a
reviewer to look for three populations that do not exist. Merged to one
`denovo_cortical_excitatory`: **73 leaves**, or **70** with the lymphoid drop.

### ⚠ The counts-weighted test is BLIND to low-abundance identity markers

It nearly cost a correct split. `denovo_cortical_inhibitory_1` vs `_2` scores only 45.2/400
and its top discriminating genes are ATP synthase and cytochrome oxidase subunits — which
reads like the same technical split as the excitatory trio. It is not:

| marker | `_1` | `_2` | fold |
|---|---|---|---|
| SST | 0.65 | 0.02 | 34x |
| CXCL14 | 1.31 | 0.00 | 281x |
| KIT | 0.29 | 0.01 | 35x |
| **PVALB** | **0.04** | **1.18** | **29x** |

`_1` is SST/VIP/CXCL14/KIT, `_2` is PVALB — textbook interneuron classes. The test missed it
because those markers sit at 0.1–1.3 expected counts and it weights by abundance, so a 281x
fold on a 1.3-count gene contributes less than a 2x fold on a 3-count housekeeping gene.

**Always pair the counts test with a targeted marker check before merging.** The counts test
answers "can the typing separate these from counts alone", which is the right question for
whether a leaf can win cells; it does NOT answer "are these different cell types".

The astrocyte (111.3, driven by SLC1A2/SLC1A3/GLUL/ATP1A2) and oligodendrocyte (113.7, driven
by PLP1/SCD) splits pass both tests and stay.

### Lymphoid: the leaves are attractors, and a 72-leaf option drops them

`Lymphoid` was the one node left suspect after the 75-leaf run — 11,910 cells, inherited 9.5x,
no de novo letter mapping there. Decomposed with `82_denovo_components.sh` against our own
clustering, it is not a split problem. **These are not lymphocytes.**

Across all **29 components of all three leaves, every single one's nearest reference type is
`HRCA_microglial cell`.** Not one is nearest to T, B or NK; where a lymphoid type appears it
is `nearest_2`, always behind microglia. And they are faint — against the cohort's 369 counts,
the dominant component of each leaf sits at 140 (T), 108 (B), 106 (NK), i.e. **29–38% of
cohort depth** — with `pct_of_component` of 0.1–3.8%, so they are thin slices skimmed off many
Leiden clusters rather than a population sitting anywhere.

**The mechanism is the opposite of a flat attractor.** Ranked by cosine to the panel-average
profile, the lymphoid types are the SHARPEST in the whole reference: NK 64/64, T cell 63/64,
B cell 56/64. A very sharp profile concentrates its mass on a few marker genes, so a cell with
~110 counts over ~90 genes that happens to put two or three on pan-immune genes gets an
enormous likelihood ratio toward it. Microglia placing second throughout explains which cells:
microglia and lymphocytes share PTPRC, CTSS and the rest, so a faint myeloid cell's few
informative counts fit both, and the sharper profile wins.

**Prepared: `retina_hierarchy_denovo_leaves_no_lymphoid.json`, 70 leaves**, lockstep verified.
(72 was this file before the excitatory merge: 75 less the three lymphoid. After the merge
it is 73 less three. Counted from the file, not carried forward.)
The Lymphoid branch is removed entirely, since dropping all three leaves would leave a
competition with no candidates. Those 11,910 cells then go to `Myeloid`, which is what they
resemble. Precedent for dropping an attractor type is in `merge_reference_types.py`, which
drops Allen's `Splatter` and `Miscellaneous` for the same reason.

```
DENOVO_ANNOTATIONS=retina_stage4_denovo_leaves.csv \
  HIERARCHY_BASENAME=retina_hierarchy_denovo_leaves_no_lymphoid.json \
  TREE_PROFILES_BASENAME=retina_insitutree_profiles_72.csv \
  DROP_NAMED="Mona_T cell,Mona_natural killer cell,Mona_B cell" \
  sbatch pipeline/slurm/83_prep_insitutree_profiles.sh
```

then 85 with that hierarchy and profile matrix, and `STAGE4_DIR=stage4_insitutree_72` so the
earlier runs stay intact.

**This needs neuropathology sign-off, and more than the de novo leaves did.** Removing a
reference type is a stronger claim than adding one, and the claim is specifically *"we cannot
detect lymphocytes at this depth"*, NOT *"there are none"* — choroid and adjacent soft tissue
genuinely carry immune cells. Dropping the leaves makes those cells myeloid rather than
absent, which is the honest answer, but it does mean a real lymphocyte could not be called.

### What a high fold does and does not mean

It means the node received cells its leaves never won in open competition. Combined with
separable leaves, that says those cells resemble none of the leaves but had to go somewhere.
It does **not** say the call is wrong. Only outside evidence settles that — AtoMx's independent
96% OFF-midget agreement for `n`, or the biological implausibility of a rare L5/L6 subtype
taking 99.5% of a branch.

## Rebuild 2 — the refit that run 1's review earned

Run 1 (K=19, 3,390 kept genes, **75-leaf** InSituTree) is reviewed and signed off in part. Four
things the review established cannot be applied to it by editing output; they change which
cells and which genes the fit sees, so they need a new fit.

**What changed, and why each one forces a refit rather than a filter**

| change | source | why it has to go back to stage 70 |
|---|---|---|
| `uwa7761eyes` white + gray matter excluded, 100 FOVs / ~37,500 cells | SME 2026-11-06: that donor's brain is atypical, its eye is fine | InSituType estimates the platform rescaling **and** every de novo profile from the cells in the fit. Degraded cells flatten profiles and feed the attractors, so leaving them in and filtering afterwards changes nothing about the profiles they distorted. |
| 13 corrected FOV regions, incl. the new `Choroid` value | SME rulings on the collision list | Region is a reporting label, so this one alone would not force a refit — but it must be in place before the numbers it feeds are recomputed. |
| gene set re-derived | the cohort is changing | 73's criterion 1 compares each gene's mean against the cohort background. Drop 37,500 cells and both move. |
| K re-swept | the gene set is changing | InSituType's per-cluster AIC penalty is `2 × n_genes`. GBM's K moved 22 → 27 on exactly this change. |

**Run 1's gene selection, for reference** (`stage4_anchor/gene_selection/`, note the prefix —
not `stage4/`): panel 6,175, `bg-mult` 3.00 against a background rate of 0.0331,
`ref-quantile` 0.50. 1,200 genes cleared the background bar, 2,997 the reference bar,
**union 3,390**. The two criteria are strikingly non-redundant: only 807 genes clear both,
and 2,190 are kept on the strength of a reference profile alone. The InSituTree profile
matrix then carries **3,349** of those 3,390 — the ones that also have a reference profile —
which is why the two numbers both appear in the logs and are not in conflict.

**Stage 0 — annotations. DONE 2026-11-06.** `uwa7761eyes` white and gray matter FOVs carry
`exclude=1`; the region column keeps the true anatomy so nothing about the tissue is lost.
157 FOVs are now excluded cohort-wide (57 ciliary/cornea not in any atlas, 100 brain).

That donor keeps 22 optic nerve, 10 retina and 26 adjacent soft tissue FOVs.

**Say why, precisely — and note that composition and degradation are ONE hypothesis here,
not two.** The exclusion rests on cell-type implausibility, and the implausibility has the
shape loss of transcriptional specificity produces. In `insitutree_75`, that donor's white
matter is **39.5% OPC against a cohort 16.8%** while `denovo_oligodendrocyte_1` collapses
from the cohort's 45.7% to **7.7%**; gray matter is 31.2% OPC against 8.1%. `Mona_T cell`
runs 7–11× the cohort and `HRCA_amacrine cell` — a retinal type — is called at 2.6% of
white matter against 0.32%. Mature oligodendrocyte giving way to its own progenitor is
exactly what a cell that keeps its molecules but loses the ones distinguishing two related
types looks like from the typing side, so the SME's composition objection and the August
"this brain may be degraded" reading are the same observation reached twice. The August
numbers were the other half of it: worst-in-cohort unnamed fraction (WM 88.6%, GM 76.8%)
and sink (WM 78%, GM 66%) in the K=5/K=19 InSituType run.

**What is NOT established is low depth.** Measured against the other eleven donors in the
same region, that donor's gray and white matter pass the counts floor at near-normal rates,
and it is the **kept** `Adjacent soft tissue` that stands out instead. So if this is
degradation it is not the kind that costs molecules. The measurement that separates the two
is **genes detected per 100 counts within one region** — normal depth with low complexity is
degradation, low depth with normal complexity is thin tissue or undersegmentation — and
`21_qc_by_region.sh` reports it per (donor, region). Run it before the exclusion is final.
Either way the FOVs go; what changes is what we are entitled to write down about why.

### Reference triage — settle the TYPE list before 73 runs

Run 1 asked InSituType to choose between 64 reference types and **42 of them never received
a pinned cell**, so the platform rescaling was estimated from a fifth of the reference while
the rest went into the fit uncalibrated. That is not a K problem and no gene set fixes it.
It has to be settled before 73, not after: 73's criterion 2 scores each gene against the
**reference profiles**, so changing the type list changes the gene set, which changes K.

Four stages measure it. All four are minutes on `ckpt`; none of them needs a refit.

**77 — which types were actually calibrated.** Reads the full `.rds` 80 saves (`clust`,
`profiles`, `anchors`) and reports, per reference type, the cells pinned to it and the total
expected counts of its fitted profile. A type with `n_pinned = 0` was never calibrated; if its
`profile_sum` has also collapsed against the de novo median, it could not win a cell whatever
the biology, which is why it appears nowhere in the output.

```bash
cd ~/cosmx-utilities-retina && sbatch pipeline/slurm/77_reference_calibration.sh
```

**77b — for an uncalibrated type, is it SUPPLY or COMPETITION?** 77 says a type got no
pinned cells and 78 says it has a near-identical neighbour, but neither says whether the
cells that could have anchored it are missing or merely taken, and the two have opposite
fixes. 77b counts both, per type and per (cosine, depth) floor: `n_candidates`, the cells
above both floors for that profile on its own, and `n_exclusive`, the subset where that type
is also the argmax — the pool that survives `updateReferenceProfiles()`'s per-cell
winner-take-all. A large pool with no exclusive cells is competition, and the lever is
InSituType's `anchors` argument, which we pass as `NULL` and let it derive; an empty pool is
absent supply, which no anchor scheme fixes and only a merge or a drop resolves. The same run
prints median counts per assigned cluster, so a de novo cluster that is simply depth-limited
is not mistaken for a reference failure.

```bash
cd ~/cosmx-utilities-retina && sbatch pipeline/slurm/77b_anchor_supply.sh
```

Give it the same `STAGE4_DIR` and `REFERENCE_BASENAME` you gave 77, plus `INPUT_KEY` for the
counts HDF5 and `KEEP_GENES_KEY` for 73's gene list — the cosine is not invariant to the gene
set, so measuring on a wider panel than the fit used reports a supply the fit never saw.

**What 77b measured on the refit, 2026-12-14** (job 44190971, `stage4_refit`, 794,769 cells,
3,420 shared genes, tables under `stage4_refit/reference_triage/`).

**Only 5.6% of the cohort reaches cosine 0.30 with ANY reference profile.** Summing
`n_exclusive` across the 36 types counts each cell exactly once, for its own argmax type, and
gives **44,873 of 794,769** — of which `Oligodendrocyte` alone holds 22,628. So 94.4% of cells
sit below InSituType's default `min_anchor_cosine` for every type in the reference. The
calibration step never saw them.

**The cosine bar, not the likelihood ratio, is what starves a type.** The earlier reading —
that a collinear neighbour wins the per-cell contest and the loser goes uncalibrated — holds
for exactly ONE of the 16 uncalibrated types (`Mona_myelinating Schwann cell`, 583 candidates,
3 exclusive, lost to `Mona_astrocyte`). Nine have no pool at 0.30 at all: `Cone
photoreceptor`, `HRCA_rod bipolar cell` and `OPC` have **zero** cells there, and
`Allen_Microglia` has two — yet those four were given 5,023, 1,416, 1,316 and 137 cells, on
profiles no cell in the cohort resembles at the bar InSituType itself uses.

**That emptiness is the FLOOR, not the tissue** (job 44192350, floors extended down to 0.1).
At cosine 0.10 the same nine hold 68,774 to 343,805 candidates each, and every one has
between 278 and 6,938 argmax-exclusive cells — more than the 2,000 InSituType would take.
No reference type is absent from this tissue. What collapses instead is the *meaning* of the
bar: **reach goes from 5.6% of cells at 0.30 to 77.9% at 0.10**, exclusive shares for the
starved types run 0.2-10%, and `HRCA_astrocyte` is the argmax for 22 of the 36 types. At 0.10
nearly every cell is within the bar of nearly every profile, so lowering `min_anchor_cosine`
to AtoMx's 0.1 would not hand `Cone photoreceptor` cone-like cells — it would hand it cells.

**The cohort sits in a gap, and no single threshold closes it.** Where similarity still
discriminates (0.30) 94.4% of cells reach nothing; where cells are plentiful (0.10)
similarity no longer discriminates. So the lever is not a threshold at all but a RANK:
per type, the top N cells by cosine among its argmax-exclusive pool, passed to
`insitutype()`'s `anchors` argument, which we currently leave NULL. At 0.10 every starved
type has enough of a pool for that to be well defined.

**79b — the rank-based anchor list.** Builds exactly that. Per reference type it takes the
cells that type wins outright (argmax over all reference profiles, so the pools are disjoint
by construction) and keeps the top `N_ANCHOR_CELLS` by cosine. Both arms of a collinear pair
get calibrated from their own best evidence instead of one taking all, and no absolute bar is
chosen. It refuses a type whose pool is under `MIN_ANCHORS` rather than declaring a profile
platform-corrected on a handful of cells.

⚠ **Every anchor is a guaranteed call, not a candidate.** The last line of `insitutype()` is
`out$clust[!is.na(anchors)] <- anchors[...]`, a hard overwrite that ignores the likelihoods.
At the default 500 per type on 34 types that is up to 17,000 cells, ~2.1% of the cohort,
force-labelled — including for a type the tissue may not contain. 79b prints the total; check
it against the fit's per-type counts afterwards, and treat any type whose final count is close
to its anchor count as unsupported by anything but the pinning.

A profile that is never any cell's argmax gets nothing, at any floor, and that is the correct
answer: merging or dropping it is the remaining move. On the refit all 16 starved types have
argmax pools of 278–6,938 at cosine 0.10, so this reaches all of them.

**InSituType's own rule, read from the 75n dump rather than inferred.** `get_anchor_stats()`
computes RAW cosine between counts and profiles — the same formula as `reference_cosine.R`,
so 77b's and 79b's numbers are on InSituType's scale by construction. Background is estimated
but enters only the `Mstep` likelihood, never the cosine. `choose_anchors_from_stats()` then
ranks by `llr * cos * (llr > min_anchor_llr) * (cos > min_anchor_cosine)`, where `llr` is the
per-count log-likelihood minus the runner-up's. Theirs is a LIKELIHOOD ordering gated by
cosine; ours is a cosine ordering. That is the whole of the ganglion inversion. Note also
`min_anchor_llr = 0.03` — `insitutype()` passes its own default down over
`updateReferenceProfiles()`'s 0.01 — and that any type ending with ≤ 20 anchors is announced
in the stage-80 `.err` as *"removed from consideration"*.

**Read stage 80's own `.err` first — it says this before any diagnostic does.**

```bash
grep -A2 "too few anchors" pipeline/logs/insitutype_<jobid>.err && grep "Estimate platform effect" pipeline/logs/insitutype_<jobid>.err
```

On the refit (job 44104719) those two lines read *"too few anchors ... removed from
consideration"* for **exactly the 16 types** 77 later found uncalibrated, and *"Estimate
platform effect given 12764 anchor across 20 cell types"* — the same 12,764 over 20. The
whole finding was in the log on 2026-12-13. "Removed from consideration" means removed from
the PLATFORM-EFFECT ESTIMATION, not from the fit: those types still won 5,023 cone, 4,205
amacrine, 1,316 OPC and so on, on profiles the correction was never estimated from. Run this
grep on every stage-80 job before anything else.

**Run 2026-12-14** (job 44193461): 71.1% of cells eligible at cosine ≥ 0.10 / depth ≥ 100;
**36 of 36 types anchored, 0 refused**; 17,640 cells pinned (2.22% of the cohort). Every one
of the 16 previously-starved types reached the 500 cap except `Mona_VSMC` (pool 140). Read
`med_cos` with `coherence` beside it: **24 of the 36 anchor below cosine 0.30**, InSituType's
own bar for a match, from `Mona_Schwann` (0.141) and `Mona_VSMC` (0.147) upward; the 12 above
it are the astrocytes, oligodendrocyte, rod, macrophage, both ganglion types, excitatory
neuron, melanocyte and the Allen vascular set. High
coherence with low `med_cos` is a platform shift and is exactly what calibration repairs; low
coherence is a type the tissue does not hold, and no anchoring fixes that.

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv INPUT_KEY=stage4_refit/insitutype_input.h5 KEEP_GENES_KEY=stage4_refit/gene_selection/kept_genes.txt sbatch pipeline/slurm/79b_rank_anchors.sh
```

**79c — are the incoherent types absent, or just somewhere else?** 79b's run flagged four
types low on BOTH `med_cos` and `coherence`, and all four are Mona: `Mona_Schwann` 0.14/0.32,
`Mona_VSMC` 0.15/0.35, `Mona_myelinating Schwann` 0.20/0.46, `Mona_pigmented epithelial`
0.19/0.46. "Drop them" is the obvious reading and may be wrong — Schwann cells belong in
optic nerve and the pigmented types in RPE/choroid, so a type genuinely confined to a
minority region looks incoherent measured across a retina-dominated cohort.

79c asks where the anchors landed, using the same cohort-normalised concentration as 79 —
`(share − baseline) / (1 − baseline)`, which means the same thing in a region of any size,
unlike raw percentages. Concentrated + incoherent is a real population the profile describes
badly, and must NOT be dropped on coherence; spread + incoherent is a scattering, and should
be. Reads obs only, backed.

```bash
cd ~/cosmx-utilities-retina && STAGE3_DIR=stage3_refit STAGE4_DIR=stage4_refit sbatch pipeline/slurm/79c_anchor_regions.sh
```

## Justifying a merge: count the genes, do not score the profiles

A merge decision must not rest on a cosine. A pair near 1.0 has two causes that the number
cannot tell apart: the types differ in genes the panel does not carry (merging is honest), or
they differ in genes it does carry which are swamped by the thousands they share (merging
destroys a real distinction). `panel_separability.py` asks it in gene space instead, over
three gates — discriminating in the full source transcriptome, carried by the 6k panel,
above background in OUR tissue.

The asymmetry is what makes it decisive, and it only runs one way. **No** discriminating gene
reaching the panel means the assay never measured the difference, so no fit can recover it and
merging is justified on construction. Discriminating genes being present proves only that
"the panel cannot see it" is unavailable as an argument — whether the FIT separates them is a
counts question, and a weaker claim.

```bash
uv run --no-project --python 3.12 --with pandas --with numpy python pipeline/python/panel_separability.py --source ~/keene-lab/retina-brain/HRCA-Monavarfeshani-Allen-combined-profile.csv --panel-genes pipeline/reference/cosmx_6k_panel_genes.txt --merges pipeline/reference/retina_type_merges_refit.csv --output-dir panel_separability/ --all-pairs
```

**Run on the pairs #140 proposes to merge, measured 2026-12-15:**

| pair | discriminating (21,040 genes) | on the 6k panel | panel cosine |
|---|---|---|---|
| Midget vs Parasol ganglion | 602 | **243** | 0.9509 |
| Parasol vs HRCA_retinal ganglion | 547 | **211** | 0.9586 |
| Midget vs HRCA_retinal ganglion | 261 | **118** | 0.9851 |
| Allen_CGE vs Allen_MGE | 1,168 | **475** | 0.8832 |

**Full sweep with the tissue gate, 2026-12-15 — 1,128 pairs, ZERO unresolvable.** Adding
`--tissue-stats` (only 1,285 of 6,175 panel genes clear 3x background in our cells) the four
pairs keep 17, 37, 42 and 94 usable genes:

| pair | on panel | **also above background here** |
|---|---|---|
| Midget vs HRCA_retinal ganglion | 118 | **17** |
| Parasol vs HRCA_retinal ganglion | 211 | **37** |
| Midget vs Parasol ganglion | 243 | **42** |
| Allen_CGE vs Allen_MGE | 475 | **94** |

The usable genes are interpretable, not residue: `CCK` 1453 vs 31 CPM and `PVALB` 1.3 vs 42
for CGE/MGE; `ARPP21` 0.8 vs 129 and `ZEB2` 148 vs 6.5 for Midget vs Parasol. **The panel
measures these distinctions**, so the starvation is a fitting failure, not a measurement
limit, and merging would hide it rather than fix it.

Read the margin honestly, though. Across all 1,128 pairs the median is 555 usable genes and
the 25th percentile 456; the ganglion pairs are the three weakest in the entire reference,
and 17 is the minimum. `--min-genes 10` is a chosen floor, not a principled one, so 17
clears it without comfort. The conservative direction helps: `above_bg` is crit1's 3x bar, so
genes below it that still carry signal are not counted, and the true usable count is higher
than reported. Nothing is unresolvable even under that strict gate.

What this does NOT settle is whether the fit can USE 17 genes at CosMx depth against the
thousands the pair shares. That is a counts argument and needs its own measurement.

## PR merge sequence

Decided 2026-12-15. Do NOT merge #140 before the union re-fit is read — it changes the
reference underneath the comparison and we lose the ability to attribute the result.

1. **Read the union re-fit** (`stage4_refit_union`) — DONE 2026-12-15, job 44220820. The
   pass mark pre-registered here (108,837) was wrong: it treated the unanchored fit as having
   no pinned cells. The correct bar was 96,073 (76,059 earned + 20,014 pinned); the union
   scored 100,690 and passes, but 79b earned more. See the three-fit table below.
2. **Re-run `panel_separability.py --tissue-stats`** with the refit's `gene_selection.csv`.
   This is what decides #140's fate, and it is minutes of work.
3. **Then #140**, revised or withdrawn on that evidence — as drafted it argues the merges from
   cosine 0.9958–0.9963, which the gene counts above contradict. Its microglia restoration
   stands on separate evidence (0 pinned cells for the copy we kept) and is unaffected.
   It also overrides Pepple's 2026-11-25 ruling on `HRCA_retinal ganglion cell`; if the
   ganglion merge goes, re-examine that override rather than let it ride.
4. **#139** (docs) is independent and can go any time.
5. **#141** (this branch) after the union re-fit is written up, so the result ships with the
   tools that produced it.

Merging #140 changes the type count, so the gene selection, the K sweep and the anchor list
all have to be rebuilt after it: 73 → 74 → 79b → 79d → 80. That is the reason to settle the
reference before spending another anchor cycle, not after.

**Three fits compared — and a correction (2026-12-15).** An earlier version of this section
called the 79b re-fit a failure. That was a bookkeeping error: it subtracted the pinned cells
from the anchored runs and NOT from the unanchored baseline. But `insitutype()` overwrites the
anchors it derives itself exactly as it overwrites a supplied list, so the unanchored fit's
named calls include its own 12,764 pinned cells. Earned = named minus pinned, for every run:

| fit | job | named | pinned | **earned** |
|---|---|---|---|---|
| unanchored | 44104719 | 88,823 | 12,764 | **76,059** (9.57%) |
| 79b list, all 36 types ours | 44200798 | 103,699 | 17,640 | **86,059** (10.83%) |
| 79d union, native + ours | 44220820 | 100,690 | 20,014 | **80,676** (10.15%) |

**79b is the best of the three: +10,000 earned calls (+13%).** The union beats unanchored by
4,617 but loses to 79b by 5,383. Per-type pinned counts for the unanchored fit are 79d's
"native" rows, read off that fit's own `$anchors`.

The "replacement destroyed the working types" story that motivated 79d was mostly the same
bookkeeping error. Compared earned-to-earned: `Excitatory neuron` earned **3** cells in the
unanchored fit (2,000 pinned) — it was already pinned-only, never collapsed; `Midget ganglion`
went 41 -> 136 -> 217; `Allen_Astrocyte` 158 -> 137 -> 21. 79d was built to repair a loss that
was largely not there.

**One loss is real and unexplained: `Oligodendrocyte` earned 2,130 -> 211 (79b) -> 232
(union).** Restoring its 2,000 native anchors did not help, so its anchor count is not the
cause; a newly calibrated type is taking its cells. `OPC` is the obvious suspect in the union
(+5,460 earned) but `Oligodendrocyte` collapsed under 79b too, where `OPC` gained only 941.
White matter and optic nerve are 44.6% of this cohort, so where those cells went has to be
measured before any anchored fit is adopted.

Two other large movers need the same scrutiny before being called gains: `Allen_endothelial`
+5,454 earned under 79b (but only +435 under the union, on a similar anchor count — so WHICH
cells anchor it matters, not how many), and `Allen_Fibroblast` +2,319 under 79b, -1,910 under
the union.

79d stays in the toolchain — union is still a legitimate option and its result is above — but
the case for it rested on the error and should not be cited.

**80b — where did the oligodendrocytes go?** Compares two fits cell by cell. Each fit's
labels are exported with their pinned status (R), then traced in both directions and joined to
Region (Python). Every count is split pinned vs earned in BOTH fits. De novo letters are never
matched across fits, because they are relabelled between runs.

```bash
cd ~/cosmx-utilities-retina && git pull && STAGE3_DIR=stage3_refit FIT_A=stage4_refit/insitutype_result.rds LABEL_A=unanchored FIT_B=stage4_refit_anchored/insitutype_result.rds LABEL_B=79b sbatch pipeline/slurm/80b_compare_fits.sh
```

What to read: the OUTFLOW block for cells EARNED as Oligodendrocyte in the unanchored fit, then
the Region table's "left for ..." rows. If they left for OPC and sit in white matter, OPC's
calibration is pulling mature oligodendrocytes, and 79b cannot be adopted as is. If they left
for de novo clusters in gray matter, the move may be a correction, consistent with 79c finding
Oligodendrocyte's anchors in gray matter rather than white matter.

**Result (2026-12-15, jobs 44226023 and 44227634).** Both runs reproduce the earned totals per
cell (76,059 / 86,059 / 80,676). Together the three fits form a near-factorial design:

- The 20 natively anchored types have the SAME anchors in the unanchored fit and the union, and
  different ones in 79b.
- The 16 starved types have nearly the same anchors in 79b and the union (the union's fallback
  is 79b's list minus 390 collisions), and none in the unanchored fit.

So an effect seen in both anchored fits comes from calibrating the starved types. An effect seen
in 79b alone comes from replacing the native anchors.

| Effect (vs unanchored) | 79b | union | So it comes from |
|---|---|---|---|
| Earned Oligodendrocyte -> a de novo cluster | 1,944 of 2,130 (`z`) | 1,899 of 2,130 (`a`) | the starved types (shared) |
| ... share of those cells in optic nerve | 50.8% | 49.6% | |
| Allen_endothelial cell earned from unanchored `u` | 5,443 | 468 | 79b's native anchors |
| Midget -> Parasol ganglion, net | 357 | <= 7 | 79b's native anchors |
| HRCA_RPE -> Allen_Committed OPC, net | 146 | <= 7 | 79b (Committed OPC: 500 ours vs 23 native) |
| OPC earned from unanchored `s` | 1,440 | 5,796 | shared; union OPC is 11.7% adjacent soft tissue |

The Oligodendrocyte loss survives with Oligodendrocyte's own anchors held fixed, so 79b's choice
of Oligodendrocyte anchors did not cause it. The earlier reading, that 79b calibrated on cells
the unanchored fit called `w`, is withdrawn.

With `rescale = TRUE, refit = FALSE`, a type's anchors reach its profile only through the
platform effect. That effect is estimated once, from all anchors pooled ("Estimate platform
effect given N anchor across K cell types"). Adding 16 types to the pool changes every profile.

Still open:
- Are the de novo destinations the cohort sink, or an oligodendrocyte-like cluster? The union's
  `a` is its largest de novo cluster, at 167,842 cells.
- Did the Oligodendrocyte profile itself move between fits?

**The destination is `w`, not the sink (transitions.csv, 2026-12-15).** Both anchored fits send
the oligodendrocytes to a de novo cluster built mostly from the unanchored fit's own `w`:

| Destination | Cells | From unanchored `w` | From `s` | From Oligodendrocyte |
|---|---|---|---|---|
| union `a` | 167,842 | 71.7% | 27.1% | 1.1% |
| 79b `z` | 130,750 | 90.1% | 7.0% | 2.9% |

So `w` already existed in the unanchored fit, and was large there. 67% of 79b's Oligodendrocyte
pinned cells (ranked by cosine to the Oligodendrocyte reference) were `w` cells.

The working hypothesis is that `w` is the cohort's oligodendrocytes, which no fit calls by name.
On this reading the 2,130 earned cells were the fringe the named profile held. 80c tests it.

**The two oligodendrocyte copies differ mostly by atlas (panel_separability.py, 2026-12-15).**
Mona_oligodendrocyte vs Allen_Oligodendrocyte:

| Genes that separate them | Count |
|---|---|
| in the full transcriptome | 1,237 |
| on the panel | 507 |
| detected here | 260 |

Of the 260:
- 158 (61%) go the same way, by at least 2x, as the Mona-vs-Allen offset across all 32
  non-oligodendrocyte types (r = 0.62).
- 132 also separate the two OPC copies; 127 of those go the same way.

The canonical genes agree within about 2x:

| Gene | Mona (CPM) | Allen (CPM) |
|---|---|---|
| MBP | 3,908 | 4,414 |
| MOG | 672 | 675 |
| ST18 | 4,601 | 4,688 |
| TF | 1,590 | 1,530 |
| PLP1 | 2,529 | 5,612 |

So most of the 260 measures the atlases, not the cells. The merge was decided on the counts test
(10 of a 400-count cell's expected counts sit on genes that differ by 2x or more), and it stands.

The atlas offset is real, though, and InSituType corrects it with ONE factor per gene pooled
across all three atlases. Whether that pooled factor is a compromise is section 4 of 80c.

**80c — compare the fits' profiles.** Reads the full fit .rds files.

1. Decomposes each fit's rescale into a per-gene and a per-type term.
2. Shows how the Oligodendrocyte profile moved on its own top genes.
3. Scores every de novo cluster against the reference and the Oligodendrocyte marker programme.
4. Reports which cluster each pinned cell would pick on likelihood alone.
5. With COUNTS_KEY: re-estimates the per-gene correction separately within each atlas's types,
   and tests that against random groupings of the same types.

```bash
cd ~/cosmx-utilities-retina && git pull && REFERENCE_BASENAME=retina_refit_panel.csv FITS="unanchored=stage4_refit/insitutype_result.rds|79b=stage4_refit_anchored/insitutype_result.rds|union=stage4_refit_union/insitutype_result.rds" COUNTS_KEY=stage4_refit/insitutype_input.h5 sbatch pipeline/slurm/80c_compare_fit_profiles.sh
```

**Result (2026-12-21, job 44486738): the oligodendrocytes are lost to a frozen profile, not
to the atlas mix.**

- **`w` is the oligodendrocytes.** These are unanchored `w`, 79b `z` and union `a` (122,730 /
  130,750 / 167,842 cells). Each has Oligodendrocyte as its best reference match and Committed
  OPC second. Their cosine to that fit's own fitted Oligodendrocyte profile is 0.945 / 0.968 /
  0.945, and they carry 72-88% of its 20-gene marker programme.
- **For most types a de novo cluster beats a frozen profile.** With `refit=FALSE` the named
  profile is fixed, while a de novo cluster is fitted to the cells, so it becomes a data-fitted
  copy of the named type and wins on likelihood. Of InSituType's own pinned cells, only 22.0%
  (unanchored), 33.0% (79b) and 22.8% (union) have their pinned type as likelihood argmax.
  - Oligodendrocyte: 1,444 of 2,000 prefer `w` (unanchored), 464 of 500 prefer `z` (79b),
    1,900 of 2,000 prefer `a` (union).
  - Excitatory neuron: 0 of 2,000 hold (they go to `e`). Midget ganglion: 34 of 1,731 hold
    (`o`). Müller: 0 of 184 hold (`x`).
  - Types that hold: rods 98%, RPE 96%, horizontal 96%, VSMC 89%, Allen pericyte 88%.

  The pinned-label overwrite hides all of this, which is why earned is the only honest count.
- **The per-atlas correction is real but small.** One correction per gene per atlas removes
  18.4% of what the pooled correction leaves. Random three-way groupings of the same types
  remove 12.9% (95th percentile 14.8%, p = 0.005), and the atlas pairs disagree by ≥2× on
  16-27% of genes. Most of what is left over is type-by-type mismatch, which no per-gene
  correction fixes. Atlas is also confounded with tissue (Mona = eye and optic nerve,
  HRCA = retina, Allen = brain). And the pooled correction barely depends on which cells are
  pinned: r = 0.992 between fits whose pins differ entirely, with 26-31 genes moved ≥2×.
- Section 1's "not a pure gene × type rescale" (R² 0.84-0.85, residual sd 1.4 log2) is
  unexplained. Near-zero reference entries could produce it; unchecked.

**Next: `refit=TRUE` on the union pins.** It rebuilds each named profile from its pinned
cells, which is per type, where the mismatch is. Why the union pins rather than 79b's:
- they cover all 36 types;
- they keep InSituType's own pins for the 20 native types;
- 79b's Committed OPC pins prefer RPE (169 of 500).

Attractor watch: some union pins prefer `h`, a low-count cluster (profile sum 80, like
unanchored's sink `s` at 76). That is 382 of 494 for Mona_pigmented epithelial, 154/500 for
Mona_Schwann, 128/163 for Mona_pericyte and 105/130 for Allen_Fibroblast. A type rebuilt from
those cells could become a sink.

```bash
cd ~/cosmx-utilities-retina && [ "$(git branch --show-current)" = retina-anchor-supply ] && STAGE4_DIR=stage4_refit_union_refittrue INPUT_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv KEEP_GENES=stage4_refit/gene_selection/kept_genes_union3436.txt ANCHORS=stage4_refit/anchors/union_anchors.csv N_CLUSTS=27 REFIT=true sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/80_insitutype.sh
```

80b now traces a de novo letter from fit A only, so `FOCUS=w` gives the Region of the
unanchored fit's `w` without showing the other fit's unrelated `w` beside it.

**Result (2026-12-22, job 44496459): `refit=TRUE` names most of the cohort, and exposes the
Schwann pinned cells.** The fit was compared with the union fit by 80b (job 44552798), by 80c
(job 44552809), and by 80b again with the fits swapped (job 44554434).

**`refit=TRUE` adds InSituType's own pinned cells to ours.** When `rescale` and `refit` are
both on, `updateReferenceProfiles()` (InSituType `R/rescaleProfiles.R`, step 3) runs a second
automatic selection on the rescaled profiles and merges it with the list it was given:
- A cell pinned in either round stays pinned.
- A cell the two rounds pin to different types is unpinned.

The refit profiles and the final label overwrite both use the merged set. That is 65,397
pinned cells against our 20,014, so this fit is not a one-setting change from the union fit.
Two consequences in the logs:
- The `.err` line "too few anchors: HRCA_retinal ganglion cell, Parasol ganglion cell" comes
  from the second round only. Both types are still refit from our pinned cells.
- The 31 genes "missing from fixed_profiles" are InSituType's platform blacklist: 3
  "contradictory trend" and 28 "extreme beta" genes, ST18 among them. The union fit's log has
  the same counts, so this is not new.

| | union | `refit=TRUE` |
|---|---|---|
| Named | 100,690 (12.7%) | 683,574 (86.0%) |
| Pinned | 20,014 | 65,397 |
| Earned | 80,676 | 618,177 |
| Largest de novo cluster | `a`, 167,842 | `x`, 36,122 |
| Oligodendrocyte (earned) | 2,232 (232) | 75,722 (72,473) |
| Pinned cells whose likelihood picks their type (80c) | 22.8% | 88.1% |

The 88.1% is inflated by the second-round cells, which were chosen because they fit. Types
whose pinned cells are mostly ours still hold at about 80%: both Schwann types, Mona pigmented
epithelium and Parasol ganglion. `HRCA_retinal ganglion cell` holds 11.5%, losing to Midget
ganglion. Most of the de novo clusters left are neuron-like, with high counts.

**The oligodendrocytes now carry three labels.** Union `a`, the cohort's oligodendrocytes
(80c, 2026-12-21), split as follows:

| Went to | Cells | Where |
|---|---|---|
| Oligodendrocyte | 72,274 (43%) | 46% white matter, 37% optic nerve |
| Mona_myelinating Schwann cell | 51,791 (31%) | 65% white matter, 15% grey matter, 18% optic nerve |
| Allen_Committed oligodendrocyte precursor | 33,689 (20%) | 53% white matter, 35% grey matter |

- **Mona_myelinating Schwann cell** holds 95,402 earned cells: 59.7% white matter, 14.8% grey
  matter, 17.8% optic nerve, and 6.7% adjacent soft tissue. In the union fit it held 317, 62.8%
  of them in adjacent soft tissue. Brain and optic nerve have no Schwann cells.
- **Committed OPC** holds 40,740 earned cells (5.4% of the cohort). Its 1,989 pinned cells are
  1,373 from union `m` (grey matter, oligodendrocyte-like), 448 from `a`, and only 23 of ours.
  Whether `m` is committed OPC or grey-matter oligodendrocyte is a marker question: GPR17,
  BCAS1, ENPP6 and TNS3 are on the panel, as are MOG and MOBP; OPALIN is not.

**The low-count sink `h` dissolved into the four types on the watch list.** `h` had 86,570
cells and a profile sum of 80. It went to:
- Mona_Schwann cell, 23,597. That type now holds 77,041 cells, 34% of them in brain white or
  grey matter, which makes it a sink.
- Mona_pigmented epithelial cell, 21,026: 70% adjacent soft tissue, 16% retina. A question for
  the SMEs.
- Allen_Fibroblast, 12,112: 59% adjacent soft tissue, 36% optic nerve. Plausible.
- Mona_pericyte, 10,883: 64% retina, 31% adjacent soft tissue. Plausible.

These are low-count cells, so they merit compartment-level labels only, whatever leaf they
landed on.

**The rest of the cohort.**
- `Mona_astrocyte` holds 64,273 earned cells, 68.4% of them in optic nerve. These are mostly
  optic-nerve astrocytes (87% came from union `z`), named for the first time. About 23% are in
  brain, where `Allen_Astrocyte` should win.
- `x` (36,122) is 77% optic nerve and 83% from union `z`. It is astrocyte-like but carries
  21.5% of the oligodendrocyte marker programme.
- `t` (20,785) is 73% grey matter, with a profile sum of 109. It is a low-count leftover.

**Why the Schwann types: their pinned cells are partly in the wrong tissue.** 79c's breakdown of
79b's pinned cells, which the union kept for both types (`stage4_refit/anchor_regions/`):

| Region | Mona_Schwann | Mona_myelinating Schwann | 79b's Oligodendrocyte |
|---|---|---|---|
| Adjacent soft tissue | 26.0% | 47.4% | 0.4% |
| Choroid | 0.6% | 0.0% | 0.0% |
| White matter | 14.8% | 21.0% | 37.8% |
| Optic nerve | 12.4% | 18.2% | 3.0% |
| Grey matter | 14.6% | 2.4% | 58.8% |
| Retina | 31.6% | 11.0% | 0.0% |

- **Myelinating Schwann** is a mixture: half in soft tissue, where Schwann cells are, and 39% in
  white matter and optic nerve, where the myelinating cells are oligodendrocytes. A refit
  averages the two into a myelin profile.
- **Mona_Schwann** is scattered, mostly in retina, which has no Schwann cells.
- **The panel explains why the reference profile can't tell them apart.** MPZ, PRX, NCMAP and
  DRP2, the myelinating-Schwann genes, are all off the 6k panel. On it, that profile is mostly
  myelin genes the two cell types share.
- **Adjacent soft tissue is a clean filter.** Oligodendrocyte pinned cells are almost absent
  there (0.4%).

**79e — restrict a type's pinned cells to its Regions.** It removes the named types' pinned
cells outside the allowed Regions and passes every other row through unchanged, so a fit on
its output differs from one on its input only in those types' pinned cells. It refuses:
- a type or Region spelled differently from the data;
- a restricted pinned cell missing from the AnnData;
- a type left with 20 or fewer pinned cells, where InSituType drops a type itself.

For the two Schwann types this keeps about 237 (myelinating) and 133 pinned cells.

```bash
cd ~/cosmx-utilities-retina && [ "$(git branch --show-current)" = retina-anchor-supply ] && git pull --ff-only && STAGE3_DIR=stage3_refit ANCHORS=stage4_refit/anchors/union_anchors.csv RESTRICT_TYPES="Mona_Schwann cell|Mona_myelinating Schwann cell" ALLOWED_REGIONS="Adjacent soft tissue|Choroid" OUT_BASENAME=union_anchors_schwann_soft_tissue.csv sbatch pipeline/slurm/79e_filter_anchors_by_region.sh
```

**Next: `rescale=FALSE, refit=TRUE`, our pinned cells only (submitted 2026-12-22).** Once
refit is on, rescale only feeds the second-round selection: step 4 rebuilds each profile from
the counts of its pinned cells alone. With rescale off, the fit refits from exactly the union's
20,014 pinned cells. Against the union fit, the only changes are:
- each profile is its pinned cells' mean, not the rescaled reference;
- the 31 blacklisted genes come back, because the blacklist is a rescale step.

The Schwann profiles are about 86% our pinned cells, so they are expected to stay sinks here.
Committed OPC (23 of ours) and Mona_astrocyte (40) are where this fit can differ most.

```bash
cd ~/cosmx-utilities-retina && [ "$(git branch --show-current)" = retina-anchor-supply ] && STAGE4_DIR=stage4_refit_union_refittrue_norescale INPUT_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv KEEP_GENES=stage4_refit/gene_selection/kept_genes_union3436.txt ANCHORS=stage4_refit/anchors/union_anchors.csv N_CLUSTS=27 RESCALE=false REFIT=true sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/80_insitutype.sh
```

**79e result (job 44556291).** The filtered list kept 133 Mona_Schwann and 237 myelinating
Schwann pinned cells, cell for cell what 79c's percentages give. The other 19,014 pinned cells
are unchanged (20,014 -> 19,384).

**The filtered list only holds with `RESCALE=false`.** With rescale on, the second round picks
Schwann pinned cells again from any Region; on the first refit it added 145 `h` and 40 `z`
cells to Mona_Schwann. So the filtered fit runs with rescale off, and its baseline is the
no-rescale fit above. The two differ only in the Schwann pinned cells.

```bash
cd ~/cosmx-utilities-retina && [ "$(git branch --show-current)" = retina-anchor-supply ] && STAGE4_DIR=stage4_refit_union_schwannsoft_norescale INPUT_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv KEEP_GENES=stage4_refit/gene_selection/kept_genes_union3436.txt ANCHORS=stage4_refit/anchors/union_anchors_schwann_soft_tissue.csv N_CLUSTS=27 RESCALE=false REFIT=true sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/80_insitutype.sh
```

**Results (2026-12-23).** The jobs:
- fit norescale, job 44554440;
- fit schwannsoft, job 44557031;
- 80b union vs norescale, job 44610869;
- 80b norescale vs schwannsoft, job 44610871.

Both fits peaked at about 21.7 GB, so `--mem=64G` is enough for a `rescale=FALSE` fit. 80b
confirms the pinned cells are exactly ours: 20,014 in union and norescale, 19,384 in
schwannsoft.

| | union | norescale | schwannsoft |
|---|---|---|---|
| earned (% of cells) | 80,676 (10.2%) | 385,333 (48.5%) | 314,153 (39.5%) |
| Oligodendrocyte earned | 232 | 19,118 | 19,001 |
| Mona_myelinating Schwann earned | 317 | 25,604 | 1,048 |
| Mona_Schwann earned | 699 | 72,857 | 19,670 |
| Committed OPC earned | 321 | 122 | 121 |

The no-rescale fit refits from our pinned cells alone:
- Union `h` dissolves the same way it did with rescale on:
  - Mona_Schwann, 24.8k;
  - pigmented epithelial, 23.3k (65% soft tissue);
  - Fibroblast, 10.8k (63% soft tissue);
  - pericyte, 10.7k (65% retina).

  So the stromal split comes from our pinned cells, not from the second round.
- Committed OPC stays small: 122 earned, against 40,740 with rescale on. That sink came from
  InSituType's own second-round pinned cells.
- Union `a` mostly does not become Oligodendrocyte:
  - 66% goes to one de novo cluster, `i` (110k cells), with `a`'s Region mix (53% white
    matter);
  - 12% goes to `c`, 63% white matter;
  - only 11% goes to Oligodendrocyte.

  The earned Oligodendrocytes sit mostly in optic nerve (56.5%). With rescale on,
  Oligodendrocyte earned 72k, from 3,249 pinned cells. So the white-matter oligodendrocytes
  join the type only when InSituType adds pinned cells of its own.

The Region filter did two of the three things it was meant to:
- **Myelinating Schwann** fell back to 1,048 earned cells. 68% are in soft tissue, 3% in white
  matter.
- **Mona_Schwann** stopped collecting brain: white plus gray matter fell from 34% to 6% of its
  earned cells. It still earns 19.7k cells, mostly soft tissue (64%), retina (16%) and optic
  nerve (14%).
- **The freed cells did not go to Oligodendrocyte**, which is unchanged at about 19k earned.
  They went to one new de novo cluster, `y`: 23.0k cells from myelinating Schwann (66% white
  matter) and 40.7k from Mona_Schwann (41% white matter, 24% soft tissue).

So the Schwann pinned cells were one sink, and the filter removes it. The oligodendrocyte loss
is a separate problem. The mean profile of the union's 2,000 Oligodendrocyte pinned cells does
not win the white-matter cells; a de novo cluster takes them instead. Those pinned cells are
the unanchored fit's own, not 79b's, so 79c's Region table (79b's pool, 59% gray matter) does
not describe them.

Before changing the Oligodendrocyte pool, 80c measures what `i`, `c` and `y` are:
- if they are oligodendrocyte twins, the next fix is the Oligodendrocyte pool;
- if `y` is a flat, low-count cluster, it should stay unnamed.

```bash
cd ~/cosmx-utilities-retina && [ "$(git branch --show-current)" = retina-anchor-supply ] && REFERENCE_BASENAME=retina_refit_panel.csv FITS="norescale=stage4_refit_union_refittrue_norescale/insitutype_result.rds|schwannsoft=stage4_refit_union_schwannsoft_norescale/insitutype_result.rds|refittrue=stage4_refit_union_refittrue/insitutype_result.rds" sbatch pipeline/slurm/80c_compare_fit_profiles.sh
```

**87 — the three fits in Napari.** `reference/napari_passes_retina_panel36.csv` adds one
column per fit to the live `_metadata.csv` of the 12 stitched slides:

| Napari column | fit | Kopah dir |
|---|---|---|
| `insitutype_36_default` | unanchored | `stage4_refit` |
| `insitutype_36_top500` | 79b | `stage4_refit_anchored` |
| `insitutype_36_mixed` | union | `stage4_refit_union` |

`insitutype`, not `insitutree`: these are flat runs with no hierarchy. `36` is the reference
list the SME approved; it is not a total like the 75 in `insitutree_75`, which counts all 75
leaves including 11 de novo ones. Each fit adds up to 27 lettered clusters to the 36. The
suffix says where the pinned cells came from. Avoid `refit` in these names: the full metadata
file carries AtoMx's `celltype_refit`, which is `refit=TRUE`, and all three fits are
`refit=FALSE`.

The colour is a hash of the label, so a de novo letter keeps its colour across columns even
though letters are not comparable across fits. `a` in `insitutype_36_mixed` and `a` in
`denovo_split` are the same colour and different populations, while the oligodendrocyte
cluster is `w`, `z` and `a` in the three new columns, in three colours.

The merge writes the raw hash colour. `celltypes-to-napari-metadata.py` lost the shared
legibility rule in 7da26a5 (fixed in #143), and `z` comes out `#473F42` on Napari's black
background. On the Mac the merged files are therefore:
1. cut to `Region, insitutree_75` plus the three new columns with
   `scripts/select-napari-metadata-columns.py`, dropping `insitutree_66` and `denovo_split`
   for the SME review;
2. re-coloured with `scripts/recolor-napari-metadata.py`, so a label keeps one legible colour
   in every column.

The live files since 2026-11-06 hold `insitutree_75`, `insitutree_66`, `denovo_split` and
`Region` (`.all-columns.bak` keeps the 13-column version). Back each one up as
`_metadata.csv.pre-panel36.bak` before the upload, and do one slide first.

```bash
cd ~/cosmx-utilities-retina && [ "$(git branch --show-current)" = retina-anchor-supply ] && git pull --ff-only && NAPARI_PASSES=napari_passes_retina_panel36.csv MERGE_INTO_DIR=$HOME/retina_napari_panel36_live NAPARI_OUT_DIR=$HOME/retina_napari_panel36_out sbatch pipeline/slurm/87_napari_metadata.sh
```

Then re-fit with it. `ANCHORS` is the only change from the run that produced the current fit,
and `KEEP_GENES` must be the same list 79b ranked on or the ranking describes a different
gene space than the fit scores in. Write to a NEW `STAGE4_DIR` so the two fits can be
compared rather than one overwriting the other:

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit_anchored INPUT_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv KEEP_GENES=stage4_refit/gene_selection/kept_genes.txt ANCHORS=stage4_refit/anchors/anchors.csv N_CLUSTS=27 sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/80_insitutype.sh
```

Then 77 and 77b again on `stage4_refit_anchored`. The test is whether all 34 types receive
pinned cells AND the named share rises above the refit's 11.2% — the first without the second
would mean the anchors calibrated the profiles without making them competitive, which is a
real possible outcome given how flat the de novo profiles are.

**The supply count predicts the pinned count.** For nine calibrated types the two agree within
a few per cent — rod 498 pinned / 500 candidates, `Allen_VSMC` 315/316, `Allen_Committed OPC`
23/23, `Allen_Fibroblast` 130/133, `HRCA_RPE` 181/184, `Horizontal cell` 23/24,
`Allen_endothelial` 531/547, `Allen_pericyte` 482/525, `Allen_Astrocyte` 1,495/1,554 — and the
three types reading 2,000/1,998 are the `n_anchor_cells = 2000` cap, not a coincidence. That
agreement is the evidence the measurement matches what InSituType computes.

**But the argmax is not InSituType's rule.** `Parasol ganglion cell` holds 3,036 argmax cells
and was pinned 0; `Midget ganglion cell` holds 42 and was pinned 1,731 — inverted. Six types
land in neither bucket for this reason, so `n_exclusive` is a proxy, not the criterion.
Settling it needs `find_anchor_cells`, which 75n now dumps.

**Depth splits the de novo sink in two.** Against a cohort median of 255 counts: `s` (237,671
cells) sits at 143 with 35.6% below 100, and `aa` (68,497) at 145 with 33.1% — 38.5% of the
cohort, compartment-level at best. `z` (75,631, median 265) and `w` (122,730, median 354) are
at or above the cohort median, so depth does NOT explain them. The deep de novo clusters —
`e` 1,760, `r` 1,703, `p` 1,463, `n` 1,423, `f` 1,418 — are genuine off-reference populations.

**78 — how far apart the types are, on the genes the fit sees.** Two profiles that are nearly
identical split a cell's evidence and both lose. Measured on the full panel 2026-11-09:
**29 of 2,016 pairs sit at cosine ≥ 0.99, 131 at ≥ 0.98, 488 at ≥ 0.96**, and the ≥ 0.99 graph
has eight components — ganglion (5), ON-blue/giant/invaginating-midget/diffuse-4/generic
bipolar (5), deep + upper IT (3), amacrine (3), CGE+MGE, H1+H2, cone+S-cone, and a **chained
7** across the diffuse bipolars and OFFx that needs a manual cut. Collapsing each group to one
type takes 64 → roughly 45. Run it again with `KEEP_GENES` once 73 has run on the new cohort:
the pruned panel is what the fit sees, and a pair separable only through dropped genes is not
separable at all.

```bash
cd ~/cosmx-utilities-retina && sbatch pipeline/slurm/78_reference_collinearity.sh
```

**79 — are the cross-atlas duplicates biology or atlas signature?** The reference holds three
astrocytes, three microglia and two each of endothelium, pericyte, smooth muscle, fibroblast
and pigmented epithelium. Measured, these are the *most separable* pairs in the whole
reference — Mona vs Allen pericyte 0.84, endothelium 0.85, smooth muscle 0.88 — which is not
plausible biology for two endothelial profiles and points at the atlases disagreeing with each
other. That matters twice over: InSituType estimates ONE platform-rescaling term, and it
cannot fit three atlases that far apart simultaneously. 79 cross-tabulates run 1's calls
against the FOV sheet's region (not `obs['Region']`, which is stale on a pre-rebuild AnnData)
and reports concentration — the type's share of a region normalised against that region's
share of the cohort, because raw percentages put nearly every type's mode in whichever region
is largest. `REGIONAL` keeps all copies, `MIXED` keeps one per class, `PARTIAL` is decided
against 77: a copy with no pinned cells is not earning its column.

```bash
cd ~/cosmx-utilities-retina && sbatch pipeline/slurm/79_atlas_duplicates.sh
```

**What the triage measured, 2026-11-09** (jobs 43080883 / 43080890 / 43080895, run 1 in
`stage4/`, tables under `stage4/reference_triage/`).

*77.* **22 of 64 types were calibrated**, and `0 were never called at all` — every one of the
42 uncalibrated types still won cells. `Mona_B cell` took 820, `Mona_Schwann cell` 974,
`Mona_myelinating Schwann cell` 675, each on a profile at 3–10% of the de novo median (792.7).
An uncalibrated type that claims a thousand cells is the dangerous case, not the harmless one:
absence is visible, a thousand calls on a profile fitted to nothing look like a result.

Two types were pinned and *still* collapsed — `Mona_fibroblast` (866 pinned, profile at 7.7%)
and `Mona_astrocyte` (42 pinned, 7.0%). The pinning step found "best matching" cells for them
and the match pulled the profile **down**, which means the cells it chose were shallow. A
looser pinning threshold would therefore make this worse, not better. The lever is the type
list and the cohort.

The four largest de novo clusters carry the four smallest profiles — `h` 157,522 cells at
256.7, `o` 120,906 at 147.0, `m` 111,723 at 140.9, `a` 102,468 at 87.8 — so 59% of the cohort
sits in flat attractors while `p` holds 9 cells at 2,803. The de novo median is held up by the
small clusters; it is the right yardstick for "a profile fitted to data", not for a typical
cell.

*Within every collinear pair, one arm captured the calibration and the other starved.*

| pair | cosine | pinned | called |
|---|---|---|---|
| `HRCA_OFF midget ganglion cell` | 0.9985 | **927** | 1,517 |
| `HRCA_ON midget ganglion cell` | | 0 | 117 |
| `HRCA_H1 horizontal cell` | 0.9953 | **33** | 4,390 |
| `HRCA_H2 horizontal cell` | | 0 | 679 |
| `HRCA_ON parasol ganglion cell` | 0.9923 | **46** | 98 |
| `HRCA_OFF parasol ganglion cell` | | 0 | 88 |
| `Allen_CGE interneuron` | 0.9909 | **146** | 173 |
| `Allen_MGE interneuron` | | 0 | 35 |

No pair has both arms pinned, and every bipolar, every amacrine and both cones have none. So
"it attracted pinned cells, therefore it was separable" is **wrong** as a merge veto: inside a
collinear pair the pinning picks a winner. 927 of OFF midget's 1,517 cells ARE its pinned
cells, assigned by the overwrite rather than by the likelihoods. The ON/OFF split in run 1 is
an artifact of which arm captured the tuning.

*79,* on 777,408 cells (849,510 less the 51,911 in excluded FOVs), with the regions near
balanced — white matter 23.3%, retina 22.0%, optic nerve 21.6%, gray matter 21.0%, adjacent
soft tissue 12.0%, choroid 0.1%.

| class | verdict | reading |
|---|---|---|
| astrocyte | PARTIAL **by 0.01** | each owns its tissue — HRCA retina 0.49 / 60%, Allen gray matter **0.97 / 98%**, Mona optic nerve 0.50 / 61%. Treat as REGIONAL: keep all three. |
| pericyte | PARTIAL | Allen owns gray matter (0.68, 75%); Mona leans optic nerve weakly (0.16) |
| endothelium | too few cells | distinct homes (Mona retina 0.40, Allen gray matter 0.61) but Mona has 164 cells |
| pigmented epithelium | too few cells | `HRCA_retinal pigment epithelial cell` is the strongest regional signal in the table — 2,265 cells, **91.4% in retina**, 0.89. RPE needs no rescue. `Mona_pigmented epithelial cell` has 125 cells, 0 pinned, a collapsed profile |
| microglia | MIXED | HRCA and Allen both home gray matter, and the **retina** profile outnumbers the brain one there 1,962 to 251 |
| fibroblast | MIXED | both home adjacent soft tissue; `Mona_fibroblast` is one of the collapsed profiles |
| smooth muscle | MIXED | both home adjacent soft tissue; `Allen_…smooth muscle cell` takes 4,854 cells there |

So the duplicates are not one phenomenon. Astrocytes divide the tissue cleanly and all three
stay. Microglia, fibroblast and smooth muscle compete for the same tissue and want one copy
each. Twice a reference type wins tissue it has no business in — a retinal microglia profile
in gray matter, a cortical smooth-muscle profile in orbital soft tissue — which is what the
single shared rescaling term predicts when the atlases disagree.

**What the SME settled, 2026-11-10** (full wording in `reference/FOV_ANNOTATIONS.md`).
The type list goes **64 -> 55** on her answers alone, before any retina decision:

| change | types | left |
|---|---|---|
| lymphoid out — she reviewed the H&E on every case and saw no concerning inflammation | -3 | 61 |
| hippocampus + both spiny-neuron types out — the brain blocks are cortex and subcortical white matter only | -3 | 58 |
| cortical excitatory -> ONE type: "excitatory neuron is sufficient, without the deep vs superficial labelling" (Upper IT, Deep IT, Deep NP, Deep CT/6b) | -3 | 55 |
| 79's MIXED classes, one copy each: microglia, fibroblast, smooth muscle | -3 | 52 |

Astrocytes keep all three copies (79: each owns its tissue). Pericyte, endothelium and
pigmented epithelium are undecided and small.

**The retinal collapse is APPROVED (2026-11-25) and the type list is 64 -> 36.** 27 retinal
types become 10; the groups are in `reference/README.md`. Pairs at cosine >= 0.99 fall from 29
to **5**. Three groups remain above the bar -- the ganglion trio (0.9944-0.9965), midget vs
cone bipolar (0.9946), and CGE vs MGE (0.9909). The first two are her approved splits; the
third was never put to anyone. **Run `77_reference_calibration.sh` on the refit before
raising any of them again**: a measured 927-vs-0 split is a better argument than a cosine.

She approved it only after asking whether the collapse destroys the per-cell expression data.
It does not -- it changes the label a cell carries, not what was measured in it -- and that
is the answer the approval rests on, so it belongs in the methods.

⚠ **The retina is almost all CENTRAL (near macula); `uwa7761eyes` is the exception.** That
kills the plan to collapse the fovea-enriched HRCA subtypes as peripheral-only — the opposite
holds, and midget/foveal types are the ones the cohort is made of. It also leaves one
anatomically peripheral retina among eleven central ones, in the donor whose brain we already
excluded: a confound for any retina comparison, and not a quality problem.

**Still open on granularity:** she ruled on excitatory neurons but was not asked about the
cortical inhibitory classes (`Allen_CGE interneuron`, `Allen_MGE interneuron`,
`Allen_LAMP5-LHX6 and Chandelier`, mutually 0.985-0.991). By the same logic one
`Inhibitory neuron` would follow, but that is an inference, not her answer — ask on Friday.

**The FOV questions are ANSWERED (2026-11-16) and the cohort is final.** She ruled on all 7
collisions and all 46 unruled FOVs in Napari; the sheet is 2,595 rows with **184 FOVs
excluded**. Full rulings in `reference/FOV_ANNOTATIONS.md`, pinned by
`tests/test_fov_annotations_sme_rulings.py`. Two consequences for the refit:

- `UWA7689eyes` **86-102 is not retina** — 86 and 102 are adjacent soft tissue and 87-101 are
  soft tissue mixed with retina. The run-1 cells there carried the stale AtoMx label.
- Most of her answers are **mixtures**, now carried verbatim in a new `region_mixture` column
  while `region` stays the single primary. 567 FOVs are flagged `mixed_adjacent=1`, so any
  statement about ONE tissue should filter on `mixed_adjacent == 0` — a mixed FOV's cells are
  a blend and its single region label is partly wrong by construction. That applies to
  `21_qc_by_region.sh` and to 79's concentration table, neither of which filters today.

Nothing from the neuropathologist blocks stage 70 now. The remaining block is the type list:
27 retinal rows in `reference/retina_type_merges_refit.csv` wait on Kathryn Pepple.

**Applying a merge: relabel upstream, do not average columns.** Averaging two columns of the
built reference gets the cell weighting wrong and quietly favours the rarer subtype. The merge
belongs in the profile builders in `~/keene-lab/retina-brain`, where `getRNAprofiles()`
re-derives the merged profile from the cells themselves. Those builders read raw atlas H5ADs
that are **not** in this repo and not on Kopah: they live on a stopped `cosmx-retina` EC2
instance in us-west-2 (instance id in `fargate/.env`, never committed), on a 512 GiB data
volume whose `DeleteOnTermination` is **true** — snapshot it, or copy the H5ADs off, before
the merge work depends on it.

The decisions themselves belong in a committed merge map (`source type → kept name | DROP`)
so the diff between two runs says exactly what changed. Every merge then has to land in three
places or `insitutree_typing.R:144` fails: the reference columns, the hierarchy JSON leaves,
and `prep_insitutree_profiles.py --drop-named`. And the trade is permanent — merging ON/OFF
midget means nobody can report that distinction from this dataset later, which is why the
list goes past the SME before it is applied.

Check the branch before every submit — a Klone worktree can be taken over by another
session, and `git pull` alone would then build someone else's tree:

```bash
cd ~/cosmx-utilities-retina && git fetch origin && git checkout main && git pull --ff-only
```

**The rebuild starts at stage 1, not at 70.** 70 would apply the exclusions, but the QC
statistics, the HVGs, the PCA and the Leiden clustering in the stage-3 object were all
computed with the 184 excluded FOVs still in it, and the 46 newly annotated FOVs still carry
their stale `Region`. Filtering at 70 does not undo either, for the same reason filtering
after a fit does not undo a profile adapted on bad cells.

⚠ **Stage 10 writes to `${KOPAH_PREFIX}/anndata/<slide>.h5ad` with no prefix knob**, so
re-running it OVERWRITES run 1's per-slide objects. They rebuild from the flat files and run
1's typed result in `stage4/` is untouched, but run 1 stops being reproducible byte-for-byte
from Kopah alone. Keeping both would mean a second `KOPAH_PREFIX` and a second checkout.
Stages 20-40 take `STAGE3_DIR`, so those go to `stage3_refit` and run 1's stage 3 survives.

**The refit writes to its own prefix, `stage4_refit`.** Run 1 stays in `stage4/` as the
working deliverable until the new fit is reviewed, so every stage below carries
`STAGE4_DIR=stage4_refit`, and nothing overwrites run 1.

**Upload the 36-type reference once, before anything reads it.** It is committed, but the
stages read it from Kopah. The destination is written out in full so no `KOPAH_PREFIX` from
the login shell can redirect it:

```bash
cd ~/cosmx-utilities-retina && s5cmd cp pipeline/reference/retina_refit_panel.csv s3://brainlabkg/cosmx-retina/reference/retina_refit_panel.csv
```

Then stage 1, which is what carries the new annotations into `obs`. **Set the array to the
number of slides in the manifest** — the script's default is the 57-slide GBM cohort:

```bash
cd ~/cosmx-utilities-retina && sbatch --array=1-12 pipeline/slurm/10_flatfiles_to_anndata.sh
```

`FOV_ANNOTATIONS` and `MAX_AREA` are already set in this checkout's `.env`; stage 1 reads the
committed sheet through them. Then QC and concatenation, dropping the ciliary/cornea region
before any statistic is computed on it:

```bash
cd ~/cosmx-utilities-retina && STAGE3_DIR=stage3_refit DROP_EXCLUDED_FOVS=1 sbatch pipeline/slurm/20_concat_qc.sh
```

**`DROP_EXCLUDED_FOVS=1` is not optional here.** `EXCLUDE_REGIONS` drops by region NAME and
reaches only the 57 ciliary/cornea FOVs; 126 of the 184 exclusions are White matter, Gray
matter or Adjacent soft tissue on `uwa7761eyes`, and those region names must stay for the
other eleven donors. Without this knob that donor's excluded brain reaches the QC thresholds,
the HVGs and the PCA -- the exact thing this rebuild exists to prevent. The stage warns when
it keeps flagged cells; read the log for either `Excluded FOVs: dropping ...` or the WARN.

```bash
cd ~/cosmx-utilities-retina && STAGE3_DIR=stage3_refit sbatch pipeline/slurm/30_pearson_pca.sh
```

```bash
cd ~/cosmx-utilities-retina && STAGE3_DIR=stage3_refit sbatch pipeline/slurm/40_cluster.sh
```

Then the InSituType input, built from the new stage 3. **Do NOT pass
`FOV_ANNOTATIONS_BASENAME` here.** Stage 20 already dropped those cells, and 70's
`excluded_mask()` fails the job when none of the excluded (slide, FOV) pairs matches a cell —
deliberately, because an exclusion that silently matches nothing is indistinguishable from one
that worked. Passing both is how this rebuild lost a stage-70 submission on 2026-12-12:

```
ERROR: none of the 184 excluded (slide, FOV) pairs matched any cell.
```

That error is the *confirmation* that stage 20's drop persisted, not a failure of it.

```bash
cd ~/cosmx-utilities-retina && STAGE3_DIR=stage3_refit STAGE4_DIR=stage4_refit sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/70_prep_insitutype.sh
```

Exactly one stage drops the excluded FOVs, and which one depends on where the run starts.
From stage 1 (this rebuild) it is stage 20, because the cells must not reach the QC
thresholds, the HVGs or the PCA. Starting at 70 against an existing stage 3 — the pre-rebuild
path — it is 70, which is the first chance that path has to apply the rulings at all.

**Read the first line of 70's log before letting anything follow it.** It must say
`Using KOPAH_PREFIX=cosmx-retina from .../pipeline/.env` — the proof the job is pointed at this
study and not at whichever one the login shell's `kopah` helper last exported. A second line,
`NOTE: ignoring inherited KOPAH_PREFIX ...`, appears **only** when the ambient shell actually
set one; a clean login shell prints just the first. Its absence is not a problem to chase.

Then gene selection. Read `gene_selection_summary.txt` and resubmit with different
`BG_MULT` / `REF_QUANTILE` if the union leaves the 3,000–5,000 band. Starting from run 1's
3.00 / 0.50 means any movement is the cohort's doing, not a threshold drift:

⚠ **73 and 74 default `STAGE4_DIR` to `stage4_anchor`**, not `stage4`, and all three stages
default `REFERENCE_BASENAME` to the GBM panel. Both are set explicitly below. A submit-time
`VAR=... sbatch` wins over `.env` since the env-loader guard, so these overrides do apply.

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv INPUT_KEY=stage4_refit/insitutype_input.h5 sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/73_select_genes.sh
```

Then the K sweep on the pruned panel. Confirm the minimum is **interior**, not `CENSORED` at
a range edge:

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv INPUT_KEY=stage4_refit/insitutype_input.h5 KEEP_GENES=stage4_refit/gene_selection/kept_genes.txt K_SWEEP_OUT=k_sweep_refit sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/74_choose_k.sh
```

Then the fit. **Replace `<K>` with the number 74 chose** — do not reuse run 1's 19; the
gene set and the type list have both changed, and InSituType's per-cluster penalty is
`2 x n_genes`, so K moves when the panel does:

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit INPUT_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv KEEP_GENES=stage4_refit/gene_selection/kept_genes.txt N_CLUSTS=<K> sbatch --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1 pipeline/slurm/80_insitutype.sh
```

Then the one diagnostic that says whether the simplification worked — how many of the 36
types received pinned cells, against 22 of 64 in run 1:

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv sbatch pipeline/slurm/77_reference_calibration.sh
```

Read it for the three groups the collapse did not separate: midget vs parasol ganglion
against the generic `HRCA_retinal ganglion cell`, midget vs cone bipolar, and CGE vs MGE. A
927-vs-0 split inside any of them is the measurement to take back to the specialists.

Then 77b on the same fit, which is what decides whether the remaining uncalibrated types can
be rescued at all (keep `STAGE4_DIR` identical to the 77 submit above):

```bash
cd ~/cosmx-utilities-retina && STAGE4_DIR=stage4_refit REFERENCE_BASENAME=retina_refit_panel.csv INPUT_KEY=stage4_refit/insitutype_input.h5 KEEP_GENES_KEY=stage4_refit/gene_selection/kept_genes.txt sbatch pipeline/slurm/77b_anchor_supply.sh
```

Then the fit itself, with the pruned panel and the swept K, followed by the triage section
above — markers, component decomposition, and the SME naming round — before 84 and 85.

**Partitions.** 74, 80 and 85 all take hours, so every one of them carries
`--account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1` on the first submit,
as the 74 command above does — never as a follow-up once a job has already been preempted.
74 carries no `--requeue`, so a preemption cancels the sweep outright with nothing written.
See Gotchas for why a CPU job goes on the GPU slice and why tying it up is the right trade.

### What the refit invalidates

**Every de novo letter changes.** New cohort, new gene set, new K, new clustering, new
letters. These all have to be rebuilt afterwards and none of them survives:

- `reference/denovo_annotations/retina_stage4_denovo_leaves.csv`
- `retina_hierarchy_denovo_leaves*.json` — all three leaf sets
- the `a_deep_retinal` split, which is defined as Leiden component 22 *within* letter `a`
- all three typing columns in the Napari `_metadata.csv` files

The compute is not the expensive part. The annotation cycle is — marker heatmaps, naming the
letters, SME sign-off — and it runs again from scratch. So batch every pending change into
this one rebuild rather than iterating, and keep run 1's 75-leaf result as the working
deliverable meanwhile; it is good enough to keep reviewing against.

### Do not build the choroid splitter yet

The SME placed `a_deep_retinal` in the **choroid**, which is the one population positively
identified that the hierarchy has no home for. Giving it a leaf means deriving a profile for a
*sub-component* of a de novo cluster, because the profile matrix takes its columns from
InSituType's `$profiles` and that has a column for `a`, not for its parts —
`prep_insitutree_profiles.py` cannot do this today.

Wait until after the refit. A pruned panel and a re-tuned K is exactly the change that could
let choroid separate as its own de novo cluster, in which case it needs a name and nothing
else. Build the splitter only if it is still buried.

### Open before this starts

Each of these would otherwise force another pass:

- ~~**7 FOV collisions** unruled~~ — **DONE 2026-11-16**, with the other 46. See
  `reference/FOV_ANNOTATIONS.md`.
- ~~**`uwa7761eyes` adjacent soft tissue** — 26 FOVs, currently kept~~ — **EXCLUDED
  2026-11-10** on her conditional ruling, the condition being the stage-21 measurement
  (101 median counts against 191, rank 12 of 12).
- ~~**That donor's optic nerve QC**~~ — **MEASURED** (job 43071516): 1.30x the other donors'
  optic nerve, rank 2 of 12, so keeping it is well supported. `21_qc_by_region.sh` is on
  `main` now; re-run it after stage 1 to pick up the new annotations:

  ```bash
  cd ~/cosmx-utilities-retina && FOCUS_SLIDE=uwa7761eyes sbatch pipeline/slurm/21_qc_by_region.sh
  ```

  Read `genes_per_100_counts` beside `ratio_to_others`: the first says whether the cells
  are thin, the second whether they are indistinct, and only the second would support
  calling that brain degraded. It compares each of that donor's regions against the OTHER
  donors' cells in the SAME region, which is the only comparison that means anything here: optic nerve is sparser
  than retina in every donor, so measuring it against a cohort-wide or slide-wide median
  would call it degraded wherever the eye is good. Its own excluded gray and white matter
  are the control in the same table — if they are visibly worse than the optic nerve and
  retina, the exclusion was drawn in the right place. Minutes, obs-only, `ckpt` is fine.


## Gotchas

**`scp` no longer expands `~` on the remote side.** Recent OpenSSH runs scp over SFTP, which
takes `~/foo` literally as a directory named `~`. Remote paths are already relative to your
home, so write `klone:napari_metadata_out`, not `klone:~/napari_metadata_out`. The error is
`No such file or directory`, which reads like the job failed when it did not. (Brace
expansion does not work either — use `*`.)

**`sbatch` can time out on the REPLY and still have submitted the job.** `Socket timed out on
send/recv operation` means the request reached slurmctld but the answer did not come back, so
re-submitting gives you two identical jobs. Check `squeue --me` before re-running.

**Not every stage can use `APPTAINER_RSC`.** The colour function in the Napari metadata
scripts is DuckDB's `hash()` — shared across six scripts so a label keeps one colour whichever
wrote it — and `duckdb` is a project dependency that the analysis containers do not carry.
`87_napari_metadata.sh` therefore runs under `uv run --no-project` with an explicit
dependency list, NOT `uv sync`: a full sync also builds `napari-cosmx-fork`, a GUI package
with no role here, and a job should not depend on a project environment being in any
particular state. Warm the cache once on a login node by running the same command there.

**Watch where uv puts the environment.** A stray `UV_PROJECT_ENVIRONMENT` or `VIRTUAL_ENV`
can send `uv sync` at the system interpreter — it fails with `Permission denied` on
`/usr/local/lib/python3.9/site-packages`. Set `UV_CACHE_DIR` and `UV_PROJECT_ENVIRONMENT` to
/gscratch paths; the defaults sit under `$HOME`, whose 10 GB quota the cache fills quickly.



**`pipeline/.env` used to OVERWRITE variables you passed on the command line — fixed
2026-11-04, but know the shape of it.** Every stage did `set -a; source .env; set +a`, so
`FOO=bar sbatch stage.sh` lost to a `FOO=` line in `.env`. It cost a run: `.env` sets
`REFERENCE_BASENAME=retina_combined_panel.csv` for stage 4b, stage 85 read the same name for
its InSituTree profile matrix, and the fit started against the **atlas** reference. It did not
fail on a missing file — it ran, and died later with `hierarchy leaves absent from reference
profile columns`, an error pointing at the hierarchy, which was correct. The tell was in the
log: `reference: 5993 genes x 64 cell types` where 84 had written `3,349 genes x 66`.

All 58 stages that read `.env` now load it through `slurm/_load_env.sh`, which keeps the
caller's value and **echoes the NAMES of the overrides it kept**, so a log records which
values a run actually used rather than which were requested. (`76_seaad_mtg_reference.sh`
is the one stage that does not read `.env`.) 85's profile matrix is also
`TREE_PROFILES_BASENAME` now, not `REFERENCE_BASENAME`, because one name standing for both
the atlas file and the InSituTree profile matrix is what made the collision possible.

**An earlier version of this paragraph claimed every stage was converted. Four were** — the
rest still bare-sourced `.env` until 2026-11-08, which is how the next two bugs got through
unnoticed on every stage but those four. Both are fixed in `_load_env.sh`, and
`slurm/tests/test_load_env.sh` covers each by name; read the header before changing it.

**The ambient shell is not the command line.** `sbatch` defaults to `--export=ALL`, so every
variable exported in the login shell reaches the job looking exactly like a deliberate
`FOO=bar sbatch`. On 2026-11-06 a `kopah` helper in `.bashrc` exported
`KOPAH_PREFIX=cosmx-gbm`, and three retina stages submitted from that shell ran against the
**GBM** study's prefix — 74 only failed because the retina reference does not exist there.
`_load_env.sh` now takes anything matching `^(KOPAH_|AWS_|SOURCE_S3_|APPTAINER_|SLURM_)` from
`.env` and nowhere else, says so in the log, and prints the `KOPAH_PREFIX` every run is using.
A worktree is a study; which bucket it reads is a property of the checkout, not of the shell.

**Secrets must never be echoed.** The first `_load_env.sh` printed `NAME=value` for every
override it kept. Because the caller set includes everything inherited from the shell, that
wrote `KOPAH_SECRET_ACCESS_KEY` and `AWS_SOURCE_SECRET_ACCESS_KEY` in clear text into job
logs on a shared filesystem. It now prints names only. `pipeline/logs/` is gitignored so
nothing reached git, but logs written before 2026-11-06 contain live keys and should be
purged.

**The habit that would have caught it earlier:** `pipeline/.env.example` is committed and lists
every name `.env` defines. Before relying on an override, check whether that name is already
spoken for there — and read back the dimensions or counts a stage reports instead of assuming
it took your value.



- **R progress goes to `.err`, Python progress to `.out`.** The R stages (`30`, `73`, `74`,
  `80`, `85`) log with `message()`, which writes to stderr — `pearson_pca.R` for instance has
  four `message()` calls and no `print`/`cat` at all, so its `.out` holds only the wrapper's
  bash `echo`s. Grep `pipeline/logs/<stage>_<jobid>.err` for anything R said. (`73`/`74` also
  `cat` their summary files from bash at the end, so those land in `.out`.) The Python stages
  (`10`, `20`, `70`, `81`) use `print()` and behave as expected.
- **A silent R log is usually not a hang.** These scripts log at phase boundaries only, so
  `30` prints nothing between `counts: ...` and `writing embedding` while it computes
  residuals and the SVD. Compare elapsed time against the job's `--time` before worrying.
- **`--export-batch` is mandatory** when building this manifest, or you get 24 rows.
- **Raw flat files land OUTSIDE `KOPAH_PREFIX`.** `migrate_s3_to_kopah.py` sets
  `dst_key = src_key`, so they mirror the source path at
  `s3://brainlabkg/CosMx-retina/…` while only pipeline outputs go under
  `cosmx-retina/`. This looks wrong in the transfer log but is deliberate — it is
  what makes the flat files shareable between runs.
- **`obs` is wide.** This study's flat-file metadata carries ~190 columns, including
  ~100 AtoMx neighborhood-composition floats and AtoMx's own
  `RNA_RNA_Cell.Typing.InSituType.1_1_clusters` call. All of it lands in `obs`. That is a
  feature — the AtoMx call is what lets `scripts/compare-cell-typing.py` diff our R typing
  against theirs — but it does inflate the per-slide `.h5ad` and stage-3a memory.
- **`.env` beats the submit environment** for any variable it defines. `INPUT_KEY`,
  `KEEP_GENES`, `N_CLUSTS` and `K_SWEEP_OUT` are deliberately left unset in `.env` so
  they can be set per submission.
- **`MANIFEST` must be an absolute path** — slurm copies the batch script out of the
  repo, so a relative path resolves against the spool dir.
- **ANY job measured in hours goes on the dedicated slice, from the first submit:**

  ```
  --account=glioblastoma --partition=gpu-l40s --qos=normal --gres=gpu:1
  ```

  Not `ckpt`. `--gres=gpu:1` is required or the job will not schedule there. These are CPU
  jobs — 74, 80 and 85 all run the InSituType R container with no CUDA — and the GPU goes
  unused; `gpu-l40s` is simply the only non-preemptible partition the `glioblastoma`
  allocation owns. **Tying the GPU up is fine**: about three people use the slice, and an
  idle GPU-hour is far cheaper than a six-hour run thrown away. Preemption restarts a
  non-checkpointing fit from zero, and `74_choose_k.sh` carries no `--requeue` at all, so a
  preempted sweep is cancelled outright with nothing written. An earlier version of this line
  said the `80` job was "short enough for `ckpt`" at ~840k cells — that was wrong, and it
  cost ~6h on the Maddie SEA-AD K runs. Short jobs (73, 70, 84, plots) can stay on `ckpt`;
  they requeue cheaply. `gpu-l40s` has ~377G, so two `--mem=256G` jobs will not fit together
  — chain them with `--dependency=afterany:<jid>`. Older notes in this repo spell the QoS
  `gpu-l40s` or `glioblastoma-gpu-l40s`; `normal` is the one confirmed to work.
