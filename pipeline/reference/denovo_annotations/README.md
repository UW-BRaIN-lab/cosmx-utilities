# Stage 4 de-novo cluster annotations

InSituType's de-novo clusters (cells that don't match the GBmap reference) come out as
single letters `a`–`l`. These tables assign each letter a biological identity from that
run's de-novo marker heatmap (`marker_pseudobulk.py --clusters a,…,l`, rendered with
`R/marker_heatmap.R`). Apply them with `pipeline/python/annotate_denovo.py`, which
rewrites `obs.cell_type` so a letter becomes e.g. `a - MES/AC-like tumor` — **keeping the
letter prefix** so it stays clear the cluster was de-novo discovered, not reference-named.
Named GBmap reference types are left unchanged.

The letter labels are **arbitrary and run-specific** — `a` in one run is unrelated to `a`
in another. Each table stands alone.

Columns: `denovo_label`, `annotation` (what gets written to `cell_type`), `top_markers`,
`quality` (confidence note — clean / moderate / low-signal / low-confidence / mixed).

## The four Wenyu InSituType runs

All on the 2.33M-cell min50 cohort, GBmap reference, non-preemptible gpu-l40s slice.

| table | reference | profile update | notes |
|---|---|---|---|
| `stage4.csv` | Core, level 4 | rescale only | ~90% de-novo; baseline |
| `stage4_refit.csv` | Core, level 4 | rescale + refit | refit inflated rare immune types (Reg_T/DC3) |
| `stage4_ext_l3.csv` | Extended, level 3 | rescale + refit | refit inflated rare types (B_cell/RG) |
| `stage4_extl3_rescale.csv` | Extended, level 3 | rescale only | **keeper** — no fabricated labels; ~36% in a tumor-restricted stressed/low-signal cluster |

See memory `project_insitutype_letter_clusters` for the full run history and the
rescale-vs-refit / Core-vs-Extended findings.

## SORL1 3D cohort (Maddie), Brain_6k reference

`stage4_k30.csv`: 30 de novo clusters (`a`-`z`, `aa`-`ad`) from the K=30 run
(`update_reference=TRUE, rescale=TRUE, refit=FALSE`, 3,348-gene pruned panel, 793,380 cells), read from
marker lists, the Leiden cross-tab, per-cluster donor spread and carrier enrichment. Letters are specific to
that run. The 13 named Brain_6k types are unchanged. Confidence is in `quality`; several rows are
donor-specific stress states or unresolved low-information clusters and should not be read as cell types.

`stage4_k21.csv`: the 21 de novo clusters of the K=21 run (the recommended working resolution), same method.
Marker lists for every type in a fit come from `python/top_markers_from_profiles.py`.

`stage4_k21_seaad_markers.csv`: SEA-AD MTG marker evidence for the same K=21 run, one row per type (21 de novo +
13 named Brain_6k controls), beside the current annotation. Built by `python/marker_overlap_annotation_table.py`
from `marker_overlap_vs_reference.py`. Evidence to check in Napari, not a rename: it has no `keep`/`new_name`
columns. `support` = strong (concordance >= 0.95 and overlap p < 1e-3) / partial (p < 0.05) / none.

Built from the full `marker_overlap.csv` of the K=21 run (SEA-AD MTG reference).

## Full cohort, k=27 anchor-cohort fit (GBmap Core-L4)

`fullcohort_pruned_k27.csv`: the 27 de novo clusters (`a`-`z`, `aa`) of the anchor-cohort fit
(`stage4_anchor_pruned/anchor/anchor_typing.h5`). `pi_annotation` is the PI's call from her H&E review
(2026-10-30); `keep`/`new_name` follow it. `b` is the Low_signal sink, which she did not annotate. Five letters are
dropped because a GBmap type covers them (`aa` oligodendrocyte, `l` endothelial, `u` TAM) or they are junk (`h`, `r`).
All four neuron letters are kept so excitatory and inhibitory neurons can be told apart.

This table feeds `python/prep_insitutree_profiles.py` -> `../insitutree_profiles_k27.csv`, whose columns are the leaves
of `../insitutree_hierarchy_k27.json`; `python/tests/test_k27_hierarchy.py` keeps the three in lockstep.
`../insitutree_hierarchy_k27_neuron_ei.csv` is the `LABEL_MAPS` file that collapses the neuron leaves to
Excitatory_neuron / Inhibitory_neuron.

85/85b read the hierarchy from the repo but stage the PROFILE MATRIX from Kopah `reference/`, so upload it before
submitting: `s5cmd cp pipeline/reference/insitutree_profiles_k27.csv s3://$KOPAH_BUCKET/$KOPAH_PREFIX/reference/`.

### Reading the k27 labels of shallow cells: below 100 counts, compartment level only

For cells with `total_counts < 100`, read the InSituTree label at the **compartment** level only: the top level
of `../insitutree_hierarchy_k27.json` (`Astro_AC_MES`, `OPC_NPC`, `Oligodendrocyte`, `Neuron`, `Vascular`,
`Myeloid`, `Lymphoid`, `Low_signal`). Don't count, plot or compare their leaf types (e.g. `OPC-like` vs
`OPC_denovo`) as if they were resolved. Roll them up to their compartment, or leave them out of leaf-level results.

Why (`slurm/85g_typing_confidence_by_depth.sh`, run 2026-12-10 on the surgical arm and the postmortem k27 run's
tumour regions): below 100 counts, 51% of surgical and 36.5% of postmortem typed cells have a leaf posterior
(`obs.insitutype_prob`) under 0.8, against 2–15% in deeper bins. The compartment-level posterior
(`probs_annotLevel_1` in 85b's `per_slide_summaries/`) stays high there (median 0.97–0.99). The leaf posterior only
weighs sibling leaves, so a shaky leaf call doesn't make the compartment call shaky. This affects 30,154 surgical
cells (2.3%) and 425,035 postmortem tumour-region cells.

The 100–200 bin is borderline (leaf posterior under 0.8 for 34% surgical, 20% postmortem): flag any leaf-level result
that leans on it. Confidence is necessary, not sufficient, because InSituType posteriors saturate near 1;
`slurm/85h_marker_enrichment_by_depth.sh` checks the shallow calls against each type's reference markers.
