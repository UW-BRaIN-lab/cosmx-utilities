# Shared modules proposal: what could move into uv workspace packages

Status: proposal only. This document changes no code. The extraction itself waits until
characterization tests cover the code involved (Phase 3). Surveyed at commit `6f43f6f`.

Scope: `scripts/`, `pipeline/python/`, `pipeline/reference_builder/`, `util/`, `ec2/`, `fargate/`
and `napari-cosmx-fork/`. SORL1-specific code is out of scope and left out. `util/` and `fargate/`
hold no Python (shell scripts, JSON and Markdown only), so they appear below only as runtimes.

Locations are written `file:function Lstart-end`, with 1-based line numbers at `6f43f6f`.

## 1. Summary

- **20 duplicate groups** were found. Three of them are already known and verified here: the colour
  hash, the S3 prefix listers, and the cached S3 client. The other 17 are new. The largest are:
  - h5py string decoding: 10 local copies in 4 variants.
  - Readers of the InSituType result `.h5`: 11 sites.
  - The de novo label rule: 9 sites, with 4 different meanings.
  - Napari metadata constants: about 25 repeated definitions.
  - S3 sub-prefix listing: 7 copies.
- **3 workspace packages** are proposed, plus two cleanups inside `pipeline/python/` that need no
  package:
  - `packages/cosmx-core` (`cosmx_core`): pure Python plus pandas. It holds the colour rule, the
    Napari `_metadata.csv` conventions, the cell-ID formats and the de novo rule.
  - `packages/cosmx-s3` (`cosmx_s3`): boto3. It holds client factories, prefix listing, object
    helpers, and required-env/`.env` loading.
  - `packages/cosmx-h5` (`cosmx_h5`): h5py. It holds string encode/decode, plus readers for the
    typing-result, profiles and CSC-counts `.h5` formats.
- **The main runtime constraint is the Hyak containers.** Slurm stages bind-mount only
  `${PIPELINE_DIR}` (`<repo>/pipeline`) into the containers. So anything under `<repo>/packages/` is
  invisible to `pipeline/python/` code today. Packages used by containerised pipeline code need one
  infrastructure PR first (step 7 of the plan). Until then, pipeline-only helpers should keep using
  the sibling-module pattern that already works: `anchor_profiles.py`, `pseudobulk_core.py`,
  `plot_qc.py`, `fov_exclusions.py` and others.
- **Several "duplicates" drifted on purpose, or have drifted in ways that matter scientifically.**
  The de novo rule, the colour hashes in the figure scripts, and the AtoMx slide walk are examples.
  Extracting these must keep each caller's current behaviour unless the user decides otherwise.
  Section 9 lists those decisions.

## 2. Method

I read the Python through Serena (`mcp__serena__serena_repl`, ty language server). The built-in
Read tool is denied for `*.py` here.

1. **Inventory.** I ran `git ls-files '*.py'` and dropped tests and SORL1, which left 127 files. I
   called `s.lsp.get_symbols_overview(f, depth=0)` on each file, then grouped the top-level
   functions and classes by name. That gave 27 names defined in more than one file, ignoring `main`.
   One of those is `parse_args`, in 57 files.
2. **Comparison.** For every same-named group I called `s.lsp.find_symbol(name, relative_path=f,
   include_body=True)`. I normalised each body by stripping docstrings, comments and blank lines,
   hashed it, and read the variants side by side to describe the drift. Groups with the same name but
   unrelated bodies are listed in section 4 and dropped.
3. **Pattern search.** I ran `s.fs.search_for_pattern` for the following, then mapped each hit to
   its enclosing function through the symbol overview's line ranges:
   - S3 and environment: `boto3.client(`, `boto3.Session`, `load_dotenv(`, `ENV_PATH`, `os.environ`,
     `httpfs`/`CREATE SECRET`.
   - h5 and AnnData I/O: `read_h5ad(` (and `backed=`), `h5py.File(`, `["cell_id"]`/`["cell_type"]`.
   - Napari metadata: `_metadata.csv`/`_metadata_file.csv.gz`, `COLOR_SUFFIX`/`METADATA_SUFFIX`/
     `CELL_ID_COLUMN`, `*_RE =`, `read_csv(`/`to_csv(` in the Napari scripts.
   - CLI, logging and plotting: `argparse.ArgumentParser(`, `logging.`, `print(... file=sys.stderr)`,
     `sys.exit("ERROR`, `matplotlib.use(`, `.savefig(`.
   - Imports between files: `sys.path.insert`, `spec_from_file_location`, `from <sibling> import`.
4. **Usage counts.** For importable modules I used `s.lsp.find_referencing_symbols`. Hyphenated
   scripts are not importable, so for them I counted call sites within the file with a pattern
   search.
5. **Runtimes.** I read the following non-Python files directly:
   - `pipeline/containers/*.def` and `rapids-singlecell.lock`
   - the stage→container map of `pipeline/slurm/*.sh`, plus `_load_env.sh` and
     `87_napari_metadata.sh`
   - `Dockerfile`, `fargate/fargate-task-process-slide.json` and `ec2/ami_setup.sh`
   - the `.github/workflows` files
6. **History.** `git log`/`git show` for why some copies exist, for example commit `9979ad7`.

## 3. How code reaches each runtime today

| Runtime | What runs there | How the code gets there | How dependencies get there |
|---|---|---|---|
| **Local** | everything, plus tests | the checkout | `uv sync`. It installs the root project and the workspace members it depends on. Today that is just `napari-cosmx-fork`. |
| **Hyak, inside Apptainer** | `pipeline/python/*.py`. 42 stages use `APPTAINER_RSC` (rapids-singlecell: Python 3.10, numpy 2.0.2, h5py 3.16, boto3, python-dotenv, **no duckdb**). 8 stages use `APPTAINER_INSITUCNV` (**Python 3.11**, numpy 2.2.6, h5py ≥3.11, no duckdb). | **Not baked into the image.** Each stage runs `apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" … python -u "${PIPELINE_DIR}/python/<x>.py"` (for example `pipeline/slurm/70_prep_insitutype.sh` L85-89). The script's directory is on `sys.path`, so sibling imports (`from anchor_profiles import …`) work. Of the checkout, only `pipeline/` is bound; most stages also bind the run's `${WORK}` directory (`70_prep_insitutype.sh` L87). | Frozen in the SIF: the rapids lock is copied in at build time, and the insitucnv deps are pinned in `%post`. The `insitutype` and `scpearsonpca` containers are R-only. |
| **Hyak host, no container** | `scripts/celltypes-to-napari-metadata.py` (stage `87_napari_metadata.sh`) and `pipeline/reference_builder/preprocess_h5ad_profiles.py` (stage `76_seaad_mtg_reference.sh`) | the checkout | `uv run --no-project` with `--with` lists: `duckdb pandas numpy h5py anndata` for stage 87, `anndata scipy pandas numpy` for stage 76. This does **not** install the root project or workspace members. |
| **Login node / laptop** | `pipeline/python/build_manifest.py` and `migrate_s3_to_kopah.py` (`uv run python …`, per `pipeline/RETINA_TYPING.md`); `ec2/*.py`; the S3 figure scripts | the checkout | `uv sync` |
| **Fargate** | `uv run python /app/scripts/process-slide.py` (`fargate/fargate-task-process-slide.json`). It shells out to `scripts/generate-slide-metadata.py` and to the fork's CLIs. | `Dockerfile` `headless`: `COPY pyproject.toml uv.lock` plus `COPY napari-cosmx-fork/`, then `uv sync --frozen`, **then** `COPY scripts/ /app/scripts/` | `uv sync --frozen` in the image. The `gui` stage uses `uv sync --frozen --no-install-project`, then `uv pip install --system -e ".[gui]"`. |
| **EC2 viewer** | `napari-cosmx-fork`, plus `ec2/open-napari-slides.sh` running `uv run python` | `git clone` in `ec2/ami_setup.sh` L187 | `uv sync --python 3.10 --extra gui` (L193) |

Code is already shared across files without packaging, by three mechanisms:
- **`sys.path.insert` beside the script.** 8 scripts import `scripts/napari_colors.py` this way.
- **A cross-tree `sys.path` import.** `pipeline/python/plot_celltype_umap.py:category_colors`
  L181-206 inserts `<repo>/scripts` and imports `napari_colors`. Inside the container this works only
  if the checkout is visible through Apptainer's default binds. The function already falls back to
  tab20 with a warning, because duckdb is absent from the rapids SIF anyway.
- **`importlib` loading of one hyphenated script by another:**
  - `scripts/anchor-donor-region-abundance.py` L26-27 loads `anchor-slide-abundance.py` to get its
    `is_denovo`.
  - `scripts/validate-napari-anchor-metadata.py:_load_writer` L58-65 loads
    `add-annotations-to-napari-metadata.py` for its colour hash and FOV loader.

## 4. Duplicates found

Each group lists every location, what the code does, whether the copies are identical or drifted,
and how often each is used. "Calls" means call sites inside the defining file. "Importers" means
other files that import it.

### 4.1 S3 / Kopah access and `.env` loading

**D1. List the immediate sub-prefixes under an S3 prefix.** 7 copies.
All seven call `list_objects_v2(Bucket, Prefix=prefix.rstrip("/") + "/", Delimiter="/")` and read
`CommonPrefixes`.

| Location | Paginates? | Returns | Client | Calls |
|---|---|---|---|---|
| `scripts/cell-type-histograms.py:list_slides` L65-76 | yes (paginator) | last path segment | argument | 1 |
| `scripts/cell-type-sankey.py:list_slides` L38-45 | **no** | last segment | argument | 2 |
| `scripts/generate-slide-metadata.py:s3_ls_prefixes` L128-136 | **no** | last segment | argument | 2 |
| `scripts/process-slide.py:s3_ls_prefixes` L234-242 | **no** | last segment | module global `_get_s3()` | 4 |
| `scripts/process-slides.py:s3_ls` L130-138 | **no** | last segment | module global `_get_s3()` | 3 |
| `scripts/diagnose-cell-typing.py:list_dirs` L49-51 | **no** | last segment | argument | 2 |
| `pipeline/python/build_manifest.py:_list_subprefixes` L64-72 | yes | **full prefix with trailing `/`** | argument | 3 |

The non-paginated copies are otherwise identical to each other. The drift:
- Five copies stop after the first 1,000 `CommonPrefixes`, because one `list_objects_v2` call
  returns at most 1,000 entries. The other two paginate.
- `build_manifest` returns full prefixes, not the last segment.
- Two copies use a hidden module-level client.

**D2. Default S3 client construction.**

The cached client, `_get_s3`, appears in two places and the copies are **identical**:
- `scripts/process-slide.py:_get_s3` L202-206: 4 calls.
- `scripts/process-slides.py:_get_s3` L123-127: 3 calls. `scripts/tests/test_process_slides.py`
  replaces it at L108 and L183.

There are 8 bare `boto3.client("s3")` calls in total, the two above (inside `_get_s3`) included.
The other six are in `main()`:
- `atomx-leiden-typing-crosstab.py` L173
- `cell-type-histograms.py` L170
- `cell-type-sankey.py` L202
- `compare-cell-typing.py` L189
- `diagnose-cell-typing.py` L145
- `generate-slide-metadata.py` L588

There is also one ECS client, in `process-slides.py:_get_ecs` L285-289.

The credentialled factories exist only in `pipeline/python/_clients.py`:
- `make_source_client` L21-39: used by `build_manifest.py` and `migrate_s3_to_kopah.py`.
- `make_kopah_client` L42-58: used by `migrate_s3_to_kopah.py`. It carries the `when_required`
  checksum settings that Ceph RGW needs.

Related code that is not a duplicate: `scripts/process-slide.py:_duckdb_create_s3_secret` L248-281
turns boto3's resolved credentials into a DuckDB secret. Its shell twin is `util/duckdb-s3-secret.sh`.

**D3. Single-object helpers.** Near-duplicates.

| Location | What it does | Drift |
|---|---|---|
| `scripts/generate-slide-metadata.py:s3_file_exists` L139-145 | `head_object` → bool | Treats **every** `ClientError` as "absent", including 403 and throttling. |
| `pipeline/python/migrate_s3_to_kopah.py:head_size` L73-81 | `head_object` → size, or None | Treats only 404/NoSuchKey/NotFound as absent and re-raises the rest. |
| `scripts/generate-slide-metadata.py:s3_download` L148-154 | `download_file` → bool | Swallows every `ClientError`. |
| `scripts/diagnose-cell-typing.py:s3_get` L45-46 | `get_object(...)["Body"].read()` | none |
| `scripts/cell-type-histograms.py:load_metadata` L79-117 and `scripts/cell-type-sankey.py:load_metadata` L48-54 | inline `get_object` → `.decode("utf-8")` → `csv.DictReader` over `<prefix>/<slide>/_metadata.csv` | Same fetch. Histograms also reads `<col>_color` and has a missing-column error. |
| `scripts/process-slides.py:parse_s3_uri` L111-117 | `s3://bucket/prefix` → `(bucket, prefix)` | Only copy. Listed because the other S3 scripts take bucket and prefix as separate flags. |

Calls: `s3_file_exists` 2, `head_size` 2, `s3_download` 4, `s3_get` 2, `parse_s3_uri` 1.

**D4. Required environment variable, and `.env` loading.** Drifted.

Required-variable helpers. All print to stderr and `sys.exit(1)` when the variable is missing or
empty:
- `ec2/_common.py:env` L17-23. The message says "Check ec2/.env". Importers: `ec2/start_ec2.py`,
  `ec2/create_ami.py`.
- `scripts/process-slides.py:env` L59-65. Identical apart from the message, which says
  "Check fargate/.env". 9 calls.
- `pipeline/python/migrate_s3_to_kopah.py:_env` L65-70. The message names no file. 5 calls.

`.env` loading is `load_dotenv(ENV_PATH)` with a per-file `ENV_PATH`:
- `ec2/start_ec2.py` L200 and `ec2/create_ami.py` L144 load `ec2/.env`.
- `scripts/process-slides.py` L601 loads `fargate/.env`.
- `pipeline/python/build_manifest.py` L152-153 and `pipeline/python/migrate_s3_to_kopah.py`
  L161-162 load `pipeline/.env`, and only if the file exists.

**Drift from the Bash loader.** All five calls use python-dotenv's default `override=False`, so a
variable already in the shell wins over `.env`. `pipeline/slurm/_load_env.sh` deliberately does the
opposite for `PROTECTED_PATTERN='^(KOPAH_|AWS_|SOURCE_S3_|APPTAINER_|SLURM_)'` (L47). Its header
explains why: an ambient `KOPAH_PREFIX` from `.bashrc` redirected a worktree's jobs. As a result,
`migrate_s3_to_kopah.py` reads `KOPAH_BUCKET`, `KOPAH_ENDPOINT_URL` and the `KOPAH_*` keys (L185-191)
from the ambient shell first. A shared `load_env` must not quietly pick one rule. See section 9.

**D5. Walking the AtoMx export layout** (`<batch>/DecodedFiles/<slide>/<scan>/`). Two copies, with
**semantic drift**:
- `pipeline/python/build_manifest.py:discover_slides` L85-148:
  - Takes the **first** scan dir and warns if there are more.
  - Requires a RunSummary file and parses it.
  - Supports an `export_batches` filter.
  - Does not accept a single-run prefix.
- `scripts/process-slides.py:discover_slides` L141-182:
  - Yields **every** scan dir.
  - Handles a prefix that is itself one run (`"DecodedFiles" in children`).
  - Skips `Logs`.

`scripts/compare-cell-typing.py:discover_slides` L61-80 shares the name but does something different
(finds `_metadata.csv` keys), so it is not part of this group.

### 4.2 Napari metadata and colour handling

**D6. The label colour hash.** The `deterministic_color` part is already known. Verified:
- `scripts/napari_colors.py:deterministic_color` L81-83 is the shared rule:
  `legible_color(hash_color(value))`. `hash_color` L69-78 is DuckDB `printf('#%06X',
  abs(hash($1)) % 16777216)`.
  - Importers (`find_referencing_symbols`, 7):
    - `add-annotations-to-napari-metadata.py`
    - `add-seaad-marker-columns-to-napari-metadata.py`
    - `celltypes-to-napari-metadata.py`
    - `generate-slide-metadata.py`
    - `napari-label-colors.py`
    - `rename-napari-label.py`
    - `validate-napari-label-columns.py`
  - Plus `recolor-napari-metadata.py`, which imports `legible_color` and `contrast_against_black`.
  - Plus `pipeline/python/plot_celltype_umap.py:category_colors` L181-206, a dynamic import that
    falls back when it fails.
  - Plus `validate-napari-anchor-metadata.py:main` L203-263, through the loaded writer module.
- `scripts/cell-type-sankey.py:deterministic_color` L26-32. **Identical to
  `napari_colors.hash_color`**: the same SQL, without the legibility step. 1 call.
- `scripts/cell-type-histograms.py:deterministic_color` L49-52 and
  `scripts/compare-cell-typing.py:deterministic_color` L49-52. **Identical to each other**
  (`"#" + md5(value)[:6]`), but a **different hash** from the Napari rule. They are used only when
  the metadata row has no `<col>_color` or `hex_color`. Calls: 1 and 2.

As the brief says, these figure scripts intentionally use a plain hash without the legibility step.
Note that two of the three use md5, not DuckDB. Reusing `hash_color` there would change the
fallback colours of those figures.

**D7. Napari `_metadata.csv` conventions.** Repeated constants and helpers. All values are identical
unless noted.

Constants:
- `COLOR_SUFFIX = "_color"` (8 definitions): `add-annotations…` L53, `add-seaad…` L57,
  `celltypes-to-napari…` L64, `recolor…` L28, `rename…` L26, `select…` L37,
  `validate-napari-anchor…` L51, `validate-napari-label-columns` L35. The same value also appears as
  `COLOR_COLUMN_SUFFIX` in `scripts/cell-type-histograms.py` L41 and
  `napari-cosmx-fork/src/napari_cosmx/_colors.py` L13.
- `METADATA_SUFFIX = "_metadata.csv"` (6): `add-annotations…` L59, `add-seaad…` L58,
  `recolor…` L30, `rename…` L27, `select…` L38, `validate-napari-anchor…` L50.
  `scripts/atomx-leiden-typing-crosstab.py` L46 reuses the **name** for `"_metadata_file.csv.gz"`,
  which is a different file.
- `CELL_ID_COLUMN = "cell_ID"` (7): `add-annotations…` L52, `add-seaad…` L56,
  `celltypes-to-napari…` L63, `generate-slide-metadata` L81, `select…` L36,
  `validate-napari-anchor…` L52, `validate-napari-label-columns` L34.
- The legacy `"hex_color"` column (2): `generate-slide-metadata` L85 (`LEGACY_COLOR_COLUMN`) and
  `recolor…` L29 (`GENERIC_COLOR_COLUMN`). It is also inline in `cell-type-histograms.py` L40 and in
  the fork's `categorical_color_map`.

The colour map for a label column is the one-liner
`{v: deterministic_color(v) for v in sorted(set(col)) if v}`, which appears 3 times:
- `add-annotations-to-napari-metadata.py:annotate_slide` L109-133
- `add-seaad-marker-columns-to-napari-metadata.py:add_columns` L118-129
- `celltypes-to-napari-metadata.py:napari_frame` L143-155

A variant without the sort or blank filter is in `generate-slide-metadata.py:write_output` L357-391.

Pairing colour and label columns:
- `recolor-napari-metadata.py:color_columns` L33-34 and `label_column_for` L37-42
- `select-napari-metadata-columns.py:color_column` L41-42
- `cell-type-histograms.py:annotation_columns` L60-62
- the fork's `_colors.py:colorable_columns`/`categorical_color_map`

The colour precedence `<col>_color` → `hex_color` → generated is the same in
`cell-type-histograms.py:load_metadata`, `compare-cell-typing.py:Comparison` L83-118 and the fork's
`categorical_color_map`.

**Drift in how Napari metadata is read back.** Two merge paths read existing `_metadata.csv` with
pandas' default NA parsing:
- `add-annotations-to-napari-metadata.py` L164 (`read_csv(path, dtype=str)`)
- `celltypes-to-napari-metadata.py` L179

Every other reader passes `keep_default_na=False`: `add-seaad…` L145, `recolor…` L77, `rename…` L63,
`select…` L82, `validate-napari-anchor…` L234/L242, `validate-napari-label-columns` L115-116.

So a label written as `NA`, `None`, `null` or `N/A` in an existing column survives a recolour or
rename, but becomes blank when either merge script rewrites the file. A shared reader would have to
choose one policy. That is a behaviour change and needs a ruling (section 9).

**D8. Cell-ID and Napari-ID formats.** Repeated regexes and builders.

The pipeline cell ID is `<slide>_F<fov>_C<cell>`:
- It is built in `pipeline/python/flatfiles_to_anndata.py:main` (L131-245) at L181, and the FOV key
  `<slide>_F<fov>` at L183.
- It is parsed by:
  - `fov_annotations.py` `CELL_ID_RE` L33 and `diagnose_program_by_section.py` `CELL_ID_RE` L110,
    which are identical.
  - `extract_anchor_leiden.py` `CELL_ID_RE` L36, which has **no `fov` group**.
  - `scripts/celltypes-to-napari-metadata.py` `INDEX_RE` L57, where the cell group is **`.+`** rather
    than `\d+`.
- It is rebuilt in `scripts/validate-napari-label-columns.py:pipeline_index` L40-43 and
  `scripts/validate-napari-anchor-metadata.py:validate_slide` L119-200.
- It is split on `"_F"` in `prep_insitucnv_input.py:main` L146-231.
- `denovo_origin_spatial.py:main` L299-391 builds the FOV key again.

The Napari ID is `c_<slide>_<fov>_<cell>`:
- `add-annotations-to-napari-metadata.py` `NAPARI_ID_RE` L55 and `validate-napari-label-columns.py`
  L36 are identical.
- `validate-napari-anchor-metadata.py` L53 has **no `slide` group**.

**D9. The de novo label rule.** 9 sites, **4 different meanings**:
- `^[a-z]{1,2}$` (identical, 5):
  - `pipeline/python/anchor_profiles.py` `DENOVO_LABEL_RE` L24 and `is_denovo` L32-33. Importers:
    `compare_forced_call_sources.py`, `crosstab_denovo_vs_supervised.py`,
    `marker_overlap_vs_reference.py`.
  - `inspect_denovo_profiles.py` `DENOVO_RE` L39
  - `profile_marker_inputs.py` L38
  - `scripts/celltypes-to-napari-metadata.py` L59
  - `scripts/validate-napari-anchor-metadata.py` L54
- `pipeline/python/denovo_under_fixed_profiles.py:is_denovo` L63-64: `len <= 2 and isalpha() and
  islower()`. This also accepts non-ASCII lowercase letters.
- `pipeline/python/stage4_compare_figures.py:is_denovo` L273-274: `len == 1 and islower()`. This
  **excludes the two-letter overflow labels** (`aa`, `ab` and so on, which appear at K>26).
- `scripts/anchor-slide-abundance.py:is_denovo` L26-27: `isalpha() and islower()` at **any length**.
  Its only caller is `anchor-donor-region-abundance.py` (via `sibling.is_denovo`).
- Inline: `pipeline/python/denovo_origin.py` L84 uses `len(str(t)) <= 2`, but only to list labels
  in an error message.

Unifying these is a scientific-behaviour change, so it is out of bounds without a ruling.

### 4.3 AnnData / h5 I/O

**D10. Decode h5py string datasets.** 10 local `_decode` copies, in 4 variants, plus 2 near-copies.

| Variant | Locations | Behaviour |
|---|---|---|
| A | `pipeline/python/diagnose_denovo_components.py:_decode` L147-152 | Takes a dataset. Decodes utf-8 if `kind == "S"` or the first element is `bytes`, then `.ravel()`. |
| B (5 identical) | `diagnose_typing_concordance.py:_decode` L95-100, `export_cell_labels.py:_decode` L41-45, `write_celltypes.py:_decode` L93-98, `scripts/celltypes-to-napari-metadata.py:_decode` L118-122, `scripts/validate-napari-anchor-metadata.py:_decode` L92-96 | Takes a dataset. If `kind in ("S","O")`, decodes `bytes`, else applies `str()`. No ravel. Returns an ndarray. |
| C (3 identical) | `inspect_denovo_profiles.py:_decode` L52-53, `profile_marker_inputs.py:_decode` L55-56, `top_markers_from_profiles.py:_decode` L37-38 | Takes an array. Returns a **list**, decoding `bytes`/`bytearray`. |
| D | `qc_unique_genes_diagnostic.py:_decode` L82-83 | Same as C but returns an ndarray. |
| near | `anchor_profiles.py:decode` L27-29 | Returns a list. Decodes `bytes` only, not `bytearray`. Already shared: imported by `denovo_vs_native_pseudobulk.py` and `matched_null.py`. |
| near | `concat_typing_results.py:_read_strings` L52-58 | Variant B, but returns `dtype=object`. |

Each local copy has 1 to 3 call sites. Two readers skip decoding and call `.astype(str)` on the raw
dataset instead:
- `plot_anchor_cohort_umap.py:read_anchor_labels` L66-69
- `scripts/anchor-slide-abundance.py:load_labels` L30-35

I checked this against h5py 3.15 with numpy: `.astype(str)` decodes an object array of `bytes`
correctly, so that is cosmetic drift, not a bug.

**D11. Write h5py string datasets.** `_write_strings` has 5 copies, **identical in behaviour**:
- `concat_qc_anndata.py` L245-249: 4 calls.
- `prep_insitutype_anchor.py` L118-122, `prep_insitutype_inputs.py` L53-58 and
  `split_insitutype_inputs.py` L61-65: 2 calls each.
- `concat_typing_results.py` L61-63: the same without the comment. 2 calls.

All write `create_dataset(name, data=np.asarray(values, dtype=object), dtype=h5py.string_dtype())`.

**D12. Read the InSituType result `.h5`** (`/cell_id`, `/cell_type`, optional `/prob`). 11 sites:

| Location | Returns | `prob` | Notes |
|---|---|---|---|
| `pipeline/python/anchor_profiles.py:read_cell_calls` L74-86 | DataFrame with columns `cell_id`, `cell_type` | optional | Exits if a key is missing. **11 importers.** |
| `diagnose_denovo_components.py:load_typing` L155-169 | DataFrame indexed `cell` | optional, as `posterior` | |
| `export_cell_labels.py:read_run` L48-53 | DataFrame indexed `cell_id` | **required** | |
| `qc_unique_genes_diagnostic.py:load_cell_type` L86-94 | Series | – | Also accepts CSV. |
| `plot_anchor_cohort_umap.py:read_anchor_labels` L66-69 | Series | – | `.astype(str)` |
| `diagnose_typing_concordance.py:main` L168-309 (inline at L173-177) | DataFrame indexed `cell` | – | |
| `write_celltypes.py:main` L101-149 (inline at L105-107) | arrays | – | |
| `concat_typing_results.py:main` L66-137 (inline at L79-85) | arrays | – | uses `_read_strings` |
| `scripts/celltypes-to-napari-metadata.py:load_typing` L125-140 | DataFrame, plus a parsed cell ID | **required** | |
| `scripts/validate-napari-anchor-metadata.py:load_typing` L99-101 | Series | – | |
| `scripts/anchor-slide-abundance.py:load_labels` L30-35 | DataFrame merged with slides | – | `.astype(str)` |

The writers of this format are `pipeline/R/insitutype_typing.R` and
`scripts/labels-csv-to-typing-h5.py`. `scripts/tests/test_labels_csv_to_typing_h5.py` already checks
that file against `anchor_profiles.read_cell_calls` and against the real Napari consumer.

**D13. Read `/profiles` with its gene and type vectors, whichever orientation is stored.** 4 copies,
drifted:
- `pipeline/python/anchor_profiles.py:read_profiles` L43-71: importers
  `denovo_vs_reference_cosine.py` and `prep_insitutree_profiles.py`.
- `pipeline/python/top_markers_from_profiles.py:read_profiles` L41-52: importer
  `marker_overlap_vs_reference.py`. So there are already **two in-tree "shared" versions**.
- `pipeline/python/inspect_denovo_profiles.py:read_profiles` L56-73
- `pipeline/python/profile_marker_inputs.py:read_profiles` L59-75

The drift:
- **Orientation when genes = types.** `anchor_profiles` checks `(genes, types)` first. The other
  three check the transpose first, so on a square matrix they would transpose where
  `anchor_profiles` would not.
- **Float cast.** Only the last three call `.astype(float)`.
- **Errors.** `top_markers` raises `ValueError`. The others exit.
- **Extra return value.** The last two also return per-type cell counts.

**D14. Read the stage-4a CSC counts `.h5`.** Near-duplicates:
- `pipeline/python/denovo_vs_native_pseudobulk.py:read_counts` L164-179 checks the keys and returns
  `(mat, genes, cell_id)`.
- `pipeline/python/matched_null.py:load_counts` L57-73 does not check keys, and also returns
  per-cell totals.

The matrix construction is otherwise identical.

**D15. Pseudobulk maths.** `pipeline/python/diagnose_denovo_components.py` L85-109 has its own
`log_normalize`, `onehot` and `group_means`. `pipeline/python/pseudobulk_core.py` L26-56 has the
shared versions (importers: `marker_pseudobulk.py`, `denovo_vs_native_pseudobulk.py`,
`denovo_misfit_diagnostics.py`, plus `DEFAULT_SCALE_FACTOR` in three more).

Why the copy exists: commit `9979ad7` defined them locally because, on that branch, the import
target existed only as an uncommitted edit. That reason no longer applies here.

The drift:
- `pseudobulk_core.log_normalize` accepts an external `totals` and has a default scale factor.
- `onehot` uses `np.unique` in one copy and `pd.Categorical` in the other. Both sort, so string
  labels come out in the same order. The `pseudobulk_core` docstring says "first-seen order", which
  is inaccurate.
- The two handle empty groups and cells differently in form but give the same result.

**D16. Read a reference-types list file** (one type per line, `#` comments). 4 copies, all in the
insitucnv container:
- `prep_insitucnv_input.py:read_reference_types` L94-100 and `run_insitucnv.py` L86-92 are
  identical.
- `compare_insitucnv_groups.py` L93-95 is a comprehension with the same result.
- `build_insitucnv_reference.py` L68-70 returns a **`set`**, which loses the order.

Each has 1 call.

**D17. Read the FOV annotation sheet and the slide-name crosswalk.**
- `pipeline/python/fov_annotations.py:load_fov_annotations` L36-75: importers
  `program_gap_by_group.py`, `denovo_vs_native_by_group.py` via `annotate_cells`, and the tests.
- `scripts/add-annotations-to-napari-metadata.py:load_fov_table` L83-106: 1 call, and it is also
  loaded by `validate-napari-anchor-metadata.py`.

Both read with `utf-8-sig`, join `Slide` to `Canonical_slide_name`, drop unmapped slides with a
warning, and refuse duplicate (slide, FOV) rows. The `CROSSWALK_*` constants are duplicated exactly
(L30-31 and L56-57).

The drift:
- **Case and Block types.** The pipeline reads them as `str`, and its comment explains why (the
  nerve FOVs have Case `"Nerve"`). The script does not, so numeric Cases with any blank are read as
  floats.
- **Index.** The pipeline indexes by `"<folder>:F<fov>"`. The script uses a (folder, FOV)
  MultiIndex.

`pipeline/python/qc_by_region.py:load_regions` L69-81 reads a different sheet and is not part of
this group. That sheet is D20.

**D20. Read the SME per-FOV sheet** (`slide_id, fov, region, mixed_adjacent, exclude`). 3 readers,
all pipeline-only (rapids container):
- `pipeline/python/fov_exclusions.py:excluded_fov_keys` L30-38. It defines the column constants
  `FOV_SLIDE_COL`, `FOV_FOV_COL` and `FOV_EXCLUDE_COL` (L26), and its importers are
  `prep_insitutype_inputs.py`, `diagnose_denovo_components.py` and `atlas_duplicates_by_region.py`.
- `pipeline/python/qc_by_region.py:load_regions` L69-81. It reuses those constants.
- `pipeline/python/flatfiles_to_anndata.py:apply_fov_annotations` L77-128.

The drift is in `flatfiles_to_anndata`:
- It uses literal column names rather than the shared constants.
- It filters to one slide.
- It does not `.str.strip()` slide IDs.
- It fills unannotated FOVs from the exported Region.

The rest is the same sheet and the same validation.

### 4.4 Groups already listed in the brief, cross-referenced

- `deterministic_color`: see D6.
- `list_slides` and `s3_ls_prefixes`: see D1.
- `_get_s3` and bare `boto3.client("s3")`: see D2.
- `_clients.py`: D2 and D4.

### 4.5 Small helpers that are duplicated but not worth a package

**D18. `log`.**
- `ec2/_common.py:log` L26-28 adds a UTC `HH:MM:SS` prefix.
- `scripts/process-slide.py:log` L195-196 prints with `flush=True`.

They behave differently and are two lines each. Leave them.

**D19. Natural sort.**
- `plot_umap_panels.py:natural_order` L40-46 is all-integers-or-lexical.
- `plot_crosstab_sankey.py:natural_key` L45-48 splits on digit chunks.

They are deliberately different (donor IDs versus Leiden clusters), and each has its own test.
Leave them.

## 5. Patterns surveyed and not proposed

- **Same name, unrelated code.** `parse_args` (57 files), `summarize`, `verdict`, `build_table`,
  `label_table`, `select_columns`, `load_obs`, `print_summary`, `plot_panels` and `load_metadata` in
  `cell-type-histograms` (beyond its S3 fetch). The bodies hash differently and do different things.
- **`cosine_matrix`.**
  - `denovo_vs_reference_cosine.py` L66-72: two matrices, no log, epsilon floor.
  - `reference_collinearity.py` L85-93: one matrix, `log1p`, exits on zero columns.
  Different calculations, so not a duplicate.
- **CLI patterns.** There are about 110 `ArgumentParser`s, one per entry point, and each parser's
  flags are specific to its script. Repeated flags are few: `--fov-annotations` appears in 5 files.
  Four are already backed by the shared `fov_exclusions` module, and the fifth
  (`flatfiles_to_anndata`) is D20. A shared CLI layer would
  add coupling for little gain. One habit is worth copying: `reference_collinearity.py` and
  `atlas_duplicates_by_region.py` take `main(argv=None)`, which makes in-process tests easy.
- **Logging.** No file uses the `logging` module. Reporting is `print(..., file=sys.stderr)` (65
  calls in 35 files) and `sys.exit(f"ERROR ...")` (190 calls in 55 files). That is consistent
  already, and Slurm, Fargate and CloudWatch all capture stdout and stderr. Not proposed.
- **AnnData I/O.** `read_h5ad` appears in 49 non-test files, 29 of them with `backed=`. Each call is
  a direct one-liner with a per-script set of required `obs` columns. The anndata API already is the
  shared module, so nothing is proposed beyond D12-D14, which cover the non-AnnData `.h5` formats.
- **Plotting helpers.** `matplotlib.use("Agg")` is in 27 files and `.savefig` has 63 calls in 30
  files, each with a figure-specific layout. The only real shared helper is
  `plot_qc.umap_view_limits`, and it is already imported by 4 modules as a sibling. Not proposed.
- **The fork's AnnData builder.** `napari-cosmx-fork/.../utils/create_anndata.py:main` versus
  `pipeline/python/flatfiles_to_anndata.py`: different inputs (MatrixMarket versus flat files),
  different outputs. Not duplicates.

## 6. Proposed package layout

All three packages go under `packages/<name>/` with a `src/<import_name>/` layout and a hatchling
build backend, matching `napari-cosmx-fork`. Root `pyproject.toml` changes:

```toml
[project]
dependencies = [ ..., "cosmx-core", "cosmx-s3", "cosmx-h5" ]

[tool.uv.sources]
napari-cosmx-fork = { workspace = true }
cosmx-core = { workspace = true }
cosmx-s3 = { workspace = true }
cosmx-h5 = { workspace = true }

[tool.uv.workspace]
members = ["napari-cosmx-fork", "packages/*"]
```

Plain `uv sync` installs a workspace member only when the root depends on it, so listing each
package in `[project].dependencies` is what makes `uv sync` install them. Without that you would
need `--all-packages`.

| Package | Import | Contents (from groups) | Runtime deps | Consumers |
|---|---|---|---|---|
| `packages/cosmx-core` | `cosmx_core` | `colors`: today's `napari_colors.py` verbatim (D6), keeping the lazy duckdb import in `hash_color`. `napari_meta`: the D7 constants, `color_column()`, `label_column_for()`, `color_map(values)`, and later a `read_metadata()`/`write_metadata()` pair once the NA policy is decided. `ids`: the D8 regexes and builders for the pipeline cell ID and the Napari ID. `labels`: the `^[a-z]{1,2}$` de novo rule (D9), only for callers that already use it. Later, `fov_annotations`: the shared loader core of D17. | pandas; duckdb as an optional extra (`cosmx-core[hash]`) | 9 Napari scripts plus `generate-slide-metadata`, `cell-type-sankey` and `plot_celltype_umap`. Later, the pipeline modules of D8, D9 and D17. |
| `packages/cosmx-s3` | `cosmx_s3` | `clients`: `make_source_client`, `make_kopah_client` (moved from `_clients.py`) and a cached `default_client()` (D2). `listing`: a paginated `list_subprefixes(s3, bucket, prefix, full=False)` (D1). `objects`: `exists()` with the `head_size` 404-only rule, `head_size()`, `download()`, `read_bytes()`, `parse_s3_uri()` (D3). `env`: `require_env(name, hint)` and `load_env(path, protect=...)` (D4). Later, `atomx`: the export walk (D5). | boto3, botocore, python-dotenv | S3 figure scripts, `generate-slide-metadata`, `process-slide(s)`, `diagnose-cell-typing`, `atomx-leiden-typing-crosstab`, `build_manifest.py`, `migrate_s3_to_kopah.py`, `ec2/*.py`. **Not** needed inside containers. |
| `packages/cosmx-h5` | `cosmx_h5` | `strings`: `decode()` and `write_strings()` (D10, D11). `typing`: `read_calls(path, prob="optional"\|"required")`, documenting the format contract shared with `insitutype_typing.R` and `labels-csv-to-typing-h5.py` (D12). `profiles`: `read_profiles()` (D13). `counts`: `read_csc_counts()` (D14). | h5py, numpy, pandas, scipy (unpinned) | `pipeline/python` (rapids and insitucnv containers), `celltypes-to-napari-metadata`, `validate-napari-anchor-metadata`, `labels-csv-to-typing-h5`, `anchor-slide-abundance` |

Not packaged, but tidied inside `pipeline/python/` as sibling modules (they work in containers
today):
- D15: `diagnose_denovo_components` imports from `pseudobulk_core`.
- D16: `read_reference_types` moves to one insitucnv sibling, for example
  `insitucnv_common.py`. Note that `insitucnv_hybrid_continuum.py`, `insitucnv_edge_vs_bulk.py`,
  `insitucnv_lowsignal_diagnostics.py` and `compare_rescue.py` already import from
  `compare_insitucnv_groups.py`.
- D20: `flatfiles_to_anndata.apply_fov_annotations` takes the column constants (and possibly the
  read) from `fov_exclusions`.

The `napari-cosmx-fork` stays as it is:
- Its `_colors.py` is about viewer colour-by menus, and its fallback is napari's `label_colormap`,
  not the hash.
- Making the fork depend on `cosmx-core` would add a dependency to a separately licensed package
  (Bruker non-commercial) for the sake of one constant.

**How the hyphenated scripts import a package.** The script files keep their hyphenated names and
replace `sys.path.insert(...)` / `importlib` loading with a plain `from cosmx_core.colors import
deterministic_color`. That works wherever the interpreter has the package installed: the `uv sync`
environment, the Fargate image and the EC2 AMI.

The tests keep loading the scripts with `importlib.util.spec_from_file_location`, and the tests that
run them via `subprocess.run([sys.executable, ...])` use the venv interpreter, which has the
packages.

During the transition, `scripts/napari_colors.py` stays as a one-line re-export shim
(`from cosmx_core.colors import *`). That keeps three things working unchanged:
- the cross-tree import in `plot_celltype_umap.py`, which may run where the package isn't installed
- `scripts/tests/test_napari_colors.py`
- `scripts/tests/test_rename_napari_label.py`, which loads `napari_colors.py` by path

**`requires-python`.** uv locks a workspace for the **intersection** of all members'
`requires-python`. Three consequences:
- Members that declare `>=3.10` narrow the lock from today's `>=3.8,<3.11` to `>=3.10,<3.11`. That
  matches what actually runs (`.python-version`, the Docker base, the rapids SIF). It would also make
  the `python_version >= '3.10'` marker that Task 12 adds to `testcontainers-floci` redundant.
- Declaring `>=3.8` instead means writing 3.8-compatible code (`from __future__ import annotations`).
  Much of `pipeline/python` would already fail that, because it uses `list[str] | None` at runtime.
- Either way, members must **not** copy the root's `<3.11` upper bound, because the insitucnv
  container runs Python 3.11.

The choice is the user's (section 9).

## 7. Runtime constraints per package

| Package | Local (`uv sync`) | Fargate (`Dockerfile`) | EC2 AMI | Hyak host (`uv run --no-project`) | Hyak containers (rapids / insitucnv) |
|---|---|---|---|---|---|
| `cosmx-core` | automatic, as a root dependency | Add `COPY packages/ ./packages/` **before** `uv sync --frozen` in the `base` stage (after L20-21): `uv sync` fails if a member is missing. The `gui` stage's `uv pip install -e ".[gui]"` should resolve the workspace sources from the same copy, because `uv pip` honours `tool.uv.sources` unless given `--no-sources`. That is unverified here: CI's docker build and smoke test (since `6f43f6f`) is where to confirm it. | automatic: `git clone` plus `uv sync` | stage 87: add `--with "${REPO_DIR}/packages/cosmx-core"` to `UV_DEPS`, or switch to `uv run --project`. Until then, the shim keeps the old import working. | **Importable but not fully usable.** Neither SIF has duckdb, so `hash_color` cannot run there. `plot_celltype_umap` already falls back to tab20, or uses `--color-table` (commit `779bdd6`). Making the hash work in containers needs duckdb in the lock or a container rebuild. The pure-Python parts (`ids`, `labels`, `napari_meta`) work once the container-delivery step lands. |
| `cosmx-s3` | automatic | same `COPY packages/` | automatic (only `ec2/*.py` need it, and they run on the operator's machine) | not needed | **Not shipped.** Containers never call S3: stages stage data with `s5cmd` on the host before `apptainer exec`. |
| `cosmx-h5` | automatic | same `COPY packages/` (only if a Fargate script uses it; none does today) | automatic | stage 87 needs it once `celltypes-to-napari-metadata` uses it: add a `--with` as above | **Needs the container-delivery step.** Two constraints apply. First, the code must run under numpy 1.x (local, pinned `<2`) and numpy 2.x (rapids 2.0.2, insitucnv 2.2.6). Second, it must run on Python 3.10 and 3.11. |

**Container delivery (plan step 7).** Pick one mechanism and apply it to every stage that runs
Python.

- **Recommended: bind the packages and set `PYTHONPATH`.** Add a sourced helper, for example
  `pipeline/slurm/_apptainer_args.sh`, that emits `--bind "${REPO_DIR}/packages:${REPO_DIR}/packages"`
  and `--env "PYTHONPATH=${REPO_DIR}/packages/cosmx-h5/src:${REPO_DIR}/packages/cosmx-core/src"`.
  This keeps today's model: code comes from the checkout and the SIF is only the environment.
  - `insitucnv.def`'s `%environment` already **prepends** to an incoming `PYTHONPATH`
    (`export PYTHONPATH=/opt/InSituCNV-manuscript:${PYTHONPATH:-}`), and rapids does not touch it, so
    both are compatible.
  - The packages are not pip-installed, so their declared dependencies don't matter in the
    container. What matters is that every import is satisfied by the SIF. h5py, numpy, pandas and
    scipy are present in both. duckdb and boto3 are not, which is why `cosmx-s3` stays out and
    `hash_color` keeps its lazy import.
- **Rejected: bake the packages into the SIF** with `%files` plus `uv pip install --no-deps`. That
  freezes shared code at image build time, so `pipeline/python` (from the checkout) and
  `cosmx_h5` (from the image) could drift apart without anyone noticing. Every change would also
  need a rebuild of the multi-GB rapids image.
- **Fallback: keep pipeline-only helpers as `pipeline/python` siblings.** This is valid for D15 and
  D16 and needs no infrastructure. For D10-D14 it would leave the `scripts/` consumers with their own
  copies.

**What can't be shared because of the runtimes:**
- **The DuckDB colour hash inside the containers.** Neither SIF has duckdb, as noted above.
- **The `.env` rules.** The Bash and Python loaders treat protected names differently (D4). A shared
  Python `load_env` can copy `_load_env.sh`'s rule, but it can't share code with it.
- **The R side of the typing `.h5` contract** (`pipeline/R/insitutype_typing.R`). Python packages
  can't share code with R. The contract can only be documented and tested from both sides.
- **Anything needing the fork's GUI extras.** Nothing proposed here does.

## 8. Test coverage per candidate

"Covered (Floci)" means the planned S3 integration tests (Task 12) will exercise it directly.

| Group | Existing tests that exercise it | Needs characterization tests first |
|---|---|---|
| D1 listing | Covered (Floci): `generate-slide-metadata:s3_ls_prefixes`, `cell-type-sankey:list_slides`, `process-slides:s3_ls`. | `cell-type-histograms:list_slides` (its `_FakeS3` in `test_cell_type_histograms.py` only serves `get_object`), `process-slide:s3_ls_prefixes`, `diagnose-cell-typing:list_dirs`, `build_manifest:_list_subprefixes`. None has a test. |
| D2 clients | Covered (Floci): `_clients.make_kopah_client`, `make_source_client`, and `process-slides:_get_s3`. `test_process_slides.py` also replaces `_get_s3` with fakes. | `process-slide:_get_s3`. The six `main()` sites are covered only as far as their scripts are; see the D1/D3 rows. |
| D3 objects | Covered (Floci): `generate-slide-metadata:s3_file_exists`, `s3_download`, `read_gz_header`, and `cell-type-sankey:load_metadata`. `test_cell_type_histograms.py` covers `load_metadata` with a fake client. | `migrate_s3_to_kopah:head_size`, `diagnose-cell-typing:s3_get`, `process-slides:parse_s3_uri` |
| D4 env/.env | none | All five `load_dotenv` sites and the three `env` helpers. A test should pin the "ambient beats `.env`" behaviour before anyone changes it. |
| D5 AtoMx walk | none | both `discover_slides`, on a Floci bucket seeded with the export layout |
| D6 colours | `scripts/tests/test_napari_colors.py`, `test_rename_napari_label.py`, `test_napari_label_colors.py`, `test_validate_napari_label_columns.py`, `test_recolor_napari_metadata.py`, `pipeline/python/tests/test_plot_celltype_umap.py` (both import `napari_colors`), `test_cell_type_histograms.py` (md5 copy) | `cell-type-sankey:deterministic_color` gets a light check through Floci `load_metadata`. A one-line equality test against `hash_color` would settle it. `compare-cell-typing` has no test. |
| D7 Napari conventions | End-to-end subprocess tests: `test_add_annotations_to_napari_metadata.py`, `test_add_seaad_marker_columns_to_napari_metadata.py`, `test_celltypes_to_napari_metadata_{drop,splits}.py`, `test_select_napari_metadata_columns.py`, `test_recolor_…`, `test_rename_…`, `test_validate_napari_{anchor_metadata,label_columns}.py`, `test_generate_slide_metadata.py`. Because these run the scripts as black boxes, internals can move under them. | an `NA`/`None` label round-trip through `add-annotations` and the `celltypes-to-napari` merge, to pin the D7 NA drift |
| D8 IDs | `test_fov_annotations*.py` (`CELL_ID_RE`), `test_extract_anchor_leiden.py`, `test_diagnose_program_by_section.py`, the `test_validate_napari_*` files, `test_add_annotations_…` (malformed-ID case) | `flatfiles_to_anndata` ID building has no test. `prep_insitucnv_input`'s `"_F"` split has no test. |
| D9 de novo rule | `test_crosstab_denovo_vs_supervised.py` (`anchor_profiles.is_denovo`, 6 refs), `test_denovo_under_fixed_profiles.py` (its own copy) | `stage4_compare_figures`, `anchor-slide-abundance` (no tests). Pin the current per-caller meanings before touching anything. |
| D10 decode | Indirectly, through subprocess runs of the owning script: `test_diagnose_denovo_components.py`, `test_export_cell_labels.py`, `test_write_celltypes.py`, `test_top_markers_from_profiles.py`, `test_labels_csv_to_typing_h5.py` (runs `celltypes-to-napari-metadata`), `test_validate_napari_anchor_metadata.py`. `anchor_profiles.decode` is covered via `read_cell_calls`. | `diagnose_typing_concordance`, `inspect_denovo_profiles`, `profile_marker_inputs`, `qc_unique_genes_diagnostic`, `concat_typing_results` |
| D11 write strings | none (no tests for `concat_qc_anndata`, `concat_typing_results`, `prep_insitutype_anchor`, `prep_insitutype_inputs`, `split_insitutype_inputs`) | all five. A round-trip test of `write_strings` against `decode` is enough for the shared function. |
| D12 typing reader | `test_labels_csv_to_typing_h5.py` (`read_cell_calls` plus the Napari consumer), `test_marker_overlap_vs_reference.py`, `test_denovo_vs_reference_cosine.py`, `test_diagnose_denovo_components.py`, `test_export_cell_labels.py`, `test_write_celltypes.py`, `test_plot_anchor_cohort_umap.py`, `test_validate_napari_anchor_metadata.py` | `qc_unique_genes_diagnostic`, `diagnose_typing_concordance`, `concat_typing_results`, `anchor-slide-abundance` |
| D13 profiles | `test_top_markers_from_profiles.py`, `test_denovo_vs_reference_cosine.py` and `test_marker_overlap_vs_reference.py` (both versions in use) | `inspect_denovo_profiles`, `profile_marker_inputs`, plus a square-matrix orientation test that pins the D13 drift |
| D14 counts | `test_denovo_vs_native_*` and `test_negprobe_background_test.py`, `test_diagnose_program_by_section.py` (via `matched_null`) | none beyond a shared-function unit test |
| D15 pseudobulk | `test_pseudobulk_core.py`, `test_marker_pseudobulk_curated.py`, `test_diagnose_denovo_components.py` | none |
| D16 reference types | none | all four (insitucnv) |
| D17 FOV annotations | `test_fov_annotations.py`, `test_fov_annotations_sme_rulings.py`, `test_fov_annotations_numeric_region.py`, `test_add_annotations_to_napari_metadata.py` (11 subprocess tests) | a numeric-Case-with-blank case through `add-annotations`, to pin the dtype drift |
| D20 SME FOV sheet | `test_fov_exclusions.py`, `test_qc_by_region.py` | `flatfiles_to_anndata:apply_fov_annotations` has no test |

## 9. Decisions needed from the user before extraction

1. **The de novo rule (D9).** Keep the four meanings (recommended: extract only the identical
   `^[a-z]{1,2}$` copies), or rule on one meaning. `stage4_compare_figures` currently drops `aa`, and
   `anchor-slide-abundance` accepts any lowercase word.
2. **NA policy for Napari metadata reads (D7).** Should a literal `NA` label survive a merge? Today
   it does in 6 scripts and does not in 2.
3. **`.env` precedence in Python (D4).** Keep python-dotenv's "ambient wins", or adopt
   `_load_env.sh`'s protected-prefix rule. The latter is a behaviour change for
   `migrate_s3_to_kopah.py` and `build_manifest.py`.
4. **Fallback colours in the figure scripts (D6).** Keep md5 in `cell-type-histograms` and
   `compare-cell-typing`, or switch them to `hash_color`. `cell-type-sankey` can move to `hash_color`
   with no output change.
5. **`requires-python` for the members** (section 6): `>=3.10` (recommended) or `>=3.8`.
6. **Pagination (D1).** The shared lister paginates, so callers that stop at 1,000 today would start
   seeing everything. This is almost certainly the intended behaviour, but it is a change.

## 10. Ordered extraction plan

Each step is one PR. The order is smallest, best-covered and most-duplicated first. Steps 1-6 need
no change to the Hyak containers. Every step keeps current behaviour unless a section-9 ruling says
otherwise.

1. **D15, pseudobulk dedupe (in-tree, no package).** `diagnose_denovo_components.py` imports
   `log_normalize`, `onehot` and `group_means` from `pseudobulk_core`. It removes 3 copies and is
   fully covered (3 test files). It runs in the same rapids container and the import pattern already
   works there. *Why first:* it is the smallest step, it is covered, and it has no infrastructure
   risk.
2. **Scaffold `cosmx-core`, and move `colors` (D6).**
   - Create the workspace member, then add the root dependency, the workspace source and the
     members glob.
   - Add `COPY packages/ ./packages/` to the `Dockerfile`, and `--with` in `87_napari_metadata.sh`.
   - Move `napari_colors.py` verbatim. The old file becomes a re-export shim.
   - Point `cell-type-sankey` at `hash_color`.

   It is covered by 6 test files, and the docker smoke test checks the image change. *Why second:*
   it builds the packaging scaffolding on the best-tested code, with output unchanged.
3. **`cosmx_core.napari_meta` (D7 constants and colour-map helper).** Re-point the 9 Napari scripts
   and `generate-slide-metadata`. Drop their `sys.path.insert` lines and the `importlib` writer-load
   in `validate-napari-anchor-metadata`, which still needs `load_fov_table` until step 12, so keep
   that part. Leave each script's `read_csv` options alone until ruling 2. About 25 constant
   definitions and 3 colour-map copies go. It is covered by the end-to-end subprocess tests. *Why
   here:* this is the most duplicated, and its coverage is behavioural.
4. **`cosmx-s3`, part 1: clients and listing for the Floci-covered callers (D1, D2, D3).** Move
   `_clients.py` into `cosmx_s3.clients`, keeping `pipeline/python/_clients.py` as a shim because
   `build_manifest.py` and `migrate_s3_to_kopah.py` import it as a sibling. Add the paginated
   `list_subprefixes`, `exists` and `download`. Re-point `generate-slide-metadata`, `cell-type-sankey`
   and `process-slides`. **Requires Task 12 (Floci) to have landed**, and ruling 6.
5. **`cosmx-s3`, part 2: the remaining S3 callers.**
   - First add Floci characterization tests for `cell-type-histograms:list_slides`, `process-slide`,
     `diagnose-cell-typing`, `compare-cell-typing`, `atomx-leiden-typing-crosstab` and
     `build_manifest:_list_subprefixes`.
   - Then re-point them and replace the six bare `boto3.client("s3")` calls with
     `default_client()`.
6. **`cosmx_s3.env` (D4).** First add characterization tests for the five `load_dotenv` sites, the
   three `env` helpers, and ambient-versus-`.env` precedence. Then extract `require_env(name, hint)`
   and `load_env(path)` with the **current** rule, unless ruling 3 changes it.
7. **Container delivery (infrastructure only, no code moves).**
   - Add the `_apptainer_args.sh` helper: bind `packages/` and set `PYTHONPATH`.
   - Use the helper in every Python stage (41 rapids, 8 insitucnv).
   - Add an import check for `cosmx_core` and `cosmx_h5` to `pipeline/containers/smoke-test.sh`.

   *Why here:* steps 8-12 put pipeline code on packages, and this must be proven on Hyak first.
8. **`cosmx_h5.strings` (D10, D11).** First add characterization tests for the 5 `_write_strings`
   owners and the 5 untested `_decode` owners (see section 8). Then one `decode()` and one
   `write_strings()` replace 10 + 5 copies plus `anchor_profiles.decode` and
   `concat_typing_results._read_strings`. Keep `anchor_profiles.decode` as a re-export, because 2
   modules import it. List-versus-array return types differ by variant, so each caller keeps its
   container type with a `list(...)` or `np.asarray(...)` at the call site.
9. **`cosmx_h5.typing` and `cosmx_h5.counts` (D12, D14).** First add characterization tests for the
   untested readers. Then `read_calls()` with `prob="optional"|"required"` and the caller-chosen
   index replaces the 11 sites. `anchor_profiles.read_cell_calls` becomes a re-export (11
   importers). Put a format-contract test beside the package that writes with
   `labels-csv-to-typing-h5.py` and reads with `read_calls`.
10. **`cosmx_h5.profiles` (D13).** First add a square-matrix orientation test that pins each copy's
    behaviour. Then extract with `anchor_profiles`' orientation preference, unless that test shows a
    caller relies on the other one. `anchor_profiles.read_profiles` and
    `top_markers_from_profiles.read_profiles` become re-exports.
11. **`cosmx_core.ids` and `cosmx_core.labels` (D8, D9).** Only the identical regexes and the
    `^[a-z]{1,2}$` rule. The drifted `is_denovo` copies stay where they are, pending ruling 1.
    `extract_anchor_leiden`'s and `validate-napari-anchor-metadata`'s narrower regexes also stay, or
    use named groups from the shared one without changing what they match. First add tests for
    `flatfiles_to_anndata` ID building.
12. **D16, D17 and D20, the remaining in-tree and annotation items.**
    - Move `read_reference_types` into one insitucnv sibling, after first adding tests for it.
    - Have `flatfiles_to_anndata` use `fov_exclusions`' column constants (D20), after first adding a
      test for `apply_fov_annotations`. This needs no container change, so it can move earlier if
      that is convenient.
    - Move the FOV-sheet loader core into `cosmx_core.fov_annotations`, keeping each caller's index
      shape. First add a test that pins `add-annotations`' Case dtype.
    - `validate-napari-anchor-metadata`'s `importlib` loading of the writer can then go.
13. **Optional: `cosmx_s3.atomx` (D5).** Only if the user wants `build_manifest` and `process-slides`
    to agree on which scan dirs count. That is a behaviour change either way, so it needs Floci tests
    of both walks and a ruling first.
