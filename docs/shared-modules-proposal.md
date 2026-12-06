# Architecture proposal: ports and adapters, and the shared modules they imply

Status: proposal only. This document changes no code. Each move waits until characterization tests
cover the code involved. The duplicate inventory was surveyed at commit `6f43f6f`. The architecture
sections (6-11) were surveyed at `53505c1`.

Scope: `scripts/`, `pipeline/python/`, `pipeline/reference_builder/`, `util/`, `ec2/`, `fargate/`
and `napari-cosmx-fork/`. SORL1-specific code is out of scope and left out. `util/` and `fargate/`
hold no Python (shell scripts, JSON and Markdown only), so they appear below only as runtimes.

Locations are written `file:function Lstart-end`, with 1-based line numbers at `6f43f6f`.

## 1. Summary

- **Ports and adapters is the codebase's architecture.** Code becomes a module because it is domain
  logic or an adapter, not only when it is reused (section 6):
  - a pure domain core: the Napari metadata and colour rules, the label and ID rules, the Fargate
    sizing rule, the `_SUCCESS`/code-version rule, and typing-call and profile semantics. It uses no
    boto3, no file paths and no environment variables.
  - small `typing.Protocol` ports that the core owns: `ObjectStore`, `TableSource`/`TableSink`,
    `CountsMatrixSource`, `TypingResultSource`, `TaskLauncher` and `SecretsAndConfig`, plus
    `SlideStore` for the viewer.
  - driven adapters for S3 and Kopah, the local filesystem, h5/AnnData, CSV/Parquet, ECS/Fargate and
    `.env` files.
  - thin driving adapters: the `scripts/` CLIs, the Slurm/Apptainer stages and the Fargate worker.
  - the napari-cosmx fork, treated as an external system behind an adapter and not refactored.
- **20 duplicate groups** were found. They show where boundary code was copied, and they set the
  order of the work. Three of them were already known and are verified here: the colour hash, the S3
  prefix listers, and the cached S3 client. The other 17 are new. The largest are:
  - h5py string decoding: 10 local copies in 4 variants.
  - Readers of the InSituType result `.h5`: 11 sites.
  - The de novo label rule: 9 sites, with 4 different meanings.
  - Napari metadata constants: about 25 repeated definitions.
  - S3 sub-prefix listing: 7 copies.
- **3 uv workspace members** are proposed, split by where their code may run (section 7):
  - `packages/cosmx-core` (`cosmx_core`): the domain core and its ports. Runs everywhere.
  - `packages/cosmx-adapters-files` (`cosmx_files`): local files, CSV/Parquet and the h5 formats.
    Safe inside the Hyak containers.
  - `packages/cosmx-adapters-aws` (`cosmx_aws`): S3/Kopah, ECS and `.env`. Never inside the
    containers.
  - A fourth, `cosmx-adapters-viewer`, comes with the viewer work.
- **The main runtime constraint is the Hyak containers.** Slurm stages bind-mount only
  `${PIPELINE_DIR}` (`<repo>/pipeline`) into the containers. So anything under `<repo>/packages/` is
  invisible to `pipeline/python/` code today. Packages used by containerised pipeline code need one
  infrastructure PR first (step 6 of the plan). Until then, pipeline-only helpers should keep using
  the sibling-module pattern that already works: `anchor_profiles.py`, `pseudobulk_core.py`,
  `plot_qc.py`, `fov_exclusions.py` and others.
- **napari stays the primary viewer** (section 10). Its first milestone is desktop napari reading
  stitched slides from S3 or Kopah. On-demand hosted napari on Amazon WorkSpaces Applications comes
  later, to replace the always-on EC2 + NICE DCV viewer, which stays in use until then. Neuroglancer
  is a secondary adapter whose second job is to keep the data contract free of napari assumptions.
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
7. **Architecture pass (sections 6-11).** I read the launch, worker and viewer code the same way:
   `scripts/process-slides.py`, `scripts/process-slide.py`, the fork's `gemini.py`, `pairing.py`
   and stitching utilities, and the tests in `tests/s3/` and `tests/fargate/`. `git diff --stat
   6f43f6f 53505c1` shows no production Python changed in between, so the section 4 line numbers
   still hold.

## 3. How code reaches each runtime today

| Runtime | What runs there | How the code gets there | How dependencies get there |
|---|---|---|---|
| **Local** | everything, plus tests | the checkout | `uv sync`. It installs the root project and the workspace members it depends on. Today that is just `napari-cosmx-fork`. |
| **Hyak, inside Apptainer** | `pipeline/python/*.py`. 42 stages use `APPTAINER_RSC` (rapids-singlecell: Python 3.10, numpy 2.0.2, h5py 3.16, boto3, python-dotenv, **no duckdb**). 8 stages use `APPTAINER_INSITUCNV` (**Python 3.11**, numpy 2.2.6, h5py ≥3.11, no duckdb). | **Not baked into the image.** Each stage runs `apptainer exec --bind "${PIPELINE_DIR}:${PIPELINE_DIR}" … python -u "${PIPELINE_DIR}/python/<x>.py"` (for example `pipeline/slurm/70_prep_insitutype.sh` L85-89). The script's directory is on `sys.path`, so sibling imports (`from anchor_profiles import …`) work. Of the checkout, only `pipeline/` is bound; most stages also bind the run's `${WORK}` directory (`70_prep_insitutype.sh` L87). | Frozen in the SIF: the rapids lock is copied in at build time, and the insitucnv deps are pinned in `%post`. The `insitutype` and `scpearsonpca` containers are R-only. |
| **Hyak host, no container** | `scripts/celltypes-to-napari-metadata.py` (stage `87_napari_metadata.sh`) and `pipeline/reference_builder/preprocess_h5ad_profiles.py` (stage `76_seaad_mtg_reference.sh`) | the checkout | `uv run --no-project` with `--with` lists: `duckdb pandas numpy h5py anndata` for stage 87, `anndata scipy pandas numpy` for stage 76. This does **not** install the root project or workspace members. |
| **Login node / laptop** | `pipeline/python/build_manifest.py` and `migrate_s3_to_kopah.py` (`uv run python …`, per `pipeline/RETINA_TYPING.md`); `ec2/*.py`; the S3 figure scripts | the checkout | `uv sync` |
| **Fargate** | `uv run python /app/scripts/process-slide.py` (`fargate/fargate-task-process-slide.json`). It shells out to `scripts/generate-slide-metadata.py` and to the fork's CLIs. | `Dockerfile` `headless`: `COPY pyproject.toml uv.lock` and `uv sync --frozen --no-install-workspace`, then `COPY napari-cosmx-fork/` and `uv sync --frozen`, **then** `COPY scripts/ /app/scripts/` | `uv sync --frozen` in the image, without the dev group (`UV_NO_DEV=1`). The `gui` stage runs the same two syncs with `--extra gui`, into its own `/app/.venv`. |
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

These figure scripts intentionally use a plain hash without the legibility step.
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

## 6. Target architecture: ports and adapters

### 6.1 The rule

Until now, a helper became a module only when a second caller needed it. From here on, ports and
adapters (hexagonal architecture) is the design rule. The question for any new or refactored code
is which side of a boundary it sits on:

- **Domain logic** goes in the core, even when it has one caller. The Fargate sizing threshold is
  an example: one caller, but it is a rule about slides, not about ECS.
- **Code that talks to a technology** (S3, ECS, h5py, the filesystem, environment variables) is an
  adapter behind a port.
- **Code that parses arguments and connects the two** is a driving adapter: an entrypoint.

```
driving adapters  ──►  core: domain + ports  ◄──  driven adapters
scripts/ CLIs, Slurm stages,                       S3/Kopah, local files, h5/AnnData,
the Fargate worker                                 CSV/Parquet, ECS/Fargate, .env
```

The core imports nothing from adapters. Adapters import the core's types. Entrypoints import both
and wire them together.

The duplicate inventory in section 4 still matters. It shows where boundary code was copied, and it
sets the order of the work (section 11).

Line numbers in sections 6-11 are 1-based at `53505c1`. No production Python changed between
`6f43f6f` and `53505c1` (only tests did), so they agree with section 4.

### 6.2 The domain core

Pure Python: no boto3, no file paths, no environment variables. Data comes in and goes out as plain
values, small dataclasses or pandas DataFrames.

| Core module | The rule it holds | Where it lives today |
|---|---|---|
| `colors` | The label colour hash and the legibility step (D6). | `scripts/napari_colors.py` |
| `napari_meta` | `_metadata.csv` column conventions, colour/label column pairing, the colour map and the colour precedence `<col>_color` → `hex_color` → generated (D7). | 9 Napari scripts, `generate-slide-metadata.py` |
| `ids` | The pipeline cell ID `<slide>_F<fov>_C<cell>` and the Napari ID `c_<slide>_<fov>_<cell>` (D8). | the sites listed in D8 |
| `labels` | The de novo rule `^[a-z]{1,2}$` (D9), only for the callers that use it today. | `pipeline/python/anchor_profiles.py` and the 4 identical copies |
| `slides` | The AtoMx export layout (D5, as a function over a listing), the output-prefix rule and the transcript-file key. | `scripts/process-slides.py:Slide` L68-108, `scripts/process-slide.py:SlideContext` L37-72, both `discover_slides` |
| `sizing` | The Fargate size for a slide: a compressed transcript file of 2.5 GB or more gets the largest profile (16 vCPU, 120 GB), anything smaller or unreadable keeps the task-definition default. Also the benchmark profiles. | `scripts/process-slides.py` `BENCHMARK_PROFILES` L40-45, `LARGE_SLIDE_CPU`/`LARGE_SLIDE_MEMORY` L51, `LARGE_SLIDE_TX_FILE_BYTES` L56, `auto_fargate_size` L378-391 |
| `completion` | The `_SUCCESS` marker's content, and the skip rule: no marker means not done; an empty or unparsable marker means done (legacy); a recorded code version that differs from the expected one means not done; an unknown version on either side falls back to "done". | `scripts/process-slide.py:_write_success_marker` L706-728; `scripts/process-slides.py:read_success_marker` L241-254 and `is_already_processed` L257-279 |
| `typing_results` | Typing-call semantics (`cell_id`, `cell_type`, optional or required `prob`) and the profile orientation and cast rules (D12, D13). | `pipeline/python/anchor_profiles.py` and the copies in D12 and D13 |
| `fov_annotations` | FOV-sheet validation: the crosswalk join, refusing duplicate (slide, FOV) rows, Case and Block read as strings (D17, D20). | `pipeline/python/fov_annotations.py`, `fov_exclusions.py`, `scripts/add-annotations-to-napari-metadata.py` |
| `ports` | The `typing.Protocol` ports of section 6.3. | new |
| `testing` | An in-memory double for every port. | new |

Notes on the core:

- **DuckDB in `colors`.** The colour rule *is* DuckDB's `hash`, so `hash_color` keeps its lazy
  `import duckdb` (`scripts/napari_colors.py` L69-78). It is an in-process calculation, not I/O, so
  it may stay in the core, as an optional extra.
- **Environment reads move out.** `expected_code_version` reads `COSMX_CODE_VERSION`
  (`scripts/process-slides.py` L226-238). `code_version` reads `ECS_CONTAINER_METADATA_URI_V4` and
  runs `git` (`scripts/process-slide.py` L675-703). Both belong in adapters. The core rule takes the
  resulting version string as a value.
- **A duplicated rule that drifted.** `Slide.output_prefix` says it must stay in sync with
  `SlideContext.output_prefix`; `SlideContext` carries no such comment. They agree for the 5- and
  6-level layouts they document. For deeper paths they don't: `Slide` takes the experiment from
  `parts[1]` and `SlideContext` from `parts[-5]`. One core function removes the need for the comment. Which
  reading is right for deeper paths is a question for the user, but no such layout is known today.
- **Pipeline modules that are already domain-shaped** (`pseudobulk_core.py`, `fov_exclusions.py`,
  the rules in `anchor_profiles.py`) are the pipeline's core today. They stay as `pipeline/python`
  siblings until container delivery lands (section 7.3), then move into `cosmx-core`.

### 6.3 Ports

Ports belong to the core (`cosmx_core.ports`). They are `typing.Protocol` classes, kept small and
named after what the core needs, not after boto3. No boto3 type appears in a signature: no
`ClientError`, no `Bucket=`. The bucket, endpoint and credentials are fixed when an adapter is
built.

```python
class ObjectStore(Protocol):
    def list_children(self, prefix: str) -> list[str]: ...  # immediate sub-prefixes, every page (D1)
    def get(self, key: str) -> bytes: ...
    def put(self, key: str, data: bytes) -> None: ...
    def exists(self, key: str) -> bool: ...                 # False only for "not found" (D3)
    def size(self, key: str) -> int | None: ...             # None when absent

class TableSource(Protocol):
    def read_table(self, name: str) -> pd.DataFrame: ...

class TableSink(Protocol):
    def write_table(self, name: str, table: pd.DataFrame) -> None: ...

class CountsMatrixSource(Protocol):
    def read_counts(self) -> CountsMatrix: ...  # CSC genes x cells, gene names, cell IDs (D14)

class TypingResultSource(Protocol):
    def read_calls(self, *, prob: Literal["optional", "required"]) -> pd.DataFrame: ...  # D12
    def read_profiles(self) -> Profiles: ...                                            # D13

class TaskLauncher(Protocol):
    def code_version(self) -> str: ...                         # "" when it cannot tell
    def launch(self, request: LaunchRequest) -> str | None: ...  # task ID; None for a dry run

class SecretsAndConfig(Protocol):
    def require(self, name: str) -> str: ...
    def get(self, name: str, default: str | None = None) -> str | None: ...
```

`CountsMatrix`, `Profiles` and `LaunchRequest` are small core dataclasses. A `LaunchRequest` holds
the slide, its size (from `sizing`), whether to use Spot, and the worker flags.

| Port | Driven adapters, and where they come from | Test double |
|---|---|---|
| `ObjectStore` | S3, for AWS and Kopah: the clients in `pipeline/python/_clients.py` (D2), plus the D1 listing and D3 object helpers. A local-filesystem store, where keys are paths under a root directory. | `MemoryObjectStore` |
| `TableSource` / `TableSink` | CSV and Parquet, over an `ObjectStore` or a directory. The CSV reader takes the NA policy of ruling 2 as an explicit option. pandas today; Polars can replace it inside the adapter later. | a dict of DataFrames |
| `CountsMatrixSource` | The stage-4a CSC counts `.h5` (D14). AnnData `.h5ad`, read backed. | an in-memory matrix |
| `TypingResultSource` | The InSituType result `.h5` (D12, D13), the format written by R (section 7.4). | in-memory calls and profiles |
| `TaskLauncher` | ECS/Fargate: `launch_fargate_task` L394-460, `_get_ecs` L285-289, and `expected_code_version` with `_registry_digest` L185-223 for `code_version()`. Local: `process_slide_local` L463-480 (today's `--local`). Later, AWS Batch. All in `scripts/process-slides.py`. Today's `--whatif` is not a third adapter: it is a dry run of either launcher (`launch_fargate_task` and `process_slide_local` each print instead of acting), so it becomes a `DryRun` wrapper around whichever launcher was built. | a recording launcher |
| `SecretsAndConfig` | The environment plus a `.env` file (D4), with the precedence rule of ruling 3. One instance per `.env` file: `ec2/.env`, `fargate/.env`, `pipeline/.env`. | a dict |
| `SlideStore` | A local directory, and fsspec for S3/Kopah. The viewer's port: section 10.2. | a local directory under `tmp_path` |

Notes on the adapters:

- **Kopah.** The S3 adapter is built from a boto3 client. For Kopah that is `make_kopah_client`
  (`_clients.py` L42-58), which keeps path-style addressing and the `when_required` checksum
  settings Ceph RGW needs. The six bare `boto3.client("s3")` calls and the two `_get_s3` caches (D2)
  become one default-client factory.
- **The ECS task-definition drift check** (`task_definition_drift` L336-364) is specific to ECS. It
  stays a method of the ECS adapter, which the launcher CLI calls when it has built one. It is not
  part of the port.
- **AWS Batch** is a future `TaskLauncher` adapter: Fargate Spot first, an on-demand fallback, and
  retries on Spot interruptions. It sits behind the same port. It is not designed here.
- **Cost tags are set by launch adapters.** `Project=cosmx-analytics` (`ec2/_common.py:PROJECT_TAG`
  L14) and `Purpose` are already set on EC2 instances (`ec2/start_ec2.py` L329-330). `run_task`
  sends no tags today. The ECS adapter, and later the Batch adapter, would add `Project`, `Purpose`,
  `study` (from the slide's path) and `user`. The core never sees tags.
- **Bulk transfer stays a tool.** The worker downloads and uploads whole slide directories with
  `aws s3 sync` (`scripts/process-slide.py:s3_sync` L213-231), and Hyak hosts use `s5cmd`. A
  per-object port would be slower. These stay as adapter functions, not port methods.
- **The DuckDB S3 secret** (`_duckdb_create_s3_secret`, section 4.1) is part of building the S3
  adapter. It needs no port.

### 6.4 Driving adapters

The entrypoints are thin. Each one parses its arguments, builds its adapters, calls the core and
reports the result. Reporting stays `print(..., file=sys.stderr)` and `sys.exit` (section 5).

- the `scripts/*.py` CLIs, including the launcher `scripts/process-slides.py` and the Fargate worker
  `scripts/process-slide.py`
- the `pipeline/python/*.py` stages, run inside Apptainer by `pipeline/slurm/*.sh`
- `ec2/*.py`, and `ec2/open-napari-slides.sh` for the viewer

For example, `process-slides.py` after its move would read roughly like this (illustrative only):

```python
config = DotenvConfig(ENV_PATH)
store = S3ObjectStore(default_client(), bucket)
launcher = LocalTaskLauncher() if args.local else EcsTaskLauncher.from_config(config)
if args.whatif:
    launcher = DryRun(launcher)                                   # prints, launches nothing
expected = launcher.code_version()
for slide in discover_slides(store, prefix):                      # core: slides
    if args.skip and is_already_processed(read_marker(store, slide), expected):  # core: completion
        continue
    size = fargate_size(store.size(slide.tx_file_key))            # core: sizing
    launcher.launch(LaunchRequest(slide, size, spot=args.spot, flags=worker_flags(args)))
```

The hyphenated script names stay: they are entrypoints, not modules. The `importlib` loading of one
script by another (section 3) goes away, because the shared code moves into the core.
`worker_flags` (L292-312) stays in the launcher CLI. It maps CLI arguments onto the worker's CLI,
which is a driving-side job, and the Fargate and local launchers already share it.

### 6.5 The napari-cosmx fork

The fork is an external system behind an adapter. Its code is not refactored. It is upstream code
under the Bruker (NanoString) non-commercial licence (`napari-cosmx-fork/LICENSE`), and changes to it
are hard to send upstream.

- Our code reaches the fork in two places, and those call sites are the adapter:
  - its CLIs, which the worker runs: `stitch-images` (`scripts/process-slide.py:stitch_images`
    L578-599) and `read-targets` (`read_targets` L605-611);
  - `Gemini`, the viewer.
- The fork never imports `cosmx-core`. Protocols are structural, so an object can satisfy a port
  without importing it.
- The fork's `_colors.py` stays as it is. It drives the viewer's colour-by menus, and its fallback
  is napari's `label_colormap`, not the hash.
- **How far the fork may change is one open decision** (section 9, item 7). It covers two possible
  changes, both in `Gemini` (section 10.2):
  - a narrow I/O seam so that it reads through a `SlideStore`: a small, contained patch, small
    enough to offer upstream. A mounted bucket would avoid it.
  - a larger change to read transcripts from Parquet instead of vaex. That touches the transcript
    loader and the code that queries it, not just I/O.

  Until that ruling, neither change is made, and the viewer keeps reading today's format.

### 6.6 Ports considered and skipped

The rule is: don't add a port that has only one adapter and no test double.

- **EC2 instance control** (`ec2/start_ec2.py`, `ec2/create_ami.py`). One adapter, and no core rule
  needs a double. It stays as boto3 calls in the driving scripts. Revisit when hosted napari
  (section 10.3) adds a second way to give someone a viewer. A `ViewerHost` port with EC2 and
  WorkSpaces Applications adapters would then earn its place.
- **The worker's own code version** (`code_version`, L675-703). The worker reads it from the ECS
  metadata endpoint, or from `git` when run locally. The core needs only the resulting string, so it
  takes a value, not a port.
- **`ViewerSession`.** Deferred: section 10.6.
- **Logging, CLI parsing and plotting.** These are driving-side concerns (section 5).
- **Bulk sync.** See section 6.3.
- **A general AnnData port.** anndata is already the abstraction (section 5). Only
  `CountsMatrixSource` wraps it, where the core needs counts.

### 6.7 Python idiom, kept light

- Ports are `typing.Protocol` classes. No abstract base-class hierarchies, no DI framework, no
  registries.
- Adapters are plain classes whose constructors take their configuration: a client and a bucket, or
  a root directory.
- Each entrypoint wires its adapters explicitly, in a few lines of constructor calls.
- Core functions take values where they can, such as a marker dict or a byte count. A core function
  takes a port only when it must decide *what* to fetch.
- Core tests never mock boto3.

## 7. Packages and runtime

### 7.1 Workspace members

All members go under `packages/<name>/`, with a `src/<import_name>/` layout and a hatchling build
backend, matching `napari-cosmx-fork`. Root `pyproject.toml` changes:

```toml
[project]
dependencies = [ ..., "cosmx-core", "cosmx-adapters-files", "cosmx-adapters-aws" ]

[tool.uv.sources]
napari-cosmx-fork = { workspace = true }
cosmx-core = { workspace = true }
cosmx-adapters-files = { workspace = true }
cosmx-adapters-aws = { workspace = true }

[tool.uv.workspace]
members = ["napari-cosmx-fork", "packages/*"]
```

Plain `uv sync` installs a workspace member only when the root depends on it, so listing each
package in `[project].dependencies` is what makes `uv sync` install them. Without that you would
need `--all-packages`.

| Package | Import | Contents | Runtime deps | Where it runs |
|---|---|---|---|---|
| `packages/cosmx-core` | `cosmx_core` | The domain modules, `ports` and `testing` (sections 6.2 and 6.3). | pandas, numpy; duckdb as an optional extra (`cosmx-core[hash]`) | everywhere, including both Hyak containers |
| `packages/cosmx-adapters-files` | `cosmx_files` | The local-filesystem `ObjectStore`, CSV and Parquet tables, h5 string encode/decode (D10, D11), and the typing-result, profile and CSC-counts readers (D12-D14). | h5py, numpy, pandas, scipy; pyarrow and anndata imported lazily | everywhere, including both Hyak containers |
| `packages/cosmx-adapters-aws` | `cosmx_aws` | The S3 `ObjectStore` (AWS and Kopah), the ECS `TaskLauncher`, the `.env` config and the DuckDB S3 secret. | boto3, botocore, python-dotenv | local, login node, Fargate, EC2. **Never in containers.** |
| `packages/cosmx-adapters-viewer` (later) | `cosmx_viewer` | The `SlideStore` adapters, the slide-data-contract writer and the Neuroglancer state generator (section 10). | fsspec, s3fs, neuroglancer | desktops, hosted napari, the Fargate worker. Never in containers. |

The distribution and import names differ on purpose. The distribution name says which layer a
package is (`cosmx-adapters-files`), and the import name stays short at every call site
(`cosmx_files`).

**Why split this way.** The split follows where code may run, which follows from its dependencies.
The boundary that matters most is the Hyak containers:
- Only `cosmx-core/src` and `cosmx-adapters-files/src` go on a container's `PYTHONPATH`
  (section 7.3), so nothing there can import boto3 by accident.
- One package per adapter would mean eight or so members, eight `pyproject.toml` files and longer
  `PYTHONPATH` lists, for no runtime gain.
- A single `cosmx-adapters` package with extras doesn't work for the containers. They load code from
  `PYTHONPATH`, not through pip, so extras can't keep a boto3-importing module off the path.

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

`pipeline/python/_clients.py` likewise stays as a shim while `build_manifest.py` and
`migrate_s3_to_kopah.py` import it as a sibling.

**`requires-python`.** uv locks a workspace for the **intersection** of all members'
`requires-python`. Three consequences:
- Members that declare `>=3.10` narrow the lock from today's `>=3.8,<3.11` to `>=3.10,<3.11`. That
  matches what actually runs (`.python-version`, the Docker base, the rapids SIF). It would also make
  the `python_version >= '3.10'` marker on `testcontainers-floci` in the `dev` group redundant.
- Declaring `>=3.8` instead means writing 3.8-compatible code (`from __future__ import annotations`).
  Much of `pipeline/python` would already fail that, because it uses `list[str] | None` at runtime.
- Either way, members must **not** copy the root's `<3.11` upper bound, because the insitucnv
  container runs Python 3.11.

The choice is the user's (section 9).

### 7.2 How each package reaches each runtime

| Package | Local (`uv sync`) | Fargate (`Dockerfile`) | EC2 AMI | Hyak host (`uv run --no-project`) | Hyak containers (rapids / insitucnv) |
|---|---|---|---|---|---|
| `cosmx-core` | automatic, as a root dependency | Add `COPY packages/ ./packages/` next to `COPY napari-cosmx-fork/` in both the `headless` and `gui` stages, **before** each stage's full `uv sync --frozen`: that sync fails if a member is missing. The dependency-only sync before it (`--no-install-workspace`) runs from `pyproject.toml` and `uv.lock` alone, so a package's code changes leave that layer cached. | automatic: `git clone` plus `uv sync` (`ec2/ami_setup.sh` L187, L193) | stage 87: add `--with "${REPO_DIR}/packages/cosmx-core"` to `UV_DEPS`, or switch to `uv run --project`. Until then, the shim keeps the old import working. | **Importable, but the hash can't run.** Neither SIF has duckdb, so `hash_color` cannot run there. `plot_celltype_umap` already falls back to tab20, or uses `--color-table` (commit `779bdd6`). Making the hash work in containers needs duckdb in the lock or a container rebuild. The rest of the core works once container delivery lands (section 7.3). |
| `cosmx-adapters-files` | automatic | same `COPY packages/` | automatic | stage 87 needs it once `celltypes-to-napari-metadata` uses it: add a `--with` as above | **Needs container delivery.** Two constraints apply. First, the code must run under numpy 1.x (local, pinned `<2`) and numpy 2.x (rapids 2.0.2, insitucnv 2.2.6). Second, it must run on Python 3.10 and 3.11. |
| `cosmx-adapters-aws` | automatic | same `COPY packages/` | automatic (only `ec2/*.py` need it, and they run on the operator's machine) | not needed | **Not shipped.** Containers never call S3: stages stage data with `s5cmd` on the host before `apptainer exec`. |
| `cosmx-adapters-viewer` | automatic, once added | same `COPY packages/`, once the worker writes the data contract | automatic | not needed | not shipped |

### 7.3 Container delivery

Pick one mechanism and apply it to every stage that runs Python.

- **Recommended: bind the packages and set `PYTHONPATH`.** Add a sourced helper, for example
  `pipeline/slurm/_apptainer_args.sh`, that emits `--bind "${REPO_DIR}/packages:${REPO_DIR}/packages"`
  and `--env "PYTHONPATH=${REPO_DIR}/packages/cosmx-adapters-files/src:${REPO_DIR}/packages/cosmx-core/src"`.
  This keeps today's model: code comes from the checkout and the SIF is only the environment.
  - `insitucnv.def`'s `%environment` already **prepends** to an incoming `PYTHONPATH`
    (`export PYTHONPATH=/opt/InSituCNV-manuscript:${PYTHONPATH:-}`), and rapids does not touch it, so
    both are compatible.
  - The packages are not pip-installed, so their declared dependencies don't matter in the
    container. What matters is that every import is satisfied by the SIF. h5py, numpy, pandas and
    scipy are present in both. duckdb is not, which is why `hash_color` keeps its lazy import. boto3
    imports live only in `cosmx-adapters-aws`, which is never on this path.
- **Rejected: bake the packages into the SIF** with `%files` plus `uv pip install --no-deps`. That
  freezes shared code at image build time, so `pipeline/python` (from the checkout) and the packages
  (from the image) could drift apart without anyone noticing. Every change would also need a rebuild
  of the multi-GB rapids image.
- **Fallback: keep pipeline-only helpers as `pipeline/python` siblings.** This is valid for D15 and
  D16 and needs no infrastructure. For D10-D14 it would leave the `scripts/` consumers with their own
  copies.

**What can't be shared because of the runtimes:**
- **The DuckDB colour hash inside the containers.** Neither SIF has duckdb, as noted above.
- **The `.env` rules.** The Bash and Python loaders treat protected names differently (D4). The
  Python `.env` adapter can copy `_load_env.sh`'s rule, but it can't share code with it.
- **Anything needing the fork's GUI extras.** Nothing proposed here does, except the later viewer
  adapters, which never run on Hyak.

### 7.4 R code and its file contracts

R code in `pipeline/R/` stays out of scope. Python can't share code with R, but the files they
exchange are contracts, and on the Python side each contract becomes a port with one adapter that
owns the format:

- **Typing results, written by R, read by Python.** `pipeline/R/insitutype_typing.R` writes
  `/cell_id`, `/cell_type`, `/prob` and `/profiles`. `scripts/labels-csv-to-typing-h5.py` writes the
  same format. On the Python side this is `TypingResultSource`, and its h5 adapter becomes the only
  Python reader of the format (D12, D13).
- **Stage-4a counts, written by Python, read by R.** `prep_insitutype_anchor.py` and
  `prep_insitutype_inputs.py` write a CSC counts `.h5` (`/counts`, `/genes`, `/cell_id`, `/neg`),
  which `pipeline/R/read_anchor_h5.R` reads. On the Python side this is `CountsMatrixSource` (D14)
  plus the matching writer (D11).

The adapter module's docstring documents each format in one place. A contract test writes with one
side and reads with the other. One exists already: `scripts/tests/test_labels_csv_to_typing_h5.py`
checks the typing file against `anchor_profiles.read_cell_calls` and against the Napari consumer.
Add an R-written fixture when CI has an R runtime.

## 8. Testing strategy

- **Core tests** use the in-memory doubles from `cosmx_core.testing`, or local adapters on
  `tmp_path`. They need no containers and no network, so they run in the default `pytest` everywhere,
  Hyak login nodes included.
- **One adapter contract-test suite per port**, parametrized over that port's adapters. For
  `ObjectStore` it runs against the memory store, the local store and the S3 adapter on Floci, with
  both an AWS-style and a Kopah-style client. It reuses the Floci fixtures in `tests/conftest.py`
  (`floci`, `s3_client`, `bucket`) and their rule: skip with "no container runtime" unless
  `COSMX_REQUIRE_CONTAINERS=1`. The behaviours the `tests/s3/` tests already pin carry over: listing
  only immediate children, missing keys, and the ranged read in `read_gz_header`.
- **The ECS `TaskLauncher` adapter's tests are the existing Stubber tests** in
  `tests/fargate/test_process_slides_launch.py`: for example
  `test_on_demand_launch_sends_the_exact_run_task_request`,
  `test_spot_launch_uses_the_fargate_spot_provider_and_no_launch_type`,
  `test_cpu_and_memory_overrides_are_sent_only_when_given`, and the drift and code-version tests. The
  same file's `_SUCCESS` and transcript-size tests split in two. The decision rules become core tests
  with no container (for example `test_legacy_empty_marker_counts_as_processed`). The S3 reads they
  depend on are covered by the `ObjectStore` contract suite.
- **The worker end to end.** `tests/fargate/test_worker_image.py` stays the one test of the worker
  image against Floci. It checks the output layout (`images/`, `targets.hdf5`, `_metadata.csv`,
  `_SUCCESS`), which is also the starting point for the slide data contract (section 10.4).
- **File-format contracts**: the typing `.h5` and counts `.h5` (section 7.4), `_metadata.csv`
  (through the subprocess tests in the table below), and later the slide data contract.
- **Characterization tests come before each move.** The table below lists, per duplicate group,
  what exists and what has to be written first.

### 8.1 Coverage per duplicate group

"Covered (Floci)" means a test in `tests/s3/` exercises it directly.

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

The launch rules that section 6.2 adds to the core are mostly pinned already.
`tests/fargate/test_process_slides_launch.py` covers `sizing`, `completion` and the launch request.
`scripts/tests/test_process_slides.py` covers `Slide.tx_file_key`, and the two `tests/fargate`
files check `output_prefix` for one 5-level path. The AtoMx walk has no test (the D5 row), and
neither does `output_prefix` for 6-level or deeper paths.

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
5. **`requires-python` for the members** (section 7.1): `>=3.10` (recommended) or `>=3.8`.
6. **Pagination (D1).** The shared lister paginates, so callers that stop at 1,000 today would start
   seeing everything. This is almost certainly the intended behaviour, but it is a change.
7. **How far the fork may change (sections 6.5 and 10.2).** Two possible changes, both in `Gemini`:
   - **The `SlideStore` seam.** Accept a narrow patch in the fork so `Gemini` reads through a
     `SlideStore`, or keep the fork untouched and reach S3/Kopah through a mounted filesystem.
   - **Transcripts from Parquet.** A larger change: replace vaex in the transcript loader
     (`_load_targets`: `vaex.open` L213, `vaex.from_pandas` L223, called at L146) and in the code
     that queries it (the vaex join in `cell_target_count` L943, and `category_labels` in `genes`
     and `plot_transcripts`). Without it, the worker can still write Parquet, but napari keeps
     reading `targets.hdf5` through vaex.
8. **The output prefix for deeper paths (section 6.2).** `Slide` and `SlideContext` disagree beyond
   six path levels. Pick one reading when the rule moves to the core.
9. **The shape of the slide data contract (section 10.4).** Plain OME-NGFF plus a cell table, or a
   SpatialData store.

## 10. The viewer port and the slide data contract

### 10.1 Priorities

**napari is the primary viewer adapter**, because the scientists know it well. There are two ways
to deliver it:

1. **Desktop napari reading S3 or Kopah directly** (section 10.2). This is likely the first viewer
   milestone, before any browser viewer.
2. **On-demand hosted napari** for people without a capable desktop (section 10.3). It would
   replace the always-on NICE DCV EC2 instance.

Today's EC2 + NICE DCV path (`ec2/start_ec2.py`, `ec2/ami_setup.sh`, `ec2/open-napari-slides.sh`)
stays in use until hosted napari has been piloted.

**Neuroglancer is a secondary adapter** (section 10.5). It is a curiosity worth exploring. It is
also the enforcement mechanism: a second, very different viewer keeps the viewer port and the data
contract free of napari assumptions. It is not the default viewer.

BigDataViewer isn't a goal. The longer-term aim is to make a move off the EC2 GUI-over-DCV setup
easy, towards a client/server or browser viewer that needs no remote desktop. Don't run napari on
Fargate: Fargate has no GPU.

### 10.2 First milestone: desktop napari reading S3/Kopah

No DCV, and no format change at first. napari runs on the scientist's own machine, and a
`SlideStore` port is added, with local and fsspec/S3 adapters, behind the fork's `Gemini`:

```python
class SlideStore(Protocol):
    def exists(self, relpath: str) -> bool: ...
    def glob(self, pattern: str) -> list[str]: ...
    def zarr_store(self, relpath: str) -> MutableMapping: ...  # for zarr.open and da.from_zarr
    def local_copy(self, relpath: str) -> str: ...            # a cached local path, for whole-file reads
```

**Where `Gemini` is bound to local paths.** These are the sites in
`napari-cosmx-fork/src/napari_cosmx/gemini.py`, L86-715, with what each data piece needs:

| Data piece | Sites | What reading it remotely needs |
|---|---|---|
| The slide folder | `os.path.exists(path)` L86; `os.walk` to find a `.h5ad` L97; `os.path.exists(".../images")` L104 | `SlideStore.exists` and `glob` |
| zarr images and labels | `zarr.open(".../images", mode='r+')` L105; `da.from_zarr` on local paths in `omero` L464, `add_channel` L529, `add_composite` L582, `add_protein` L624, `add_segmentation` L675 and `add_cell_labels` L715 | S3-friendly through fsspec as they are: each chunk is one object. Change `r+` to `r` for remote. `r+` is there because `_update_omero_metadata` (L484-486) writes contrast and colour changes back into the zarr attributes. Remotely, keep those edits in memory, or the viewer would need write access to the bucket. |
| h5ad | `ad.read_h5ad` L95, L103 | A whole-file read. The options are a local cache (`SlideStore.local_copy`) or AnnData-Zarr, which can be read lazily. The worker's output has no `.h5ad` today, so this matters only for slides that have one. |
| `targets.hdf5` transcripts | `_load_targets` L207-231: `os.path.exists` L209, `vaex.open` L213 | HDF5 over S3 is poor. A whole-file local cache (`SlideStore.local_copy`) keeps today's vaex reader working. The worker can also write Parquet, partitioned by gene or FOV, beside `targets.hdf5` with no fork change. But `Gemini` reads Parquet only if decision 7 allows the second, larger fork change: vaex runs through its transcript loader and the code that queries it. |
| metadata CSVs | `glob.glob` for `*_metadata.csv` and `*_metadata_file.csv.gz` L161-162; `pd.read_csv` in `read_metadata` L1180 | Fine as they are. They are small, and pandas reads URLs through fsspec. Only the glob needs the store. |

**The seam.** The fork change would route those lines through a store object passed into `Gemini`.
Its default would be a local-directory store, so today's behaviour stays the same. The alternative,
with no fork change, is to mount the bucket as a filesystem with rclone, for example. That needs a
FUSE driver on every lab desktop (macFUSE or FUSE-T on macOS, WinFsp on Windows), and it gives no
control over the `r+` write-back. Choosing between them is the first half of decision 7 in section
9. The second half, reading transcripts from Parquet, is a larger fork change (see the
`targets.hdf5` row).

Also to cover:

- **Credentials.** For AWS, a named profile or IAM Identity Center (SSO) via `aws sso login`. s3fs
  picks these up through botocore. For Kopah, the access key, secret and endpoint URL with
  path-style addressing, as `make_kopah_client` uses them, read through `SecretsAndConfig` (so ruling
  3 applies). Once `r+` goes, read-only credentials are enough.
- **Local chunk caching.** fsspec's `blockcache` caches blocks of large files, which suits partial
  reads such as Parquet or a large h5ad. Its `filecache`/`simplecache` caches whole objects, which
  suits zarr chunks. With a persistent cache directory, panning back over a region or reopening a
  slide reads from disk.
- **Egress cost.** AWS charges per GB for S3 data sent out to the internet, so heavy desktop use of
  slides in AWS costs money unless the egress waiver applies (section 10.5). Kopah is on campus and
  has no egress fees, so serving heavily used slides from Kopah is cheaper. Because the same adapters
  serve both endpoints, choosing one is configuration.
- **Installing on lab desktops (macOS and Windows).** `uv sync --extra gui`, as the AMI does
  (`ec2/ami_setup.sh` L193). The fork's `gui` extra uses PyQt6 for its macOS ARM support. On Windows,
  check `vaex` wheels for Python 3.10 and the `<3.11` cap. The viewer keeps vaex, its heaviest
  native dependency, unless decision 7 lets `Gemini` read Parquet transcripts. A small launcher
  entrypoint that takes a slide URL would replace `ec2/open-napari-slides.sh`'s discovery of local
  directories.

### 10.3 Hosted napari: Amazon WorkSpaces Applications

For people without a capable desktop, napari runs on Amazon WorkSpaces Applications (formerly
AppStream 2.0) with an on-demand GPU fleet:

- It streams pixels, so data egress stays small. The slide data stays inside AWS and only the
  picture leaves.
- It replaces the always-on NICE DCV EC2 instance, which today renders in software
  (`ec2/ami_setup.sh` runs Xorg with a dummy driver).
- It reads slides through the same `SlideStore` S3 adapter, using the fleet's IAM role, so no keys
  sit on the image.

This document doesn't design it. It comes after the desktop milestone, and the DCV path stays until
a pilot proves it.

### 10.4 The data contract as the main boundary

The main viewer boundary to evaluate is the data contract: what a viewer reads, whichever viewer it
is. The candidate is the stitched output as standard OME-NGFF (OME-Zarr: multiscale images and
labels) plus a per-cell table, possibly as a scverse SpatialData store (images, labels, transcript
points and an AnnData table).

- Browser and client/server viewers can then read it straight from S3 or HTTP: Vitessce (built for
  spatial omics; it reads OME-Zarr and SpatialData), Viv/Vizarr, and Neuroglancer.
- napari keeps reading it through napari-ome-zarr or napari-spatialdata, which don't depend on the
  fork.
- `spatialdata-io` has a CosMx reader. It's worth comparing with our stitcher's output.

**How far today's layout is from OME-NGFF.** A stitched slide under
`napari-stitched/<study>/[<experiment>/]<run>/<slide>/` holds `images/` (a zarr v2 group),
`targets.hdf5` and `_metadata.csv` (as `tests/fargate/test_worker_image.py` checks). The pyramids
are written by the fork's `utils/_stitch.py:write_pyramid` L240-308.

| Piece | Today | What OME-NGFF 0.4 or SpatialData needs |
|---|---|---|
| The `images/` root | Custom `CosMx` attributes: FOV offsets, FOV size, pixel scale, `z_slices`, `ndim`. Not an image itself. | Global placement has to become a `translation` transform on each image. `Gemini` computes it today from the `CosMx` attributes. |
| Per-marker groups (`images/<marker>`, `images/protein/<name>`, `images/composite`) | Each is a pyramid with `multiscales` (axes `y,x` or `z,y,x` in micrometres, a `scale` per level, `type: "resize"`) and an `omero` block for one channel. | `version: "0.4"` and `name` are missing. There is no translation. `omero` colours are napari colormap names, not hex. With those fixed, each marker is a valid single-channel image. One image per marker suits Neuroglancer's per-layer shaders. Vitessce and Vizarr are built around one multichannel image with a `c` axis, so they may want one; check before choosing. `composite` is RGB with the channel last, which 0.4 axes can't express, so drop it or rebuild it from the markers. |
| Labels (`images/labels` or `labels.zarr`) | A sibling pyramid. Each pixel holds `pair(fov, cell)`, a Szudzik pairing (`napari_cosmx/pairing.py:pair`; `stitch_images.py` uses `pair_np`). | NGFF wants labels under an image, at `<image>/labels/cells`, with `image-label` metadata and a `labels` list on the parent. |
| 3D label planes | `z,y,x`, with `scale[0]` set to `z_step_um`. The actual z values are in `CosMx.z_slices`. | Fine when the planes are evenly spaced. Otherwise keep the z mapping as a custom attribute. |
| Per-cell metadata | `_metadata.csv` beside `images/`, keyed by `cell_ID` (`c_<slide>_<fov>_<cell>`). `Gemini` joins it to label pixels through `UID = pair(fov, cell)` (`__init__` L182, `read_metadata` L1193 and L1204). | NGFF has no table spec. SpatialData has a table (AnnData) that annotates the labels element, with the UID as its instance key. For Neuroglancer, `segment_properties` (section 10.5). |
| Transcripts | `targets.hdf5`, a vaex export written by `read_targets.py:main` L14-76: FOV-local `x`, `y`, optional `z`, and ordinal-encoded `target` and `CellComp`. Global coordinates are computed at load time from the FOV offsets (`_load_targets`). | SpatialData points (Parquet) in global coordinates. For Neuroglancer, precomputed annotations. |
| Zarr format | v2, with `dimension_separator="/"` | Fine for NGFF 0.4. NGFF 0.5 needs Zarr v3, which belongs with the dependency modernisation. |

The fork already ships a converter, `create-ome-ngff` (`utils/create_ome_zarr.py:main` L12-115). It
writes NGFF 0.4: all channels stacked into one image with a `c` axis, plus a segmentation-boundary
channel and `labels/cells` with `image-label`. But it rewrites every pixel, which doubles the
storage. It also drops the global placement, nothing here tests it, and the worker doesn't run it.
It's worth reading, not adopting as it is.

**What making the stitcher write it would cost.** Do it as our own step in the worker, after the
fork's `stitch-images` and before `upload_results` (`scripts/process-slide.py` L656-672), so the
fork stays unmodified:
- Per-marker images need metadata only: `version`, `name`, a translation and hex colours. No pixels
  are rewritten.
- Labels need one copy of the label pyramid, under an image's `labels/cells` or as a SpatialData
  labels element.
- Transcripts are written to Parquet from the same CSV that `read-targets` already parses.
- The cell table is written as Parquet or AnnData-Zarr from `_metadata.csv`.

All of it runs on the task's local disk before the upload. So it adds compute minutes and output
bytes, not S3 round trips. Measure both on one real slide before committing to it. The writer lives
in `cosmx-adapters-viewer`. The rules it applies (which columns go in, and that the label ID is the
UID) live in the core.

**The migration** keeps today's napari/DCV path working throughout. Its steps are the viewer
track of the migration plan, V1-V6 in section 11.

### 10.5 Neuroglancer: design notes

Design the data contract so that Neuroglancer can show the three things the user needs:

1. **Morphology channels**, as image layers from the multiscale OME-Zarr, with a per-channel shader
   for colour and contrast. The contrast can start from each marker's `omero` window.
2. **Cells coloured by type, or inspected one at a time.** Use a segmentation layer on the labels
   zarr, plus a `segment_properties` file generated from the cell table. It carries label, tag and
   number properties, so cells can be searched by type. Colours come from our colour rule
   (`cosmx_core.colors`) through a generated `segmentColors` state, one per colour-by column.
3. **Transcripts**, in the precomputed annotation format:
   - a spatial index, so only the visible area loads
   - a `gene` property, which the shader uses for colour and filtering
   - a `cell` relationship, so selecting a cell shows its transcripts

3D segmentation is native: Neuroglancer shows cross-sections of `z,y,x` labels. 3D surface rendering
would need generated meshes, which aren't planned.

Also:

- **A state/URL generator** is the Neuroglancer viewer adapter. The `neuroglancer` Python package can
  build the viewer state and its URL, and write precomputed annotations. It lives in
  `cosmx-adapters-viewer` and runs in the worker or as a CLI.
- **Hosting.** The client is a static site on S3 and CloudFront, with no server. S3 to CloudFront
  transfer is free, and CloudFront's pay-as-you-go pricing includes 1 TB a month out free.
- **Access** is through CloudFront signed cookies behind UW SSO (Cognito); never a public bucket.
  When the client and the data share the CloudFront domain, the browser needs no CORS for data in
  AWS. Reading Kopah from a browser needs CORS on the Kopah bucket plus presigned URLs or a proxy.
  Presigning is impractical for zarr, because every chunk is its own object, so a proxy fits better.
- **Egress.** Ask UW IT whether the AWS Global Data Egress Waiver covers this use. It is for
  research and education institutions, covers up to 15% of the bill, and comes via Internet2.
- **What Neuroglancer lacks compared with napari plus our widgets:**
  - table views of the cell metadata
  - on-the-fly recolouring by any AnnData column; each colour-by must be generated in advance
  - `Gemini`'s tools: FOV labels, the z-plane overlay, shape selection (`cells_in_shape`), per-cell
    target counts, and protein channels
  - the Python console, and saving and loading layers

### 10.6 A `ViewerSession` port?

A thin `ViewerSession` port would have the operations open slide, add channel, show labels and
colour by column. Its napari adapter would wrap the fork's `Gemini` (`add_channel`,
`add_cell_labels`, `color_cells`), and its Neuroglancer adapter would emit state.

It's secondary, and not worth having yet. Once the format is standard, the data contract carries the
viewer independence. The session operations are thin, and each adapter would have one caller:
`ec2/open-napari-slides.sh` for napari, and the state generator for Neuroglancer. No core rule
depends on it. Add it when something needs to open the same view in either viewer, for example a
shareable link per slide and colour-by column.

### 10.7 Licensing

Browser access (CORS, signed cookies, a proxy) is covered in section 10.5. The fork is under a
Bruker (NanoString) non-commercial licence. Today every way to view a slide goes through it. A
standard format lets napari-ome-zarr, napari-spatialdata, Vitessce, Vizarr and Neuroglancer read our
data without it, which reduces lock-in to it.

## 11. Migration plan

- One PR per step.
- Characterization tests come before each move.
- Each step keeps current behaviour unless a section-9 ruling says otherwise.
- **The Python and dependency modernisation lands inside adapters.** This is one of the payoffs.
  Newer Python, numpy 2, unpinned caps, Polars or Zarr v3 then change one adapter package, checked by
  its contract tests, instead of 30 scripts.

Already in place: the Floci tests in `tests/s3/`, and the Stubber and worker-image tests in
`tests/fargate/`.

1. **First vertical slice: the port scaffold, through `cell-type-sankey`.**
   - Scaffold `cosmx-core` with `colors` (today's `napari_colors.py`, moved verbatim), `ports`
     (`ObjectStore`, `TableSource`/`TableSink`) and `testing`.
   - Scaffold `cosmx-adapters-files` (the local `ObjectStore`, CSV tables) and `cosmx-adapters-aws`
     (the S3 `ObjectStore` from `_clients.py`, which becomes a shim).
   - Add the root dependencies, the workspace sources and the members glob, plus
     `COPY packages/ ./packages/` in the `Dockerfile`.
   - Re-point one script end to end: `cell-type-sankey.py`. Floci already covers its `list_slides`
     and `load_metadata`, and its colour function is identical to `hash_color`, so its output doesn't
     change.
   - Add the `ObjectStore` contract suite (memory, local, Floci).

   *Why first:* it builds the packaging and the port pattern on well-tested code, with output
   unchanged.
2. **Napari metadata, the rest (D6, D7).** Move `napari_meta` into the core. Re-point the 9 Napari
   scripts and `generate-slide-metadata`, and drop their `sys.path.insert` lines. Keep the `importlib`
   writer-load in `validate-napari-anchor-metadata` until step 11, because it still needs
   `load_fov_table`. Add `--with` to `87_napari_metadata.sh` for any stage-87 script that moves. Leave
   each script's `read_csv` options alone until ruling 2. The end-to-end subprocess tests cover this.
3. **The launch slice.** Move `slides`, `sizing` and `completion` into the core. Add `TaskLauncher`
   with the ECS and local adapters and the `DryRun` wrapper. `process-slides.py` becomes thin, and
   the worker takes its output prefix and marker content from the core. The Stubber tests become
   the ECS adapter's tests, and the rule tests become core tests. Needs ruling 8 only if a deeper path layout appears.
4. **S3, the remaining callers (D1, D2, D3).** First add Floci characterization tests for
   `cell-type-histograms:list_slides`, `process-slide`, `diagnose-cell-typing`,
   `compare-cell-typing`, `atomx-leiden-typing-crosstab` and `build_manifest:_list_subprefixes`.
   Then move them onto `ObjectStore` and replace the six bare `boto3.client("s3")` calls. Needs
   ruling 6.
5. **`SecretsAndConfig` (D4).** First add characterization tests for the five `load_dotenv` sites,
   the three `env` helpers, and ambient-versus-`.env` precedence. Then add the `.env` adapter with
   the **current** rule, unless ruling 3 changes it.
6. **Container delivery (infrastructure only, no code moves).**
   - Add the `_apptainer_args.sh` helper: bind `packages/` and set `PYTHONPATH`.
   - Use the helper in every Python stage (42 rapids, 8 insitucnv).
   - Add an import check for `cosmx_core` and `cosmx_files` to `pipeline/containers/smoke-test.sh`.

   *Why here:* steps 7-11 put pipeline code on packages, and this must be proven on Hyak first.
7. **h5 strings (D10, D11)** in `cosmx-adapters-files`. First add characterization tests for the 5
   `_write_strings` owners and the 5 untested `_decode` owners (section 8.1). Then one `decode()` and
   one `write_strings()` replace 10 + 5 copies plus `anchor_profiles.decode` and
   `concat_typing_results._read_strings`. Keep `anchor_profiles.decode` as a re-export, because 2
   modules import it. List-versus-array return types differ by variant, so each caller keeps its
   container type with a `list(...)` or `np.asarray(...)` at the call site.
8. **`TypingResultSource` and `CountsMatrixSource` (D12, D13, D14).** First add characterization
   tests for the untested readers, and a square-matrix orientation test that pins each D13 copy.
   Then the h5 adapter's `read_calls()` (with `prob="optional"|"required"` and the caller-chosen
   index) replaces the 11 D12 sites. `anchor_profiles.read_cell_calls` becomes a re-export (11
   importers). `read_profiles` takes `anchor_profiles`' orientation preference, unless the test shows
   a caller relies on the other one. Put the format contract tests of section 7.4 beside the adapter.
9. **`ids` and `labels` (D8, D9).** Only the identical regexes and the `^[a-z]{1,2}$` rule. The
   drifted `is_denovo` copies stay where they are, pending ruling 1. `extract_anchor_leiden`'s and
   `validate-napari-anchor-metadata`'s narrower regexes also stay, or use named groups from the shared
   one without changing what they match. First add tests for `flatfiles_to_anndata` ID building.
10. **The pipeline's own core.** Move `pseudobulk_core` into `cosmx-core`, and do the D15 dedupe:
    `diagnose_denovo_components.py` imports `log_normalize`, `onehot` and `group_means` instead of
    defining its own. The dedupe alone needs no package and can happen at any time, because it runs
    in the same rapids container where the sibling import already works.
11. **D16, D17 and D20, the remaining in-tree and annotation items.**
    - Move `read_reference_types` into one insitucnv sibling, after first adding tests for it.
    - Have `flatfiles_to_anndata` use `fov_exclusions`' column constants (D20), after first adding a
      test for `apply_fov_annotations`. This needs no container change, so it can move earlier.
    - Move the FOV-sheet rules into `cosmx_core.fov_annotations`, keeping each caller's index shape.
      First add a test that pins `add-annotations`' Case dtype.
    - `validate-napari-anchor-metadata`'s `importlib` loading of the writer can then go.
12. **Optional: one AtoMx walk (D5).** Only if the user wants `build_manifest` and `process-slides`
    to agree on which scan dirs count. Step 3 moves `process-slides`' walk unchanged. Unifying the two
    is a behaviour change either way, so it needs Floci tests of both walks and a ruling first.

**The viewer track** runs alongside, independent of steps 6-12 (section 10):

- **V1.** Add the `SlideStore` port and the local and fsspec adapters (`cosmx-adapters-viewer`), plus
  the `Gemini` seam or the mount (ruling 7). Desktop napari reads S3/Kopah. Add install notes for
  macOS and Windows.
- **V2.** The worker writes Parquet transcripts beside `targets.hdf5`. This needs no fork change.
  The viewer keeps reading `targets.hdf5`. It switches to Parquet only if decision 7 allows that
  fork change.
- **V3.** The worker writes the additive data contract (ruling 9): the NGFF metadata and the new
  pieces (Parquet transcripts, the cell table and the labels copy) beside today's files. `Gemini`
  ignores attributes it doesn't know. New groups must not go at the top level of `images/`, though:
  `Gemini.__init__` (L143) treats every top-level group not in `OTHER_KEYS`
  (`napari_cosmx/__init__.py` L59) as a channel. Validate the output by opening it in
  napari-ome-zarr. A one-off job backfills older slides.
- **V4.** The Neuroglancer adapter (section 10.5): the state and annotation generator, and static
  hosting behind signed cookies.
- **V5.** A hosted napari pilot on WorkSpaces Applications (section 10.3). DCV is retired only after
  it.
- **V6. Later, optionally:** napari reads the contract directly, through napari-ome-zarr or
  napari-spatialdata, or through `Gemini` if decision 7 allows the fork changes that needs. Only
  then can the old layout go, and that is a separate decision.

V4 and V5 are independent, and their order is not a priority: napari is the primary viewer
(section 10.1), and Neuroglancer the secondary one.
