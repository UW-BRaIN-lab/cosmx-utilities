# cosmx-utilities

Cell typing and visualization for [CosMx Spatial Molecular Imager](https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/single-cell-imaging-overview/) data, from the [BRaIN Lab](https://dlmp.uw.edu/research-labs/brainlab) at the University of Washington.

The repository has two parts:

- **Cell-typing pipeline** on UW's [Hyak](https://hyak.uw.edu/docs/) cluster: CosMx flat files to typed single-cell AnnData, scaled to cohorts of millions of cells. Jobs are scheduled with [Slurm](https://slurm.schedmd.com/overview.html) and run from [Apptainer](https://apptainer.org/docs/user/main/) containers.
- **Napari visualization** on AWS: whole-slide image stitching on Fargate and an on-demand [Napari](https://napari.org) viewer on EC2, built on a fork of [napari-cosmx](https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/posts/napari-cosmx-intro/).

## Cell-typing pipeline

```mermaid
flowchart TB
    classDef data fill:#e8e1cc,stroke:#85754d,color:#32006e
    classDef step fill:#4b2e83,stroke:none,color:#ffffff
    classDef typing fill:#ffc700,stroke:none,color:#32006e

    subgraph prep["1. Preprocess"]
        direction LR
        flat[/"Flat files"/]:::data --> h5ad["AnnData"]:::step --> qc["QC"]:::step --> pca["Pearson PCA<br/>by patient"]:::step --> leiden["Leiden"]:::step
    end

    subgraph typing["2. Type cells"]
        direction LR
        anchor["Anchor<br/>cohort"]:::step --> fit["InSituType<br/>fit"]:::typing --> ref[/"Profiles +<br/>hierarchy"/]:::data --> tree["InSituTree<br/>per slide"]:::typing --> typed[/"Typed<br/>AnnData"/]:::data
        gbmap[/"GBmap"/]:::data --> fit
    end

    prep --> typing
```

| Step | Script (`pipeline/slurm/`) | What it does |
|---|---|---|
| Flat files → AnnData | `10_flatfiles_to_anndata.sh` | One `.h5ad` per slide, as a Slurm array |
| QC | `20_concat_qc.sh` | Merge slides, filter cells, select variable genes |
| Batch correction | `30_pearson_pca.sh` | [scPearsonPCA](https://nanostring-biostats.github.io/CosMx-Analysis-Scratch-Space/posts/pearsonpca/) quasi-Poisson residual PCA, corrected by patient; tissue region is kept as biology |
| Clustering | `40_cluster.sh` | Neighbours, Leiden and UMAP on GPU with [rapids-singlecell](https://rapids-singlecell.readthedocs.io/) |
| Anchor cohort | `71_prep_anchor.sh` | Subsample stratified by Leiden cluster, so rare populations reach the fit |
| Tuning | `73_select_genes.sh`, `74_choose_k.sh` | Prune the panel to informative genes; choose the number of de novo clusters |
| Reference fit | `72_anchor_typing.sh` | Semi-supervised [InSituType](https://github.com/Nanostring-Biostats/InSituType) against [GBmap](https://www.gbmap.org/), plus de novo clusters for off-reference tumour states |
| Reference build | `83_prep_insitutree_profiles.sh` | Named profile matrix and type hierarchy from the fit, checked to agree with each other |
| Full-cohort typing | `84` → `85b` → `85c` | [InSituTree](https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space) hierarchical typing of every cell against the fixed profiles, one job per slide |
| Write-back | `90_write_celltypes.sh` | Labels and posteriors onto the clustered AnnData |

Why the two-stage typing: InSituType's de novo EM does not scale to a full cohort (~7.5M cells), so the reference is fitted once on the anchor cohort. Typing every cell against fixed profiles is then independent per cell, which lets InSituTree run slide by slide in parallel.

Each stage reads and writes on UW Kopah object storage. The same pipeline types our glioblastoma, retina ([notes](pipeline/RETINA_TYPING.md)) and SORL1 ([notes](pipeline/SORL1_40DONOR_TYPING.md)) cohorts with study-specific references. Container recipes are in [`pipeline/containers/`](pipeline/containers/README.md), and reference profiles in [`pipeline/reference/`](pipeline/reference/README.md).

### Running on Hyak

```bash
cp pipeline/.env.example pipeline/.env     # fill in Kopah bucket and prefix
sbatch pipeline/slurm/10_flatfiles_to_anndata.sh
```

Each script's header documents its inputs, outputs and the next job to chain with `--dependency=afterok`. Scripts default to the preemptible `ckpt` partition; run jobs longer than a few hours on a dedicated partition so they are not requeued.

## Napari visualization

```mermaid
flowchart LR
    classDef data fill:#e8e1cc,stroke:#85754d,color:#32006e
    classDef step fill:#4b2e83,stroke:none,color:#ffffff
    classDef viewer fill:#ffc700,stroke:none,color:#32006e

    export[/"AtoMx export<br/>on S3"/]:::data
    stitch["Stitch slides<br/>on Fargate"]:::step
    out[/"Napari-ready<br/>slides on S3"/]:::data
    viewer["Napari on EC2<br/>or locally"]:::viewer
    labels[/"Cell types<br/>from Hyak"/]:::data

    export --> stitch --> out --> viewer
    labels -.-> viewer
```

```bash
# install mise once (bash: mise.run/bash), then restart your shell
curl https://mise.run/zsh | sh
# tools pinned in mise.toml (uv, AWS CLI, ty, Serena, pre-commit, commitizen) + git hooks;
# .mcp.json registers Serena with Claude Code
mise trust && mise install
# install, with the Napari GUI
uv sync --extra gui
# preview, then launch one Fargate task per slide
uv run python scripts/process-slides.py s3://bucket/study/ --whatif
uv run python scripts/process-slides.py s3://bucket/study/
```

The full guide is [`docs/napari.md`](docs/napari.md): carrying annotations into Napari, 3D segmentation, viewing on EC2 or your own machine, and infrastructure setup ([`fargate/FARGATE-SETUP.md`](fargate/FARGATE-SETUP.md)). Container images are published on [GHCR](https://github.com/UW-BRaIN-lab/cosmx-utilities/pkgs/container/cosmx-utilities).

## Tests

```bash
uv sync                 # installs the dev group (pytest, assertpy, testcontainers-floci)
uv run pytest           # scripts, pipeline, napari-cosmx-fork and S3 tests
```

The fork's GUI tests need Qt and need the `gui` extra plus the `gui-test` group (pytest-qt); without the `gui` extra (napari and Qt) they are not collected. They need a display or OpenGL, so on a headless Linux box run them under `xvfb-run -a`, as CI does (on macOS or a desktop, drop `xvfb-run -a`):

```bash
uv sync --extra gui --group gui-test
QT_QPA_PLATFORM=offscreen xvfb-run -a uv run pytest napari-cosmx-fork/src/napari_cosmx/_tests
```

Tests use [assertpy](https://github.com/assertpy/assertpy) (`assert_that(...)`), not bare `assert` statements; a pre-commit hook rejects bare asserts in test files. `pytest.raises` is fine. CI (`.github/workflows/tests.yml`) runs the plain suite, the worker image test (in its own job, which builds the image), the GUI tests and the pre-commit hooks on pull requests.

### S3 integration tests

The tests in `tests/s3` exercise the S3/Kopah code against [Floci](https://github.com/floci-io/floci), a local AWS emulator, started in a container by [Testcontainers](https://testcontainers.com/). `tests/fargate` checks the Fargate launcher (`scripts/process-slides.py`): most of its tests pin the ECS requests with botocore's Stubber and need no container, and the ones that read a slide from S3 use Floci too. The Floci tests carry the `container` marker and never reach real AWS or Kopah:

```bash
uv run pytest -m "container and not worker_image"    # only the container tests, without the worker image
```

They need a container runtime (Docker or Podman). Without one they are skipped with "no container runtime", so a plain `uv run pytest` stays green on machines without one, Hyak included. Set `COSMX_REQUIRE_CONTAINERS=1` to make a missing runtime fail instead of skip.

On macOS the local runtime is [Colima](https://github.com/abiosoft/colima):

```bash
mise use -g colima lima docker-cli
colima start --vm-type vz --cpu 4 --memory 8   # `colima stop` when done
```

Testcontainers also needs these two variables. They are per-machine settings, so put them in your global mise config (`~/.config/mise/config.toml`, under `[env]`), never in this repo:

```bash
DOCKER_HOST=unix://$HOME/.colima/default/docker.sock
TESTCONTAINERS_DOCKER_SOCKET_OVERRIDE=/var/run/docker.sock
```

In CI the `pytest` job uses the GitHub runner's own Docker daemon, with `COSMX_REQUIRE_CONTAINERS=1`. There is no Docker-in-Docker, and the workflow sets no `DOCKER_HOST`.

### Worker image test

`tests/fargate/test_worker_image.py` runs the headless worker image (the Dockerfile's `headless` target) against Floci, with the container command the Fargate launcher sends. The image is about 4 GB, so the test carries the `worker_image` marker and is deselected by default (`addopts` in `pyproject.toml`). Run it on its own; like the other `container` tests it needs a container runtime:

```bash
uv run pytest -m worker_image
```

It uses the image tagged `cosmx-utilities:worker-image-test` and builds it (for `linux/amd64`, emulated and slow on Apple Silicon) only when that tag is missing. An existing image is reused as it is, so after changing the Dockerfile, `scripts/` or `napari-cosmx-fork/`, delete the tag to force a rebuild:

```bash
docker rmi cosmx-utilities:worker-image-test
```

## Repository layout

```
pipeline/            Hyak cell-typing pipeline
  slurm/             one Slurm job per stage, numbered in run order
  python/  R/        the code each job runs
  containers/        Apptainer recipes
  reference/         reference profiles, type hierarchies, gene lists, FOV annotations
scripts/             Napari slide processing, metadata and plotting utilities
napari-cosmx-fork/   fork of napari-cosmx with headless stitching
fargate/  ec2/       AWS task definitions and viewer provisioning
docs/                guides
```

Environment-specific values (bucket names, AWS IDs) live in gitignored `.env` files; copy the matching `.env.example` to start.
