---
name: conventional-commits
description: Write git commit messages for cosmx-utilities in Conventional Commits 1.0.0 format, which the repo's commitizen commit-msg hook enforces. Use whenever composing a commit message, committing changes, amending a commit, or suggesting a message for someone else to use in this repository.
---

# Conventional Commits for cosmx-utilities

Every commit message in this repo follows [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/). A `commit-msg` hook runs [commitizen](https://commitizen-tools.github.io/commitizen/)'s `cz check` (configured in `.pre-commit-config.yaml` and `[tool.commitizen]` in `pyproject.toml`, installed by `mise install`) and rejects anything else, including headers over 72 characters. People can also run `cz commit` to be prompted for each part.

## Format

```
<type>(<scope>)<!>: <description>

[optional body]

[optional footers]
```

- **One line by default.** The header alone is the whole message unless the reason for the change is not obvious from the diff; then add a body after a blank line that says *why*, not *what*.
- **Header:** at most 72 characters (the hook enforces this), lowercase start, no trailing period. Describe the change as it affects the repo, e.g. `fix(72): keep de novo clusters when the anchor cohort has one patient`.
- **Scope** is optional but preferred; one scope, lowercase, no spaces (see below).
- **Footers** are git trailers (`Key: value`). A `Co-Authored-By:` trailer is fine and goes last.

## Types

Use only these types. The hook also accepts commitizen's `bump`, which is for release version bumps; this repo does not cut releases, so don't use it.

| Type | Use it for |
|---|---|
| `feat` | New capability: a pipeline stage, a script option, a Napari/AWS feature |
| `fix` | A bug fix in code, a Slurm script, a container recipe, or reference data |
| `docs` | Run books, methods notes, READMEs, docs/ only |
| `refactor` | Restructuring with no change in behaviour or outputs |
| `perf` | Faster or cheaper with the same outputs (e.g. resource sizing) |
| `test` | Adding or fixing tests (`scripts/tests/`, smoke tests) |
| `build` | Dependencies and builds: `pyproject.toml`, `uv.lock`, `Dockerfile`, `pipeline/containers/*.def` |
| `ci` | `.github/workflows/` |
| `chore` | Tooling and housekeeping: `mise.toml`, hooks, editor/agent config, `.gitignore` |
| `style` | Formatting only |
| `revert` | Reverting an earlier commit; quote its header in the description |

When reference data changes (profiles, hierarchies, gene lists, FOV annotations under `pipeline/reference/`), use `feat` for new content and `fix` for corrections.

## Scopes

Pick the narrowest one that covers the change:

- **A Slurm step:** its number, e.g. `72`, `85b`, `101` (matches `pipeline/slurm/NN_*.sh` and the code it runs).
- **A single script or module:** its name without extension, e.g. `process-slides`, `stitch-images`, `marker_heatmap`.
- **A study:** `gbm`, `retina`, `sorl1`, for study-specific run books or references.
- **An area:** `pipeline`, `reference`, `containers`, `napari`, `fork` (napari-cosmx-fork), `fargate`, `ec2`, `iam`, `scripts`, `docs`, `deps`, `dev` (local tooling).

Keep the Hyak pipeline, AWS and local tooling apart: a change that touches more than one usually wants more than one commit.

## Breaking changes

Mark changes that break someone's workflow with `!` after the type/scope **and** a `BREAKING CHANGE:` footer saying what to do. In this repo that includes: renamed or removed `.env` keys, changed S3/Kopah output prefixes or file layouts, changed AnnData column names that Napari metadata or downstream steps read, and changed CLI flags.

```
feat(fargate)!: write stitched output under napari-stitched/<study>/

BREAKING CHANGE: point ec2/start_ec2.py --s3 at the new prefix; old outputs are not moved.
```

## Examples

```
docs(sorl1): record the 40-donor rerun parameters in the run book
fix(87): skip slides with no typed cells instead of failing the array
build(containers): pin infercnvpy 0.6.0 in insitucnv.def
perf(process-slides): launch large-transcript slides at 16 vCPU / 120 GB
chore(dev): pin local tools in mise.toml and add Serena MCP with ty
```

## When the hook rejects a message

Fix the message and commit again (`git commit --edit --file=.git/COMMIT_EDITMSG` reuses the draft). To check a draft first, run `cz check -m "<message>"`. Never bypass the hook with `--no-verify`.

Merge, Revert, `fixup!`, `squash!` and `amend!` messages that git generates are skipped by the hook.
