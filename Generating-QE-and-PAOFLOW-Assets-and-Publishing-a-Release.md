## Overview

PAOFLOW QE integration tests rely on one combined archive:

- `qe_test_assets.tar.gz`

That archive contains:

- trimmed Quantum ESPRESSO `*.save` directories
- PAOFLOW `Reference/` outputs used for regression comparison
- required `BASIS/` directories for the internal-basis examples

The current workflow implemented under `.github/assets_generation/qe` is:

1. Run QE and/or PAOFLOW to generate raw outputs.
2. Package those outputs into `qe_test_assets.tar.gz`.
3. Publish the archive plus `qe_SHA256SUMS` as a GitHub release.
4. Point CI to the release URL and checksum.

---

## What the Archive Contains

### QE savedirs

The archive contains trimmed `*.save` directories collected from jobs under `examples/qe_examples`.

These are required because PAOFLOW reads QE-generated saved data during test execution.

### Reference outputs

The archive contains `Reference/` directories built from PAOFLOW outputs staged from the QE integration test jobs under `tests/integration/qe/_assets/staging`.

These files are what the tests compare against when validating PAOFLOW behavior in CI.

### BASIS directories

The archive also contains required `BASIS/<species>/` directories for examples that use internal basis data.

At the moment, those species are derived from the current builder logic in `.github/assets_generation/qe/build_assets.py`.

---

## Scripts Involved

The current QE asset workflow is driven by these scripts:

- `.github/assets_generation/qe/create_assets.sh`
  Generates raw QE and PAOFLOW outputs.

- `.github/assets_generation/qe/build_tar.sh`
  Packages generated outputs into `qe_test_assets.tar.gz`.
  Also supports `--repack` to rebuild the tarball from an unpacked copy under `.github/assets_generation/qe/_assets`.

- `.github/assets_generation/qe/build_assets.py`
  Helper used internally by `build_tar.sh` to package `*.save`, `Reference/`, and `BASIS/` data.

- `.github/assets_generation/qe/submit.sh`
  SLURM wrapper for running the asset-generation flow on HPC.

- `.github/assets_generation/qe/upload_release_assets.sh`
  Uploads `qe_test_assets.tar.gz` and `qe_SHA256SUMS` to a GitHub release.

---

## Prerequisites

Before generating assets, make sure the following are available.

### Required software

- A working Python environment with PAOFLOW installed
- Quantum ESPRESSO executables:
  - `pw.x`
  - `projwfc.x`
  - `epsilon.x`
- `tar` and `sha256sum`
- GitHub CLI, if you want to publish a release:
  - `gh auth login` must already be completed

### Useful environment variables

The generation scripts support these environment variables:

- `QE_BIN`
  Directory containing `pw.x`, `projwfc.x`, and `epsilon.x`

- `PW_EXEC`
  Full path to `pw.x`, if you want to override `QE_BIN`

- `PP_EXEC`
  Full path to `projwfc.x`

- `EPSILON_EXEC`
  Full path to `epsilon.x`

- `PARALLEL_EXEC`
  Command prefix used to launch QE in parallel, for example:
  - `mpirun -np 8`
  - `srun -n 8`

- `PYTHON_EXEC`
  Python interpreter used to run PAOFLOW jobs and the asset builder

- `PAOFLOW_TEST_STAGING_DIR`
  Where staged PAOFLOW test outputs are written before packaging

- `QE_TEST_ASSETS_OUT`
  Optional output path for the combined archive

- `ASSET_DIR`
  Optional asset directory override for `upload_release_assets.sh`

- `REPO`
  Optional `OWNER/REPO` override for `upload_release_assets.sh`

### Important current-code caveats

- `submit.sh` still hardcodes environment-specific values such as:
  - `MINICONDA_PATH`
  - a conda environment name
  - a default `QE_BIN` path

  You should customize those values before using it on another machine or cluster.

---

## Recommended End-to-End Workflow

## 1. Generate Raw QE and PAOFLOW Outputs

From the repository root, run:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all

This does two things:

- runs QE on the selected example jobs
- runs PAOFLOW on the QE integration test jobs and stages their outputs

### What gets created

After a successful run:

- QE `*.save` folders are created or updated under `examples/qe_examples`
- staged PAOFLOW outputs are written under:
  `tests/integration/qe/_assets/staging`

### Default behavior and an easy mistake to avoid

The behavior of `create_assets.sh` depends on how it is called:

- If you pass no mode flags at all, it runs:
  - QE generation
  - PAOFLOW example generation
  - PAOFLOW test staging

- If you pass `--all`, it runs only:
  - QE generation
  - PAOFLOW test staging

That means `--all` does **not** build in-place `Reference/` folders under the example directories. If you want those too, either:

- run `create_assets.sh` with no mode flags, or
- add `--paoflow-examples` explicitly

Example:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --qe --paoflow-examples --paoflow-test

### Running only selected examples

You can limit the run to specific examples:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all --examples example01,example02

You can also pass example names as positional arguments:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all example01 example02

### Skipping QE when `.save` already exists

If you already have QE results and only want to reuse them:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all --skip-qe-if-save-exists

### Running QE in parallel

The script supports `PARALLEL_EXEC`. Examples:

    PARALLEL_EXEC="mpirun -np 8" QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all

or

    PARALLEL_EXEC="srun -n 8" QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all

### Logs

The script writes logs under:

- `examples/qe_examples/logs/create_assets.log`
- `examples/qe_examples/logs/qe.log`
- `examples/qe_examples/logs/paoflow_examples.log`
- `examples/qe_examples/logs/paoflow_test.log`

### Output trimming

After QE finishes, the workflow trims the `*.save` directories to keep only the files PAOFLOW needs. This keeps the release asset size manageable.

For some examples, wavefunction files are preserved intentionally.

---

## 2. Package the Combined Archive

Once the raw outputs exist, build the archive:

    .github/assets_generation/qe/build_tar.sh --all

By default, this creates:

- `.github/assets_generation/qe/_assets/qe_test_assets.tar.gz`

### What `build_tar.sh` does

- packages `*.save` directories from `examples/qe_examples`
- packages staged test outputs from `tests/integration/qe/_assets/staging` into `Reference/` directories in the archive
- packages required `BASIS/` content

### Limit packaging to specific examples

    .github/assets_generation/qe/build_tar.sh --all --examples example01,example02

### Write the archive to a custom path

    .github/assets_generation/qe/build_tar.sh \
        --assets-out /tmp/qe_test_assets.tar.gz

### Clean staged PAOFLOW outputs after packaging

If you want the staging area removed after a successful build:

    .github/assets_generation/qe/build_tar.sh --qe-test --clean-paoflow-test-staging

This only removes staging content for the selected examples.

---

## 3. Update Existing Assets Without Rerunning Every Example

If you only need to update part of the existing release assets, you do **not** need to rerun the full QE and PAOFLOW workflow for every example.

Instead, you can unpack the current archive, replace only the files or directories you want to refresh, and repack it.

### Step 1: Download and unpack the current archive

Download the current assets from PAOFLOW Releases (https://github.com/marcobn/PAOFLOW/releases). Place the `qe_test_assets.tar.gz` under:

    .github/assets_generation/qe/_assets/

Then unpack it using

    tar -xvf .github/assets_generation/qe/_assets/qe_test_assets.tar.gz

so that the asset tree looks like this:

    .github/assets_generation/qe/_assets/
      BASIS/
      example01/
      example02/
      ...

The unpacked tree should contain archive content directly under `_assets`, not inside an extra top-level folder.

### Step 2: Replace only the content you want to update

Copy your updated files into the matching archive paths under `_assets`.

Common cases:

- update one job's `Reference/` directory
- replace one `*.save` directory
- update one required `BASIS/<species>/` directory

Examples:

    cp -a /path/to/new/Reference .github/assets_generation/qe/_assets/example10/qe-soc/

    cp -a /path/to/new/silicon.save .github/assets_generation/qe/_assets/example01/

Do not worry about unrelated files already present in `_assets` such as old tarballs, checksum files, or scratch notes. The repack path ignores those.

### Step 3: Repack the archive

From `.github/assets_generation/qe`, run:

    ./build_tar.sh --repack

In repack mode, the builder includes only recognized archive content:

- `example*/.../*.save`
- `example*/.../Reference/`
- required `BASIS/<species>/`

Other items in `_assets` are ignored.

---

## 4. Publish a GitHub Release

After local validation passes, publish the archive as a release.

### Use the helper script

The repository includes:

    .github/assets_generation/qe/upload_release_assets.sh

Example:

    .github/assets_generation/qe/upload_release_assets.sh integration-assets-v2

This script:

1. checks that `qe_test_assets.tar.gz` exists
2. regenerates `qe_SHA256SUMS`
3. creates the release if it does not exist
4. uploads:
   - `qe_test_assets.tar.gz`
   - `qe_SHA256SUMS`

### Release naming

The current CI configuration points to a release tag named:

- `integration-assets-v1`

If you are publishing updated assets, use a new tag such as:

- `integration-assets-v2`
- `integration-assets-2026-06`
- `qe-assets-<date>`

Using a new tag is safer than reusing an existing one.

---

## 5. Update CI to Use the New Release

Publishing the release is not the final step.

The CI workflow is pinned to a specific asset version, URL, and SHA256 checksum. After publishing a new release, update the integration test environment in `.github/workflows/ci.yaml`.

### Values that must be updated

- `PAOFLOW_QE_TEST_ASSET_VERSION`
- `PAOFLOW_QE_TEST_ASSET_URL`
- `PAOFLOW_QE_TEST_ASSET_SHA256`

### Example

If you created a release called `integration-assets-v2`, update CI to use:

- version: `integration-assets-v2`
- URL:
  `https://github.com/marcobn/PAOFLOW/releases/download/integration-assets-v2/qe_test_assets.tar.gz`
- SHA256:
  copy it from `qe_SHA256SUMS`

### Why this step matters

If CI still points to the old release or old checksum, the QE integration job will continue to download the previous assets or fail checksum verification.

---

## HPC / SLURM Workflow

The repository also provides a SLURM wrapper:

    .github/assets_generation/qe/submit.sh

It currently does the following:

1. activates a conda environment
2. sets `QE_BIN` and `PARALLEL_EXEC`
3. runs:
   - `create_assets.sh --all`
   - `build_tar.sh --all`

This is useful for large QE runs on a cluster, but you should edit the environment-specific values at the top of the script before using it elsewhere.

---

## Failure Behavior and Recovery

The current scripts are designed to keep successful outputs even if some jobs fail.

### `create_assets.sh`

If some jobs fail:

- successful outputs are kept
- the script exits nonzero at the end

### `build_tar.sh`

If no usable `*.save` folders or staged `Reference/` outputs exist for the selected build:

- `qe_test_assets.tar.gz` is not created
- the script exits with failure

In `--repack` mode, the same failure applies if the unpacked `_assets` tree does not contain recognized payload directories.

### `submit.sh`

The SLURM wrapper still runs packaging after generation so that successful staged jobs can still be turned into a tarball when possible.

---

## Maintainer Checklist

Use this checklist when refreshing QE integration assets:

1. Run `create_assets.sh` to generate QE savedirs and staged PAOFLOW outputs.
2. Run `build_tar.sh` to create `qe_test_assets.tar.gz`.
3. Run the QE integration tests locally against the archive.
4. Generate `qe_SHA256SUMS` and publish a GitHub release.
5. Update `ci.yaml` with the new release tag, URL, and checksum.
6. Open a pull request with the CI update.

If you are only patching existing assets, replace steps 1 and 2 with the repack flow from the previous section.

---

## Summary

The current QE integration asset workflow in PAOFLOW is intentionally split into three stages:

- generate raw QE and PAOFLOW outputs when needed
- package or repack them into one stable archive
- publish that archive as a GitHub release consumed by CI

If you follow that sequence and remember to update `ci.yaml` after every new release, the QE integration tests remain reproducible and lightweight in GitHub Actions.
