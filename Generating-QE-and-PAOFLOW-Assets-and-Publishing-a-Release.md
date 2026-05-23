## Overview

PAOFLOW QE integration tests rely on two separate asset bundles:

- **QE assets**: a compressed archive of trimmed Quantum ESPRESSO *.save directories.
- **PAOFLOW assets**: a compressed archive of PAOFLOW Reference outputs used by the tests for comparison.

The current workflow in the repository is:

1. Run QE and/or PAOFLOW to generate raw outputs.
2. Package those outputs into:
   - qe_assets.tar.gz
   - paoflow_assets.tar.gz
3. Publish both archives, plus a SHA256SUMS file, as a GitHub release.
4. Point CI to that release and its checksums.

This page documents the workflow currently implemented under .github/assets_generation/qe.

---

## What Each Asset Contains

### QE assets

The QE archive contains trimmed *.save directories collected from jobs under examples/qe_examples.

These folders are required by the QE integration tests because PAOFLOW reads QE-generated saved data during test execution.

### PAOFLOW assets

The PAOFLOW archive contains Reference folders built from PAOFLOW outputs staged from the QE integration test jobs under tests/integration/qe.

These Reference outputs are what the tests compare against when validating PAOFLOW behavior in CI.

---

## Scripts Involved

The current QE asset workflow is driven by these scripts:

- .github/assets_generation/qe/create_assets.sh
  Generates raw QE and PAOFLOW outputs.

- .github/assets_generation/qe/build_tar.sh
  Packages the generated outputs into release-ready tarballs.

- .github/assets_generation/qe/build_assets.py
  Helper used internally to package QE *.save directories.

- .github/assets_generation/qe/submit.sh
  SLURM wrapper for running the asset-generation flow on HPC.

- .github/assets_generation/qe/upload_release_assets.sh
  Creates a GitHub release containing the generated archives and checksums.

---

## Prerequisites

Before generating assets, make sure the following are available.

### Required software

- A working Python environment with PAOFLOW installed
- Quantum ESPRESSO executables:
  - pw.x
  - projwfc.x
  - epsilon.x
- tar and sha256sum
- GitHub CLI, if you want to publish a release:
  - gh auth login must already be completed

### Useful environment variables

The generation scripts support these environment variables:

- QE_BIN
  Directory containing pw.x, projwfc.x, and epsilon.x

- PW_EXEC
  Full path to pw.x, if you want to override QE_BIN

- PP_EXEC
  Full path to projwfc.x

- EPSILON_EXEC
  Full path to epsilon.x

- PARALLEL_EXEC
  Command prefix used to launch QE in parallel, for example:
  - mpirun -np 8
  - srun -n 8

- PYTHON_EXEC
  Python interpreter used to run PAOFLOW jobs

- PAOFLOW_TEST_STAGING_DIR
  Where staged PAOFLOW test outputs are written before packaging

### Important current-code caveats

- upload_release_assets.sh currently hardcodes:
  - the repository name: marcobn/PAOFLOW
  - the asset directory path inside one specific local checkout

  If your clone lives somewhere else, edit that script first or run the equivalent gh release create command manually.

- submit.sh currently hardcodes:
  - MINICONDA_PATH
  - a conda environment name
  - a default QE_BIN path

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

- QE *.save folders are created or updated under examples/qe_examples
- staged PAOFLOW outputs are written under:
  tests/integration/qe/_assets/staging

### Default behavior and an easy mistake to avoid

The behavior of create_assets.sh depends on how it is called:

- If you pass no mode flags at all, it runs:
  - QE generation
  - PAOFLOW example generation
  - PAOFLOW test staging

- If you pass --all, it runs only:
  - QE generation
  - PAOFLOW test staging

That means --all does **not** build in-place Reference folders under the example directories. If you want those too, either:

- run create_assets.sh with no mode flags, or
- add --paoflow-examples explicitly

Example:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --qe --paoflow-examples --paoflow-test

### Running only selected examples

You can limit the run to specific examples:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all --examples example01,example02

You can also pass example names as positional arguments:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all example01 example02

### Skipping QE when .save already exists

If you already have QE results and only want to reuse them:

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all --skip-qe-if-save-exists

### Running QE in parallel

The script supports PARALLEL_EXEC. Examples:

    PARALLEL_EXEC="mpirun -np 8" QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all

or

    PARALLEL_EXEC="srun -n 8" QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all

### Logs

The script writes logs under:

- examples/qe_examples/logs/create_assets.log
- examples/qe_examples/logs/qe.log
- examples/qe_examples/logs/paoflow_examples.log
- examples/qe_examples/logs/paoflow_test.log

### Output trimming

After QE finishes, the workflow trims the *.save directories to keep only the files PAOFLOW needs. This is important because it keeps the release asset size manageable.

For some examples, wavefunction files are preserved intentionally.

---

## 2. Package the Release Archives

Once the raw outputs exist, build the tarballs:

    .github/assets_generation/qe/build_tar.sh --all

By default, this creates:

- .github/assets_generation/qe/_assets/qe_assets.tar.gz
- .github/assets_generation/qe/_assets/paoflow_assets.tar.gz

### What build_tar.sh does

- QE archive:
  packages *.save directories from examples/qe_examples into qe_assets.tar.gz

- PAOFLOW archive:
  packages staged test outputs from tests/integration/qe/_assets/staging into Reference folders inside paoflow_assets.tar.gz

### Build only one asset type

QE only:

    .github/assets_generation/qe/build_tar.sh --qe

PAOFLOW test assets only:

    .github/assets_generation/qe/build_tar.sh --paoflow-test

### Limit packaging to specific examples

    .github/assets_generation/qe/build_tar.sh --all --examples example01,example02

### Write the tarballs to custom paths

    .github/assets_generation/qe/build_tar.sh \
        --qe-assets-out /tmp/qe_assets.tar.gz \
        --paoflow-assets-out /tmp/paoflow_assets.tar.gz

### Clean staged PAOFLOW outputs after packaging

If you want the staging area removed after paoflow_assets.tar.gz is created successfully:

    .github/assets_generation/qe/build_tar.sh --paoflow-test --clean-paoflow-test-staging

This only removes staging content for the selected examples.

---

## 3. Validate the Archives Locally Before Publishing

Before creating a release, it is a good idea to run the QE integration tests locally against the generated tarballs:

    pytest -q tests/integration/qe/test_qe_examples.py \
        --qe-assets-archive .github/assets_generation/qe/_assets/qe_assets.tar.gz \
        --reference-assets-archive .github/assets_generation/qe/_assets/paoflow_assets.tar.gz

By default, the tests overlay the assets into a sandbox using symlinks. If you want to force file copies instead:

    pytest -q tests/integration/qe/test_qe_examples.py \
        --qe-assets-archive .github/assets_generation/qe/_assets/qe_assets.tar.gz \
        --reference-assets-archive .github/assets_generation/qe/_assets/paoflow_assets.tar.gz \
        --qe-assets-link copy

### How CI uses these assets

The tests do not run QE during CI.

Instead, they:

1. download or open the asset archives
2. extract them into a cache
3. overlay QE savedirs and PAOFLOW Reference data into a temporary sandbox
4. run PAOFLOW only
5. compare generated output against the Reference data

The extracted asset cache lives under:

- ~/.cache/paoflow/qe-assets
- or XDG_CACHE_HOME/paoflow/qe-assets, if XDG_CACHE_HOME is set

---

## 4. Publish a GitHub Release

After local validation passes, publish the two tarballs as a release.

### Option A: Use the helper script

The repository includes:

    .github/assets_generation/qe/upload_release_assets.sh

Example:

    .github/assets_generation/qe/upload_release_assets.sh integration-assets-v2

This script:

1. checks that qe_assets.tar.gz exists
2. checks that paoflow_assets.tar.gz exists
3. generates SHA256SUMS
4. runs gh release create
5. uploads:
   - qe_assets.tar.gz
   - paoflow_assets.tar.gz
   - SHA256SUMS

### Important note about the helper script

At the moment, upload_release_assets.sh uses a hardcoded local asset directory and a hardcoded repository name.

If your checkout path or target repository differs, either edit the script or use the manual command below.

### Option B: Run the release command manually

From the asset directory:

    cd .github/assets_generation/qe/_assets
    sha256sum qe_assets.tar.gz paoflow_assets.tar.gz > SHA256SUMS
    gh release create integration-assets-v2 \
        qe_assets.tar.gz \
        paoflow_assets.tar.gz \
        SHA256SUMS \
        --repo marcobn/PAOFLOW \
        --title integration-assets-v2 \
        --notes "Integration test assets"

### Release naming

The current CI configuration points to a release tag named:

- integration-assets-v1

If you are publishing updated assets, use a new tag such as:

- integration-assets-v2
- integration-assets-2026-05
- qe-assets-<date>

Using a new tag is safer than trying to reuse an existing one.

---

## 5. Update CI to Use the New Release

Publishing the release is not the final step.

The CI workflow is pinned to a specific asset version, URLs, and SHA256 checksums. After publishing a new release, update the integration test environment in .github/workflows/ci.yaml.

### Values that must be updated

- PAOFLOW_QE_ASSET_VERSION
- PAOFLOW_REFERENCE_ASSET_VERSION
- PAOFLOW_QE_ASSET_URL
- PAOFLOW_REFERENCE_ASSET_URL
- PAOFLOW_QE_ASSET_SHA256
- PAOFLOW_REFERENCE_ASSET_SHA256

### Example

If you created a release called integration-assets-v2, update CI to use:

- version: integration-assets-v2
- QE URL:
  https://github.com/marcobn/PAOFLOW/releases/download/integration-assets-v2/qe_assets.tar.gz
- PAOFLOW URL:
  https://github.com/marcobn/PAOFLOW/releases/download/integration-assets-v2/paoflow_assets.tar.gz
- SHA256 values:
  copy them from the generated SHA256SUMS file

### Why this step matters

If CI still points to the old release or old checksums, the integration-tests job will continue to download the previous assets or fail checksum verification.

---

## HPC / SLURM Workflow

The repository also provides a SLURM wrapper:

    .github/assets_generation/qe/submit.sh

It currently does the following:

1. activates a conda environment
2. sets QE_BIN and PARALLEL_EXEC
3. runs:
   - create_assets.sh --all
   - build_tar.sh --all

This is useful for large QE runs on a cluster, but you should edit the environment-specific values at the top of the script before using it elsewhere.

---

## Failure Behavior and Recovery

The current scripts are designed to keep successful outputs even if some jobs fail.

### create_assets.sh

If some jobs fail:

- successful outputs are kept
- the script exits nonzero at the end

### build_tar.sh

If no usable QE *.save folders exist:

- qe_assets.tar.gz is not created
- the script exits with failure

If no staged PAOFLOW outputs exist:

- paoflow_assets.tar.gz is not created
- the script exits with failure

### submit.sh

The SLURM wrapper is intended to still run packaging after generation so that successful staged jobs can still be turned into tarballs when possible.

---

## Maintainer Checklist

Use this checklist when refreshing QE integration assets:

1. Run create_assets.sh to generate QE savedirs and staged PAOFLOW outputs.
2. Run build_tar.sh to create qe_assets.tar.gz and paoflow_assets.tar.gz.
3. Run the QE integration tests locally against both archives.
4. Generate SHA256SUMS and publish a GitHub release.
5. Update ci.yaml with the new release tag, URLs, and checksums.
6. Open a pull request with the CI update.

---

## Quick Commands

### Full local workflow

    QE_BIN=/path/to/qe/bin .github/assets_generation/qe/create_assets.sh --all
    .github/assets_generation/qe/build_tar.sh --all
    pytest -q tests/integration/qe/test_qe_examples.py \
        --qe-assets-archive .github/assets_generation/qe/_assets/qe_assets.tar.gz \
        --reference-assets-archive .github/assets_generation/qe/_assets/paoflow_assets.tar.gz
    .github/assets_generation/qe/upload_release_assets.sh integration-assets-v2

### Full HPC-oriented workflow

    sbatch .github/assets_generation/qe/submit.sh

---

## Summary

The current QE integration asset workflow in PAOFLOW is intentionally split into three stages:

- generate raw QE and PAOFLOW outputs
- package them into stable archives
- publish those archives as a GitHub release consumed by CI

If you follow that sequence and remember to update ci.yaml after every new release, the QE integration tests will remain reproducible and lightweight in GitHub Actions.