# QC Pipeline Refactor Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Refactor the QC report into a reusable R function with a stable command-line entrypoint, while making the custom axis logic adaptive to data ranges.

**Architecture:** Keep plotting utilities in `R/rpe1_meta_qc_utils.R`, add a user-facing orchestration function that reads metadata, computes summaries, writes outputs, and returns a structured result, and make the existing CLI script a thin wrapper around that function. Adaptive axis behavior should be centralized in helper functions rather than hard-coded in individual plotting calls.

**Tech Stack:** Base R, `readr`, `dplyr`, `ggplot2`, `patchwork`, `testthat`

> **Current repository note:** the published repository now stores bundled datasets under `data/RPE1/` and `data/HepG2/`. Final outputs intentionally exclude `perturbation_target_qc_overview` and target-level tables.

---

### Task 1: Add failing tests for the public pipeline API

**Files:**
- Modify: `tests/testthat/test-rpe1-meta-qc.R`
- Test: `tests/testthat.R`

**Step 1: Write the failing test**
- Add tests for a new pipeline entrypoint that accepts `cell_meta_path`, `gene_meta_path`, and `outdir`.
- Add tests that verify the pipeline returns plot paths and summary tables.

**Step 2: Run test to verify it fails**
- Run: `Rscript tests/testthat.R`
- Expected: fail because the public pipeline function does not exist yet.

### Task 2: Add failing tests for adaptive axis helpers

**Files:**
- Modify: `tests/testthat/test-rpe1-meta-qc.R`
- Modify: `R/rpe1_meta_qc_utils.R`

**Step 1: Write the failing test**
- Add tests for helper logic that computes adaptive tail thresholds and adaptive break vectors.
- Cover the current guide-level compressed X axis and feature-gene inset compressed Y axis.

**Step 2: Run test to verify it fails**
- Run: `Rscript tests/testthat.R`
- Expected: fail because helper functions or return metadata do not exist yet.

### Task 3: Implement the pipeline function

**Files:**
- Modify: `R/rpe1_meta_qc_utils.R`
- Modify: `scripts/rpe1_meta_qc_report.R`

**Step 1: Write minimal implementation**
- Add a top-level `run_rpe1_meta_qc()` function that:
  - validates inputs
  - reads metadata
  - prepares summaries
  - writes tables
  - saves plots
  - returns a named list with `summaries`, `outliers`, `plot_paths`, `table_paths`, and `runtime_info`
- Change `scripts/rpe1_meta_qc_report.R` to call this function after parsing CLI arguments.

**Step 2: Run tests**
- Run: `Rscript tests/testthat.R`
- Expected: all pipeline tests pass.

### Task 4: Replace hard-coded custom axis values with adaptive helpers

**Files:**
- Modify: `R/rpe1_meta_qc_utils.R`

**Step 1: Write minimal implementation**
- Centralize axis-tail compression rules into reusable helpers.
- Keep existing default behavior, but derive thresholds and break vectors from the data.
- Preserve the current visual intent:
  - guide-level scatter compresses the high-coverage X tail
  - feature-gene inset compresses the high `variance / mean` Y tail

**Step 2: Run tests**
- Run: `Rscript tests/testthat.R`
- Expected: all adaptive-axis tests pass.

### Task 5: Verify the CLI and generated outputs

**Files:**
- Modify: `docs/plans/2026-03-14-rpe1-meta-qc-workflow.md`
- Test outputs: `outputs/rpe1_qc/`

**Step 1: Run the full report**
- Run: `Rscript scripts/rpe1_meta_qc_report.R`
- Expected: updated PNG/PDF outputs and tables are regenerated.

**Step 2: Check the final artifacts**
- Confirm the main outputs exist:
  - `cell_qc_overview`
  - `gem_group_qc_overview`
  - `guide_qc_overview`
  - `feature_gene_qc_overview`

**Step 3: Update workflow notes**
- Sync the markdown workflow description with the refactored pipeline and adaptive axis behavior.
