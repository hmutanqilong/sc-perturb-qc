# Repository Tidy-Up Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Reorganize this QC project into a GitHub-ready research repository with bundled raw data, clean top-level structure, updated docs, and runnable CLI/R examples.

**Architecture:** Keep the current QC code and outputs intact, but move dataset directories under a single `data/` root, keep generated artifacts under `outputs/`, and make the repository self-explanatory from the top-level `README.md`. Update docs and examples so every path and command matches the published layout.

**Tech Stack:** R, shell utilities, Markdown documentation, `apply_patch` for tracked file edits

---

### Task 1: Audit current repository references

**Files:**
- Modify: `docs/plans/2026-03-14-rpe1-meta-qc-workflow.md`
- Modify: `docs/plans/2026-03-14-qc-pipeline-refactor-plan.md`

**Step 1: Find hard-coded dataset paths**

Run: `rg -n "RPE1/|HepG2/|outputs/" docs scripts R tests`

Expected: a list of files that must be updated after the directory tidy-up.

**Step 2: Record the final target layout**

Target layout:
- `data/RPE1/...`
- `data/HepG2/...`
- `R/...`
- `scripts/...`
- `tests/...`
- `docs/...`
- `outputs/...`
- `README.md`
- `.gitignore`

**Step 3: Commit**

```bash
git add docs/plans/2026-03-15-repository-tidy-implementation.md
git commit -m "docs: add repository tidy-up implementation plan"
```

### Task 2: Reorganize bundled data directories

**Files:**
- Move: `RPE1/` -> `data/RPE1/`
- Move: `HepG2/` -> `data/HepG2/`

**Step 1: Create the shared data root**

Run: `mkdir -p data`

Expected: `data/` exists.

**Step 2: Move the two bundled datasets**

Run:

```bash
mv RPE1 data/RPE1
mv HepG2 data/HepG2
```

Expected: dataset TSVs now live under `data/RPE1/` and `data/HepG2/`.

**Step 3: Verify moved paths**

Run: `find data -maxdepth 2 -type f | sort`

Expected: the four metadata TSV files are present under `data/`.

### Task 3: Update path references in code and docs

**Files:**
- Modify: `scripts/rpe1_meta_qc_report.R`
- Modify: `docs/plans/2026-03-14-rpe1-meta-qc-workflow.md`
- Modify: `docs/plans/2026-03-14-qc-pipeline-refactor-plan.md`

**Step 1: Update default CLI paths**

Change the script defaults so the built-in dataset paths point to:
- `data/RPE1/...`
- not the old root-level dataset paths.

**Step 2: Update docs**

Update every example and narrative path in the existing docs so they match the new `data/` layout and current final behavior.

**Step 3: Run a quick grep check**

Run: `rg -n "(^|[^a-zA-Z])RPE1/|(^|[^a-zA-Z])HepG2/" docs scripts README.md`

Expected: no stale root-level dataset paths remain.

### Task 4: Add top-level repository guidance

**Files:**
- Create: `README.md`
- Create: `.gitignore`

**Step 1: Write `README.md`**

Include:
- project purpose
- directory layout
- bundled datasets
- required R packages
- minimal CLI example for RPE1
- minimal CLI example for HepG2
- minimal R example for RPE1
- minimal R example for HepG2
- note that target-level outputs are intentionally disabled

**Step 2: Write `.gitignore`**

Keep repository artifacts clean while preserving tracked outputs. Ignore at least:
- `.Rhistory`
- `.RData`
- `.Rproj.user/`
- temporary files such as `*.tmp`, `*.log`, `*.bak`, `.DS_Store`

Do not ignore `outputs/`, because it is part of the shared example results.

### Task 5: Add runnable example scripts

**Files:**
- Create: `scripts/examples/run_rpe1_qc.R`
- Create: `scripts/examples/run_hepg2_qc.R`

**Step 1: Add an R example for RPE1**

Create a script that sources `R/rpe1_meta_qc_utils.R` and runs `run_meta_qc()` on the bundled RPE1 metadata with `dataset_label = "RPE1"`.

**Step 2: Add an R example for HepG2**

Create a script that sources `R/rpe1_meta_qc_utils.R` and runs `run_meta_qc()` on the bundled HepG2 metadata with `dataset_label = "HepG2"` and the minimal explicit column mappings used for HepG2.

**Step 3: Keep examples minimal**

Do not duplicate the full implementation. These scripts should be concise usage examples.

### Task 6: Verify the GitHub-ready layout

**Files:**
- Test: `tests/testthat.R`

**Step 1: Run tests**

Run: `Rscript tests/testthat.R`

Expected: all tests pass.

**Step 2: Verify top-level structure**

Run:

```bash
find . -maxdepth 2 -type d | sort
find . -maxdepth 2 -type f | sort
```

Expected: repository has the intended top-level structure and the new example files.

**Step 3: Smoke-check the README commands**

Verify that the commands shown in `README.md` reference existing files and directories under `data/`, `scripts/`, and `outputs/`.

**Step 4: Commit**

```bash
git add README.md .gitignore data docs scripts tests
git commit -m "chore: organize repository for GitHub publication"
```
