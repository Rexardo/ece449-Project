---
name: ece449-sample-preparation
description: Build and validate the ECE 449 three-donor analysis H5AD from the blind Task 1 manifest and count matrices with prepare build.
---

# Sample preparation

## Inputs

Use data/blind/manifest.tsv, its three counts.h5ad files, and configs/qc.yaml from the working project root. Verify the manifest accessions, count-file paths, and SHA-256 values. For Task 5, work in the staged comparison workspace and use the protocol snapshot there.

## Run and verify

1. For a regular build, run .venv/bin/prepare build --run-id RUN_ID from the repository root with an unused ID. For Task 5, run the workspace's scripts/task5.py step build with the frozen Python interpreter. This logs the same prepare build CLI.
2. Check the stage run_manifest.json and the H5AD, QC cell and donor summaries, gene alignment, QC plots, and configuration snapshot. The frozen comparison expects 1,929, 1,712 and 3,588 retained cells for GSM2230757, GSM2230758 and GSM2230759, respectively.
3. Verify that the QC pass keys equal the H5AD sample_id and source_cell_id pairs, that all three donors remain, and that X and the original counts layer share axes. Hand off the verified analysis.h5ad and sibling manifest together.

## Recoverable problems

For a path, hash, or QC mismatch, preserve the log and report the failing check. Restore only the verified blind inputs or frozen configuration in the designated workspace. Keep the published run for diagnosis and use a new ID if a full rerun is necessary. Request a blind handoff from the custodian if the source files are missing.
