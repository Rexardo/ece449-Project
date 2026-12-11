---
name: ece449-analysis-review
description: Run and verify the ECE 449 blind annotation and PCA–Harmony comparison with analyze annotate and analyze integrate.
---

# Analysis review

## Inputs

Use the verified Task 2 analysis.h5ad and its sibling manifest, plus the frozen annotation, marker, and integration configs. Keep the Task 3 predictions, class definitions, and run manifest together for integration.

## Run and verify

1. From the repository root run .venv/bin/analyze annotate --input H5AD --run-id ANNOTATION_ID. In a Task 5 workspace use its scripts/task5.py step annotate with the frozen Python. Confirm unique composite keys, one prediction per input cell, defined labels, and an explanation for each Unknown.
2. Run .venv/bin/analyze integrate --input H5AD --predictions PREDICTIONS --class-definitions CLASS_DEFINITIONS --run-id INTEGRATION_ID. In Task 5 use scripts/task5.py step integrate. Confirm both upstream manifests match, keys and row order are aligned, and the full expression and count layers are preserved.
3. Verify X_pca and X_harmony have 30 columns and X_umap_pca and X_umap_harmony have 2 columns, with finite values and one row per cell. Review the two UMAP figures and review_cases.tsv. For Task 5 use scripts/task5.py finish to validate the cross-stage handoff and seal the run manifest.
4. Pass the prediction and class tables, integrations and configs, checksums, and case-review table to Task 6. Use blind predictions for display and case review during these steps.

## Recoverable problems

Stop at the first provenance, key, or alignment error and record the evidence. Use the declared upstream artifact and class definitions to resolve input selection. Keep a blank annotation runner-up when only one candidate qualified. Record parameter changes in a separate exploratory run and preserve the frozen comparison.
