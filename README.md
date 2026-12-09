# ECE 449 single-cell project

## Task 1 local import

Run from the Developer `Project/` directory. The project was tested with Python 3.13 on macOS.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -e .
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/prepare ingest --pilot-sample GSM2230757
.venv/bin/prepare ingest
.venv/bin/prepare verify
```

The import reads the existing archives in `data/restricted/`. The archive names,
original GEO URLs, layout, and required input hashes are in `configs/cohort.yaml`.
The archive date reflects the local files' creation date. The pilot writes and
reopens temporary files to verify the complete import path. The cohort command
publishes all three samples after the staged outputs pass validation.

| Path | Contents |
| --- | --- |
| `data/blind/<sample_id>/counts.h5ad` | Raw UMI counts in a CSR matrix, gene IDs, sample and source cell IDs, and barcode |
| `data/blind/manifest.tsv` | GEO source, archive and output SHA-256, output path, and dimensions |
| `data/restricted/reference_labels.tsv` | Author labels keyed by `sample_id` and `source_cell_id` for the evaluation custodian |

Give the blind analysis environment only `data/blind/` and its analysis tools.
Keep the original archives and the evaluation TSV in the custodian's environment.
The verification command is for the custodian because it compares blind keys
against the evaluation table. Import and verification emit validation summaries.
