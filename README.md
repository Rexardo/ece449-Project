# ECE 449 single-cell project

## Project tasks

Start with the [task roadmap](tasks/README.md) for the seven phases, handoffs,
and acceptance checks. Tasks 1–5 have been implemented and verified locally.
See [Task 4 cross-donor integration](#task-4-cross-donor-integration) for
the PCA and Harmony handoff.

## Branches

| Branch | Suggested local checkout | Purpose |
| --- | --- | --- |
| `main` | `Project/main/` | Shared project code, task guides, and the formal Task 5 protocol. Start here for Task 6 and later tasks. |
| `experiment/task5-missing-predictions` | `Project/task5-missing-predictions/` | Task 5 follow-up experiment comparing the fixed script and a fresh agent session when `predictions.tsv` is missing before integration. |

Run commands from the checkout for the branch you are working on. The
experiment reads the formal Task 5 artifacts from the main checkout and writes
its own logs and results under its checkout's `runs/`.

See the [experiment instructions](experiments/task5-missing-predictions.md)
for the replay command and comparison records.

## Data source and downloads

Task 1 uses three human pancreatic islet single-cell RNA-seq samples from the NCBI
Gene Expression Omnibus series [GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133).
Download the three original GEO supplementary count archives and save them
under `data/restricted/` in this repository. Keep the `.csv.gz` format and the
filenames shown below.

| Project sample | GEO sample record | Download the original archive |
| --- | --- | --- |
| human1 | [GSM2230757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2230757) | [GSM2230757_human1_umifm_counts.csv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230757/suppl/GSM2230757_human1_umifm_counts.csv.gz) |
| human2 | [GSM2230758](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2230758) | [GSM2230758_human2_umifm_counts.csv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230758/suppl/GSM2230758_human2_umifm_counts.csv.gz) |
| human3 | [GSM2230759](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2230759) | [GSM2230759_human3_umifm_counts.csv.gz](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230759/suppl/GSM2230759_human3_umifm_counts.csv.gz) |

Each archive is also listed under **Supplementary file** on its GEO sample page.
`prepare ingest` verifies each archive against the SHA-256 recorded in
[the cohort configuration](configs/cohort.yaml). The configuration's archive date
records the local creation date of the copies used for the original Task 1 run.

The GEO archives contain author-assigned cell types. The person responsible for
the reference labels runs the import. Teammates starting Task 2 use the resulting
`data/blind/` directory, which contains the label-free H5ADs and manifest.

## Task 1 local import

Run from the repository root. The project was tested with Python 3.13 on macOS.

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install -e .
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/prepare ingest --pilot-sample GSM2230757
.venv/bin/prepare ingest
.venv/bin/prepare verify
```

The pilot writes and reopens temporary files to verify the complete import
path. The cohort command publishes all three samples after the staged outputs
pass validation.

| Path | Contents |
| --- | --- |
| `data/blind/<sample_id>/counts.h5ad` | Raw UMI counts in a CSR matrix, gene IDs, sample and source cell IDs, and barcode |
| `data/blind/manifest.tsv` | GEO source, archive and output SHA-256, output path, and dimensions |
| `data/restricted/reference_labels.tsv` | Author labels keyed by `sample_id` and `source_cell_id` for the evaluation custodian |

Give the blind analysis environment only `data/blind/` and its analysis tools.
Keep the original archives and the evaluation TSV in the custodian's environment.
The verification command is for the custodian because it compares blind keys
against the evaluation table. Import and verification emit validation summaries.

## Task 2 quality control and H5AD construction

Run from the repository root with the manifest and three count files under
`data/blind/`. Install the project if the environment lacks the plotting
dependency.

```sh
.venv/bin/python -m pip install -e .
.venv/bin/prepare build --qc-only --sample GSM2230757
.venv/bin/prepare build --qc-only
.venv/bin/prepare build
.venv/bin/python -m unittest discover -s tests -v
```

Each `prepare build` invocation creates a new directory under `runs/`. Use `--run-id NAME` to
choose an unused directory name. Preview runs write QC metrics before filtering.
The full build applies the shared lower thresholds in [the QC configuration](configs/qc.yaml).

| Build output | Contents |
| --- | --- |
| `analysis.h5ad` | Three donors with sparse log1p-normalized `X` and the aligned raw UMI `counts` layer |
| `qc_pre_summary.tsv`, `qc_before.png`, `qc_after.png` | Donor distributions before and after filtering |
| `qc_cells.tsv`, `qc_summary.tsv` | Cell-level QC decisions and per-donor retention. Rule counts are tallied independently |
| `gene_alignment.tsv`, `qc.yaml`, `run_manifest.json` | Gene alignment, exact configuration, input and output checksums, and software versions |

See the [Task 2 acceptance checklist](tasks/02-qc-and-h5ad.md) for handoff
requirements. The CLI reopens and validates the build before publishing the run.

## Task 3 blind cell-type annotation

Use the verified Task 2 H5AD and its sibling run manifest. Install the project
after pulling the code to register the `analyze` command.

```sh
.venv/bin/python -m pip install -e .
.venv/bin/analyze annotate --input runs/task2-qc-v1-final/analysis.h5ad --sample GSM2230757
.venv/bin/analyze annotate --input runs/task2-qc-v1-final/analysis.h5ad
```

Specify `--run-id` to name a new run directory. The default inputs for scoring
are [markers.tsv](configs/markers.tsv) and the frozen
[annotation.yaml](configs/annotation.yaml). Marker scores are weighted means of
available log1p expression values from H5AD `X`. A call requires primary and
supporting evidence, and competing qualified types require a sufficient score
margin. `Unknown` is an explicit abstention with a reason.

Each run includes `predictions.tsv`, `class_definitions.tsv`, the marker
coverage and source table, donor and Unknown summaries, marker expression
and composition plots, and review cases with cell keys. `run_manifest.json`
records the input and output hashes, and `reproduce.txt` reruns against the
exact configuration snapshots. See `handoff.md` inside the run for Task 4 and
Task 6 joins and scope. Author labels stay with the evaluation custodian.

## Task 4 cross-donor integration

Install the project dependencies, then run from the repository root with the
verified Task 2 H5AD, Task 3 prediction and class tables, and both run manifests.

```sh
.venv/bin/python -m pip install -e .
.venv/bin/analyze integrate \
  --input runs/task2-qc-v1-final/analysis.h5ad \
  --predictions runs/task3-annotation-v1/predictions.tsv \
  --class-definitions runs/task3-annotation-v1/class_definitions.tsv
```

Both branches use one centered PCA on 2,000 pooled Seurat HVGs, the same
exact Euclidean neighbor settings, and the same seeded UMAP settings.
The Harmony branch corrects the shared PCA using `sample_id`. The
[configuration](configs/integration.yaml) records the settings. Task 3 labels
are joined by both cell keys and used for coloring and blind case review.

A new run contains `integrated.h5ad` with the full matrices, four embeddings,
and both neighbor graphs. It also contains the ordered HVG table, the paired
UMAP figures, `review_cases.tsv`, the config snapshot, the input and output
hashes, and `reproduce.txt`. For Task 6, use the 30-dimensional PCA and Harmony
embeddings with the matching keys and frozen evaluation protocol. See
`handoff.md` in the run for the artifact and case-review details.

## Task 5 agent and manual comparison

Use the [frozen comparison protocol](tasks/task5-protocol.md) and the
[sample preparation skill](skills/ece449-sample-preparation/SKILL.md) and
[analysis review skill](skills/ece449-analysis-review/SKILL.md). Preparing a
study creates separate blind workspaces for the manual run, agent run and agent
repeat. Each workspace has its own logs, stage artifacts and formal run
manifest. After the runs, invoke `.venv/bin/python scripts/task5.py compare`
from the repository root to refresh the comparison table. The protocol
records the matching rules and the numerical tolerances.
