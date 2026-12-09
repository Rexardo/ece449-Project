import argparse
import hashlib
import json
import platform
import re
import shlex
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .annotation import (
    KEY_COLUMNS, UNKNOWN, UNKNOWN_REASONS, load_analysis, load_configuration,
    load_markers, marker_evidence, predict,
)
from .annotation_report import (
    plot_marker_expression, plot_type_distribution, select_review_cases, summarize_predictions,
)
from .cohort import ValidationError, sha256


def verify_predictions(path: Path, expected: pd.DataFrame, labels: list[str]) -> None:
    result = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    unresolved = result["predicted_type"].eq(UNKNOWN)
    if (
        result.duplicated(KEY_COLUMNS).any()
        or not result[KEY_COLUMNS].equals(expected[KEY_COLUMNS].reset_index(drop=True))
        or not result["predicted_type"].isin(labels).all()
        or not result.loc[unresolved, "unknown_reason"].isin(UNKNOWN_REASONS).all()
        or not result.loc[~unresolved, "unknown_reason"].eq("").all()
    ):
        raise ValidationError("prediction keys, labels, or abstention reasons failed validation")


def annotate(args: argparse.Namespace) -> None:
    root = args.root.resolve()
    runs = root / "runs"
    source = (root / args.input).resolve()
    config_path = (root / args.config).resolve()
    marker_path = (root / args.markers).resolve()
    if not source.is_relative_to(runs):
        raise ValidationError("annotation takes a Task 2 analysis H5AD from runs/")
    for path in (config_path, marker_path):
        if not any(path.is_relative_to(root / folder) for folder in ("configs", "runs")):
            raise ValidationError("annotation config and markers must come from configs/ or runs/")
    run_id = args.run_id or f"task3-{datetime.now(timezone.utc):%Y%m%dT%H%M%S%fZ}"
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", run_id):
        raise ValidationError("run ID must be a single directory name")
    destination = runs / run_id
    if destination.exists():
        raise ValidationError(f"run already exists: runs/{run_id}")

    source_data, provenance = load_analysis(source)
    if args.sample is not None and args.sample not in source_data.obs["sample_id"].values:
        raise ValidationError("pilot donor is absent from the Task 2 H5AD")
    data = source_data if args.sample is None else source_data[source_data.obs["sample_id"] == args.sample]
    config_bytes, marker_bytes = config_path.read_bytes(), marker_path.read_bytes()
    config = load_configuration(config_bytes)
    markers = load_markers(marker_bytes, config)
    coverage, definitions, expression = marker_evidence(data, markers, config)
    predictions = predict(data.obs, expression, coverage, config)
    labels = [*config.descriptions, UNKNOWN]
    distribution, unknown, concentration = summarize_predictions(predictions, labels)
    cases = select_review_cases(predictions, concentration)

    run_path = destination.relative_to(root).as_posix()
    input_path = source.relative_to(root).as_posix()
    reproduce = shlex.join([
        ".venv/bin/analyze", "annotate", "--input", input_path,
        "--config", f"{run_path}/annotation.yaml", "--markers", f"{run_path}/markers.tsv",
        *(["--sample", args.sample] if args.sample is not None else []),
    ])
    tables = {
        "predictions.tsv": predictions,
        "class_definitions.tsv": definitions,
        "marker_coverage.tsv": coverage,
        "donor_type_distribution.tsv": distribution,
        "unknown_reasons.tsv": unknown,
        "donor_concentration.tsv": concentration,
        "review_cases.tsv": cases,
    }
    with TemporaryDirectory(prefix=".task3-", dir=runs) as directory:
        stage = Path(directory)
        for name, table in tables.items():
            table.to_csv(stage / name, sep="\t", index=False, lineterminator="\n")
        verify_predictions(stage / "predictions.tsv", data.obs, labels)
        (stage / "annotation.yaml").write_bytes(config_bytes)
        (stage / "markers.tsv").write_bytes(marker_bytes)
        (stage / "reproduce.txt").write_text(reproduce + "\n", encoding="utf-8")
        (stage / "handoff.md").write_text(
            "# Task 3 annotation handoff\n\n"
            "Use `predictions.tsv` and `class_definitions.tsv` with this run's `run_manifest.json`. "
            "The predictions cover the donors listed in the run manifest.\n\n"
            "- For Task 4, join the predictions to the source H5AD using "
            "`sample_id` and `source_cell_id`. Keep `Unknown` for plots and coverage summaries.\n"
            "- For Task 6, use the class definitions to set the coarse mapping in "
            "the evaluation environment. Freeze these predictions before the custodian joins labels. "
            "Keep evaluation-only marker genes separate from this run's scoring panel.\n"
            "- The runner-up for a call is the next evidence-qualified type. "
            "A blank runner-up means only one type qualified. When no type qualifies, "
            "the reported leaders are raw-score diagnostics.\n"
            "- A donor flag reports a single-donor label or, for labels with at least "
            "10 cells, at least 80% in one donor and 1.5-fold enrichment over that donor's "
            "share of cells. `review_cases.tsv` indexes examples for inspection.\n",
            encoding="utf-8",
        )
        plot_type_distribution(stage / "donor_type_distribution.png", distribution, labels)
        plot_marker_expression(stage / "marker_expression.png", expression, predictions, coverage, labels)
        if sha256(source) != provenance["input_sha256"]:
            raise ValidationError("the Task 2 input changed during annotation")
        manifest = {
            **provenance,
            "run_id": run_id,
            "mode": "blind_human_pilot" if args.sample is not None else "blind_cohort",
            "input": input_path,
            "donors": list(distribution["sample_id"].unique()),
            "n_predictions": len(predictions),
            "annotation_config_version": config.version,
            "annotation_config_sha256": hashlib.sha256(config_bytes).hexdigest(),
            "markers_sha256": hashlib.sha256(marker_bytes).hexdigest(),
            "reproduce_command": reproduce,
            "software_versions": {
                "python": platform.python_version(),
                **{name: version(name) for name in ("anndata", "matplotlib", "numpy", "pandas", "scipy", "PyYAML")},
            },
            "outputs_sha256": {file.name: sha256(file) for file in sorted(stage.iterdir())},
        }
        (stage / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        stage.rename(destination)

    for row in distribution.loc[distribution["predicted_type"].eq(UNKNOWN)].itertuples(index=False):
        print(f"{row.sample_id}: {row.donor_cells:,} predictions, {row.n_cells:,} Unknown ({row.fraction_of_donor:.2%})")
    print(f"verified {len(predictions):,} cell keys; outputs: {run_path}/")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="analyze", description="Analyze blind ECE 449 single-cell data.")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="project root")
    commands = parser.add_subparsers(dest="command", required=True)
    annotate_parser = commands.add_parser("annotate", help="run blind marker-based cell type annotation")
    annotate_parser.add_argument("--input", type=Path, required=True, help="verified Task 2 analysis.h5ad")
    annotate_parser.add_argument("--config", type=Path, default=Path("configs/annotation.yaml"))
    annotate_parser.add_argument("--markers", type=Path, default=Path("configs/markers.tsv"))
    annotate_parser.add_argument("--sample", metavar="GSM_ID", help="limit the blind pilot to one donor")
    annotate_parser.add_argument("--run-id", help="new directory under runs/")
    integrate_parser = commands.add_parser("integrate", help="compare uncorrected PCA and Harmony by donor")
    integrate_parser.add_argument("--input", type=Path, required=True, help="verified Task 2 analysis.h5ad")
    integrate_parser.add_argument("--predictions", type=Path, required=True, help="Task 3 cohort predictions.tsv")
    integrate_parser.add_argument("--class-definitions", type=Path, help="Task 3 class_definitions.tsv (default: sibling of predictions)")
    integrate_parser.add_argument("--config", type=Path, default=Path("configs/integration.yaml"))
    integrate_parser.add_argument("--run-id", help="new directory under runs/")
    args = parser.parse_args(argv)
    try:
        if args.command == "integrate":
            from .integration import integrate

            integrate(args)
        else:
            annotate(args)
    except ValidationError as error:
        print(f"validation failed: {error}", file=sys.stderr)
        return 1
    except (OSError, ValueError, TypeError) as error:
        print(f"{args.command} failed: could not process project files ({type(error).__name__})", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
