import argparse
import csv
import fcntl
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from .cohort import ValidationError, load_cohort
from .ingest import publish, stage_ingest, verify


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="prepare", description="Prepare blind ECE 449 sample data.")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="project root (default: current directory)")
    commands = parser.add_subparsers(dest="command", required=True)
    ingest = commands.add_parser("ingest", help="validate and import the configured local archives")
    ingest.add_argument("--pilot-sample", metavar="GSM_ID", help="validate one sample without publishing artifacts")
    commands.add_parser("verify", help="reopen published artifacts and verify checksums and cell keys")
    build = commands.add_parser("build", help="run blind QC or build a normalized analysis H5AD")
    build.add_argument("--run-id", help="new directory name under runs/")
    build.add_argument("--qc-only", action="store_true", help="write prefilter QC without applying thresholds")
    build.add_argument("--sample", metavar="GSM_ID", help="limit prefilter QC to one pilot sample")
    args = parser.parse_args(argv)

    try:
        if args.command == "build":
            from .build import run_build

            run_build(args.root, args.run_id, args.qc_only, args.sample)
            return 0

        cohort = load_cohort(args.root / "configs/cohort.yaml")
        data = args.root / "data"
        with (data / ".task1.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if args.command == "verify":
                records = verify(data, cohort)
                phase = "verified"
            else:
                samples = cohort.samples
                if args.pilot_sample:
                    samples = tuple(sample for sample in samples if sample.sample_id == args.pilot_sample)
                    if not samples:
                        raise ValidationError("pilot sample accession is not in the cohort config")
                with TemporaryDirectory(prefix=".task1-", dir=data) as temporary_dir:
                    stage = Path(temporary_dir)
                    records = stage_ingest(data, stage, cohort, samples)
                    if not args.pilot_sample:
                        publish(stage, data, samples)
                phase = "pilot passed" if args.pilot_sample else "published"

        for row in records:
            print(f"{phase}: {row['sample_id']} ({row['alias']}), {row['n_cells']} cells, {row['n_genes']} genes")
        print("validation passed: sparse integer counts, allowed fields, one-to-one cell keys, checksums")
    except ValidationError as error:
        print(f"validation failed: {error}", file=sys.stderr)
        return 1
    except (OSError, ValueError, TypeError, UnicodeError, csv.Error) as error:
        # Library exceptions can carry raw field values. Keep the CLI output to a summary.
        print(f"validation failed: could not process project files ({type(error).__name__})", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
