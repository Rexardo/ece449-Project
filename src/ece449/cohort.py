import hashlib
import re
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from urllib.parse import urlsplit

import yaml


class ValidationError(Exception):
    """Validation failure whose message is safe to include in a run summary."""


@dataclass(frozen=True)
class Sample:
    sample_id: str
    alias: str
    archive: str
    source_url: str
    source_sha256: str

    @property
    def output_path(self) -> Path:
        return Path("blind") / self.sample_id / "counts.h5ad"


@dataclass(frozen=True)
class Cohort:
    study_id: str
    archive_date: str
    metadata_headers: tuple[str, str, str]
    expected_gene_count: int
    samples: tuple[Sample, ...]


def load_cohort(path: Path) -> Cohort:
    try:
        config = yaml.safe_load(path.read_text(encoding="utf-8"))
        study_id = config["study_id"]
        archive_date = date.fromisoformat(config["archive_date"]).isoformat()
        schema = config["csv"]
        headers = (
            schema["cell_id_header"],
            schema["barcode_header"],
            schema["reference_label_header"],
        )
        first_gene_column = schema["first_gene_column"]
        gene_count = schema["expected_gene_count"]
        samples = tuple(Sample(**sample) for sample in config["samples"])
    except (OSError, UnicodeError, yaml.YAMLError, KeyError, TypeError, ValueError):
        raise ValidationError("cohort config could not be read or is missing required fields") from None

    if (
        not isinstance(study_id, str)
        or re.fullmatch(r"GSE[0-9]+", study_id) is None
        or first_gene_column != 4
        or type(gene_count) is not int
        or gene_count < 1
        or not all(isinstance(header, str) for header in headers)
        or len(set(headers)) != len(headers)
    ):
        raise ValidationError("invalid study accession or CSV layout in cohort config")
    if not samples:
        raise ValidationError("cohort config contains no samples")

    for sample in samples:
        if not all(isinstance(value, str) for value in vars(sample).values()):
            raise ValidationError("sample metadata must use strings")
        source = urlsplit(sample.source_url)
        if (
            re.fullmatch(r"GSM[0-9]+", sample.sample_id) is None
            or re.fullmatch(r"[A-Za-z0-9_-]+", sample.alias) is None
            or re.fullmatch(r"[A-Za-z0-9_.-]+\.csv\.gz", sample.archive) is None
            or source.scheme != "https"
            or not source.hostname
            or Path(source.path).name != sample.archive
            or re.fullmatch(r"[0-9a-f]{64}", sample.source_sha256) is None
        ):
            raise ValidationError("invalid sample accession, alias, source URL, or archive metadata")

    for field in ("sample_id", "alias", "archive"):
        if len({getattr(sample, field) for sample in samples}) != len(samples):
            raise ValidationError(f"cohort contains a duplicate {field}")
    return Cohort(study_id, archive_date, headers, gene_count, samples)


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked_archive(data: Path, sample: Sample) -> Path:
    archive = data / "restricted" / sample.archive
    try:
        digest = sha256(archive)
    except OSError:
        raise ValidationError(f"{sample.sample_id}: source archive is unavailable") from None
    if digest != sample.source_sha256:
        raise ValidationError(f"{sample.sample_id}: source archive SHA-256 does not match the cohort config")
    return archive
