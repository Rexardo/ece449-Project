import csv
import gzip
import os
from contextlib import ExitStack
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, isspmatrix_csr

from .cohort import Cohort, Sample, ValidationError, checked_archive, sha256

OBS_COLUMNS = ("sample_id", "source_cell_id", "barcode")
LABEL_COLUMNS = ("sample_id", "source_cell_id", "reference_label")
MANIFEST_COLUMNS = (
    "study_id", "sample_id", "alias", "source_url", "source_archive",
    "archive_date", "source_sha256", "output_path", "n_cells", "n_genes", "output_sha256",
)
MANIFEST_PATH = Path("blind/manifest.tsv")
LABEL_PATH = Path("restricted/reference_labels.tsv")
MAX_COUNT = np.iinfo(np.int64).max


def read_counts(fields: list[str], location: str):
    for column, field in enumerate(fields, start=4):
        if not field.isascii() or not field.isdecimal():
            raise ValidationError(f"{location}, column {column}: expected a non-negative integer count")
        try:
            count = int(field)
        except ValueError:
            raise ValidationError(f"{location}, column {column}: integer count is too large") from None
        if count > MAX_COUNT:
            raise ValidationError(f"{location}, column {column}: integer count exceeds int64")
        yield count


def parse_sample(archive: Path, cohort: Cohort, sample: Sample) -> tuple[ad.AnnData, list[str]]:
    cell_ids = []
    barcodes = []
    labels = []
    seen_cell_ids = set()
    column_blocks = []
    count_blocks = []
    indptr = [0]

    try:
        with gzip.open(archive, "rt", encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, strict=True)
            header = next(reader, [])
            if tuple(header[:3]) != cohort.metadata_headers:
                raise ValidationError(f"{sample.sample_id}: CSV metadata headers do not match the expected layout")
            genes = header[3:]
            if len(genes) != cohort.expected_gene_count:
                raise ValidationError(f"{sample.sample_id}: unexpected number of gene columns")

            seen_genes = set()
            for column, gene in enumerate(genes, start=4):
                if not gene.strip() or gene in seen_genes:
                    raise ValidationError(f"{sample.sample_id}: empty or duplicate gene header at column {column}")
                seen_genes.add(gene)

            for row in reader:
                location = f"{sample.sample_id}: CSV line {reader.line_num}"
                if len(row) != len(header):
                    raise ValidationError(f"{location}: unexpected number of fields")
                cell_id, barcode, label = row[:3]
                if not cell_id.strip() or not barcode.strip():
                    raise ValidationError(f"{location}: missing cell ID or barcode")
                if cell_id in seen_cell_ids:
                    raise ValidationError(f"{location}: duplicate sample and cell ID")
                seen_cell_ids.add(cell_id)

                counts = np.fromiter(read_counts(row[3:], location), dtype=np.int64, count=len(genes))
                nonzero = np.flatnonzero(counts)
                column_blocks.append(nonzero)
                count_blocks.append(counts[nonzero])
                indptr.append(indptr[-1] + len(nonzero))
                cell_ids.append(cell_id)
                barcodes.append(barcode)
                labels.append(label)
    except (OSError, EOFError, UnicodeError, csv.Error):
        raise ValidationError(f"{sample.sample_id}: unable to read the compressed CSV") from None

    if not cell_ids:
        raise ValidationError(f"{sample.sample_id}: CSV contains no cells")
    matrix = csr_matrix(
        (np.concatenate(count_blocks), np.concatenate(column_blocks), indptr),
        shape=(len(cell_ids), len(genes)),
    )
    obs = pd.DataFrame(
        {"sample_id": sample.sample_id, "source_cell_id": cell_ids, "barcode": barcodes},
        index=pd.Index([f"{sample.sample_id}:{cell_id}" for cell_id in cell_ids], name="cell_id"),
    )
    var = pd.DataFrame(index=pd.Index(genes, name="gene_id"))
    return ad.AnnData(X=matrix, obs=obs, var=var), labels


def cell_keys(adata: ad.AnnData) -> list[tuple[str, str]]:
    return list(zip(adata.obs["sample_id"], adata.obs["source_cell_id"], strict=True))


def read_blind_h5ad(path: Path, sample_id: str, expected_gene_count: int) -> ad.AnnData:
    try:
        adata = ad.read_h5ad(path)
    except Exception:
        raise ValidationError(f"{sample_id}: H5AD could not be reopened") from None

    if (
        tuple(adata.obs.columns) != OBS_COLUMNS
        or len(adata.var.columns) != 0
        or adata.var_names.name != "gene_id"
        or adata.obs_names.name != "cell_id"
        or any((adata.uns, adata.layers, adata.obsm, adata.varm, adata.obsp, adata.varp))
        or adata.raw is not None
    ):
        raise ValidationError(f"{sample_id}: unexpected fields in the blind H5AD")
    if (
        not adata.n_obs
        or adata.n_vars != expected_gene_count
        or not adata.obs_names.is_unique
        or not adata.var_names.is_unique
        or not all(gene.strip() for gene in adata.var_names)
    ):
        raise ValidationError(f"{sample_id}: invalid H5AD dimensions or IDs")
    if (
        not isspmatrix_csr(adata.X)
        or not np.issubdtype(adata.X.dtype, np.integer)
        or np.any(adata.X.data < 0)
    ):
        raise ValidationError(f"{sample_id}: H5AD must contain non-negative sparse integer counts")

    keys = cell_keys(adata)
    if (
        len(set(keys)) != len(keys)
        or any(sid != sample_id or not cid.strip() for sid, cid in keys)
        or adata.obs_names.tolist() != [f"{sid}:{cid}" for sid, cid in keys]
        or not all(barcode.strip() for barcode in adata.obs["barcode"])
    ):
        raise ValidationError(f"{sample_id}: H5AD cell keys failed validation")
    return adata


def manifest_row(cohort: Cohort, sample: Sample, adata: ad.AnnData, output: Path) -> dict[str, str]:
    return {
        "study_id": cohort.study_id,
        "sample_id": sample.sample_id,
        "alias": sample.alias,
        "source_url": sample.source_url,
        "source_archive": sample.archive,
        "archive_date": cohort.archive_date,
        "source_sha256": sample.source_sha256,
        "output_path": (Path("data") / sample.output_path).as_posix(),
        "n_cells": str(adata.n_obs),
        "n_genes": str(adata.n_vars),
        "output_sha256": sha256(output),
    }


def read_tsv(path: Path, columns: tuple[str, ...]) -> list[tuple[str, ...]]:
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if tuple(next(reader, [])) != columns:
            raise ValidationError(f"{path.name}: unexpected TSV header")
        rows = [tuple(row) for row in reader]
    if any(len(row) != len(columns) for row in rows):
        raise ValidationError(f"{path.name}: unexpected TSV row width")
    return rows


def check_label_keys(path: Path, expected_keys: list[tuple[str, str]]) -> None:
    rows = read_tsv(path, LABEL_COLUMNS)
    label_keys = [(sid, cid) for sid, cid, _ in rows]
    if len(set(label_keys)) != len(label_keys) or label_keys != expected_keys:
        raise ValidationError("reference label table does not match the blind cell keys one to one")


def stage_ingest(
    data: Path, stage: Path, cohort: Cohort, samples: tuple[Sample, ...]
) -> list[dict[str, str]]:
    records = []
    expected_keys = []
    label_path = stage / LABEL_PATH
    label_path.parent.mkdir()
    with label_path.open("w", encoding="utf-8", newline="") as label_stream:
        label_path.chmod(0o600)
        writer = csv.writer(label_stream, delimiter="\t")
        writer.writerow(LABEL_COLUMNS)
        for sample in samples:
            archive = checked_archive(data, sample)
            adata, labels = parse_sample(archive, cohort, sample)
            output = stage / sample.output_path
            output.parent.mkdir(parents=True)
            adata.write_h5ad(output, compression="gzip", convert_strings_to_categoricals=False)

            reopened = read_blind_h5ad(output, sample.sample_id, cohort.expected_gene_count)
            if (
                not reopened.obs.equals(adata.obs)
                or not reopened.var_names.equals(adata.var_names)
                or (reopened.X != adata.X).nnz
            ):
                raise ValidationError(f"{sample.sample_id}: H5AD round-trip changed cell, gene, or count data")
            keys = cell_keys(reopened)
            writer.writerows((sid, cid, label) for (sid, cid), label in zip(keys, labels, strict=True))
            expected_keys.extend(keys)
            records.append(manifest_row(cohort, sample, reopened, output))

    check_label_keys(label_path, expected_keys)
    with (stage / MANIFEST_PATH).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=MANIFEST_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    return records


def publish(stage: Path, data: Path, samples: tuple[Sample, ...]) -> None:
    # Keep rollback copies until the manifest is published last.
    paths = [sample.output_path for sample in samples] + [LABEL_PATH, MANIFEST_PATH]
    with ExitStack() as rollback:
        for index, path in enumerate(paths):
            destination = data / path
            destination.parent.mkdir(parents=True, exist_ok=True)
            if destination.exists():
                backup = stage / f"previous-{index}"
                os.link(destination, backup)
                rollback.callback(backup.replace, destination)
            else:
                rollback.callback(destination.unlink, missing_ok=True)
            (stage / path).replace(destination)
        rollback.pop_all()


def verify(data: Path, cohort: Cohort) -> list[dict[str, str]]:
    manifest = [
        dict(zip(MANIFEST_COLUMNS, row, strict=True))
        for row in read_tsv(data / MANIFEST_PATH, MANIFEST_COLUMNS)
    ]
    if [row["sample_id"] for row in manifest] != [sample.sample_id for sample in cohort.samples]:
        raise ValidationError("manifest samples do not match the configured cohort")

    expected_keys = []
    for sample, row in zip(cohort.samples, manifest, strict=True):
        checked_archive(data, sample)
        output = data / sample.output_path
        adata = read_blind_h5ad(output, sample.sample_id, cohort.expected_gene_count)
        if row != manifest_row(cohort, sample, adata, output):
            raise ValidationError(f"{sample.sample_id}: manifest metadata or output SHA-256 mismatch")
        expected_keys.extend(cell_keys(adata))
    check_label_keys(data / LABEL_PATH, expected_keys)
    return manifest
