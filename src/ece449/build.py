import hashlib
import json
import platform
import re
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import isspmatrix_csr, vstack

from .cohort import ValidationError, sha256
from .ingest import MANIFEST_COLUMNS, MANIFEST_PATH, read_blind_h5ad, read_tsv
from .qc import (
    HUMAN_MT_GENES,
    QCConfig,
    apply_filters,
    measure_cells,
    parse_config,
    save_distributions,
    summarize_distribution,
    summarize_filtering,
)


@dataclass(frozen=True)
class BlindSample:
    sample_id: str
    path: Path
    sha256: str
    adata: ad.AnnData


def load_blind_inputs(root: Path, selected: str | None) -> tuple[str, list[BlindSample]]:
    root = root.resolve()
    data = root / "data"
    manifest = data / MANIFEST_PATH
    if not manifest.is_file() or manifest.resolve() != manifest:
        raise ValidationError("a local data/blind/manifest.tsv is required")
    manifest_hash = sha256(manifest)
    records = [
        dict(zip(MANIFEST_COLUMNS, row, strict=True))
        for row in read_tsv(manifest, MANIFEST_COLUMNS)
    ]
    ids = [row["sample_id"] for row in records]
    if (
        len(ids) != 3
        or len(set(ids)) != 3
        or any(re.fullmatch(r"GSM[0-9]+", sid) is None for sid in ids)
        or len({row["study_id"] for row in records}) != 1
    ):
        raise ValidationError("Task 2 requires a manifest with three distinct GEO samples from one study")
    if selected is not None and selected not in ids:
        raise ValidationError("selected pilot sample is absent from the blind manifest")

    samples = []
    for row in records:
        sid = row["sample_id"]
        relative = Path("data") / "blind" / sid / "counts.h5ad"
        path = root / relative
        if row["output_path"] != relative.as_posix():
            raise ValidationError(f"{sid}: manifest output path must point to the canonical blind H5AD")
        if selected is not None and sid != selected:
            continue
        if not path.is_file() or path.resolve() != path:
            raise ValidationError(f"{sid}: a local blind H5AD is required at {relative}")
        if sha256(path) != row["output_sha256"]:
            raise ValidationError(f"{sid}: blind H5AD SHA-256 does not match the manifest")
        if not all(re.fullmatch(r"[1-9][0-9]*", row[key]) for key in ("n_cells", "n_genes")):
            raise ValidationError(f"{sid}: invalid manifest dimensions")
        adata = read_blind_h5ad(path, sid, int(row["n_genes"]))
        if adata.n_obs != int(row["n_cells"]):
            raise ValidationError(f"{sid}: blind H5AD cell count does not match the manifest")
        samples.append(BlindSample(sid, relative, row["output_sha256"], adata))
    return manifest_hash, samples


def align_genes(samples: list[BlindSample]) -> tuple[pd.Index, pd.DataFrame]:
    first = samples[0].adata.var_names
    shared = set(first).intersection(*(set(sample.adata.var_names) for sample in samples[1:]))
    genes = first[first.isin(shared)]
    if genes.empty:
        raise ValidationError("the blind samples have no gene IDs in common")
    rows = []
    for sample in samples:
        source = sample.adata.var_names
        dropped = source[~source.isin(shared)]
        rows.append({
            "sample_id": sample.sample_id,
            "n_genes_input": len(source),
            "n_genes_aligned": len(genes),
            "n_genes_dropped": len(dropped),
            "same_gene_set_as_first": set(source) == set(first),
            "same_gene_order_as_first": source.equals(first),
            "dropped_gene_ids_json": json.dumps(dropped.tolist()),
        })
    return genes, pd.DataFrame(rows)


def assemble(
    samples: list[BlindSample], genes: pd.Index, cells: pd.DataFrame,
    config: QCConfig, provenance: dict,
) -> ad.AnnData:
    kept = cells.loc[cells["qc_pass"]]
    count_blocks = []
    obs_blocks = []
    for sample in samples:
        source = sample.adata
        keys = kept.index[kept["sample_id"] == sample.sample_id]
        if keys.empty:
            raise ValidationError(f"{sample.sample_id}: the QC thresholds would remove all cells")
        subset = source[keys, genes]
        count_blocks.append(subset.X)
        obs = subset.obs.copy()
        obs_blocks.append(obs.join(kept.drop(columns=["sample_id", "source_cell_id"])))
    counts = vstack(count_blocks, format="csr")
    totals = np.asarray(counts.sum(axis=1, dtype=np.float64)).ravel()
    if np.any(totals <= 0):
        raise ValidationError("retained cells have no counts after gene alignment")
    normalized = counts.multiply((config.target_sum / totals)[:, None]).tocsr()
    np.log1p(normalized.data, out=normalized.data)
    var = pd.DataFrame({"source_gene_id": genes.tolist()}, index=genes)
    return ad.AnnData(
        X=normalized.astype(np.float32),
        obs=pd.concat(obs_blocks, verify_integrity=True),
        var=var,
        layers={"counts": counts},
        uns=provenance,
    )


def verify_analysis(stage: Path, expected: ad.AnnData, config: QCConfig) -> None:
    try:
        actual = ad.read_h5ad(stage / "analysis.h5ad")
    except Exception:
        raise ValidationError("analysis.h5ad could not be reopened") from None
    if (
        not actual.obs_names.is_unique
        or not actual.var_names.is_unique
        or not actual.obs.equals(expected.obs)
        or not actual.var.equals(expected.var)
        or set(actual.layers) != {"counts"}
        or set(actual.uns) != set(expected.uns)
        or actual.uns["run_id"] != expected.uns["run_id"]
        or actual.uns["qc_config_sha256"] != expected.uns["qc_config_sha256"]
        or actual.uns["input_manifest_sha256"] != expected.uns["input_manifest_sha256"]
        or actual.raw is not None
        or any((actual.obsm, actual.varm, actual.obsp, actual.varp))
    ):
        raise ValidationError("analysis H5AD cell, gene, or provenance fields failed validation")
    counts = actual.layers["counts"]
    if (
        not isspmatrix_csr(counts)
        or not np.issubdtype(counts.dtype, np.integer)
        or np.any(counts.data < 0)
        or (counts != expected.layers["counts"]).nnz
    ):
        raise ValidationError("analysis counts layer does not match aligned source counts")
    if (
        not isspmatrix_csr(actual.X)
        or not np.isfinite(actual.X.data).all()
        or np.any(actual.X.data < 0)
        or (actual.X != expected.X).nnz
    ):
        raise ValidationError("analysis X failed sparse log-normalized expression validation")
    unlogged = actual.X.astype(np.float64)
    np.expm1(unlogged.data, out=unlogged.data)
    totals = np.asarray(unlogged.sum(axis=1)).ravel()
    if not np.allclose(totals, config.target_sum, rtol=1e-6):
        raise ValidationError("undoing log1p did not recover the configured normalization total")

    qc = pd.read_csv(stage / "qc_cells.tsv", sep="\t", index_col="cell_id", keep_default_na=False)
    summary = pd.read_csv(stage / "qc_summary.tsv", sep="\t", index_col="sample_id", float_precision="round_trip")
    kept = qc.loc[qc["qc_pass"]]
    if (
        not qc.index.is_unique
        or not kept.index.equals(actual.obs_names)
        or not summarize_filtering(qc).equals(summary)
        or actual.obs["sample_id"].value_counts().to_dict() != summary["n_retained"].to_dict()
    ):
        raise ValidationError("analysis H5AD, QC cell records, and donor summary do not agree")


def write_table(table: pd.DataFrame, path: Path, *, index: bool = False) -> None:
    table.to_csv(path, sep="\t", index=index, lineterminator="\n")


def run_build(
    root: Path, run_id: str | None, qc_only: bool, pilot_sample: str | None,
) -> None:
    root = root.resolve()
    if pilot_sample is not None and not qc_only:
        raise ValidationError("--sample is only available with --qc-only")
    runs = root / "runs"
    runs.mkdir(exist_ok=True)
    if run_id is None:
        timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        run_id = f"task2-{'qc' if qc_only else 'build'}-{timestamp}"
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", run_id):
        raise ValidationError("run ID must be a single filename using letters, digits, dots, dashes, or underscores")
    destination = runs / run_id
    if destination.exists():
        raise ValidationError(f"run already exists: runs/{run_id}; choose a new run ID")

    manifest_hash, samples = load_blind_inputs(root, pilot_sample)
    cells = pd.concat([measure_cells(sample.adata) for sample in samples], verify_integrity=True)
    provenance = {
        "run_id": run_id,
        "input_manifest": "data/blind/manifest.tsv",
        "input_manifest_sha256": manifest_hash,
        "inputs": {
            sample.sample_id: {
                "path": sample.path.as_posix(),
                "sha256": sample.sha256,
                "n_cells": sample.adata.n_obs,
                "n_genes": sample.adata.n_vars,
                "canonical_mitochondrial_gene_count": len(
                    HUMAN_MT_GENES.intersection(sample.adata.var_names.str.upper())
                ),
            }
            for sample in samples
        },
        "software_versions": {
            "python": platform.python_version(),
            **{name: version(name) for name in ("anndata", "h5py", "matplotlib", "numpy", "pandas", "scipy", "PyYAML")},
        },
    }
    with TemporaryDirectory(prefix=".task2-", dir=runs) as directory:
        stage = Path(directory)
        write_table(summarize_distribution(cells), stage / "qc_pre_summary.tsv")
        genes, alignment = align_genes(samples)
        write_table(alignment, stage / "gene_alignment.tsv")
        if qc_only:
            write_table(cells, stage / "qc_cells.tsv", index=True)
            save_distributions(stage / "qc_before.png", cells, cells, "Before filtering", None)
        else:
            config_bytes = (root / "configs/qc.yaml").read_bytes()
            config = parse_config(config_bytes)
            filtered = apply_filters(cells, config)
            summary = summarize_filtering(filtered)
            write_table(filtered, stage / "qc_cells.tsv", index=True)
            write_table(summary, stage / "qc_summary.tsv", index=True)
            (stage / "qc.yaml").write_bytes(config_bytes)
            kept = filtered.loc[filtered["qc_pass"]]
            save_distributions(stage / "qc_before.png", cells, cells, "Before filtering", config)
            save_distributions(stage / "qc_after.png", kept, cells, "After filtering", config)
            provenance.update({
                "qc_config_version": config.version,
                "qc_config_sha256": hashlib.sha256(config_bytes).hexdigest(),
                "qc_config_file": "qc.yaml",
                "gene_alignment_file": "gene_alignment.tsv",
                "normalization": {
                    "method": "per_cell_total_then_natural_log1p",
                    "target_sum": config.target_sum,
                },
            })
            analysis = assemble(samples, genes, filtered, config, provenance)
            analysis.write_h5ad(stage / "analysis.h5ad", compression="gzip", convert_strings_to_categoricals=False)
            verify_analysis(stage, analysis, config)

        if sha256(root / "data/blind/manifest.tsv") != manifest_hash or any(
            sha256(root / sample.path) != sample.sha256 for sample in samples
        ):
            raise ValidationError("a blind input changed during this run")
        run_manifest = {
            **provenance,
            "mode": "prefilter_qc" if qc_only else "build",
            "outputs_sha256": {path.name: sha256(path) for path in sorted(stage.iterdir())},
        }
        (stage / "run_manifest.json").write_text(json.dumps(run_manifest, indent=2) + "\n", encoding="utf-8")
        stage.rename(destination)

    if qc_only:
        for sample in samples:
            print(f"{sample.sample_id}: QC measured on {sample.adata.n_obs:,} input cells")
    else:
        for sid, row in summary.iterrows():
            print(f"{sid}: retained {row['n_retained']:.0f}/{row['n_input']:.0f} cells ({row['retention_rate']:.2%})")
        print(f"verified analysis.h5ad: {analysis.n_obs:,} cells, {analysis.n_vars:,} genes")
    print(f"run outputs: runs/{run_id}/")
