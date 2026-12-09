from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml

from .cohort import ValidationError

QC_METRICS = {
    "total_counts": "Total UMI counts",
    "n_genes_by_counts": "Detected genes",
}
# Mitochondrial genome symbols, including the two rRNAs and 22 tRNAs.
HUMAN_MT_GENES = frozenset(
    "MT-ATP6 MT-ATP8 MT-CO1 MT-CO2 MT-CO3 MT-CYB "
    "MT-ND1 MT-ND2 MT-ND3 MT-ND4 MT-ND4L MT-ND5 MT-ND6 MT-RNR1 MT-RNR2 "
    "MT-TA MT-TC MT-TD MT-TE MT-TF MT-TG MT-TH MT-TI MT-TK MT-TL1 MT-TL2 "
    "MT-TM MT-TN MT-TP MT-TQ MT-TR MT-TS1 MT-TS2 MT-TT MT-TV MT-TW MT-TY".split()
)


@dataclass(frozen=True)
class QCConfig:
    version: str
    min_total_counts: int
    min_detected_genes: int
    target_sum: int
    rationale: dict[str, str]


def parse_config(contents: bytes) -> QCConfig:
    try:
        config = yaml.safe_load(contents)
        qc = config["qc"]
        version = config["version"]
        counts = qc["min_total_counts"]
        genes = qc["min_detected_genes"]
        target = config["normalization"]["target_sum"]
        rationale = {
            key: config["rationale"][key]
            for key in ("min_total_counts", "min_detected_genes", "mitochondrial_qc", "upper_tail")
        }
    except (KeyError, TypeError, yaml.YAMLError):
        raise ValidationError("QC config could not be read or is missing required fields") from None
    if (
        not isinstance(version, str)
        or not version.strip()
        or any(type(value) is not int or value < 1 for value in (counts, genes, target))
        or any(not isinstance(value, str) or not value.strip() for value in rationale.values())
    ):
        raise ValidationError("QC config requires a version, positive integer thresholds and target, and rationales")
    return QCConfig(version, counts, genes, target, rationale)


def measure_cells(adata: ad.AnnData) -> pd.DataFrame:
    cells = adata.obs[["sample_id", "source_cell_id"]].copy()
    cells["total_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
    cells["n_genes_by_counts"] = (adata.X > 0).getnnz(axis=1)
    return cells


def apply_filters(cells: pd.DataFrame, config: QCConfig) -> pd.DataFrame:
    cells = cells.copy()
    low_umis = cells["total_counts"] < config.min_total_counts
    low_genes = cells["n_genes_by_counts"] < config.min_detected_genes
    cells["fail_min_total_counts"] = low_umis
    cells["fail_min_detected_genes"] = low_genes
    cells["qc_pass"] = ~(low_umis | low_genes)
    cells["qc_reason"] = np.select(
        [low_umis & low_genes, low_umis, low_genes],
        ["low_umis+low_detected_genes", "low_umis", "low_detected_genes"],
        default="pass",
    )
    return cells


def summarize_distribution(cells: pd.DataFrame) -> pd.DataFrame:
    quantiles = {"min": 0, "p01": 0.01, "p05": 0.05, "median": 0.5, "p95": 0.95, "p99": 0.99, "max": 1}
    rows = []
    for sample_id, group in cells.groupby("sample_id", sort=False):
        for metric in QC_METRICS:
            values = group[metric].quantile(list(quantiles.values()))
            rows.append({
                "sample_id": sample_id,
                "metric": metric,
                "n_cells": len(group),
                **dict(zip(quantiles, values, strict=True)),
            })
    return pd.DataFrame(rows)


def summarize_filtering(cells: pd.DataFrame) -> pd.DataFrame:
    summary = cells.groupby("sample_id", sort=False).agg(
        n_input=("qc_pass", "size"),
        n_retained=("qc_pass", "sum"),
        n_below_min_total_counts=("fail_min_total_counts", "sum"),
        n_below_min_detected_genes=("fail_min_detected_genes", "sum"),
    )
    summary["n_removed"] = summary["n_input"] - summary["n_retained"]
    summary["retention_rate"] = summary["n_retained"] / summary["n_input"]
    return summary[[
        "n_input", "n_retained", "n_removed", "retention_rate",
        "n_below_min_total_counts", "n_below_min_detected_genes",
    ]]


def save_distributions(
    path: Path,
    cells: pd.DataFrame,
    before: pd.DataFrame,
    title: str,
    config: QCConfig | None,
) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import FuncFormatter, LogLocator

    sample_ids = before["sample_id"].unique()
    figure = Figure(figsize=(10, 2.7 * len(sample_ids) + 0.55), layout="constrained")
    FigureCanvasAgg(figure)
    axes = figure.subplots(len(sample_ids), 2, squeeze=False)
    figure.suptitle(title, fontsize=15)
    for column, (metric, label) in enumerate(QC_METRICS.items()):
        cutoff = None
        if config is not None:
            cutoff = (config.min_total_counts, config.min_detected_genes)[column]
        minimum = int(before[metric].min())
        if cutoff is not None:
            minimum = min(minimum, cutoff)
        bins = np.geomspace(minimum + 1, max(minimum, int(before[metric].max())) + 2, num=29)
        if cutoff is not None and bins[0] < cutoff + 1 < bins[-1]:
            bins = np.unique(np.append(bins, cutoff + 1))
        for row, sample_id in enumerate(sample_ids):
            axis = axes[row, column]
            values = cells.loc[cells["sample_id"] == sample_id, metric].to_numpy()
            axis.hist(values + 1, bins=bins, color=("#176b87", "#47753b", "#785291")[row % 3])
            if cutoff is not None:
                axis.axvline(cutoff + 1, color="#a8392b", linestyle="--", label=f"Minimum {cutoff:,}")
                axis.legend(loc="upper right", frameon=False, fontsize=8)
            axis.set_xscale("log")
            axis.xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
            axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value - 1:,.0f}"))
            axis.set_xlim(bins[0], bins[-1])
            axis.set_title(f"{sample_id} (n={len(values):,})", loc="left", fontsize=10)
            axis.set_xlabel(f"{label} per cell (log scale)")
            axis.set_ylabel("Cells")
    figure.savefig(path, dpi=150)
