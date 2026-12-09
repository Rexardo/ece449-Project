from pathlib import Path

import numpy as np
import pandas as pd

from .annotation import UNKNOWN, UNKNOWN_REASONS


def summarize_predictions(
    predictions: pd.DataFrame, labels: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    type_rows = []
    unknown_rows = []
    by_sample = predictions.groupby("sample_id", sort=False)
    for sid, group in by_sample:
        counts = group["predicted_type"].value_counts()
        unknown = group.loc[group["predicted_type"] == UNKNOWN, "unknown_reason"].value_counts()
        for label in labels:
            n_cells = int(counts.get(label, 0))
            type_rows.append({
                "sample_id": sid, "predicted_type": label, "n_cells": n_cells,
                "donor_cells": len(group), "fraction_of_donor": n_cells / len(group),
            })
        for reason in UNKNOWN_REASONS:
            n_cells = int(unknown.get(reason, 0))
            unknown_rows.append({
                "sample_id": sid, "unknown_reason": reason, "n_cells": n_cells,
                "donor_cells": len(group), "unknown_cells": int(unknown.sum()),
                "fraction_of_donor": n_cells / len(group),
            })

    distribution = pd.DataFrame(type_rows)
    donor_rows = []
    for label in labels:
        group = distribution.loc[distribution["predicted_type"] == label]
        total = int(group["n_cells"].sum())
        dominant = group.loc[group["n_cells"].idxmax()]
        donor_share = dominant["donor_cells"] / len(predictions)
        class_share = dominant["n_cells"] / total if total else 0
        observed = int(group["n_cells"].gt(0).sum())
        if len(group) == 1:
            flag = "pilot_one_donor"
        elif observed == 1:
            flag = "single_donor"
        elif total >= 10 and class_share >= 0.80 and class_share / donor_share >= 1.50:
            flag = "concentrated"
        else:
            flag = "no_concentration_flag" if total else "not_observed"
        donor_rows.append({
            "predicted_type": label, "n_cells": total, "n_donors_present": observed,
            "dominant_donor": dominant["sample_id"] if total else "",
            "fraction_of_type_in_dominant_donor": class_share,
            "dominant_donor_fraction_of_cohort": donor_share if total else 0,
            "dominance_enrichment": class_share / donor_share,
            "flag": flag,
        })
    return distribution, pd.DataFrame(unknown_rows), pd.DataFrame(donor_rows)


def select_review_cases(predictions: pd.DataFrame, concentration: pd.DataFrame) -> pd.DataFrame:
    unknown = predictions.loc[predictions["predicted_type"] == UNKNOWN]
    cases = (
        unknown.sort_values(["score_margin", "top_score", "source_cell_id"], na_position="last")
        .groupby(["sample_id", "unknown_reason"], sort=True).head(2)
        .assign(review_reason=lambda cells: cells["unknown_reason"])
    )
    flagged = concentration.loc[
        concentration["flag"].isin(["concentrated", "single_donor"]),
        ["predicted_type", "dominant_donor"],
    ]
    concentrated = (
        predictions.merge(flagged, on="predicted_type")
        .loc[lambda cells: cells["sample_id"] == cells["dominant_donor"]]
        .sort_values(["top_score", "source_cell_id"], ascending=[False, True])
        .groupby("predicted_type", sort=True).head(2)
        .drop(columns="dominant_donor")
        .assign(review_reason="donor_concentration")
    )
    return pd.concat([cases, concentrated], ignore_index=True)


def plot_type_distribution(path: Path, distribution: pd.DataFrame, labels: list[str]) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    table = distribution.pivot(index="sample_id", columns="predicted_type", values="fraction_of_donor")
    figure = Figure(figsize=(9, 4.2), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    bottom = np.zeros(len(table))
    colors = ("#317e92", "#c06033", "#8976a0", "#ae8d37", "#5a8250", "#3770ad", "#a65374", "#b4b4b4")
    totals = distribution.groupby("sample_id")["donor_cells"].first()
    ticks = [f"{sid}\n(n={totals[sid]:,})" for sid in table.index]
    for i, label in enumerate(labels):
        color = colors[-1] if label == UNKNOWN else colors[i % (len(colors) - 1)]
        axis.bar(ticks, table[label], bottom=bottom, label=label, color=color, width=0.62)
        bottom += table[label].to_numpy()
    axis.set_title("Blind cell-type predictions by donor", loc="left")
    axis.set_ylabel("Share of donor cells")
    axis.set_ylim(0, 1)
    axis.yaxis.set_major_formatter(PercentFormatter(1))
    axis.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)
    figure.savefig(path, dpi=150)


def plot_marker_expression(
    path: Path, expression: pd.DataFrame, predictions: pd.DataFrame,
    coverage: pd.DataFrame, labels: list[str],
) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import Normalize
    from matplotlib.figure import Figure

    genes = coverage.loc[coverage["used_for_scoring"], "gene_symbol"].drop_duplicates().tolist()
    donors = predictions["sample_id"].unique()
    figure = Figure(figsize=(max(8, 0.42 * len(genes) + 3.3), 3.3 * len(donors) + 1), layout="constrained")
    FigureCanvasAgg(figure)
    figure.suptitle("Scoring marker expression by donor and predicted type", fontsize=14)
    axes = figure.subplots(len(donors), 1, squeeze=False).ravel()
    if not genes:
        axes[0].text(0.5, 0.5, "No marker panel met the coverage requirement", ha="center")
        for axis in axes:
            axis.set_axis_off()
        figure.savefig(path, dpi=150)
        return
    values = expression[genes].to_numpy()
    scale = Normalize(vmin=0, vmax=max(1.0, float(values.max())))
    for axis, sid in zip(axes, donors, strict=True):
        for row, label in enumerate(labels):
            group = predictions["sample_id"].eq(sid) & predictions["predicted_type"].eq(label)
            if group.any():
                m = values[group.to_numpy()]
                dots = axis.scatter(
                    np.arange(len(genes)), np.full(len(genes), row),
                    s=120 * (m > 0).mean(axis=0), c=m.mean(axis=0), cmap="viridis",
                    norm=scale, linewidths=0,
                )
        axis.set_title(sid, loc="left")
        axis.set_xticks(range(len(genes)), genes, rotation=45, ha="right", fontsize=8)
        axis.set_yticks(range(len(labels)), labels, fontsize=8)
        axis.set_xlim(-0.6, len(genes) - 0.4)
        axis.set_ylim(len(labels) - 0.5, -0.5)
        axis.grid(axis="y", alpha=0.2)
    figure.colorbar(dots, ax=axes, shrink=0.7, label="Mean log1p expression")
    axes[-1].set_xlabel("Dot area represents the fraction of cells with detected expression")
    figure.savefig(path, dpi=150)
