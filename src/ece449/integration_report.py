import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from .annotation import UNKNOWN

BRANCHES = {"pca": "Uncorrected PCA", "harmony": "Harmony on the same PCA"}
REVIEW_COLUMNS = (
    "review_reason", "cell_id", "sample_id", "source_cell_id", "predicted_type",
    "pca_n_neighbors", "pca_same_donor", "pca_typed_neighbors", "pca_matching_type",
    "harmony_n_neighbors", "harmony_same_donor", "harmony_typed_neighbors", "harmony_matching_type",
    "pca_neighbor_types", "harmony_neighbor_types", "pca_neighbor_keys", "harmony_neighbor_keys",
)


def plot_umap_pair(
    path: Path, embeddings: dict[str, np.ndarray], groups: np.ndarray, legend: list[str],
    caption: str, palette: list[str],
) -> None:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    figure = Figure(figsize=(12.7, 6))
    FigureCanvasAgg(figure)
    axes = figure.subplots(1, 2)
    colors = dict(zip(legend, palette, strict=True))
    draw_order = sorted(legend, key=lambda label: (label != UNKNOWN, -int((groups == label).sum())))
    for branch, axis in zip(BRANCHES, axes, strict=True):
        coordinates = embeddings[branch]
        for label in draw_order:
            points = coordinates[groups == label]
            axis.scatter(points[:, 0], points[:, 1], s=4, color=colors[label], alpha=0.74, linewidths=0)
        axis.set_title(BRANCHES[branch], loc="left")
        axis.set_xlabel("UMAP 1")
        axis.set_ylabel("UMAP 2")
        axis.set_aspect("equal", adjustable="box")
        axis.set_xticks([])
        axis.set_yticks([])
        axis.spines[["top", "right"]].set_visible(False)
    handles = [
        Line2D([], [], color=colors[label], marker="o", markersize=6, linestyle="none", label=label)
        for label in legend
    ]
    figure.legend(handles=handles, loc="center left", bbox_to_anchor=(0.84, 0.53), frameon=False)
    figure.subplots_adjust(left=0.055, right=0.83, top=0.94, bottom=0.15, wspace=0.15)
    figure.text(0.055, 0.045, caption + " UMAP layouts are fitted separately.", fontsize=9)
    figure.savefig(path, dpi=160)


def review_neighborhoods(
    obs: pd.DataFrame, predicted: pd.Series, graphs: dict,
) -> pd.DataFrame:
    samples = obs["sample_id"].to_numpy()
    types = predicted.to_numpy()
    keys = obs.index.to_numpy()
    candidates = []
    for i, label in enumerate(types):
        if label == UNKNOWN:
            continue
        details = {}
        for name, graph in graphs.items():
            neighbors = graph.indices[graph.indptr[i]:graph.indptr[i + 1]]
            neighbors = neighbors[neighbors != i]
            details[name] = (
                neighbors,
                int((samples[neighbors] == samples[i]).sum()),
                int((types[neighbors] != UNKNOWN).sum()),
                int((types[neighbors] == label).sum()),
            )
        before, after = details["pca"], details["harmony"]
        if len(before[0]) == 0 or len(after[0]) == 0:
            continue
        before_donor, after_donor = before[1] / len(before[0]), after[1] / len(after[0])
        before_type = before[3] / before[2] if before[2] else 0
        after_type = after[3] / after[2] if after[2] else 0
        if min(before[2], after[2]) >= 6 and before_type >= 0.80 and after_type <= 0.55:
            reason = "possible_type_overlap"
            priority = before_type - after_type
        elif min(before_donor, after_donor) >= 0.85 and after_type >= 0.67 and after[2] >= 6:
            reason = "persistent_same_donor_neighborhood"
            priority = after_donor
        else:
            continue
        candidates.append((reason, samples[i], label, -priority, str(keys[i]), i, details))

    rows = []
    seen = set()
    for reason, sample, label, _, key, i, details in sorted(candidates):
        group = (reason, sample, label)
        if group in seen:
            continue
        seen.add(group)
        row = {
            "review_reason": reason, "cell_id": key, "sample_id": sample,
            "source_cell_id": obs.iloc[i]["source_cell_id"], "predicted_type": label,
        }
        for name, (neighbors, donor, typed, same_type) in details.items():
            row.update({
                f"{name}_n_neighbors": len(neighbors),
                f"{name}_same_donor": donor,
                f"{name}_typed_neighbors": typed,
                f"{name}_matching_type": same_type,
                f"{name}_neighbor_types": json.dumps(Counter(types[neighbors]), sort_keys=True),
                f"{name}_neighbor_keys": json.dumps(keys[neighbors].tolist()),
            })
        rows.append(row)
    return pd.DataFrame(rows, columns=REVIEW_COLUMNS)
