import io
import json
import re
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from scipy.sparse import isspmatrix_csr

from .cohort import ValidationError, sha256

KEY_COLUMNS = ["sample_id", "source_cell_id"]
MARKER_COLUMNS = ["cell_type", "gene_symbol", "role", "source", "evidence"]
UNKNOWN = "Unknown"
UNKNOWN_REASONS = (
    "insufficient_available_markers",
    "low_primary_expression",
    "insufficient_detected_markers",
    "low_marker_score",
    "ambiguous_margin",
)
BLIND_OBS_COLUMNS = {
    *KEY_COLUMNS, "barcode", "total_counts", "n_genes_by_counts",
    "fail_min_total_counts", "fail_min_detected_genes", "qc_pass", "qc_reason",
}


@dataclass(frozen=True)
class AnnotationConfig:
    version: str
    primary_weight: float
    support_weight: float
    min_available: int
    min_detected: int
    min_score: float
    min_margin: float
    descriptions: dict[str, str]
    min_primary: dict[str, float]


def load_configuration(contents: bytes) -> AnnotationConfig:
    try:
        config = yaml.safe_load(contents)
        scoring = config["scoring"]
        classes = config["cell_types"]
        thresholds = {
            name: definition["min_primary_expression"] for name, definition in classes.items()
        }
        settings = AnnotationConfig(
            version=config["version"],
            primary_weight=scoring["primary_weight"],
            support_weight=scoring["support_weight"],
            min_available=scoring["min_available_markers_per_type"],
            min_detected=scoring["min_detected_markers_per_cell"],
            min_score=scoring["min_top_score"],
            min_margin=scoring["min_score_margin"],
            descriptions={name: definition["description"] for name, definition in classes.items()},
            min_primary=thresholds,
        )
        numbers = (
            settings.primary_weight, settings.support_weight, settings.min_score,
            settings.min_margin, *thresholds.values(),
        )
        if (
            scoring["method"] != "weighted_mean_log1p"
            or not isinstance(settings.version, str) or not settings.version.strip()
            or not isinstance(config["rationale"], str) or not config["rationale"].strip()
            or len(classes) < 2
            or any(re.fullmatch(r"[a-z][a-z0-9_]*", name) is None for name in classes)
            or any(not isinstance(text, str) or not text.strip() for text in settings.descriptions.values())
            or any(type(x) is not int or x < 2 for x in (settings.min_available, settings.min_detected))
            or any(type(x) not in (float, int) or not np.isfinite(x) or x <= 0 for x in numbers)
        ):
            raise ValidationError("annotation config contains invalid scoring settings or class definitions")
    except (KeyError, AttributeError, TypeError, yaml.YAMLError):
        raise ValidationError("annotation config is missing required settings or is not valid YAML") from None
    return settings


def load_markers(contents: bytes, config: AnnotationConfig) -> pd.DataFrame:
    markers = pd.read_csv(io.BytesIO(contents), sep="\t", dtype=str, keep_default_na=False)
    if (
        markers.columns.tolist() != MARKER_COLUMNS
        or markers.eq("").any().any()
        or markers.duplicated(["cell_type", "gene_symbol"]).any()
        or set(markers["cell_type"]) != set(config.descriptions)
        or not markers["role"].isin(["primary", "support"]).all()
        or not markers["source"].str.startswith("https://").all()
        or set(markers.loc[markers["role"] == "primary", "cell_type"]) != set(config.descriptions)
    ):
        raise ValidationError("marker table must define cited, unique markers and a primary marker for every class")
    return markers


def load_analysis(path: Path) -> tuple[ad.AnnData, dict]:
    if path.name != "analysis.h5ad" or not path.is_file():
        raise ValidationError("a Task 2 analysis.h5ad is required")
    manifest_path = path.with_name("run_manifest.json")
    manifest = json.loads(manifest_path.read_bytes())
    manifest_hash = sha256(manifest_path)
    digest = sha256(path)
    if manifest.get("mode") != "build" or manifest.get("outputs_sha256", {}).get(path.name) != digest:
        raise ValidationError("input does not match the verified Task 2 build manifest")
    try:
        data = ad.read_h5ad(path)
    except Exception:
        raise ValidationError("analysis.h5ad could not be reopened") from None
    if (
        set(data.obs.columns) != BLIND_OBS_COLUMNS
        or data.obs_names.name != "cell_id"
        or list(data.var.columns) != ["source_gene_id"]
        or data.var_names.name != "gene_id"
        or not data.obs_names.is_unique
        or not data.var_names.is_unique
        or data.var["source_gene_id"].tolist() != data.var_names.tolist()
        or not data.obs["qc_pass"].eq(True).all()
        or data.raw is not None
        or any((data.obsm, data.varm, data.obsp, data.varp))
        or set(data.layers) != {"counts"}
    ):
        raise ValidationError("input is not a label-free Task 2 analysis H5AD")
    keys = list(zip(data.obs["sample_id"], data.obs["source_cell_id"], strict=True))
    if (
        len(set(keys)) != len(keys)
        or not all(re.fullmatch(r"GSM[0-9]+", sid) and cid.strip() for sid, cid in keys)
        or data.obs_names.tolist() != [f"{sid}:{cid}" for sid, cid in keys]
        or len({sid for sid, _ in keys}) != 3
        or data.uns.get("run_id") != manifest.get("run_id")
        or data.uns.get("input_manifest_sha256") != manifest.get("input_manifest_sha256")
    ):
        raise ValidationError("input cell keys, cohort, or Task 2 provenance failed verification")
    normalization = data.uns.get("normalization", {})
    if (
        normalization != manifest.get("normalization")
        or normalization.get("method") != "per_cell_total_then_natural_log1p"
        or not isspmatrix_csr(data.X)
        or data.X.dtype.kind != "f"
        or not np.isfinite(data.X.data).all()
        or np.any(data.X.data < 0)
    ):
        raise ValidationError("input X is not the verified, finite Task 2 log1p expression matrix")
    return data, {
        "input_sha256": digest,
        "input_shape": [data.n_obs, data.n_vars],
        "upstream_run_id": manifest["run_id"],
        "upstream_manifest_sha256": manifest_hash,
        "normalization": manifest["normalization"],
    }


def marker_evidence(
    data: ad.AnnData, markers: pd.DataFrame, config: AnnotationConfig,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    coverage = markers.copy()
    coverage["present_in_input"] = coverage["gene_symbol"].isin(data.var_names)
    coverage["used_for_scoring"] = False
    definitions = []
    for name, description in config.descriptions.items():
        panel = coverage.loc[coverage["cell_type"] == name]
        present = panel.loc[panel["present_in_input"]]
        primary = present.loc[present["role"] == "primary", "gene_symbol"]
        enabled = len(present) >= config.min_available and not primary.empty
        coverage.loc[present.index, "used_for_scoring"] = enabled
        definitions.append({
            "predicted_type": name,
            "description": description,
            "primary_markers_in_input": ",".join(primary),
            "scoring_markers_in_input": ",".join(present["gene_symbol"]) if enabled else "",
            "n_markers_available": len(present),
            "scoring_enabled": enabled,
            "min_primary_expression": config.min_primary[name],
        })

    def action(row):
        if not row["present_in_input"]:
            return "absent_excluded_from_score"
        return "used" if row["used_for_scoring"] else "panel_below_coverage_requirement"

    coverage["handling"] = coverage.apply(action, axis=1)
    gene_ids = coverage.loc[coverage["used_for_scoring"], "gene_symbol"].drop_duplicates().tolist()
    expression = pd.DataFrame(
        data[:, gene_ids].X.toarray(), index=data.obs_names, columns=gene_ids,
    )
    definitions.append({
        "predicted_type": UNKNOWN,
        "description": "Abstention due to insufficient marker evidence, panel coverage, or score separation",
        "primary_markers_in_input": "",
        "scoring_markers_in_input": "",
        "n_markers_available": 0,
        "scoring_enabled": False,
        "min_primary_expression": None,
    })
    return coverage, pd.DataFrame(definitions), expression


def predict(
    keys: pd.DataFrame, expression: pd.DataFrame, coverage: pd.DataFrame, config: AnnotationConfig,
) -> pd.DataFrame:
    classes = list(config.descriptions)
    dims = (len(keys), len(classes))
    scores = np.full(dims, -np.inf)
    detection = np.zeros(dims, dtype=int)
    primary_max = np.zeros(dims)
    available = np.zeros(len(classes), dtype=int)
    for column, label in enumerate(classes):
        panel = coverage.loc[(coverage["cell_type"] == label) & coverage["used_for_scoring"]]
        if panel.empty:
            continue
        values = expression[panel["gene_symbol"]].to_numpy()
        primary = panel["role"].eq("primary").to_numpy()
        weights = np.where(primary, config.primary_weight, config.support_weight)
        scores[:, column] = np.average(values, axis=1, weights=weights)
        detection[:, column] = (values > 0).sum(axis=1)
        primary_max[:, column] = values[:, primary].max(axis=1)
        available[column] = values.shape[1]

    primary_ok = (available > 0) & (primary_max >= list(config.min_primary.values()))
    detection_ok = primary_ok & (detection >= config.min_detected)
    qualified = detection_ok & (scores >= config.min_score)
    has_candidate = qualified.any(axis=1)
    # Rank only qualified types for calls. Raw leaders are diagnostic when no type qualifies.
    ranking = np.where(has_candidate[:, None] & ~qualified, -np.inf, scores)
    top, second = np.argsort(-ranking, axis=1, kind="stable")[:, :2].T
    row = np.arange(len(keys))
    top_score, second_score = ranking[row, top], ranking[row, second]
    margin = np.full(len(keys), np.nan)
    two_scores = np.isfinite(top_score) & np.isfinite(second_score)
    margin[two_scores] = top_score[two_scores] - second_score[two_scores]

    reason = np.select(
        [
            np.full(len(keys), np.count_nonzero(available) < 2),
            ~primary_ok.any(axis=1),
            ~detection_ok.any(axis=1),
            ~has_candidate,
            two_scores & (margin < config.min_margin),
        ],
        UNKNOWN_REASONS,
        default="",
    )
    result = keys[KEY_COLUMNS].copy()
    names = np.asarray(classes)
    result["predicted_type"] = np.where(reason == "", names[top], UNKNOWN)
    result["top_type"] = np.where(np.isfinite(top_score), names[top], "")
    result["runner_up_type"] = np.where(np.isfinite(second_score), names[second], "")
    result["top_score"] = np.where(np.isfinite(top_score), top_score, np.nan)
    result["second_score"] = np.where(np.isfinite(second_score), second_score, np.nan)
    result["score_margin"] = margin
    result["primary_expression"] = np.where(np.isfinite(top_score), primary_max[row, top], np.nan)
    result["effective_marker_count"] = detection[row, top]
    result["available_marker_count"] = available[top]
    result["n_qualified_types"] = qualified.sum(axis=1)
    result["unknown_reason"] = reason
    return result
