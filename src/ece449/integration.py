import hashlib
import json
import platform
import re
import shlex
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from scipy.sparse import isspmatrix_csr

from .annotation import KEY_COLUMNS, UNKNOWN, load_analysis
from .cohort import ValidationError, sha256
from .integration_report import BRANCHES, plot_umap_pair, review_neighborhoods


def load_config(contents: bytes) -> dict:
    try:
        config = yaml.safe_load(contents)
        hvg, pca = config["hvg"], config["pca"]
        neighbors, umap, harmony = config["neighbors"], config["umap"], config["harmony"]
        integers = (
            hvg["n_top_genes"], hvg["n_bins"], pca["n_components"], neighbors["n_neighbors"],
            umap["n_epochs"], harmony["max_iterations"],
        )
        numbers = (umap["min_dist"], umap["spread"], harmony["theta"], harmony["lambda"])
        if (
            not isinstance(config["version"], str) or not config["version"].strip()
            or type(config["seed"]) is not int or not 0 <= config["seed"] <= 2**32 - 1
            or any(type(value) is not int or value < 2 for value in integers)
            or any(type(value) not in (int, float) or not np.isfinite(value) or value <= 0 for value in numbers)
            or umap["min_dist"] > umap["spread"]
            or hvg["flavor"] != "seurat" or pca["solver"] != "arpack" or pca["zero_center"] is not True
            or neighbors["algorithm"] != "brute" or neighbors["metric"] != "euclidean"
            or umap["init"] != "spectral" or harmony["batch_key"] != "sample_id"
        ):
            raise ValidationError("invalid or unsupported Task 4 integration settings")
    except (KeyError, TypeError, yaml.YAMLError):
        raise ValidationError("integration config is missing required settings or is not valid YAML") from None
    return config


def align_predictions(obs: pd.DataFrame, predictions: pd.DataFrame, classes: list[str]) -> pd.Series:
    if UNKNOWN not in classes or len(set(classes)) != len(classes) or any(not name.strip() for name in classes):
        raise ValidationError("class definitions must be unique and include Unknown")
    if predictions.duplicated(KEY_COLUMNS).any() or obs.duplicated(KEY_COLUMNS).any():
        raise ValidationError("input cells and Task 3 predictions require unique composite cell keys")
    input_keys = pd.MultiIndex.from_frame(obs[KEY_COLUMNS])
    indexed = predictions.set_index(KEY_COLUMNS)["predicted_type"]
    missing, extra = input_keys.difference(indexed.index), indexed.index.difference(input_keys)
    if len(missing) or len(extra):
        raise ValidationError(f"prediction key mismatch: {len(missing)} missing, {len(extra)} extra")
    if not indexed.isin(classes).all():
        raise ValidationError("prediction table contains an undefined class")
    return pd.Series(indexed.reindex(input_keys).to_numpy(), index=obs.index, name="predicted_type")


def load_predictions(
    predictions: Path, definitions: Path, obs: pd.DataFrame, source: dict,
) -> tuple[pd.Series, list[str], dict[str, str]]:
    if (
        predictions.parent != definitions.parent
        or predictions.name != "predictions.tsv"
        or definitions.name != "class_definitions.tsv"
    ):
        raise ValidationError("predictions.tsv and class_definitions.tsv must belong to the same Task 3 run")
    manifest_path = predictions.with_name("run_manifest.json")
    manifest = json.loads(manifest_path.read_bytes())
    hashes = {
        "predictions_sha256": sha256(predictions),
        "class_definitions_sha256": sha256(definitions),
        "task3_manifest_sha256": sha256(manifest_path),
    }
    if (
        manifest.get("mode") != "blind_cohort"
        or manifest.get("upstream_run_id") != source["upstream_run_id"]
        or manifest.get("upstream_manifest_sha256") != source["upstream_manifest_sha256"]
        or manifest.get("input_sha256") != source["input_sha256"]
        or manifest.get("input_shape") != source["input_shape"]
        or manifest.get("n_predictions") != len(obs)
        or sorted(manifest.get("donors", [])) != sorted(obs["sample_id"].unique())
        or manifest.get("outputs_sha256", {}).get(predictions.name) != hashes["predictions_sha256"]
        or manifest.get("outputs_sha256", {}).get(definitions.name) != hashes["class_definitions_sha256"]
    ):
        raise ValidationError("Task 3 outputs or upstream identity do not match the formal manifests")
    table = pd.read_csv(predictions, sep="\t", dtype=str, keep_default_na=False)
    definitions_table = pd.read_csv(definitions, sep="\t", dtype=str, keep_default_na=False)
    if not set([*KEY_COLUMNS, "predicted_type"]) <= set(table) or "predicted_type" not in definitions_table:
        raise ValidationError("Task 3 tables are missing cell key or predicted-type columns")
    classes = definitions_table["predicted_type"].tolist()
    return align_predictions(obs, table, classes), classes, {**hashes, "task3_run_id": manifest["run_id"]}


def fit_embeddings(source: ad.AnnData, config: dict) -> tuple[ad.AnnData, pd.DataFrame]:
    import scanpy as sc
    from threadpoolctl import threadpool_limits

    seed = config["seed"]
    hvg, pca, neighbors, umap, harmony = (
        config["hvg"], config["pca"], config["neighbors"], config["umap"], config["harmony"]
    )
    if hvg["n_top_genes"] > source.n_vars or neighbors["n_neighbors"] >= source.n_obs:
        raise ValidationError("configured feature or neighborhood size exceeds the input dimensions")

    result = source.copy()
    with threadpool_limits(limits=1):
        stats = sc.pp.highly_variable_genes(
            result, flavor=hvg["flavor"], n_top_genes=hvg["n_top_genes"], n_bins=hvg["n_bins"], inplace=False,
        )
        selected = stats.loc[stats["highly_variable"] & np.isfinite(stats["dispersions_norm"])]
        selected = selected.sort_values("dispersions_norm", ascending=False, kind="stable").head(hvg["n_top_genes"])
        if len(selected) != hvg["n_top_genes"] or pca["n_components"] >= min(len(selected), source.n_obs):
            raise ValidationError("the input has too few finite HVGs or cells for the configured PCA")
        result.var["highly_variable"] = result.var_names.isin(selected.index)
        sc.pp.pca(
            result, n_comps=pca["n_components"], zero_center=pca["zero_center"],
            svd_solver=pca["solver"], mask_var="highly_variable", random_state=seed, dtype="float32",
        )
        sc.external.pp.harmony_integrate(
            result, harmony["batch_key"], basis="X_pca", adjusted_basis="X_harmony",
            theta=harmony["theta"], lamb=harmony["lambda"], max_iter_harmony=harmony["max_iterations"],
            random_state=seed, verbose=False,
        )
        if result.obsm["X_harmony"].shape != result.obsm["X_pca"].shape or not np.isfinite(result.obsm["X_harmony"]).all():
            raise ValidationError("Harmony returned invalid corrected PCA coordinates")

        for name in BRANCHES:
            # The named exact backend also trims stored distances to the UMAP neighborhood.
            neighbors_key = f"{name}_neighbors"
            sc.pp.neighbors(
                result, n_neighbors=neighbors["n_neighbors"], use_rep=f"X_{name}", metric=neighbors["metric"],
                method="umap", transformer="sklearn", key_added=neighbors_key, random_state=seed,
            )
            sc.tl.umap(
                result, neighbors_key=neighbors_key, min_dist=umap["min_dist"], spread=umap["spread"],
                maxiter=umap["n_epochs"], init_pos=umap["init"], random_state=seed,
            )
            result.obsm[f"X_umap_{name}"] = result.obsm.pop("X_umap")
            result.uns[f"umap_{name}"] = result.uns.pop("umap")

    hvg_table = stats.loc[result.var["highly_variable"], ["means", "dispersions", "dispersions_norm"]].copy()
    hvg_table.insert(0, "pca_feature_order", np.arange(1, len(hvg_table) + 1))
    return result, hvg_table


def same_csr(left, right) -> bool:
    return (
        isspmatrix_csr(left) and isspmatrix_csr(right) and left.shape == right.shape
        and left.dtype == right.dtype
        and np.array_equal(left.indptr, right.indptr)
        and np.array_equal(left.indices, right.indices)
        and np.array_equal(left.data, right.data)
    )


def verify_integrated(path: Path, source: ad.AnnData, fitted: ad.AnnData, config: dict) -> dict:
    result = ad.read_h5ad(path)
    pcs = config["pca"]["n_components"]
    shapes = {
        "X_pca": (source.n_obs, pcs), "X_harmony": (source.n_obs, pcs),
        "X_umap_pca": (source.n_obs, 2), "X_umap_harmony": (source.n_obs, 2),
    }
    if (
        result.shape != source.shape
        or not result.obs.equals(source.obs)
        or not result.var.drop(columns="highly_variable").equals(source.var)
        or int(result.var["highly_variable"].sum()) != config["hvg"]["n_top_genes"]
        or not result.var["highly_variable"].equals(fitted.var["highly_variable"])
        or set(result.layers) != {"counts"}
        or not same_csr(result.X, source.X)
        or not same_csr(result.layers["counts"], source.layers["counts"])
        or result.raw is not None or not result.obs_names.is_unique or not result.var_names.is_unique
    ):
        raise ValidationError("integrated H5AD changed the input cell keys, gene keys, matrices, or HVG mask")

    if set(result.obsm) != set(shapes):
        raise ValidationError("integrated H5AD is missing required embeddings")
    for name, shape in shapes.items():
        values = result.obsm[name]
        if values.shape != shape or not np.isfinite(values).all() or not np.array_equal(values, fitted.obsm[name]):
            raise ValidationError(f"invalid round-trip for {name}")
    if set(result.obsp) != set(fitted.obsp) or len(result.obsp) != 4:
        raise ValidationError("integrated H5AD is missing the two neighbor graphs")
    for name, graph in result.obsp.items():
        if (
            graph.shape != (source.n_obs, source.n_obs)
            or not same_csr(graph, fitted.obsp[name])
            or not np.isfinite(graph.data).all() or np.any(graph.data < 0)
            or np.any(graph.getnnz(axis=1) == 0)
        ):
            raise ValidationError(f"invalid round-trip for {name}")
    degree = config["neighbors"]["n_neighbors"] - 1
    for name in BRANCHES:
        distances = result.obsp[f"{name}_neighbors_distances"]
        if np.any(distances.getnnz(axis=1) != degree) or np.any(distances.diagonal()):
            raise ValidationError(f"{name} distances do not match the configured non-self neighborhood")
    base_params = result.uns["pca_neighbors"]["params"]
    harmony_params = result.uns["harmony_neighbors"]["params"]
    if (
        base_params.get("use_rep") != "X_pca" or harmony_params.get("use_rep") != "X_harmony"
        or {key: value for key, value in base_params.items() if key != "use_rep"}
        != {key: value for key, value in harmony_params.items() if key != "use_rep"}
        or result.uns["umap_pca"]["params"] != result.uns["umap_harmony"]["params"]
    ):
        raise ValidationError("branches differ in neighbor or UMAP settings")
    if result.uns.get("integration", {}).get("config_sha256") != fitted.uns["integration"]["config_sha256"]:
        raise ValidationError("integrated H5AD provenance failed round-trip verification")
    return {name: list(shape) for name, shape in shapes.items()}


def integrate(args) -> None:
    root = args.root.resolve()
    runs = root / "runs"
    source_path = (root / args.input).resolve()
    predictions_path = (root / args.predictions).resolve()
    definitions_path = (
        (root / args.class_definitions).resolve() if args.class_definitions
        else predictions_path.with_name("class_definitions.tsv")
    )
    config_path = (root / args.config).resolve()
    if not all(path.is_relative_to(runs) for path in (source_path, predictions_path, definitions_path)):
        raise ValidationError("integration requires verified Task 2 and Task 3 files under runs/")
    if not any(config_path.is_relative_to(root / folder) for folder in ("configs", "runs")):
        raise ValidationError("integration config must come from configs/ or runs/")
    run_id = args.run_id or f"task4-{datetime.now(timezone.utc):%Y%m%dT%H%M%S%fZ}"
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", run_id):
        raise ValidationError("run ID must be a single directory name")
    destination = runs / run_id
    if destination.exists():
        raise ValidationError(f"run already exists: runs/{run_id}")

    source, provenance = load_analysis(source_path)
    predicted, classes, task3 = load_predictions(predictions_path, definitions_path, source.obs, provenance)
    config_contents = config_path.read_bytes()
    config = load_config(config_contents)
    paths = {
        "task2_h5ad": (source_path, provenance["input_sha256"]),
        "task2_manifest": (source_path.with_name("run_manifest.json"), provenance["upstream_manifest_sha256"]),
        "task3_predictions": (predictions_path, task3["predictions_sha256"]),
        "task3_class_definitions": (definitions_path, task3["class_definitions_sha256"]),
        "task3_manifest": (predictions_path.with_name("run_manifest.json"), task3["task3_manifest_sha256"]),
    }
    run_path = destination.relative_to(root).as_posix()
    command = shlex.join([
        ".venv/bin/analyze", "integrate", "--input", source_path.relative_to(root).as_posix(),
        "--predictions", predictions_path.relative_to(root).as_posix(),
        "--class-definitions", definitions_path.relative_to(root).as_posix(),
        "--config", f"{run_path}/integration.yaml",
    ])
    config_hash = hashlib.sha256(config_contents).hexdigest()
    fitted, hvg = fit_embeddings(source, config)
    fitted.uns["integration"] = {
        "run_id": run_id, "config_sha256": config_hash,
        "task2_run_id": provenance["upstream_run_id"], "task3_run_id": task3["task3_run_id"],
        "predictions_use": "plotting_and_blind_review_only",
    }
    donors = source.obs["sample_id"].value_counts().sort_index().to_dict()
    graphs = {name: fitted.obsp[f"{name}_neighbors_distances"] for name in BRANCHES}
    cases = review_neighborhoods(source.obs, predicted, graphs)
    colors = ["#317e92", "#c06033", "#8976a0", "#ae8d37", "#5a8250", "#3770ad", "#a65374"]
    layouts = {name: fitted.obsm[f"X_umap_{name}"] for name in BRANCHES}
    with TemporaryDirectory(prefix=".task4-", dir=runs) as directory:
        stage = Path(directory)
        fitted.write_h5ad(stage / "integrated.h5ad", compression="gzip", convert_strings_to_categoricals=False)
        shapes = verify_integrated(stage / "integrated.h5ad", source, fitted, config)
        hvg.to_csv(stage / "highly_variable_genes.tsv", sep="\t", lineterminator="\n")
        cases.to_csv(stage / "review_cases.tsv", sep="\t", index=False, lineterminator="\n")
        plot_umap_pair(
            stage / "umap_by_donor.png", layouts, source.obs["sample_id"].to_numpy(),
            list(donors), "Colors indicate the recorded donor accession.", ["#0072b2", "#d55e00", "#009e73"],
        )
        known_colors = iter(colors * (len(classes) // len(colors) + 1))
        plot_umap_pair(
            stage / "umap_by_predicted_type.png", layouts, predicted.to_numpy(), classes,
            "Colors are Task 3 blind predictions, including Unknown.",
            ["#b4b4b4" if name == UNKNOWN else next(known_colors) for name in classes],
        )
        (stage / "integration.yaml").write_bytes(config_contents)
        (stage / "reproduce.txt").write_text(command + "\n", encoding="utf-8")
        (stage / "handoff.md").write_text(
            "# Task 4 handoff\n\n"
            "Use integrated.h5ad, integration.yaml, and run_manifest.json for Task 6. "
            "Compare obsm['X_pca'] and obsm['X_harmony'] on the same cells after reference matching. "
            "Match by sample_id and source_cell_id. The UMAP coordinates are for visualization.\n\n"
            "Task 3 blind predictions were used only for coloring and case selection. "
            "The review_cases.tsv table records local candidates for possible type overlap or persistent donor separation. "
            "Neighborhood counts are descriptive for those cells. Use the frozen Task 6 evaluation "
            "protocol for cohort-level mixing and separation comparisons after unblinding.\n",
            encoding="utf-8",
        )
        if any(sha256(path) != digest for path, digest in paths.values()):
            raise ValidationError("an upstream input changed during integration")
        manifest = {
            "run_id": run_id, "task2_run_id": provenance["upstream_run_id"], "task3_run_id": task3["task3_run_id"],
            "inputs": {
                name: {"path": path.relative_to(root).as_posix(), "sha256": digest}
                for name, (path, digest) in paths.items()
            },
            "config_sha256": config_hash, "n_cells": source.n_obs, "n_genes": source.n_vars,
            "n_hvg": len(hvg), "donor_counts": donors, "embeddings": shapes,
            "neighbor_graphs": list(fitted.obsp), "n_unknown_predictions": int(predicted.eq(UNKNOWN).sum()),
            "reproduce_command": command,
            "software_versions": {
                "python": platform.python_version(),
                **{name: version(name) for name in (
                    "anndata", "matplotlib", "numpy", "pandas", "scipy", "scanpy",
                    "harmonypy", "scikit-learn", "umap-learn", "numba", "threadpoolctl",
                )},
            },
            "outputs_sha256": {file.name: sha256(file) for file in sorted(stage.iterdir())},
        }
        (stage / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        stage.rename(destination)
    print(f"verified {source.n_obs:,} cells × {source.n_vars:,} genes; {len(hvg):,} shared HVGs")
    print(f"verified four embeddings and both neighbor graphs; outputs: {run_path}/")
