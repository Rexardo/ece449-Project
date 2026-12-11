"""Freeze, log, and compare the Task 5 blind workflow."""
import argparse
import csv
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from importlib.metadata import distributions
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

STAGES = ("build", "annotate", "integrate")
REFERENCES = {
    "build": ("task2-qc-v1-final", ("qc.yaml",)),
    "annotate": ("task3-annotation-v1", ("annotation.yaml", "markers.tsv")),
    "integrate": ("task4-harmony-v1-final", ("integration.yaml",)),
}
ARMS = {"task5-manual": "human", "task5-agent": "agent", "task5-agent-rerun": "agent"}
KEYS = ["sample_id", "source_cell_id"]
DONORS = {"GSM2230757": 1929, "GSM2230758": 1712, "GSM2230759": 3588}
EMBEDDINGS = ("X_pca", "X_harmony", "X_umap_pca", "X_umap_harmony")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temporary.replace(path)


def environment():
    return {
        "python": platform.python_version(), "platform": platform.platform(),
        "packages": {d.metadata["Name"]: d.version for d in distributions()},
    }


def check_hashes(root, files):
    for name, expected in files.items():
        path = root / name
        require(path.is_file() and sha(path) == expected, f"missing or changed: {name}")


def freeze(repo):
    target = repo / "runs/task5-comparison"
    require(not target.exists(), "Task 5 protocol already exists and is frozen")
    require(not any((repo / "runs" / name).exists() for name in ARMS), "Task 5 run IDs must be unused")
    manifests, configs, inventory = {}, {}, {}
    for stage, (run, names) in REFERENCES.items():
        folder = repo / "runs" / run
        manifest = read_json(folder / "run_manifest.json")
        manifests[stage] = {
            "run_id": run, "sha256": sha(folder / "run_manifest.json"),
            "record": manifest,
        }
        inventory[stage] = sorted([*manifest["outputs_sha256"], "run_manifest.json"])
        for name in names:
            digest = manifest["outputs_sha256"][name]
            check_hashes(folder, {name: digest})
            check_hashes(repo, {f"configs/{name}": digest})
            configs[f"configs/{name}"] = digest
    previous = {stage: entry["record"] for stage, entry in manifests.items()}
    require(
        previous["annotate"]["input_sha256"] == previous["build"]["outputs_sha256"]["analysis.h5ad"]
        and previous["annotate"]["upstream_manifest_sha256"] == manifests["build"]["sha256"]
        and previous["integrate"]["inputs"]["task2_h5ad"]["sha256"] == previous["annotate"]["input_sha256"]
        and previous["integrate"]["inputs"]["task2_manifest"]["sha256"] == manifests["build"]["sha256"]
        and previous["integrate"]["inputs"]["task3_manifest"]["sha256"] == manifests["annotate"]["sha256"]
        and all(
            previous["integrate"]["inputs"][f"task3_{kind}"]["sha256"]
            == previous["annotate"]["outputs_sha256"][f"{kind}.tsv"]
            for kind in ("predictions", "class_definitions")
        ),
        "reference runs do not form the expected Task 2–4 chain",
    )
    manifest_path = "data/blind/manifest.tsv"
    with (repo / manifest_path).open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    input_files = {manifest_path: previous["build"]["input_manifest_sha256"]}
    require(len(rows) == 3 and {r["sample_id"] for r in rows} == set(DONORS), "expected three blind samples")
    for row in rows:
        name = f"data/blind/{row['sample_id']}/counts.h5ad"
        require(
            row["output_path"] == name
            and row["output_sha256"] == previous["build"]["inputs"][row["sample_id"]]["sha256"],
            "blind manifest disagrees with Task 2",
        )
        input_files[name] = row["output_sha256"]
    code_paths = sorted(
        [*repo.glob("src/ece449/*.py"), *repo.glob("skills/*/SKILL.md"),
         repo / "pyproject.toml", repo / "scripts/task5.py", repo / "tasks/task5-protocol.md"]
    )
    code = {p.relative_to(repo).as_posix(): sha(p) for p in code_paths}
    files = {**input_files, **configs, **code}
    check_hashes(repo, files)
    protocol = {
        "version": "task5-v1", "frozen_at": now(), "arms": ARMS, "stages": STAGES,
        "repository_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip(),
        "references": {s: {k: v for k, v in r.items() if k != "record"} for s, r in manifests.items()},
        "input_sha256": input_files, "config_sha256": configs, "code_sha256": code,
        "environment": environment(), "required_artifacts": inventory,
        "expected_counts": DONORS, "expected_genes": 20125,
        "tolerances": {"expression_scores": {"atol": 1e-6, "rtol": 1e-6},
                       "embeddings": {"atol": 1e-5, "rtol": 1e-6}},
        "runtime_env": {"NUMBA_NUM_THREADS": "1", "LOKY_MAX_CPU_COUNT": "1"},
    }
    target.mkdir(parents=True)
    write_json(target / "protocol.json", protocol)
    for name, role in ARMS.items():
        workspace = repo / "runs" / name
        workspace.mkdir()
        for relative in files:
            dst = workspace / relative
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(repo / relative, dst)
        check_hashes(workspace, files)
        shutil.copyfile(target / "protocol.json", workspace / "protocol.json")
        (workspace / "logs").mkdir()
        write_json(workspace / "run_manifest.json", {
            "run_id": name, "role": role, "status": "ready",
            "protocol_sha256": sha(workspace / "protocol.json"),
            "pre_run_setup": {"completed_at": now(), "action": "verified blind input, tool and configuration snapshots; isolated workspace prepared"},
            "commands": [], "interventions": [], "diagnostics": [],
        })
        print(f"Ready: {workspace.relative_to(repo)}")


def workspace_state(root):
    manifest = read_json(root / "run_manifest.json")
    require(manifest["protocol_sha256"] == sha(root / "protocol.json"), "frozen protocol changed")
    protocol = read_json(root / "protocol.json")
    require(protocol["arms"].get(manifest["run_id"]) == manifest["role"], "unexpected comparison arm")
    return protocol, manifest


def stage_path(root, stage):
    return root / "runs" / f"{root.name}-{stage}"


def stage_command(root, stage):
    before = stage_path(root, "build").relative_to(root)
    ann = stage_path(root, "annotate").relative_to(root)
    flags = {
        "build": ["ece449.prepare", "build"],
        "annotate": ["ece449.analyze", "annotate", "--input", str(before / "analysis.h5ad")],
        "integrate": ["ece449.analyze", "integrate", "--input", str(before / "analysis.h5ad"),
                      "--predictions", str(ann / "predictions.tsv"),
                      "--class-definitions", str(ann / "class_definitions.tsv")],
    }
    return [sys.executable, "-m", *flags[stage], "--run-id", stage_path(root, stage).name]


def validate_stage(root, protocol, stage):
    path = stage_path(root, stage)
    record = read_json(path / "run_manifest.json")
    required = set(protocol["required_artifacts"][stage])
    require(set(record["outputs_sha256"]) | {"run_manifest.json"} == required, f"{stage} artifact inventory differs")
    check_hashes(path, record["outputs_sha256"])
    for config in REFERENCES[stage][1]:
        require(record["outputs_sha256"][config] == protocol["config_sha256"][f"configs/{config}"], f"{stage} config changed")
    if stage == "build":
        require(
            record["input_manifest_sha256"] == protocol["input_sha256"]["data/blind/manifest.tsv"]
            and {d["path"]: d["sha256"] for d in record["inputs"].values()}
            == {p: h for p, h in protocol["input_sha256"].items() if p.endswith(".h5ad")},
            "build input provenance differs",
        )
    elif stage == "annotate":
        upstream = stage_path(root, "build")
        require(
            record["input_sha256"] == sha(upstream / "analysis.h5ad")
            and record["upstream_manifest_sha256"] == sha(upstream / "run_manifest.json"),
            "annotation upstream mismatch",
        )
    else:
        check_hashes(root, {item["path"]: item["sha256"] for item in record["inputs"].values()})
        require(
            {key: item["path"] for key, item in record["inputs"].items()} == {
                "task2_h5ad": (stage_path(root, "build") / "analysis.h5ad").relative_to(root).as_posix(),
                "task2_manifest": (stage_path(root, "build") / "run_manifest.json").relative_to(root).as_posix(),
                "task3_predictions": (stage_path(root, "annotate") / "predictions.tsv").relative_to(root).as_posix(),
                "task3_class_definitions": (stage_path(root, "annotate") / "class_definitions.tsv").relative_to(root).as_posix(),
                "task3_manifest": (stage_path(root, "annotate") / "run_manifest.json").relative_to(root).as_posix(),
            },
            "integration upstream mismatch",
        )
    return {f"{path.relative_to(root)}/{name}": sha(path / name) for name in sorted(required)}


def step(root, stage):
    protocol, manifest = workspace_state(root)
    require(manifest["status"] != "verified", "verified run is sealed")
    succeeded = [row["step"] for row in manifest["commands"] if row.get("validated")]
    require(succeeded == list(STAGES[:STAGES.index(stage)]), "run build, annotate, integrate in sequence")
    require(not stage_path(root, stage).exists(), "stage directory already exists; preserve it for diagnosis")
    check_hashes(root, {**protocol["input_sha256"], **protocol["config_sha256"], **protocol["code_sha256"]})
    require(environment() == protocol["environment"], "Python environment differs from frozen settings")
    command = stage_command(root, stage)
    log = root / "logs" / f"{stage}-{len(manifest['commands']) + 1}.log"
    entry = {"step": stage, "command": command, "started_at": now(), "log": str(log.relative_to(root)),
             "status": "running", "validated": False}
    manifest["commands"].append(entry)
    manifest["status"] = "running"
    write_json(root / "run_manifest.json", manifest)
    cache = root / ".cache"
    env = {**os.environ, **protocol["runtime_env"], "PYTHONPATH": str(root / "src"),
           "MPLCONFIGDIR": str(cache / "mpl"), "XDG_CACHE_HOME": str(cache),
           "NUMBA_CACHE_DIR": str(cache / "numba"), "MPLBACKEND": "Agg"}
    try:
        process = subprocess.Popen(command, cwd=root, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, errors="replace")
        with process, log.open("w", encoding="utf-8") as stream:
            for line in process.stdout:
                print(line, end="", flush=True)
                stream.write(line)
        entry["exit_code"] = process.returncode
        require(process.returncode == 0, f"{stage} failed; see {entry['log']}")
        entry["outputs_sha256"] = validate_stage(root, protocol, stage)
        entry.update(validated=True, status="passed")
        manifest["status"] = "stages_complete" if stage == STAGES[-1] else "in_progress"
        print(f"PASS {stage}: {len(entry['outputs_sha256'])} required artifacts")
    except (ValueError, OSError) as error:
        entry.update(status="failed", fault=str(error))
        manifest["status"] = "failed"
        raise
    finally:
        entry["ended_at"] = now()
        write_json(root / "run_manifest.json", manifest)


def finish(root):
    protocol, manifest = workspace_state(root)
    require(manifest["status"] == "stages_complete", "three validated stages are required before finalization")
    artifacts = {name: digest for stage in STAGES for name, digest in validate_stage(root, protocol, stage).items()}
    build, ann, integrated = (stage_path(root, stage) for stage in STAGES)
    data = ad.read_h5ad(build / "analysis.h5ad", backed="r")
    result = ad.read_h5ad(integrated / "integrated.h5ad", backed="r")
    qc = pd.read_csv(build / "qc_cells.tsv", sep="\t", dtype={key: str for key in KEYS})
    predicted = pd.read_csv(ann / "predictions.tsv", sep="\t", dtype=str, keep_default_na=False)
    try:
        expected_keys = data.obs[KEYS].reset_index(drop=True)
        require(
            data.obs_names.equals(result.obs_names) and data.var_names.equals(result.var_names)
            and data.n_vars == protocol["expected_genes"]
            and data.obs["sample_id"].value_counts().to_dict() == protocol["expected_counts"]
            and not predicted.duplicated(KEYS).any()
            and expected_keys.equals(qc.loc[qc.qc_pass, KEYS].reset_index(drop=True))
            and expected_keys.equals(predicted[KEYS]),
            "QC, prediction, and integration keys failed final alignment",
        )
        for key in EMBEDDINGS:
            values = result.obsm[key]
            require(values.shape == (len(expected_keys), 2 if key.startswith("X_umap") else 30)
                    and np.isfinite(values).all(), f"invalid embedding: {key}")
    finally:
        data.file.close()
        result.file.close()
    manifest.update(status="verified", finalized_at=now(), artifact_sha256=artifacts,
                    n_predictions=len(predicted), runtime_intervention_count=len(manifest["interventions"]))
    write_json(root / "run_manifest.json", manifest)
    print(f"VERIFIED {root.name}: {len(predicted):,} cells, {len(artifacts)} artifacts, "
          f"{manifest['runtime_intervention_count']} in-run interventions")


def record_event(root, key, stage, detail):
    _, manifest = workspace_state(root)
    require(manifest["status"] != "verified", "verified run is sealed")
    require(manifest["commands"], "record pre-run setup separately from run events")
    manifest[key].append({"time": now(), "stage": stage, "detail": detail})
    write_json(root / "run_manifest.json", manifest)
    print(f"Recorded {key} event")


def float_error(a, b, tolerance):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return {"pass": False, "max_abs": None}
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return {"pass": False, "max_abs": None}
    keep = ~np.isnan(a)
    return {"pass": bool(np.allclose(a[keep], b[keep], **tolerance)),
            "max_abs": float(np.max(np.abs(a[keep] - b[keep]), initial=0))}


def compare_pair(left, right, protocol):
    build_a, build_b = (stage_path(root, "build") for root in (left, right))
    ann_a, ann_b = (stage_path(root, "annotate") for root in (left, right))
    int_a, int_b = (stage_path(root, "integrate") for root in (left, right))
    q1, q2 = (pd.read_csv(path / "qc_cells.tsv", sep="\t") for path in (build_a, build_b))
    p1, p2 = (pd.read_csv(path / "predictions.tsv", sep="\t", float_precision="round_trip")
              for path in (ann_a, ann_b))
    numeric = p1.select_dtypes(include="floating").columns.tolist()
    tol = protocol["tolerances"]
    differences = {name: float_error(p1[name], p2[name], tol["expression_scores"]) for name in numeric}
    a, b = (ad.read_h5ad(path / "integrated.h5ad") for path in (int_a, int_b))
    differences.update({name: float_error(a.obsm[name], b.obsm[name], tol["embeddings"]) for name in EMBEDDINGS})
    structure = np.array_equal(a.X.indptr, b.X.indptr) and np.array_equal(a.X.indices, b.X.indices)
    differences["X"] = float_error(a.X.data, b.X.data, tol["expression_scores"]) if structure else {"pass": False, "max_abs": None}
    return {
        "qc_cells_exact": q1.equals(q2),
        "predictions_discrete_exact": p1.drop(columns=numeric).equals(p2.drop(columns=numeric)),
        "predictions_byte_identical": sha(ann_a / "predictions.tsv") == sha(ann_b / "predictions.tsv"),
        "matrix_axes_exact": a.obs_names.equals(b.obs_names) and a.var_names.equals(b.var_names),
        "raw_counts_exact": (a.layers["counts"] != b.layers["counts"]).nnz == 0,
        "floating": differences,
    }


def compare(repo):
    target = repo / "runs/task5-comparison"
    protocol = read_json(target / "protocol.json")
    rows, ready = [], {}
    expected = sum(map(len, protocol["required_artifacts"].values()))
    for name, role in ARMS.items():
        root = repo / "runs" / name
        state = read_json(root / "run_manifest.json")
        require(state["protocol_sha256"] == sha(target / "protocol.json"), "run used a different protocol")
        artifacts = None
        if state["status"] == "verified":
            check_hashes(root, state["artifact_sha256"])
            artifacts = len(state["artifact_sha256"])
            ready[name] = root
        rows.append({"run_id": name, "role": role, "status": state["status"],
                     "artifacts_verified": artifacts, "artifacts_expected": expected,
                     "failed_attempts": sum(c["status"] == "failed" for c in state["commands"]),
                     "runtime_interventions": state.get("runtime_intervention_count"),
                     "manifest_sha256": sha(root / "run_manifest.json")})
    comparison = {}
    reference = ready.get("task5-agent")
    if reference:
        for name in ("task5-agent-rerun", "task5-manual"):
            if name in ready:
                comparison[name] = compare_pair(reference, ready[name], protocol)
    pd.DataFrame(rows).to_csv(target / "comparison.tsv", sep="\t", index=False)
    write_json(target / "comparison.json", {"tolerances": protocol["tolerances"], "runs": rows, "against_agent": comparison})
    print(pd.DataFrame(rows).drop(columns="manifest_sha256").to_string(index=False))


def main():
    parser = argparse.ArgumentParser()
    subs = parser.add_subparsers(dest="command", required=True)
    for command in ("freeze", "compare", "finish"):
        subs.add_parser(command)
    action = subs.add_parser("step")
    action.add_argument("stage", choices=STAGES)
    for command in ("intervention", "decision"):
        action = subs.add_parser(command)
        action.add_argument("stage", choices=STAGES)
        action.add_argument("detail")
    args = parser.parse_args()
    root = Path.cwd()
    if args.command in ("freeze", "compare", "finish"):
        {"freeze": freeze, "compare": compare, "finish": finish}[args.command](root)
    elif args.command == "step":
        step(root, args.stage)
    else:
        record_event(root, "interventions" if args.command == "intervention" else "diagnostics", args.stage, args.detail)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError) as error:
        sys.exit(str(error))
