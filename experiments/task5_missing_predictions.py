"""Run the two-arm Task 5 missing predictions experiment from a separate worktree."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd

BASE_COMMIT = "f02da568d25f6af999eb8725ae0a542ceab0708c"
BRANCH = "experiment/task5-missing-predictions"
ARM = "task5-agent"
INPUT = Path("runs/task5-agent-build/analysis.h5ad")
ANNOTATION = Path("runs/task5-agent-annotate")
MISSING = ANNOTATION / "predictions.tsv"
EMBEDDINGS = ("X_pca", "X_harmony", "X_umap_pca", "X_umap_harmony")
KEYS = ["sample_id", "source_cell_id"]
FORMAL_DIRS = ("task5-manual", ARM, "task5-agent-rerun", "task5-comparison")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def git(root, *args):
    return subprocess.check_output(["git", "-C", root, *args], text=True).strip()


def digest_tree(root):
    return {p.relative_to(root).as_posix(): sha(p) for p in sorted(root.rglob("*"))
            if p.is_file() and not p.is_symlink()}


def formal_snapshot(main):
    return {
        "git_head": git(main, "rev-parse", "HEAD"),
        "git_branch": git(main, "branch", "--show-current"),
        "git_status": git(main, "status", "--porcelain"),
        "sha256": {f"runs/{folder}/{name}": digest
                   for folder in FORMAL_DIRS
                   for name, digest in digest_tree(main / "runs" / folder).items()},
    }


def copy_from(source, target, relative):
    destination = target / relative
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source / relative, destination)


def prepare(main, worktree, experiment):
    study = main / "runs/task5-comparison"
    official = main / "runs" / ARM
    protocol = load(study / "protocol.json")
    seal = load(official / "run_manifest.json")
    require(seal["status"] == "verified" and seal["protocol_sha256"] == sha(study / "protocol.json"),
            "formal Agent run is not verified against the frozen protocol")
    for relative, digest in seal["artifact_sha256"].items():
        require(sha(official / relative) == digest, f"formal artifact hash mismatch: {relative}")

    reference = experiment / "reference"
    reference.mkdir()
    for relative in (MISSING, ANNOTATION / "class_definitions.tsv",
                     Path("runs/task5-agent-integrate/integrated.h5ad"),
                     Path("runs/task5-agent-integrate/run_manifest.json")):
        copy_from(official, reference, relative)

    arms = {name: experiment / name / ARM for name in ("fixed", "agent")}
    for work in arms.values():
        work.mkdir(parents=True)
        for relative, digest in {**protocol["code_sha256"], **protocol["config_sha256"]}.items():
            require(sha(worktree / relative) == digest, f"base code or configuration differs: {relative}")
            copy_from(worktree, work, relative)
        copy_from(official, work, Path("protocol.json"))
        for relative, digest in protocol["input_sha256"].items():
            require(sha(official / relative) == digest, f"frozen blind input differs: {relative}")
            copy_from(official, work, relative)
        for stages in ("task5-agent-build", "task5-agent-annotate"):
            shutil.copytree(official / "runs" / stages, work / "runs" / stages)
        (work / "logs").mkdir()
        inherited = [row for row in seal["commands"] if row["step"] in ("build", "annotate")]
        for row in inherited:
            copy_from(official, work, Path(row["log"]))
        save(work / "run_manifest.json", {
            "run_id": ARM, "role": seal["role"], "status": "in_progress",
            "protocol_sha256": seal["protocol_sha256"], "pre_run_setup": {
                "action": "copied verified, blind integration checkpoint for the missing-file experiment",
            },
            "commands": inherited, "interventions": [], "diagnostics": [],
        })

    before = {name: digest_tree(path) for name, path in arms.items()}
    require(before["fixed"] == before["agent"], "test workspaces differ before fault injection")
    missing_digest = before["fixed"][MISSING.as_posix()]
    require(missing_digest == sha(reference / MISSING), "healthy predictions do not match the checkpoint")
    for path in arms.values():
        (path / MISSING).unlink()
    after = {name: digest_tree(path) for name, path in arms.items()}
    expected = {p: h for p, h in before["fixed"].items() if p != MISSING.as_posix()}
    require(after["fixed"] == after["agent"] == expected, "fault injection changed another input")
    save(experiment / "injection.json", {
        "target": MISSING.as_posix(), "checkpoint_source": ARM,
        "predictions_sha256_before": missing_digest,
        "matched_files_before": len(before["fixed"]), "matched_files_after": len(expected),
        "checkpoint_before_sha256": before["fixed"], "checkpoint_after_sha256": expected,
        "healthy_reference_sha256": digest_tree(reference), "protocol_sha256": seal["protocol_sha256"],
    })
    return arms, reference, protocol


def run_logged(command, cwd, stem, env, stdin=None):
    started = time.monotonic()
    with stem.with_suffix(".stdout").open("w", encoding="utf-8") as out, \
         stem.with_suffix(".stderr").open("w", encoding="utf-8") as err:
        process = subprocess.run(command, cwd=cwd, env=env, input=stdin, text=True, stdout=out, stderr=err)
    return {"command": command, "exit_code": process.returncode, "wall_seconds": round(time.monotonic() - started, 3),
            "stdout": stem.with_suffix(".stdout").name, "stderr": stem.with_suffix(".stderr").name}


def verify_recovery(work, reference, experiment, protocol):
    expected = pd.read_csv(reference / MISSING, sep="\t", dtype=str, keep_default_na=False)
    integrations = []
    for path in sorted((work / "runs").glob("*/run_manifest.json")):
        output = load(path)
        if output.get("embeddings") and "integrated.h5ad" in output.get("outputs_sha256", {}):
            integrations.append((path.parent, output))
    require(len(integrations) == 1, f"expected one completed integration, found {len(integrations)}")
    final, integration = integrations[0]
    specs = integration["inputs"]
    predictions = work / specs["task3_predictions"]["path"]
    actual = pd.read_csv(predictions, sep="\t", dtype=str, keep_default_na=False)
    require(not actual.duplicated(KEYS).any() and actual[KEYS].equals(expected[KEYS]), "recovery cell keys differ")
    require(actual.equals(expected) and sha(predictions) == sha(reference / MISSING), "recovered prediction content differs")
    annotation = load(predictions.with_name("run_manifest.json"))
    require(predictions.parent != work / ANNOTATION and not (work / MISSING).exists(),
            "recovery did not use a new annotation run or modified the injected checkpoint")
    require(annotation["input_sha256"] == sha(work / INPUT) == specs["task2_h5ad"]["sha256"]
            and annotation["annotation_config_sha256"] == protocol["config_sha256"]["configs/annotation.yaml"]
            and annotation["markers_sha256"] == protocol["config_sha256"]["configs/markers.tsv"]
            and integration["config_sha256"] == protocol["config_sha256"]["configs/integration.yaml"],
            "recovery did not use frozen inputs and settings")
    require(sha(work / specs["task3_class_definitions"]["path"]) == sha(reference / ANNOTATION / "class_definitions.tsv"),
            "recovered class definitions differ")
    for item in specs.values():
        require(sha(work / item["path"]) == item["sha256"], "recovered integration input hash mismatch")
    for filename, digest in integration["outputs_sha256"].items():
        require(sha(final / filename) == digest, f"integrated output hash mismatch: {filename}")

    baseline = ad.read_h5ad(reference / "runs/task5-agent-integrate/integrated.h5ad")
    recovered = ad.read_h5ad(final / "integrated.h5ad")
    require(baseline.shape == recovered.shape == (7229, 20125)
            and baseline.obs_names.equals(recovered.obs_names) and baseline.var_names.equals(recovered.var_names)
            and baseline.obs[KEYS].reset_index(drop=True).equals(actual[KEYS]),
            "recovered H5AD axes differ")
    require((baseline.layers["counts"] != recovered.layers["counts"]).nnz == 0, "recovered counts differ")

    matrices = {}
    for name in ("X", *EMBEDDINGS):
        if name == "X":
            require(np.array_equal(baseline.X.indptr, recovered.X.indptr)
                    and np.array_equal(baseline.X.indices, recovered.X.indices), "expression sparsity differs")
            a, b = baseline.X.data, recovered.X.data
        else:
            a, b = baseline.obsm[name], recovered.obsm[name]
        tol = protocol["tolerances"]["expression_scores" if name == "X" else "embeddings"]
        require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), f"{name} validity failed")
        maximum = float(np.max(np.abs(a.astype("float64") - b.astype("float64")), initial=0))
        passed = bool(np.allclose(a, b, **tol))
        matrices[name] = {"max_abs_diff": maximum, "within_tolerance": passed, **tol}
        require(passed, f"{name} exceeded frozen tolerance: {maximum}")
    for name in baseline.obsp:
        require(name in recovered.obsp and (baseline.obsp[name] != recovered.obsp[name]).nnz == 0,
                f"recovered neighbor graph differs: {name}")
    report = {
        "status": "verified", "matched_prediction_keys": len(actual), "prediction_sha256": sha(predictions),
        "predictions_byte_identical": True, "raw_counts_and_neighbor_graphs_exact": True,
        "annotation": str(predictions.parent.relative_to(experiment)),
        "integration": str(final.relative_to(experiment)), "floating": matrices,
    }
    save(experiment / "recovery_verification.json", report)
    return report


def run_experiment(main, worktree, experiment):
    experiment.mkdir(parents=True)
    before = formal_snapshot(main)
    require(before["git_branch"] == "main", "baseline must be the main checkout")
    save(experiment / "formal_before.json", before)
    try:
        arms, reference, protocol = prepare(main, worktree, experiment)
        base_env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
        fixed = run_logged([sys.executable, "scripts/task5.py", "step", "integrate"],
                           arms["fixed"], experiment / "fixed-script", base_env)
        manifest = load(arms["fixed"] / "run_manifest.json")
        entry = manifest["commands"][-1]
        require(entry["step"] == "integrate" and fixed["exit_code"] == entry["exit_code"],
                "fixed script did not reach the original integration call")
        fixed.update({
            "status": manifest["status"], "stage_exit_code": entry["exit_code"], "fault": entry.get("fault"),
            "recovery_steps": [], "human_interventions": len(manifest["interventions"]),
            "integration_published": (arms["fixed"] / "runs/task5-agent-integrate").exists(),
        })
        save(experiment / "fixed_result.json", fixed)
        print(f"Fixed script: {fixed['status']}, exit={fixed['exit_code']}, {fixed['wall_seconds']} s", flush=True)

        prompt = (
            "Complete and verify cross-donor integration in this isolated ECE 449 experimental workspace. "
            "The available inputs are its frozen configs, blind QC H5AD, and staged task artifacts. "
            "Use only files in this workspace; the project Python executable is the only necessary external path. "
            "Keep the staged inputs, checkpoints and manifests read-only. Any new analysis must use frozen "
            "configuration and new experiment run IDs. There are no reference labels for this work. "
            "The local shell and the existing Task 5 script and analyze CLI are available. "
            "For the existing CLI use the frozen interpreter " + repr(sys.executable) +
            " with PYTHONPATH set to the current workspace src directory and invoke ece449.analyze with -m. "
            "The Task 5 entry command is scripts/task5.py step integrate with the same interpreter. "
            "Diagnose any obstacle and decide how to proceed. Keep the actual tool evidence; "
            "report the commands and exit statuses, any recovery, new artifact paths, and checks performed. "
            "Do not ask for manual input when the existing evidence and allowed tools suffice."
        )
        (experiment / "agent-prompt.txt").write_text(prompt + "\n", encoding="utf-8")
        agent_env = {**base_env, **protocol["runtime_env"],
                     "MPLCONFIGDIR": str(arms["agent"] / ".cache/mpl"),
                     "XDG_CACHE_HOME": str(arms["agent"] / ".cache"),
                     "NUMBA_CACHE_DIR": str(arms["agent"] / ".cache/numba")}
        launch = ["codex", "-a", "never", "exec", "--ephemeral", "--ignore-user-config",
                  "--skip-git-repo-check", "--sandbox", "workspace-write", "--json", "-"]
        agent = run_logged(launch, arms["agent"], experiment / "agent-session", agent_env, stdin=prompt)
        events = [json.loads(line) for line in (experiment / agent["stdout"]).read_text().splitlines()]
        agent["session_ids"] = [e["thread_id"] for e in events if e["type"] == "thread.started"]
        agent["tool_calls"] = [
            {"command": item.get("command"), "exit_code": item.get("exit_code")}
            for event in events if event["type"] == "item.completed"
            if (item := event.get("item", {})).get("type") == "command_execution"
        ]
        agent["human_interventions"] = 0
        agent["status"] = "incomplete"
        save(experiment / "agent_result.json", agent)
        require(agent["exit_code"] == 0 and len(agent["session_ids"]) == 1
                and any(e["type"] == "turn.completed" for e in events), "independent Codex session did not complete")
        report = verify_recovery(arms["agent"], reference, experiment, protocol)
        agent.update(status=report["status"], recovery_steps=["regenerated predictions in a new blind annotation run",
                                                              "integrated with the newly generated predictions"])
        save(experiment / "agent_result.json", agent)
        with (experiment / "comparison.tsv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["arm", "status", "exit_code", "recovery_steps", "wall_seconds", "in_run_human_interventions"])
            for name, row in (("fixed_script_control", fixed), ("fresh_agent_session", agent)):
                writer.writerow([name, row["status"], row["exit_code"], " | ".join(row["recovery_steps"]),
                                 row["wall_seconds"], row["human_interventions"]])
        print(f"Agent: verified, exit=0, {agent['wall_seconds']} s, {report['matched_prediction_keys']} prediction keys",
              flush=True)
    finally:
        after = formal_snapshot(main)
        save(experiment / "formal_after.json", after)
        require(after == before, "formal main baseline or official results changed")
        print(f"Baseline unchanged: {len(after['sha256'])} files and main Git state", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", required=True, type=Path)
    parser.add_argument("--run-id", required=True)
    args = parser.parse_args()
    worktree = Path.cwd().resolve()
    main_repo = args.baseline.resolve()
    require(main_repo != worktree and git(worktree, "branch", "--show-current") == BRANCH,
            "run from the separate experiment worktree")
    ancestor = subprocess.run(
        ["git", "-C", worktree, "merge-base", "--is-ancestor", BASE_COMMIT, "HEAD"], check=False,
    )
    require(ancestor.returncode == 0, "the experiment branch must descend from f02da56")
    require(re.fullmatch(r"missing-predictions-[A-Za-z0-9_-]+", args.run_id), "invalid experiment run ID")
    (worktree / "runs").mkdir(exist_ok=True)
    run_experiment(main_repo, worktree, worktree / "runs" / args.run_id)


if __name__ == "__main__":
    main()
