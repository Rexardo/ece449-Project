import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from scipy.sparse import csr_matrix

from ece449.build import load_blind_inputs
from ece449.cohort import ValidationError, sha256
from ece449.ingest import MANIFEST_COLUMNS
from ece449.prepare import main


class BuildTest(unittest.TestCase):
    def setUp(self):
        temporary_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_dir.cleanup)
        self.root = Path(temporary_dir.name)
        self.manifest = self.root / "data/blind/manifest.tsv"
        self.records = []
        for sid, genes, counts in (
            ("GSM1", ["A", "B", "C"], [[3, 2, 1], [1, 0, 0], [5, 0, 0]]),
            ("GSM2", ["B", "A", "C"], [[4, 3, 2], [1, 2, 0]]),
            ("GSM3", ["A", "B", "D"], [[2, 3, 0], [1, 1, 0]]),
        ):
            cell_ids = [f"c{i}" for i in range(len(counts))]
            obs = pd.DataFrame(
                {"sample_id": sid, "source_cell_id": cell_ids, "barcode": cell_ids},
                index=pd.Index([f"{sid}:{cid}" for cid in cell_ids], name="cell_id"),
            )
            var = pd.DataFrame(index=pd.Index(genes, name="gene_id"))
            path = self.root / "data/blind" / sid / "counts.h5ad"
            path.parent.mkdir(parents=True)
            ad.AnnData(csr_matrix(counts, dtype=np.int64), obs=obs, var=var).write_h5ad(
                path, convert_strings_to_categoricals=False,
            )
            self.records.append({
                "study_id": "GSE1",
                "sample_id": sid,
                "output_path": path.relative_to(self.root).as_posix(),
                "n_cells": len(cell_ids),
                "n_genes": len(genes),
                "output_sha256": sha256(path),
            })
        self.write_manifest()

    def write_manifest(self):
        with self.manifest.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, MANIFEST_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(self.records)

    def invoke(self, *command):
        output = io.StringIO()
        with redirect_stdout(output), redirect_stderr(output):
            status = main(["--root", str(self.root), "build", *command])
        return status, output.getvalue()

    def test_qc_pilot_only_writes_prefilter_artifacts(self):
        status, output = self.invoke("--qc-only", "--sample", "GSM1", "--run-id", "pilot")
        self.assertEqual(status, 0, output)
        run = self.root / "runs/pilot"
        self.assertTrue((run / "qc_before.png").is_file())
        self.assertFalse((run / "analysis.h5ad").exists())
        cells = pd.read_csv(run / "qc_cells.tsv", sep="\t")
        self.assertEqual(cells["total_counts"].tolist(), [6, 1, 5])
        self.assertEqual(cells["n_genes_by_counts"].tolist(), [3, 1, 1])
        self.assertEqual(cells["sample_id"].unique().tolist(), ["GSM1"])

    def test_build_aligns_genes_and_keeps_blind_counts(self):
        (self.root / "configs").mkdir()
        (self.root / "configs/qc.yaml").write_text(yaml.safe_dump({
            "version": "test",
            "qc": {"min_total_counts": 3, "min_detected_genes": 2},
            "normalization": {"target_sum": 10_000},
            "rationale": {
                key: "synthetic fixture"
                for key in ("min_total_counts", "min_detected_genes", "mitochondrial_qc", "upper_tail")
            },
        }), encoding="utf-8")
        status, output = self.invoke("--run-id", "fixture")
        self.assertEqual(status, 0, output)
        run = self.root / "runs/fixture"
        analysis = ad.read_h5ad(run / "analysis.h5ad")
        self.assertEqual(analysis.var_names.tolist(), ["A", "B"])
        self.assertEqual(analysis.obs_names.tolist(), ["GSM1:c0", "GSM2:c0", "GSM2:c1", "GSM3:c0"])
        self.assertEqual(analysis.layers["counts"].toarray().tolist(), [[3, 2], [3, 4], [2, 1], [2, 3]])
        np.testing.assert_allclose(np.expm1(analysis.X.toarray()).sum(axis=1), 10_000, rtol=1e-6)
        self.assertEqual(analysis.obs["total_counts"].tolist(), [6, 9, 3, 5])
        qc = pd.read_csv(run / "qc_summary.tsv", sep="\t")
        self.assertEqual(qc["n_retained"].tolist(), [1, 2, 1])
        self.assertEqual(qc["n_below_min_total_counts"].tolist(), [1, 0, 1])
        self.assertEqual(qc["n_below_min_detected_genes"].tolist(), [2, 0, 0])
        self.assertIn("analysis.h5ad", json.loads((run / "run_manifest.json").read_text())["outputs_sha256"])
        self.assertFalse((self.root / "data/restricted").exists())
        self.assertEqual(self.invoke("--run-id", "fixture")[0], 1)

    def test_rejects_invalid_blind_hash_or_schema(self):
        path = self.root / self.records[0]["output_path"]
        data = ad.read_h5ad(path)
        data.obs["reference_label"] = "synthetic label"
        data.write_h5ad(path, convert_strings_to_categoricals=False)
        with self.assertRaisesRegex(ValidationError, "SHA-256"):
            load_blind_inputs(self.root, None)
        self.records[0]["output_sha256"] = sha256(path)
        self.write_manifest()
        with self.assertRaisesRegex(ValidationError, "unexpected fields"):
            load_blind_inputs(self.root, None)
