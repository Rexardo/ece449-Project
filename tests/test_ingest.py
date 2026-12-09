import csv
import gzip
import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import anndata as ad
import yaml
from scipy.sparse import isspmatrix_csr

from ece449.cohort import sha256
from ece449.prepare import main

HEADER = ["", "barcode", "assigned_cluster", "INS", "GCG"]
PRIVATE_LABEL = "PRIVATE_SYNTHETIC_LABEL"
ROWS = [("cell1", "barcode1", PRIVATE_LABEL, "4", "0"), ("cell2", "barcode2", "", "0", "5")]


class IngestTest(unittest.TestCase):
    def setUp(self):
        temporary_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_dir.cleanup)
        self.root = Path(temporary_dir.name)
        self.restricted = self.root / "data/restricted"
        self.restricted.mkdir(parents=True)
        (self.root / "configs").mkdir()
        self.blind = self.root / "data/blind"

    def configure(self, header=HEADER, rows=ROWS, second_invalid_sample=False):
        samples = []
        for accession, alias, body in [
            ("GSM11", "human1", rows),
            ("GSM12", "human2", [("cell3", "barcode3", PRIVATE_LABEL, "-1", "0")]),
        ]:
            if accession == "GSM12" and not second_invalid_sample:
                break
            archive = self.restricted / f"{accession}.csv.gz"
            with gzip.open(archive, "wt", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(header)
                writer.writerows(body)
            samples.append({
                "sample_id": accession,
                "alias": alias,
                "archive": archive.name,
                "source_url": f"https://example.org/{archive.name}",
                "source_sha256": sha256(archive),
            })
        (self.root / "configs/cohort.yaml").write_text(yaml.safe_dump({
            "study_id": "GSE1",
            "archive_date": "2026-12-09",
            "csv": {
                "cell_id_header": "",
                "barcode_header": "barcode",
                "reference_label_header": "assigned_cluster",
                "first_gene_column": 4,
                "expected_gene_count": 2,
            },
            "samples": samples,
        }), encoding="utf-8")
        return self.restricted / samples[0]["archive"]

    def invoke(self, *command):
        output = io.StringIO()
        with redirect_stdout(output), redirect_stderr(output):
            status = main(["--root", str(self.root), *command])
        message = output.getvalue()
        self.assertNotIn(PRIVATE_LABEL, message)
        return status, message

    def test_pilot_and_round_trip_keep_labels_private(self):
        archive = self.configure()
        checksum = sha256(archive)
        self.assertEqual(self.invoke("ingest", "--pilot-sample", "GSM11")[0], 0)
        self.assertFalse(self.blind.exists())
        self.assertEqual(self.invoke("ingest")[0], 0)
        self.assertEqual(self.invoke("verify")[0], 0)
        output = self.blind / "GSM11/counts.h5ad"
        data = ad.read_h5ad(output)
        self.assertTrue(isspmatrix_csr(data.X))
        self.assertEqual(data.X.toarray().tolist(), [[4, 0], [0, 5]])
        self.assertEqual(data.obs_names.tolist(), ["GSM11:cell1", "GSM11:cell2"])
        self.assertEqual(data.var_names.tolist(), ["INS", "GCG"])
        self.assertEqual(list(data.obs.columns), ["sample_id", "source_cell_id", "barcode"])
        self.assertFalse(data.uns)
        with (self.restricted / "reference_labels.tsv").open(newline="") as stream:
            table = list(csv.reader(stream, delimiter="\t"))
        self.assertEqual(table[1:], [["GSM11", "cell1", PRIVATE_LABEL], ["GSM11", "cell2", ""]])
        self.assertNotIn(PRIVATE_LABEL, (self.blind / "manifest.tsv").read_text())
        self.assertEqual(sha256(archive), checksum)

    def test_invalid_header_and_counts_are_rejected_without_leaking_values(self):
        cases = [
            (["", "wrong", "assigned_cluster", "INS", "GCG"], ROWS, "metadata headers"),
            (HEADER[:3] + ["INS", "INS"], ROWS, "duplicate gene"),
            (HEADER, [ROWS[0][:-1]], "number of fields"),
            (HEADER, [ROWS[0], ROWS[0]], "duplicate sample and cell ID"),
            (HEADER, [(*ROWS[0][:-1], "-1")], "non-negative integer"),
            (HEADER, [(*ROWS[0][:-1], "3.5")], "non-negative integer"),
            (HEADER, [(*ROWS[0][:-1], "9223372036854775808")], "exceeds int64"),
        ]
        for header, rows, expected in cases:
            with self.subTest(expected=expected):
                self.configure(header, rows)
                status, message = self.invoke("ingest")
                self.assertEqual(status, 1)
                self.assertIn(expected, message)
                self.assertFalse(self.blind.exists())
                self.assertFalse((self.restricted / "reference_labels.tsv").exists())

    def test_invalid_second_sample_leaves_previous_results_intact(self):
        self.configure()
        self.assertEqual(self.invoke("ingest")[0], 0)
        manifest = (self.blind / "manifest.tsv").read_bytes()
        labels = (self.restricted / "reference_labels.tsv").read_bytes()
        self.configure(second_invalid_sample=True)
        status, message = self.invoke("ingest")
        self.assertEqual(status, 1)
        self.assertIn("GSM12: CSV line 2", message)
        self.assertEqual((self.blind / "manifest.tsv").read_bytes(), manifest)
        self.assertEqual((self.restricted / "reference_labels.tsv").read_bytes(), labels)

    def test_verify_rejects_changed_reference_key(self):
        self.configure()
        self.assertEqual(self.invoke("ingest")[0], 0)
        path = self.restricted / "reference_labels.tsv"
        path.write_text(path.read_text().replace("cell2", "unexpected_cell"), encoding="utf-8")
        status, message = self.invoke("verify")
        self.assertEqual(status, 1)
        self.assertIn("one to one", message)
