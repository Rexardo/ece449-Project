import tempfile
import unittest
from pathlib import Path

import anndata as ad
import pandas as pd
import yaml
from scipy.sparse import csr_matrix

from ece449.analyze import verify_predictions
from ece449.annotation import load_configuration, load_markers, marker_evidence, predict
from ece449.annotation_report import select_review_cases, summarize_predictions
from ece449.cohort import ValidationError


class AnnotationTest(unittest.TestCase):
    def setUp(self):
        self.config = load_configuration(yaml.safe_dump({
            "version": "test",
            "scoring": {
                "method": "weighted_mean_log1p",
                "primary_weight": 2,
                "support_weight": 1,
                "min_available_markers_per_type": 2,
                "min_detected_markers_per_cell": 2,
                "min_top_score": 2,
                "min_score_margin": 0.5,
            },
            "cell_types": {
                name: {"description": name, "min_primary_expression": 2}
                for name in ("alpha", "beta")
            },
            "rationale": "Synthetic test",
        }, sort_keys=False).encode())
        self.markers = load_markers(
            b"cell_type\tgene_symbol\trole\tsource\tevidence\n"
            b"alpha\tA1\tprimary\thttps://example.test\ttest\n"
            b"alpha\tA2\tsupport\thttps://example.test\ttest\n"
            b"beta\tB1\tprimary\thttps://example.test\ttest\n"
            b"beta\tB2\tsupport\thttps://example.test\ttest\n",
            self.config,
        )

    def data(self, values, genes=("A1", "A2", "B1", "B2")):
        return ad.AnnData(
            csr_matrix(values, dtype=float),
            obs=pd.DataFrame(
                {"sample_id": "GSM1", "source_cell_id": [f"c{i}" for i in range(len(values))]},
                index=[f"GSM1:c{i}" for i in range(len(values))],
            ),
            var=pd.DataFrame(index=list(genes)),
        )

    def test_marker_evidence_and_abstention_reasons(self):
        data = self.data([
            [5, 2, 1.5, 8],  # Beta cannot compete with weak primary expression.
            [0, 0, 0, 0],
            [5, 0, 0, 0],
            [2.1, 0.1, 0, 0],
            [5, 2.3, 5, 2],
            [2, 2, 0, 0],
        ])
        coverage, _, expression = marker_evidence(data, self.markers, self.config)
        result = predict(data.obs, expression, coverage, self.config)
        self.assertEqual(result["predicted_type"].tolist(), ["alpha", "Unknown", "Unknown", "Unknown", "Unknown", "alpha"])
        self.assertEqual(result["unknown_reason"].tolist(), [
            "", "low_primary_expression", "insufficient_detected_markers",
            "low_marker_score", "ambiguous_margin", "",
        ])
        self.assertEqual(result.iloc[0]["n_qualified_types"], 1)
        self.assertTrue(pd.isna(result.iloc[0]["second_score"]))
        self.assertAlmostEqual(result.iloc[4]["score_margin"], 0.1)
        self.assertEqual(result.iloc[0]["effective_marker_count"], 2)

    def test_missing_marker_is_excluded_and_reported(self):
        data = self.data([[5, 2, 4]], genes=("A1", "A2", "B1"))
        coverage, definitions, expression = marker_evidence(data, self.markers, self.config)
        self.assertNotIn("B1", expression)
        rows = coverage.set_index("gene_symbol")
        self.assertEqual(rows.loc["B2", "handling"], "absent_excluded_from_score")
        self.assertEqual(rows.loc["B1", "handling"], "panel_below_coverage_requirement")
        self.assertFalse(definitions.set_index("predicted_type").loc["beta", "scoring_enabled"])
        result = predict(data.obs, expression, coverage, self.config)
        self.assertEqual(result.iloc[0]["predicted_type"], "Unknown")
        self.assertEqual(result.iloc[0]["unknown_reason"], "insufficient_available_markers")

    def test_verification_rejects_duplicate_keys(self):
        keys = self.data([[5, 2, 0, 0], [0, 0, 5, 2]]).obs
        with tempfile.TemporaryDirectory() as stage:
            path = Path(stage) / "predictions.tsv"
            result = keys.assign(predicted_type=["alpha", "beta"], unknown_reason="")
            result.to_csv(path, sep="\t", index=False)
            verify_predictions(path, keys, ["alpha", "beta", "Unknown"])
            result.iloc[1, result.columns.get_loc("source_cell_id")] = "c0"
            result.to_csv(path, sep="\t", index=False)
            with self.assertRaisesRegex(ValidationError, "prediction keys"):
                verify_predictions(path, keys, ["alpha", "beta", "Unknown"])

    def test_single_donor_label_has_reviewable_keys(self):
        data = self.data([[5, 2, 0, 0], [0, 0, 5, 2], [0, 0, 0, 0]])
        coverage, _, expression = marker_evidence(data, self.markers, self.config)
        result = predict(data.obs, expression, coverage, self.config)
        result.loc["GSM1:c2", "sample_id"] = "GSM2"
        distribution, reasons, concentration = summarize_predictions(result, ["alpha", "beta", "Unknown"])
        self.assertEqual(distribution["n_cells"].sum(), 3)
        self.assertEqual(reasons["n_cells"].sum(), 1)
        self.assertTrue(concentration["flag"].eq("single_donor").all())
        examples = select_review_cases(result, concentration)
        self.assertEqual(set(examples["source_cell_id"]), {"c0", "c1", "c2"})
