import unittest

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from ece449.cohort import ValidationError
from ece449.integration import align_predictions, same_csr
from ece449.integration_report import review_neighborhoods


class IntegrationTest(unittest.TestCase):
    def test_aligns_on_both_keys_and_keeps_unknown(self):
        obs = pd.DataFrame(
            {"sample_id": ["GSM1", "GSM2", "GSM1"], "source_cell_id": ["c1", "c1", "c2"]},
            index=["GSM1:c1", "GSM2:c1", "GSM1:c2"],
        )
        predictions = obs.assign(predicted_type=["alpha", "Unknown", "beta"]).iloc[::-1]
        aligned = align_predictions(obs, predictions, ["alpha", "beta", "Unknown"])
        self.assertTrue(aligned.index.equals(obs.index))
        self.assertEqual(aligned.tolist(), ["alpha", "Unknown", "beta"])

    def test_rejects_duplicate_or_mismatched_prediction_keys(self):
        obs = pd.DataFrame({
            "sample_id": ["GSM1", "GSM2"], "source_cell_id": ["c1", "c1"],
        })
        cases = [
            (["GSM1", "GSM1"], ["c1", "c1"], "unique composite"),
            (["GSM1", "GSM2"], ["c1", "c2"], "1 missing, 1 extra"),
        ]
        for samples, cells, message in cases:
            with self.subTest(message=message):
                predictions = pd.DataFrame({
                    "sample_id": samples, "source_cell_id": cells, "predicted_type": ["alpha", "Unknown"],
                })
                with self.assertRaisesRegex(ValidationError, message):
                    align_predictions(obs, predictions, ["alpha", "Unknown"])

    def test_sparse_preservation_detects_changed_values(self):
        left = csr_matrix([[2, 0], [0, 3]], dtype=np.int64)
        self.assertTrue(same_csr(left, left.copy()))
        self.assertFalse(same_csr(left, csr_matrix([[2, 0], [0, 4]], dtype=np.int64)))
        self.assertFalse(same_csr(left, left.astype(np.float64)))

    def test_review_has_cell_and_neighbor_keys(self):
        keys = [f"GSM1:c{i}" for i in range(7)]
        obs = pd.DataFrame(
            {"sample_id": "GSM1", "source_cell_id": [f"c{i}" for i in range(7)]},
            index=keys,
        )
        types = pd.Series("alpha", index=keys)
        distances = csr_matrix(np.ones((7, 7)) - np.eye(7))
        cases = review_neighborhoods(obs, types, {"pca": distances, "harmony": distances})
        self.assertEqual(cases["review_reason"].tolist(), ["persistent_same_donor_neighborhood"])
        self.assertEqual(cases["cell_id"].tolist(), ["GSM1:c0"])
        self.assertEqual(cases["pca_same_donor"].tolist(), [6])
        self.assertIn("GSM1:c6", cases.iloc[0]["harmony_neighbor_keys"])
