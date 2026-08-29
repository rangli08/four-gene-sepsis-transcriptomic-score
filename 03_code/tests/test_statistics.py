import unittest

import numpy as np
import pandas as pd
from pipeline.statistics import (
    auc,
    average_precision,
    bh_adjust,
    dl_random_effects,
    paired_bootstrap,
    stratified_bootstrap,
)


class StatisticsTests(unittest.TestCase):
    def test_metrics_reject_nonfinite_or_misaligned_inputs(self):
        with self.assertRaises(ValueError):
            auc([0, 1], [0.1, np.nan])
        with self.assertRaises(ValueError):
            auc([0, 1], [0.1])

    def test_auc_and_average_precision_handle_ties(self):
        labels = np.array([0, 0, 1, 1])
        scores = np.array([0.0, 0.5, 0.5, 1.0])
        self.assertEqual(auc(labels, scores), 0.875)
        self.assertTrue(np.isclose(average_precision(labels, scores), 5 / 6))

    def test_bh_adjust_matches_known_example(self):
        observed = bh_adjust([0.01, 0.04, 0.03, 0.002])
        self.assertTrue(np.allclose(observed, [0.02, 0.04, 0.04, 0.008]))

    def test_stratified_bootstrap_is_deterministic(self):
        labels = np.array([0, 0, 0, 1, 1])
        scores = np.array([0.1, 0.2, 0.4, 0.5, 0.9])
        first, first_boot = stratified_bootstrap(labels, scores, 50, 17, True)
        second, second_boot = stratified_bootstrap(labels, scores, 50, 17, True)
        self.assertEqual(first, second)
        self.assertTrue(np.array_equal(first_boot, second_boot))
        self.assertEqual((first["n_case"], first["n_control"]), (2, 3))

    def test_paired_bootstrap_reports_direct_variance(self):
        labels = np.array([0, 0, 0, 1, 1, 1])
        score_a = np.array([0.1, 0.2, 0.4, 0.5, 0.8, 0.9])
        score_b = np.array([0.1, 0.3, 0.6, 0.4, 0.7, 0.9])
        result, boot = paired_bootstrap(labels, score_a, score_b, 100, 23, True)
        self.assertTrue(np.isclose(result["auroc_bootstrap_variance"], np.var(boot[:, 0], ddof=1)))
        self.assertTrue(np.isclose(result["ap_bootstrap_variance"], np.var(boot[:, 1], ddof=1)))

    def test_dl_random_effects_zero_heterogeneity_case(self):
        frame = pd.DataFrame({"effect": [0.1, 0.1, 0.1], "variance": [0.01, 0.02, 0.03]})
        result = dl_random_effects(frame.effect, frame.variance)
        self.assertTrue(np.isclose(result["pooled_effect"], 0.1))
        self.assertEqual(result["tau2"], 0)
        self.assertEqual(result["i2_percent"], 0)


if __name__ == "__main__":
    unittest.main()
