import unittest

import numpy as np
import pandas as pd
from pipeline.external import ExternalData, _score


class ExternalScoringTests(unittest.TestCase):
    def test_score_uses_frozen_pair_file_and_preserves_pair_arithmetic(self):
        genes = np.array(["PRR11", "GARRE1", "FIG4", "PLA2G7", "PLAC8", "LAMP1", "CEACAM4"])
        expression = np.array([
            [7, 2, 6, 1], [2, 7, 1, 6], [6, 3, 7, 2], [3, 6, 2, 7],
            [5, 2, 5, 2], [4, 3, 4, 3], [2, 5, 2, 5],
        ], dtype=float)
        data = ExternalData("TEST", np.array(["a", "b", "c", "d"]), np.array(["case", "control", "case", "control"]),
                            np.array([1, 0, 1, 0]), genes, expression, {gene: gene for gene in genes}, "4/4")
        panel = pd.DataFrame({"gene_symbol": genes[:4], "expected_sign": [1, -1, 1, -1]})
        pairs = pd.DataFrame({"up_gene": ["PRR11", "FIG4"], "down_gene": ["GARRE1", "PLA2G7"]})
        scores, directions = _score(data, panel, pairs)
        expected = (scores.rank_PRR11 - scores.rank_GARRE1) + (scores.rank_FIG4 - scores.rank_PLA2G7)
        self.assertTrue(np.array_equal(scores.four_gene_score, expected))
        self.assertEqual(int(directions.direction_concordant.sum()), 4)


if __name__ == "__main__": unittest.main()

