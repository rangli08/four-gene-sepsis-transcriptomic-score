import unittest

import numpy as np
import pandas as pd
from pipeline.development import enumerate_pairs, select_nonoverlapping_pairs


class SelectionTests(unittest.TestCase):
    def test_pair_enumeration_and_deterministic_tie_break(self):
        panel = pd.DataFrame({
            "gene_symbol": ["UP2", "UP1", "DOWN2", "DOWN1"],
            "expected_sign": [1, 1, -1, -1],
        })
        labels = np.array([0, 0, 1, 1])
        ranks = {
            "A": pd.DataFrame(
                [[0.1, 0.2, 0.8, 0.9], [0.1, 0.2, 0.8, 0.9], [0.8, 0.7, 0.2, 0.1], [0.8, 0.7, 0.2, 0.1]],
                index=["UP2", "UP1", "DOWN2", "DOWN1"],
            ),
            "B": pd.DataFrame(
                [[0.2, 0.1, 0.9, 0.8], [0.2, 0.1, 0.9, 0.8], [0.7, 0.8, 0.1, 0.2], [0.7, 0.8, 0.1, 0.2]],
                index=["UP2", "UP1", "DOWN2", "DOWN1"],
            ),
        }
        tables = {name: {"ranks": table, "labels": labels} for name, table in ranks.items()}
        pairs = enumerate_pairs(tables, panel, ["A", "B"])
        self.assertEqual(list(pairs[["up_gene", "down_gene"]].iloc[0]), ["UP1", "DOWN1"])
        selected = select_nonoverlapping_pairs(pairs, 2)
        self.assertEqual(list(map(tuple, selected[["up_gene", "down_gene"]].to_numpy())), [
            ("UP1", "DOWN1"),
            ("UP2", "DOWN2"),
        ])


if __name__ == "__main__":
    unittest.main()
