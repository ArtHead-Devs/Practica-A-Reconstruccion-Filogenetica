"""Pruebas de neighbor_joining.py con una matriz pequena de resultado conocido."""
import io
import sys
import unittest
from pathlib import Path

import numpy as np
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from neighbor_joining import neighbor_joining, validate_matrix  # noqa: E402

# Ejemplo clasico de Wikipedia (Neighbor joining). Arbol esperado:
# a-u 2, b-u 3, u-v 3, c-v 4, v-w 2, d-w 2, e-w 1
NAMES = ["a", "b", "c", "d", "e"]
D = np.array([
    [0, 5, 9, 9, 8],
    [5, 0, 10, 10, 9],
    [9, 10, 0, 8, 7],
    [9, 10, 8, 0, 3],
    [8, 9, 7, 3, 0],
], dtype=float)
EXPECTED_PATH = {
    ("a", "b"): 5, ("a", "c"): 9, ("a", "d"): 9, ("a", "e"): 8,
    ("b", "c"): 10, ("b", "d"): 10, ("b", "e"): 9,
    ("c", "d"): 8, ("c", "e"): 7, ("d", "e"): 3,
}


class TestNJ(unittest.TestCase):
    def test_known_tree_branch_lengths(self):
        newick, log = neighbor_joining(NAMES, D)
        self.assertEqual(set(log[0]["par"]), {"a", "b"})
        self.assertAlmostEqual(log[0]["rama_a"], 2.0)
        self.assertAlmostEqual(log[0]["rama_b"], 3.0)
        tree = Phylo.read(io.StringIO(newick), "newick")
        for (x, y), expected in EXPECTED_PATH.items():
            self.assertAlmostEqual(tree.distance(x, y), expected, places=6)

    def test_additive_matrix_is_recovered_exactly(self):
        # En una matriz aditiva, NJ reproduce las distancias de partida
        newick, _ = neighbor_joining(NAMES, D)
        tree = Phylo.read(io.StringIO(newick), "newick")
        for i, x in enumerate(NAMES):
            for j, y in enumerate(NAMES):
                if i < j:
                    self.assertAlmostEqual(tree.distance(x, y), D[i, j], places=6)

    def test_validation_rejects_bad_matrices(self):
        bad = {
            "no cuadrada": np.zeros((3, 4)),
            "asimetrica": np.array([[0, 1, 2], [1.5, 0, 3], [2, 3, 0]]),
            "diagonal": np.array([[1, 1, 2], [1, 0, 3], [2, 3, 0]]),
            "negativa": np.array([[0, -1, 2], [-1, 0, 3], [2, 3, 0]]),
        }
        for label, m in bad.items():
            with self.subTest(label), self.assertRaises(ValueError):
                validate_matrix(["x", "y", "z"][: m.shape[0]], m)

    def test_three_taxa(self):
        newick, _ = neighbor_joining(["x", "y", "z"], np.array(
            [[0, 3, 4], [3, 0, 5], [4, 5, 0]], dtype=float))
        tree = Phylo.read(io.StringIO(newick), "newick")
        self.assertAlmostEqual(tree.distance("x", "y"), 3.0)
        self.assertAlmostEqual(tree.distance("y", "z"), 5.0)


if __name__ == "__main__":
    unittest.main()
