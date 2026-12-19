"""Regression tests for the regular sampling extension."""
import unittest
import numpy as np
from . import g2
from .benchmark import generate


class TestG2(unittest.TestCase):
    def test_regular(self):
        xy, y, *_ = generate(6, 14, sample="regular")
        log = []
        rings = g2.solve(xy, log=log)
        self.assertEqual(len(rings), 9)
        for stage, i, j in log:
            np.testing.assert_array_equal(y[i], y[j], err_msg=f"stage {stage}")
        np.testing.assert_array_equal(g2.predict(xy + [2, 3], (2, 3)), y + 1)

    def test_iid_abstention(self):
        xy, *_ = generate(1, 0, sample="iid")
        self.assertFalse(g2.predict(xy).any())

    def test_inputs(self):
        with self.assertRaises(ValueError):
            g2.predict([[1, 2], [1, 2]])
        self.assertEqual(g2.predict([[1, 0], [2, 0]]).tolist(), [0, 0])
