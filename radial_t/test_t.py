import unittest

import numpy as np

from . import predict
from .example import contours
from .verify import compare
from radial_v3.idp_radial import predict as baseline
from radial_v3.synthetic import draw


class TestT(unittest.TestCase):
    def test_missing_arc(self):
        t, r, expected = contours()
        np.testing.assert_array_equal(predict(t, r, 5), expected)

    def test_no_anchor(self):
        np.testing.assert_array_equal(predict([0, 0, 0], [1, 1, 1], 3), [0, 0, 0])

    def test_invalid_input(self):
        for args in [([0], [1], 0), ([1, 2], [-1, 1], 2), ([0, 1], [1], 2)]:
            with self.assertRaises(ValueError):
                predict(*args)

    def test_same_layer_across_sectors(self):
        t, r, y = draw(93000225, 2, 5)
        keep = y != 1
        idx = np.flatnonzero(~keep)
        rng = np.random.default_rng(6172191 + 93000225 * 31)
        keep[rng.choice(idx, round(len(idx) * 0.1), replace=False)] = True
        t, r, y = t[keep], r[keep], y[keep]
        results, audit = compare(t, r, 5)
        ids, dual, single, *_ = audit[80][1][0]
        self.assertTrue(single and not dual)
        self.assertTrue(np.all(y[ids[0] + ids[1]] == 2))
        np.testing.assert_array_equal(results["T"], predict(t, r, 5))
        np.testing.assert_array_equal(results["B"], baseline(t, r, 5)["labels"])
