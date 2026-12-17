"""Exercise the public predictor and the bilateral stopping rule."""

import unittest

import numpy as np

from radial_t.example import contours

from . import predict
from .search import ranges


class AdaptiveTests(unittest.TestCase):
    def test_missing_arc(self):
        t, r, y = contours()
        for method in ("support", "f3", "arc"):
            labels, audit = predict(t, r, k=5, method=method, details=True)
            np.testing.assert_array_equal(labels, y)
            self.assertEqual(audit["local"].shape, t.shape)
        np.testing.assert_array_equal(predict(t, r, k=5), y)

    def test_invalid(self):
        t, r, _ = contours()
        for args in [
            (t, r, -1),
            (t, r, True),
            (t, r[:-1], 5),
            (t, -r, 5),
            (t[:8], r[:8], 5),
            (t, r, 5, "unknown"),
        ]:
            with self.assertRaises(ValueError):
                predict(*args)

    def gap(self, skip):
        # Only the fourth sector on each side has a wider gap. Sector 0
        # tests circular indexing. Radial midpoint 5, endpoint gap 1, h=1.
        s = [0, 0]
        r = [4.5, 5.5]
        for j in (-4, -3, -2, -1, 1, 2, 3, 4):
            if j in skip:
                continue
            s.extend([j, j])
            r.extend([4.0, 6.0] if abs(j) == 4 else [4.75, 5.25])
        return ranges(
            ((np.array(s) + 0.5) / 128) % 1,
            np.array(r),
            1.0,
            np.array([0]),
            np.array([1]),
        )

    def test_long_support(self):
        gates, _, _, _, _, hit = self.gap({-2})
        self.assertTrue(gates["support"][0])
        self.assertFalse(gates["f3"][0])
        self.assertEqual(hit[0], 4)

    def test_two_misses_stop_only_one_side(self):
        gates, _, _, left, right, _ = self.gap({-2, -3})
        self.assertEqual((left[0], right[0]), (1, 4))
        self.assertFalse(gates["support"][0])
