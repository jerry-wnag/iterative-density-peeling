import unittest
from radial_partial import predict
from radial_t.example import contours
from radial_partial.validation import residual
import numpy as np


class TestPartial(unittest.TestCase):
    def test_missing(self):
        t, r, y = contours()
        np.testing.assert_array_equal(predict(t, r, 5), y)

    def test_missing_layer_per_quadrant(self):
        t = np.repeat((np.arange(128) + 0.5) / 128, 4)
        y = np.tile(np.arange(1, 5), 128)
        # Exclude one layer in each long arc.
        keep = y != (np.arange(len(t)) // 128) + 1
        r = y + 0.05 * np.cos(2 * np.pi * t)
        z, info = predict(t[keep], r[keep], 4, details=True)
        self.assertTrue(np.mean(z == y[keep]) > 0.95)

    def test_wrap(self):
        t = np.array([0.5, 1.5, 127.5]) / 128
        v = np.array([1.0, 1.0, 1.0])
        self.assertEqual(residual(t, v, 1, np.ones(3, int), 1), 0.0)
