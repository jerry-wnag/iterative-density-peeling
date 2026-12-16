import unittest

import numpy as np

from idp_radial import predict
from idp_radial.transfer import nearest
from generator import random_example


class TestRadial(unittest.TestCase):
    def setUp(self):
        c, self.r, y = random_example(1056000, 6)
        self.t = (c + .5) / 128
        self.y = y.astype(int)

    def test_order_and_missing_arcs(self):
        z = predict(self.t, self.r, 6)
        # The original B engine labels three points of layer 5 as layer 6
        # in this unthinned fixture. Pin that behavior for release parity.
        expected = self.y.copy()
        expected[[454, 757, 969]] = 6
        np.testing.assert_array_equal(z["labels"], expected)
        self.assertEqual(len(z["virtual"]), 229)
        self.assertEqual(len(z["virtual"]), (z["status"] == -1).sum())
        self.assertEqual(z["status"].shape, (128, 6))

    def test_concentric(self):
        for k in (1, 2, 3, 5, 8):
            t = np.tile((np.arange(128) + .5) / 128, k)
            r = np.repeat(np.arange(1, k + 1), 128)
            np.testing.assert_array_equal(predict(t, r, k)["labels"], r)

    def test_turns_and_scale(self):
        base = predict(self.t, self.r, 6)
        for factor in (.1, 10):
            z = predict(self.t - 2, self.r * factor, 6)
            np.testing.assert_array_equal(z["labels"], base["labels"])
            np.testing.assert_allclose(z["audit"]["halfwidth"], base["audit"]["halfwidth"] * factor)

    def test_input_order(self):
        perm = np.random.default_rng(11).permutation(len(self.t))
        z = predict(self.t[perm], self.r[perm], 6)
        base = predict(self.t, self.r, 6)
        np.testing.assert_array_equal(z["labels"], base["labels"][perm])

    def test_unresolved(self):
        z = predict([.2, .2], [1., 1.], 2)
        np.testing.assert_array_equal(z["labels"], [0, 0])
        self.assertEqual(z["audit"]["reason"], "no_separated_parent")

    def test_tied_arcs(self):
        labels, _ = nearest([0., 0.], [2., 1.], [1, 1], [1., 3.], [1, 2])
        np.testing.assert_array_equal(labels, [0, 1])

    def test_optional_fill(self):
        z = predict(self.t, self.r, 6, fill=False)
        np.testing.assert_array_equal(z["pred"], z["labels"])
        self.assertFalse(np.shares_memory(z["pred"], z["labels"]))

    def test_reject_bad_inputs(self):
        for t, r, k in [([], [], 1), ([0], [-1], 1), ([np.nan], [1], 1),
                        ([0], [np.inf], 1), ([0], [1], True), ([0], [1], None),
                        ([0], [1], 0), ([0], [1], 2), ([0], [1, 2], 1)]:
            with self.assertRaises(ValueError):
                predict(t, r, k)


if __name__ == "__main__":
    unittest.main()
