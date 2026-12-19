"""Regression on the original G2 generator and API checks."""
import unittest
from . import predict, contours
import numpy as np
N=[64,545,610,660,745,796,862,940,154]
T=np.linspace(0,2*np.pi,16385)
def shape(t,k):
    r=1+.39*k+.12*np.sin(3*t+.4)+.065*np.cos(5*t-.25)+.035*np.cos(4*t+.62*k)+.035*k*np.sin(t-.5)
    if k>=5:r-=.319*((1+np.cos(t-1.25))/2)**12
    x=r*np.cos(t)*1.08;y=r*np.sin(t)*.92
    x+=1.48*np.sin(1.83*y)+.13*y
    y+=.48*np.sin(1.4*x)
    return np.stack([x,y],axis=-1)

def g2():
    rng = np.random.default_rng(20261218)
    points = []
    for j, n in enumerate(N):
        curve = shape(T, j)
        a = np.r_[0, np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]
        u = (np.arange(n) + rng.uniform(.18, .82, n)) / n
        points.extend(shape(np.interp(u * a[-1], a, T), j))
    perm = rng.permutation(len(points))
    return np.asarray(points)[perm], np.repeat(np.arange(1, 10), N)[perm], perm


class TestIDP(unittest.TestCase):
    def test_g2(self):
        x, y, perm = g2()
        np.testing.assert_array_equal(predict(x), y)
        for ids, n in zip(contours(x), N, strict=True):
            gaps = np.abs(np.diff(np.r_[perm[ids], perm[ids[0]]]))
            self.assertTrue(np.isin(gaps, [1, n - 1]).all())

    def test_center(self):
        x, y, _ = g2()
        np.testing.assert_array_equal(predict(x + [7, 3], center=(7, 3)), y)

    def test_unresolved(self):
        self.assertEqual(predict([[1, 0], [2, 0]]).tolist(), [0, 0])
        self.assertFalse(predict([[1, 0], [2, 1], [2, -1]]).any())

    def test_duplicate(self):
        with self.assertRaises(ValueError):
            predict([[1, 1], [1, 1], [2, 2]])
