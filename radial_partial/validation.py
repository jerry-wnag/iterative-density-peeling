"""Compare circular interpolation errors on observed points, omitting their sector."""

import numpy as np


def residual(t, r, k, y, d):
    if np.any(y == 0):
        return 1.0
    n = 128
    cell = np.floor((t % 1) * n).astype(int)
    index = cell * k + y - 1
    mass = np.bincount(index, minlength=n * k)

    def mean(a):
        return (np.bincount(index, a, minlength=n * k) / np.maximum(mass, 1)).reshape(
            n, k
        )

    v = mean(r)
    offset = mean(t * n - cell)
    obs = (mass > 0).reshape(n, k)
    j = np.arange(3 * n)[:, None]
    mask = np.tile(obs, (3, 1))
    l = np.maximum.accumulate(np.where(mask, j, -n), axis=0)[n - 1 : 2 * n - 1]
    h = np.minimum.accumulate(np.where(mask, j, 4 * n)[::-1], axis=0)[::-1][
        n + 1 : 2 * n + 1
    ]
    a, b = l[cell, y - 1], h[cell, y - 1]
    left = a % n, y - 1
    right = b % n, y - 1
    x0 = a + offset[left]
    x1 = b + offset[right]
    hint = v[left] + (v[right] - v[left]) * (t * n + n - x0) / (x1 - x0)
    return np.mean(np.where(b - a >= n, 1.0, np.minimum(((hint - r) / d) ** 2, 1.0)))
