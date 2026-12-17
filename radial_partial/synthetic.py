import numpy as np

from radial_v3.synthetic import draw
from radial_v31.benchmark import generate, occluded


def dataset(seed, k, kind):
    t, r, y = occluded(seed, k)
    if kind == "ray":
        return t, r, y
    j = (128 * t).astype(int)

    def profile(a):
        rng = np.random.default_rng(seed)
        v = (
            1.15
            + 0.28 * np.cos(3 * a + rng.uniform(0, 6))
            + 0.16 * np.sin(5 * a + rng.uniform(0, 6))
        )
        for h in range(1, k):
            v += (y > h) * (
                0.51
                + 0.16 * np.sin(rng.integers(2, 6) * a + rng.uniform(0, 6))
                + 0.10 * np.cos(6 * a + rng.uniform(0, 6))
            )
        return v

    u = np.random.default_rng(seed + 378548).uniform(-0.5, 0.5, len(y))
    a = j * 2 * np.pi / 128
    assert abs(r - profile(a)).max() < 0.02500001
    return t + u / 128, r + (profile(a + u * 2 * np.pi / 128) - profile(a)), y


def more(seed, k, kind):
    if kind in ("ray", "continuous"):
        return dataset(seed, k, kind)
    if kind == "shape":
        return draw(seed, seed % 10, k)
    # Out of family. Random smooth periodic bumps with different locations and angular widths.
    t, r, y = occluded(seed, k)
    rng = np.random.default_rng(seed + 512708)
    t = t + rng.uniform(-0.5, 0.5, len(t)) / 128

    def wave(a):
        n = rng.integers(4, 10)
        loc = rng.uniform(0, 1, n)
        w = rng.uniform(0.018, 0.085, n)
        co = rng.normal(size=n)

        def val(z):
            return np.exp(-0.5 * (((z[:, None] - loc + 0.5) % 1 - 0.5) / w) ** 2) @ co

        u = val(np.arange(1024) / 1024)
        return (val(a) - u.mean()) / max(abs(u - u.mean()))

    r = 1.15 + 0.40 * wave(t)
    for h in range(1, k):
        r += (y > h) * (0.51 + 0.26 * wave(t))
    return t, r + rng.uniform(-0.025, 0.025, len(t)), y


def generate_trial(g, seed, k, family, phi):
    if g == "high":
        return more(seed, k, family)
    if g in ("rare", "standard"):
        if family == "错位遮挡":
            family = "occlusion"
        if family == "复杂变形":
            family = "deformation"
        if g == "rare":
            return generate(dict(family=family, seed=seed, K=k))[:3]
        if family == "occlusion":
            return occluded(seed, k)
        return draw(seed, seed % 100 // 10, k)
    t, r, y = draw(seed, seed % 10, k)
    return (t + phi) % 1, r, y


def unseen():
    for k in [10, 12, 14, 16, 20]:
        for i in range(12):
            for family in ("continuous", "bump"):
                yield ("high", 111701000 + k * 100 + i, k, family, 0.0)
    for k in range(3, 9):
        for i in range(10):
            for family in ("occlusion", "deformation"):
                yield (
                    "rare",
                    111801000 + 1000 * k + 100 * i + (i % 6) * 10 + 1,
                    k,
                    family,
                    0.0,
                )
            for kind in [2, 5]:
                yield (
                    "fold",
                    111901000 + 1000 * k + 10 * i + kind,
                    k,
                    "rotation",
                    float(np.random.default_rng(20261217 + i + k * 10).random()),
                )
