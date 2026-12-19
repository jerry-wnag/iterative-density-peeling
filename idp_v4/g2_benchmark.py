"""Paired regular and IID G2 evaluation. Labels are used only for scoring."""
from .test_v4 import N, T, shape
from idp_v4.benchmark import generate
import numpy as np, csv
from multiprocessing import Pool
from functools import lru_cache

@lru_cache(None)
def arc(j):
    a = np.r_[0, np.cumsum(np.linalg.norm(np.diff(shape(T, j), axis=0), axis=1))]
    return a / a[-1]

def data(f, s, sample='regular'):
    if f:
        x, y, r, _, _, _, q = generate(f, s, sample=sample)
        return (x, y, q, r)
    xx = []
    yy = []
    qq = []
    for j, n in enumerate(N):
        phi = np.random.default_rng([20261218, s, j]).random()
        u = (np.arange(n) + phi) / n
        xx.extend(shape(np.interp(u, arc(j), T), j))
        yy.extend([j] * n)
        qq.extend(u)
    p = np.random.default_rng([7123, s]).permutation(len(yy))
    return (np.array(xx)[p], np.array(yy)[p], np.array(qq)[p], 8)
from . import g2 as guard
from shapely.geometry import Polygon

def calc(job):
    f, s, m, sample = job
    x, y, q, r = data(f, s, sample)
    logs = []
    rings = guard.solve(x, m, logs)
    nxt = np.empty(len(y), int)
    for j in range(9):
        h = np.where(y == j)[0]
        h = h[q[h].argsort()]
        nxt[h] = np.roll(h, -1)
    sets = [set(), set(), set()]
    for stage, i, j in logs:
        sets[stage].update((np.minimum(i, j) * len(x) + np.maximum(i, j)).tolist())

    def stats(st):
        i, j = divmod(np.array(list(st), int), len(x))
        cr = y[i] != y[j]
        hit = (nxt[i] == j) | (nxt[j] == i)
        return [cr.sum(), hit.sum(), (~cr & ~hit).sum()]
    good = []
    cross = skip = hit = 0
    polys = []
    for h in rings:
        b = np.roll(h, 1)
        ok = (nxt[h] == b) | (nxt[b] == h)
        bad = y[h] != y[b]
        cross += bad.sum()
        skip += (~ok & ~bad).sum()
        hit += ok.sum()
        if ok.all() and len(h) == (y == y[h[0]]).sum():
            good.append(y[h[0]])
        polys.append(Polygon(x[h]))
    polys.sort(key=lambda p: p.area)
    invalid = any((not p.is_valid for p in polys)) or any((not b.contains(a) or a.boundary.intersects(b.boundary) for a, b in zip(polys, polys[1:])))
    eligible = -1
    if sample == 'iid':
        t = np.arctan2(-x[:, 1], x[:, 0]) % (2 * np.pi)
        z = np.c_[np.cos(t), np.sin(t)] * np.hypot(*x.T)[:, None]
        scale = guard.cKDTree(z).query(z, 3)[0][:, 2]
        h = np.quantile(scale[scale <= np.quantile(scale, 0.05) * 1.08], 0.7)
        eligible = int((np.linalg.norm(z - z[nxt], axis=1) <= h * 1.005).sum())
    return [f, s, m, len(rings), len(good), int(len(good) == 9), int(0 in good), int(8 in good), int(r in good), hit, cross, skip, *stats(sets[0]), *stats(sets[1]), *stats(sets[0] | sets[1]), int(invalid), *stats(sets[2]), eligible]

FIELDS = ("f seed mode rings exact full inner outer rare hit cross skip pcr phit "
          "pskip rcr rhit rskip acr ahit askip invalid ccr chit cskip within_cap").split()


def jobs(batch):
    start = 24 if batch == "holdout" else 0
    sample = "iid" if batch == "iid" else "regular"
    for mode in ("guard", "base"):
        for f in (1, 2, 3, 5, 6, 8):
            for seed in range(start, start + 24):
                yield f, seed, mode, sample
        if sample == "regular":
            for seed in range(start * 6, start * 6 + 144):
                yield 0, seed, mode, sample


if __name__ == "__main__":
    import argparse
    import sys
    parser = argparse.ArgumentParser()
    parser.add_argument("batch", choices=("primary", "holdout", "iid"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(FIELDS)
    with Pool(args.workers) as pool:
        writer.writerows(pool.imap(calc, jobs(args.batch), chunksize=4))
