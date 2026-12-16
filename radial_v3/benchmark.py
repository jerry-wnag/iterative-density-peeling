"""Regenerate and check IDP B scores using the archived manifest."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment

from generator import random_example
from idp_radial import predict
from synthetic import draw

ARCHIVE = (Path(__file__).resolve().parents[1] / "research" / "extensions"
           / "2026-12-16" / "IDP_B_multilayer_IoU.csv")
SYNTHETIC = ("错位遮挡", "复杂变形")


def occluded(seed, k):
    c, r, y = random_example(seed, k)
    c, y = c.astype(int), y.astype(int)
    visible = np.zeros((128, k), bool)
    visible[c, y - 1] = True
    rng = np.random.default_rng(seed + 2233057)
    remove = rng.integers(1, k + 1, 128)
    keep = ~(visible.all(axis=1)[c] & (y == remove[c]))
    return (c[keep] + .5) / 128, r[keep], y[keep]


@lru_cache(maxsize=1)
def oct_data(path):
    return loadmat(path, simplify_cells=True)


def real_case(group, name, rep, folder):
    if group == "地形等高线":
        with np.load(folder / f"DEM--{int(name)}--{rep}.npz") as z:
            return z["t"], z["r"], z["y"]
    data = oct_data(folder / "circular.mat")
    r = data["interpolation"]
    y, col = np.indices(r.shape)
    t = (col + .5) / 768
    if group == "环形OCT":
        ix = [int(v) - 1 for v in name[1:]]
        t, r, y = t[ix], r[ix], y[ix]
    elif group == "OCT各层保留约25%":
        keep = np.random.default_rng(512 + rep).random(t.shape) < .25
        t, r, y = t[keep], r[keep], y[keep]
    elif group == "OCT控制点":
        c = np.vstack([np.c_[v["coordinates"].T, np.full(v["coordinates"].shape[1], i)]
                       for i, v in enumerate(data["points_save"])])
        t, r, y = (c[:, 0] - .5) / 768, c[:, 1], c[:, 2]
    else:
        raise ValueError(group)
    ix = np.random.default_rng(971).permutation(t.size)
    return (t.ravel()[ix], r.ravel()[ix] * (4 / np.percentile(r, 95)),
            np.unique(y.ravel(), return_inverse=True)[1][ix] + 1)


def scores(y, labels, k):
    valid = labels > 0
    classes, pred = np.unique(labels[valid], return_inverse=True)
    mat = np.zeros((k, len(classes)), int)
    np.add.at(mat, (y[valid] - 1, pred), 1)
    a, b = linear_sum_assignment(-mat)
    sizes = np.bincount(y, minlength=k + 1)[1:]
    iou = np.zeros(k)
    iou[a] = mat[a, b] / (sizes[a] + mat.sum(axis=0)[b] - mat[a, b])
    return (sizes[0], iou.mean(), iou[0], iou.min(), int(iou[0] == 1),
            int(iou[0] == 0), valid.mean())


def check(job):
    row, folder = job
    condition, group, k, name, rep = row[:5]
    k, rep = int(k), int(rep)
    if group == SYNTHETIC[0]:
        t, r, y = occluded(int(name), k)
    elif group == SYNTHETIC[1]:
        t, r, y = draw(int(name), int(name) % 100 // 10, k)
    else:
        t, r, y = real_case(group, name, rep, folder)
    if condition == "第1层保留约10%":
        rng = np.random.default_rng(6172191 + rep + int(name.removeprefix("b")) * 31)
        first = np.flatnonzero(y == 1)
        keep = y != 1
        keep[rng.choice(first, size=max(1, round(.1 * len(first))), replace=False)] = True
        t, r, y = t[keep], r[keep], y[keep]
    result = scores(y, predict(t, r, k)["labels"], k)
    if not np.allclose(result, np.asarray(row[5:], float), atol=5.1e-9, rtol=0):
        raise AssertionError(f"Mismatch: {row} vs {result}")
    return group, condition, result[1], result[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--inputs", type=Path, help="Include OCT and terrain trials with local files")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with args.archive.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        next(reader)
        jobs = [(r, args.inputs) for r in reader if args.inputs or r[1] in SYNTHETIC]
    expected = 2942 if args.inputs else 2720
    if len(jobs) != expected or len({tuple(r[:5]) for r, _ in jobs}) != expected:
        raise ValueError(f"Expected {expected} distinct trial IDs")
    groups = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for group, condition, mean, first in pool.map(check, jobs, chunksize=4):
            groups.setdefault((group, condition), []).append((mean, first))
    for key, values in groups.items():
        print(*key, len(values), "mIoU and first-layer IoU:", np.mean(values, axis=0))
    print(f"Verified {len(jobs)} records")


if __name__ == "__main__":
    main()
