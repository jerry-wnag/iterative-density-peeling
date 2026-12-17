"""Rebuild the 120 rare-layer inputs and verify each score in rare.csv."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from radial_v3.generator import random_example
from radial_v3.synthetic import draw

from . import predict

METHODS = ("f3", "support", "arc")
METRICS = (
    "rank_acc",
    "cluster_acc",
    "mean_iou",
    "rank_rare",
    "best_rare",
    "ari",
    "exact_cluster",
)


def occluded(seed, k):
    c, r, y = random_example(seed, k)
    c, y = c.astype(int), y.astype(int)
    visible = np.zeros((128, k), bool)
    visible[c, y - 1] = True
    rng = np.random.default_rng(seed + 2233057)
    remove = rng.integers(1, k + 1, 128)
    keep = ~(visible.all(axis=1)[c] & (y == remove[c]))
    return (c[keep] + 0.5) / 128, r[keep], y[keep]


def generate(row):
    seed, k = int(row["seed"]), int(row["K"])
    if row["family"] == "occlusion":
        t, r, y = occluded(seed, k)
    elif row["family"] == "deformation":
        t, r, y = draw(seed, seed % 100 // 10, k)
    else:
        raise ValueError(row)
    rng = np.random.default_rng(6172191 + seed * 31)  # replicate 0
    first = np.flatnonzero(y == 1)
    keep = y != 1
    keep[rng.choice(first, size=max(1, round(0.1 * len(first))), replace=False)] = True
    return t[keep], r[keep], y[keep], k


def scores(y, p, k):
    counts = np.bincount((y - 1) * (k + 1) + p, minlength=k * (k + 1)).reshape(k, k + 1)
    b = counts[:, 1:]
    a, z = linear_sum_assignment(-b)
    total = b[a, z].sum()
    sizes = counts.sum(1)
    iou = b / np.maximum(1, sizes[:, None] + b.sum(0) - b)

    def pairs(x):
        return np.sum(x * (x - 1) / 2)

    n_true = pairs(sizes)
    n_pred = pairs(counts.sum(0))
    expected = n_true * n_pred / pairs(len(y))
    denominator = (n_true + n_pred) / 2 - expected
    ari = (pairs(counts) - expected) / denominator if denominator else 1.0
    return np.array(
        [
            b.trace() / len(y),
            total / len(y),
            iou.diagonal().mean(),
            iou[0, 0],
            iou[0].max(),
            ari,
            int(total == len(y)),
        ]
    )


def evaluate(row):
    t, r, y, k = generate(row)
    return np.array([scores(y, predict(t, r, k, method=m), k) for m in METHODS])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    with Path(__file__).with_name("rare.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 120 or len({row["id"] for row in rows}) != 120:
        raise ValueError("Expected 120 distinct cases")
    with ProcessPoolExecutor(args.workers) as pool:
        results = np.stack(list(pool.map(evaluate, rows)))
    ref = np.array(
        [
            [[float(row[m + "_" + name]) for name in METRICS] for m in METHODS]
            for row in rows
        ]
    )
    np.testing.assert_allclose(results, ref, rtol=0, atol=1e-9)
    print("Verified 120 cases per method. Columns:", *METRICS)
    for method, means in zip(METHODS, results.mean(0)):
        print(method, means.round(6))


if __name__ == "__main__":
    main()
