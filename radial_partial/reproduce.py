"""Recreate synthetic trials and compare metrics with the saved runs."""

from pathlib import Path
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from radial_partial import predict
from radial_v31.benchmark import scores, METRICS
from .synthetic import generate_trial


def one(row):
    g, seed, k, fam, rot = (
        row["group"],
        int(row["seed"]),
        int(row["K"]),
        row["family"],
        float(row["rotation"]),
    )
    t, r, y = generate_trial(g, seed, k, fam, rot)
    labels, info = predict(t, r, k, details=True)
    for mode, p in [("base", info["old"]), ("new", labels), ("raw", info["proposal"])]:
        ref = [row[mode + "_" + name] for name in METRICS]
        np.testing.assert_allclose(
            scores(y, p, k),
            ref,
            rtol=0,
            atol=1e-9,
            err_msg=str((g, seed, k, fam, mode)),
        )
    if "ablate_rank" in row and np.isfinite(row["ablate_rank"]):
        ab = predict(t, r, k, ident=False)
        np.testing.assert_allclose(
            np.mean(y == ab), row["ablate_rank"], atol=1e-10, rtol=0
        )
    return 1


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--suite", choices=["paired", "new"], default="new")
    p.add_argument("--group")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--limit", type=int)
    args = p.parse_args()
    df = pd.read_csv(
        Path(__file__).with_name("data") / (args.suite + ".csv"),
        dtype={"id": str},
        float_precision="round_trip",
    )
    df = df[df.group != "real"]
    if args.group:
        df = df[df.group == args.group]
    if args.limit:
        df = df.head(args.limit)
    if not len(df):
        raise ValueError("No synthetic cases selected")
    with ProcessPoolExecutor(args.workers) as pool:
        print("Verified cases:", sum(pool.map(one, df.to_dict("records"))))
