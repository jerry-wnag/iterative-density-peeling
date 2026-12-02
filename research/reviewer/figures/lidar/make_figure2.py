"""Recreate the manuscript LiDAR figure from the indexed predictions and original Sydney archive."""
from argparse import ArgumentParser
import hashlib
from io import BytesIO
from pathlib import Path
import tarfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.optimize import linear_sum_assignment


HERE = Path(__file__).resolve().parent
SCAN_MEMBER = "sydney-urban-objects-dataset/scans/scan.2738.csv"
SCAN_SHA256 = "f449f02b0b255378972750269e3bcb5a08fbc3a7453362ee58b63e34f82bcc16"


FIXTURE_SHA256 = "f04b67ecb453e6929e41a24be2c0768e45cdf286644fe21c6e3d6e56cae902cb"


def get_projection(data, source, fixture):
    if fixture:
        if hashlib.sha256(fixture.read_bytes()).hexdigest() != FIXTURE_SHA256:
            raise ValueError("The scan fixture differs from the frozen external study.")
        with np.load(fixture, allow_pickle=False) as scan:
            assert np.array_equal(scan["y"], data["y"])
            assert np.array_equal(scan["objects"], data["reference_names"])
            ix = data["focus_index"]
            assert np.array_equal(scan["full_scan_row"][ix], data["focus_source_rows"])
            return scan["X"][ix][:, (0, 2)]

    if source:
        with tarfile.open(source, "r:gz") as archive:
            raw = archive.extractfile(SCAN_MEMBER).read()
        if hashlib.sha256(raw).hexdigest() != SCAN_SHA256:
            raise ValueError("The scan file differs from the published source.")
        xz = np.loadtxt(BytesIO(raw), delimiter=",", usecols=(1, 3))
        return xz[data["focus_source_rows"]]
    if "focus_xz" in data:
        return data["focus_xz"]
    raise ValueError("Supply --raw-archive with the index-only data file.")


def adjusted_rand(y, pred):
    # All non-assigned points share a label, as in the benchmark.
    _, t = np.unique(y, return_inverse=True)
    _, p = np.unique(pred, return_inverse=True)
    counts = np.zeros((t.max() + 1, p.max() + 1), dtype=np.int64)
    np.add.at(counts, (t, p), 1)
    def pairs(v):
        return (v * (v - 1) // 2).sum().item()
    n_pairs = pairs(np.array([len(y)]))
    correct = pairs(counts)
    row = pairs(counts.sum(axis=1))
    col = pairs(counts.sum(axis=0))
    return (2 * (correct * n_pairs - row * col) /
            ((row + col) * n_pairs - 2 * row * col))


def match(y, pred):
    truth = np.unique(y)
    groups = np.unique(pred[pred >= 0])
    overlaps = np.array([[np.count_nonzero((y == t) & (pred == p)) /
                          np.count_nonzero((y == t) | (pred == p))
                          for p in groups] for t in truth])
    rows, cols = linear_sum_assignment(-overlaps)
    return {int(truth[i]): (int(groups[j]), overlaps[i, j])
            for i, j in zip(rows, cols) if overlaps[i, j] > 0}


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=HERE / "sydney_2738_index.npz")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--raw-archive", type=Path, help="Original complete Sydney .tar.gz")
    g.add_argument("--scan-fixture", type=Path, help="sydney_ext_02738.npz in the frozen external inputs.zip")
    ap.add_argument("--output-dir", type=Path, default=HERE)
    args = ap.parse_args()
    with np.load(args.data, allow_pickle=False) as data:
        y, specialist, hdb = (data[k] for k in ("y", "specialist", "hdbscan_a"))
        ix, bounds = data["focus_index"], data["bounds_xyz"]
        obj = data["reference_names"]
        xz = get_projection(data, args.raw_archive, args.scan_fixture)

    rare = np.flatnonzero(np.bincount(y) == np.bincount(y).min())
    assert len(rare) == 1
    sign = rare.item()
    neighbor = np.where(obj == "trash.1")[0].item()
    assert obj[sign] == "traffic_sign.25"
    assert len(ix) == 26 and np.all(np.isin(y[ix], [sign, neighbor]))
    assert (y[ix] == sign).sum() == 9 and (y[ix] == neighbor).sum() == 17
    sm, hm = match(y, specialist), match(y, hdb)
    assert sign not in sm and np.isclose(hm[sign][1], 8 / 9)
    assert np.all(specialist[ix] == sm[neighbor][0])
    assert np.sum(hdb[ix] == hm[sign][0]) == 8
    assert np.sum(hdb[ix] == -1) == 1
    assert np.all(hdb[ix][y[ix] == neighbor] == hm[neighbor][0])
    for name, v, matched in (("IDP specialist", specialist, sm),
                             ("HDBSCAN A", hdb, hm)):
        print(f"{name}: rare IoU {matched.get(sign, (None, 0))[1]:.8f}, "
              f"full-scan ARI {adjusted_rand(y, v):.8f}")
    truth_sign = y[ix] == sign
    teal, orange, plum, ink = "#007D83", "#A7581E", "#775690", "#233442"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.3,
                         "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "idp-figures-v2",
                         "axes.labelcolor": ink, "xtick.color": ink,
                         "ytick.color": ink, "text.color": ink})
    fig, axes = plt.subplots(1, 3, figsize=(7.15, 3.38), sharex=True, sharey=True)
    fig.subplots_adjust(left=.074, right=.988, bottom=.265, top=.826, wspace=.13)
    titles = ["(a)  Reference", "(b)  IDP specialist", "(c)  HDBSCAN A"]
    subtitles = ["9 sign and 17 trash returns", "One cluster of 26 returns", "Two clusters, one rejected"]
    for i, ax in enumerate(axes):
        ax.set_title(titles[i], fontsize=10.8, weight="semibold", pad=17)
        ax.text(.5, 1.025, subtitles[i], transform=ax.transAxes, ha="center",
                va="bottom", fontsize=7.3)
        ax.set_axisbelow(True)
        ax.grid(color="#e0e5e6", linewidth=.5)
        ax.set_xlim(bounds[:, 0]); ax.set_ylim(bounds[:, 2]); ax.set_aspect("equal")
        ax.set_xticks([6.5, 7.0, 7.5, 8.0]); ax.set_yticks([0, .5, 1, 1.5, 2, 2.5])
        ax.tick_params(length=2, width=.55, labelsize=7.6)
        for sp in ax.spines.values():
            sp.set_color("#a6b1b7"); sp.set_linewidth(.55)
        for is_sign, color, marker in [(True, teal, "o"), (False, orange, "^")]:
            keep = (truth_sign == is_sign)
            if i == 2:
                keep &= hdb[ix] >= 0
            ax.scatter(xz[keep,0], xz[keep,1], s=23, marker=marker,
                       c=(plum if i == 1 else color), linewidths=.38,
                       edgecolors="white", zorder=3)
        if i == 2:
            rej = xz[hdb[ix] < 0]
            ax.scatter(*rej.T, marker="x", s=36, color=ink, linewidths=1.1,zorder=4)
        ax.set_xlabel("X (m)", fontsize=8.3, labelpad=2.5)
    axes[0].set_ylabel("Z (m)", fontsize=8.3, labelpad=2.5)
    legend = [
        Line2D([], [], color=ink, marker="o", linestyle="", markersize=5,
               label="Reference traffic sign"),
        Line2D([], [], color=ink, marker="^", linestyle="", markersize=5,
               label="Reference trash object"),
        Line2D([], [], color=ink, marker="x", linestyle="", markersize=5,
               label="Rejected return")]
    fig.legend(handles=legend, frameon=False, loc="lower center",
               bbox_to_anchor=(.52,.055), ncol=3, handletextpad=.27,
               columnspacing=1.45, fontsize=7.9)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for kind in ("pdf", "svg", "png"):
        meta = {"CreationDate": None, "ModDate": None} if kind == "pdf" else {"Date": None} if kind == "svg" else {}
        fig.savefig(args.output_dir / f"figure2.{kind}", dpi=360, facecolor="white", metadata=meta)
    plt.close(fig)


if __name__ == "__main__":
    main()
