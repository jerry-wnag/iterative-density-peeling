"""Render English manuscript Figures 1 and 3 using the bundled records and coordinates."""
from pathlib import Path
import csv
from argparse import ArgumentParser

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy.optimize import linear_sum_assignment

DEST = Path(__file__).resolve().parent
ROOT = DEST.parent
DARK = "#21313A"
ORANGE = "#AD4C18"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "text.color": DARK,
    "axes.labelcolor": DARK, "xtick.color": DARK, "ytick.color": DARK,
    "pdf.fonttype": 42, "svg.fonttype": "path", "svg.hashsalt": "idp-figures-v2",
    "axes.linewidth": 0.6, "savefig.facecolor": "white", "savefig.dpi": 360,
})


def align_clusters(y, p):
    truth, yi, sizes = np.unique(y, return_inverse=True, return_counts=True)
    predicted, pi = np.unique(p, return_inverse=True)
    assert np.min(predicted) >= 0  # The two IDP workpoints assign all points.
    counts = np.zeros((truth.size, predicted.size), dtype=int)
    np.add.at(counts, (yi, pi), 1)
    iou = counts / (sizes[:, None] + counts.sum(axis=0) - counts)
    i, j = linear_sum_assignment(-iou)
    scores = np.zeros(truth.size)
    scores[i] = iou[i, j]
    color_id = np.full(predicted.size, -1, dtype=int)
    mask = counts[i, j] > 0
    color_id[j[mask]] = i[mask]
    extra = color_id < 0
    color_id[extra] = np.arange(np.sum(extra)) + truth.size
    return color_id[pi], scores[sizes == min(sizes)].mean(), sizes[yi] == min(sizes)


def save_all(fig, path, stem):
    path.mkdir(parents=True, exist_ok=True)
    for kind in ("pdf", "svg", "png"):
        meta = {"CreationDate": None, "ModDate": None} if kind == "pdf" else {"Date": None} if kind == "svg" else {}
        fig.savefig(path / f"{stem}.{kind}", metadata=meta, dpi=360, facecolor="white")


def nondominated(points):
    unique = set(map(tuple, points))
    return sorted(p for p in unique
                  if not any(q != p and q[0] >= p[0] and q[1] >= p[1] for q in unique))


def draw_front(ax, frontier, color):
    # For a fidelity threshold x between adjacent configurations, the best
    # feasible score is the one at the higher-fidelity end of this interval.
    xs, ys = zip(*frontier)
    ax.step(xs, ys, where="pre", color=color, linewidth=.82, dashes=(4, 2.5),
            zorder=2, clip_on=True)


def plot_comparators(ax, series, frontier, scale):
    for name, marker, color, xy in series:
        ax.scatter(xy[:, 0], xy[:, 1], s=22 * scale, marker=marker,
                   facecolors=color, edgecolors="white", linewidths=.38,
                   zorder=4, alpha=.94)
    fx, fy = zip(*frontier)
    ax.scatter(fx, fy, s=63 * scale, facecolors="none", edgecolors=DARK,
               linewidths=.72, zorder=5, clip_on=False if scale == 1 else True)
    draw_front(ax, frontier, "#59737D")


def pareto(output):
    with (ROOT / "data/grid_74_configs.csv").open() as file:
        data = list(csv.DictReader(file))
    styles = [("HDBSCAN", "s", "#407CA0"), ("OPTICS", "^", "#985E83"),
              ("SCAN", "o", "#198674")]
    def coordinates(rows):
        return np.array([(100 * float(r["single_rate"]), float(r["ring_iou"])) for r in rows])
    series = [(name, marker, color, coordinates([r for r in data if r["method"] == name]))
              for name, marker, color in styles]
    comp_points = np.vstack([v[-1] for v in series])
    idp = [r for r in data if r["method"] == "IDP"]
    idp_xy = coordinates(idp)
    baseline_front = nondominated(comp_points)
    pooled_front = nondominated(np.vstack([comp_points, idp_xy]))
    assert len(data) == 74 and len(comp_points) == 72 and len(baseline_front) == 6
    assert set(pooled_front) == set(map(tuple, idp_xy))

    fig, ax = plt.subplots(figsize=(6.45, 3.68))
    fig.subplots_adjust(left=.112, right=.977, top=.867, bottom=.156)
    ax.set_xlim(-2.0, 101.7)
    ax.set_ylim(-.023, 1.0)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_yticks(np.arange(0, 1.01, .2))
    ax.set_yticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.set_xlabel("Single-cluster fidelity (%)", labelpad=5)
    ax.set_ylabel("Mean rare-cluster IoU", labelpad=6)
    ax.set_axisbelow(True)
    ax.grid(color="#E0E6E8", linewidth=.48)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#879299")
    ax.tick_params(length=3, width=.6, labelsize=8)
    plot_comparators(ax, series, baseline_front, 1)
    draw_front(ax, pooled_front, ORANGE)
    for r, (x, y) in zip(idp, idp_xy):
        ax.scatter(x, y, marker="D", s=43, color=ORANGE, edgecolor="white", lw=.6, zorder=6)
        is_archive = r["config"] == "archive"
        ax.annotate(f"IDP {r['config']}\n{x:.2f}%, {y:.3f}", (x, y),
                    xytext=(-6 if is_archive else 7, 6 if is_archive else 0),
                    textcoords="offset points", ha="right" if is_archive else "left",
                    va="bottom" if is_archive else "center", fontsize=8.1, color=ORANGE,
                    linespacing=1.22)

    # This zoom keeps the original coordinates and deliberately uses no jitter.
    zoom = ax.inset_axes([.073, .527, .345, .354])
    zoom.set_zorder(8)
    zoom.set_facecolor("#FAFCFC")
    zoom.set_xlim(-.72, 20.4)
    zoom.set_ylim(-.009, .175)
    zoom.set_xticks([0, 5, 10, 15, 20])
    zoom.set_yticks([0, .08, .16])
    zoom.set_yticklabels(["0", ".08", ".16"])
    zoom.tick_params(labelsize=6.65, pad=1.8, length=2.3, width=.45)
    zoom.set_axisbelow(True)
    zoom.grid(color="#DFE6E9", lw=.4)
    for spine in zoom.spines.values():
        spine.set_color("#7A898F")
        spine.set_linewidth(.55)
    inside = (comp_points[:, 0] <= 20) & (comp_points[:, 1] <= .16)
    zoom.set_title(f"Magnified region · {inside.sum()} settings", loc="left",
                   fontsize=7.3, color=DARK, pad=3, weight="medium")
    plot_comparators(zoom, series, baseline_front, .56)
    from matplotlib.patches import Rectangle, ConnectionPatch
    ax.add_patch(Rectangle((-.72, -.009),21.12,.184, linewidth=.65,
                           edgecolor="#6D7B81", facecolor="none", zorder=3))
    ax.add_artist(ConnectionPatch(xyA=(20.4, .175), coordsA=ax.transData,
                  xyB=(1, 0), coordsB=zoom.transAxes, color="#94A0A6",
                  lw=.55, zorder=1))

    handles = [Line2D([], [], marker=marker, color=color, ls="none", ms=4.8,
                      label=("Graph SCAN" if name == "SCAN" else name))
               for name, marker, color, _ in series]
    handles.extend([
        Line2D([], [], marker="o", markerfacecolor="none", markeredgecolor=DARK,
               markersize=5, linewidth=.85, color="#59737D", dashes=(4, 2.5),
               label="Comparator frontier"),
        Line2D([], [], marker="D", ms=4.1, linewidth=.85, color=ORANGE,
               dashes=(4, 2.5), label="Pooled frontier")])
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, 1.067),
              frameon=False, fontsize=7.4, ncol=5, columnspacing=1.05,
              handlelength=1.6, handletextpad=.3, borderaxespad=0)
    save_all(fig, output, "figure1")
    plt.close(fig)

def cases(output):
    data = []
    for row_title, filename in [
        ("(a) Four rings", "historical_fresh__quad_iid_01.npz"),
        ("(b) Sheared shells", "sheared_curve_2d_g0_c0_r0.npz"),
    ]:
        with np.load(DEST / "examples" / filename, allow_pickle=False) as case:
            data.append((row_title, case["X"], case["truth"], case["archive"], case["specialist"]))
    palette = ["#427697", "#D48E22", "#148173", "#B94869", "#7E67AA", "#716451"]
    fig, axes = plt.subplots(2, 3, figsize=(6.45, 3.90))
    fig.subplots_adjust(left=.098, right=.992, top=.833, bottom=.026, wspace=.11, hspace=.22)
    for col, label in enumerate(["Reference layers", "IDP archive", "IDP specialist"]):
        box = axes[0, col].get_position()
        fig.text((box.x0 + box.x1)/2, .965, label, weight="semibold", fontsize=9.8,
                 ha="center", va="top")
    for row, (label, x, y, archive, specialist) in enumerate(data):
        box = axes[row, 0].get_position()
        fig.text(.032, (box.y0 + box.y1)/2, label, rotation=90, ha="center",
                 va="center", fontsize=8.4, weight="semibold")
        for col, labels in enumerate([y, archive, specialist]):
            ax = axes[row, col]
            colors, rare_score, rare = align_clusters(y, labels)
            for color in np.unique(colors):
                ax.scatter(*x[colors == color].T, s=4.45, color=palette[color], linewidth=0)
            ax.scatter(*x[rare].T, s=22, facecolor="none", edgecolor="#20292C", lw=.58)
            extent = np.ptp(x, axis=0)
            ax.set_xlim(x[:, 0].min() - .06*extent[0], x[:, 0].max() + .06*extent[0])
            ax.set_ylim(x[:, 1].min() - .065*extent[1], x[:, 1].max() + .065*extent[1])
            ax.set_aspect("equal", adjustable="box")
            ax.axis("off")
            k = len(np.unique(labels))
            cluster_word = "cluster" if k == 1 else "clusters"
            title = (f"{k} layers · {len(x)} points" if col == 0 else
                     f"{k} {cluster_word} · IoU {rare_score:.3f}")
            ax.set_title(title, pad=2, fontsize=7.9, color="#45565D")
            print(label, col, title, np.unique(labels,return_counts=True)[1], "rare:", int(rare.sum()))
    save_all(fig, output, "figure3")
    plt.close(fig)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, default=DEST)
    args = ap.parse_args()
    pareto(args.output_dir)
    cases(args.output_dir)
