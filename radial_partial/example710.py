"""Run in the unpacked folder. Optional --plot requires matplotlib."""

from radial_partial import predict, register
from .synthetic import generate_trial
import numpy as np
import sys


def main(plot=False):
    t, r, y = generate_trial("high", 88620002, 20, "bump", 0.0)
    new, info = predict(t, r, 20, details=True)
    old = info["old"]
    print("710", len(t), sum(old == y), sum(new == y), info["audit"])
    np.testing.assert_array_equal(new, y)
    assert sum(old == y) == 1501
    if not plot:
        return
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update(
        {
            "font.family": ["Noto Sans CJK JP", "DejaVu Sans"],
            "axes.unicode_minus": False,
        }
    )
    u, v, _ = register(t, r, info["global_ids"])
    fig, axes = plt.subplots(2, 1, figsize=(12, 8), dpi=160)
    fig.subplots_adjust(left=0.068, right=0.97, top=0.82, bottom=0.107, hspace=0.35)
    navy = "#132f45"
    teal = "#007b78"
    red = "#d44b2c"
    fig.text(
        0.05,
        0.935,
        "第 710 号样本   /   20 层嵌套的径向展开",
        color=navy,
        size=20,
        weight="bold",
    )
    fig.text(
        0.05,
        0.887,
        "同一组 4,506 个观测点，按校正后的角度和半径展开。颜色表示预测层号是否与真值一致。",
        size=11,
        color="#435c6b",
    )
    fig.legend(
        [
            Line2D([0], [0], marker="o", color=x, ls="", markersize=6)
            for x in [teal, red]
        ],
        ["层号正确", "层号错误"],
        frameon=False,
        loc="upper right",
        ncol=2,
        bbox_to_anchor=(0.98, 0.976),
    )
    for ax, p, title in zip(axes, [old, new], ["v3.1.0", "多窗口层序约束"]):
        for status, color in [(True, teal), (False, red)]:
            ix = (p == y) == status
            ax.scatter(u[ix] * 360, v[ix], s=3.4, color=color, linewidths=0)
        ax.set_xlim(0, 360)
        ax.set_ylim(0, 12)
        ax.set_xticks(np.arange(0, 361, 45))
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#bdced7")
        ax.set_title(title, loc="left", color=navy, weight="bold", size=13)
        ax.set_title(
            f"层号正确率  {(p == y).mean():.2%}    /    错误  {sum(p != y):,} 点",
            loc="right",
            color=navy,
            size=11,
        )
        ax.set_ylabel("半径", color=navy)
        ax.tick_params(colors="#577082", labelsize=9)
    axes[-1].set_xlabel("角度（度）", color=navy)
    fig.savefig("case710.png")


if __name__ == "__main__":
    main("--plot" in sys.argv)
