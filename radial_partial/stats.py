from pathlib import Path
import numpy as np, pandas as pd

DATA = Path(__file__).with_name("data")
groups = ["strong", "check", "fresh", "standard", "rare", "high", "real"]


def table(s, field="group"):
    a = []
    for key, d in s.groupby(field):
        diff = d.new_rank_acc - d.base_rank_acc
        rng = np.random.default_rng(262)
        ci = np.percentile(
            rng.choice(diff.to_numpy(), (5000, len(diff))).mean(1), [2.5, 97.5]
        )
        a.append(
            dict(
                panel=key,
                n=len(d),
                accepted=int(d.accepted.sum()),
                win=(diff > 1e-10).sum(),
                tie=(abs(diff) <= 1e-10).sum(),
                lost=(diff < -1e-10).sum(),
                base=d.base_rank_acc.mean(),
                new=d.new_rank_acc.mean(),
                delta=diff.mean(),
                lo=ci[0],
                hi=ci[1],
                **{
                    k: d[k].mean()
                    for k in [
                        "base_cluster_acc",
                        "new_cluster_acc",
                        "base_mean_iou",
                        "new_mean_iou",
                        "base_ari",
                        "new_ari",
                        "base_best_rare",
                        "new_best_rare",
                        "raw_rank_acc",
                        "ablate_rank",
                    ]
                    if k in d
                },
                fixed=d.fixed.sum(),
                broken=d.broken.sum(),
            )
        )
    return pd.DataFrame(a).set_index("panel")


if __name__ == "__main__":
    for bundle in ["paired", "new"]:
        d = pd.read_csv(DATA / (bundle + ".csv"), dtype={"id": str})
        if bundle == "paired":
            d = pd.concat(
                [d, pd.read_csv(DATA / "real.csv", dtype={"id": str})],
                ignore_index=True,
            )
        s = table(d)
        if bundle == "paired":
            sub = s.loc[groups].mean()
            print(
                sub[
                    [
                        "base",
                        "new",
                        "base_cluster_acc",
                        "new_cluster_acc",
                        "base_mean_iou",
                        "new_mean_iou",
                        "base_ari",
                        "new_ari",
                    ]
                ]
            )
        print(s.iloc[:, :13].round(5).to_string())
        print(s.loc["high"].round(6).to_dict())
        print(
            "rare IoU", s.loc["rare", "base_best_rare"], s.loc["rare", "new_best_rare"]
        )
        h = table(d[d.group == "high"], "K")
        print(h[["n", "accepted", "win", "lost", "base", "new"]].round(5))
        print(
            d.iloc[(d.new_rank_acc - d.base_rank_acc).argmin()][
                ["group", "seed", "K", "base_rank_acc", "new_rank_acc"]
            ]
        )

    for bundle in ["paired", "new"]:
        dat = pd.read_csv(DATA / (bundle + ".csv"))
        h = dat[dat.group == "high"]
        effect = (h.new_rank_acc - h.base_rank_acc).groupby(h.seed).mean().to_numpy()
        print(
            bundle,
            "by seed",
            np.percentile(
                np.random.default_rng(2026)
                .choice(effect, (10000, len(effect)))
                .mean(1),
                [2.5, 97.5],
            ),
        )
