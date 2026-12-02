"""Verify the two refitting summaries independently from their supplied case records."""
from collections import defaultdict
import csv
from math import isclose
from pathlib import Path
from statistics import fmean

PATH = Path(__file__).resolve().parent


def read(name):
    with (PATH / name).open(newline="") as f:
        return list(csv.DictReader(f))


def check(expected, recovered):
    for k, v in recovered.items():
        if not isclose(float(expected[k]), v, rel_tol=0, abs_tol=1e-12):
            raise ValueError(f"{expected['panel']} / {expected['policy']} / {k}: {v} != {expected[k]}")


pairs = read("per_case.csv")
assert len(pairs) == len({(r["case"], r["policy"]) for r in pairs}) == 3228
assert all(r["refits_off"] == "0" for r in pairs)
subsets = {
    "all_release": lambda r: True,
    "old_exact_970": lambda r: r["old_exact_set"] == "1",
    "old_six_15": lambda r: r["old_six_set"] == "1",
    "all_release_exact": lambda r: r["exact_on"] != "",
    "historical_random_rings": lambda r: r["group"] == "historical" and r["family"] in ("five_iid", "quad_iid"),
    "historical_cd4_cd8": lambda r: r["group"] == "historical" and r["family"] in ("hipc_1228_cd4_cd8", "hipc_1369_cd4_cd8"),
    "historical_target": lambda r: r["group"] == "historical" and r["role"] == "target",
}
for row in read("summary.csv"):
    group = [r for r in pairs if r["policy"] == row["policy"] and subsets[row["panel"]](r)]
    known = [r for r in group if r["exact_on"] != ""]
    cmp = [int(r["exact_on"]) - int(r["exact_off"]) for r in known]
    rec = dict(n=len(group), exact_defined=len(known), gained=cmp.count(1), lost=cmp.count(-1),
               refit_inputs=sum(int(r["refits_on"]) > 0 for r in group),
               changed=sum(int(r["partition_changed"]) for r in group))
    for key in ("refits_on", "bypassed_off"):
        rec[key] = sum(int(r[key]) for r in group)
    for arm in ("on", "off"):
        rec["exact_"+arm] = sum(int(r["exact_"+arm]) for r in known)
        rec["rare_iou_"+arm] = fmean(float(r["rare_iou_"+arm]) for r in known)
    check(row, rec)

transfer = defaultdict(list)
for r in read("transfer_per_case.csv"):
    transfer[(r["panel"], r["policy"])].append(r)
for row in read("transfer_summary.csv"):
    case = transfer[(row["panel"], row["policy"])]
    assert len(case) == len({r["case"] for r in case})
    d = [float(r["rare_iou_on"]) - float(r["rare_iou_off"]) for r in case]
    rec = dict(inputs=len(case), changed=sum(int(r["changed"]) for r in case),
               refits_on=sum(int(r["refits_on"]) for r in case),
               refit_inputs=sum(int(r["refits_on"]) > 0 for r in case),
               gain_iou=sum(x > 1e-12 for x in d), loss_iou=sum(x < -1e-12 for x in d))
    for arm in ("on", "off"):
        rec["exact_"+arm] = sum(int(r["exact_"+arm]) for r in case)
        rec["rare_iou_"+arm] = fmean(float(r["rare_iou_"+arm]) for r in case)
    check(row, rec)
print("Checked 3,228 release policy pairs, 152 transfer policy pairs and both tables.")
