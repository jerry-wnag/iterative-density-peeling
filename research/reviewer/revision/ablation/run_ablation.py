"""Pair frozen IDP fits by bypassing only the residual base-partition callback."""
import argparse
import csv
import hashlib
import io
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
from unittest.mock import patch
import zipfile

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.optimize import linear_sum_assignment


def sha(data):
    return hashlib.sha256(data).hexdigest()


def scores(truth, pred):
    _, a = np.unique(truth, return_inverse=True)
    _, b = np.unique(pred, return_inverse=True)
    nt, npred = np.bincount(a), np.bincount(b)
    counts = np.bincount(a * len(npred) + b, minlength=len(nt) * len(npred)).reshape(len(nt), len(npred))
    iou = counts / (nt[:, None] + npred[None, :] - counts)
    i, j = linear_sum_assignment(-iou)
    matched = np.zeros(len(nt))
    matched[i] = iou[i, j]
    pairs = lambda x: int(np.sum(x*(x-1)//2))
    n = len(truth)
    total, st, sp = n*(n-1)//2, pairs(nt), pairs(npred)
    denominator = total*(st+sp)-2*st*sp
    ari = 2*(total*pairs(counts)-st*sp)/denominator if denominator else 1.
    exact = "" if np.any(truth<0) else int(len(nt)==len(npred)==np.count_nonzero(counts))
    return dict(exact=exact, rare_iou=float(matched[nt==nt.min()].mean()), ari=ari, clusters=len(npred))


def canonical(p):
    _, first, inverse = np.unique(p, return_inverse=True, return_index=True)
    return first[inverse]


def init_worker(archive, source):
    global fixture, model
    sys.path.insert(0, str(source))
    from idp import model
    fixture = zipfile.ZipFile(archive)


def fit_one(x, seed, policy, enabled):
    initial = []
    bypassed = []
    peel = model.peel_majorities
    def trace(points, seed, partition, root_tree, refit, tree_for, stats, **kwargs):
        if not initial:
            initial.append(sha(np.ascontiguousarray(partition, dtype="<i8").tobytes()))
        def skip(subset, child_seed):
            bypassed.append(len(subset))
            # A single active component, with its own certificates to be tested.
            # A missing tree makes the next test build its normal local neighbors.
            return None, None
        return peel(points, seed, partition, root_tree, refit if enabled else skip, tree_for, stats, **kwargs)
    with patch.object(model, "peel_majorities", trace):
        result = model.fit(x, seed=seed, policy=policy)
    assert enabled or result.stats.residual_refits==len(bypassed)
    return result, initial[0], len(bypassed)


def run_case(task):
    raw=fixture.read("cases/"+task["case"]+".npz")
    if sha(raw)!=task["fixture_sha256"]:
        raise ValueError(task["case"]+" fixture checksum")
    with np.load(io.BytesIO(raw), allow_pickle=False) as f:
        x,y=f["X"],f["truth"]
        result=[]
        for policy,ref in (("archive","archive"),("specialist","hold")):
            on,ih,_=fit_one(x,int(task["seed"]),policy,True)
            off,oh,nskip=fit_one(x,int(task["seed"]),policy,False)
            if ih!=oh: raise AssertionError("unequal initial labels")
            if not np.array_equal(on.labels,f[ref]): raise AssertionError("on arm differs from archived labels")
            a,b=scores(y,on.labels),scores(y,off.labels)
            if np.any(on.labels<0) or np.any(off.labels<0):raise AssertionError("coverage")
            if on.stats.residual_refits==0 and not np.array_equal(on.labels,off.labels):raise AssertionError("unexpected intervention")
            # Do not interpret negative reference labels as a rare object.
            if a["exact"]=="":a["rare_iou"]=b["rare_iou"]=""
            row={k:task[k] for k in ("case","group","family","role","seed","n")}
            row.update(policy=policy,old_exact_set=task["old_exact_set"],old_six_set=task["old_six_set"],initial_sha256=ih,baseline_label_reference=ref,
                       partition_changed=int(not np.array_equal(canonical(on.labels),canonical(off.labels))),
                       refits_on=on.stats.residual_refits,refits_off=0,bypassed_off=nskip,
                       peels_on=on.stats.spr_peels,peels_off=off.stats.spr_peels,
                       witness_on=on.stats.witness_branches,witness_off=off.stats.witness_branches)
            for key in a:
                row[key+"_on"]=a[key]; row[key+"_off"]=b[key]
            result.append(row)
        return result


def summaries(rows):
    result=[]
    groups={"old_six_15":lambda x:x["old_six_set"],"old_exact_970":lambda x:x["old_exact_set"],
            "all_release":lambda x:True,"all_release_exact":lambda x:x["exact_on"]!="",
            "historical_random_rings":lambda x:x["group"]=="historical" and x["family"] in {"quad_iid","five_iid"},
            "historical_cd4_cd8":lambda x:x["group"]=="historical" and x["family"] in {"hipc_1228_cd4_cd8","hipc_1369_cd4_cd8"},
            "historical_target":lambda x:x["group"]=="historical" and x["role"]=="target"}
    for group,fn in groups.items():
        for policy in ("archive","specialist"):
            a=[r for r in rows if r["policy"]==policy and fn(r)]
            z=[r for r in a if r["exact_on"]!=""]
            if not a:
                continue
            row=dict(panel=group,policy=policy,n=len(a),exact_defined=len(z),
                     exact_on=sum(r["exact_on"] for r in z),exact_off=sum(r["exact_off"] for r in z),
                     gained=sum(r["exact_on"]>r["exact_off"] for r in z),lost=sum(r["exact_on"]<r["exact_off"] for r in z),
                     changed=sum(r["partition_changed"] for r in a),refits_on=sum(r["refits_on"] for r in a),
                     refit_inputs=sum(r["refits_on"]>0 for r in a),bypassed_off=sum(r["bypassed_off"] for r in a),
                     rare_iou_on=float(np.mean([r["rare_iou_on"] for r in z])),rare_iou_off=float(np.mean([r["rare_iou_off"] for r in z])))
            result.append(row)
    return result


def write_rows(p, rows):
    with open(p,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader();w.writerows(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=Path,required=True,help="Directory containing the frozen idp/ package")
    ap.add_argument("--fixtures",type=Path,required=True,help="Frozen release validation/fixtures.zip")
    ap.add_argument("--cohort",type=Path,default=Path(__file__).with_name("cohort.csv"))
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--workers",type=int,default=4)
    args=ap.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(args.fixtures) as z: manifest=json.loads(z.read("manifest.json"))
    with args.cohort.open() as f: cohort={x["case"]:x for x in csv.DictReader(f)}
    for task in manifest:
        row=cohort.get(task["case"])
        task.update(old_exact_set=int(row is not None),old_six_set=int(row["six_layer"]) if row else 0)
    manifest.sort(key=lambda t:(-t["old_six_set"],-t["old_exact_set"],t["case"]))
    out=[]
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(args.fixtures,args.source.resolve())) as pool:
        for i,items in enumerate(pool.map(run_case,manifest,chunksize=2),1):
            out.extend(items)
            if i==15 and all(t["old_six_set"] for t in out):
                print("First fifteen completed", flush=True)
                print(json.dumps([r for r in summaries(out) if r["panel"]=="old_six_15"]),flush=True)
            if i%200==0:print(i,flush=True)
    write_rows(args.output/"per_case.csv",out)
    sm=summaries(out)
    write_rows(args.output/"summary.csv",sm)
    audit=dict(inputs=len(manifest),fitted_partitions=len(out)*2,unchanged_root_pairs=len(out),
               baseline_partitions_equal_archive=len(out),baseline_labels_equal_archive=sum(int(r["n"]) for r in out),
               fixtures_sha256=sha(args.fixtures.read_bytes()),
               source_sha256={p.name:sha(p.read_bytes()) for p in sorted((args.source/"idp").glob("*.py"))})
    (args.output/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(audit,flush=True)


if __name__=="__main__": main()
