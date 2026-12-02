"""Extend the same paired intervention to the two frozen between-input transfer panels."""
import argparse
import csv
import io
from pathlib import Path
import sys
import zipfile
import run_ablation as abl
import numpy as np


def evaluate(source, study, output):
    sys.path.insert(0, str(source.resolve()))
    from idp import model
    abl.model=model
    rows=[]
    for panel in ("external","shell"):
        directory=study/panel
        inputs=zipfile.ZipFile(directory/"inputs.zip")
        labels=zipfile.ZipFile(directory/("predictions.zip" if panel=="shell" else "transfer_predictions.zip"))
        for item in csv.DictReader((directory/"manifest.csv").open()):
            name=item["case"]+".npz"; buf=inputs.read(name)
            if abl.sha(buf)!=item["sha256"]: raise ValueError(name)
            with np.load(io.BytesIO(buf),allow_pickle=False) as case, np.load(io.BytesIO(labels.read(name)),allow_pickle=False) as archive:
                x,y=case["X"],case["y"]
                for policy in ("archive","specialist"):
                    on,initial,_=abl.fit_one(x,int(item["fit_seed"]),policy,True)
                    off,check,skipped=abl.fit_one(x,int(item["fit_seed"]),policy,False)
                    if initial!=check or not np.array_equal(on.labels,archive[policy]):raise ValueError(name)
                    a,b=abl.scores(y,on.labels),abl.scores(y,off.labels)
                    r=dict(panel=panel,case=item["case"],policy=policy,n=len(y),initial_sha256=initial,
                           refits_on=on.stats.residual_refits,bypassed_off=skipped,
                           changed=int(not np.array_equal(abl.canonical(on.labels),abl.canonical(off.labels))))
                    for k in a:r[k+"_on"]=a[k];r[k+"_off"]=b[k]
                    rows.append(r)
    summary=[]
    for panel in ("external","shell"):
        for policy in ("archive","specialist"):
            s=[r for r in rows if r["panel"]==panel and r["policy"]==policy]
            summary.append(dict(panel=panel,policy=policy,inputs=len(s),changed=sum(r["changed"] for r in s),
                                exact_on=sum(r["exact_on"] for r in s),exact_off=sum(r["exact_off"] for r in s),
                                refits_on=sum(r["refits_on"] for r in s),refit_inputs=sum(r["refits_on"]>0 for r in s),
                                rare_iou_on=np.mean([r["rare_iou_on"] for r in s]),rare_iou_off=np.mean([r["rare_iou_off"] for r in s]),
                                gain_iou=sum(r["rare_iou_on"]>r["rare_iou_off"]+1e-12 for r in s),
                                loss_iou=sum(r["rare_iou_on"]<r["rare_iou_off"]-1e-12 for r in s)))
    output.mkdir(parents=True,exist_ok=True)
    abl.write_rows(output/"transfer_per_case.csv",rows);abl.write_rows(output/"transfer_summary.csv",summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["source","study","output"]:parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    evaluate(args.source,args.study,args.output)
