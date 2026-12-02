"""Reproduce the local post-hoc benchmark. Run from this directory with Python 3.11+."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import os
import sys
import zipfile

for var in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS","MKL_NUM_THREADS"]:
    os.environ[var] = "1"
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import HDBSCAN
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code"))
from idp import fit

PARAMS = [(4,4,False), (4,5,True), (4,2,False), (4,2,True), (2,2,False), (2,2,True)]

def measure(y, p, focus):
    actual, yi, counts = np.unique(y, return_inverse=True, return_counts=True)
    keys, pi, sizes = np.unique(p, return_inverse=True, return_counts=True)
    nonnoise = keys >= 0
    cross = np.bincount(yi * len(keys) + pi, minlength=len(keys)*len(actual)).reshape(len(actual),len(keys))
    overlaps = cross[:,nonnoise]
    iou = overlaps / (counts[:,None] + sizes[nonnoise] - overlaps)
    left,right = linear_sum_assignment(iou,maximize=True)
    matched = np.zeros(len(actual))
    matched[left] = iou[left,right]
    target = int(np.flatnonzero(actual==focus)[0])
    column = right[left==target]
    tp = int(overlaps[target,column[0]]) if len(column) else 0
    fp = int(sizes[nonnoise][column[0]])-tp if len(column) else 0
    fn = int(counts[target])-tp
    return dict(ari=adjusted_rand_score(y,p),rare_iou=matched[counts==counts.min()].mean(),
                macro_iou=matched.mean(),target_iou=matched[target],target_n=int(counts[target]),
                tp=tp,fp=fp,fn=fn,target_nonnoise_parts=int(np.count_nonzero(overlaps[target])),
                target_rejected=int(cross[target,~nonnoise].sum()),coverage=np.mean(p>=0),
                clusters=int(sum(nonnoise)),exact=int(np.all(matched==1) and len(actual)==len(keys) and nonnoise.all()))

def run(job):
    family,case,scan,size,rep = job
    is_scan = family == "sydney"
    name = case+".npz" if is_scan else "cases/"+case+".npz"
    path = ROOT/"inputs"/("scans.zip" if is_scan else "control_flow_coordinates.zip")
    with zipfile.ZipFile(path) as z, np.load(BytesIO(z.read(name)), allow_pickle=False) as data:
        X, y = data["X"], data["y" if "y" in data else "truth"]
        actual, counts = np.unique(y,return_counts=True)
        target = actual[np.argmin(counts)]
        if is_scan and size:
            ids=np.flatnonzero(y==target)
            fullrows=data["full_scan_row"]
            ordered=sorted(ids,key=lambda i:sha256(f"idp-independent-thin-v1/{scan}/{rep}/{fullrows[i]}".encode()).digest())
            keep=(y!=target)
            keep[ordered[:size]]=True
            X,y=X[keep],y[keep]
    rows=[]
    prefix=dict(group=family,case=case,scan=scan,returns=size,replicate=rep)
    for m,s,a in PARAMS:
        label=HDBSCAN(min_cluster_size=m,min_samples=s,allow_single_cluster=a,
                      cluster_selection_method="eom",copy=True,n_jobs=1).fit_predict(X)
        rows.append(dict(**prefix,config=f"H_m{m}_s{s}_a{int(a)}",**measure(y,label,target)))
    if is_scan:
        for policy in ["archive","specialist"]:
            ans=fit(X,seed=20261201,policy=policy)
            rows.append(dict(**prefix,config=policy,peels=ans.stats.spr_peels,refits=ans.stats.residual_refits,
                             **measure(y,ans.labels,target)))
    return rows

if __name__=="__main__":
    scans=pd.read_csv(ROOT/"inputs/sydney_manifest.csv")
    jobs=[]
    with zipfile.ZipFile(ROOT/"inputs/scans.zip") as archive:
        for r in scans.itertuples():
            assert sha256(archive.read(r.case+".npz")).hexdigest()==r.sha256
            jobs.append(("sydney",r.case,r.scan_id,0,0))
            if r.smallest_retained>16:
                jobs.extend(("sydney",r.case,r.scan_id,size,rep) for size in (4,8,16) for rep in range(5))
    controls=pd.read_csv(ROOT/"inputs/control_reference.csv")
    jobs.extend((r.group,r.case,0,0,0) for r in controls.drop_duplicates("case").itertuples())
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=[r for group in pool.map(run,jobs,chunksize=1) for r in group]
    pd.DataFrame(rows).to_csv(ROOT/"results/paired_scores.csv",index=False)
