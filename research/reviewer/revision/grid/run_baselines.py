"""Post-hoc HDBSCAN sensitivity analysis on archived, unchanged inputs."""
import argparse
import csv
import hashlib
import io
import json
import os
import platform
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from zipfile import ZipFile
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
import sklearn
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import HDBSCAN

def score(truth, labels):
    _, a = np.unique(truth, return_inverse=True)
    prediction_ids,b = np.unique(labels, return_inverse=True)
    counts = np.bincount(a*len(prediction_ids)+b,minlength=(1+a.max())*len(prediction_ids)).reshape(-1,len(prediction_ids))
    true_size=counts.sum(axis=1)
    predicted_size=counts.sum(axis=0)
    valid=prediction_ids>=0
    overlaps=counts[:,valid]
    weights=overlaps/(true_size[:,None]+predicted_size[valid]-overlaps)
    matched=np.zeros(len(true_size))
    if weights.shape[1]:
        r,c=linear_sum_assignment(weights,maximize=True)
        matched[r]=weights[r,c]
    def pairs(x): return int((x*(x-1)//2).sum())
    n=len(truth); tot=n*(n-1)//2
    sa=pairs(true_size);sb=pairs(predicted_size)
    den=tot*(sa+sb)-2*sa*sb
    ari=2*(tot*pairs(counts)-sa*sb)/den if den else 1.
    riou=matched[true_size==true_size.min()].mean()
    return dict(rare_iou=float(riou),rare_full=int(riou==1),ari=ari,coverage=float(predicted_size[valid].sum()/n),
        clusters=int(valid.sum()),rejected=int(np.sum(labels<0)),exact=int(valid.all() and len(true_size)==len(predicted_size)==np.count_nonzero(counts)))

def load(zpath, member):
    with ZipFile(zpath) as z:
        raw=z.read(member)
    with np.load(io.BytesIO(raw)) as data: return data['X'],data['truth' if 'truth' in data else 'y']

def run(job):
    zpath,member,case,group,historical=job
    X,y=load(zpath,member)
    models=[('leaf',a,b,c) for a,b,c in product((4,8,16),(3,4,5,8),(False,True))]
    if group=='single':
        models += [('eom',a,b,c) for a,b,c in product((4,8,16,32),(3,4,5,8,16,32),(False,True))]
    results=[]
    for method,size,samples,allow in models:
        cfg=f'H_m{size}_s{samples}_a{int(allow)}' if method=='eom' else f'L_m{size}_s{samples}_a{int(allow)}'
        row=dict(case=case,group=group,n=len(y),config=cfg,fit_status='ok',label_hash='')
        if samples>len(X):
            row['fit_status']='inapplicable_min_samples'
        else:
            pred=HDBSCAN(min_cluster_size=size,min_samples=samples,metric='euclidean',cluster_selection_method=method,
                         allow_single_cluster=allow,copy=True,n_jobs=1).fit_predict(X)
            row['label_hash']=hashlib.sha256(pred.astype('<i8',copy=False).tobytes()).hexdigest()
            row.update(score(y,pred))
        results.append(row)
    return results

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fixtures',type=Path,required=True);p.add_argument('--sydney',type=Path,required=True);p.add_argument('--shell',type=Path,required=True)
    p.add_argument('--grid',type=Path,required=True,help='grid_per_case.csv in the previous reviewer supplement')
    p.add_argument('--workers',type=int,default=4);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    with args.grid.open() as f: hist=[r for r in csv.DictReader(f) if r['config']=='archive']
    jobs=[(args.fixtures,'cases/'+r['case']+'.npz',r['case'],r['group'],True) for r in hist]
    for zpath,group in [(args.sydney,'sydney_heldout'),(args.shell,'shell')]:
        with ZipFile(zpath) as z: jobs+=[(zpath,m,Path(m).stem,group,False) for m in z.namelist() if m.endswith('.npz')]
    assert len(jobs)==571 and len(hist)==495
    fields=['case','group','n','config','fit_status','label_hash','rare_iou','rare_full','ari','coverage','clusters','rejected','exact']
    with ProcessPoolExecutor(max_workers=args.workers) as pool,(args.out/'extra_per_case.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for i,rows in enumerate(pool.map(run,jobs,chunksize=1),1):
            w.writerows(rows)
            if i%50==0: print(i,flush=True);f.flush()
    meta={'points_inputs':len(jobs),'python':platform.python_version(),'sklearn':sklearn.__version__,'numpy':np.__version__,'source_hashes':{
        x:hashlib.sha256(path.read_bytes()).hexdigest() for x,path in [('fixtures',args.fixtures),('sydney',args.sydney),('shell',args.shell),('grid',args.grid)]}}
    (args.out/'benchmark_metadata.json').write_text(json.dumps(meta,indent=2))
if __name__=='__main__': main()
