"""Frozen ADP default, with raw and duplicate-treated fits, on all 36 transfer tasks."""
import argparse
import csv
from hashlib import sha256
import os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import warnings

for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','LOKY_MAX_CPU_COUNT']: os.environ[k]='1'
import numpy as np
import pandas as pd
from dadapy.clustering import Clustering
from verify import independent

def compare(job):
    d,case=job
    path=d/(case+'.npz')
    h=sha256(path.read_bytes()).hexdigest()
    with np.load(path) as source:
        x=source['X']
        unique,inverse=np.unique(x,axis=0,return_inverse=True)
        dupes=len(x)-len(unique); res=[]; pred={}
        for variant in (['raw','dedup'] if dupes else ['raw']):
            row=dict(case=case,variant=variant,duplicates=dupes,fit_status='ok',input_sha256=h,n=len(x),ari='',rare_iou='',exact='',rare_full='',clusters='',coverage='',label_sha256='')
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    model=Clustering(coordinates=x,n_jobs=1,rng_seed=42)
                    if variant=='dedup':
                        model.remove_identical_points()
                        assert np.array_equal(model.X,unique)
                    labels=np.array(model.compute_clustering_ADP(Z=1.65,halo=False,v2=False),dtype='<i8')
                    if variant=='dedup': labels=labels[inverse.ravel()]
                assert labels.shape==(len(x),)
                row.update(independent(source['y'],labels),clusters=len(np.unique(labels[labels>=0])),coverage=float((labels>=0).mean()),label_sha256=sha256(labels.tobytes()).hexdigest())
                row['rare_full']=int(row['rare_iou']==1)
                pred[f'{case}_{variant}']=labels
            except Exception as e:
                row['fit_status']=f'{type(e).__name__}: {e}'
            res.append(row)
            if not dupes:
                res.append(dict(row,variant='dedup'))
                if row['fit_status']=='ok': pred[f'{case}_dedup']=labels
    return res,pred

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--external',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    manifest=pd.read_csv(args.external/'manifest.csv');assert manifest.case.nunique()==36
    rows=[];preds={};args.out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(3) as pool:
        for case_rows,case_preds in pool.map(compare,[(args.external/'cases',case) for case in manifest.case]):
            rows.extend(case_rows);preds.update(case_preds)
    df=pd.DataFrame(rows)
    df.to_csv(args.out/'per_case.csv',index=False)
    np.savez_compressed(args.out/'labels.npz',**preds)
    df=df.merge(manifest,on='case')
    outputs=[]
    for title,sub in [('all',df),('new_acquisitions',df[~df.previously_used_acquisition]),('new_donor',df[df.new_donor])]:
        for (task,variant),g in sub.groupby(['task','variant']):
            gm=g[g.fit_status=='ok'].copy()
            outputs.append(dict(panel=title,task=task,variant=variant,attempts=len(g),completed=len(gm),mean_ari=gm['ari'].mean(),mean_rare_iou=gm['rare_iou'].mean(),exact=gm['exact'].sum() if len(gm) else None,rare_full=gm['rare_full'].sum() if len(gm) else None))
    pd.DataFrame(outputs).to_csv(args.out/'summary.csv',index=False)
if __name__=='__main__': main()
