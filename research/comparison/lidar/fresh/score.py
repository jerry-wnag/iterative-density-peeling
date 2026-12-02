"""Fit frozen methods on verified remaining scans; labels enter scoring after fit."""
from pathlib import Path
import sys
from io import BytesIO
from zipfile import ZipFile
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from run import PARAMS,fit,measure,HDBSCAN
from dadapy.clustering import Clustering
import numpy as np
import pandas as pd

def run(row):
    with ZipFile(HERE/'inputs.zip') as archive:
        blob=archive.read(row['case']+'.npz')
    assert sha256(blob).hexdigest()==row['sha256']
    with np.load(BytesIO(blob)) as f:
        X=f['X']
        models={}
        for m,s,a in PARAMS:
            models[f'H_m{m}_s{s}_a{int(a)}']=HDBSCAN(min_cluster_size=m,min_samples=s,allow_single_cluster=a,copy=True,n_jobs=1).fit_predict(X)
        for policy in ('archive','specialist'):
            models[policy]=fit(X,seed=20261201,policy=policy).labels
        unique,inverse=np.unique(X,axis=0,return_inverse=True)
        obj=Clustering(coordinates=X,n_jobs=1,rng_seed=42)
        if len(unique)!=len(X):obj.remove_identical_points()
        p=obj.compute_clustering_ADP(Z=1.65,halo=False,v2=False)
        models['ADP_1.65']=p[inverse.reshape(-1)] if len(unique)!=len(X) else p
        y=f['y']
    targets,counts=np.unique(y,return_counts=True)
    return [dict(case=row['case'],scan=row['scan_id'],config=m,**measure(y,p,targets[counts.argmin()])) for m,p in models.items()],models

if __name__=='__main__':
    table=pd.read_csv(HERE/'manifest.csv')
    all_rows=[];predictions={}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for record,(rows,models) in zip(table.to_dict('records'),pool.map(run,table.to_dict('records'))):
            all_rows.extend(rows)
            predictions.update({record['case']+'__'+k:v for k,v in models.items()})
    ans=pd.DataFrame(all_rows)
    ans.to_csv(HERE/'per_scan.csv',index=False)
    np.savez_compressed(HERE/'predictions.npz',**predictions)
    agg=ans.assign(perfect=ans.rare_iou==1).groupby('config').agg(n=('scan','size'),rare_iou=('rare_iou','mean'),perfect=('perfect','sum'),ari=('ari','mean'),macro_iou=('macro_iou','mean'),coverage=('coverage','mean'))
    agg.to_csv(HERE/'summary.csv');print(agg.round(4))
