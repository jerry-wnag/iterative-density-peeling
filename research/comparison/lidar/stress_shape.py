"""Extend the same six fixed HDBSCAN settings to the existing rings and deformed shells."""
from run import ROOT, PARAMS, HDBSCAN, measure
from io import BytesIO
from concurrent.futures import ProcessPoolExecutor
from zipfile import ZipFile
from pathlib import Path
import numpy as np
import pandas as pd

def work(zp):
    zpath,member=zp
    with ZipFile(zpath) as z, np.load(BytesIO(z.read(member))) as d:
        X,y=d['X'],d['truth' if 'truth' in d else 'y']
    vc,ct=np.unique(y,return_counts=True)
    cases=[]
    for m,s,a in PARAMS:
        p=HDBSCAN(min_cluster_size=m,min_samples=s,allow_single_cluster=a,copy=True,n_jobs=1).fit_predict(X)
        cases.append(dict(case=Path(member).stem,group=zpath.stem,config=f'H_m{m}_s{s}_a{int(a)}',**measure(y,p,vc[ct.argmin()])))
    return cases

if __name__=='__main__':
    jobs=[]
    for n in ['rings','deformed_shells']:
        path=ROOT/'inputs'/(n+'.zip')
        with ZipFile(path) as z: jobs.extend((path,member) for member in z.namelist() if member.endswith('.npz'))
    with ProcessPoolExecutor(max_workers=4) as pool:
        df=pd.DataFrame([r for rows in pool.map(work,jobs) for r in rows])
    assert len(df)==(90+64)*len(PARAMS)
    df.to_csv(ROOT/'results/synthetic_hdb.csv',index=False)
    print(df.assign(full=df.rare_iou==1).groupby(['group','config']).agg(mean=('rare_iou','mean'),full=('full','sum')).round(3))
