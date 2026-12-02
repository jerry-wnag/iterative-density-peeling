"""Fit fixed release policies and HDBSCAN anchors to prepared HIPC inputs and summarize paired metrics."""
import argparse
import os
from pathlib import Path
import sys
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'

import numpy as np
import pandas as pd
from sklearn.cluster import HDBSCAN

ROOT=Path(__file__).resolve().parent

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--core',required=True,type=Path)
    parser.add_argument('--metrics-dir',required=True,type=Path)
    args=parser.parse_args()
    sys.path[:0]=[str(args.core.resolve()),str(args.metrics_dir.resolve())]
    from idp import fit
    from evaluate import metrics
    dest=ROOT/'scored'
    dest.mkdir(exist_ok=True)
    named=pd.read_csv(ROOT/'manifest.csv')
    rows=[]
    preds={}
    for case in named.itertuples():
        with np.load(ROOT/'cases'/(case.case+'.npz')) as f:
            X,y,seed=f['X'],f['y'],int(f['seed'])
        for method in ['archive','specialist','HDBSCAN_A','HDBSCAN_B']:
            if method.startswith('HDBSCAN_'):
                s,single=(4,False) if method=='HDBSCAN_A' else (5,True)
                pred=HDBSCAN(min_cluster_size=4,min_samples=s,allow_single_cluster=single,
                             cluster_selection_method='eom',copy=True,n_jobs=1).fit_predict(X)
            else:
                pred=fit(X,seed=seed,policy=method).labels
            preds[case.case+'__'+method]=pred
            score=metrics(y,pred)
            rows.append(dict(case=case.case,task=case.task,acquisition=case.acquisition,center=case.center,
                         donor=case.donor_id,new_donor=case.new_donor,old_acquisition=case.previously_used_acquisition,
                         method=method,rare_exact=abs(score['rare_iou']-1)<1e-12,**{a:b for a,b in score.items() if a!='class_metrics'}))
    df=pd.DataFrame(rows)
    assert len(df)==144
    df.to_csv(dest/'cases.csv',index=False)
    np.savez_compressed(dest/'predictions.npz',**preds)
    metrics=['ari','rare_iou','macro_iou','coverage','clusters','exact','rare_exact']
    summaries=[]
    for name,mask in [('all',np.ones(len(df),dtype=bool)),('novel_acquisitions',~df.old_acquisition),
                      ('new_donor',df.new_donor),('old_acquisitions',df.old_acquisition),
                      ('Yale',df.center=='Yale'),('Stanford_novel',(df.center=='Stanford')&~df.old_acquisition)]:
        grp=df.loc[mask].groupby(['task','method'])
        out=grp[metrics].mean()
        out['n_inputs']=grp.size()
        out['subset']=name
        summaries.append(out.reset_index())
    summary=pd.concat(summaries)
    summary.to_csv(dest/'summaries.csv',index=False)
    print(summary[summary.subset.isin(['new_donor','novel_acquisitions'])][['subset','task','method','n_inputs','rare_iou','ari','coverage']].round(5).to_string(index=False))

if __name__=='__main__': main()
