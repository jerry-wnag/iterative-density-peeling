"""Create the same paired HIPC CD4/CD8 and CD4-subtype inputs from pinned, public CSV pairs."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SEED = 20261202
FINE = ['CD8 Effector', 'CD8 Naive', 'CD8 Central Memory', 'CD8 Effector Memory',
        'CD8 Activated', 'CD4 Effector', 'CD4 Naive', 'CD4 Central Memory',
        'CD4 Effector Memory','CD4 Activated']

def prepare(reference_dir=None):
    acquisitions = []
    cases = []
    inputs = ROOT/'cases'
    inputs.mkdir(exist_ok=True)
    notebook = json.loads((ROOT/'raw/Scripts/CytOpt_More_Results.ipynb').read_text())
    source = '\n'.join(''.join(c['source']) for c in notebook['cells'])
    assignments = dict((f,(c, int(d), r)) for c,d,r,f in re.findall(r"(Stanford|Yale)([123])([ABC])_values\s*=\s*pd\.read_csv\('\.\./Data/([^']+)_values\.csv'",source))
    assert len(assignments)==18
    hashes = json.loads((ROOT/'raw_sha256.json').read_text())
    for path in sorted((ROOT/'raw/Data').glob('*/*_values.csv')):
        key=path.name.replace('_values.csv','')
        labpath=path.with_name(key+'_clust.csv')
        for p in (path, labpath):
            assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[str(p.relative_to(ROOT))]
        arr=pd.read_csv(path,index_col=0)
        lab=pd.read_csv(labpath,index_col=0)
        assert arr.index.equals(lab.index) and lab.index.is_unique
        assert lab.columns.tolist()==['x']
        fine=lab.x.to_numpy()
        assert np.array_equal(np.unique(fine),np.arange(1,11))
        center,donor,rep=assignments[key]
        assert center==path.parent.name
        donor_id={1:1228,2:1349,3:1369}[donor]
        is_prior=(center=='Stanford' and donor in (1,3) and rep=='A')
        rec=dict(acquisition=key,center=center,source_donor_number=donor,donor_id=donor_id,replicate=rep,
                 previously_used_acquisition=is_prior,new_donor=donor==2,n_acquisition=len(fine))
        if reference_dir is not None and is_prior:
            with np.load(reference_dir/('hipc_'+str(donor_id)+'_cd4_cd8.npz')) as o:
                delta=np.max(np.abs(arr[o['features_all7']].to_numpy()-o['X_all7']))
                assert delta < 1e-9
                assert np.array_equal(np.asarray(FINE)[fine-1],o['fine_label_names'][o['y_fine']])
                rec['max_abs_source_diff']=float(delta)
        acquisitions.append(rec)
        for task in ['binary','four_subtypes']:
            if task=='binary':
                eligible=np.arange(len(arr)); channels=['CD4','CD8']; y=(fine < 6).astype(int)
            else:
                eligible=np.flatnonzero((fine>=6)&(fine<=9));channels=['CCR7','CD45RA'];y=fine[eligible]-6
            X=np.maximum(0,arr.iloc[eligible][channels].to_numpy(dtype=float))
            assert np.isfinite(X).all()
            mx=X.max(axis=0)
            assert np.all(mx>0) and len(X)>=2048
            X/=mx
            take=np.random.default_rng(SEED).choice(len(X),2048,replace=False)
            case=key+'__'+task
            actual,nlab=np.unique(y[take],return_counts=True)
            assert len(actual)==(2 if task=='binary' else 4)
            np.savez_compressed(inputs/(case+'.npz'),X=X[take],y=y[take],source_index=eligible[take],seed=SEED)
            cases.append(dict(case=case,task=task,**rec,n_retained=len(eligible),n=2048,
                              class_sizes='|'.join(map(str,nlab)),scale1=mx[0],scale2=mx[1]))
    assert len(cases)==36
    pd.DataFrame(acquisitions).to_csv(ROOT/'acquisitions.csv',index=False)
    pd.DataFrame(cases).to_csv(ROOT/'manifest.csv',index=False)
    print('Verified',len(acquisitions),'acquisitions;',len(cases),'paired fixed inputs.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--historical-reference-dir',type=Path,default=None)
    prepare(parser.parse_args().historical_reference_dir)
