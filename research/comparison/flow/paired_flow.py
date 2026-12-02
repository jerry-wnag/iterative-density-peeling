"""Compare frozen IDP releases and fixed HDBSCAN anchors on the 20 identical early HIPC inputs."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from sklearn.cluster import HDBSCAN

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--core', type=Path, required=True, help='unpacked IDP 0.3.0 source folder')
    parser.add_argument('--real', type=Path, required=True, help='unpacked real_idp folder')
    parser.add_argument('--output', type=Path, required=True)
    args=parser.parse_args()
    sys.path[:0]=[str(args.core.resolve()),str(args.real.resolve()),str((args.real/'frozen_source/idp_spr').resolve())]
    from idp import fit
    from evaluate import metrics
    import spr
    args.output.mkdir(exist_ok=True,parents=True)
    manifest=json.loads((args.real/'input_manifest.json').read_text())['cases']
    rows=[]
    labels={}
    with ZipFile(args.core/'validation/fixtures.zip') as fixtures:
        for case in sorted(manifest,key=lambda c:c['case']):
            case_id=case['case']
            if not case_id.startswith('hipc_'):continue
            path=args.real/case['path']
            raw=path.read_bytes()
            assert hashlib.sha256(raw).hexdigest()==case['input_sha256']
            with np.load(io.BytesIO(raw)) as a:
                x,y=a['X'],a['y']
            seed=case['seed']+555000
            with np.load(io.BytesIO(fixtures.read('cases/real_old__'+case_id+'.npz'))) as f:
                assert np.array_equal(x,f['X']) and np.array_equal(y,f['truth'])
                release_references={'archive':f['archive'],'specialist':f['hold']}
            with np.load(args.real/'results/predictions'/(case_id+'.npz')) as f:
                old_idp,old_hdb=f['IDP_SPR_Major'],f['HDBSCAN']
            old,log=spr.fit(x,seed,mode='leaf_major')
            assert np.array_equal(old,old_idp)
            predictions={'SPR_Major':old,'historic_hdbscan':old_hdb}
            for policy,reference in release_references.items():
                labels_now=fit(x,policy=policy,seed=seed).labels
                assert np.array_equal(labels_now,reference)
                predictions[policy]=labels_now
            for name,samples,single in [('A',4,False),('B',5,True)]:
                method=HDBSCAN(min_cluster_size=4,min_samples=samples,allow_single_cluster=single,cluster_selection_method='eom',n_jobs=1)
                predictions['HDBSCAN_'+name]=method.fit_predict(x)
            for method,pred in predictions.items():
                scalar={k:v for k,v in metrics(y,pred).items() if k!='class_metrics'}
                rows.append({'case':case_id,'donor':case_id.split('_')[1],'task':'binary' if 'cd8' in case_id else 'four_subtypes','method':method,'seed':seed,**scalar})
                labels[case_id+'__'+method]=pred
    frame=pd.DataFrame(rows)
    frame.to_csv(args.output/'cases.csv',index=False)
    np.savez_compressed(args.output/'predictions.npz',**labels)
    fields=['ari','rare_iou','macro_iou','coverage','clusters','exact']
    for group in [['task','method'],['task','donor','method']]:
        means=frame.groupby(group)[fields].mean().reset_index()
        rare=frame.assign(rare_exact=(frame.rare_iou==1).astype(int)).groupby(group).rare_exact.sum().reset_index()
        means.merge(rare,on=group).to_csv(args.output/('by_'+'_'.join(group)+'.csv'),index=False)
    print(frame.groupby(['task','method'])[fields].mean().round(6))

if __name__=='__main__':
    main()
