"""Independently check every submitted prediction, write grouped tables, and compare default outputs."""
import argparse
import hashlib
import io
import json
import platform
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics.cluster import contingency_matrix

def independent(truth,pred):
    overlap = contingency_matrix(truth, pred)
    valid = np.unique(pred) >= 0
    true_sizes = overlap.sum(axis=1)
    pred_sizes = overlap.sum(axis=0)
    intersection = overlap[:,valid]
    iou=intersection/(true_sizes[:,None]+pred_sizes[valid]-intersection)
    r,c=linear_sum_assignment(-iou)
    matched=np.zeros(len(true_sizes)); matched[r]=iou[r,c]
    ari=adjusted_rand_score(truth,pred)
    exact=valid.all() and len(r)==len(true_sizes)==len(pred_sizes) and (matched==1).all()
    return dict(ari=float(ari), rare_iou=float(matched[true_sizes==true_sizes.min()].mean()),exact=int(exact))

def main():
    p=argparse.ArgumentParser()
    for name in ['fixtures','external','shell','prior','out']:
        p.add_argument('--'+name,type=Path,required=True)
    args=p.parse_args()
    portions=[args.out/'results',args.out/'synthetic']
    prior=pd.read_csv(args.prior).set_index('case')
    scores=[]
    checked=0; same=0
    archive_sums={n:hashlib.sha256(getattr(args,n).read_bytes()).hexdigest() for n in ('fixtures','external','shell')}
    with ZipFile(args.fixtures) as hist,ZipFile(args.external) as ext,ZipFile(args.shell) as shell:
        sources={}
        for archive in [hist,ext,shell]:
            for m in archive.namelist():
                if m.endswith('.npz'):
                    sources[Path(m).stem]=(archive,m)
        for d in portions:
            df=pd.read_csv(d/'per_case.csv')
            with np.load(d/'labels.npz') as preds:
                for case, frame in df.groupby('case'):
                    archive,m=sources[case]; raw=archive.read(m)
                    assert set(frame.input_sha256)=={hashlib.sha256(raw).hexdigest()}
                    with np.load(io.BytesIO(raw)) as data:
                        truth=data['truth' if 'truth' in data else 'y']
                    for row in frame.itertuples(index=False):
                        key=f'{case}_{row.variant}_{row.z}'
                        if not row.success:
                            assert key not in preds
                            continue
                        pred=preds[key]
                        assert len(pred)==len(truth)==row.n and row.label_sha256==hashlib.sha256(pred.astype('<i8').tobytes()).hexdigest()
                        ind=independent(truth,pred)
                        assert np.isclose(ind['ari'],row.ari,rtol=0,atol=1e-12) and np.isclose(ind['rare_iou'],row.rare_iou,rtol=0,atol=1e-12) and ind['exact']==row.exact
                        assert row.rare_full==int(ind['rare_iou']==1.0)
                        if row.z==1.65 and row.variant=='dedup' and case in prior.index:
                            assert prior.at[case,'label_sha256']==row.label_sha256
                            same+=1
                        checked+=1
            scores.append(df)
    df=pd.concat(scores,ignore_index=True)
    summary=df.groupby(['cohort','variant','z']).agg(n=('case','size'),completed=('success','sum'),mean_ari=('ari','mean'),mean_rare_iou=('rare_iou','mean'),exact=('exact',lambda x:x.sum(min_count=1)),rare_full=('rare_full',lambda x:x.sum(min_count=1)),mean_clusters=('clusters','mean')).reset_index()
    summary.to_csv(args.out/'summary.csv',index=False)
    assert len(df['case'].unique())==584 and same==571 and checked==2920
    metadata=dict(input_sha256=archive_sums,python=platform.python_version(),numpy=np.__version__,sklearn=sklearn.__version__,scipy=scipy.__version__,dadapy_commit='947c05da90dfcffa8e642bf9ce4a238286ef2edc',successful_sensitivity_predictions_checked=checked, default_label_digests_matched_to_manuscript=same,additional_raw_default_fits_on_duplicate_inputs_failed=int((df.success==0).sum()),cases_by_cohort=df[df.z.eq(1.65)&df.variant.eq('dedup')].groupby('cohort').size().to_dict())
    (args.out/'verification.json').write_text(json.dumps(metadata,indent=2)+'\n')
if __name__=='__main__':
    main()
