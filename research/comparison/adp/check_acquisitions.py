"""Validate transferred ADP labels with the frozen reviewer's scorer and report every failure."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

def main():
    ap=argparse.ArgumentParser()
    for k in ['external','out','score-dir']: ap.add_argument('--'+k,type=Path,required=True)
    args=ap.parse_args()
    sys.path.insert(0,str(args.score_dir))
    from run_baselines import score
    rows=pd.read_csv(args.out/'per_case.csv')
    checked=0;failures=Counter()
    with np.load(args.out/'labels.npz') as labels:
        for row in rows.itertuples(index=False):
            path=args.external/'cases'/(row.case+'.npz')
            assert sha256(path.read_bytes()).hexdigest()==row.input_sha256
            key=f'{row.case}_{row.variant}'
            if row.fit_status!='ok':
                assert key not in labels
                failures[row.fit_status]+=1
                continue
            preds=labels[key]
            assert len(preds)==row.n and np.isfinite(preds).all() and sha256(preds.astype('<i8').tobytes()).hexdigest()==row.label_sha256
            with np.load(path) as data: metrics=score(data['y'],preds)
            for k in ['ari','rare_iou','rare_full','coverage','clusters','exact']:
                assert np.isclose(getattr(row,k),metrics[k],rtol=0,atol=1e-12)
            checked+=1
    assert checked==54 and sum(failures.values())==18
    (args.out/'verification.json').write_text(json.dumps(dict(verified_prediction_rows=checked,raw_failures=failures),indent=2)+'\n')
if __name__=='__main__': main()
