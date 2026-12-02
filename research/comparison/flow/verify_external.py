"""Rescore every external prediction and check its archived primary and secondary metrics."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'real_idp'))
from evaluate import metrics
base=ROOT/'external'
for sub in ['scored','adp']:
    table=base/sub/('cases.csv' if sub=='scored' else 'per_case.csv')
    d=pd.read_csv(table)
    p=np.load(base/sub/('predictions.npz' if sub=='scored' else 'labels.npz'))
    done=0
    for row in d.itertuples():
        if sub=='adp' and row.fit_status!='ok':continue
        x=np.load(base/'cases'/(row.case+'.npz'))
        key=row.case+('__'+row.method if sub=='scored' else '_'+row.variant)
        m=metrics(x['y'],p[key])
        for k in ['ari','rare_iou','coverage','exact']:
            assert np.isclose(m[k],getattr(row,k),atol=1e-10,rtol=0),(sub,key,k)
        done+=1
    print(sub,done,'verified predictions')
