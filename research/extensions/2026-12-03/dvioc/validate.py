import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys,numpy as np,pandas as pd,itertools
from sklearn.metrics import adjusted_rand_score
from dvioc import Prepared
ROOT=Path(__file__).parent
sys.path.insert(0,str(ROOT.parent/'source/lidar/code'))
from idp import fit
P={'jain':(.8,.02,1.),'flame':(1.,.08,1.),'3-spiral':(.5,.05,1.),'wine':(1.5,.6,.8951)}
rows=[];ir=[];preds={}
for name,(g,l,ref) in P.items():
    f=np.load(ROOT/'bench'/f'{name}.npz');X,y=f['X'],f['y'];a=Prepared(X,kmax=30)
    for d,m,i,k,ds in itertools.product(('gauss','count'),('component','greedy'),('nearest','grow','grow_allrp'),(3,5,10,20,30),('adjusted','raw')):
        p,diag=a.fit(g,l,k,d,m,i,ds);ari=adjusted_rand_score(y,p)
        rows.append(dict(name=name,density=d,merge=m,init=i,k=k,delta_source=ds,gamma=g,lam=l,ari=ari,published_ari=ref,clusters=len(np.unique(p[p>=0])),coverage=(p>=0).mean(),**diag))
        preds['__'.join(map(str,(name,d,m,i,k,ds)))]=p
    for s in ('raw','minmax'):
        for mode in ('archive','specialist'):
            z=X if s=='raw' else a.X
            lab=fit(z,seed=0,policy=mode).labels
            ir.append(dict(name=name,scaling=s,mode=mode,ari=adjusted_rand_score(y,lab),clusters=len(np.unique(lab))))
            preds[f'{name}__IDP__{s}__{mode}']=lab
    print('validated',name,flush=True)
df=pd.DataFrame(rows);df.to_csv(ROOT/'bench_validation.csv',index=False);pd.DataFrame(ir).to_csv(ROOT/'bench_idp.csv',index=False);np.savez_compressed(ROOT/'bench_predictions.npz',**preds)
group=df.groupby(['density','merge','init','k','delta_source']).agg(mean_ari=('ari','mean'),min_ari=('ari','min'),mean_coverage=('coverage','mean')).sort_values('mean_ari',ascending=False); print(group.head(15).to_string());print(df.loc[df.groupby('name').ari.idxmax()].to_string(index=False));print(pd.DataFrame(ir).to_string(index=False));group.to_csv(ROOT/'bench_variants_summary.csv')
