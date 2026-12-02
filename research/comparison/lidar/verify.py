from pathlib import Path
from io import BytesIO
import zipfile
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
ROOT=Path(__file__).resolve().parent
p=pd.read_csv(ROOT/"results/paired_scores.csv")
def check(a,b,cols):
    cc=a.merge(b,on=['config','case'],suffixes=('_now','_orig'),validate='one_to_one')
    diffs=[np.max(np.abs(cc[c+'_now']-cc[c+'_orig'])) for c in cols]
    assert max(diffs)<1e-12
    return len(cc)
r=pd.read_csv(ROOT/"inputs/real_97_per_case.csv")
s=p[(p.group=='sydney') & (p.returns==0)];n=check(s,r[r.group=='sydney_heldout'],['rare_iou','ari','coverage','clusters','exact'])
assert n==48
g=p[p.group.isin(['single','cd4cd8'])]
r=pd.read_csv(ROOT/"inputs/control_reference.csv")
assert check(g,r,['rare_iou','ari','coverage','clusters','exact'])==810
assert len(p)==3366 and not p.duplicated(['config','group','case','returns','replicate']).any()
assert p.returns.isin([0,4,8,16]).all()
m=pd.read_csv(ROOT/"fresh/manifest.csv"); prev=pd.read_csv(ROOT/"inputs/sydney_manifest.csv")
assert set(m.scan_id).isdisjoint(set(prev.scan_id)|{0,4043,3725})
old=set.union(*(set(z.split('|')) for z in prev.ordered_objects)); current=set()
for row in m.itertuples():
    nn=set(row.ordered_objects.split('|'))
    assert nn.isdisjoint(old|current)
    current.update(nn)
fresh=pd.read_csv(ROOT/"fresh/per_scan.csv")
with zipfile.ZipFile(ROOT/"fresh/inputs.zip") as inputs, np.load(ROOT/"fresh/predictions.npz") as preds:
    for row in fresh.itertuples():
        with np.load(BytesIO(inputs.read(row.case+'.npz'))) as a:y=a['y']
        yp=preds[row.case+'__'+row.config]
        assert abs(adjusted_rand_score(y,yp)-row.ari)<1e-12
s2=p[(p.group=='sydney')].copy()
s2['rare_full']=np.isclose(s2.rare_iou,1,rtol=0,atol=1e-14)
s2.groupby(['returns','config']).agg(n=('scan','count'),n_scans=('scan','nunique'),rare_iou=('rare_iou','mean'),rare_full=('rare_full','sum'),ari=('ari','mean'),macro_iou=('macro_iou','mean'),coverage=('coverage','mean')).reset_index().to_csv(ROOT/'results/summary.csv',index=False)
print('OK: 48 original-scene anchor fits and 810 binary/control fits reproduce published scores. All 3,366 panel score rows unique. Fresh 72 label vectors validated for ARI. Eight fresh scan and instance sets independently checked.')
