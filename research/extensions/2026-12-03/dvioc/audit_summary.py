import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys,zipfile,io,json,hashlib,math
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
import run
ROOT=Path(__file__).parent;OUT=ROOT/'results'
panels=['rings_shell','single_missing','lidar','flow_hist','flow_ext']
frames=[pd.read_csv(OUT/p/'scores.csv') for p in panels if p!='single_missing']+[pd.read_csv(OUT/'single_complete_scores.csv')];s=pd.concat(frames,ignore_index=True)
assert s.case.nunique()==615 and len(s)==40079 and not s.duplicated(['case','method','config','scale']).any()
# All input hashes compare against earlier CTCEHC independent job manifest.
old=pd.read_csv(ROOT.parent/'prior/ctcehc/results/scores.csv').drop_duplicates('case').set_index('case').input_sha256
new=s.drop_duplicates('case').set_index('case').input_sha256
assert new.sort_index().equals(old.sort_index())

def independent(y,p):
    ys,ns=np.unique(y,return_counts=True);ps,ms=np.unique(p,return_counts=True)
    C=np.zeros((len(ys),len(ps)),np.int64)
    np.add.at(C,(np.searchsorted(ys,y),np.searchsorted(ps,p)),1)
    pair=lambda v:float(np.sum(v*(v-1)//2));a,b,ab=pair(ns),pair(ms),pair(C);T=len(y)*(len(y)-1)/2
    exp=a*b/T if T else 0.;den=(a+b)/2-exp;ari=(ab-exp)/den if den else 1.
    valid=ps>=0;mat=C[:,valid]/(ns[:,None]+ms[valid][None,:]-C[:,valid]);i,j=linear_sum_assignment(-mat);m=np.zeros(len(ys));m[i]=mat[i,j]
    return {'ari':ari,'rare_iou':m[ns==ns.min()].mean(),'macro_iou':m.mean(),'rare_full':int(np.all(m[ns==ns.min()]==1)),'exact':int(len(ps)==len(ys) and np.all(valid) and np.all(m==1)),'clusters':int(valid.sum()),'coverage':float(np.sum(ms[valid])/len(p))}

jobmap={x[3]:x for x in run.jobs()};cases={};
for case,(p,m,g,_) in jobmap.items():
    raw=zipfile.ZipFile(p).read(m) if m else p.read_bytes();assert hashlib.sha256(raw).hexdigest()==new[case]
    f=np.load(io.BytesIO(raw));cases[case]=f['truth' if 'truth' in f.files else 'y']
# audit all available prediction rows; not silently assert all retained.
index=s.set_index(['case','method','config','scale']);checked=0;maxerr=0;covered_cases=set()
for panel in panels:
    with np.load(OUT/panel/'predictions.npz',allow_pickle=False) as labels:
        for key in labels.files:
            case,method,config,scale=key.rsplit('__',3);p=labels[key].astype(np.int64);y=cases[case];r=index.loc[(case,method,config,scale)];assert hashlib.sha256(p.astype('<i8').tobytes()).hexdigest()==r.label_sha256
            for k,v in independent(y,p).items():
                err=abs(v-r[k]);maxerr=max(maxerr,err);assert err<1e-10,(key,k,v,r[k])
            checked+=1;covered_cases.add(case)
# Check original incomplete group's scoring via hash-selected full-case replays.
missing=set(s.case)-covered_cases;selected=sorted(missing,key=lambda x:hashlib.sha256(x.encode()).hexdigest())[:8]
(OUT/'single_replay_cases.txt').write_text('\n'.join(selected)+'\n')
replayed=0;preds={}
for case in selected:
    rows,labels=run.one(jobmap[case]);preds.update(labels)
    for r in rows:
        oldr=index.loc[(case,r['method'],r['config'],r['scale'])];assert r['label_sha256']==oldr.label_sha256
        for k in ['ari','rare_iou','macro_iou','exact','rare_full','coverage','clusters']:assert abs(r[k]-oldr[k])<1e-12
        replayed+=1
np.savez_compressed(OUT/'single_replay_predictions.npz',**preds)
audit={'cases':len(cases),'score_rows':len(s),'previous_ctcehc_input_hash_matches':len(new),'saved_prediction_rows_audited':checked,'saved_prediction_cases':len(covered_cases),'missing_full_label_cases_from_timeout':len(missing),'deterministic_replayed_cases':len(selected),'replayed_prediction_rows':replayed,'max_metric_difference':maxerr,'IDP_core_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT.parent/'source/lidar/code/idp').glob('*.py'))}}
(OUT/'audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
# Summary for fixed, history-selected, grouped optimistics, and all per-input upper bounds.
s['panel']=s.group.replace({'regular':'rings90','iid':'rings90'});external=s[s.group.str.startswith('external')&~s.case.str.startswith(('W2_1__','W2_7__'))].copy();external['panel']=external.group+'_novel16';s2=pd.concat([s,external],ignore_index=True)
a=s2.groupby(['panel','method','config','scale']).agg(n=('case','size'),rare_iou=('rare_iou','mean'),rare_full=('rare_full','sum'),ari=('ari','mean'),exact=('exact','sum'),coverage=('coverage','mean'),clusters=('clusters','mean')).reset_index();a.to_csv(OUT/'summary.csv',index=False)
b=a[(a.method=='DVIOC_reconstruction')&(a.scale=='minmax')].sort_values(['rare_iou','coverage','config'],ascending=[False,False,True]).groupby('panel').head(1);b.to_csv(OUT/'best_panel_rare_diagnostic.csv',index=False)
q=s2[(s2.method=='DVIOC_reconstruction')&(s2.scale=='minmax')];o=q.groupby(['panel','case']).agg(oracle_rare=('rare_iou','max'),oracle_ari=('ari','max'),oracle_full=('rare_full','max'),oracle_exact=('exact','max')).groupby('panel').agg(n=('oracle_rare','size'),rare_iou=('oracle_rare','mean'),ari=('oracle_ari','mean'),rare_full=('oracle_full','sum'),exact=('oracle_exact','sum'));o.to_csv(OUT/'oracle_diagnostic.csv')
# pairwise wins/loss/ties for fixed and selected settings on exact same min-max input
idp=s2[(s2.method=='IDP')&s2.config.eq('specialist')&s2.scale.eq('minmax')][['panel','case','rare_iou','ari']].rename(columns={'rare_iou':'idp_iou','ari':'idp_ari'});j=q.merge(idp,on=['panel','case']);rows=[]
for (panel,config),f in j.groupby(['panel','config']):
    d=f.idp_iou-f.rare_iou;r=f.idp_ari-f.ari;rows.append(dict(panel=panel,config=config,n=len(d),iou_wins=int((d>1e-12).sum()),iou_ties=int((abs(d)<=1e-12).sum()),iou_losses=int((d< -1e-12).sum()),ari_wins=int((r>1e-12).sum()),ari_ties=int((abs(r)<=1e-12).sum()),ari_losses=int((r< -1e-12).sum())))
pd.DataFrame(rows).to_csv(OUT/'idp_specialist_pairwise.csv',index=False)
print('best panel diagnostic');print(b.to_string(index=False));print('oracle');print(o.to_string())
