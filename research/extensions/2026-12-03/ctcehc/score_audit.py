"""Rescore the stored CTCEHC and Hou labels on identical input bytes."""
import io,hashlib,zipfile,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from compare import jobs,ROOT

def independent(y,p,positive_only=False):
    yc,cnt=np.unique(y,return_counts=True); pc=np.unique(p);valid=pc[pc>0] if positive_only else pc
    iou=np.empty((len(yc),len(valid)))
    for i,a in enumerate(yc):
        for j,b in enumerate(valid):
            aa=y==a;bb=p==b;iou[i,j]=np.sum(aa&bb)/np.sum(aa|bb)
    ii,jj=linear_sum_assignment(iou,maximize=True);z=np.zeros(len(yc));z[ii]=iou[ii,jj]
    return dict(rare_iou=z[cnt==min(cnt)].mean(),ari=adjusted_rand_score(y,p),macro_iou=z.mean(),rare_full=int(np.all(z[cnt==min(cnt)]==1)),exact=int(np.all(z==1) and len(valid)==len(yc) and (not positive_only or len(valid)==len(pc))))

def main():
    d=Path(__file__).parent/'results'; ct=pd.read_csv(d/'scores.csv').set_index(['case','mode']);cl=np.load(d/'predictions.npz'); sources={g:('direct_main' if g in ('regular','iid','single','cd4cd8') else {'shell':'direct_shell','lidar12':'direct_transfers','lidar8':'direct_new_scans','external_binary':'direct_external_flow','external_four_subtypes':'direct_external_flow'}[g]) for g in ('regular','iid','single','cd4cd8','shell','lidar12','lidar8','external_binary','external_four_subtypes')};hou={s:(pd.read_csv(ROOT/'hou'/s/'direct_scores.csv').set_index('case'),np.load(ROOT/'hou'/s/'direct_labels.npz')) for s in set(sources.values())};cnt={'ctcehc':0,'hou':0};err=[];out=[]
    for p,m,g,case in jobs():
        raw=zipfile.ZipFile(p).read(m) if m else p.read_bytes();f=np.load(io.BytesIO(raw));y=f['truth' if 'truth' in f.files else 'y'];h=hashlib.sha256(raw).hexdigest()
        for name,row,lab,positive in [('CTCEHC_'+mode,ct.loc[case,mode],cl[case+'__'+mode],False) for mode in ('known_K','fixed_K1')]+[('Hou',hou[sources[g]][0].loc[case],hou[sources[g]][1][case],True)]:
            met=independent(y,lab,positive); key='hou' if positive else 'ctcehc';cnt[key]+=1
            if h!=row.input_sha256 or hashlib.sha256(lab.astype('<i8').tobytes()).hexdigest()!=row.pred_sha256:err.append([case,name,'hash'])
            for k,v in met.items():
                if not np.isclose(v,row[k],atol=1e-12,rtol=0):err.append([case,name,k,float(v),float(row[k])])
            out.append(dict(case=case,group=g,method=name,**met))
    pd.DataFrame(out).to_csv(d/'independent_rescores.csv',index=False)
    manifest=pd.read_csv(ROOT/'flow/external/manifest.csv')[['case','previously_used_acquisition']];res=pd.DataFrame(out).merge(manifest,on='case',how='left');res['group']=res.group.replace({'regular':'rings90','iid':'rings90'});nov=res[res.previously_used_acquisition==False].copy();nov['group']=nov.group+'_novel16';res=pd.concat([res,nov],ignore_index=True);res.groupby(['group','method']).agg(n=('case','size'),rare_iou=('rare_iou','mean'),ari=('ari','mean'),rare_full=('rare_full','sum'),exact=('exact','sum')).reset_index().to_csv(d/'summary.csv',index=False)
    (d/'score_audit.json').write_text(json.dumps(dict(counts=cnt,mismatches=err),indent=2)); print(cnt,'mismatches',len(err),err[:8])
if __name__=='__main__':main()
