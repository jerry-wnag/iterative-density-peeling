from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from sklearn.metrics import adjusted_rand_score as ari, roc_auc_score
ROOT=Path(__file__).resolve().parent/'real_idp'; CORE=ROOT/'frozen_source/idp_spr'; OUT=ROOT.parent/'audit_results';OUT.mkdir(exist_ok=True)
sys.path[:0]=[str(CORE),str(CORE/'core')]
import recursive as rec, spr, experiment as ex, bandwidth as bw, tri, gap

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def conv(x):
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 raise TypeError(type(x))
def dump(p,x):p.write_text(json.dumps(x,default=conv,ensure_ascii=False,indent=2,allow_nan=False))
def hashcheck():
 files={}
 for x in json.loads((ROOT/'audit/source_archive_match.json').read_text())['files']:
  assert sha(ROOT/x['path'])==x['sha256'];files[x['path']]=x['sha256']
 for f,w in [('frozen_core.sha256',CORE/'core'),('frozen_experiment.sha256',CORE)]:
  for line in (CORE/f).read_text().splitlines():
   h,n=line.split();assert sha(w/n)==h
 return files

def trace_mst(X,y,edges,r):
 n=len(X);q=float(np.quantile([w for u,v,w in edges],.9));adj=[{} for _ in range(n)]
 for u,v,w in edges:adj[u][v]=w;adj[v][u]=w
 log=[];cuts=[]
 for u,v,w in sorted(edges,key=lambda e:-e[2]):
  if w<=q:break
  del adj[u][v];del adj[v][u];a,wa=ex.comp(adj,u);b,wb=ex.comp(adj,v);a=np.array(sorted(a));b=np.array(sorted(b));cap=min(len(a),len(b))>=ex.M
  q1=float(np.quantile(wa,.9)) if wa else 0.;q2=float(np.quantile(wb,.9)) if wb else 0.;ratio=w/max(q1,q2,r[u],r[v],ex.EPS);ok=bool(cap and ratio>ex.B);cut=False
  if ok:
   ul=tri.fence(np.log(np.array(wa)+ex.EPS));ur=tri.fence(np.log(np.array(wb)+ex.EPS));sc=np.log(w+ex.EPS);aa,bb=sc>ul,sc>ur
   gg=w/max(max(wa),max(wb),ex.EPS);qa=np.quantile(np.log(r[a]+ex.EPS),[.25,.5,.75]);qb=np.quantile(np.log(r[b]+ex.EPS),[.25,.5,.75]);lo,hi=(qa,qb) if qa[1]<=qb[1] else (qb,qa);cc=float(np.exp(hi[1]-lo[1]));cut=bool((aa and bb) or ((aa or bb) and (gg>ex.B or (cc>ex.B and lo[2]<hi[0]))))
  row=dict(u=int(u),v=int(v),w=w,cross=bool(y[u]!=y[v]),left_counts=np.bincount(y[a],minlength=2).tolist(),right_counts=np.bincount(y[b],minlength=2).tolist(),nleft=len(a),nright=len(b),capacity=cap,r_u=r[u],r_v=r[v],q90_left=q1,q90_right=q2,ratio=ratio,limiter='endpoint_r3' if max(r[u],r[v])>=max(q1,q2) else 'component_q90',eligible=ok,cut=cut)
  log.append(row)
  if cut:cuts.append(row)
  else:adj[u][v]=w;adj[v][u]=w
 d=ex.DSU(n)
 for u in range(n):
  for v in adj[u]:d.union(u,v)
 pp=np.empty(n,int)
 for j,p in enumerate(d.clusters()):pp[p]=j
 return q,log,cuts,pp

def trace_gap(X,y,edges):
 d=ex.DSU(len(X));n=len(X);bad=n;k=n;order=sorted(edges,key=lambda e:e[2]);i=0;legal=[];late=[]
 while i<len(order):
  w=order[i][2];j=i
  while j<len(order) and order[j][2]==w:
   u,v,_=order[j];a,b=d.root(u),d.root(v)
   if a!=b:
    bad-=int(d.sz[a]<ex.M)+int(d.sz[b]<ex.M);d.union(a,b);bad+=int(d.sz[d.root(a)]<ex.M);k-=1
   j+=1
  if k>=2 and j<len(order):
   row=dict(w=w,next=order[j][2],ratio=order[j][2]/max(w,ex.EPS),k=k,bad=bad)
   if bad==0:legal.append(row.copy())
   if k<=12:
    parts=d.clusters();p=np.empty(n,int)
    for h,v in enumerate(parts):p[v]=h
    late.append(dict(row,sizes=sorted(map(len,parts)),ari=ari(y,p),small=[v.tolist() for v in parts if len(v)<ex.M]))
  i=j
 return legal,late

hashes=hashcheck();manifest=json.loads((ROOT/'input_manifest.json').read_text());cases=[c for c in manifest['cases'] if 'cd4_cd8' in c['case']];assert len(cases)==10
summary=[];details={};rows=[]
for c in sorted(cases,key=lambda c:c['case']):
 name=c['case'];f=ROOT/c['path'];assert sha(f)==c['input_sha256'];raw=np.load(f);X,y=raw['X'],raw['y'];pred=np.load(ROOT/'results/predictions'/f'{name}.npz');old=json.loads((ROOT/'results/logs'/f'{name}.json').read_text())['methods'];seed=int(c['seed'])+555000
 p,log=rec.fit(X,seed);sp,slog=spr.fit(X,seed,'leaf_major',initial=(p,log));assert np.array_equal(p,pred['IDP_v25']);assert np.array_equal(sp,pred['IDP_SPR_Major']);assert log==old['IDP_v25'];assert slog==old['IDP_SPR_Major']
 z=ex.density(X);v,bd=bw.estimate(z,ex.M,'span',True);nei,ds=ex.knn(X);r=ds[:,-1];a,b=X[y==0],X[y==1];D=float(cdist(a,b).min());L0=max(t[2] for t in ex.prim(a));L1=max(t[2] for t in ex.prim(b));G=D/max(L0,L1);n0,n1=int((y==0).sum()),int((y==1).sum());auc=float(roc_auc_score(y,z));idx=np.argsort(z,kind='stable');cum=np.r_[0,np.cumsum(y[idx])];valid=np.flatnonzero(np.diff(z[idx])>0)+1;valid=valid[(valid>=4)&(valid<=len(X)-4)];correct=valid-cum[valid]+(n1-cum[valid]);bestacc=float(np.maximum(correct,len(X)-correct).max()/len(X))
 edges=ex.prim(X);q,attempts,cuts,mp=trace_mst(X,y,edges,r);olog=[];parts=tri.mst(len(X),edges,r,'either',olog);assert olog==log['mst'];pp=np.empty(len(X),int)
 for j,part in enumerate(parts):pp[part]=j
 assert np.array_equal(mp,pp)
 legal,late=trace_gap(X,y,edges);gp=gap.proposal(X);gi=gp[1] if gp else {};assert bool(legal)==(gp is not None)
 if gp:assert max(x['ratio'] for x in legal)==gi['jump']
 gpred,ginfo=gap.apply(X,mp);cross=[x for x in attempts if x['cross']];validrows=[x for x in attempts if x['capacity']];true_edges=[dict(u=u,v=v,w=w,q90_pass=bool(w>q)) for u,v,w in edges if y[u]!=y[v]]
 quant={str(j):dict(z=np.quantile(z[y==j],[0,.05,.25,.5,.75,.95,1]).tolist(),r3=np.quantile(r[y==j],[.05,.5,.95,1]).tolist()) for j in [0,1]}
 row=dict(case=name,seed=seed,n0=n0,n1=n1,ari=ari(y,p),hdb_ari=ari(y,pred['HDBSCAN']),hdb_noise=int((pred['HDBSCAN']==-1).sum()),rho=None if v is None else v[0],kde_reason=log['nodes'][0]['reason'],span_blocks=len(bd['bounds'])-1,h0=bd['h0'],h_median=np.median(bd['h']),h_max=max(bd['h']),density_auc=max(auc,1-auc),best_z_threshold_acc=bestacc,D=D,L0=L0,L1=L1,Gamma=G,knn_cross_slots=int((y[nei]!=y[:,None]).sum()),mst_q90=q,mst_attempts=len(attempts),mst_capacity_pass=len(validrows),mst_old_pass=sum(x['eligible'] for x in attempts),mst_max_legal_ratio=max([x['ratio'] for x in validrows],default=0.),mst_true_cross_edges=len(true_edges),mst_cross_ratios=';'.join(f"{x['ratio']:.8f}" for x in cross if x['capacity']),mst_cuts=len(cuts),gap_legal_count=len(legal),gap_jump=gi.get('jump'),gap_local=gi.get('G_local'),gap_barrier=gi.get('V_mid'),gap_candidate_ari=ari(y,gp[0]) if gp else None,posthoc_gap_local_ari=ari(y,gpred['gap_local']),posthoc_gap_barrier_ari=ari(y,gpred['gap_barrier']),spr_peels=sum(e['type']=='peel' for e in slog['events']))
 summary.append(row);rows.extend(dict(case=name,**x) for x in attempts);details[name]=dict(row=row,quantiles=quant,true_mst_cross_edges=true_edges,gap=gi,legal_gap_thresholds=legal,late_gap_thresholds=late,original_log=log,original_spr_log=slog)
 np.savez_compressed(OUT/f'{name}.npz',X=X,y=y,z=z,sorted_z=bd['s'],h=bd['h'],grid=bd['g'],kde=bd['f'],knn=nei,r3=r,source_index=raw['source_index'],IDP_v25=p,IDP_SPR_Major=sp,HDBSCAN=pred['HDBSCAN'],gap_candidate=gp[0] if gp else np.full(len(X),-2),gap_local=gpred['gap_local'],gap_barrier=gpred['gap_barrier'])
 print(name,'ARI',row['ari'],'Gamma',round(G,3),'density AUC',round(row['density_auc'],3),'rho',row['rho'],'cross ratios',row['mst_cross_ratios'],'gap',row['gap_jump'],'candidate ARI',row['gap_candidate_ari'],'local mode',row['posthoc_gap_local_ari'],flush=True)
assert hashes==hashcheck();pd.DataFrame(summary).to_csv(OUT/'case_summary.csv',index=False);pd.DataFrame(rows).to_csv(OUT/'mst_attempts.csv',index=False);dump(OUT/'details.json',details);dump(OUT/'audit.json',dict(n_cases=10,exact_base_and_spr_predictions_and_logs=10,frozen_hashes=hashes,input_hashes={c['case']:c['input_sha256'] for c in cases},python=sys.version,numpy=np.__version__,scipy=__import__('scipy').__version__,sklearn=__import__('sklearn').__version__))
