"""Label-based evaluation ONLY. No function here is called by a fit method."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

def metrics(y, p):
    y=np.asarray(y);p=np.asarray(p)
    assert y.shape==p.shape and y.ndim==1
    true, inv, counts=np.unique(y,return_inverse=True,return_counts=True)
    pred=np.unique(p[p>=0]); cont=np.zeros((len(true),len(pred)),dtype=np.int64)
    for j,b in enumerate(pred):cont[:,j]=np.bincount(inv[p==b],minlength=len(true))
    pc=cont.sum(axis=0)
    union=counts[:,None]+pc[None,:]-cont
    iou=np.divide(cont,union,out=np.zeros_like(cont,dtype=float),where=union>0)
    miou=np.zeros(len(true)); precision=np.zeros(len(true));recall=np.zeros(len(true))
    match=np.full(len(true),-1,int)
    if len(pred):
        ii,jj=linear_sum_assignment(-iou)
        miou[ii]=iou[ii,jj]; precision[ii]=cont[ii,jj]/pc[jj];recall[ii]=cont[ii,jj]/counts[ii]
        match[ii]=pred[jj]
    noise=p<0; pn=p.copy();pn[noise]=(int(p.max())+1 if len(p) else 0)+np.arange(noise.sum())
    rare=counts==counts.min();big=counts==counts.max()
    largest_overlap=cont.max(axis=1) if len(pred) else np.zeros(len(true))
    def pairs(v):return np.asarray(v,dtype=np.float64)*(np.asarray(v,dtype=np.float64)-1)/2
    within=float(pairs(counts).sum());kept=float(pairs(cont).sum());pred_pairs=float(pairs(pc).sum())
    ari=float(adjusted_rand_score(y,p))
    return dict(n=len(y),true_clusters=len(true),clusters=len(pred),min_true=int(counts.min()),max_true=int(counts.max()),
      ari=ari,ari_noise_singletons=float(adjusted_rand_score(y,pn)),
      macro_iou=float(miou.mean()),rare_iou=float(miou[rare].mean()),
      rare_precision=float(precision[rare].mean()),rare_recall=float(recall[rare].mean()),
      min_iou=float(miou.min()),coverage=float((~noise).mean()),rejected_target_rate=float(noise.mean()),
      largest_true_fragmentation=float((1-largest_overlap[big]/counts[big]).mean()),
      true_pair_split_rate=(1-kept/within if within else 0.),
      pred_pair_merge_rate=((pred_pairs-kept)/pred_pairs if pred_pairs else 0.),
      exact=bool(not noise.any() and len(pred)==len(true) and ari>1-1e-12),
      class_metrics=[dict(label=int(a),size=int(counts[i]),matched_cluster=int(match[i]),iou=float(miou[i]),precision=float(precision[i]),recall=float(recall[i])) for i,a in enumerate(true)])

def peel_metrics(y, log):
    events=log.get('events',[]);peels=[e for e in events if e.get('type')=='peel']
    exact=partial=mixed=0
    for e in peels:
        ids=np.asarray(e['indices'],int); labs=np.unique(y[ids])
        if len(labs)>1:mixed+=1
        elif len(ids)==int(np.sum(y==labs[0])):exact+=1
        else:partial+=1
    return dict(peels=len(peels),peeled_points=sum(e['removed'] for e in peels),peel_exact_true_class=exact,
      peel_partial_true_class=partial,peel_mixed_true_class=mixed,
      candidate_count=sum(len(e.get('candidates',[])) for e in events))
