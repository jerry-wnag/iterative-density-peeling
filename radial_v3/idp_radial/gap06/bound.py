"""Retrospective second estimator, using only other columns to set each width."""
import numpy as np
def widths(sector,r,k=None):
    j=np.asarray(sector,int)
    idx=np.lexsort((r,j))
    delta=np.diff(r[idx]);cols=j[idx[:-1]]
    keep=(cols==j[idx[1:]])&(delta>1e-12)
    gs=delta[keep];col=cols[keep]
    order=np.argsort(gs);g=gs[order];c=col[order]
    roots=np.sqrt(g)
    half=np.zeros(128);support=np.zeros(128,int)
    if len(g)<2:return half,support
    spacing=2*np.sin(np.pi/128.)
    rows=np.split(r[idx],np.cumsum(np.bincount(j,minlength=128))[:-1])
    ref=np.full(128,np.nan)
    if k is not None and k>1:
        for a in range(128):
            z=np.sort(np.concatenate((rows[a-1],rows[a])))
            if len(z)>=k:ref[a]=np.partition(np.diff(z),-(k-1))[-(k-1)]
    for a in range(128):
        mask=c!=a;v=roots[mask];x=g[mask];n=len(x);support[a]=n
        if n<2:continue
        # 1D optimal binary partition on sqrt(gap). No log singularity at 0.
        total=np.cumsum(v);u=np.arange(1,n)
        score=(total[:-1]-total[-1]*u/n)**2/(u*(n-u))
        score[x[:-1]==x[1:]]=-1
        h=np.argmax(score)+1
        if score[h-1]<=0:continue
        # Equal relative slack with respect to both empirical median spacings.
        cut=np.sqrt(np.median(x[:h])*np.median(x[h:]))
        cut=min(cut,spacing*np.median(r[j!=a]))
        if k is not None and k>1:
            eligible=np.isfinite(ref);eligible[[a,(a+1)%128]]=False
            if eligible.any():cut=min(cut,np.quantile(ref[eligible],.75))
        half[a]=cut/2.
    return half,support
