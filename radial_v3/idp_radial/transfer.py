"""Assign arbitrary query points (turns, radii) to the closest coloured measured arc.
Inputs exclude virtual slots because their arbitrary radii are display-only.
"""
import numpy as np

def nearest(t,r,sector,arc_r,rank,n=128,exclude_self=False):
    t=np.asarray(t,float)%1
    r=np.asarray(r,float)
    sector,arc_r,rank=map(np.asarray,(sector,arc_r,rank))
    if not (r.ndim==1 and r.shape==t.shape and sector.ndim==1 and sector.shape==arc_r.shape==rank.shape):
        raise ValueError("invalid shapes")
    if not (np.all(np.isfinite(t)) and np.all(np.isfinite(r)) and np.all(np.isfinite(arc_r)) and np.all(r>=0) and np.all(arc_r>=0) and np.all((sector>=1)&(sector<=n)&(np.floor(sector)==sector))):
        raise ValueError('invalid coordinates')
    if exclude_self and len(r)!=len(rank):raise ValueError('same row order required')
    good=np.flatnonzero(rank>0)
    lab=np.zeros(len(t),int)
    dist=np.full(len(t),np.inf)
    if not len(good):return lab,dist
    center=(sector[good]-.5)/n
    rr=arc_r[good];clr=rank[good]
    for start in range(0,len(t),256):
        sl=slice(start,start+256)
        # Exact point-to-arc distance. Outside the sector the nearer endpoint wins.
        delta=np.abs(t[sl,None]-center)
        angle=np.maximum(0,np.minimum(delta,1-delta)-.5/n)
        d=(r[sl,None]-rr)**2+4*r[sl,None]*rr*np.sin(np.pi*angle)**2
        if exclude_self:
            use=(good>=start)&(good<start+len(d))
            d[good[use]-start,np.flatnonzero(use)]=np.inf
        best=d.argmin(axis=1)
        v=d[np.arange(len(d)),best]
        c=clr[best]
        ties=((d==v[:,None])&(clr!=c[:,None])).any(axis=1)
        lab[sl]=np.where(ties|~np.isfinite(v),0,c)
        dist[sl]=np.sqrt(v)
    return lab,dist
