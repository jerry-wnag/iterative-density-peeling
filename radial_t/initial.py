"""Experimental change to initial parent windows. Never uses labels or dataset IDs."""
import numpy as np
from radial_v3.idp_radial.gap06 import early as e,widths
from radial_v3.idp_radial.transfer import nearest

def strong_anchors(full):
    # Data-adaptive split of minimum reference separations. Ties stay together.
    if len(full)<3:return full.copy()
    q=np.array([np.diff(v).min() for v in full.values()])
    x=np.sort(np.sqrt(q));n=len(x);i=np.arange(1,n)
    s=np.cumsum(x)
    value=(s[:-1]-s[-1]*i/n)**2/(i*(n-i))
    value[x[:-1]==x[1:]]=-1.
    if value.max()<=0:return full.copy()
    cut=x[value.argmax()+1]**2
    return {j:r for (j,r),v in zip(full.items(),q) if v>=cut-1e-12}

def side_refs(values,trust,w):
    # Forward/backward predictions just outside each window. Only exterior
    # anchors are allowed to vote. Steps also exclude the target window.
    n=len(values)
    L={};R={}
    if not trust:return L,R
    for direction,dest in ((1,L),(-1,R)):
        a=next(iter(trust))
        for h in range(n):
            i=(a+h*direction)%n
            if i in trust:
                ref=trust[i]
                distance=0
            target=(i+direction*w)%n
            if distance+2*w<=n:
                dest[target]=ref
            cell=(i+(w if direction==1 else -1))%n
            ref,_=e.step(values[cell],ref)
            distance+=1
    return L,R

def choices(v,k):
    # K-1 measured ranks: exactly K possible placements. K candidate ranks:
    # keep K, or join one neighbouring pair and try all K missing ranks.
    leave=np.arange(k)[None,:]!=np.arange(k)[:,None]
    placements=np.broadcast_to(np.arange(k),(k,k))[leave].reshape(k,k-1)
    if len(v)==k-1:return placements
    maps=np.arange(k)[None,:]-(np.arange(k)[None,:]>np.arange(k-1)[:,None])
    return np.vstack((np.arange(k),placements[:,maps].reshape(-1,k)))

def propose(v,l,r,slots):
    # At each observed center and on each side, minimize squared radial
    # displacement. A tied optimum or directional conflict remains pending.
    left=((v-l[slots])**2).sum(1);right=((v-r[slots])**2).sum(1)
    a=left.argmin()
    if a!=right.argmin() or (left<=left[a]+1e-14).sum()>1 or (right<=right[a]+1e-14).sum()>1:return
    ids=slots[a]
    if len(v)==len(l) and a==0:return v.copy(),-1
    miss=int(np.nonzero(~np.isin(np.arange(len(l)),ids))[0][0])
    b=np.bincount(ids,weights=v,minlength=len(l))/np.bincount(ids,minlength=len(l)).clip(1)
    b[miss]=(l[miss]+r[miss])*.5
    if np.all(np.diff(b)>0):return b,miss

def prepare(t,r,k):
    t=np.asarray(t,dtype=float);r=np.asarray(r,dtype=float)
    j=1+np.floor(t%1*128).astype(int)
    raw=np.round(r/(r.max() or 1),12)
    eps,_=widths(j-1,raw,k)
    rows=[e.split(np.flatnonzero(j==a),raw,eps[a-1]) for a in range(1,129)]
    F,w=e.seeds(rows,k,eps)
    proposal=e.short_order(rows,k,50000) if F else None
    values=[np.asarray([b.mid for b in row])for row in rows]
    def run(centers):
        if not centers:return np.zeros(len(r),int)
        ref,lr=e.startrefs(values,k,centers,w)
        ids,amb,_=e.refine(values,ref,lr,proposal)
        p=np.zeros(len(r),int)
        for a,bs in enumerate(rows):
            if a not in amb:
                for b,h in zip(bs,ids[a]):p[list(b.ids)]=h+1
        miss=p==0
        if miss.any():p[miss]=nearest(t[miss],r[miss],j,r,p)[0]
        return p
    return F,w,rows,eps,values,run

