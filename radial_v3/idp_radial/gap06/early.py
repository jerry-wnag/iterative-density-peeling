"""Bidirectional rank reservation on circular sectors, prior to point colouring."""
import numpy as np
from .bands import split
from .plugin import Slot,Plan,inherit

def seeds(rows,k,eps,windows=(2,3,4,8,16,32,64,128)):
    # Two interleaved 64-sector parent grids for N=128. Require separation
    # relative to the observed width of BOTH adjacent groups, not a fixed count.
    n=len(rows)
    links=inherit([[(b.low,b.high) for b in row] for row in rows])
    def attempt(j,w):
        idx=[(j+i)%n for i in range(w)]
        strips=sorted((b.low+eps[z],b.high-eps[z],eps[z]) for z in idx for b in rows[z])
        if len(strips)<k:return
        lo,hi,e=np.asarray(strips).T
        gap=lo[1:]-np.maximum.accumulate(hi)[:-1]
        cut=np.sort(np.argsort(-gap)[:k-1])
        if k>1 and (np.any(np.maximum.accumulate(hi+e)[cut]+1e-12>=np.minimum.accumulate((lo-e)[::-1])[::-1][cut+1]) or
             (len(gap)>=k and np.sort(gap)[-k]>=min(gap[cut])-1e-12)):return
        start=np.r_[0,cut+1]
        left=lo[start];right=np.maximum.reduceat(hi,start)
        width=right-left
        if np.any(gap[cut]<=np.maximum(width[1:],width[:-1])+1e-12):return
        ref=(left+right)*.5
        for i in idx[1:]:
            for u,v in links[i]:
                if np.searchsorted(right,rows[i-1][u].mid)!=np.searchsorted(right,rows[i][v].mid):return
        return ref
    for w in windows:
        centers={j:v for j in range(n) if (v:=attempt(j,w)) is not None}
        if centers:return centers,w
    return {},0

def reserve(values,ref):
    # One position per physical rank. Repeated choices share a position.
    # An empty position stays in the ordered tuple.
    if not len(values):return np.empty(0,int)
    return np.searchsorted((ref[:-1]+ref[1:])/2,values)

def step(v,ref):
    ids=reserve(v,ref)
    new=ref.copy()
    if len(v):
        idx,first=np.unique(ids,return_index=True)
        last=np.r_[first[1:]-1,len(v)-1]
        val=(v[first]+v[last])/2
        # Transport reserved positions relative to the still-visible neighbours.
        new+=np.interp(ref,ref[idx],val-ref[idx])
        new[idx]=val
    return new,ids

def startrefs(values,k,centers,w):
    n=len(values)
    out=np.empty((n,k));lr=np.empty((2,n,k))
    # Index seed locations in half-columns.
    cc=sorted(((2*j+w-1)%(2*n),v)for j,v in centers.items())
    arcs=[(b-a,a,l,r) for (a,l),(b,r) in zip(cc,cc[1:]+[(cc[0][0]+2*n,cc[0][1])])]
    for d,a,l,r in sorted(arcs,key=lambda t:t[0]):
        if a%2==0:out[a//2]=l;lr[:,a//2]=l
        cells=list(range(a+2-a%2,a+d,2))
        for sign,ref in [(1,l),(-1,r)]:
            for pos in cells[::sign]:
                j=(pos//2)%n
                lr[int(sign<0),j]=ref
                if sign==1:out[j]=ref*((a+d-pos)/d)
                else:out[j]+=ref*((pos-a)/d)
                ref,_=step(values[j],ref)
    return out,lr

def neighbors(real):
    n,k=real.shape
    j=np.arange(n)[:,None]
    # Nearest measured endpoints only, with the current sector left out.
    mask=np.isfinite(real)
    L=np.maximum.accumulate(np.where(mask,j,-2*n),axis=0)
    R=np.minimum.accumulate(np.where(mask,j,3*n)[::-1],axis=0)[::-1]
    return (np.maximum(np.vstack([L[-1:]-n,L[:-1]]),L[-1]-n),
            np.minimum(np.vstack([R[1:],R[:1]+n]),R[0]+n))

def refine(values,ref,lr,proposal=None):
    n,k=ref.shape
    col=np.repeat(np.arange(n),[len(v) for v in values])
    v=np.concatenate(values)
    j=np.arange(n)[:,None];h=np.arange(k)
    # The two directional proposals from measured parents serve as
    # independent evidence if a consistent short chain would be displaced.
    parent_choice=(v[None,:,None]>((lr[:,:,1:]+lr[:,:,:-1])*.5)[:,col,:]).sum(axis=2)
    seen=set()
    # Synchronous updates. A tie or a cycle cannot pick one direction.
    history=[]
    while True:
        cuts=.5*(ref[:,1:]+ref[:,:-1])
        ids=(v[:,None]>cuts[col]).sum(axis=1)
        if not history and proposal is not None:
            ids=np.concatenate([np.asarray(part,dtype=int) for part in proposal])
        if history and proposal is not None:
            # A reserved gap alone cannot dislodge a consistent observation.
            # Keep it unless the parent sweep agrees on the replacement.
            ids=np.where(np.all(ids==parent_choice,axis=0),ids,history[0])
            bad=np.flatnonzero((col[1:]==col[:-1])&(ids[1:]<ids[:-1]))
            if len(bad):
                ids=np.where(np.isin(col,col[bad]),history[0],ids)
        key=ids.tobytes()
        if key in seen:
            old=next(i for i,q in enumerate(history)if q.tobytes()==key)
            ambiguous=np.any(np.stack(history[old:])!=ids,axis=0)
            break
        seen.add(key);history.append(ids)
        a=np.full((n,k),np.inf);b=-a.copy()
        np.minimum.at(a,(col,ids),v);np.maximum.at(b,(col,ids),v)
        observed=b>=a
        real=np.where(observed,(np.where(observed,a,0)+np.where(observed,b,0))/2,np.nan)
        L,R=neighbors(real)
        good=(L>j-n)&(R<j+n)&(R-L<n)
        left=real[L%n,h];right=real[R%n,h]
        hint=(left*(R-j)+right*(j-L))/(R-L)
        # A measured slot has a vote in the next pass. An empty slot keeps
        # its order via both endpoints but has no vote of its own.
        nxt=np.where(good,np.where(observed,(real+hint)/2,hint),ref)
        for i in np.flatnonzero(np.any(np.diff(nxt,axis=1)<=0,axis=1)):
            # Never sort references past each other. Transport the existing
            # relative order through the move of the visible layers.
            keep=np.flatnonzero(observed[i])
            if len(keep):
                nxt[i]=ref[i]+np.interp(ref[i],ref[i,keep],real[i,keep]-ref[i,keep])
            else:nxt[i]=ref[i]
        ref=nxt
        if len(history)>=n:
            ambiguous=np.any(np.stack(history)!=ids,axis=0)
            break
    ambiguous|=np.any(abs(v[:,None]-cuts[col])<1e-12,axis=1)
    return np.split(ids,np.cumsum([len(v)for v in values])[:-1]),set(col[ambiguous]),len(history)

def short_order(rows,k,limit):
    from .plugin import ordered
    from math import comb
    if any(len(row)>k or (limit and comb(k,len(row))>limit)for row in rows):return
    geom=[[(b.low,b.high)for b in row]for row in rows]
    answer,_,audit=ordered(geom,k,limit,wide=False)
    if all(q is not None for q in answer) and all(reason in ('fixed','resolved')for _,_,reason in audit):
        return answer

def solve(rows,k,eps,limit=50000,*,parent_check=False):
    initial=k
    centers,w=seeds(rows,k,eps)
    proposal=short_order(rows,k,limit) if centers else None
    votes={}
    if parent_check and proposal is None and k>1:
        # Experimental alternative to trusting a contradictory short-chain count.
        # Count clear paired parents for each split (at least two groups).
        # No tie break towards a smaller K. No changes to an explicit K.
        candidates={q:seeds(rows,q,eps,(2,))[0] for q in range(2,k+1)}
        votes={q:len(c)for q,c in candidates.items()}
        best=[q for q,v in votes.items() if v==max(votes.values())]
        if len(best)==1 and votes[best[0]] and best[0]!=k:
            k=best[0]
            centers,w=candidates[k],2
            proposal=short_order(rows,k,limit)
    audit=dict(parents=sorted(centers),width=w,rounds=0,chain_k=initial,used_k=k,
               consistent_proposal=proposal is not None,parent_votes=votes)
    if not centers:
        audit['reason']='no_separated_parent'
        return [None]*len(rows),audit
    values=[np.array([b.mid for b in row])for row in rows]
    ref,lr=startrefs(values,k,centers,w)
    ids,amb,rounds=refine(values,ref,lr,proposal)
    audit['rounds']=rounds
    audit['uncertain_columns']=sorted(map(int,amb))
    return [None if j in amb else tuple(map(int,a)) for j,a in enumerate(ids)],audit

def materialize(rows,answer,k,shape=0):
    """Display after solving. The *order* of empty slots already affected the solver.
    No displayed radius is ever fed back. Preserve each separate observed band."""
    n=len(rows)
    parts=[[[]for _ in range(k)]for _ in rows]
    for j,(bands,a) in enumerate(zip(rows,answer)):
        if a is not None:
            for b,h in zip(bands,a):parts[j][h].append(b)
    slots=[[Slot('unresolved') for _ in range(k)]for _ in rows]
    ceiling=max([b.high for row in rows for b in row]+[1.])*1.15
    for j,col in enumerate(parts):
        for h,bs in enumerate(col):
            if bs:
                lo,hi=bs[0].low,bs[-1].high
                slots[j][h]=Slot('observed',lo,hi,(lo+hi)/2)
    for j,col in enumerate(parts):
        if answer[j] is None:continue
        h=0
        while h<k:
            if col[h]:
                h+=1
                continue
            start=h
            while h<k and not col[h]:h+=1
            lo=slots[j][start-1].high if start else 0.
            hi=slots[j][h].low if h<k else ceiling
            if hi<=lo:continue
            for g in range(start,h):
                ends=[]
                for sign in (-1,1):
                    for d in range(1,n):
                        q=(j+sign*d)%n
                        if answer[q] is None:break
                        if parts[q][g]:
                            ends.append(q)
                            break
                if len(ends)!=2 or ends[0]==ends[1]:continue
                fraction=(g-start+1)/(h-start+1)
                if shape<0:fraction*=.5
                if shape>0:fraction=.5+.5*fraction
                line=lo+(hi-lo)*fraction
                slots[j][g]=Slot('virtual',lo,hi,line,tuple(ends))
    return tuple(map(tuple,slots)),tuple(tuple(map(tuple,row))for row in parts)

def predict(sector,radii,k=None,*,eps,max_states=50000,shape=0,parent_check=False):
    from .order import minimum_count
    x=np.asarray(sector);r=np.asarray(radii,float)
    if not (x.ndim==1 and len(x) and x.shape==r.shape and np.all((x>=1)&(x<=128)&(np.floor(x)==x)) and np.all(np.isfinite(r)&(r>=0))):
        raise ValueError('Expected 1..128 sectors and finite nonnegative radii')
    auto=k is None
    if auto:
        k=minimum_count(x,r,eps)[1]
        if not k:
            return dict(k=None,pred=np.zeros(len(x),int),status=np.zeros((128,0),int),virtual={},col=x-1,plan=None,audit={'reason':'order_cycle'})
    if not isinstance(k,(int,np.integer)) or k<1:raise ValueError('Invalid K')
    k=int(k)
    rows=[split(np.flatnonzero(x==j),r,eps[j-1]) for j in range(1,129)]
    ans,audit=solve(rows,k,eps,max_states,parent_check=parent_check and auto)
    k=audit["used_k"]
    slots,parts=materialize(rows,ans,k,shape)
    status=np.zeros((128,k),int);pred=np.zeros(len(r),int);virtual={}
    # Only now assign point labels. A missing slot never contributes a point.
    for j,col in enumerate(slots):
        for h,s in enumerate(col):
            if s.kind=='observed':
                status[j,h]=1
                for b in parts[j][h]:pred[list(b.ids)]=h+1
            elif s.kind=='virtual':
                status[j,h]=-1;virtual[j,h+1]=s.line
    return dict(k=k,pred=pred,status=status,plan=Plan(slots,tuple(audit['parents'])),
                parts=parts,virtual=virtual,col=x.astype(int)-1,audit=audit)
