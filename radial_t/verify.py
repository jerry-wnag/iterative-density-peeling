"""Directional, label-blind check over every adjacent pair. T is primary."""
import numpy as np
from .initial import choices, e, prepare, propose, side_refs, strong_anchors

def exterior(j,v,w,rows,eps,t,r):
    """A dual witness or a single-track prediction or neither, per pair."""
    k=len(v)
    groups=[[] for _ in v];occ=[set() for _ in v]
    for z in range(j,j+w):
        row=rows[z%128]
        for i,b in zip(e.reserve(np.asarray([b.mid for b in row]),v),row):
            groups[i].extend(b.ids);occ[i].add(z)
    ans=[]
    for h,(a,b) in enumerate(zip(v,v[1:])):
        ids=groups[h:h+2];g=b-a;mid=(a+b)/2
        if not all(ids) or 3*w>128:
            ans.append((ids,False,False,False,False,False));continue
        lo=max(a-g/2,(v[h-1]+a)/2 if h>0 else -np.inf)
        hi=min(b+g/2,(v[h+2]+b)/2 if h+2<k else np.inf)
        both=len(occ[h]&occ[h+1])
        # Seek a dual observation independently to the left and right.
        outside=[];flanks=[]
        for sign,base in ((-1,j),(1,j+w-1)):
            distance=0;single=None
            for d in range(1,w+1):
                z=(base+sign*d)%128
                cand=[band for band in rows[z] if lo<band.mid<hi]
                if not cand:continue
                if cand[0].mid<mid<cand[-1].mid and cand[-1].mid-cand[0].mid>=g/2:
                    distance=d;break
                if single is None and len(cand)==1:single=(z,cand[0])
            outside.append(distance);flanks.append(single)
        ext=all(outside)
        one=False
        if not both and not any(outside) and all(flanks):
            times=[(t[i]*128-j)%128 for i in ids]
            if max(q.min() for q in times)>min(q.max() for q in times):
                (l,x),(u,y)=flanks
                left=np.mean((t[list(x.ids)]*128-j+64)%128-64)
                right=np.mean((t[list(y.ids)]*128-j+64)%128-64)
                if left<0 and right>=w:
                    one=True
                    for ang,idx in zip(times,ids):
                        fit=x.mid+(y.mid-x.mid)*(ang-left)/(right-left)
                        tol=max(eps[l],eps[u])+eps[(ang.astype(int)+j)%128]
                        if not np.all(abs(r[idx]-fit)<=tol+1e-12):one=False
        ans.append((ids,ext,one,ext and max(outside)>1,both>=2,both>0))
    return ans

def compare(t,r,k,modes='BVCETU'):
    t=np.asarray(t)%1;r=np.asarray(r)
    F,w,rows,eps,vals,run=prepare(t,r,k)
    P=strong_anchors(F)
    raw=np.round(r/(r.max() or 1),12)
    partial=e.seeds(rows,k-1,eps,(w,))[0] if w else {}
    opt={b:choices(np.arange(b),k) for b in (k,k-1)}
    audit={};sets={m:set(P) for m in modes};single={}
    for j,v in F.items():
        records=exterior(j,v,w,rows,eps,t,raw)
        h=int(np.diff(v).argmin())
        _,ext,_,_,twice,_=records[h]
        audit[j]=(h,records,j in P)
        veto=[i for i,q in enumerate(records) if q[2]]
        if veto:single[j]=veto
        if 'C' in sets and any(len(vals[z%128])>=k and len(np.unique(e.reserve(vals[z%128],v)))==k for z in range(j,j+w)):
            sets['C'].add(j)
        for m in ('E','T','U'):
            if m not in sets:continue
            if ext or (m=='U' and twice):sets[m].add(j)
            if veto and m in 'TU':sets[m].discard(j)
    ans={};cache={}
    for m in modes:
        if m=='B':ans[m]=run(F);continue
        enforce=bool(single and m in 'TU' and sets[m])
        key=(frozenset(sets[m] or sets.get('E') or P),enforce)
        if not sets[m] and m in 'TU':
            key=(frozenset(set(P)|{j for j,(h,q,_) in audit.items() if q[h][1]}),False)
        if key not in cache:
            trust={j:v for j,v in F.items() if j in key[0]}
            L,R=side_refs(vals,trust,w);centers=trust.copy()
            for j,v in {**partial,**F}.items():
                if j in trust or j not in L or j not in R:continue
                opts=opt[len(v)]
                pick=propose(v,L[j],R[j],opts)
                if pick is None:continue
                if enforce and j in single:
                    assign=opts[((v-L[j][opts])**2).sum(1).argmin()]
                    if any(assign[h]!=assign[h+1] for h in single[j]):continue
                centers[j]=pick[0]
            cache[key]=run(centers)
        ans[m]=cache[key]
    return ans,audit

