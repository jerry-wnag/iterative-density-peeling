"""Geometry-only pre-colouring hook. No point identities, labels or votes."""
from dataclasses import dataclass
from math import inf
from typing import Protocol

@dataclass(frozen=True)
class Slot:
    kind:str                    # observed / virtual / unresolved
    low:float|None=None         # actual support or allowed radial corridor
    high:float|None=None
    line:float|None=None
    ends:tuple=()               # indices of visible endpoints
    trace:tuple=()              # reference rank used for each step, 1-based
@dataclass(frozen=True)
class Plan:
    slots:tuple
    parents:tuple
class SlotPlugin(Protocol):
    def prepare(self,columns:tuple,k:int)->Plan: ...

from itertools import combinations, groupby
from math import isfinite

def inherit(rows):
    """Reciprocal neighbors supported by a third measured band.
    The midpoint is a local continuity check, never a fitted or virtual radius.
    """
    n=len(rows)
    mids=[[sum(interval)/2 for interval in row] for row in rows]
    def nearest(x,values):
        if not values:return None
        ds=[abs(x-v) for v in values]
        best=min(ds)
        ix=[i for i,d in enumerate(ds) if d-best<=1e-12]
        return ix[0] if len(ix)==1 else None
    mutual=[]
    for j in range(n):
        left,right=mids[j-1],mids[j]
        f=[nearest(x,right) for x in left]
        g=[nearest(y,left) for y in right]
        mutual.append({i:t for i,t in enumerate(f) if t is not None and g[t]==i})
    locks=[set() for _ in rows]
    for j in range(n):
        k=(j+1)%n
        for u,v in mutual[j].items():
            if v not in mutual[k]:continue
            w=mutual[k][v]
            mid=(mids[j-1][u]+mids[k][w])/2
            lo,hi=rows[j][v]
            if lo-1e-12<=mid<=hi+1e-12:
                locks[j].add((u,v))
                locks[k].add((v,w))
    return [sorted(link) for link in locks]

def propagate(rows,k):
    # Every tuple is an ordered assignment. Complementary ranks stay reserved.
    groups={m:set(combinations(range(k),m)) for m in set(map(len,rows))}
    opts=[groups[len(b)] for b in rows]  # spread replaces sets, never mutates them
    links=inherit(rows)
    spread(opts,links)
    return opts,links

def spread(opts,links,strict=False):
    while True:
        before=[len(x) for x in opts]
        for j,pairs in enumerate(links):
            if not pairs or not opts[j-1] or not opts[j]: continue
            def left(t):return tuple(t[u] for u,v in pairs)
            def right(t):return tuple(t[v] for u,v in pairs)
            common=set(map(left,opts[j-1])) & set(map(right,opts[j]))
            if not common:
                if strict:return False
                # The segment solver rejects inconsistent assignments.
                continue
            opts[j-1]={t for t in opts[j-1] if left(t) in common}
            opts[j]={t for t in opts[j] if right(t) in common}
        if before==[len(x) for x in opts]:return True

def segment(rows,opts,links,a,b,k,limit,seed=None):
    # Exact enumeration with shared prefixes merged. Each state holds only
    # the two last measured bands per rank. Virtual positions never enter.
    n=len(rows)
    full=tuple(range(k))
    if seed is None:
        seed=tuple(((a,i),None) for i in full),full
    table={seed[0]:(0.,(seed[1],))}
    leftmost=min(pair[0][0] for pair in seed[0])
    M={j%n:[sum(b)/2 for b in rows[j%n]] for j in range(leftmost,b+1)}
    for j in range(a+1,b+1):
        cur={}
        for t in sorted(opts[j%n]):
            for st,(value,history) in table.items():
                if any(st[t[v]][0]!=(j-1,u) for u,v in links[j%n]):continue
                last=list(st)
                score=value
                for i,h in enumerate(t):
                    (prev,p),earlier=st[h]
                    gap=j-prev
                    slope=(M[j%n][i]-M[prev%n][p])/gap
                    if earlier is not None:
                        prev2,p2=earlier
                        before=prev-prev2
                        change=slope-(M[prev%n][p]-M[prev2%n][p2])/before
                        score+=change**2
                    last[h]=((j,i),(prev,p))
                key=tuple(last)
                old=cur.get(key)
                trial=history+(t,)
                if old is None or score<old[0]-1e-12:
                    cur[key]=(score,trial)
                elif abs(score-old[0])<=1e-12:
                    merged=tuple(x if x==y else None for x,y in zip(old[1],trial))
                    cur[key]=(min(score,old[0]),merged)
                if limit and len(cur)>limit:return None,'resource_limit'
        if not cur:return None,'inconsistent'
        table=cur
    if not table:return None,'inconsistent'
    v=min(z[0] for z in table.values())
    paths=[z[1] for z in table.values() if z[0]-v<=1e-12]
    result=tuple(col[0] if len(set(col))==1 else None for col in zip(*paths))
    return result,('tie' if None in result else 'resolved')

def ordered(rows,k,limit=50000,bridges=None,wide=True):
    n=len(rows)
    if not n or k<1:raise ValueError('Need at least one column and one layer')
    for row in rows:
        if any(not (isfinite(x) and isfinite(y) and x<=y) for x,y in row) or any(x[1]>=y[0] for x,y in zip(row,row[1:])):
            raise ValueError('Expected sorted disjoint band intervals')
    opts,links=propagate(rows,k)
    from .dual import refine
    opts,log=refine(rows,opts,links,inherit,spread,k,wide)
    if bridges is not None:bridges.extend(log)
    starts=[i for i,t in enumerate(rows) if len(t)==k]
    answer=[None]*n
    audit=[]
    if not starts:
        from .blocks import solve
        return solve(rows,opts,links,k,limit,segment)
    for a,b in zip(starts,starts[1:]+[starts[0]+n]):
        answer[a]=tuple(range(k))
        out,why=segment(rows,opts,links,a,b,k,limit)
        audit.append((a,b,why))
        if out:
            for i,t in enumerate(out[:-1]):answer[(a+i)%n]=t
    return answer,opts,audit

def layout(rows,answer,k,shape=0):
    """Draw in the corridor after the labels have been frozen."""
    n=len(rows)
    result=[]
    for row,t in zip(rows,answer):
        slots=[Slot('unresolved') for _ in range(k)]
        if t is not None:
            for h,(lo,hi) in zip(t,row):slots[h]=Slot('observed',lo,hi,(lo+hi)/2)
        result.append(slots)
    ceiling=max([hi for row in rows for lo,hi in row]+[1.])*1.15
    for j,slots in enumerate(result):
        if answer[j] is None:continue
        for missing,group in groupby(range(k),lambda h:slots[h].kind!='observed'):
            block=list(group)
            if not missing:continue
            lo=slots[block[0]-1].high if block[0] else 0.
            hi=slots[block[-1]+1].low if block[-1]+1<k else ceiling
            if hi<=lo:continue
            endpoints=[];vals=[]
            for h in block:
                def seek(direction):
                    for d in range(1,n+1):
                        q=(j+d*direction)%n
                        if answer[q] is None:return None
                        if result[q][h].kind=='observed':return d,q
                L,R=seek(-1),seek(1)
                if L is None or R is None:break
                d,p=L;e,q=R
                endpoints.append((p,q))
                vals.append((e*result[p][h].line+d*result[q][h].line)/(d+e))
            if len(vals)!=len(block):continue
            if any(x>=y for x,y in zip([lo]+vals,vals+[hi])):
                vals=[lo+(hi-lo)*(i+1)/(len(block)+1) for i in range(len(block))]
            for h,v,ends in zip(block,vals,endpoints):
                if shape: v=(v+(hi if shape>0 else lo))/2
                slots[h]=Slot('virtual',lo,hi,v,ends)
    return tuple(tuple(row) for row in result)

class VirtualLayers:
    def __init__(self,shape=0,max_states=50000,wide=False):
        self.wide=wide
        self.shape=shape
        self.max_states=max_states
    def prepare(self,columns,k):
        self.bridges=[]
        self.order,self.options,self.audit=ordered(columns,k,self.max_states,self.bridges,self.wide)
        slots=layout(columns,self.order,k,self.shape)
        return Plan(slots,tuple(() for _ in columns))
