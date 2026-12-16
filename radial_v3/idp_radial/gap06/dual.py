"""Relative-order transfer from paired angular cells. No point labels."""
from collections import defaultdict

def coarse(rows,start):
    """Preserve all fine-band identities. start=1 is a one-cell cyclic shift."""
    n=len(rows)
    bands=[];sources=[]
    for a in range(start,n,2):
        items=sorted((lo,hi,t,i) for t in [a,a+1] for i,(lo,hi) in enumerate(rows[t%n]))
        merged=[];ids=[]
        for lo,hi,t,i in items:
            if not merged or merged[-1][1]+1e-12<lo:
                merged.append([lo,hi]);ids.append([])
            else:merged[-1][1]=max(hi,merged[-1][1])
            ids[-1].append((t,i))
        bands.append(merged);sources.append([sorted(ls) for ls in ids])
    return bands,sources

def supported(rows,m,links,a,u,b,v):
    """Require fine-scale support on the two outer sides, for every gap width."""
    n=len(rows)
    d=(b-a)%n
    if any(i==u for i,h in links[(a+1)%n]) or any(h==v for i,h in links[b]):return False
    w={h:g for g,h in links[a]}.get(u)
    z=dict(links[(b+1)%n]).get(v)
    if w is None or z is None:return False
    ta=(d*m[a-1][w]+m[b][v])/(d+1)
    tb=(d*m[(b+1)%n][z]+m[a][u])/(d+1)
    return (rows[a][u][0]-1e-12<=ta<=rows[a][u][1]+1e-12 and
            rows[b][v][0]-1e-12<=tb<=rows[b][v][1]+1e-12)

def candidates(rows,links,inherit):
    n=len(rows)
    if n%2 or n<6:return {}
    m=[[sum(x)/2 for x in row] for row in rows]
    sources=defaultdict(set)
    for phase in (0,1):
        parents,ids=coarse(rows,phase)
        for j,pairs in enumerate(inherit(parents)):
            for p,q in pairs:
                left=ids[j-1][p];right=ids[j][q]
                # A broad parent mixing multiple bands of one child cannot vote.
                if any(len({t for t,i in g})<len(g) for g in (left,right)):continue
                aa,u=left[-1];bb,v=right[0]
                a=aa%n;b=bb%n
                d=(b-a)%n
                if d<2:continue
                if supported(rows,m,links,a,u,b,v):
                    sources[(a,u,b,v)].add(phase)
    return sources

def refine(rows,options,links,inherit,spread,k,wide=True):
    n=len(rows);options=list(options)
    evidence=candidates(rows,links,inherit)
    m=[[sum(x)/2 for x in row] for row in rows]
    coarse_ranks=wider(rows,k) if wide else {}
    evidence.update({edge[:4]:s for edge,s in coarse_ranks.items()})
    log=[]
    pending=set(evidence)
    while pending:
        ready=[]
        for edge in pending:
            a,u,b,v=edge
            d=(b-a)%n
            A={t[u] for t in options[a]};B={t[v] for t in options[b]}
            if len(A&B)!=1 or min(len(A),len(B))!=1:continue
            h=next(iter(A&B))
            if d>3 and (*edge,h) not in coarse_ranks:continue
            if d>3 and not supported(rows,m,links,a,u,b,v):continue
            inside=[(a+q)%n for q in range(1,d)]
            if any(not any(h not in t for t in options[j]) for j in inside):continue
            if A==B and all(all(h not in t for t in options[j]) for j in inside):continue
            ready.append(((d,-len(evidence[edge]),len(A)+len(B)),edge,h))
        if not ready:break
        # Resolve the narrowest best-supported group simultaneously (no seam order).
        priority=min(z[0] for z in ready)
        active=[(edge,h) for pr,edge,h in ready if pr==priority]
        updates={}
        for edge,h in active:
            pending.remove(edge)
            a,u,b,v=edge
            for off in range((b-a)%n+1):
                j=(a+off)%n
                group=updates.get(j,options[j])
                if j==a:new={t for t in group if t[u]==h}
                elif j==b:new={t for t in group if t[v]==h}
                else:new={t for t in group if h not in t}
                updates[j]=new
        if any(not opt for opt in updates.values()):continue
        trial=options.copy()
        for j,ts in updates.items():trial[j]=ts
        if not spread(trial,links,strict=True):continue
        options=trial
        for edge,h in sorted(active):
            a,u,b,v=edge
            log.append((a,u,b,v,h,tuple(sorted(evidence[edge]))))
    return options,log

def wider(rows,k):
    """Only transfer parent gaps when both tilings have unambiguous banks and interior."""
    from .plugin import propagate
    n=len(rows)
    if n%2 or n<8:return {}
    result=defaultdict(set)
    for phase in (0,1):
        parent,ids=coarse(rows,phase)
        opts,links=propagate(parent,k)
        N=len(parent)
        for h in range(k):
            banks={}
            for j,ts in enumerate(opts):
                if not ts or any(h not in t for t in ts):continue
                ii={t.index(h) for t in ts}
                if len(ii)!=1:continue
                band=ii.pop()
                items=ids[j][band]
                if len(set(x for x,u in items))!=len(items):continue
                banks[j]=(band,items)
            for j,(i,left) in banks.items():
                if not any(v==i for u,v in links[j]):continue
                q=(j+1)%N
                while q!=j and opts[q] and all(h not in t for t in opts[q]):q=(q+1)%N
                if q not in banks or (q-j)%N<2:continue
                u,right=banks[q]
                if not any(z==u for z,v in links[(q+1)%N]):continue
                a,x=left[-1];b,y=right[0]
                if (b-a)%n>=4:result[(a%n,x,b%n,y,h)].add(phase)
    return {edge:s for edge,s in result.items() if len(s)==2}
