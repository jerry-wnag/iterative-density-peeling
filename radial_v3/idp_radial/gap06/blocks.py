"""Find runs of unambiguous columns whose union contains all measured ranks."""
def solve(rows,opts,links,k,limit,segment):
    n=len(rows)
    fixed=[next(iter(t)) if len(t)==1 else None for t in opts]
    # Do not use mutually incompatible columns as a shared boundary.
    for j,pairs in enumerate(links):
        if fixed[j-1] is not None and fixed[j] is not None:
            if any(fixed[j-1][u]!=fixed[j][v] for u,v in pairs):
                return [None]*n,opts,[(0,n,'inconsistent')]
    if None not in fixed:
        if len(set().union(*map(set,fixed)))!=k:return [None]*n,opts,[(0,n,'no_anchor')]
        return fixed,opts,[(0,n,'fixed')]
    anchors=[]
    for j,t in enumerate(fixed):
        if t is None or fixed[j-1] is not None:continue
        q=j;seen=set();end=None
        while fixed[q%n] is not None:
            seen.update(fixed[q%n])
            if end is None and len(seen)==k:end=q
            q+=1
        if end is not None:anchors.append((j,q-1,end))
    if not anchors:return fixed,opts,[(0,n,'no_block')]
    answer=fixed.copy(); audit=[]
    for idx,(left,a,_) in enumerate(anchors):
        next_left,_,b=anchors[(idx+1)%len(anchors)]
        if next_left<=a:
            next_left+=n;b+=n
        seed=[None]*k
        for j in range(left,a+1):
            for band,h in enumerate(fixed[j%n]):
                seed[h]=((j,band),None)
        assert None not in seed
        out,why=segment(rows,opts,links,a,b,k,limit,(tuple(seed),fixed[a%n]))
        audit.append((a,next_left,why))
        if out is not None:
            for j in range(a+1,next_left):
                answer[j%n]=out[j-a]
    return answer,opts,audit
