import numpy as np
from .plugin import inherit
def minimum_count(sector,r,eps):
    # 128 columns, externally numbered 1..128.
    j=np.asarray(sector);r=np.asarray(r,float)
    if not (j.shape==r.shape and j.ndim==1 and len(j) and np.all((j>=1)&(j<=128)&(j==np.floor(j))) and np.all(np.isfinite(r)&(r>=0))):raise ValueError('Invalid input')
    rows=[[]for _ in range(128)]
    for i in np.lexsort((r,j)):
        row=rows[int(j[i])-1];e=eps[int(j[i])-1]
        a=float(r[i])
        if row and row[-1][1]+1e-12>=a-e:row[-1][1]=a+e
        else: row.append([a-e,a+e])
    first=np.cumsum([0]+list(map(len,rows))).tolist()
    parent=list(range(first[-1]))
    def find(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for v,pairs in enumerate(inherit(rows)):
        for a,b in pairs:
            x,y=rows[v-1][a],rows[v][b]
            if max(x[0],y[0])<=min(x[1],y[1]):
                parent[find(first[(v-1)%128]+a)]=find(first[v]+b)
    roots={find(i) for i in range(len(parent))}
    edges={a:{}for a in roots}; into=dict.fromkeys(roots,0)
    for j,row in enumerate(rows):
        ids=[find(first[j]+u) for u in range(len(row))]
        for a,b in zip(ids,ids[1:]):
            if b not in edges[a]:
                edges[a][b]=j+1;into[b]+=1
    queue=[a for a in roots if not into[a]];length=dict.fromkeys(roots,1);prev={}
    for a in queue:
        for b,col in edges[a].items():
            if length[b]<length[a]+1:
                length[b]=length[a]+1;prev[b]=(a,col)
            into[b]-=1
            if into[b]==0:queue.append(b)
    base=max(map(len,rows))
    if len(queue)!=len(roots):return base,None,len(roots),[]
    z=max(length,key=length.get);k=length[z];w=[]
    while z in prev:
        z,col=prev[z];w.append(col)
    return base,k,len(roots),w[::-1]
if __name__=='__main__':
    import sys
    print(minimum_count(*np.loadtxt(sys.argv[1],delimiter=',',skiprows=1).T)[1])
