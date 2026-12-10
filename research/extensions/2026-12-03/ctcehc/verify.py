"""Independent NetworkX version of upstream decisions on the SAME substituted MST.
Checks accelerated port, not original quitefastmst tie handling or Ma author code.
"""
import io,zipfile,hashlib,sys,json
from pathlib import Path
import numpy as np, networkx as nx,pandas as pd
from sklearn.metrics import adjusted_rand_score
from compare import tree,prelim,ctcehc,jobs,metrics,ROOT

def direct(adj,edges,K):
    n=len(adj); T=nx.Graph();T.add_nodes_from(range(n));T.add_weighted_edges_from(sorted(edges,key=lambda e:(e[2],e[0],e[1])));lab=np.repeat(-1,n)
    k=0
    def dfs(u,v):
        if lab[v]!=-1 or T[u][v]['weight']!=min(T[v][w]['weight'] for w in T[v]):return
        lab[v]=lab[u]
        for w in T[v]:dfs(v,w)
    for u,d in sorted(T.degree,key=lambda x:x[1],reverse=True):
        if lab[u]>=0:continue
        lab[u]=k;k+=1
        for v in T[u]:dfs(u,v)
    start=lab.copy()
    def sub(a):return T.subgraph(np.flatnonzero(lab==a))
    def centroid(s):
        for v in s:
            if all(len(c)<=len(s)/2 for c in nx.connected_components(nx.restricted_view(s,[v],[]))):return v
    def dist(a,b):
        p=nx.shortest_path(T,centroid(sub(a)),centroid(sub(b)),weight='weight');return sum(T[u][v]['weight'] for u,v in zip(p[:-1],p[1:]))
    def contract():
        g=nx.Graph()
        for u,v in T.edges:
            if lab[u]!=lab[v]:g.add_edge(lab[u],lab[v],weight=T[u][v]['weight'])
        return g
    def maxw(a):return max(nx.get_edge_attributes(sub(a),'weight').values(),default=0)
    clusters,cnt=np.unique(lab,return_counts=True)
    while np.any(cnt<=np.sqrt(n)) and len(clusters)>K:
        a=clusters[np.argmin(cnt)];g=contract();neigh=sorted(g[a],key=lambda b:dist(a,b));b=next((b for b in neigh if g[a][b]['weight']<=maxw(a)+maxw(b)),neigh[0]);lab[lab==b]=a;clusters,cnt=np.unique(lab,return_counts=True)
    lab=np.unique(lab,return_inverse=True)[1]
    while len(np.unique(lab))>K:
        g=contract()
        if not any(g[a][b]['weight']<=min(maxw(a),maxw(b)) for a,b in g.edges):break
        a,b=min(g.edges,key=lambda p:dist(*p));lab[lab==b]=a
    return np.unique(lab,return_inverse=True)[1],start

if __name__=='__main__':
    # predetermined first per group with small n; one ring per regular/iid if <= 900; reference expensive
    js=list(jobs()); selected=[]; picked=set()
    for p,m,g,case in js:
        if g not in ('regular','iid','shell','single'):continue
        raw=zipfile.ZipFile(p).read(m) if m else p.read_bytes(); data=np.load(io.BytesIO(raw));n=len(data['X'])
        if g in picked:continue
        if g=='single' and n>80:continue
        if g=='shell' and n>400:continue
        picked.add(g);selected.append((p,m,g,case))
    rows=[]
    for p,m,g,case in selected:
        raw=zipfile.ZipFile(p).read(m); data=np.load(io.BytesIO(raw));X=data['X'];y=data['truth' if 'truth' in data.files else 'y'];adj,e=tree(X);s=prelim(adj)
        K=len(np.unique(y));p=ctcehc(adj,e,s,K);q,s2=direct(adj,e,K);r=dict(case=case,group=g,n=len(y),K=K,prelim_equal=bool(np.array_equal(s,s2)),exact_numeric_equal=bool(np.array_equal(p,q)),partition_equal=bool(adjusted_rand_score(p,q)==1.));rows.append(r);print(r,flush=True)
    (Path(__file__).parent/'results'/'reference_audit.json').write_text(json.dumps(rows,indent=2));
