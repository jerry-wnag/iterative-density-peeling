"""CTCEHC third-party implementation behavior port; exact deterministic Prim replaces unavailable quitefastmst.
Reference: lukaszbrzozowski/msts, mst_clustering/CTCEHC/__init__.py blob 88774ae94e72d4580c01aa8e040baf0ae0155417 (BSD-3-Clause, 2023).
Preserve upstream stage-3 global closest merge when ANY edge passes constraint II.
K=1 is a fixed stopping lower bound, K=true is a privileged diagnostic. Neither guarantees exactly K clusters.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import time,io,hashlib,zipfile,sys
from pathlib import Path
import numpy as np, pandas as pd
import networkx as nx
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parents[1]

def tree(X):
    n=len(X); ds=cdist(X,X); used=np.zeros(n,bool); used[0]=1
    costs=ds[0].copy(); costs[0]=np.inf; parents=np.zeros(n,int); edges=[]
    for i in range(n-1):
        v=int(np.argmin(costs)); w=float(costs[v]); u=int(parents[v]); edges.append((min(u,v),max(u,v),w));used[v]=1
        b=(~used)&(ds[v]<costs); costs[b]=ds[v,b]; parents[b]=v;costs[used]=np.inf
    adj=[[] for _ in range(n)]
    for u,v,w in sorted(edges,key=lambda e:(e[2],e[0],e[1])):adj[u].append((v,w));adj[v].append((u,w))
    edges=[(u,v,w) for u,nb in enumerate(adj) for v,w in nb if u<v]
    return adj,edges

def prelim(adj):
    n=len(adj); labels=np.full(n,-1,dtype=int); nearest=[min((w for v,w in a),default=0.) for a in adj]; k=0
    for u in sorted(range(n),key=lambda i:-len(adj[i])):
        if labels[u]>=0:continue
        labels[u]=k; stack=[(u,v,w) for v,w in reversed(adj[u])]
        while stack:
            p,v,w=stack.pop()
            if labels[v]>=0 or w!=nearest[v]:continue
            labels[v]=k;stack.extend((v,a,z) for a,z in reversed(adj[v]))
        k+=1
    return labels

def ctcehc(adj,edges,start,K):
    n=len(adj); labels=start.copy(); T=nx.Graph();T.add_nodes_from(range(n));T.add_weighted_edges_from(sorted(edges,key=lambda e:(e[2],e[0],e[1]))); clusters={int(k):set(np.flatnonzero(labels==k).tolist()) for k in np.unique(labels)}
    def stats(members):
        root=min(members); order=[root]; parent={root:-1}; maxw=0.
        for u in order:
            for v,w in adj[u]:
                if v in members and v!=parent[u]:parent[v]=u;order.append(v);maxw=max(maxw,w)
        sz={u:1 for u in order}
        for u in reversed(order[1:]):sz[parent[u]]+=sz[u]
        centroids=set(u for u in order if max([len(order)-sz[u]]+[sz[v] for v,w in adj[u] if parent.get(v)==u])<=len(order)/2)
        centroid=next(u for u in T.subgraph(np.asarray(sorted(members),dtype=int)) if u in centroids)
        prev={centroid:(-1,0.)}; stack=[centroid]
        for u in stack:
            for v,w in adj[u]:
                if v in members and v not in prev:prev[v]=(u,w);stack.append(v)
        return maxw,prev
    stat={k:stats(v) for k,v in clusters.items()}
    # Each cross-cluster pair has one edge. Keep source edge iteration order.
    def contracted():
        g={}; boundary={}
        for u,v,w in edges:
            a,b=int(labels[u]),int(labels[v])
            if a==b:continue
            g.setdefault(a,[]).append(b);g.setdefault(b,[]).append(a);boundary[a,b]=(u,v,w);boundary[b,a]=(v,u,w)
        return g,boundary
    def length(a,b,boundary):
        u,v,w=boundary[a,b]; path_a=[]; path_b=[]; pa=stat[a][1];pb=stat[b][1]
        while pa[u][0]!=-1: u,weight=pa[u];path_a.append(weight)
        while pb[v][0]!=-1: v,weight=pb[v];path_b.append(weight)
        return sum(list(reversed(path_a))+[w]+path_b)
    def merge(a,b):
        labels[list(clusters[b])]=a;clusters[a]|=clusters.pop(b);stat.pop(b);stat[a]=stats(clusters[a])
    threshold=np.sqrt(n)
    while len(clusters)>K:
        a=min(clusters,key=lambda i:(len(clusters[i]),i))
        if len(clusters[a])>threshold:break
        g,bd=contracted();adjacent=sorted(g[a],key=lambda b:length(b,a,bd)); b=next((b for b in adjacent if bd[a,b][2]<=stat[a][0]+stat[b][0]),adjacent[0]);merge(a,b)
    # Upstream __tidy renumbers in ascending order; relative numeric order unchanged.
    while len(clusters)>K:
        g,bd=contracted(); pairs=[]; seen=set()
        for a,nb in g.items():
            seen.add(a);pairs.extend((a,b) for b in nb if b not in seen)
        if not any(bd[a,b][2]<=min(stat[a][0],stat[b][0]) for a,b in pairs):break
        a,b=min(pairs,key=lambda ab:length(*ab,bd));merge(a,b)
    return np.unique(labels,return_inverse=True)[1]

def metrics(y,p):
    a,yi,c=np.unique(y,return_inverse=True,return_counts=True);b,pi,d=np.unique(p,return_inverse=True,return_counts=True)
    h=np.bincount(yi*len(b)+pi,minlength=len(a)*len(b)).reshape(len(a),len(b)); q=h/(c[:,None]+d[None,:]-h);i,j=linear_sum_assignment(q,maximize=True);m=np.zeros(len(a));m[i]=q[i,j]
    return dict(ari=adjusted_rand_score(y,p),rare_iou=m[c==c.min()].mean(),macro_iou=m.mean(),rare_full=int(np.all(m[c==c.min()]==1)),exact=int(len(a)==len(b) and np.all(m==1)),clusters=len(b),coverage=1.)

def jobs():
    sel=pd.read_csv(ROOT/'support/grid_per_case.csv').query('method=="IDP" and config=="archive"').set_index('case').group.to_dict()
    for path,group in [('lidar/inputs/rings.zip',None),('lidar/inputs/deformed_shells.zip','shell'),('lidar/inputs/scans.zip','lidar12'),('lidar/fresh/inputs.zip','lidar8'),('support/fixtures.zip',None)]:
        p=ROOT/path
        with zipfile.ZipFile(p) as z:
            for m in z.namelist():
                if not m.endswith('.npz'):continue
                case=Path(m).stem;g=group or sel.get(case)
                if g is None or ('fixtures' in path and g not in ('single','cd4cd8')):continue
                yield (p,m,g,case)
    for p in sorted((ROOT/'flow/external/cases').glob('*.npz')):
        yield (p,None,'external_'+p.stem.split('__')[-1],p.stem)

def one(job):
    p,m,g,case=job;raw=zipfile.ZipFile(p).read(m) if m else p.read_bytes(); data=np.load(io.BytesIO(raw),allow_pickle=False);X=data['X'];y=data['truth' if 'truth' in data.files else 'y'];k=len(np.unique(y));t=time.perf_counter();adj,e=tree(X);start=prelim(adj);msec=(time.perf_counter()-t)*1e3; rows=[];pred={}
    for mode,K in [('known_K',k),('fixed_K1',1)]:
        t=time.perf_counter();lab=ctcehc(adj,e,start,K);dt=msec+(time.perf_counter()-t)*1e3;pred[mode]=lab;rows.append(dict(case=case,group=g,n=len(y),k_true=k,K=K,mode=mode,input_sha256=hashlib.sha256(raw).hexdigest(),pred_sha256=hashlib.sha256(lab.astype('<i8').tobytes()).hexdigest(),time_ms=dt,**metrics(y,lab)))
    return rows,pred

if __name__=='__main__':
    out=Path(__file__).parent/'results';out.mkdir(exist_ok=True);js=list(jobs());print('JOBS',len(js),flush=True)
    import csv
    pred={};n=0
    with (out/'scores.csv').open('w',newline='') as f,ProcessPoolExecutor(max_workers=4) as ex:
        for rows,labs in ex.map(one,js,chunksize=1):
            if n==0:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader()
            w.writerows(rows);f.flush()
            for mode,lab in labs.items():pred[rows[0]['case']+'__'+mode]=lab
            n+=1
            if n%20==0:print(n,flush=True);np.savez_compressed(out/'predictions.npz',**pred)
    np.savez_compressed(out/'predictions.npz',**pred)
    print('DONE',n,flush=True)
