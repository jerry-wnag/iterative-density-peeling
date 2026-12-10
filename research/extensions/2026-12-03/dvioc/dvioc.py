"""Independent reconstruction of Li et al. 2025 DVIOC (not author code).
Sections 2,3, Algorithm 1. Explicit choices for unspecified steps are passed via variant.
No truth or cluster count enters fit.
"""
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.sparse import csr_matrix
from numba import njit

@njit(cache=True)
def delta_calc(D, rho, order):
    n=len(rho); d=np.zeros(n)
    for p in range(n):
        i=order[p]; val=np.inf
        for q in range(p):
            j=order[q]
            if rho[j]>rho[i] and D[i,j]<val: val=D[i,j]
        if np.isinf(val): val=np.max(D[i])
        d[i]=val
    return d

@njit(cache=True)
def propagate(nb,weight,labels,nc):
    # Eq.12: maintain exact incoming contributions from neighbors that now have a label.
    n,k=nb.shape
    U=np.zeros((n,nc)); reverse_count=np.zeros(n,np.int64)
    for i in range(n):
        for s in range(k):
            j=nb[i,s];reverse_count[j]+=1
            if labels[i]<0 and labels[j]>=0:U[i,labels[j]]+=weight[i,s]
    off=np.zeros(n+1,np.int64)
    for j in range(n):off[j+1]=off[j]+reverse_count[j]
    fill=off[:-1].copy(); rev_i=np.empty(n*k,np.int64);rev_s=np.empty(n*k,np.int64)
    for i in range(n):
        for s in range(k):
            j=nb[i,s]; t=fill[j]; rev_i[t]=i;rev_s[t]=s;fill[j]+=1
    best=np.zeros(n); cls=np.full(n,-1,np.int64)
    for i in range(n):
        if labels[i]<0:
            c=np.argmax(U[i]);best[i]=U[i,c];cls[i]=c
    while True:
        p=np.argmax(best)
        if best[p]<=0:break
        c=cls[p];labels[p]=c;best[p]=0
        for t in range(off[p],off[p+1]):
            i=rev_i[t];s=rev_s[t]
            if labels[i]>=0:continue
            U[i,c]+=weight[i,s]
            if U[i,c]>best[i] or (U[i,c]==best[i] and c<cls[i]):best[i]=U[i,c];cls[i]=c
    return labels

class Prepared:
    def __init__(self,X,scale='minmax',kmax=20):
        X=np.asarray(X,dtype=float)
        if scale=='minmax':
            span=np.ptp(X,axis=0);X=(X-X.min(axis=0))/np.where(span>0,span,1.)
        self.X=X; self.D=cdist(X,X); n=len(X); self.n=n
        tri=self.D[np.triu_indices(n,1)]; self.dc=float(np.quantile(tri,.01));self.mean_d=float(tri.mean());self.zero_dc=(self.dc<=0)
        self.dc_eff=max(self.dc,1e-12*max(self.mean_d,1.))
        a=self.D/self.dc_eff
        np.square(a,out=a);np.negative(a,out=a);np.exp(a,out=a);np.fill_diagonal(a,0.)
        self.gauss=a.sum(axis=1);self.count=(self.D<self.dc_eff).sum(axis=1).astype(float)
        self.floor=1e-12; self.gauss=np.maximum(self.gauss,self.floor);self.count=np.maximum(self.count,1.)
        np.fill_diagonal(self.D,np.inf);self.nb=np.argsort(self.D,axis=1,kind='stable')[:,:min(kmax,n-1)].copy();np.fill_diagonal(self.D,0.)
        self.cache_knn={};self.cache_density={}
    def neighbors(self,k):
        k=min(k,self.n-1)
        if k in self.cache_knn:return self.cache_knn[k]
        nb=self.nb[:,:k];ds=np.take_along_axis(self.D,nb,1);eps=1e-12*max(self.mean_d,1.)
        kd=ds[:,-1];reach=np.maximum(ds,kd[nb]);lrd=1/np.maximum(reach.mean(axis=1),eps)
        lof=(lrd[nb]/lrd[:,None]).mean(axis=1);normal=lof<=lof.mean()
        den=np.maximum(ds.sum(axis=1),eps)
        W=(1/(1+ds))/den[:,None];sum_in=(1/(1+ds)/den[nb]).sum(axis=1)
        weights=W/np.maximum(ds,eps)/np.maximum(sum_in[nb],eps)
        self.cache_knn[k]=nb,ds,normal,weights
        return self.cache_knn[k]
    def representatives(self,lam,density,delta_source='adjusted'):
        key=(lam,density,delta_source)
        if key in self.cache_density:return self.cache_density[key]
        raw=self.gauss if density=='gauss' else self.count
        rho=raw+lam*(raw.max()-raw)/raw
        base=rho if delta_source=='adjusted' else raw
        order=np.argsort(-base,kind='stable')
        delta=delta_calc(self.D,base,order)*(1+(rho.max()-rho)/rho.max())
        rp=np.flatnonzero((rho>rho.mean())&(delta>self.dc))
        self.cache_density[key]=rho,rp
        return rho,rp
    def fit(self, gamma,lam,k,density='gauss',merge='component',init='nearest',delta_source='adjusted'):
        rho,rp=self.representatives(lam,density,delta_source);n=self.n;labels=np.full(n,-1,np.int64)
        if len(rp)==0:return labels,{'rp':0,'centers':0,'initial':0,'dc':self.dc,'zero_dc':int(self.zero_dc)}
        R=self.D[np.ix_(rp,rp)];hc=gamma*self.mean_d
        if merge=='component':
            nc,groups=connected_components(csr_matrix(R<hc),directed=False)
            centers=np.array([rp[np.flatnonzero(groups==g)[np.argmax(rho[rp[groups==g]])]] for g in range(nc)])
        elif merge=='greedy':
            groups=np.full(len(rp),-1,np.int64);centers=[]
            for i in np.argsort(-rho[rp],kind='stable'):
                if groups[i]>=0:continue
                c=len(centers);centers.append(rp[i]);groups[i]=c
                groups[(groups<0)&(R[i]<hc)]=c
            centers=np.array(centers);nc=len(centers)
        else:raise ValueError(merge)
        nb,ds,normal,weights=self.neighbors(k)
        if init=='nearest':
            labels[normal]=np.argmin(self.D[np.ix_(np.flatnonzero(normal),centers)],axis=1)
            labels[centers]=np.arange(nc)
        elif init in ('grow','grow_allrp'):
            seeds=centers if init=='grow' else rp
            seedlabels=np.arange(nc) if init=='grow' else groups
            allowed=normal.copy();allowed[seeds]=True
            row=np.repeat(np.arange(n),nb.shape[1]);col=nb.ravel();val=ds.ravel()
            mask=allowed[row]&allowed[col]; row=row[mask];col=col[mask];val=np.maximum(val[mask],1e-15)
            graph=csr_matrix((val,(row,col)),shape=(n,n));graph=graph.maximum(graph.T)
            dist,_,src=dijkstra(graph,directed=False,indices=seeds,min_only=True,return_predecessors=True)
            reach=np.isfinite(dist);lookup=np.full(n,-1,dtype=np.int64);lookup[seeds]=seedlabels
            labels[reach]=lookup[src[reach]];labels[seeds]=seedlabels
        else:raise ValueError(init)
        initial=int(np.sum(labels>=0));labels=propagate(nb,weights,labels,nc)
        return labels,dict(rp=len(rp),centers=nc,initial=initial,dc=self.dc,zero_dc=int(self.zero_dc))
