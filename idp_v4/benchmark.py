"""Run the fixed six-family comparison. Ground truth is used only for scoring."""
from functools import lru_cache
import numpy as np
from . import contours
T=np.linspace(0,np.pi*2,16385)
def shape(f,j,t):
 R=1+.39*(j-1);c=np.cos(t);s=np.sin(t)
 x=R*c;y=R*s
 if f==1:x+=1.82*np.sin(1.98*y)
 if f==2:x+=2.1*(1-np.cos(1.75*y))
 if f==3:
  r=R*(1+.24*np.cos(3*t))
  x=r*np.cos(t+.95*r);y=r*np.sin(t+.95*r)
 if f==4:
  r=R/np.maximum(abs(c),abs(s));x=r*c;y=r*s
  x+=1.95*np.sin(1.8*y)
 if f==5:
  x+=2.25*2/np.pi*np.arcsin(np.sin(1.66*y))
 if f==6:
  x+=1.42*np.sin(2.0*y);y+=.85*np.sin(1.88*x)
 return np.stack([x,y],axis=-1)
@lru_cache(None)
def arc(f,j,K):
 R=1+j*3.12/(K-1)
 if f<7:X=shape(f,1+(R-1)/.39,T)
 else:
  x=R*np.cos(T);y=R*np.sin(T)
  if f==7:x*=2.3
  if f==8:y+=1.5*np.sin(2.2*x+.6);x+=.67*np.sin(1.4*y+.25)
  if f==9:
   a=1+.3*np.sin(5*T+.2);x*=a;y*=a
  X=np.c_[x,y]
 d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]
 return d/d[-1],X
def generate(f,s,K=9,m=154,N=600,sample='std',shift=False):
 k=[0,(K-1)//2,min(K-2,K//2+1),K-1][s%4]
 params=[];xx=[];qs=[];y=[]
 for j in range(K):
  a,X=arc(f,j,K);n=m if j==k else N
  rng=np.random.default_rng([829341,f,s,j]);u=rng.random(n)
  q={'regular':(np.arange(n)+u[0])/n,'std':(np.arange(n)+.18+.64*u)/n,'jitter':(np.arange(n)+u)/n,'iid':np.sort(u)}[sample]
  params.append(q)
  xx.append(np.stack([np.interp(q,a,v) for v in X.T],axis=1))
  qs.append(np.arange(len(y),len(y)+n));y.extend([j]*n)
 X=np.vstack(xx);y=np.array(y);p=np.random.default_rng([40417,f,s]).permutation(len(y))
 origin=np.array([.08,-.06]) if shift else np.zeros(2)
 return X[p],y[p],k,origin,X,qs,np.concatenate(params)[p]

def evaluate(job):
    f, case, seed = job
    options = {'standard': {}, 'jitter': dict(sample='jitter'),
               'small': dict(N=300, m=77), 'iid': dict(sample='iid')}
    xy, y, rare, _, _, _, q = generate(f, seed, **options[case])
    rings = contours(xy)
    nxt = np.empty(len(xy), int)
    for j in range(9):
        ids = np.flatnonzero(y == j)
        ids = ids[np.argsort(q[ids])]
        nxt[ids] = np.roll(ids, -1)
    i = np.concatenate(rings) if rings else np.empty(0, int)
    j = np.concatenate([np.roll(a, 1) for a in rings]) if rings else i
    hit = (nxt[i] == j) | (nxt[j] == i)
    cross = y[i] != y[j]
    return (f, case, seed, len(rings), len(i), hit.sum(), (hit & (y[i] == rare)).sum(),
            cross.sum(), (~hit & ~cross).sum(), int(hit.sum() == len(xy)))


if __name__ == '__main__':
    from multiprocessing import Pool
    import csv
    import sys
    jobs = [(f, c, s) for f in (1, 2, 3, 5, 6, 8)
            for c in ('standard', 'jitter', 'small', 'iid') for s in range(24)]
    writer = csv.writer(sys.stdout)
    writer.writerow('f case seed rings edges hit rhit cross skip perfect'.split())
    with Pool(4) as pool:
        writer.writerows(pool.map(evaluate, jobs))
