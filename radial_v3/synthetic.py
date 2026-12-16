import numpy as np

def draw(g,kind,m):
    if not isinstance(g, np.random.Generator):
        g=np.random.default_rng(g)
    a=g.uniform(0,6.28);rows=[]
    for k in range(m):
        N=g.integers(105,240) if kind!=3 else g.integers(25,60)
        t=2*np.pi*(np.arange(N)+g.random(N))/N
        t+=.47*np.sin(t+a+k)
        if kind in (1,4,5):t=t[np.cos(t-a-1.7*k)<np.cos([0,.39,0,0,.8,.46][kind])]
        r=1.1+k*2.25/max(m-1,1)+.28*np.cos(3*t+a)+.14*np.sin(5*t+k*.35)
        x=r*np.cos(t);y=r*np.sin(t)
        if kind in [2,5]:x+=1.05*np.sin(y*1.7)
        if kind==4:y*=.61
        if kind==0:y+=.35*np.cos(2.4*x)
        rows.extend(np.c_[np.c_[x,y]+g.normal(0,.049 if kind!=3 else .075,(len(x),2)),np.full(len(x),k)])
    X=g.permutation(rows);X[:,:2]*=4.1/np.linalg.norm(X[:,:2],axis=1).max()
    t,r,y=np.array([[float(np.arctan2(y,x)/(2*np.pi)%1),float(np.hypot(x,y)),int(k)] for x,y,k in X]).T
    return t,r,y.astype(int)+1
