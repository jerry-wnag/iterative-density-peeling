"""IDP-0.6 adaptive band experiment, NumPy only."""
import numpy as np
from .bound import widths
from .early import predict as _predict
from .plugin import Slot,Plan
from .bands import Band
__version__='0.6-adaptive-experiment'
def predict(sector,radii,k=None,*,max_states=50000,shape=0,parent_check=False):
    x=np.asarray(sector);raw=np.asarray(radii,float)
    if not (x.ndim==1 and len(x) and x.shape==raw.shape and np.all((x>=1)&(x<=128)&(np.floor(x)==x)) and np.all(np.isfinite(raw)&(raw>=0))):
        raise ValueError('Expected 1..128 sectors and nonnegative finite radii')
    unit=float(np.max(raw)) or 1.
    r=np.round(raw/unit,12)
    eps,support=widths(x.astype(int)-1,r,k)
    z=_predict(x,r,k,max_states=max_states,shape=shape,parent_check=parent_check,eps=eps)
    z['audit'].update(halfwidth=eps*unit,calibration_size=support,unit=unit)
    if z['plan'] is not None:
        def scale(u):return None if u is None else u*unit
        z['parts']=tuple(tuple(tuple(Band(b.low*unit,b.high*unit,b.ids) for b in bands) for bands in row) for row in z['parts'])
        z['plan']=Plan(tuple(tuple(Slot(s.kind,scale(s.low),scale(s.high),scale(s.line),s.ends,s.trace) for s in row) for row in z['plan'].slots),z['plan'].parents)
        z['virtual']={i:v*unit for i,v in z['virtual'].items()}
    return z
def run(t,r,n=128,k=None,*,parent_check=False,shape=0,max_states=50000):
    if n!=128: raise ValueError('Expected 128 sectors')
    t=np.asarray(t,float)
    return predict(1+np.floor((t%1)*128).astype(int),r,k,shape=shape,parent_check=parent_check,max_states=max_states)
