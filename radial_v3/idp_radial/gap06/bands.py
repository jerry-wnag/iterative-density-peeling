"""Local radial endpoint transfer. No ground truth or overlap sectors."""
from dataclasses import dataclass
from math import inf
import numpy as np
N=128
@dataclass(frozen=True)
class Band:
    low:float
    high:float
    ids:tuple
    @property
    def mid(self):return .5*(self.low+self.high)

def split(ids,r,eps):
    row=[]
    for i in sorted(ids,key=r.__getitem__):
        x=float(r[i])
        if not row or x-eps>row[-1][1]+1e-12:
            row.append([x-eps,x+eps,[i]])
        else:
            row[-1][1]=x+eps
            row[-1][2].append(i)
    return tuple(Band(l,h,tuple(v)) for l,h,v in row)

