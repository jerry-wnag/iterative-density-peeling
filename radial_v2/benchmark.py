"""Reproduce the 120 additional synthetic five-layer cases with fixed seeds."""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.special import comb

from radial_virtual import fit_polar

def draw(g,kind,m):
    a=g.uniform(0,6.28);rows=[]
    for k in range(m):
        N=g.integers(105,240) if kind!=3 else g.integers(25,60)
        t=2*np.pi*(np.arange(N)+g.random(N))/N
        t+=.47*np.sin(t+a+k)
        if kind in (1,4,5):t=t[np.cos(t-a-1.7*k)<np.cos([0,.39,0,0,.8,.46][kind])]
        r=1.1+k*2.25/(m-1)+.28*np.cos(3*t+a)+.14*np.sin(5*t+k*.35)
        x=r*np.cos(t);y=r*np.sin(t)
        if kind in [2,5]:x+=1.05*np.sin(y*1.7)
        if kind==4:y*=.61
        if kind==0:y+=.35*np.cos(2.4*x)
        rows.extend(np.c_[np.c_[x,y]+g.normal(0,.049 if kind!=3 else .075,(len(x),2)),np.full(len(x),k)])
    X=g.permutation(rows);X[:,:2]*=4.1/np.linalg.norm(X[:,:2],axis=1).max()
    return np.asarray([[float(np.arctan2(y,x)/(2*np.pi)%1),float(np.hypot(x,y)),int(k)] for x,y,k in X])


def evaluate(case):
    family, replicate = case
    rng = np.random.default_rng(2027040100 + family * 100 + replicate)
    t, r, truth = draw(rng, family, 5).T
    predicted = fit_polar(t, r).labels
    y = truth.astype(int)
    matrix = np.bincount(5*y + predicted - 1, minlength=25).reshape(5, 5)
    correct = matrix[linear_sum_assignment(-matrix)].sum()
    together = comb(matrix, 2).sum()
    a = comb(matrix.sum(axis=0), 2).sum()
    b = comb(matrix.sum(axis=1), 2).sum()
    expected = a * b / comb(len(y), 2)
    ari = (together - expected) / ((a + b) / 2 - expected)
    return len(y), correct, np.sum(predicted == y+1), ari


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    cases = [(i,j) for i in range(6) for j in range(20)]
    with ProcessPoolExecutor(args.workers) as pool:
        n, correct, ordered, ari = np.asarray(list(pool.map(evaluate, cases))).T
    print(f'Cases {len(cases)}, points {n.sum():.0f}, matched {correct.sum():.0f}')
    print(f'Pooled ACC {correct.sum()/n.sum():.6%}, mean ARI {ari.mean():.6f}')
    print(f'Ordered layer accuracy, macro {(ordered/n).mean():.6%}')
