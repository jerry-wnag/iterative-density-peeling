"""G2 for regular arc-length samples. See docs/g2/README.md for failure cases."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def allowed(X, d, i):
    """Estimate the short-step band for the current peel, using coordinates only."""
    scale = d[:, 1]
    q = np.quantile(scale, 0.05)
    h = np.quantile(scale[scale <= q * 1.08], 0.7)
    eps = 0.005
    near = d <= h * (1 + eps)
    # Only lock a unique pair within the spacing band and above 135 degrees.
    close = near & (d >= h * (1 - eps))
    v = (X[i] - X[:, None]) / d[:, :, None]
    a, b = np.triu_indices(d.shape[1], 1)
    compatible = close[:, a] & close[:, b] & ((v[:, a] * v[:, b]).sum(2) < -np.sqrt(0.5))
    rows = np.flatnonzero(compatible.sum(1) == 1)
    sel = compatible[rows].argmax(1)
    near[rows] = False
    near[rows, a[sel]] = True
    near[rows, b[sel]] = True
    # Enforce reciprocity and prune vertices outside the graph 2-core.
    ptr = np.arange(len(X))[:, None]
    rev = i[i] == ptr[:, :, None]
    revix = rev.argmax(2)
    near &= rev.any(2) & near[i, revix]
    while True:
        ok = near.sum(1) >= 2
        new = near & ok[:, None] & ok[i]
        if np.array_equal(new, near):
            break
        near = new
    return near

def pairs(X, mode, k=6, w=1):
    d, i = cKDTree(X).query(X, k=k + 1)
    d = d[:, 1:]
    i = i[:, 1:]
    v = (X[i] - X[:, None]) / d[:, :, None]
    a, b = np.triu_indices(k, 1)
    ok = np.ones(d.shape, bool) if mode == 'base' else allowed(X, d, i)
    row, col = np.nonzero(ok[:, a] & ok[:, b])
    left, right = (a[col], b[col])
    val = np.full((len(X), len(a)), np.inf)
    val[row, col] = (d[row, left] + d[row, right]) * (1 + w * (1 + (v[row, left] * v[row, right]).sum(1)))
    j = val.argmin(1)
    p = i[np.arange(len(X))[:, None], np.c_[a[j], b[j]]]
    valid = np.isfinite(val.min(1))
    p = p[valid]
    G = csr_matrix((np.ones(p.size), (np.repeat(np.where(valid)[0], 2), p.ravel())), shape=(len(X), len(X)))
    return (G.minimum(G.T), ok, i)

def paths(G):
    h, lab = connected_components(G, directed=False)
    for j in np.unique(lab[np.diff(G.indptr) > 0]):
        members = np.where(lab == j)[0]
        ind = members[np.argmin(np.diff(G.indptr)[members])]
        out = [ind]
        while True:
            i = out[-1]
            temp = [x for x in G.indices[G.indptr[i]:G.indptr[i + 1]] if x != out[0] and (len(out) == 1 or x != out[-2])]
            if not temp:
                break
            out.append(temp[0])
        yield (np.array(out), G.indptr[ind + 1] - G.indptr[ind] == 2)

def repair(X, G, idx, log, ok, nbr):
    n = len(X)
    i = np.repeat(np.arange(n), nbr.shape[1])
    j = nbr.ravel()
    mask = ok.ravel() & (i < j) & np.any(nbr[j] == i[:, None], 1)
    i, j = (i[mask], j[mask])
    while True:
        if not len(i):
            break
        deg = np.diff(G.indptr)
        good = (deg[i] < 2) & (deg[j] < 2) & (np.asarray(G[i, j]).ravel() == 0)
        i, j = (i[good], j[good])
        if not len(i):
            break
        v = X[j] - X[i]
        d = np.linalg.norm(v, axis=1)
        v /= d[:, None]
        u = G @ X - X * deg[:, None]
        u /= np.where(deg == 1, np.linalg.norm(u, axis=1), 1)[:, None]
        cost = d * (1 + deg[i] + deg[j] + ((u[i] - u[j]) * v).sum(1))
        best = np.full(n, np.inf)
        np.minimum.at(best, i, cost)
        np.minimum.at(best, j, cost)
        pick = (cost == best[i]) & (cost == best[j])
        if log is not None:
            log.append((1, idx[i[pick]], idx[j[pick]]))
        add = csr_matrix((np.ones(pick.sum()), (i[pick], j[pick])), shape=G.shape)
        G = G + add + add.T
        if np.max(np.diff(G.indptr)) > 2:
            raise ValueError('tie')
    return G

def solve(xy, mode='guard', log=None):
    """Return cycles of input indices. Origin must be inside all true contours.
    Use regular, equally spaced samples along each contour. Optional log
    records original indices by stage (2 eligible, 0 mutual, 1 repair).
    """
    xy = np.asarray(xy, float)
    if xy.ndim != 2 or xy.shape[1] != 2 or (not np.isfinite(xy).all()):
        raise ValueError('Expected finite (n, 2) points')
    if len(np.unique(xy, axis=0)) != len(xy) or (xy == 0).all(axis=1).any():
        raise ValueError('Expected distinct points away from the origin')
    t = np.arctan2(-xy[:, 1], xy[:, 0]) % (2 * np.pi)
    r = np.hypot(*xy.T)
    if mode not in ('base', 'guard'):
        raise ValueError('mode')
    X = np.c_[np.cos(t) * r, np.sin(t) * r]
    idx = np.arange(len(t))
    cycles = []
    while len(idx) >= 3:
        g, ok, nbr = pairs(X[idx], mode, min(6, len(idx) - 1))
        if log is not None:
            u, v = np.nonzero(ok)
            log.append((2, idx[u], idx[nbr[u, v]]))
            i, j = g.nonzero()
            k = i < j
            log.append((0, idx[i[k]], idx[j[k]]))
        g = repair(X[idx], g, idx, log, ok, nbr)
        more = []
        for a, c in paths(g):
            if not c:
                continue
            z = idx[a]
            w = np.angle(np.exp(1j * np.diff(t[np.r_[z, z[0]]]))).sum() / (2 * np.pi)
            if abs(round(w)) == 1:
                more.append(z if w > 0 else z[::-1])
        if not more:
            break
        cycles.extend(more)
        idx = np.setdiff1d(idx, np.concatenate(more))
    return cycles

def contours(xy, center=(0., 0.)):
    """Return complete rings ordered by absolute polygon area."""
    points = np.asarray(xy, dtype=float)
    center = np.asarray(center, dtype=float)
    if center.shape != (2,) or points.ndim != 2 or points.shape[1] != 2:
        raise ValueError("Expected (n, 2) points and a two-coordinate center")
    points = points - center

    def area(ids):
        x, y = points[ids].T
        return abs((x * np.roll(y, -1) - y * np.roll(x, -1)).sum())

    return sorted(solve(points), key=area)


def predict(xy, center=(0., 0.)):
    """Label by increasing ring area, using zero for unresolved samples."""
    labels = np.zeros(len(xy), dtype=int)
    for label, ring in enumerate(contours(xy, center), 1):
        labels[ring] = label
    return labels
