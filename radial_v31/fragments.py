"""Overlapping local identity windows. build() does not take K."""

from collections import Counter

import numpy as np
from scipy.interpolate import BSpline
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform


def windows(t, r, n=32, width=3, f=1.0):
    a = 2 * np.pi * t
    X = r[:, None] * np.c_[np.cos(a), np.sin(a)]
    dist, nb = cKDTree(X).query(X, k=9)
    h = np.median(dist[:, 2])
    # Local feature size from the first few measured neighbours. Account for sparse outer arcs.
    scale = np.clip(dist[:, 4] / 1.65, 0.72 * h, 1.9 * h)
    # Local principal axis and anisotropy.
    xx = X[nb[:, :7]]
    xx -= xx.mean(1, keepdims=True)
    ev, rot = np.linalg.eigh(xx.transpose(0, 2, 1) @ xx)
    normal = rot[:, :, 0]
    strength = (ev[:, 1] - ev[:, 0]) / (ev[:, 1] + ev[:, 0] + 1e-16)
    part = np.floor((t % 1) * n).astype(int)
    local = []
    for j in range(n):
        ids = np.flatnonzero((part - j + width // 2) % n < width)
        if not len(ids):
            local.append([])
            continue
        W = X[ids]
        q = scale[ids]
        d = squareform(pdist(W))
        u, v = np.where(np.triu(d <= f * 1.75 * np.sqrt(q[:, None] * q), 1))
        x, y = ids[u], ids[v]
        delta = X[x] - X[y]
        penalty = (
            np.abs((normal[x] * delta).sum(1)) * strength[x]
            + np.abs((normal[y] * delta).sum(1)) * strength[y]
        ) / 2
        # Cut across persistent local voids. Give little weight to normal direction at an isotropic tip.
        cost = (d[u, v] + 1.6 * penalty) / np.sqrt(scale[x] * scale[y])
        good = cost <= f * 1.7
        mat = csr_matrix((np.ones(sum(good)), (u[good], v[good])), shape=d.shape)
        k, lab = connected_components(mat, directed=False)
        local.append(
            sorted([ids[lab == i] for i in range(k)], key=lambda g: np.median(r[g]))
        )
    return local


def resolve(local, t):
    n = len(local)
    groups = [g for row in local for g in row]
    geo = np.full((n, len(t)), -1, int)
    key = []
    for j, row in enumerate(local):
        for i, g in enumerate(row):
            geo[j, g] = len(key)
            key.append((j, i))
    parent = list(range(len(key)))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    occupied = [1 << j for j, _ in key]
    edges = []
    audit = []
    for j in range(n):
        k = (j + 1) % n
        a, b = geo[j], geo[k]
        both = (a >= 0) & (b >= 0)
        M = Counter(zip(a[both].tolist(), b[both].tolist()))
        c = Counter(a[both].tolist())
        d = Counter(b[both].tolist())
        for (i, l), hits in M.items():
            if 2 * hits > max(c[i], d[l]):
                edges.append((-hits * 2 / (c[i] + d[l]), -hits, i, l))
            else:
                audit.append((i, l, hits, "ambiguous"))
    for _, neg, i, l in sorted(edges):
        x, y = root(i), root(l)
        if x == y:
            audit.append((i, l, -neg, "cycle"))
        elif occupied[x] & occupied[y]:
            audit.append((i, l, -neg, "conflict"))
        else:
            parent[y] = x
            occupied[x] |= occupied[y]
            audit.append((i, l, -neg, "join"))
    mapped = np.array([root(i) for i in parent])
    assigned = []
    for i in range(len(t)):
        v = geo[:, i]
        ids = mapped[v[v >= 0]]
        votes = Counter(ids).most_common()
        winner = (
            votes[0][0]
            if 2 * votes[0][1] > len(ids)
            else mapped[geo[int(t[i] % 1 * n), i]]
        )
        assigned.append(winner)
    keys, c = np.unique(assigned, return_inverse=True)
    return c, dict(key=key, groups=groups, audit=audit, mapped=mapped, roots=keys)


def build(t, r, **kw):
    return resolve(windows(t, r, **kw), t)


def register(t, r, c, directions=12, knots=11):
    # optional label-based common shear estimate. No known parameters or orientation.
    a = 2 * np.pi * t
    scale = np.quantile(r, 0.97)
    x = r * np.cos(a) / scale
    y = r * np.sin(a) / scale
    M = c.max() + 1
    count = np.bincount(c)
    L = csr_matrix((1 / count[c], (c, np.arange(len(c)))), shape=(M, len(c)))

    def center(w):
        return w - (L @ w)[c]

    best = None
    for alpha in np.pi * np.arange(directions) / directions:
        co, si = np.cos(alpha), np.sin(alpha)
        u, v = co * x + si * y, co * y - si * x
        grid = np.linspace(-1.2, 1.2, knots)
        knot = np.r_[[grid[0]] * 3, grid, [grid[-1]] * 3]
        B = BSpline.design_matrix(v.clip(-1.2, 1.2), knot, 3).toarray()
        D = np.diff(np.eye(B.shape[1]), 2, axis=0)
        G = (D.T @ D * 0.08 + np.eye(B.shape[1]) * 0.035) * len(x) / 800
        coeff = np.zeros(B.shape[1])
        for it in range(6):
            W = u + B @ coeff
            dist = np.hypot(W, v) + 1e-9
            A = center((W / dist)[:, None] * B)
            z = center(dist)
            w = 1 / np.sqrt(1 + (z / 0.04) ** 2)
            T = A.T * w
            coeff -= np.linalg.solve(T @ A + G, T @ z + G @ coeff)
        W = u + B @ coeff
        dist = np.hypot(W, v)
        z = center(dist)
        value = (
            np.sum(2 * 0.04**2 * (np.sqrt(1 + (z / 0.04) ** 2) - 1)) + coeff @ G @ coeff
        )
        if best is None or value < best[0]:
            best = (
                value,
                (np.arctan2(v, W) + alpha) % (2 * np.pi) / (2 * np.pi),
                dist * scale,
                alpha,
            )
    return best[1:]


def geometry(t, r):
    xy = r[:, None] * np.c_[np.cos(2 * np.pi * t), np.sin(2 * np.pi * t)]
    tree = cKDTree(xy)
    d, nb = tree.query(xy, k=9)
    h = np.median(d[:, 2])
    q = np.clip(d[:, 4] / 1.65, 0.72 * h, 1.9 * h)
    x = xy[nb[:, :7]]
    x -= x.mean(1, keepdims=True)
    ev, rot = np.linalg.eigh(x.transpose(0, 2, 1) @ x)
    norm = rot[:, :, 0] * ((ev[:, 1] - ev[:, 0]) / (ev.sum(1) + 1e-16))[:, None]
    return xy, tree, h, q, norm


def gaps(G, c):
    # Each candidate pair defines a normal. Look for an empty strip, with evidence
    # on both sides at both tangent offsets. Use ALL measurements, not just this group.
    xy, tree, h, q, norm = G
    a, b = tree.query_pairs(4.5 * h, output_type="ndarray").T
    keep = (c[a] == c[b]) & (np.linalg.norm(xy[a] - xy[b], axis=1) > 1.25 * h)
    a = a[keep]
    b = b[keep]
    mid = (xy[a] + xy[b]) * 0.5
    d = np.linalg.norm(xy[b] - xy[a], axis=1)
    u = (xy[b] - xy[a]) / d[:, None]
    # Exact radius query, pad rows to the population of the largest local ball.
    hood = tree.query_ball_point(mid, 4.2 * h)
    lens = np.array([len(v) for v in hood], int)
    mask = np.arange(max(lens, default=0))[None, :] < lens[:, None]
    ind = np.zeros(mask.shape, int)
    if len(hood):
        ind[mask] = np.concatenate(hood)
    z = xy[ind] - mid[:, None, :]
    p = np.einsum("nki,ni->nk", z, u)
    s = np.einsum("nki,ni->nk", z, u[:, ::-1] * [1, -1])
    inside = mask & (abs(s) < 2.6 * h)
    void = ~(inside & (abs(p) < 0.29 * d[:, None])).any(1)
    band = inside & (abs(p) < 0.5 * d[:, None] + h)
    count = sum(
        (band & (i * p > 0) & (j * s > 0.30 * h)).any(1).astype(int)
        for i in [1, -1]
        for j in [1, -1]
    )
    ix = void & (count >= 3)
    return np.c_[a[ix], b[ix], count[ix]]


class UF:
    def __init__(self, n, hard, soft):
        self.p = list(range(n))
        self.H = [0] * n
        self.S = [0] * n
        self.bits = [1 << i for i in range(n)]
        for pairs, M in [(hard, self.H), (soft, self.S)]:
            for a, b in pairs:
                a, b = int(a), int(b)
                M[a] |= 1 << b
                M[b] |= 1 << a

    def root(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def replay(self, a, b, weak):
        i, j = self.root(a), self.root(b)
        if i == j:
            return "cycle"
        if self.H[i] & self.bits[j]:
            return "forbid"
        if weak and self.S[i] & self.bits[j]:
            return "pending"
        self.p[j] = i
        self.H[i] |= self.H[j]
        self.S[i] |= self.S[j]
        self.bits[i] |= self.bits[j]
        return "confirm"


def point_replay(G, c, evidence, allow_pending=True):
    # Undo the original affected classes, put back links from strongest to weakest.
    # A spanning tree gives the path bottleneck. Its long edges are deferred.
    xy, tree, h, q, norm = G
    a, b, v = evidence.T
    use = c[a] == c[b]
    if not allow_pending:
        use &= v == 4
    a, b, v = a[use], b[use], v[use]
    out = c.copy()
    next_id = c.max() + 1
    log = []
    for label in np.unique(c[a]):
        ids = np.flatnonzero(c == label)
        take = c[a] == label
        ab = np.searchsorted(ids, np.c_[a[take], b[take]])
        w = v[take]
        uf = UF(len(ids), ab[w == 4], ab[w == 3])
        D = xy[ids, None] - xy[None, ids]
        pen = abs(np.einsum("ijk,ik->ij", D, norm[ids]))
        cost = (np.linalg.norm(D, axis=2) + 0.8 * (pen + pen.T)) / np.sqrt(
            q[ids, None] * q[None, ids]
        )
        cost = np.maximum(cost, 1e-7)
        np.fill_diagonal(cost, 0)
        T = minimum_spanning_tree(cost).tocoo()
        for ix in T.data.argsort(kind="stable"):
            i, j = T.row[ix], T.col[ix]
            z = float(T.data[ix])
            s = uf.replay(int(i), int(j), allow_pending and z > 1.7 * 0.85)
            log.append((int(ids[i]), int(ids[j]), z, s))
        u, lab = np.unique([uf.root(i) for i in range(len(ids))], return_inverse=True)
        out[ids] = next_id + lab
        next_id += len(u)
    assert not ((out[a] == out[b]) & (v == 4)).any()
    return np.unique(out, return_inverse=True)[1], log


def link(G, c, e):
    X, tree, h, q, norm = G
    a, b, v = e.T
    x, y = c[a], c[b]
    n = int(c.max() + 1)
    # Do not reinsert any four-quadrant relation between directly facing fragments.
    hard = np.c_[x[v == 4], y[v == 4]]
    assert not np.any(hard[:, 0] == hard[:, 1])
    key = np.minimum(x, y) * n + np.maximum(x, y)
    i, j = tree.query_pairs(4.5 * h, output_type="ndarray").T
    ix = c[i] != c[j]
    i, j = i[ix], j[ix]
    u = X[j] - X[i]
    d = np.linalg.norm(u, axis=1)
    g = np.sqrt(q[i] * q[j])
    nd1 = abs(np.einsum("ij,ij->i", norm[i], u))
    nd2 = abs(np.einsum("ij,ij->i", norm[j], u))
    cost = (d + 0.8 * (nd1 + nd2)) / g
    edge = np.minimum(c[i], c[j]) * n + np.maximum(c[i], c[j])
    ix = (
        (cost <= 2.125)
        & (~np.isin(edge, key[v == 4]))
        & (~(np.isin(edge, key[v == 3]) & (cost > 1.445)))
    )
    i, j, u, cost = i[ix], j[ix], u[ix], cost[ix]

    # Prefer candidates that extend rather than cut across a fragment. The closest
    # same-fragment neighbour is an independent witness at each proposed endpoint.
    def look(i, delta):
        _, nei = tree.query(X, k=min(9, len(X)))
        nei = nei[:, 1:]
        ok = c[nei] == c[:, None]
        other = nei[np.arange(len(X)), ok.argmax(1)]
        back = X[other[i]] - X[i]
        dot = np.einsum("ij,ij->i", back, delta)
        return dot / np.maximum(
            1e-15, np.linalg.norm(back, axis=1) * np.linalg.norm(delta, axis=1)
        ), ok.any(1)[i]

    f, fi = look(i, u)
    fb, bi = look(j, -u)
    good = (~fi | (f < -0.15)) & (~bi | (fb < -0.15))
    # Permit singletons and choose the closest continuation on each side of the local tangent.
    i, j, u, cost = i[good], j[good], u[good], cost[good]

    def port(i, u):
        return 2 * i + ((u[:, 0] * norm[i, 1] - u[:, 1] * norm[i, 0]) > 0)

    P, Q = port(i, u), port(j, -u)
    best = np.full(2 * len(X), np.inf)
    np.minimum.at(best, P, cost)
    np.minimum.at(best, Q, cost)
    use = np.flatnonzero((best[P] == cost) & (best[Q] == cost))
    ordered = use[np.argsort(cost[use], kind="stable")]
    # Same direct graph for both variants. The coupled control propagates hard vetoes to all paths.
    sep = UF(n, [], [])
    coupled = UF(n, hard, [])
    audit = []
    for l in ordered:
        left, right = int(c[i[l]]), int(c[j[l]])
        direct = sep.replay(left, right, False)
        old = coupled.replay(left, right, False)
        audit.append((int(i[l]), int(j[l]), float(cost[l]), direct, old))

    def labels(U):
        return np.unique([U.root(a) for a in range(n)], return_inverse=True)[1][c]

    nc, ns = labels(coupled), labels(sep)
    assert (nc[a[v == 4]] != nc[b[v == 4]]).all()
    return nc, ns, audit


def replay(p, log, hard):
    U = UF(int(p.max() + 1), hard, [])
    for i, j, _, _, _ in log:
        U.replay(int(p[i]), int(p[j]), False)
    result = np.unique([U.root(i) for i in range(len(U.p))], return_inverse=True)[1][p]
    return result
