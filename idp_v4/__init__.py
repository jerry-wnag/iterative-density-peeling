"""IDP 4.1.0: peel complete contours, leaving open fragments unassigned."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

__version__ = "4.1.0"
__all__ = ["predict", "contours"]


def _mutual_graph(x):
    k = min(6, len(x) - 1)
    dist, idx = cKDTree(x).query(x, k=k + 1)
    dist, idx = dist[:, 1:], idx[:, 1:]
    if np.any(dist == 0):
        raise ValueError("Coincident points are unsupported")
    vec = (x[idx] - x[:, None]) / dist[:, :, None]
    a, b = np.triu_indices(k, 1)
    cosine = (vec[:, a] * vec[:, b]).sum(axis=2)
    score = (dist[:, a] + dist[:, b]) * (1 + (1 + cosine))
    best = score.argmin(axis=1)
    pair = idx[np.arange(len(x))[:, None], np.c_[a[best], b[best]]]
    rows = np.repeat(np.arange(len(x)), 2)
    graph = csr_matrix((np.ones(pair.size), (rows, pair.ravel())), shape=(len(x), len(x)))
    return graph.minimum(graph.T)


def _cycles(graph):
    # Mutual selection caps degree at two. Only all-degree-two components close.
    count, label = connected_components(graph, directed=False)
    degree = np.diff(graph.indptr)
    for component in np.setdiff1d(np.arange(count), label[degree != 2]):
        start = np.flatnonzero(label == component)[0]
        path = [start]
        prev, node = -1, start
        while True:
            a, b = graph.indices[graph.indptr[node]:graph.indptr[node + 1]]
            prev, node = node, b if a == prev else a
            if node == start:
                break
            path.append(node)
        yield np.asarray(path)


def contours(xy, center=(0., 0.)):
    """Return ordered input indices per recovered ring, sorted by absolute area.

    Supply finite, distinct 2D points and a center inside every contour.
    No endpoint repair, angle quantization or nearest-curve reassignment.
    """
    xy = np.asarray(xy, dtype=float)
    center = np.asarray(center, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or center.shape != (2,):
        raise ValueError("Expected xy with shape (n, 2) and center with shape (2,)")
    if not np.isfinite(xy).all() or not np.isfinite(center).all():
        raise ValueError("Coordinates must be finite")
    x, y = (xy - center).T
    t = np.arctan2(-y, x) % (2 * np.pi)
    r = np.hypot(x, y)
    if np.any(r == 0) or len(np.unique(xy, axis=0)) != len(xy):
        raise ValueError("Points must be distinct and different from the center")
    points = np.c_[np.cos(t) * r, np.sin(t) * r]
    remaining = np.arange(len(xy))
    rings = []
    while len(remaining) >= 3:
        found = []
        for path in _cycles(_mutual_graph(points[remaining])):
            ids = remaining[path]
            delta = np.diff(t[np.r_[ids, ids[0]]])
            winding = np.angle(np.exp(1j * delta)).sum() / (2 * np.pi)
            if abs(round(winding)) == 1:
                found.append(ids if winding > 0 else ids[::-1])
        if not found:
            break
        rings.extend(found)
        remaining = np.setdiff1d(remaining, np.concatenate(found))

    def area(ids):
        a, b = points[ids].T
        return abs((a * np.roll(b, -1) - b * np.roll(a, -1)).sum())

    return sorted(rings, key=area)


def predict(xy, center=(0., 0.)):
    """Return 1-based labels in input order. Zero means unresolved."""
    rings = contours(xy, center)
    labels = np.zeros(len(xy), dtype=int)
    for label, ids in enumerate(rings, 1):
        labels[ids] = label
    return labels
