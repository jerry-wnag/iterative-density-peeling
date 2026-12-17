"""2D IDP with adaptive angular support for gap verification."""

import numpy as np

from radial_t import predict as predict_t

from .fragments import build, gaps, geometry, link, point_replay, register, replay
from .search import methods, ranges

__version__ = "3.1.0"


def predict(turns, radii, k, method="support", *, details=False):
    """Return physical ranks 1..k in input order, with 0 for unresolved points.

    Use angles in turns and nonnegative radii relative to a shared origin.
    Set method="f3" for the frozen three-sector limit. With details=True
    also return diagnostics on candidate edges and intermediate components.
    """
    t, r, K = turns, radii, k
    if (
        isinstance(K, (bool, np.bool_))
        or not isinstance(K, (int, np.integer))
        or not 2 <= K <= np.size(t)
    ):
        raise ValueError("Expected 2 <= k <= number of points")
    if method not in methods:
        raise ValueError("method must be one of " + str(methods))
    t = np.asarray(t, dtype=float) % 1
    r = np.asarray(r, dtype=float)
    if (
        t.ndim != 1
        or t.shape != r.shape
        or len(t) < 9
        or not np.isfinite(t + r).all()
        or np.min(r) < 0
    ):
        raise ValueError("Check polar measurements")
    G = geometry(t, r)
    if G[2] <= 0:
        raise ValueError("Second-neighbour scale must be positive")
    c, _ = build(t, r, f=0.85)
    E = gaps(G, np.zeros(len(t), int))
    a, b, v = E.T
    p, _ = point_replay(G, c, E[c[a] == c[b]])
    cp, ds, log = link(G, p, E)
    active = (v == 4) & (ds[a] == ds[b])
    hard = np.c_[p[a[active]], p[b[active]]]
    i = np.array([z[0] for z in log], int)
    j = np.array([z[1] for z in log], int)
    candidates = np.c_[p[i], p[j]]
    gate, eligible, cap, L, R, reach = ranges(t, r, G[2], i, j)
    chosen = gate[method]
    global_ids = replay(p, log, np.r_[hard, candidates[chosen]]) if chosen.any() else cp
    tt, rr, _ = register(t, r, global_ids)
    yhat = predict_t(tt, rr, k=int(K))
    if details:
        return yhat, dict(
            left_last=L,
            right_last=R,
            arc_cap=cap,
            first_hit=np.where(reach == 64, -1, reach),
            eligible=eligible,
            veto=chosen,
            i=i,
            j=j,
            local=p,
            global_ids=global_ids,
        )
    return yhat
