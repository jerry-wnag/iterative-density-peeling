"""Bilateral gap evidence with fixed, arc-limited or support-based search."""

import numpy as np

methods = ["f3", "arc", "support", "f2", "f4", "f6", "f8"]


def ranges(t, r, h, a, b):
    # a,b are the endpoints of proposed connections. No K or true labels.
    n = 128
    half = n // 2 - 1
    pos = (t * n).astype(int) % n
    center = (
        np.floor(((t[a] + ((t[b] - t[a] + 0.5) % 1 - 0.5) / 2) % 1) * n).astype(int)
    ) % n
    m = (r[a] + r[b]) / 2
    g = abs(r[a] - r[b])
    arc = 2 * np.pi * m * abs((t[a] - t[b] + 0.5) % 1 - 0.5)
    eligible = (g >= 0.4 * h) & (arc <= 2.5 * h)
    # 4.5 h is the physical search scale already used in guard.gaps and paths.link.
    cap = (
        np.ceil(4.5 * h / (2 * np.pi * np.maximum(m, 1.0e-14) / n))
        .clip(1, half)
        .astype(int)
    )
    base = r.max() + 10 * h + 1
    sr = np.sort(pos * base + r)

    def side(sign):
        bank = []
        last = np.zeros(len(m), int)
        active = eligible.copy()
        prev = np.ones(len(m), bool)
        for dist in range(1, half + 1):
            use = np.flatnonzero(active)
            if not len(use):
                break
            j = (center[use] + sign * dist) % n
            ix = np.searchsorted(sr, j * base + m[use])
            lo = sr[(ix - 1) % len(sr)] - j * base
            hi = sr[ix % len(sr)] - j * base
            seen = (
                (ix > 0)
                & (ix < len(sr))
                & (lo >= -1e-12)
                & (hi <= r.max() + 1e-10)
                & (pos[a[use]] != j)
                & (pos[b[use]] != j)
            )
            ok = (
                seen
                & ((hi - lo) < g[use] + 3 * h)
                & (abs((hi + lo) / 2 - m[use]) < 1.5 * h)
            )
            last[use[ok]] = dist
            active[use] &= ok | prev[use]
            prev[use] = ok
            widen = ok & ((hi - lo) > np.maximum(h, g[use]) + 1e-10)
            where = np.zeros(len(m), bool)
            mid = np.zeros(len(m))
            where[use] = widen
            mid[use] = (hi + lo) / 2
            bank.append((where, mid))
        return bank, last

    left, L = side(-1)
    right, R = side(1)
    # Require a match on both sides. Store the first successful symmetric search depth.
    reach = np.full(len(m), half + 1, int)
    undecided = (L > 0) & (R > 0)
    for d in range(1, max(len(left), len(right)) + 1):
        if not undecided.any():
            break
        for i, j in [
            (d, j) for j in range(1, min(d, len(right)) + 1) if d <= len(left)
        ] + [(i, d) for i in range(1, min(d - 1, len(left)) + 1) if d <= len(right)]:
            l, ml = left[i - 1]
            rr, mr = right[j - 1]
            u = np.flatnonzero(undecided & l & rr)
            if not len(u):
                continue
            fit = (j * ml[u] + i * mr[u]) / (i + j)
            hits = u[abs(fit - m[u]) < np.minimum(g[u] / 2, 0.5 * h)]
            reach[hits] = d
            undecided[hits] = False
    gate = {"f" + str(k): reach <= k for k in [2, 3, 4, 6, 8]}
    gate.update(arc=reach <= cap, support=reach <= half)
    return gate, eligible, cap, L, R, reach
