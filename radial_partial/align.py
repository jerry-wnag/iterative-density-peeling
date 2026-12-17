import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

from .graph import partial
from .validation import residual


def solve(t, r, k, c, p, ident=True):
    n = 128
    sec = (t * n).astype(int) % n
    hi = np.full(n, -np.inf)
    lo = -hi
    np.maximum.at(hi, sec, r)
    np.minimum.at(lo, sec, r)
    d = np.percentile((hi - lo)[hi >= lo], 80) / (k - 1)
    d = max(d, np.ptp(r) / k * 0.4, 1e-12)
    # Compare every solution using the same cross-window ordering checks.
    x = (t % 1) * n
    a, b = cKDTree(x[:, None], boxsize=n).query_pairs(1.5, output_type="ndarray").T
    delta = abs((r[b] - r[a]) / d)
    sign = np.sign(r[b] - r[a])
    w = 1 / (1 + np.minimum(abs(x[b] - x[a]), n - abs(x[b] - x[a])) ** 2)
    w *= np.where(delta < 1.45, 1.0, 0.1)
    w *= np.exp(-0.5 * ((delta - np.rint(delta)) / 0.22) ** 2)
    mask = delta < 2.4
    a, b, delta, sign, w = [q[mask] for q in (a, b, delta, sign, w)]

    def score(y):
        cnt = np.bincount(c * (k + 1) + y, minlength=(c.max() + 1) * (k + 1)).reshape(
            -1, k + 1
        )
        conflict = 1 - cnt.max(1).sum() / len(t)
        cost = np.mean(np.bincount(y, minlength=k + 1)[1:] == 0)
        order = (
            w
            @ np.minimum(1.0, ((y[b] - y[a]) * sign - np.rint(delta)) ** 2)
            / max(w.sum(), 1)
        )
        return order + 0.10 * ident * conflict + cost * 0.15 + np.mean(y == 0)

    audit = dict(
        accepted=False,
        old_cost=float(score(p)),
        new_cost=np.nan,
        dev=np.nan,
        split=0,
        detached=0,
        reason="no_boundary",
    )
    sol = partial(t, r, k, c, 0.90 * d, ident=ident)
    if sol is None:
        return p, p, audit
    u, centers = sol
    proposal = track(t, r, k, c, u, d, ident)
    dev = np.sqrt(np.mean((np.clip(np.rint(u), 0, k - 1) - u) ** 2))
    loss = score(proposal)
    counts = np.bincount(c * k + proposal - 1, minlength=(c.max() + 1) * k).reshape(
        -1, k
    )
    split = np.sum((counts > 0).sum(1) > 1)
    released = int(np.sum(np.abs(u - centers[c]) > 0.45)) if ident else 0
    audit.update(
        new_cost=float(loss), dev=float(dev), split=int(split), detached=released
    )
    # Guard against collapse, weak integer agreement and near-ties.
    if len(np.unique(proposal)) < k:
        reason = "missing"
    elif dev > 0.27:
        reason = "unstable"
    elif loss > 0.06 or loss >= 0.70 * audit["old_cost"]:
        reason = "margin"
    else:
        # Prediction uses both adjacent sides of the ring, omitting the current cell.
        # This is an internal consistency check, not validation on independent data.
        old_err = residual(t, r, k, p, d)
        new_err = residual(t, r, k, proposal, d)
        audit.update(old_interpolation=old_err, new_interpolation=new_err)
        reason = "accepted" if new_err < 0.90 * old_err else "interpolation"
    audit.update(reason=reason, accepted=reason == "accepted")
    return (proposal if audit["accepted"] else p), proposal, audit


def track(t, r, k, c, u, d, ident):
    # Refine layer templates from neighbouring observations, interpolate through empty sectors.
    n = 128
    j = (t * n).astype(int) % n
    y = np.clip(np.rint(u), 0, k - 1).astype(int)
    votes = np.bincount(c * k + y, minlength=(c.max() + 1) * k).reshape(-1, k)
    count = np.bincount(c)
    L = np.arange(k)
    for step in range(3):
        ix = j * k + y
        mass = np.bincount(ix, minlength=n * k).reshape(n, k)
        wr = np.bincount(ix, r, minlength=n * k).reshape(n, k)

        def blur(a):
            return gaussian_filter1d(a, 1.0, mode="wrap", axis=0)

        fit = blur(wr) / np.maximum(blur(mass.astype(float)), 1e-10)
        support = blur(mass.astype(float))[j]
        val = ((fit[j] - r[:, None]) / d) ** 2
        val[support < 0.04] = 1.0
        energy = (
            0.8 * (val.clip(0, 1))
            + 0.2 * (L - u[:, None]) ** 2
            + 0.05 * ident * (1 - votes[c] / count[c, None])
        )
        y = energy.argmin(1)
    return y + 1
