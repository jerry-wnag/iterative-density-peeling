import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree


def partial(t, r, k, c, d, n=128, ident=True):
    # Local fields around each observation are partial lists.
    # Convert each neighbour pair to a relative rank offset with confidence.
    x = (t % 1) * n
    ii, jj = cKDTree(x[:, None], boxsize=n).query_pairs(1.75, output_type="ndarray").T
    dx = abs(x[ii] - x[jj])
    dx = np.minimum(dx, n - dx)
    delta = (r[jj] - r[ii]) / d
    ok = abs(delta) < 2.35
    i, j, dx, delta = ii[ok], jj[ok], dx[ok], delta[ok]
    off = np.rint(delta)
    w = np.exp(-0.5 * ((delta - off) / 0.235) ** 2) / (1 + dx**2)
    w *= np.where(abs(off) > 1, 0.25, 1)
    # Equality evidence from all other windows via latent component nodes.
    N = len(r)
    anchor = np.zeros(N)
    hi = anchor.copy()
    np.maximum.at(anchor, i, off)
    np.maximum.at(anchor, j, -off)
    np.maximum.at(hi, i, -off)
    np.maximum.at(hi, j, off)
    # Nodes with no inward (outward) neighbour can vote for a boundary rank.
    low = (hi == 0) & (r < np.quantile(r, 0.9 / k))
    high = (anchor == 0) & (r > np.quantile(r, 1 - 0.9 / k))
    reg = 0.1 * (low + high)
    rhs = 0.1 * high * (k - 1)
    if not low.any() or not high.any() or N < k:
        return None
    ng = c.max() + 1 if ident else 0
    if ident:
        i = np.r_[i, np.arange(N)]
        j = np.r_[j, c + N]
        off = np.r_[off, np.zeros(N)]
        w = np.r_[w, np.full(N, 1.8)]
    W = coo_matrix((w, (i, j)), shape=(N + ng, N + ng)).tocsr()
    W = W + W.T
    b = np.bincount(j, off * w, minlength=N + ng) - np.bincount(
        i, off * w, minlength=N + ng
    )
    base = (r - np.quantile(r, 0.5 / k)) / d
    for it in range(4):
        A = -W
        A.setdiag(np.ravel(W.sum(1)) + np.r_[reg + 0.001, np.zeros(ng)])
        u = spsolve(A, b + np.r_[rhs + 0.001 * base, np.zeros(ng)])
        s = u[:N]
        if it == 3:
            break
        resist = (1 + ((u[j] - u[i] - off) / 0.45) ** 2) ** -1
        W = coo_matrix((w * resist, (i, j)), shape=(N + ng, N + ng)).tocsr()
        W = W + W.T
        b = np.bincount(j, off * w * resist, minlength=N + ng) - np.bincount(
            i, off * w * resist, minlength=N + ng
        )
    return s, u[N:]
