"""Recursive density partition with the frozen Span-KDE bandwidth and IQR veto."""
from bisect import bisect_left

import numpy as np
from scipy.signal import find_peaks
from scipy.spatial import cKDTree

from .common import B, EPS, K, M, upper_fence


def knn(X):
    """Ordered non-self neighbors and distances, with the original tie handling."""
    n = len(X)
    k = max(0, min(K, n - 1))
    if not k:
        return np.empty((n, 0), dtype=int), np.empty((n, 0), dtype=float)
    distances, neighbors = cKDTree(X).query(X, k=k + 1, eps=0)
    if not np.isfinite(distances[:, -1]).all():
        raise ValueError("Neighbor distances exceed float64 range; check coordinate units")
    order = np.argsort(neighbors == np.arange(n)[:, None], axis=1, kind="stable")[:, :k]
    return np.take_along_axis(neighbors, order, 1), np.take_along_axis(distances, order, 1)


def _density(dimension, neighbors, distances):
    raw = np.log(neighbors.shape[1]) - dimension * np.log(distances[:, -1] + EPS)
    mutual = (neighbors[neighbors] == np.arange(len(raw))[:, None, None]).any(axis=2)
    return np.nanmedian(np.c_[raw, np.where(mutual, raw[neighbors], np.nan)], axis=1)


def _span_bandwidths(values, minimum):
    """Compute each bandwidth inside its own contiguous block of sorted log densities."""
    n = len(values)
    span = values[-1] - values[0]
    centered = values - values.mean()
    sums = np.r_[0, np.cumsum(centered)]
    squares = np.r_[0, np.cumsum(centered * centered)]
    cuts = np.arange(minimum, n - minimum + 1)
    residual = squares[-1] - sums[cuts] ** 2 / cuts - (sums[-1] - sums[cuts]) ** 2 / (n - cuts)
    sigma = np.sqrt(max(0, np.min(residual) / n))
    central_span = np.quantile(values, .95) - np.quantile(values, .05) if n >= 30 else span
    floor = max(1.5 * sigma * n ** (-.2), .07 * central_span)

    gaps = np.diff(values)
    windows = np.lib.stride_tricks.sliding_window_view(gaps, minimum - 1)
    side_spans = np.maximum(windows[cuts - minimum].sum(axis=1), windows[cuts].sum(axis=1))
    scores = gaps[cuts - 1] / np.maximum(side_spans, np.finfo(float).eps * span)
    boundaries = [0, n]
    for idx in np.argsort(-scores, kind="stable"):
        if scores[idx] <= B:
            break
        cut = int(cuts[idx])
        pos = bisect_left(boundaries, cut)
        if cut - boundaries[pos - 1] >= minimum and boundaries[pos] - cut >= minimum:
            boundaries.insert(pos, cut)

    rank = min(n - 1, max(minimum - 1, round(.01 * n)))
    bandwidths = np.empty(n)
    for left, right in zip(boundaries, boundaries[1:]):
        block = values[left:right]
        size = len(block)
        k = min(rank, size - 1)
        offsets = np.r_[np.arange(-k, 0), np.arange(1, k + 1)]
        indices = np.arange(size)[:, None] + offsets
        distances = np.abs(block[np.clip(indices, 0, size - 1)] - block[:, None])
        distances = np.where((indices >= 0) & (indices < size), distances, np.inf)
        bandwidths[left:right] = np.maximum(floor, np.partition(distances, k - 1, axis=1)[:, k - 1])
    return bandwidths


def _valley(log_density, minimum):
    values = np.sort(log_density)
    n = len(values)
    if n < 2 * minimum or values[-1] - values[0] < 1e-6:
        return None
    bandwidths = _span_bandwidths(values, minimum)
    grid = np.linspace(values[0], values[-1], 256)
    with np.errstate(divide="ignore", invalid="ignore"):
        density = (np.exp(-.5 * ((grid[:, None] - values) / bandwidths) ** 2) / bandwidths).mean(1)
    density /= np.sqrt(2 * np.pi)
    candidates = []
    for i in find_peaks(-density)[0]:
        left = np.searchsorted(values, grid[i], side="left")
        peak = min(density[:i].max(), density[i + 1:].max())
        if left >= minimum and n - left >= minimum and peak > 0:
            candidates.append((float(density[i] / peak), float(grid[i])))
    return min(candidates) if candidates else None


def _stable_split(X, log_density, rng):
    valley = _valley(log_density, M)
    if valley is None or valley[0] >= .35:
        return None
    mask = log_density >= valley[1]
    separation = abs(log_density[mask].mean() - log_density[~mask].mean())
    if separation < 1e-6:
        return None
    thresholds = []
    for _ in range(15):
        if len(X) >= 16:
            subset = X[rng.choice(len(X), round(.85 * len(X)), replace=False)]
            sampled = _valley(_density(X.shape[1], *knn(subset)), 3)
        else:
            sampled = _valley(rng.choice(log_density, len(X), replace=True), 2)
        if sampled is not None and sampled[0] < .35:
            thresholds.append(sampled[1])
    if len(thresholds) >= 12 and np.std(thresholds) / separation < .18:
        return mask
    return None


def _density_guard(log_density, neighbors, mask):
    origins = np.repeat(np.arange(len(neighbors)), neighbors.shape[1])
    edges = np.unique(np.sort(np.c_[origins, neighbors.ravel()], axis=1), axis=0)
    first, second = edges.T
    crossing = mask[first] != mask[second]
    if not crossing.any():
        return True
    differences = np.abs(log_density[first] - log_density[second])
    left = differences[~crossing & mask[first]]
    right = differences[~crossing & ~mask[first]]
    if min(len(left), len(right)) < M - 1:
        return True
    return np.median(differences[crossing]) > max(upper_fence(left), upper_fence(right))


def iter_density_leaves(X, seed):
    """Yield terminal row indices with their already computed neighbor table."""
    rng = np.random.default_rng(seed)
    pending = [np.arange(len(X))]
    while pending:
        ids = pending.pop()
        neighborhood = None
        if len(ids) >= 2 * M:
            points = X[ids]
            neighborhood = knn(points)
            neighbors, distances = neighborhood
            log_density = _density(X.shape[1], neighbors, distances)
            mask = _stable_split(points, log_density, rng)
            if mask is not None and _density_guard(log_density, neighbors, mask):
                # Push low first to match depth-first visitation and the legacy RNG stream.
                pending.extend((ids[~mask], ids[mask]))
                continue
        yield ids, neighborhood
