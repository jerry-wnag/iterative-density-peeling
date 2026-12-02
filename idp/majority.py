"""Majority certificates and ordered peeling for the two clustering policies."""
import numpy as np
from scipy.spatial import cKDTree

from .common import B, DSU, EPS, K, M
from .density import knn


def _reciprocal_core(points, tree):
    neighbors, distances = tree.neighborhood if tree is not None else knn(points)
    neighbors = neighbors[:, :K - 1]
    radii = distances[:, :K - 1]
    mutual = (neighbors[neighbors] == np.arange(len(points))[:, None, None]).any(axis=2)
    groups = DSU(len(points))
    for row, col in zip(*np.where(mutual)):
        groups.union(int(row), int(neighbors[row, col]))
    for core in groups.clusters():
        remaining = len(points) - len(core)
        if remaining < M or len(core) <= remaining or not mutual[core].all():
            continue
        scale = radii[core].max()
        if scale <= EPS:
            continue
        inside = np.zeros(len(points), dtype=bool)
        inside[core] = True
        gap = cKDTree(points[core]).query(points[~inside], k=1)[0].min()
        if not np.isfinite(gap):
            raise ValueError("Separation distance exceeds float64 range; check coordinate units")
        ratio = gap / scale
        if ratio > B or (ratio > 1 and inside[neighbors[~inside]].all()):
            return core
    return None


def _centroid_levels(tree):
    """Edge threshold at which each row joins the centroid's MST component."""
    n = len(tree.points)
    adjacency = [[] for _ in range(n)]
    for u, v, weight in tree.edges:
        adjacency[u].append((v, weight))
        adjacency[v].append((u, weight))

    parents = [-1] * n
    order = [0]
    for u in order:
        for v, _ in adjacency[u]:
            if v != parents[u]:
                parents[v] = u
                order.append(v)
    # The first subtree above half in this postorder has no child above half.
    # Removing its root leaves every component at most half the size of the tree.
    sizes = [1] * n
    for u in reversed(order):
        if sizes[u] > n // 2:
            centroid = u
            break
        sizes[parents[u]] += sizes[u]
    levels = np.zeros(n)
    stack = [(centroid, -1)]
    while stack:
        u, parent = stack.pop()
        for v, weight in adjacency[u]:
            if v != parent:
                levels[v] = max(levels[u], weight)
                stack.append((v, u))
    return levels


def _specialist_core(tree):
    """Select the best qualified majority, then check its earlier nested witnesses.

    A connected strict majority must contain the tree centroid, since it cannot
    fit in any component left by removing that vertex. Immediately before an
    incident plateau of weight w, its rows have centroid-path bottleneck < w.
    Distinct bottlenecks give every such plateau, including tied edge weights.
    """
    points = tree.points
    levels = _centroid_levels(tree)
    order = np.argsort(levels, kind="stable")
    ordered = levels[order]
    sizes = np.flatnonzero(ordered[1:] != ordered[:-1]) + 1
    sizes = sizes[(sizes > len(points) // 2) & (len(points) - sizes >= M)]
    if not len(sizes):
        return None, False
    radii = tree.neighbor_distances[:, 1]
    # The largest internal MST edge is the largest bottleneck within this core.
    max_radius = np.maximum.accumulate(radii[order])
    scales = np.maximum(ordered[sizes - 1], max_radius[sizes - 1])
    qualified = (scales > EPS) & (ordered[sizes] > scales)
    sizes, scales = sizes[qualified], scales[qualified]
    best_key = (1., 0)
    best = None
    for size, scale in zip(sizes, scales):
        key = (ordered[size] / scale, size)
        if key[0] <= 1 or key <= best_key:
            continue
        inside = levels < ordered[size]
        inner_q3 = np.quantile(radii[inside], .75)
        outer_q1 = np.quantile(knn(points[~inside])[1][:, 1], .25)
        if outer_q1 / max(inner_q3, EPS) > 1:
            best_key = key
            best = np.flatnonzero(inside)
    if best is None:
        return None, False

    for size, scale in zip(sizes, scales):
        if len(best) - size < M:
            break
        inside = levels[best] < ordered[size]
        a, b = best[inside], best[~inside]
        qa = np.quantile(radii[a], .75)
        qb = np.quantile(knn(points[b])[1][:, 1], .25)
        if qb / max(qa, EPS) > 1:
            distance = cKDTree(points[a]).query(points[b], k=1)[0].min()
            if distance > scale:
                return best, True
    return best, False


def peel_majorities(points, seed, initial, root_tree, refit, tree_for, stats, *, specialist=True):
    """Visit partition children in label order and refit only residual point sets.

    A pending partition is either known, a single active region (None), or a
    residual whose density and spatial partition must be recomputed.
    """
    output = np.empty(len(points), dtype=int)
    next_label = 0
    refit_needed = object()
    pending = [(np.arange(len(points)), initial, root_tree, 0, False)]
    while pending:
        ids, partition, tree, depth, needs_split = pending.pop()
        if len(ids) >= 2 * M:
            subset = points[ids]
            if partition is refit_needed:
                child = np.random.SeedSequence([seed, depth, int(ids.min()), len(ids)])
                child_seed = int(child.generate_state(1, dtype=np.uint64)[0])
                stats.residual_refits += 1
                partition, tree = refit(subset, child_seed)
            if partition is not None:
                labels = np.unique(partition)
                if len(labels) > 1:
                    for label in reversed(labels):
                        pending.append((ids[partition == label], None, None, depth + 1, False))
                    continue
            if specialist:
                core, has_witness = _specialist_core(tree if tree is not None else tree_for(subset))
            else:
                core, has_witness = _reciprocal_core(subset, tree), False
            if core is not None:
                outside = np.ones(len(ids), dtype=bool)
                outside[core] = False
                core_ids, rest_ids = ids[core], ids[outside]
                pending.append((rest_ids, refit_needed, None, depth + 1, False))
                if has_witness:
                    stats.witness_branches += 1
                    pending.append((core_ids, None, None, depth + 1, True))
                    continue
                stats.spr_peels += 1
                ids = core_ids
            elif needs_split:
                # Keep this interior intact. Its parent already certified the
                # outer cut and queued the residual separately.
                stats.witness_fallback_labels.append(next_label)
        output[ids] = next_label
        next_label += 1
    return output
