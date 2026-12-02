"""Public entry points for density partition, spatial separation and majority peeling."""
from dataclasses import dataclass, field
from operator import index

import numpy as np

from .common import B, M
from .density import iter_density_leaves
from .majority import peel_majorities
from .spatial import Spatial


POLICIES = ("archive", "specialist")


@dataclass
class FitStats:
    density_runs: int = 0
    root_density_leaves: int = 0
    mst_builds: int = 0
    spr_peels: int = 0
    residual_refits: int = 0
    root_supplement: str = "not_entered"
    witness_branches: int = 0
    witness_fallback_labels: list[int] = field(default_factory=list)


@dataclass
class FitResult:
    labels: np.ndarray
    stats: FitStats


def _base_partition(points, seed, stats, tree_for, root=False):
    labels = np.zeros(len(points), dtype=int)
    offset = 0
    root_tree = None
    stats.density_runs += 1
    for ids, neighborhood in iter_density_leaves(points, seed):
        if root:
            stats.root_density_leaves += 1
        if len(ids) < 2 * M:
            labels[ids] = offset
            offset += 1
            continue
        single_leaf = len(ids) == len(points)
        tree = tree_for(points if single_leaf else points[ids], neighborhood)
        if single_leaf:
            root_tree = tree
        for part in tree.legacy_parts():
            labels[ids[part]] = offset
            offset += 1
    if offset == 1 and root_tree is not None:
        candidate = root_tree.candidate()
        if candidate is not None and candidate.jump > B:
            labels = candidate.labels.copy()
    return labels, root_tree


def fit(X, seed=0, policy="archive", *, use_spr=True):
    """Return cluster labels in input order and per-fit operation counts.

    archive uses a conservative reciprocal-neighbor majority certificate.
    specialist uses MST majority components and retains witnessed outer cuts.
    use_spr=False disables majority peeling for either policy.
    stats.witness_fallback_labels identifies terminal clusters whose internal
    witnesses could not be reproduced; their original rows have those labels.
    """
    if policy not in POLICIES:
        raise ValueError(f"policy must be one of {POLICIES}")
    if not isinstance(use_spr, (bool, np.bool_)):
        raise TypeError("use_spr must be a boolean")
    seed = index(seed)
    if seed < 0:
        raise ValueError("seed must be nonnegative")
    arr = np.asarray(X)
    if np.iscomplexobj(arr):
        raise ValueError("X must be real")
    points = np.asarray(arr, dtype=float, order="C")
    if points.ndim != 2 or points.shape[1] < 1 or not np.isfinite(points).all():
        raise ValueError("X must be a finite, real matrix with at least one column")
    stats = FitStats()
    if not len(points):
        return FitResult(np.empty(0, dtype=int), stats)

    specialist = policy == "specialist"
    last_tree = None

    def tree_for(subset, neighborhood=None):
        nonlocal last_tree
        if specialist and last_tree is not None and np.array_equal(last_tree.points, subset):
            return last_tree
        tree = Spatial(subset, neighborhood)
        stats.mst_builds += 1
        if specialist:
            last_tree = tree
        return tree

    labels, root_tree = _base_partition(points, seed, stats, tree_for, root=True)

    def refit(subset, child_seed):
        return _base_partition(subset, child_seed, stats, tree_for)

    def peel(initial):
        if not use_spr:
            return initial
        return peel_majorities(points, seed, initial, root_tree, refit, tree_for, stats,
                               specialist=specialist)

    labels = peel(labels)
    if root_tree is not None and labels.max() == 0:
        initial, stats.root_supplement = root_tree.root_supplement()
        if initial is not None:
            labels = peel(initial)
    return FitResult(labels, stats)


def fit_predict(X, seed=0, policy="archive", *, use_spr=True):
    """Return one nonnegative integer label per input row."""
    return fit(X, seed, policy, use_spr=use_spr).labels
