"""Spatial cuts on a deterministic Euclidean MST for one ordered point set."""
from dataclasses import dataclass
from functools import cached_property
from operator import itemgetter

import numpy as np
from scipy.spatial.distance import cdist

from .common import B, EPS, M, DSU, upper_fence
from .density import knn


def prim(points):
    """Prim in input order. Query one distance row at a time to bound memory."""
    n = len(points)
    if n < 2:
        return []
    visited = np.zeros(n, dtype=bool)
    visited[0] = True
    distances = cdist(points[:1], points)[0]
    distances[0] = np.inf
    parents = np.zeros(n, dtype=int)
    edges = []
    for _ in range(n - 1):
        vertex = int(np.argmin(distances))
        if not np.isfinite(distances[vertex]):
            raise ValueError("Spanning-tree distances exceed float64 range; check coordinate units")
        edges.append((int(parents[vertex]), vertex, float(distances[vertex])))
        visited[vertex] = True
        row = cdist(points[vertex:vertex + 1], points)[0]
        closer = (row < distances) & ~visited
        parents[closer] = vertex
        distances[closer] = row[closer]
        distances[vertex] = np.inf
    return edges


def _component(adjacency, start):
    stack = [start]
    vertices = {start}
    weights = []
    while stack:
        current = stack.pop()
        for other, length in adjacency[current].items():
            if other not in vertices:
                vertices.add(other)
                weights.append(length)
                stack.append(other)
    return vertices, weights


def _legacy_bridge(length, endpoint_scale, left, right, radii):
    vertices_a, edges_a = left
    vertices_b, edges_b = right
    if min(len(vertices_a), len(vertices_b)) < M:
        return False
    scale = max(endpoint_scale, np.quantile(edges_a, .9), np.quantile(edges_b, .9), EPS)
    if length <= B * scale:
        return False
    # Legacy bridge logs add EPS; the supplemental Gap uses max(weight, EPS).
    log_length = np.log(length + EPS)
    pass_a = log_length > upper_fence(np.log(np.asarray(edges_a) + EPS))
    pass_b = log_length > upper_fence(np.log(np.asarray(edges_b) + EPS))
    if pass_a == pass_b:
        return bool(pass_a)

    internal = max(max(edges_a), max(edges_b), EPS)
    if length / internal > B:
        return True
    qa = np.quantile(np.log(radii[list(vertices_a)] + EPS), [.25, .5, .75])
    qb = np.quantile(np.log(radii[list(vertices_b)] + EPS), [.25, .5, .75])
    low, high = (qa, qb) if qa[1] <= qb[1] else (qb, qa)
    return bool(low[2] < high[0] and np.exp(high[1] - low[1]) > B)


@dataclass
class Candidate:
    """Selected threshold; all gate statistics refer to cores before tail assignment."""
    jump: float
    bridge: float
    points: np.ndarray
    cores: list
    core_labels: np.ndarray
    internal_edges: list

    def passes_joint(self):
        for weights in self.internal_edges:
            logs = np.log(np.maximum(weights, EPS))
            if self.bridge <= np.exp(upper_fence(logs)):
                return False
            steps = np.diff(np.unique(logs))
            beta = np.exp(upper_fence(steps)) if len(steps) >= 3 else B
            if self.jump <= max(1., beta):
                return False
        return True

    @cached_property
    def labels(self):
        labels = self.core_labels.copy()
        tail = np.flatnonzero(labels < 0)
        if len(tail):
            # Group order is the original tie-break for equal distances.
            members = np.concatenate(self.cores)
            core_points = self.points[members]
            rows_per_block = max(1, 1_000_000 // len(members))
            for offset in range(0, len(tail), rows_per_block):
                ids = tail[offset:offset + rows_per_block]
                nearest = cdist(self.points[ids], core_points).argmin(axis=1)
                labels[ids] = self.core_labels[members[nearest]]
        return labels


class Spatial:
    """One tree and stable weight ordering shared by leaf, Gap and Macro rules."""
    def __init__(self, points, neighborhood=None):
        self.points = points
        if neighborhood is not None:
            self.neighborhood = neighborhood
        self.edges = sorted(prim(points), key=itemgetter(2))
        self.plateaus = []
        start = 0
        for stop in range(1, len(self.edges) + 1):
            if stop == len(self.edges) or self.edges[stop][2] != self.edges[start][2]:
                self.plateaus.append((start, stop))
                start = stop
        self._candidates = {}

    @cached_property
    def neighborhood(self):
        return knn(self.points)

    @property
    def neighbor_distances(self):
        return self.neighborhood[1]

    def legacy_parts(self):
        """Frozen Q90 leaf bridge rule, including its one-sided conflict review."""
        n = len(self.points)
        if n < 2 * M:
            return [np.arange(n)]
        radii = self.neighbor_distances[:, -1]
        cutoff = np.quantile([w for _, _, w in self.edges], .9)
        adjacency = [{} for _ in range(n)]
        for u, v, w in self.edges:
            adjacency[u][v] = adjacency[v][u] = w
        # Descending weight; within a tie preserve Prim insertion order.
        for start, stop in reversed(self.plateaus):
            if self.edges[start][2] <= cutoff:
                break
            for u, v, w in self.edges[start:stop]:
                del adjacency[u][v], adjacency[v][u]
                left = _component(adjacency, u)
                right = _component(adjacency, v)
                if not _legacy_bridge(w, max(radii[u], radii[v]), left, right, radii):
                    adjacency[u][v] = adjacency[v][u] = w
        groups = DSU(n)
        for u, neighbors in enumerate(adjacency):
            for v in neighbors:
                groups.union(u, v)
        return groups.clusters()

    @cached_property
    def _thresholds(self):
        """Record each policy's best plateau during one ascending traversal."""
        n = len(self.points)
        best = {False: None, True: None}
        if n < 2 * M:
            return best
        groups = DSU(n)
        small_count = n
        largest_internal = 0.
        for start, stop in self.plateaus:
            plateau = self.edges[start:stop]
            bridge = plateau[0][2]
            # Test against the state before *any* union at this tied weight.
            # Since the input is a tree, each pending edge joins distinct roots.
            regular = small_count == 0
            macro = regular or any(
                groups.sz[groups.root(u)] >= M and groups.sz[groups.root(v)] >= M
                for u, v, _ in plateau
            )
            if macro:
                jump = bridge / max(largest_internal, EPS)
                for policy in ((False, True) if regular else (True,)):
                    previous = best[policy]
                    if previous is None or jump >= previous[0]:
                        best[policy] = (jump, start, bridge)
            for u, v, _ in plateau:
                a, b = groups.root(u), groups.root(v)
                size = groups.sz[a] + groups.sz[b]
                small_count += int(size < M) - int(groups.sz[a] < M) - int(groups.sz[b] < M)
                groups.union(a, b)
                # Ascending edges imply this is the greatest internal edge
                # among all current components with at least M vertices.
                if size >= M:
                    largest_internal = bridge
        return best

    def candidate(self, macro=False):
        if macro not in self._candidates:
            threshold = self._thresholds[macro]
            self._candidates[macro] = None if threshold is None else self._partition(threshold)
        return self._candidates[macro]

    def root_supplement(self):
        """Try a macro candidate only when the regular candidate does not exist."""
        candidate = self.candidate()
        route = "regular"
        if candidate is None:
            route = "macro"
            candidate = self.candidate(macro=True)
        if candidate is None:
            return None, "no_candidate"
        if candidate.passes_joint():
            return candidate.labels, route + "_accepted"
        return None, route + "_rejected"

    def _partition(self, threshold):
        jump, end, bridge = threshold
        groups = DSU(len(self.points))
        for u, v, _ in self.edges[:end]:
            groups.union(u, v)
        cores = [ids for ids in groups.clusters() if len(ids) >= M]
        labels = np.full(len(self.points), -1, dtype=int)
        for index, ids in enumerate(cores):
            labels[ids] = index
        weights = [[] for _ in cores]
        for u, v, w in self.edges[:end]:
            index = labels[u]
            if index >= 0:
                weights[index].append(w)
        return Candidate(jump, bridge, self.points, cores, labels, weights)
