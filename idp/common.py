"""Shared constants and graph operations from the frozen algorithm."""
import numpy as np

K = 3
M = 4
B = 2.5
EPS = 1e-9


def upper_fence(values):
    q1, q3 = np.quantile(values, [.25, .75])
    return float(q3 + 1.5 * (q3 - q1))


class DSU:
    """Disjoint sets with stable component order by first input row."""

    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def root(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        a, b = self.root(a), self.root(b)
        if a == b:
            return
        if self.sz[a] < self.sz[b]:
            a, b = b, a
        self.p[b] = a
        self.sz[a] += self.sz[b]

    def clusters(self):
        groups = {}
        for row in range(len(self.p)):
            groups.setdefault(self.root(row), []).append(row)
        return [np.array(group, dtype=int) for group in groups.values()]
