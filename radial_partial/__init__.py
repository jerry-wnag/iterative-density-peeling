"""Experimental multi-window ordinal graph for known-K IDP."""

import numpy as np

from radial_v31 import predict as baseline
from radial_v31 import register

from .align import solve


def predict(turns, radii, k, *, details=False, ident=True):
    """Use turns and nonnegative radii, return one physical rank per input."""
    old, info = baseline(turns, radii, k, details=True)
    c = info["global_ids"]
    t, r, _ = register(
        np.asarray(turns, dtype=float) % 1, np.asarray(radii, dtype=float), c
    )
    labels, candidate, audit = solve(t, r, int(k), c, old, ident=ident)
    if details:
        return labels, dict(audit=audit, old=old, proposal=candidate, global_ids=c)
    return labels
