"""Experimental IDP T for ordered, nested contours in the plane."""
import numpy as np

from .verify import compare


def predict(turns, radii, k, mode="T"):
    """Return a label per input point, with zero reserved for unresolved points.

    Angles are in turns. All radii must refer to the same origin.
    Specify T for the new check, V for deferred slots or B for the baseline.
    C, E and U are ablations described in the experiment notes.
    """
    t = np.asarray(turns, dtype=float)
    r = np.asarray(radii, dtype=float)
    if (t.ndim != 1 or not t.size or t.shape != r.shape
            or not np.isfinite(t).all() or not np.isfinite(r).all() or (r < 0).any()):
        raise ValueError("Expected finite vectors of equal length and nonnegative radii")
    if (isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer))
            or not 2 <= k <= len(t)):
        raise ValueError("Expected an integer layer count between 2 and the point count")
    if mode not in ("B", "V", "C", "E", "T", "U"):
        raise ValueError("Unknown experimental mode")
    return compare(t, r, int(k), modes=mode)[0][mode]
