"""IDP radial B. Angles in turns, distances from a common origin."""
import numpy as np

from . import gap06
from .transfer import nearest

__version__ = "3.0.0"


def predict(turns, radii, k, *, fill=True):
    """Return B's diagnostics, raw labels and final labels in input order.

    Provide the layer count as a positive integer. Zero denotes an
    unresolved label. Set fill=False to disable measured-arc transfer.
    """
    t = np.asarray(turns, dtype=float)
    r = np.asarray(radii, dtype=float)
    if (t.ndim != 1 or not t.size or t.shape != r.shape
            or not np.all(np.isfinite(t)) or not np.all(np.isfinite(r))
            or np.any(r < 0)):
        raise ValueError("Expected nonempty equal-length vectors of finite turns and nonnegative radii")
    if (isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer))
            or not 1 <= k <= t.size):
        raise ValueError("k must be a positive integer no larger than the number of points")
    sector = 1 + np.floor((t % 1) * 128).astype(int)
    result = gap06.predict(sector, r, int(k))
    labels = result["pred"].copy()
    missing = labels == 0
    if fill and missing.any():
        labels[missing] = nearest(t[missing], r[missing], sector, r, labels)[0]
    result["labels"] = labels
    return result
