"""Run both frozen workpoints on two separated four-point islands."""
import json

import numpy as np

from idp import POLICIES, fit

square = np.array([[0., 0.], [0., 1.], [1., 0.], [1., 1.]])
points = np.vstack((square, square + [12., 0.]))
for policy in POLICIES:
    result = fit(points, seed=42, policy=policy)
    print(json.dumps({"policy": policy, "labels": result.labels.tolist(),
                      "residual_refits": result.stats.residual_refits,
                      "witness_fallback_labels": result.stats.witness_fallback_labels}))
