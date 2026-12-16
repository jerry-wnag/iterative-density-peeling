"""Five nested contours with one missing arc, in turns and radial units."""
import numpy as np
from idp_radial import predict

t = np.tile((np.arange(128) + .5) / 128, 5)
layers = np.repeat(np.arange(1, 6), 128)
r = layers + .12 * np.sin(6 * np.pi * t)
keep = ~((layers == 3) & (t > .2) & (t < .3))
result = predict(t[keep], r[keep], k=5)
print("Label counts (0 is unresolved):", np.bincount(result["labels"], minlength=6))
print("Virtual slots:", len(result["virtual"]))
print("Agreement with simulated layer IDs:", np.mean(result["labels"] == layers[keep]))
