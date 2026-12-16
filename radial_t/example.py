"""Run from the repository root with python -m radial_t.example."""
import numpy as np

from . import predict


def contours():
    turns = np.tile((np.arange(128) + 0.5) / 128, 5)
    layers = np.repeat(np.arange(1, 6), 128)
    radii = layers + 0.12 * np.sin(6 * np.pi * turns)
    keep = ~((layers == 3) & (turns > 0.2) & (turns < 0.3))
    return turns[keep], radii[keep], layers[keep]


if __name__ == "__main__":
    t, r, expected = contours()
    labels = predict(t, r, k=5)
    print("Label counts (0 is unresolved):", np.bincount(labels, minlength=6))
    print("Agreement with simulated layer IDs:", np.mean(labels == expected))
