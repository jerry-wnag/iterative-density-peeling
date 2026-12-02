"""Generate a fixed, labelled suite of nested curves and surfaces."""
import csv
from hashlib import sha256
import io
from pathlib import Path
from zipfile import ZipFile, ZIP_STORED

import numpy as np

HERE = Path(__file__).resolve().parent
FAMILIES = ("sheared_curve_2d", "sheared_surface_3d")
COUNTS = ((192, 80, 32, 12), (768, 128, 32, 8))
GAPS = (.30, .60)


def transform(latent):
    x, y = latent[:, 0], latent[:, 1]
    if latent.shape[1] == 2:
        return np.column_stack((1.35*x + .33*np.sin(1.7*y) + .10*y*y, .78*y))
    z = latent[:, 2]
    return np.column_stack((1.38*x + .30*np.sin(1.8*y) + .09*z*z,
                            .88*y + .27*np.sin(1.4*z) + .07*z*z, .72*z))


def generate(dimension, counts, gap, seed):
    rng = np.random.default_rng(seed)
    step = np.array((.045, -.035, .025))[:dimension]
    points, truth = [], []
    for level, n in enumerate(counts):
        directions = rng.normal(size=(n, dimension))
        directions /= np.linalg.norm(directions, axis=1)[:, None]
        radius = 1 + level*gap + rng.uniform(-.018, .018, n)
        points.append(transform(radius[:, None]*directions + level*step))
        truth.extend([level]*n)
    q, r = np.linalg.qr(rng.normal(size=(dimension, dimension)))
    q = q * np.sign(np.diag(r))
    points = np.vstack(points) @ q + rng.uniform(-.75, .75, dimension)
    order = rng.permutation(len(points))
    return np.ascontiguousarray(points[order]), np.array(truth, dtype=np.int64)[order]


def main():
    rows = []
    with ZipFile(HERE / 'inputs.zip', 'w', compression=ZIP_STORED) as dest:
        for f, family in enumerate(FAMILIES):
            for g, gap in enumerate(GAPS):
                for h, counts in enumerate(COUNTS):
                    for replicate in range(8):
                        seed = 83174000271 + 10000*f + 1000*g + 100*h + replicate
                        case = f'{family}_g{g}_c{h}_r{replicate}'
                        x, y = generate(f+2, counts, gap, seed)
                        data = io.BytesIO()
                        np.savez_compressed(data, X=x, y=y)
                        raw = data.getvalue()
                        dest.writestr(case+'.npz', raw)
                        rows.append(dict(case=case, family=family, gap=gap, n=len(y), d=f+2,
                                         sizes='|'.join(map(str,counts)), replicate=replicate, seed=seed,
                                         fit_seed=seed+7700003, sha256=sha256(raw).hexdigest()))
    with (HERE/'manifest.csv').open('w', encoding='utf-8', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
