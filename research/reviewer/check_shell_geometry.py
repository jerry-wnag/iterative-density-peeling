"""Regenerate each synthetic input and verify its archived rare-component diagnostic."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import cdist, pdist

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'code'))
from shell_generator import generate


def main():
    with (ROOT / 'data' / 'shell_manifest.csv').open(newline='') as stream:
        manifest = list(csv.DictReader(stream))
    with (ROOT / 'data' / 'shell_geometry.csv').open(newline='') as stream:
        expected = {r['case']: r for r in csv.DictReader(stream)}
    if len(manifest) != 64 or set(expected) != {r['case'] for r in manifest}:
        raise ValueError('Unexpected shell manifest')
    for row in manifest:
        sizes = tuple(map(int,row['sizes'].split('|')))
        X,y = generate(int(row['d']),sizes,float(row['gap']),int(row['seed']))
        if len(set(sizes)) != len(sizes):
            raise ValueError('Diagnostic assumes a unique smallest layer')
        smallest = int(np.argmin(sizes))
        distances = []
        bottlenecks = []
        for j in range(len(sizes)):
            points = X[y==j]
            distances.append(float(cdist(points,X[y!=j]).min()))
            bottlenecks.append(float(linkage(pdist(points), method='single')[-1,2]))
        rare = distances[smallest] / bottlenecks[smallest]
        all_layers = min(distances) / max(bottlenecks)
        ref = expected[row['case']]
        comparisons = [('rare',rare),('global',all_layers)]
        for prefix,value in comparisons:
            if not np.isclose(value,float(ref[prefix+'_D_over_L']),rtol=1e-10,atol=1e-12):
                raise ValueError(f"Geometry mismatch for {row['case']} ({prefix})")
        if (rare>1) != bool(int(ref['rare_threshold'])) or (all_layers>1) != bool(int(ref['all_threshold'])):
            raise ValueError(f"Threshold mismatch for {row['case']}")
    print(f'Verified all {len(manifest)} rare-component and global threshold diagnostics.')


if __name__ == '__main__':
    main()
