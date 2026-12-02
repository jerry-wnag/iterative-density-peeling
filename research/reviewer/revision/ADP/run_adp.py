"""Recompute the matched ADP baseline with the original reviewer archive and release fixtures."""
import argparse
import csv
import hashlib
import io
import json
import os
import platform
import sys
import time
import warnings
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from zipfile import ZipFile

for variable in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'LOKY_MAX_CPU_COUNT'):
    os.environ[variable] = '1'

import numpy as np
import scipy
import sklearn
from dadapy.clustering import Clustering


def load_csv(path):
    with path.open(encoding='utf-8', newline='') as file:
        return list(csv.DictReader(file))


def write_csv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def run(item):
    case, group, n, fixture_path, score_path, member, expected_hash, dedup = item
    sys.path.insert(0, str(score_path))
    from run_baselines import score

    with ZipFile(fixture_path) as source:
        contents = source.read(member)
    if expected_hash and hashlib.sha256(contents).hexdigest() != expected_hash:
        raise ValueError(f'Transfer fixture mismatch for {case}')
    with np.load(io.BytesIO(contents), allow_pickle=False) as fixture:
        x = fixture['X']
        assert len(x) == n
        unique, inverse = np.unique(x, axis=0, return_inverse=True)
        duplicates = len(x) - len(unique)
        warning_rows = []
        start = time.perf_counter()
        result = dict(case=case, group=group, n=n, fit_status='ok', exact_duplicate_rows=duplicates,
                      input_sha256=hashlib.sha256(contents).hexdigest(), label_sha256='',
                      seconds=None, warnings='', rare_iou=None, rare_full=None, ari=None,
                      coverage=None, clusters=None, rejected=None, exact=None)
        try:
            with warnings.catch_warnings(record=True) as warning_rows:
                warnings.simplefilter('once')
                data = Clustering(coordinates=x, n_jobs=1, rng_seed=42)
                if dedup and duplicates:
                    data.remove_identical_points()
                    assert np.array_equal(data.X,unique)
                labels = np.asarray(data.compute_clustering_ADP(Z=1.65, halo=False, v2=False))
                if dedup and duplicates:
                    labels = labels[inverse.reshape(-1)]
                if labels.shape != (n,) or not np.issubdtype(labels.dtype, np.integer):
                    raise ValueError('Invalid prediction array')
                result['seconds'] = time.perf_counter() - start
            # First access to truth is after the complete fit.
            result.update(score(fixture['truth' if 'truth' in fixture else 'y'], labels))
            canonical = labels.astype('<i8', copy=False)
            result['label_sha256'] = hashlib.sha256(canonical.tobytes()).hexdigest()
        except Exception as exc:
            result['fit_status'] = f'{type(exc).__name__}: {exc}'
            result['seconds'] = time.perf_counter() - start
            canonical = None
        result['warnings'] = ' | '.join(sorted({str(item.message).splitlines()[0] for item in warning_rows}))
    return result, canonical


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reviewer', type=Path, required=True, help='unpacked reviewer supplement root')
    ap.add_argument('--fixtures', type=Path, required=True, help='validation/fixtures.zip in IDP 0.3.0 release')
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--sydney', type=Path, help='external/inputs.zip in the IDP grid and transfer release')
    ap.add_argument('--shell', type=Path, help='shell/inputs.zip in the same release')
    ap.add_argument('--deduplicate', action='store_true', help='separate sensitivity run using the upstream exact duplicate handler')
    args = ap.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    grid = args.reviewer / 'data/grid_per_case.csv'
    rows = [r for r in load_csv(grid) if r['config'] == 'archive']
    assert Counter(r['group'] for r in rows) == {'single':375, 'regular':45, 'iid':45, 'cd4cd8':30}
    assert len({r['case'] for r in rows}) == len(rows)
    score_path = (args.reviewer / 'revision/grid').resolve()
    jobs = [(r['case'], r['group'], int(r['n']), args.fixtures, score_path, f"cases/{r['case']}.npz", None, args.deduplicate) for r in rows]
    for group, path, manifest in [('sydney',args.sydney,'sydney_manifest.csv'), ('shell',args.shell,'shell_manifest.csv')]:
        if path:
            with ZipFile(path) as archive:
                members = {Path(m).stem:m for m in archive.namelist() if m.endswith('.npz')}
            for r in load_csv(args.reviewer / 'data' / manifest):
                jobs.append((r['case'], group, int(r['n']), path, score_path, members[r['case']], r['sha256'], args.deduplicate))
    records = []
    predictions = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,(result, labels) in enumerate(pool.map(run, jobs, chunksize=1),1):
            records.append(result)
            if labels is not None:
                predictions[result['case']] = labels
            if i % 50 == 0:
                print(i, flush=True)
    write_csv(args.out / 'per_case.csv', records)
    np.savez_compressed(args.out / 'labels.npz', **predictions)
    metadata = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    sklearn=sklearn.__version__, dadapy_source='947c05da90dfcffa8e642bf9ce4a238286ef2edc',
                    fixtures_sha256=hashlib.sha256(args.fixtures.read_bytes()).hexdigest(),
                    historical_grid_sha256=hashlib.sha256(grid.read_bytes()).hexdigest(), workers=args.workers,
                    sydney_sha256=hashlib.sha256(args.sydney.read_bytes()).hexdigest() if args.sydney else None,
                    shell_sha256=hashlib.sha256(args.shell.read_bytes()).hexdigest() if args.shell else None,
                    deduplicate=args.deduplicate,
                    statuses=dict(Counter(r['fit_status'] for r in records)))
    (args.out / 'metadata.json').write_text(json.dumps(metadata, indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
