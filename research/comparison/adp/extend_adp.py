"""DADApy authors' ADP on unchanged project real-data fixtures."""
import argparse
import csv
import hashlib
import io
import os
from pathlib import Path
import sys
import warnings
from zipfile import ZipFile
from concurrent.futures import ProcessPoolExecutor

for variable in ["OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "LOKY_MAX_CPU_COUNT"]:
    os.environ[variable] = "1"

import numpy as np
from dadapy.clustering import Clustering

Z_VALUES = (1.65, 1.0, 2.0, 3.0, 5.0)

def fit(job):
    archive, member, cohort, score_dir = job
    sys.path.insert(0, str(score_dir))
    from run_baselines import score
    with ZipFile(archive) as handle:
        contents = handle.read(member)
    with np.load(io.BytesIO(contents), allow_pickle=False) as data:
        x = data['X']
        unique, inverse = np.unique(x, axis=0, return_inverse=True)
        duplicates = len(x) - len(unique)
        rows, preds = [], {}
        case = Path(member).stem
        for variant, vals in [('dedup',Z_VALUES), ('raw',(1.65,))] if duplicates else [('dedup',Z_VALUES)]:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('once')
                model = Clustering(coordinates=x, n_jobs=1, rng_seed=42)
                if variant=='dedup' and duplicates:
                    model.remove_identical_points()
                    assert np.array_equal(model.X, unique)
                for z in vals:
                    row = dict(case=case, cohort=cohort, variant=variant, z=z, input_sha256=hashlib.sha256(contents).hexdigest(),
                               n=len(x), duplicated_rows=duplicates, success=0, error='', ari='', rare_iou='', rare_full='', exact='', clusters='', coverage='', rejected='', label_sha256='')
                    try:
                        labels = np.array(model.compute_clustering_ADP(Z=z,halo=False,v2=False),dtype='<i8')
                        if variant=='dedup' and duplicates:
                            labels = labels[inverse.ravel()]
                        assert labels.shape==(len(x),)
                        row.update(score(data['truth' if 'truth' in data else 'y'],labels))
                        row['success'] = 1
                        row['label_sha256'] = hashlib.sha256(labels.tobytes()).hexdigest()
                        preds[f'{case}_{variant}_{z}'] = labels
                    except Exception as exc:
                        row['error'] = f'{type(exc).__name__}: {exc}'
                    rows.append(row)
        return rows,preds

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--fixtures',type=Path,required=True)
    p.add_argument('--external',type=Path,required=True)
    p.add_argument('--score-dir',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--workers',type=int,default=3)
    args=p.parse_args()
    tasks=[]
    with ZipFile(args.fixtures) as archive:
        for member in sorted(archive.namelist()):
            if 'sydney_' in member and member.endswith('_xyz.npz'):
                cohort='sydney_development'
            elif 'cd4_cd8_' in member:
                cohort='flow_binary'
            elif 'cd4_subtypes_' in member:
                cohort='flow_four_subtypes'
            else:
                continue
            tasks.append((args.fixtures,member,cohort,args.score_dir))
    with ZipFile(args.external) as archive:
        tasks += [(args.external,m,'sydney_transfer',args.score_dir) for m in sorted(archive.namelist()) if m.endswith('.npz')]
    assert len(tasks)==55
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[]; preds={}
    with ProcessPoolExecutor(args.workers) as workers:
        for case_rows,case_preds in workers.map(fit,tasks):
            rows.extend(case_rows);preds.update(case_preds)
    with (args.out/'per_case.csv').open('w',newline='') as file:
        writer = csv.DictWriter(file,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    np.savez_compressed(args.out/'labels.npz',**preds)

if __name__=='__main__':
    main()
