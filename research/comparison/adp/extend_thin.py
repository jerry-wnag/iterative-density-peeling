"""Apply official ADP at three fixed operating points to the paired LiDAR thinning design."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import io
import os
from pathlib import Path
import sys
from zipfile import ZipFile

for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','LOKY_MAX_CPU_COUNT']:
    os.environ[var]='1'

import numpy as np
from dadapy.clustering import Clustering

def fit_case(job):
    lidar,case,scan,size,rep,fixture_hash=job
    sys.path.insert(0,str(lidar))
    from run import measure
    with ZipFile(lidar/'inputs/scans.zip') as archive:
        raw=archive.read(case+'.npz')
        assert sha256(raw).hexdigest()==fixture_hash
    with np.load(io.BytesIO(raw),allow_pickle=False) as d:
        x,y,full=d['X'],d['y'],d['full_scan_row']
    classes,counts=np.unique(y,return_counts=True)
    target=classes[counts.argmin()]
    ids=np.flatnonzero(y==target)
    order=sorted(ids,key=lambda i:sha256(f'idp-independent-thin-v1/{scan}/{rep}/{full[i]}'.encode()).digest())
    keep=y!=target
    keep[order[:size]]=True
    x,y=x[keep],y[keep]
    assert np.sum(y==target)==size
    assert len(np.unique(x,axis=0))==len(x)
    data=Clustering(coordinates=x,n_jobs=1,rng_seed=42)
    features_hash=sha256(np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()
    rows, predictions=[],{}
    for z in (1.65,2.0,5.0):
        p=np.array(data.compute_clustering_ADP(Z=z,halo=False,v2=False),dtype='<i8')
        assert p.shape==(len(y),)
        rows.append(dict(case=case,scan=scan,returns=size,replicate=rep,config=f'ADP_Z{z}',
                        x_sha256=features_hash,label_sha256=sha256(p.tobytes()).hexdigest(),
                        **measure(y,p,target)))
        predictions[f'{case}_{size}_{rep}_{z}']=p
    return rows,predictions

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--lidar',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--workers',type=int,default=3)
    args=p.parse_args()
    with (args.lidar/'inputs/sydney_manifest.csv').open() as f:
        manifest=list(csv.DictReader(f))
    jobs=[(args.lidar,r['case'],int(r['scan_id']),size,rep,r['sha256']) for r in manifest if int(r['smallest_retained'])>16 for size in [4,8,16] for rep in range(5)]
    assert len(jobs)==105
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[]; labels={}
    with ProcessPoolExecutor(args.workers) as pool:
        for case_rows,preds in pool.map(fit_case,jobs):
            rows.extend(case_rows); labels.update(preds)
    with (args.out/'per_case.csv').open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    np.savez_compressed(args.out/'labels.npz',**labels)
if __name__=='__main__':
    main()
