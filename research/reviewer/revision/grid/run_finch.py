"""Benchmark the authors' unmodified FINCH Python implementation at two hierarchy endpoints."""
from run_baselines import score, load
from concurrent.futures import ProcessPoolExecutor
from zipfile import ZipFile
from pathlib import Path
import argparse, csv, hashlib
import numpy as np
from finch import FINCH

def fit_case(job):
    zpath,member,case,group=job
    X,y=load(zpath,member)
    partitions,counts,_=FINCH(X,req_clust=None,distance='euclidean',ensure_early_exit=True,verbose=False,random_state=0)
    partitions=np.asarray(partitions).reshape(len(X),-1)
    assert partitions.shape[1]==len(counts)
    return [dict(case=case,group=group,n=len(y),config=name,levels=len(counts),label_hash=hashlib.sha256(
            partitions[:,idx].astype('<i8').tobytes()).hexdigest(),**score(y,partitions[:,idx])) for name,idx in [('FINCH_first',0),('FINCH_last',-1)]]

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['fixtures','sydney','shell','grid','out']: ap.add_argument('--'+name,type=Path,required=True)
    ap.add_argument('--workers',type=int,default=3);args=ap.parse_args()
    with args.grid.open() as f:
        jobs=[(args.fixtures,'cases/'+r['case']+'.npz',r['case'],r['group']) for r in csv.DictReader(f) if r['config']=='archive']
    for zpath,group in [(args.sydney,'sydney_heldout'),(args.shell,'shell')]:
        with ZipFile(zpath) as z: jobs.extend((zpath,m,Path(m).stem,group) for m in z.namelist() if m.endswith('.npz'))
    assert len(jobs)==571
    with ProcessPoolExecutor(max_workers=args.workers) as pool, args.out.open('w',newline='') as dest:
        writer=None
        for rows in pool.map(fit_case,jobs):
            if writer is None:
                writer=csv.DictWriter(dest,fieldnames=rows[0]);writer.writeheader()
            writer.writerows(rows)
if __name__=='__main__': main()
