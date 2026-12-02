"""Apply the five real-data DADApy ADP settings to all published ring, shell and single controls."""
import argparse
import csv
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from zipfile import ZipFile
from extend_adp import fit
import numpy as np

def main():
    p = argparse.ArgumentParser()
    for name in ['fixtures','shell','grid','score-dir','out']:
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    with args.grid.open() as source:
        grid=list(csv.DictReader(source))
    tasks=[(args.fixtures, f"cases/{row['case']}.npz",row['group'], args.score_dir) for row in grid
            if row['config']=='archive' and row['group'] in ['regular','iid','single']]
    with ZipFile(args.shell) as archive:
        tasks.extend((args.shell,m,'shell',args.score_dir) for m in sorted(archive.namelist()) if m.endswith('.npz'))
    assert len(tasks)==529
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[]; preds={}
    with ProcessPoolExecutor(args.workers) as workers:
        for case_rows,case_preds in workers.map(fit,tasks):
            rows.extend(case_rows);preds.update(case_preds)
    with (args.out/'per_case.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    np.savez_compressed(args.out/'labels.npz',**preds)
if __name__=='__main__':
    main()
