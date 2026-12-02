"""Track each observed smallest object in the complete original scans across stages."""
from io import BytesIO
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform
from scipy.sparse.csgraph import minimum_spanning_tree
from sklearn.cluster import HDBSCAN

from run import ROOT, measure
from idp import fit
from idp.density import iter_density_leaves

import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--fresh',action='store_true')
args=parser.parse_args()
rows=[]
inputs=ROOT/('fresh/inputs.zip' if args.fresh else 'inputs/scans.zip')
with zipfile.ZipFile(inputs) as pack:
    for path in sorted(pack.namelist()):
        with np.load(BytesIO(pack.read(path))) as d:
            X,y,names=d["X"],d["y"],d["objects"]
        seed=20261201
        leaves=np.zeros(len(y),dtype=int)
        for number,(index,_) in enumerate(iter_density_leaves(X,seed)):
            leaves[index]=number
        labels={"density_leaves":leaves}
        labels["base_only"]=fit(X,seed=seed,policy="specialist",use_spr=False).labels
        for policy in ["archive","specialist"]:
            labels[policy]=fit(X,seed=seed,policy=policy).labels
        labels["HDB_A"]=HDBSCAN(min_cluster_size=4,min_samples=4,allow_single_cluster=False,n_jobs=1,copy=True).fit_predict(X)
        scan=int(Path(path).stem.split('_')[-1])
        classes,counts=np.unique(y,return_counts=True)
        for target in classes[counts==counts.min()]:
            target_points=X[y==target]
            nearest=float(cKDTree(X[y!=target]).query(target_points)[0].min())
            unique_points=np.unique(target_points,axis=0)
            longest=float(minimum_spanning_tree(squareform(pdist(unique_points))).data.max()) if len(unique_points)>1 else 0.
            for stage,partition in labels.items():
                target_groups,overlap=np.unique(partition[y==target],return_counts=True)
                top=target_groups[overlap.argmax()]
                dominant=np.unique(y[partition==top],return_counts=True) if top>=0 else ([],[])
                metrics=measure(y,partition,target)
                # A zero-IoU assignment in a rectangular Hungarian problem can be arbitrary.
                # top group counts describe actual assignments independently of that bookkeeping.
                rows.append(dict(scan=scan,object=names[target],stage=stage,target_n=len(target_points),
                                 target_iou=metrics['target_iou'],parts=np.sum(target_groups>=0),
                                 target_noise=metrics['target_rejected'],dominant_pred_label=top,
                                 top_group_target=int(overlap.max()),top_group_all=int(np.sum(partition==top)),
                                 top_group_truth='|'.join(f'{names[t]}={n}' for t,n in zip(*dominant)),
                                 gap=nearest,longest=longest,ratio=nearest/longest if longest else np.nan))
out=pd.DataFrame(rows)
out.to_csv(ROOT/('fresh/natural_target_stages.csv' if args.fresh else 'results/natural_target_stages.csv'),index=False)
v=out[out.scan.isin([2738,3983,4868,5563,6783])]
print(v[['scan','object','stage','target_iou','parts','top_group_target','top_group_all','top_group_truth']].to_string(index=False))
