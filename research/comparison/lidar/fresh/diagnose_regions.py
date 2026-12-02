"""Post-scoring mechanism readout on preexisting base regions that contain a smallest target."""
from pathlib import Path
from io import BytesIO
from zipfile import ZipFile
import sys
import json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from run import fit, measure
from idp.spatial import Spatial
from idp.majority import _centroid_levels, _specialist_core
from idp.density import knn
from idp.common import EPS
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
import numpy as np

rows=[]
with ZipFile(HERE/'inputs.zip') as z:
    for member in z.namelist():
        with np.load(BytesIO(z.read(member))) as source:
            X,y=source['X'],source['y']
            names=source['objects']
        classes,counts=np.unique(y,return_counts=True)
        target=classes[counts.argmin()]
        labels=fit(X,policy='specialist',seed=20261201,use_spr=False).labels
        base_labels,n=np.unique(labels[y==target],return_counts=True)
        label=base_labels[n.argmax()]
        sel=labels==label
        x=X[sel];t=(y[sel]==target)
        tree=Spatial(x)
        levels=_centroid_levels(tree)
        radii=tree.neighbor_distances[:,1] if len(x)>=8 else None
        ratio_pass=scale_pass=eligible=0
        isolating=0
        complement=None
        for cut in np.unique(levels)[1:]:
            inside=levels<cut
            if sum(inside)<=len(x)//2 or sum(~inside)<4:continue
            eligible+=1
            scale=max(levels[inside].max(),radii[inside].max())
            ratio=float(cut/max(EPS,scale))
            if ratio>1:ratio_pass+=1
            density_ratio=float(np.quantile(knn(x[~inside])[1][:,1],.25)/max(np.quantile(radii[inside],.75),EPS))
            if ratio>1 and density_ratio>1:scale_pass+=1
            if not np.any(t & inside):isolating+=1
            if np.array_equal(t,~inside):
                complement=dict(size=int(inside.sum()),gap_to_scale=ratio,density_ratio=density_ratio)
        core,witness=(_specialist_core(tree) if len(x)>=8 else (None,False))
        mini=tree.candidate() if len(x)>=8 else None
        rows.append(dict(case=Path(member).stem,target=names[target].item() if hasattr(names[target],'item') else str(names[target]),
                         base_region=len(x),n_target=int(sum(t)),base_target_parts=int(len(n)),eligible=eligible,
                         outer_gap_passes=ratio_pass,both_pass=scale_pass,all_target_outside=isolating,
                         complement_candidate=complement,accepted_size=None if core is None else len(core),
                         accepted_target_points=None if core is None else int(np.sum(t[core])),
                         witness=bool(witness),internal_gap_candidate_jump=None if mini is None else float(mini.jump)))
(HERE/'region_trace.json').write_text(json.dumps(rows,indent=2))
print('\n'.join(str(r) for r in rows))
