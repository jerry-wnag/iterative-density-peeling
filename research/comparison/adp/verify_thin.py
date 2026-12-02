"""Check thinned point-set hashes and all 315 saved predictions by a second evaluation path."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from verify import independent

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--lidar',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    df=pd.read_csv(args.out/'per_case.csv')
    checked=0
    with np.load(args.out/'labels.npz') as preds, ZipFile(args.lidar/'inputs/scans.zip') as archive:
        for (case,rep,size),rows in df.groupby(['case','replicate','returns']):
            with np.load(BytesIO(archive.read(case+'.npz'))) as d:
                y,x,full=d['y'],d['X'],d['full_scan_row']
            truth,counts=np.unique(y,return_counts=True)
            target=truth[np.argmin(counts)]
            scan=int(case.split('_')[-1])
            target_rows=[(sha256(f'idp-independent-thin-v1/{scan}/{rep}/{k}'.encode()).hexdigest(),k)
                         for k in full[y==target]]
            chosen=[k[1] for k in sorted(target_rows)[:size]]
            idx=np.flatnonzero((y!=target)|np.isin(full,chosen))
            truth=y[idx]
            assert sum(truth==target)==size
            classes, counts = np.unique(truth, return_counts=True)
            assert (classes[counts==counts.min()] == [target]).all() and np.sum(counts==counts.min())==1
            assert set(rows.x_sha256)=={sha256(np.ascontiguousarray(x[idx],dtype='<f8').tobytes()).hexdigest()}
            for row in rows.itertuples(index=False):
                z=float(row.config.removeprefix('ADP_Z'))
                p=preds[f'{case}_{size}_{rep}_{z}']
                assert len(p)==len(truth) and sha256(p.astype('<i8').tobytes()).hexdigest()==row.label_sha256
                v=independent(truth,p)
                assert np.isclose(v['rare_iou'],row.target_iou,atol=1e-12,rtol=0) and np.isclose(v['ari'],row.ari,atol=1e-12,rtol=0) and v['exact']==row.exact
                checked+=1
    assert checked==315
    df['target_exact']=(df.target_iou==1).astype(int)
    df.groupby(['config','returns']).agg(n=('case','size'),complete_target=('target_exact','sum'),mean_target_iou=('target_iou','mean'),mean_ari=('ari','mean')).reset_index().to_csv(args.out/'summary.csv',index=False)
    (args.out/'verification.json').write_text(json.dumps(dict(input_variants=105,verified_point_predictions=checked),indent=2)+'\n')
if __name__=='__main__':
    main()
