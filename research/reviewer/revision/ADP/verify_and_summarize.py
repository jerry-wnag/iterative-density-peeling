"""Verify stored ADP predictions and compute the paired manuscript results."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score


def check_case(y, labels, r):
    assert labels.ndim == 1 and len(y) == len(labels) == r.n
    assert hashlib.sha256(labels.astype('<i8').tobytes()).hexdigest() == r.label_sha256
    a, counts = np.unique(y, return_counts=True)
    b = np.unique(labels[labels >= 0])
    overlaps = np.zeros((len(a), len(b)))
    for row, truth in enumerate(a):
        least = y == truth
        for col, pred in enumerate(b):
            marked = labels == pred
            overlaps[row,col] = (least & marked).sum() / (least | marked).sum()
    i, j = linear_sum_assignment(-overlaps)
    matched = np.zeros(len(a))
    matched[i] = overlaps[i,j]
    rare = matched[counts == counts.min()].mean()
    assert np.isclose(r.rare_iou, rare, rtol=0, atol=1e-14)
    assert int(r.rare_full) == int(rare == 1)
    assert r.clusters == len(b) and r.rejected == np.sum(labels < 0)
    assert np.isclose(r.coverage, np.mean(labels >= 0))
    assert np.isclose(r.ari, adjusted_rand_score(y, labels), rtol=0, atol=2e-14)
    assert int(r.exact) == int(np.all(matched == 1))


def main():
    ap = argparse.ArgumentParser()
    for key in ('reviewer','fixtures','sydney','shell','out'):
        ap.add_argument('--'+key, type=Path, required=True)
    args = ap.parse_args()
    grouped = []
    data = {}
    for mode in ('raw','dedup'):
        rows = pd.read_csv(args.out / mode / 'per_case.csv')
        assert len(rows) == 571 and rows.case.is_unique
        with np.load(args.out / mode / 'labels.npz') as preds, ZipFile(args.fixtures) as hist, ZipFile(args.sydney) as syd, ZipFile(args.shell) as shell:
            for r in rows.itertuples():
                arc = syd if r.group=='sydney' else shell if r.group=='shell' else hist
                member = ('' if r.group in ('sydney','shell') else 'cases/') + r.case + '.npz'
                payload = arc.read(member)
                assert hashlib.sha256(payload).hexdigest() == r.input_sha256
                with np.load(io.BytesIO(payload)) as f:
                    x = f['X']
                    y = f['truth' if 'truth' in f else 'y']
                    assert len(x)-len(np.unique(x,axis=0)) == r.exact_duplicate_rows
                if r.fit_status == 'ok':
                    check_case(y, preds[r.case], r)
                else:
                    assert r.case not in preds.files and pd.isna(r.ari) and pd.isna(r.rare_iou)
            assert len(preds.files) == (rows.fit_status == 'ok').sum()
        data[mode] = rows.set_index('case')
    align = data['raw'].join(data['dedup'], lsuffix='_raw', rsuffix='_dedup', validate='one_to_one')
    unaffected = align[align.exact_duplicate_rows_raw == 0]
    assert len(unaffected)==544
    assert (unaffected.label_sha256_raw==unaffected.label_sha256_dedup).all()
    assert all(align[align.fit_status_raw != 'ok'].group_raw == 'cd4cd8')
    assert (data['dedup'].fit_status=='ok').all()
    grid = pd.read_csv(args.reviewer / 'data/grid_per_case.csv')
    syd = pd.read_csv(args.reviewer / 'data/sydney_heldout.csv').assign(group='sydney')
    shell = pd.read_csv(args.reviewer / 'data/shell_heldout.csv').assign(group='shell')
    grid = pd.concat([grid,syd,shell], ignore_index=True)
    for policy in ('archive','specialist'):
        match=grid[grid.config==policy].copy().set_index('case')
        assert set(match.index)==set(align.index)
        data[policy]=match
    flow_success=set(align[(align.group_raw=='cd4cd8')&(align.fit_status_raw=='ok')].index)
    for name,t in data.items():
        for group, idx in [(g,t.group==g) for g in ('single','iid','regular','cd4cd8','sydney','shell')]+[('rings',t.group.isin(['iid','regular'])),('flow_raw_matched',t.index.isin(flow_success))]:
            q=t[idx]
            grouped.append(dict(method=name,group=group,n=len(q),successful=q.ari.count(),rare_iou=q.rare_iou.mean(),rare_full=int((q.rare_iou==1.).sum()),ari=q.ari.mean(),exact=int(q.exact.sum()),strict=int(((q.clusters==1)&(q.rejected==0)).sum()) if group=='single' else None))
    pd.DataFrame(grouped).to_csv(args.out/'summary.csv', index=False)
    audit={'raw_success':int((data['raw'].fit_status=='ok').sum()),'dedup_success':int((data['dedup'].fit_status=='ok').sum()),'same_label_hash_on_complete_inputs':len(unaffected),'raw_failed_with_duplicates':len(align)-len(unaffected),'nonmissing_predictions_rescored':sum(s.ari.count() for s in (data['raw'],data['dedup']))}
    (args.out/'verification.json').write_text(json.dumps(audit,indent=2,default=int)+'\n')


if __name__ == '__main__':
    main()
