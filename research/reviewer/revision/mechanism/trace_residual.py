"""Trace the first truth-straddling split in a frozen, already-scored residual base fit."""
import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path
import sys
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np


def labels_for(groups, n):
    labels = np.full(n, -1, dtype=int)
    for j, ids in enumerate(groups):
        labels[ids] = j
    assert np.min(labels) >= 0
    return labels


def splits(reference, prediction):
    return [int(v) for v in np.unique(reference)
            if np.unique(prediction[reference == v]).size > 1]


def records(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def replay(row, archive, model):
    name = row['case']
    with np.load(io.BytesIO(archive.read('cases/' + name + '.npz')), allow_pickle=False) as data:
        X, y = data['X'], data['truth']
        archived = data[row['baseline_label_reference']]
    classes = {}
    for point, category in zip(X, y):
        assert classes.setdefault(point.tobytes(), int(category)) == category
    events = []
    original_base = model._base_partition
    original_peel = model.peel_majorities
    original_iter = model.iter_density_leaves

    def traced_base(x, seed, stats, tree_for, root=False):
        if root:
            return original_base(x, seed, stats, tree_for, root)
        leaves = []
        def traced_leaves(*args):
            for ix, neighbors in original_iter(*args):
                leaves.append(ix.copy())
                yield ix, neighbors
        with patch.object(model, 'iter_density_leaves', traced_leaves):
            labels, tree = original_base(x, seed, stats, tree_for, root)
        truth = np.array([classes[t.tobytes()] for t in x])
        density = labels_for(leaves, len(x))
        fractured_density = splits(truth, density)
        fractured_base = splits(truth, labels)
        true_counts = Counter(truth.tolist())
        first_stage = 'density' if fractured_density else 'spatial' if fractured_base else 'none'
        fractions = lambda labs: ','.join(str(v) for v in sorted(labs))
        events.append(dict(case=name, policy=row['policy'], residual_event=len(events)+1,
            n_residual=len(x), n_true=len(true_counts),
            true_sizes=fractions(true_counts.values()), density_leaves=len(leaves),
            base_groups=np.unique(labels).size,
            fractured_true_at_density=fractions(fractured_density),
            fractured_true_after_base=fractions(fractured_base), first_stage=first_stage))
        return labels, tree

    def skip_residual(points, seed, initial, root_tree, refit, tree_for, stats, **kwargs):
        return original_peel(points, seed, initial, root_tree,
                             lambda subset, child_seed: (None, None), tree_for, stats, **kwargs)

    def run():
        return model.fit(X, seed=int(row['seed']), policy=row['policy'])

    with patch.object(model, '_base_partition', traced_base):
        enabled = run()
    with patch.object(model, 'peel_majorities', skip_residual):
        bypass = run()

    assert np.array_equal(enabled.labels, archived)
    exact = lambda a: int(not splits(y,a) and not splits(a,y))
    for result, arm in ((enabled,'on'),(bypass,'off')):
        assert np.unique(result.labels).size == int(row['clusters_'+arm])
        assert exact(result.labels) == int(row['exact_'+arm])
    assert len(events) == int(row['refits_on'])
    bad = next((r for r in events if r['first_stage']!='none'), None)
    out = {k:row[k] for k in ('case','group','family','policy','seed','n','old_six_set','exact_off','exact_on')}
    out.update(true_classes=np.unique(y).size, clusters_off=np.unique(bypass.labels).size,
        clusters_on=np.unique(enabled.labels).size, refits_on=len(events),
        split_true_classes_on=len(splits(y,enabled.labels)), mixed_output_clusters_on=len(splits(enabled.labels,y)),
        split_true_classes_off=len(splits(y,bypass.labels)), mixed_output_clusters_off=len(splits(bypass.labels,y)),
        mixed_class_sizes_off=';'.join(','.join(map(str,sorted(Counter(y[bypass.labels==j].tolist()).values())))
                             for j in splits(bypass.labels,y)),
        first_refit_fracture=bad['first_stage'] if bad else 'none', first_fractured_residual_n=bad['n_residual'] if bad else '',
        first_fractured_is_single_truth=int(bad['n_true']==1) if bad else '')
    return out, events


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,required=True)
    ap.add_argument('--fixtures',type=Path,required=True)
    ap.add_argument('--paired',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--six-only',action='store_true',help='Verify the 15 six-layer inputs bundled with the supplement.')
    a=ap.parse_args();sys.path.insert(0,str(a.source.resolve()))
    from idp import model
    rows=list(csv.DictReader(a.paired.open()))
    selected=[r for r in rows if r['old_six_set']=='1' or
              (r['policy']=='specialist' and r['exact_off']=='1' and r['exact_on']=='0')]
    if a.six_only: selected=[r for r in selected if r['old_six_set']=='1']
    scored=[];events=[]
    with ZipFile(a.fixtures) as archive:
        for r in selected:
            out, log = replay(r,archive,model)
            scored.append(out);events.extend(log)
    a.out.mkdir(parents=True,exist_ok=True)
    records(a.out/'case_diagnostics.csv',scored);records(a.out/'refit_events.csv',events)
    loss=[r for r in scored if r['policy']=='specialist' and r['exact_off']=='1' and r['exact_on']=='0']
    report=dict(selected_pairs=len(scored),source_inputs=len({r['case'] for r in scored}),fits=2*len(scored),
        specialist_losses=len(loss),specialist_pure_oversplits=sum(r['split_true_classes_on']>0 and r['mixed_output_clusters_on']==0 for r in loss),
        first_fracture_stage=dict(Counter(r['first_refit_fracture'] for r in loss)),
        first_fractured_residuals_single_truth=sum(r['first_fractured_is_single_truth']==1 for r in loss),
        fixtures_sha256=hashlib.sha256(a.fixtures.read_bytes()).hexdigest(),
        paired_csv_sha256=hashlib.sha256(a.paired.read_bytes()).hexdigest())
    (a.out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))

if __name__=='__main__':
    main()
