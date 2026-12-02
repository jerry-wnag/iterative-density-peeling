"""Evaluate both frozen IDP policies and juxtapose independently published ARIs."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import urllib.request

import numpy as np
from scipy.io import arff
from sklearn.metrics import adjusted_rand_score
from idp import fit_predict

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    label_sets = {}
    results = []
    with Path(__file__).with_name('sources.csv').open() as f:
        inputs = list(csv.DictReader(f))
    for row in inputs:
        if row['status'] != 'available':
            continue
        name = row['case']
        path = args.cache / (name + '.arff')
        if not path.is_file():
            path.write_bytes(urllib.request.urlopen(row['source_url'], timeout=45).read())
        content = path.read_bytes()
        if hashlib.sha256(content).hexdigest() != row['sha256']:
            raise ValueError('Input hash mismatch for ' + name)
        data, metadata = arff.loadarff(io.StringIO(content.decode('utf-8-sig')))
        a, b, label = metadata.names()
        coordinates = np.column_stack([data[a], data[b]])
        _, truth = np.unique(data[label], return_inverse=True)
        if len(truth) != int(row['expected_n']) or len(set(truth)) != int(row['expected_k']):
            raise ValueError('Dataset dimensions differ from published description: ' + name)
        label_sets[name + '_reference'] = truth
        for scaling in ('raw', 'unit_range'):
            X = coordinates if scaling == 'raw' else (coordinates - coordinates.min(axis=0))/np.ptp(coordinates, axis=0)
            for policy in ('archive', 'specialist'):
                labels = fit_predict(X, policy=policy, seed=0)
                label_sets['_'.join([name,scaling,policy])] = labels
                results.append(dict(case=name,scaling=scaling,policy=policy,n=len(truth),reference_k=len(set(truth)),
                    predicted_k=len(set(labels)),idp_ari=adjusted_rand_score(truth,labels),
                    third_party_published_DBSCAN_DPC_ari=row['DBSCAN_DPC_published_ari']))
    with (args.out/'per_case.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=results[0]); writer.writeheader(); writer.writerows(results)
    np.savez_compressed(args.out/'idp_labels.npz', **label_sets)
if __name__ == '__main__':
    main()
