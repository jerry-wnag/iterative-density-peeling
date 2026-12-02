"""Compare both workpoints to independently stored synthetic predictions."""
from pathlib import Path
import csv
import unittest

import numpy as np

from idp import fit_predict


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / 'research/reviewer/figures/examples'


class ArchivedPredictionTests(unittest.TestCase):
    def test_original_per_point_labels(self):
        # These cases retain known imperfect partitions as regression references.
        seeds = {}
        base = ROOT / 'research/reviewer'
        for filename, field in [('revision/ablation/per_case.csv', 'seed'),
                                ('data/shell_manifest.csv', 'fit_seed')]:
            with (base / filename).open(encoding='utf-8', newline='') as stream:
                for row in csv.DictReader(stream):
                    key = row['case']
                    value = int(row[field])
                    if key in seeds:
                        self.assertEqual(seeds[key], value)
                    seeds[key] = value
        paths = sorted(EXAMPLES.glob('*.npz'))
        self.assertEqual(len(paths), 2)
        for path in paths:
            with np.load(path, allow_pickle=False) as case:
                for policy in ('archive', 'specialist'):
                    with self.subTest(case=path.stem, policy=policy):
                        # Use the frozen fitting seed, not the generator seed.
                        prediction = fit_predict(case['X'], seed=seeds[path.stem], policy=policy)
                        np.testing.assert_array_equal(prediction, case[policy])


if __name__ == '__main__':
    unittest.main()
