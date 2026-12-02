# Residual refitting in frozen IDP 0.3.0

Both arms call the release implementation with the same input rows, seed and majority policy. The intervention intercepts exactly one callback passed to the release peeling routine. In the full arm this callback runs the release density and spatial partition on a residual of at least eight points. In the ablation arm it returns an unsplit active region with no cached tree. The normal policy then tests majority certificates on that region using its own point set and neighbor graph. The release core is never edited. Disabling the public use_spr option would disable peeling itself and would answer a different question.

The initial base-partition labels are hashed and compared within every pair. All full-arm final label IDs are checked point by point against the previously archived release predictions before results are accepted. Changed final partitions are compared up to permutation of cluster IDs. Exact scores are undefined in the historical subsets with negative reference labels. The full/no-refit counts `refits_on` and `refits_off` refer to executed residual base fits. `bypassed_off` counts requests intercepted in the ablated trajectory. It can differ from `refits_on` when the intervention changes a downstream decision or how long peeling continues.

## Replicate

From this directory, using an unchanged `idp/` source package under the directory passed to --source, run

    python run_ablation.py --source ../../code --fixtures six_regular_fixtures.zip --output replay-six --workers 2

The included 15 synthetic inputs, reference labels, input row orders, seeds and archived predictions are copied from the frozen release. No private data or third-party measurements are required for this replay. For the full release cohort, replace six_regular_fixtures.zip with the release validation/fixtures.zip.

    python run_ablation.py --source ../../code --fixtures /path/to/idp-0.3.0/validation/fixtures.zip --output replay-full --workers 4

For the two post-freeze suites, --study must point to the full original study directory containing external/ and shell/ with their original manifests, inputs and prediction archives.

    python run_transfer_ablation.py --source ../../code --study /path/to/idp030-study --output replay-transfer

The recorded runs used Python 3.12 with NumPy and SciPy. The metrics use a global maximum-total-IoU one-to-one assignment, with zero for unmatched reference classes and equal weighting across equally small classes. All IDP outputs are exhaustive.

## Cohorts and outputs

- cohort.csv maps each member of the 970-input historical ablation cohort with a defined exact score to its original phase, case and generator seed. Refitting uses the release fit seed from the fixture manifest, which equals the predecessor's recorded generator seed plus 555000. Matching of all point coordinates, reference labels and fit seeds was verified against the predecessor's original stored inputs. The 15 six-layer regular inputs belong to those 970 inputs. No diagnostic reruns or duplicates were added to this cohort.
- per_case.csv reports one paired result per release input and policy, including the 970 member flags, the 15 member flags, the initial partition fingerprint and the paired scores. summary.csv reports paired exact counts, transitions and changes in partitions. audit.json includes frozen source and input archive fingerprints. Each release fixture is verified against its own manifest checksum.
- transfer_per_case.csv and transfer_summary.csv give the corresponding results on the 12 instance-disjoint Sydney foreground scans and the 64 post-freeze noncircular shell inputs. The scans come from one survey, and the synthetic generator is not a new sensor acquisition. These panels are distinct from the 15/970 cohorts.

From the supplement root, run `python revision/ablation/verify_scores.py` to verify both paired result tables directly from all stored scores without numerical dependencies.
