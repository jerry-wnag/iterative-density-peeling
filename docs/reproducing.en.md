# Installation and reproduction

[简体中文](reproducing.md) | **English**

Run all commands from the repository root. They work in PowerShell and common terminals. Fitting uses only coordinates, the selected operating point, and the seed; ground truth is reserved for subsequent scoring and diagnostics.

## Installation and minimal example

```bash
python -m pip install .
python examples/quickstart.py
python -m unittest discover -s tests -v
python scripts/verify_sources.py
```

The original `pyproject.toml` declares Python ≥ 3.10, NumPy, and SciPy. Tests read the fitting seeds from the original manifests for two archived synthetic examples and compare per-point labels for both operating points. Imperfect archived predictions are retained as regression references.

Local verification used Windows, Python 3.13.5, NumPy 2.1.3, and SciPy 1.15.3. Some original experiments used Python 3.12, NumPy 2.3.5, and SciPy 1.17.0. Identical label IDs should not be assumed across different versions or row orders; results for the executed subsets are in the [verification record](import-status.en.md).

## Recompute manuscript tables from stored scores

```bash
python research/reviewer/reproduce.py --output manuscript_scores.json
python research/reviewer/revision/ablation/verify_scores.py
```

The first command requires only the Python standard library. It checks the current curated reviewer directory's SHA-256 manifest, configuration-panel completeness, and historical aggregates, then writes unrounded JSON. The complete original manifest is retained as `SOURCE_SHA256SUMS.txt`. The second command verifies the two 0.3.0 paired-ablation tables. These checks validate stored scores and their correspondence; they do not refit the full cohort.

## Regenerate shells and verify geometry

```bash
python research/reviewer/check_shell_geometry.py
```

This regenerates noncircular synthetic shells using all 64 original seeds and checks distance/MST-scale diagnostics for the smallest layer and the full partition. It is an independent geometry check, not 64 IDP fits.

## Paired six-layer-ring ablation

```bash
python research/reviewer/revision/ablation/run_ablation.py --source . --fixtures research/reviewer/revision/ablation/six_regular_fixtures.zip --output outputs/replay-six --workers 2
```

The replay performs 15 synthetic inputs × two operating points × residual base refitting enabled or bypassed, for 60 fits. All 30 normal-arm label arrays must match the original archive point by point, including numeric label IDs. Initial partitions must also match within each pair. The bypassed arm retains majority peeling and its certificate checks; it answers a different question from `use_spr=False`, which disables peeling altogether.

In this replay, both normal-arm policies achieve exact whole-partition recovery on 14/15 inputs. In the bypassed arm, archive achieves 0/15 and specialist 15/15. Successful reproduction and exact recovery against ground truth are different checks and must not be conflated.

## Residual-mechanism trace

```bash
python research/reviewer/revision/mechanism/trace_residual.py --source . --paired research/reviewer/revision/ablation/per_case.csv --fixtures research/reviewer/revision/mechanism/selected_synthetic_fixtures.zip --out outputs/replay-mechanism
```

This covers 58 synthetic inputs and 73 specified input–operating-point pairs, for 146 fits. It includes all 44 selected specialist degradation cases and the six-layer-ring pairs. These are selected post-hoc diagnostic cases, not a new independent blind test. The replay's 73 case-diagnostic rows and 114 residual-event rows match the original records, with floating-point tolerance `1e-12`.

## Figures and extended analysis

```bash
python -m pip install -r requirements-research.txt
python research/reviewer/figures/plot_manuscript.py --output-dir outputs/plots
```

These commands render historical Figures 1 and 3. Measured coordinates for Figure 2 must be obtained separately under the [reviewer instructions](../research/reviewer/README.en.md). Import verification did not rerender figures or refit third-party algorithms. Additional dependencies and data conditions for DADApy ADP, FINCH, and real-data runners are documented in their study protocols; they are not core installation dependencies.

## Scope of the latest comparison materials

`research/comparison/` retains protocols, scores, and project-side analysis scripts from December 2. Original coordinates, bulk prediction archives, and third-party method ports with unresolved redistribution terms are excluded. The source package's instructions describe the full ZIP and are not an unconditional execution guarantee for this curated directory. Complete real-data refits still require the original ZIP or upstream data with matching manifests.

The reviewer directory retains a frozen `code/idp/` copy identical to the root implementation as an original-version reference snapshot. The fitting commands above explicitly select the root production source with `--source .`. See [source-import.json](source-import.json) for other duplicate sources and selection decisions.

Figure 2 and rescoring of non-synthetic per-point labels also require the Sydney index or prediction NPZ files from the original package; those files are omitted. Original instructions and the complete original manifest are retained under `SOURCE_` filenames, so the current curated manifest can be distinguished from the full package manifest.

## Additional comparison experiments

```bash
python research/extensions/2026-12-03/verify.py
python research/extensions/2026-12-03/verify.py --predictions
python research/extensions/2026-12-03/replay_synthetic.py --case historical_fresh__ring_small_00 --out replay-extension
```

The repository can verify 529 generated inputs and 13,249 predictions, and replay selected inputs with CTCEHC, reconstructed DVIOC and both IDP policies. See the [increment overview](../research/extensions/2026-12-03/README.en.md) for dependencies, archived scripts versus adapters, and withheld measurement/benchmark inputs.
