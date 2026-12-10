# CTCEHC and independently reconstructed DVIOC comparisons

[简体中文](README.md) | **English**

This directory contains two experiment increments dated 2026-12-03, curated and checked on 2026-12-10. Canonical per-case scores and aggregate results are retained, alongside a runnable generated-data subset. The IDP core remains frozen at 0.3.0; `archive` and `specialist` remain separate operating points.

## Contents and interpretation

| Material | Contents |
| :--- | :--- |
| [CTCEHC](ctcehc/results/summary.csv) | 615 inputs, two settings, 1,230 fit records; 615 reused Hou predictions rescored separately |
| [DVIOC reconstruction](dvioc/results/summary.csv) | 40,079 formal scores: 38,849 reconstructed-method outputs and 1,230 IDP outputs |
| [Original-coordinate frontier](figures/figure1a_verified.csv) | 109 settings; 108 receive no reference cluster count, with known-K marked as a diagnostic |
| [Common min–max frontier](figures/figure1b_verified.csv) | 68 reconstruction configurations and two fixed IDP policies under a separate protocol |
| [Local full-input verification](validation/local_full_input_verification.json) | Independent input-hash and saved-prediction checks using the full local source materials |
| [Bounded replay](validation/bounded_replay.json) | Two CTCEHC settings on four inputs, a direct reference on the substituted MST, four G calibration fits, and eight single-control replays |

The 615 inputs comprise 90 historical rings, 375 single controls, 64 shells, 20 scans, 30 historical binary cytometry inputs, and two tasks from each of 18 acquisitions. Shared sources and technical repeats preclude interpreting these as 615 independent acquisitions. Original-coordinate and common min–max protocols must remain separate; the latter also fixes the IDP fit seed at zero.

CTCEHC is an adaptation of an independent BSD-3-Clause implementation. Exact Prim construction on the complete Euclidean graph replaces its original MST backend. `known_K` supplies the reference count as a stopping lower bound and is a privileged diagnostic. The checks do not authenticate Ma et al.'s original implementation. See the [license](ctcehc/LICENSE.upstream) and [unchanged source overview](ctcehc/SOURCE_README_zh.md).

DVIOC-R denotes two independent interpretations of the paper, not author code. Published calibration ARIs remain unmatched on Jain, Flame and Wine; G matches 3-Spiral. Weak reconstruction results cannot establish weakness of the published method. The first increment's retained statement that no DVIOC numerical comparison was available describes that stage; the second increment adds reconstruction diagnostics. See the [protocol](dvioc/protocol.md), [calibration scores](dvioc/bench_validation.csv), and [unchanged source overview](dvioc/SOURCE_README_zh.md).

## Reproduction available in this repository

The repository supplies 529 generated inputs: 90 rings, 375 single controls and 64 shells. Their NPZ members preserve the original bytes and input hashes. It also supplies 1,058 CTCEHC predictions and 12,191 DVIOC-study predictions, all on generated inputs.

Measured scan and cell coordinates and per-point predictions are withheld. Per-case scores and provenance fingerprints for the 86 measured inputs remain available. External benchmark coordinates, associated point predictions and the `bench_inputs.py` script embedding compressed coordinates are not redistributed; obtain those inputs from the cited providers under their terms. `single_complete_scores.csv` supersedes the incomplete pre-timeout single-control score table, whose original remains in the local ZIP.

The original DVIOC study lacks full saved point labels for 370 single-control cases. The 584 replay outputs from eight selected cases are supplied here. Scores, label hashes and this bounded replay do not constitute point-level verification of every one of the 370 cases.

## Commands

Run from the repository root. Research dependencies are separate from the core package:

```bash
python -m pip install -r research/extensions/2026-12-03/requirements-research.txt
python scripts/verify_sources.py
python research/extensions/2026-12-03/verify.py
python research/extensions/2026-12-03/verify.py --predictions
python research/extensions/2026-12-03/replay_synthetic.py --case historical_fresh__ring_small_00 --out replay-extension
python research/extensions/2026-12-03/figures/plot_figure1.py
```

Default verification checks directory-file hashes, six core hashes, 529 inputs, 1,230 CTCEHC score rows and 40,079 DVIOC-study score rows. `--predictions` independently rescores all 13,249 supplied generated-data predictions. The replay adapter calls the unchanged archived implementations, producing two CTCEHC and 73 DVIOC/IDP outputs per selected input and comparing their hashes. Repeat `--case` for multiple inputs; see the [case index](data/synthetic_index.csv). Output directories must be outside this archived extension.

The original batch and audit scripts under `ctcehc/` and `dvioc/` retain their source bytes. Their original commands require the complete source-package layout and withheld measurement materials. Use the adapters above for the repository's provided subset; not every command in a source overview has all its inputs here.

## Local checks already completed

Before publication, input hashes matched across all 615 local source inputs. Independent rescoring covered 1,230 CTCEHC, 615 Hou, 13,069 saved DVIOC-study predictions and 496 benchmark predictions. All 107 numerical entries in manuscript Tables 8–10 and both reaggregated frontiers agree.

Fresh bounded checks covered eight CTCEHC port fits, four direct-reference fits on the same substituted MST, four G calibration fits, and 584 outputs across eight single controls. Labels or hashes matched. The complete 40,079-fit cohort was not rerun. The full local audit and the generated-data verification available inside this repository have different scopes.

Original archive fingerprints, decisions for all 54 source members and derived-data provenance are in [SOURCE_IMPORT.json](SOURCE_IMPORT.json). Active directory-file hashes are in [FILES_SHA256.json](FILES_SHA256.json). Measured point-level materials remain excluded under the existing publication boundary after automatic upload review; they were not renamed or encoded for upload. Originals remain in the user's local source ZIPs.
