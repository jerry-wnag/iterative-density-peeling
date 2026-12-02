# Localizing the residual-refit effect

This post-hoc trace follows the same intervention as the frozen 0.3.0 paired ablation. We selected all 44 scorable release inputs on which enabling the full residual fit changed specialist from an exact partition to an inexact one, and all 15 previously studied six-layer regular inputs under both policies. One six-layer specialist loss occurs in both selections. This gives 73 distinct input–policy pairs from 58 inputs and 146 actual fits. The design diagnoses observed losses and does not estimate their rate on future samples. The case diagnostics CSV has one row per pair. The refit events CSV has one row per executed residual base fit in the full arm.

The enabled arm logs the point membership of each terminal density leaf before spatial refinement and returns the unchanged release predictions. The paired bypass uses the release's majority rules but skips the fresh residual base fit. Every enabled final label array is checked against the previously frozen per-point reference predictions. Both arms also verify exact recovery and output cluster count against the full paired study. Truth is used only to score the emitted labels and logged intermediate memberships. Active rows are matched to truth using the exact stored coordinates. The script checks for ambiguous duplicate coordinates.

A fractured true class intersects two or more predicted groups within that residual. Each event compares the truth with the density partition, then with the output of the full residual base fit. An initial fracture in a density leaf partition is classified as density. An initial fracture after the spatial stage, with the class intact across the density leaves, is classified as spatial. The first_refit_fracture field identifies the first such event in release execution order. A pure over-split has one or more fractured true classes and no predicted group containing multiple true classes. The mixed_class_sizes_off field gives the true-class counts inside each mixed output cluster, sorted in ascending order.

## Results

The bypassed archive runs each returned four clusters for six reference layers. One returned group combined the 6-, 12- and 32-point layers. In 14 of the 15 enabled fits, splitting their 50-point residual produced three density leaves, each an intact reference layer, with three groups after spatial checking. In the remaining fit the same 50 points produced four density leaves. Specialist's bypass recovered the exact partition on all 15.

All 44 specialist losses were pure over-splits. The first residual fit to fracture a true class did so at the density stage for 43 inputs and the spatial stage for one. The median size of that residual was 12 (range 8–88). For 38 of the inputs the entire residual held a single reference class. The spatial case was synthetic_new__quad_iid_01 (12 points). These counts describe the first erroneous base split on each selected input. Subsequent stages can introduce additional subdivisions. The archive examples are regularly sampled rings and provide no estimate of the same mechanism on irregular real data.

## Reproduce

From the root of the reviewer supplement, using Python 3, NumPy and SciPy:

    python revision/mechanism/trace_residual.py --source code --paired revision/ablation/per_case.csv --fixtures revision/mechanism/selected_synthetic_fixtures.zip --out replay-mechanism

The bundled fixtures are the 58 selected synthetic inputs, copied byte for byte from the release and checked against the hashes in its manifest. The primary trace used the full release fixture ZIP with digest given in summary.json. The smaller copy reproduces both diagnosis CSVs identically and gives its own ZIP digest in the replay summary. The script imports the unmodified IDP package supplied in code/. The 15 six-layer fixtures are also bundled here, making the six-layer part independently runnable from the supplement alone:

    python revision/mechanism/trace_residual.py --six-only --source code --paired revision/ablation/per_case.csv --fixtures revision/ablation/six_regular_fixtures.zip --out replay-six-mechanism
