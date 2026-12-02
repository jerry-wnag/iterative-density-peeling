"""Score an archived DBSCAN-DPC partition and frozen IDP on the released Banknote rows."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import pickle
import sys
from urllib.request import urlopen

import numpy as np
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.preprocessing import StandardScaler
from sklearn.metrics.cluster import contingency_matrix

COMMIT = "b69ab9cdefa598fc88509e3abaed01efd522bff5"
BASE = f"https://raw.githubusercontent.com/DENGZILONG0712/IHS-DPC/{COMMIT}/"
HASHES = {
    "banknotefed.pkl": "740f1fb442f685f761d838246d59c5940d2b4969c21032998b918d16bcc0cc90",
    "prelabelv_dbscan_dpc_banknote.mat": "92786322217fa84ebe1cc1690fcad57314808c551501f73ea07cb8761f3aa2f3",
}


class NumpyReader(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) in {
            ("numpy.core.multiarray", "_reconstruct"),
            ("numpy.core.multiarray", "scalar"),
            ("numpy", "ndarray"),
            ("numpy", "dtype"),
        }:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"Unsupported type {module}.{name}")


def checked_file(name, folder, url=None, expected=None):
    path = folder / name
    if path.is_file():
        raw = path.read_bytes()
    else:
        with urlopen(url or BASE + name, timeout=60) as stream:
            raw = stream.read()
    if hashlib.sha256(raw).hexdigest() != (expected or HASHES[name]):
        raise ValueError(f"Input digest mismatch for {name}")
    return io.BytesIO(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplement", required=True, type=Path,
                        help="Expanded reviewer supplement (contains code/idp and revision/grid).")
    parser.add_argument("--inputs", type=Path, default=Path("."),
                        help="Folder with optional local copies of the two upstream files.")
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()
    sys.path.insert(0, str(args.supplement / "code"))
    sys.path.insert(0, str(args.supplement / "revision" / "grid"))
    from idp import fit
    from run_baselines import score

    args.out.mkdir(exist_ok=True, parents=True)
    data = NumpyReader(checked_file("banknotefed.pkl", args.inputs)).load()
    X = np.asarray(data["full_data"], dtype=float)
    y = np.asarray(data["true_label"], dtype=int).ravel()
    archived = loadmat(checked_file("prelabelv_dbscan_dpc_banknote.mat", args.inputs))["label_c"].ravel()
    if X.shape != (1372, 4) or len(y) != len(archived) or len(X) != len(archived):
        raise ValueError("Input shapes differ from the source study")
    uci_url = "https://archive.ics.uci.edu/ml/machine-learning-databases/00267/data_banknote_authentication.txt"
    uci_hash = "d0539aaed2139ba7a587b3e34fb345ce503ff7d5d33dbf9912d8e195ce425cb9"
    reference = np.loadtxt(checked_file("uci.txt", args.inputs, uci_url, uci_hash), delimiter=",")
    distance = np.abs(X - reference[:, :4])
    changed = np.where(np.any(distance > 0, axis=1))[0]
    if not np.array_equal(y - 1, reference[:, 4]) or not np.allclose(X, reference[:, :4], rtol=0, atol=3e-9):
        raise ValueError("Released row order disagrees with UCI reference")
    unique_features, membership, copies = np.unique(X, axis=0, return_inverse=True, return_counts=True)
    duplicate_indices = np.flatnonzero(copies > 1)
    consistent = sum(len(np.unique(archived[membership == i])) == 1 for i in duplicate_indices)
    if np.any(archived < 1):
        raise ValueError("Unexpected label convention in published DBSCAN-DPC vector")
    rows = []
    all_new_labels = []
    def record(name, geometry, pred):
        metrics = score(y, pred)
        if not np.isclose(metrics["ari"], adjusted_rand_score(y, pred)):
            raise RuntimeError("ARI implementations disagree")
        counts = contingency_matrix(y, pred)
        true_idx, pred_idx = linear_sum_assignment(counts, maximize=True)
        rows.append(dict(method=name, geometry=geometry, n=len(y), **metrics,
                         acc_hungarian=counts[true_idx, pred_idx].sum() / len(y),
                         nmi_arithmetic=normalized_mutual_info_score(y, pred),
                         label_sha256=hashlib.sha256(pred.astype("<i8").tobytes()).hexdigest()))

    record("DBSCAN-DPC (Deng et al. released labels)", "source preprocessing unverified", archived)
    for geometry, coordinates in [("released coordinates", X),
                                  ("coordinate-wise z scores", StandardScaler().fit_transform(X))]:
        for policy in ("archive", "specialist"):
            result = fit(coordinates, seed=0, policy=policy)
            record("IDP " + policy, geometry, result.labels)
            all_new_labels.append(result.labels)
    with (args.out / "scores.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    np.savetxt(args.out / "idp_labels.csv", np.stack(all_new_labels, axis=1), fmt="%d", delimiter=",",
               header="raw_archive,raw_specialist,z_archive,z_specialist", comments="")
    provenance = {"commit": COMMIT, "source_digest_sha256": HASHES,
                  "feature_shape": list(X.shape), "class_sizes": np.unique(y, return_counts=True)[1].tolist(),
                  "source_ari_table3": 0.11, "source_nmi_table4": 0.46,
                  "source_acc_table5": 0.18, "source_configuration_as_reported": [11, 0.028, 4],
                  "uci_reference": {"url": uci_url, "sha256": uci_hash,
                                    "ordered_rows_matching_all_features_exactly": len(y) - len(changed),
                                    "max_absolute_difference": float(distance.max()),
                                    "changed_zero_based_rows": changed.tolist(),
                                    "matched_references_after_label_offset": len(y)},
                  "unique_feature_rows": len(unique_features), "repeated_feature_groups": len(duplicate_indices),
                  "repeated_groups_with_same_archived_prediction": int(consistent),
                  "X_sha256_f64_le_row_major": hashlib.sha256(X.astype("<f8").tobytes()).hexdigest(),
                  "y_sha256_i64_le": hashlib.sha256(y.astype("<i8").tobytes()).hexdigest(),
                  "published_output_reused": "DBSCAN-DPC Banknote only", "idp_seed": 0}
    (args.out / "audit.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    main()
