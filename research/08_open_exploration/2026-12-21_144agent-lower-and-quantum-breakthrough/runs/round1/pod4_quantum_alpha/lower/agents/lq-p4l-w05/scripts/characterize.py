#!/usr/bin/env python3
"""characterize.py -- local-minimum multiplicity tables and structural/rank
characterisation of the best general-POVM candidates."""
from __future__ import annotations
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")
sys.path.insert(0, HERE)
import searchlib as sl


def load_jsonl(path):
    recs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                recs.append(json.loads(line))
    return recs


def clusters(vals, rtol=1e-4):
    vals = sorted(vals)
    out = []
    for v in vals:
        if out and abs(v - out[-1]["center"]) <= rtol * max(1e-300, abs(out[-1]["center"])):
            c = out[-1]
            c["values"].append(v)
            c["center"] = float(np.mean(c["values"]))
            c["count"] = len(c["values"])
        else:
            out.append({"center": v, "count": 1, "values": [v]})
    return [{"center": c["center"], "count": c["count"], "min": min(c["values"]),
             "max": max(c["values"])} for c in out]


def main():
    recs = []
    for path in sorted(glob.glob(os.path.join(OUT, "runs", "povm_*.jsonl"))):
        recs.extend(load_jsonl(path))
    recs = [r for r in recs if "error" not in r]
    groups = {}
    for rec in recs:
        key = (int(rec["r"]), bool(rec["real"]), rec.get("init", "random"))
        groups.setdefault(key, []).append(rec)
    loc = []
    for key, rs in sorted(groups.items()):
        r, real, init = key
        vals = [x["O_final"] for x in rs]
        cl = clusters(vals, rtol=1e-4)
        n_at_best = sum(1 for v in vals if abs(v - min(vals)) <= 1e-4 * min(vals))
        loc.append({"r": r, "real": real, "init": init, "n": len(rs),
                    "min": min(vals), "median": float(np.median(vals)),
                    "max": max(vals), "n_at_min_cluster": n_at_best,
                    "clusters_rtol1e-4": cl[:20], "n_clusters": len(cl),
                    "seeds": [int(x["seed"]) for x in rs],
                    "O_values": [float(v) for v in vals]})

    ranks = {}
    for path in sorted(glob.glob(os.path.join(OUT, "arrays", "best_povm_*.npz"))):
        base = os.path.basename(path)[len("best_povm_"):-len(".npz")]
        z = np.load(path)
        A, lam, r = z["A"], z["lam"], int(z["r"])
        # eigenvalues of A (POVM) and beta
        eigA = np.linalg.eigvalsh(0.5 * (A + A.conj().transpose(0, 1, 3, 2)))
        rh = np.sqrt(lam)
        beta = rh[None, None, :, None] * A * rh[None, None, None, :]
        eigb = np.linalg.eigvalsh(0.5 * (beta + beta.conj().transpose(0, 1, 3, 2)))
        scaleA = max(float(np.max(eigA)), 1e-300)
        scaleb = max(float(np.max(eigb)), 1e-300)
        rankA = np.sum(eigA > 1e-7 * scaleA, axis=-1)
        rankb = np.sum(eigb > 1e-7 * scaleb, axis=-1)
        # per-site trace weights (sum over messages =1 for each site)
        trace_A = np.real(np.trace(A, axis1=-2, axis2=-1))  # (m,NV)
        ranks[base] = {
            "r": r, "lam": [float(x) for x in lam],
            "rank_A_hist": {str(int(k)): int(np.sum(rankA == k)) for k in range(r + 1)},
            "rank_beta_hist": {str(int(k)): int(np.sum(rankb == k)) for k in range(r + 1)},
            "n_sites_with_beta_rank_gt1": int(np.sum(rankb > 1)),
            "max_rank_beta": int(np.max(rankb)),
            "min_eig_A": float(np.min(eigA)), "min_eig_beta": float(np.min(eigb)),
            "min_eig_A_over_r": float(np.min(eigA) / scaleA),
            "site_trace_A_min_max": [float(np.min(trace_A)), float(np.max(trace_A))],
            "per_message_trace_A_min_max": [float(np.min(trace_A.sum(axis=1))),
                                             float(np.max(trace_A.sum(axis=1)))],
            "nonzero_A_count": int(np.sum(eigA > 1e-7 * scaleA)),
            "support_geometric_mean": float(np.exp(np.mean(np.log(
                np.maximum(np.real(np.trace(A, axis1=-2, axis2=-1)), 1e-300))))),
        }
    out = {"local_minima": loc, "best_povm_candidate_ranks": ranks}
    with open(os.path.join(OUT, "local_minima_and_ranks.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("local minima clusters:")
    for row in loc:
        print(" r=%d %s %-8s n=%d min=%.6g median=%.6g clusters=%d n_at_min=%d" % (
            row["r"], "R" if row["real"] else "C", row["init"], row["n"], row["min"],
            row["median"], row["n_clusters"], row["n_at_min_cluster"]))
    print("ranks of best povm candidates:")
    for k, v in ranks.items():
        print(" ", k, "rank_beta_hist", v["rank_beta_hist"],
              "n_sites_rank>1", v["n_sites_with_beta_rank_gt1"],
              "max_rank", v["max_rank_beta"], "min_eig", v["min_eig_beta"])


if __name__ == "__main__":
    main()
