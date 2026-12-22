#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 03: local neighborhood survey around both records.

Exact exhaustive single-entry edits and column shears, plus sampled sparse
row additions, multi-entry edits, row replacements and random subspace
baselines.  Every candidate is canonicalised by RREF, rank-checked,
hitting-checked (fast exact scan over all nonzero codewords), and if it hits
evaluated exactly (D by MITM, trie metrics).  Only guidance, no global claim.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import own_lib as L  # noqa: E402

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
LOGLINES = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGLINES.append(s)


K15 = np.array([
    [1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0],
], dtype=np.int64)
LINE = np.array([[1, 2, 3]], dtype=np.int64)
K18 = L.block_diag_product(K15, LINE)
BASE = {"n15": 0.7019461729036824, "n18": 0.8544368358573302}
EXACT_RPHI = {"n15": 0.7019461729036831534, "n18": 0.8544368358573334774}


def fast_hit_zero(K, coeffs, chunk=8192):
    """True iff zero bad nonzero codewords; early exit on first bad word."""
    K = np.asarray(K, dtype=np.int64) % 7
    K16 = K.astype(np.int16)
    total = len(coeffs)
    for s in range(0, total, chunk):
        C = coeffs[s:s + chunk].astype(np.int16)
        V = (C @ K16) % 7
        if np.any(~np.any((V == 3) | (V == 4), axis=1)):
            return False
    return True


def summarize(rows, total, rng_rank, rng_hit, same_key, base, wall, name, extra=None,
              top_store=12):
    rh = sorted(x["R_phi"] for x in rows)
    below = [x for x in rows if x["R_phi"] < base - 1e-12]
    below9 = [x for x in rows if x["R_phi"] < base - 1e-9]
    best = min(rows, key=lambda x: x["R_phi"]) if rows else None
    out = {
        "name": name, "total_candidates": total,
        "rank_failures": rng_rank, "hitting_failures": rng_hit,
        "same_row_space_as_baseline": same_key,
        "feasible_hitting_distinct": len(rows),
        "feasible_fraction": round(len(rows) / total, 4) if total else None,
        "below_baseline_1e-12": len(below),
        "below_baseline_1e-9": len(below9),
        "below_zero_R_phi": int(sum(1 for x in rows if x["R_phi"] <= 0.0)),
        "min_R_phi": rh[0] if rh else None,
        "p10_R_phi": rh[int(0.1 * len(rh))] if rh else None,
        "median_R_phi": rh[len(rh) // 2] if rh else None,
        "p90_R_phi": rh[int(0.9 * len(rh))] if rh else None,
        "max_R_phi": rh[-1] if rh else None,
        "min_delta_R_phi": (best["R_phi"] - base) if best else None,
        "min_D_size": min((x["D_size"] for x in rows), default=None),
        "max_D_size": max((x["D_size"] for x in rows), default=None),
        "D_size_distinct": len(set(x["D_size"] for x in rows)),
        "best": best,
        "top": sorted(rows, key=lambda x: x["R_phi"])[:top_store],
        "wall": round(wall, 2),
    }
    if extra:
        out.update(extra)
    return out


def main():
    t_all = time.time()
    rng = np.random.default_rng(67303)
    out = {"member": "c7-e-w3", "phase": 67, "script": "03_neighborhood_guidance.py",
           "baseline_R_phi_float": BASE, "records": {}}
    assertions = {}

    for label, K, n, r in (("n15", K15, 15, 5), ("n18", K18, 18, 6)):
        t0 = time.time()
        base = BASE[label]
        coeffs = L.coefficient_vectors(r)
        base_key, base_piv = L.rref_key(K)
        D0, wt0 = L.mitm_D(K, return_weights=True)
        f0 = L.trie_float(D0)
        classes = []

        def eval_candidate(K2):
            """Returns (status, metrics|None). status in rankfail/samekey/nohit/ok."""
            key, piv = L.rref_key(K2)
            if len(piv) != r:
                return "rankfail", None
            if key == base_key:
                return "samekey", None
            Kr = np.array(key, dtype=np.int64)
            if not fast_hit_zero(Kr, coeffs):
                return "nohit", None
            D, wt = L.mitm_D(Kr, return_weights=True)
            f = L.trie_float(D)
            return "ok", {"R_phi": f["R_phi"], "R2": f["R2"], "R_J": f["R_J"],
                          "R_full": f["R_full"], "D_size": int(f["D_size"]),
                          "Z": f["Z"], "Ea": f["Ea"], "target": f["target"],
                          "C_full": f["C_full"], "HminusL": f["HminusL"]}

        # ---------------------------------------------------------------
        # 1. exhaustive single-entry edits
        # ---------------------------------------------------------------
        ts = time.time()
        rows = []
        cnt = {"rankfail": 0, "samekey": 0, "nohit": 0}
        total = 0
        for i in range(r):
            for j in range(n):
                old = int(K[i, j])
                for v in range(7):
                    if v == old:
                        continue
                    total += 1
                    K2 = K.copy()
                    K2[i, j] = v
                    st, m = eval_candidate(K2)
                    if st != "ok":
                        cnt[st] += 1
                        continue
                    m.update({"row": i, "col": j, "old": old, "new": v})
                    rows.append(m)
        s = summarize(rows, total, cnt["rankfail"], cnt["nohit"], cnt["samekey"],
                      base, time.time() - ts, "single_entry_edits_exhaustive")
        classes.append(s)
        log(label, "single-entry edits:", {k: s[k] for k in
            ["total_candidates", "rank_failures", "same_row_space_as_baseline",
             "hitting_failures", "feasible_hitting_distinct", "below_baseline_1e-12",
             "below_zero_R_phi", "min_R_phi", "median_R_phi", "wall"]})

        # ---------------------------------------------------------------
        # 2. exhaustive column shears  col_j <- col_j + lam col_k
        # ---------------------------------------------------------------
        ts = time.time()
        rows = []
        cnt = {"rankfail": 0, "samekey": 0, "nohit": 0}
        total = 0
        for j in range(n):
            for k in range(n):
                if j == k:
                    continue
                for lam in range(1, 7):
                    total += 1
                    K2 = K.copy()
                    K2[:, j] = (K2[:, j] + lam * K2[:, k]) % 7
                    st, m = eval_candidate(K2)
                    if st != "ok":
                        cnt[st] += 1
                        continue
                    m.update({"col_j": j, "col_k": k, "lam": lam})
                    rows.append(m)
        s = summarize(rows, total, cnt["rankfail"], cnt["nohit"], cnt["samekey"],
                      base, time.time() - ts, "column_shears_exhaustive")
        classes.append(s)
        log(label, "column shears:", {k: s[k] for k in
            ["total_candidates", "rank_failures", "same_row_space_as_baseline",
             "hitting_failures", "feasible_hitting_distinct", "below_baseline_1e-12",
             "below_zero_R_phi", "min_R_phi", "median_R_phi", "wall"]})

        # ---------------------------------------------------------------
        # 3. sampled sparse row additions: row_i <- row_i + delta on k columns
        # ---------------------------------------------------------------
        for kk in (2, 3, 4):
            ts = time.time()
            N = 300 if label == "n15" else 200
            rows = []
            cnt = {"rankfail": 0, "samekey": 0, "nohit": 0}
            total = N
            for _ in range(N):
                i = int(rng.integers(0, r))
                cols = rng.choice(n, size=kk, replace=False)
                K2 = K.copy()
                for j in cols:
                    delta = int(rng.integers(1, 7))
                    K2[i, int(j)] = (K2[i, int(j)] + delta) % 7
                st, m = eval_candidate(K2)
                if st != "ok":
                    cnt[st] += 1
                    continue
                m.update({"row": i, "cols": sorted(int(c) for c in cols)})
                rows.append(m)
            s = summarize(rows, total, cnt["rankfail"], cnt["nohit"], cnt["samekey"],
                          base, time.time() - ts, f"row_sparse_addition_k{kk}_random")
            classes.append(s)
            log(label, f"row sparse add k={kk}:", {k: s[k] for k in
                ["total_candidates", "rank_failures", "hitting_failures",
                 "feasible_hitting_distinct", "below_baseline_1e-12",
                 "below_zero_R_phi", "min_R_phi", "median_R_phi", "wall"]})

        # ---------------------------------------------------------------
        # 4. sampled random multi-entry edits
        # ---------------------------------------------------------------
        for kk in (2, 3, 4):
            ts = time.time()
            N = 300 if label == "n15" else 200
            rows = []
            cnt = {"rankfail": 0, "samekey": 0, "nohit": 0}
            total = N
            for _ in range(N):
                K2 = K.copy()
                pos = rng.choice(r * n, size=kk, replace=False)
                for p in pos:
                    ii, jj = divmod(int(p), n)
                    old = int(K2[ii, jj])
                    nv = int(rng.integers(0, 6))
                    if nv >= old:
                        nv += 1
                    K2[ii, jj] = nv
                st, m = eval_candidate(K2)
                if st != "ok":
                    cnt[st] += 1
                    continue
                m.update({"positions": [[int(p) // n, int(p) % n] for p in pos]})
                rows.append(m)
            s = summarize(rows, total, cnt["rankfail"], cnt["nohit"], cnt["samekey"],
                          base, time.time() - ts, f"random_multi_entry_k{kk}")
            classes.append(s)
            log(label, f"multi-entry k={kk}:", {k: s[k] for k in
                ["total_candidates", "rank_failures", "hitting_failures",
                 "feasible_hitting_distinct", "below_baseline_1e-12",
                 "below_zero_R_phi", "min_R_phi", "median_R_phi", "wall"]})

        # ---------------------------------------------------------------
        # 5. sampled random row replacement (1 row)
        # ---------------------------------------------------------------
        ts = time.time()
        N = 300 if label == "n15" else 200
        rows = []
        cnt = {"rankfail": 0, "samekey": 0, "nohit": 0}
        total = N
        for _ in range(N):
            i = int(rng.integers(0, r))
            K2 = K.copy()
            K2[i] = rng.integers(0, 7, size=n)
            st, m = eval_candidate(K2)
            if st != "ok":
                cnt[st] += 1
                continue
            m.update({"replaced_row": i})
            rows.append(m)
        s = summarize(rows, total, cnt["rankfail"], cnt["nohit"], cnt["samekey"],
                      base, time.time() - ts, "row_replacement_1_random")
        classes.append(s)
        log(label, "row replacement 1:", {k: s[k] for k in
            ["total_candidates", "rank_failures", "hitting_failures",
             "feasible_hitting_distinct", "below_baseline_1e-12",
             "below_zero_R_phi", "min_R_phi", "median_R_phi", "wall"]})

        # ---------------------------------------------------------------
        # 6. random rank-r subspaces baseline (how rare is hitting / good Rphi)
        # ---------------------------------------------------------------
        ts = time.time()
        N = 200 if label == "n15" else 100
        n_rank = n_hit = n_eval = 0
        hit_vals = []
        hit_rows = []
        for _ in range(N):
            M = rng.integers(0, 7, size=(r, n))
            key, piv = L.rref_key(M)
            if len(piv) != r:
                continue
            n_rank += 1
            if not fast_hit_zero(np.array(key), coeffs):
                continue
            n_hit += 1
            D, wt = L.mitm_D(np.array(key), return_weights=True)
            f = L.trie_float(D)
            n_eval += 1
            hit_vals.append(f["R_phi"])
            hit_rows.append({"R_phi": f["R_phi"], "R2": f["R2"], "D_size": int(f["D_size"])})
        s = {
            "name": "random_rank_r_subspace_baseline", "samples": N,
            "rank_r_samples": n_rank, "hitting_samples": n_hit,
            "hitting_fraction_among_rank_r": round(n_hit / n_rank, 5) if n_rank else None,
            "evaluated_hitting": n_eval,
            "min_R_phi_among_hitting": min(hit_vals) if hit_vals else None,
            "median_R_phi_among_hitting": (sorted(hit_vals)[len(hit_vals) // 2] if hit_vals else None),
            "below_baseline_1e-12": int(sum(1 for v in hit_vals if v < base - 1e-12)),
            "wall": round(time.time() - ts, 2),
        }
        classes.append(s)
        log(label, "random subspaces:", {k: s[k] for k in
            ["samples", "rank_r_samples", "hitting_samples", "hitting_fraction_among_rank_r",
             "evaluated_hitting", "min_R_phi_among_hitting", "below_baseline_1e-12", "wall"]})

        # ---------------------------------------------------------------
        # aggregate
        # ---------------------------------------------------------------
        rr = [c for c in classes if c.get("feasible_hitting_distinct") is not None]
        best_overall = None
        n_exact_evaluations = 0
        n_total_candidates = 0
        for c in rr:
            n_exact_evaluations += c["feasible_hitting_distinct"]
            n_total_candidates += c["total_candidates"]
            if c["best"] is not None and (best_overall is None
                                          or c["best"]["R_phi"] < best_overall["R_phi"]):
                best_overall = dict(c["best"])
                best_overall["class"] = c["name"]
        out["records"][label] = {
            "n": n, "rank": r, "baseline_key_rows": [list(map(int, row)) for row in base_key],
            "baseline_pivots": list(base_piv),
            "baseline_D_size": int(len(D0)),
            "baseline_metrics": {k: f0[k] for k in ["Z", "Ea", "target", "C_full", "R2",
                                                    "R_phi", "R_J", "R_full", "HminusL"]},
            "classes": classes,
            "total_candidates_tested": n_total_candidates,
            "total_exact_evaluations_hitting": n_exact_evaluations,
            "best_neighbor_overall": best_overall,
            "any_neighbor_below_baseline_1e-12": bool(any(
                c["below_baseline_1e-12"] > 0 for c in rr)),
            "total_neighbors_below_baseline_1e-12": int(sum(
                c["below_baseline_1e-12"] for c in rr)),
            "improving_classes": [c["name"] for c in rr if c["below_baseline_1e-12"] > 0],
            "any_neighbor_R_phi_le_zero": bool(any(c["below_zero_R_phi"] > 0 for c in rr)),
            "wall_seconds": round(time.time() - t0, 2),
        }
        # NOTE: the old baseline is NOT a local minimum -- the exhaustive
        # column-shear class contains strictly improving candidates.  The
        # assertion below records that finding; see 04_new_record_verify.py
        # for the exact verification of the best one.  No neighbour has
        # R_phi <= 0.
        assertions[f"{label}_column_shear_finds_improving_candidate"] = bool(
            any(c["name"] == "column_shears_exhaustive" and c["below_baseline_1e-12"] > 0
                for c in rr))
        assertions[f"{label}_no_neighbor_Rphi_nonpositive"] = bool(
            not out["records"][label]["any_neighbor_R_phi_le_zero"])

    out["assertions"] = assertions
    out["all_assertions_true"] = bool(all(assertions.values()))
    out["n_assertions"] = len(assertions)
    out["wall_seconds"] = round(time.time() - t_all, 2)
    out["log"] = LOGLINES
    log("assertions", sum(assertions.values()), "/", len(assertions),
        "all_true", out["all_assertions_true"], "wall", out["wall_seconds"], "s")

    with open(OUT / "03_neighborhood.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "03_neighborhood.log", "w") as f:
        f.write("\n".join(LOGLINES) + "\n")
    if not out["all_assertions_true"]:
        failed = [k for k, v in assertions.items() if not v]
        raise SystemExit("FAILED assertions: %s" % failed)


if __name__ == "__main__":
    main()
