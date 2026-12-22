#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 06 (guidance bonus): greedy local descent from the
new n15 column-shear candidate using single-entry edits, column shears and
sampled sparse/multi-entry edits.  Each accepted step is canonicalised and
exact (rank, hitting, D by MITM, float trie).  The final code is re-verified
with brute hitting, D DP + full 3^15 scan and Decimal-80 metrics.

This is a local greedy heuristic only: no global or all-n claim.
"""
import json
import sys
import time
from decimal import Decimal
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
K15n_raw = K15.copy()
K15n_raw[:, 0] = (K15n_raw[:, 0] + 5 * K15n_raw[:, 7]) % 7
K15_start, _ = L.rref_gf7(K15n_raw)
OLD_EXACT_N15 = Decimal("0.70194617290368315341440171601832602847061828089471")
SHEAR_N15 = Decimal("0.69613197068106456273481918338136245634886939336970")


def fast_hit_zero(K, coeffs, chunk=8192):
    K16 = (np.asarray(K, dtype=np.int64) % 7).astype(np.int16)
    for s in range(0, len(coeffs), chunk):
        C = coeffs[s:s + chunk].astype(np.int16)
        V = (C @ K16) % 7
        if np.any(~np.any((V == 3) | (V == 4), axis=1)):
            return False
    return True


def main():
    t0 = time.time()
    rng = np.random.default_rng(67306)
    n, r = 15, 5
    coeffs = L.coefficient_vectors(r)
    D_cache = {}

    def evaluate(Kcur, key):
        """Return (Rphi dict) or None if not rank r or not hitting."""
        if len(key) != r:
            return None
        if not fast_hit_zero(np.array(key, dtype=np.int64), coeffs):
            return None
        if key not in D_cache:
            D, wt = L.mitm_D(np.array(key, dtype=np.int64), return_weights=True)
            f = L.trie_float(D)
            D_cache[key] = {"R_phi": f["R_phi"], "R2": f["R2"], "R_J": f["R_J"],
                            "R_full": f["R_full"], "D_size": int(f["D_size"]),
                            "Z": f["Z"], "Ea": f["Ea"], "target": f["target"],
                            "C_full": f["C_full"], "HminusL": f["HminusL"]}
        return D_cache[key]

    def neighbors(Kcur, base_key, rng_local):
        """Yield (class_name, move_dict, K2) for the union neighborhood."""
        # single-entry edits
        for i in range(r):
            for j in range(n):
                old = int(Kcur[i, j])
                for v in range(7):
                    if v == old:
                        continue
                    K2 = Kcur.copy()
                    K2[i, j] = v
                    yield "single_entry", {"row": i, "col": j, "old": old, "new": v}, K2
        # column shears
        for j in range(n):
            for k in range(n):
                if j == k:
                    continue
                for lam in range(1, 7):
                    K2 = Kcur.copy()
                    K2[:, j] = (K2[:, j] + lam * K2[:, k]) % 7
                    yield "column_shear", {"col_j": j, "col_k": k, "lam": lam}, K2
        # sampled sparse row additions k=2,3
        for kk in (2, 3):
            for _ in range(120):
                i = int(rng_local.integers(0, r))
                cols = rng_local.choice(n, size=kk, replace=False)
                K2 = Kcur.copy()
                for j in cols:
                    delta = int(rng_local.integers(1, 7))
                    K2[i, int(j)] = (K2[i, int(j)] + delta) % 7
                yield f"row_sparse_add_k{kk}", {"row": i,
                                               "cols": sorted(int(c) for c in cols)}, K2
        # sampled multi-entry edits k=2
        for _ in range(150):
            K2 = Kcur.copy()
            pos = rng_local.choice(r * n, size=2, replace=False)
            for p in pos:
                ii, jj = divmod(int(p), n)
                old = int(K2[ii, jj])
                nv = int(rng_local.integers(0, 6))
                if nv >= old:
                    nv += 1
                K2[ii, jj] = nv
            yield "multi_entry_k2", {"positions": [[int(p) // n, int(p) % n] for p in pos]}, K2

    Kcur = K15_start.copy()
    cur_key, cur_piv = L.rref_key(Kcur)
    cur = evaluate(Kcur, cur_key)
    trajectory = [{
        "round": 0, "class": "start_column_shear_candidate", "move": {"col_j": 0, "col_k": 7,
                                                                      "lam": 5},
        "R_phi": cur["R_phi"], "R2": cur["R2"], "R_J": cur["R_J"],
        "R_full": cur["R_full"], "D_size": cur["D_size"],
        "rows": [list(map(int, row)) for row in cur_key],
    }]
    log("round 0 start R_phi", cur["R_phi"], "D", cur["D_size"])
    MAX_ROUNDS = 8
    total_candidates = 0
    for rnd in range(1, MAX_ROUNDS + 1):
        t_round = time.time()
        best = None
        best_info = None
        n_hit_neighbors = 0
        n_keys_seen = set()
        for cls, move, K2 in neighbors(Kcur, cur_key, rng):
            total_candidates += 1
            key, piv = L.rref_key(K2)
            if len(piv) != r or key == cur_key:
                continue
            n_keys_seen.add(key)
            f = evaluate(K2, key)
            if f is None:
                continue
            n_hit_neighbors += 1
            if best is None or f["R_phi"] < best["R_phi"]:
                best = dict(f)
                best_key = key
                best_info = {"class": cls, "move": move}
        if best is None or best["R_phi"] >= cur["R_phi"] - 1e-12:
            trajectory.append({"round": rnd, "improved": False,
                               "current_R_phi": cur["R_phi"],
                               "best_neighbor_R_phi": best["R_phi"] if best else None,
                               "distinct_hitting_neighbors": len(n_keys_seen),
                               "wall": round(time.time() - t_round, 2)})
            log("round", rnd, "no improvement; best neighbor",
                best["R_phi"] if best else None, "wall", round(time.time() - t_round, 2))
            break
        cur = best
        cur_key = best_key
        Kcur = np.array(best_key, dtype=np.int64)
        trajectory.append({
            "round": rnd, "improved": True, "class": best_info["class"],
            "move": best_info["move"], "R_phi": cur["R_phi"], "R2": cur["R2"],
            "R_J": cur["R_J"], "R_full": cur["R_full"], "D_size": cur["D_size"],
            "rows": [list(map(int, row)) for row in cur_key],
            "distinct_hitting_neighbors": len(n_keys_seen),
            "wall": round(time.time() - t_round, 2),
        })
        log("round", rnd, "improved", best_info, "R_phi", cur["R_phi"],
            "D", cur["D_size"], "wall", round(time.time() - t_round, 2))

    out = {"member": "c7-e-w3", "phase": 67, "script": "06_greedy_descent.py",
           "start_rows": [list(map(int, row)) for row in K15_start],
           "max_rounds": MAX_ROUNDS, "trajectory": trajectory,
           "total_candidates_considered": total_candidates}
    assertions = {}

    # final exact verification
    Kfinal = np.array(cur_key, dtype=np.int64)
    R, piv = L.rref_gf7(Kfinal)
    hb = L.hitting_brute(Kfinal, coeffs)
    hp = L.hitting_projective(Kfinal, coeffs)
    D, wt = L.mitm_D(Kfinal, return_weights=True)
    hist = L.dp_D_hist(Kfinal)
    t = time.time()
    Dfull = L.full_scan_D(Kfinal, chunk=500000)
    dec = L.trie_decimal(D, prec=80)
    flt = L.trie_float(D)
    keys = ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
    out["final"] = {
        "rows_rref": [list(map(int, row)) for row in R],
        "pivots": piv, "rank": len(piv),
        "hitting_brute": hb, "hitting_projective": hp,
        "D_mitm_size": int(len(D)), "D_dp_size": int(hist.sum()),
        "D_fullscan_size": int(len(Dfull)),
        "D_fullscan_equals_mitm": bool(np.array_equal(L.row_keys_int(Dfull),
                                                      L.row_keys_int(D))),
        "weight_hist": L.weight_hist(wt, 15),
        "metrics": {k: {"decimal": format(dec[k], ".60g"), "float": float(flt[k]),
                        "decimal_minus_float": float(dec[k]) - float(flt[k])} for k in keys},
        "EC_levels": [format(x, ".20g") for x in dec["EC"]],
        "EC_exactly_one_levels": [i for i, x in enumerate(dec["EC"]) if x == Decimal(1)],
        "fullscan_wall": round(time.time() - t, 2),
    }
    out["improvement_vs_old_record_n15"] = {
        "old_exact_Rphi": str(OLD_EXACT_N15),
        "final_exact_Rphi": format(dec["R_phi"], ".60g"),
        "delta": format(dec["R_phi"] - OLD_EXACT_N15, ".25e"),
        "float_delta": float(dec["R_phi"]) - float(OLD_EXACT_N15),
    }
    out["improvement_vs_first_shear_candidate"] = {
        "first_shear_exact_Rphi": str(SHEAR_N15),
        "final_exact_Rphi": format(dec["R_phi"], ".60g"),
        "delta": format(dec["R_phi"] - SHEAR_N15, ".25e"),
    }
    # n18 derived
    K18f = L.block_diag_product(R, LINE)
    D18f, wt18f = L.mitm_D(K18f, return_weights=True)
    dec18f = L.trie_decimal(D18f, prec=80)
    hb18 = L.hitting_brute(K18f)
    out["final_n18_derived"] = {
        "rows_rref": [list(map(int, row)) for row in K18f],
        "pivots": L.rref_gf7(K18f)[1],
        "hitting_bad": hb18["bad"], "hitting_total_nonzero": hb18["n_nonzero_codewords"],
        "D_size": int(len(D18f)),
        "R_phi": format(dec18f["R_phi"], ".60g"),
        "R2": format(dec18f["R2"], ".60g"),
        "R_J": format(dec18f["R_J"], ".60g"),
        "R_full": format(dec18f["R_full"], ".60g"),
        "float_R_phi": float(L.trie_float(D18f)["R_phi"]),
    }
    assertions["final_rank5_pivots_01245"] = bool(len(piv) == 5 and piv == [0, 1, 2, 4, 5])
    assertions["final_hitting_bad0_of_16806"] = bool(
        hb["bad"] == 0 and hb["n_nonzero_codewords"] == 16806
        and hp["lines_missing_a_class"] == 0)
    assertions["final_D_mitm_dp_fullscan_equal"] = bool(
        len(D) == int(hist.sum()) and len(D) == len(Dfull)
        and np.array_equal(L.row_keys_int(Dfull), L.row_keys_int(D)))
    assertions["final_strictly_below_old_record_decimal"] = bool(dec["R_phi"] < OLD_EXACT_N15)
    assertions["final_n18_hitting_bad0"] = bool(hb18["bad"] == 0)
    assertions["final_hierarchy"] = bool(
        dec["R_phi"] > dec["R2"] > dec["R_J"] > dec["R_full"] and dec["HminusL"] > dec["R_phi"] > 0)
    out["assertions"] = assertions
    out["n_assertions"] = len(assertions)
    out["all_assertions_true"] = bool(all(assertions.values()))
    out["wall_seconds"] = round(time.time() - t0, 2)
    out["log"] = LOGLINES
    log("final R_phi", format(dec["R_phi"], ".50g"), "D", len(D),
        "assertions", sum(assertions.values()), "/", len(assertions),
        "all_true", out["all_assertions_true"], "wall", out["wall_seconds"], "s")

    with open(OUT / "06_greedy_descent.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "06_greedy_descent.log", "w") as f:
        f.write("\n".join(LOGLINES) + "\n")
    if not out["all_assertions_true"]:
        failed = [k for k, v in assertions.items() if not v]
        raise SystemExit("FAILED assertions: %s" % failed)


if __name__ == "__main__":
    main()
