#!/usr/bin/env python3
"""p87-w2: zero-shared-code-style exact validation of the new n9 best found
in fresh-seed search, exhaustive single-column probe around it, exact order DP,
and n30 propagation threshold check.

Validation (no reliance on search-internal cached values):
  * gather distinct candidate RREFs from outputs/04_search_*.json
  * recompute float R_phi from each RREF, rank, converged Decimal100 for all
    candidates with float < 0.430, identify exact minimum/ties
  * chosen best: RREF/rank3/pivots; hitting via direct all-342 enumeration and
    342-bit masks; D via RREF free-col enum (3^6=729) and brute all 3^9=19683
    signed vectors exact set equality; D weight hist; Decimal160 Rphi/R2/RJ/
    Rfull/HminusL/Ea/target/Cfull/Z; deltas vs baseline Decimal160
  * exact subset DP over all 9! coordinate orders (float) + Decimal160 check
    of optimal order vs identity
  * exhaustive single-column replacements (9 cols x 343 vectors) around best
  * n30 = n21 D7721 (+) n9: exact additive Decimal using audited n21 witness
    and new n9 exact Decimal; compare against current n30 record n15^2 and
    threshold .4280721019338534303...; also n9^2/n9^3/n15+n9 record context.
"""
from __future__ import annotations
import hashlib, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

# audited prior witnesses (phase87 w5 submission / baseline_data_9)
N21_RPHI = ("0.946897810168119208484079903856647386892399686778280027321620223752"
            "46240552089736375890386750241387223362468166858027971389032610141557753502405733255882985517493402052689799205754")
CUR30 = "1.374969912101972638782747962297746921391588197063639487425773986052"
RECORDS = {
    "n3": "0.152490662953650324",
    "n6": "0.29684740434135826",
    "n12": "0.5590882802896152056630725901889409042927173821518227454162834",
    "n15": "0.687484956050986319391373981148873460695794098531819743712886993026",
    "n18": "0.820148703660028165857767889573380878146407734779547047446448609530",
    "n21": N21_RPHI,
    "n24": "1.0993884731217695325",
    "n27": "1.2437452145094772325434",
    "n30": CUR30,
    "n33": "1.505986090457734414147152494045588291185117068930102772737903635",
}
BEST_THRESHOLD_N30 = None  # computed


def dec_str(x, digits=100):
    return L.dec_str(x, digits)


def main():
    t0 = time.time()
    ctx = getcontext().prec
    getcontext().prec = 220

    # ---- baseline exact ----
    kb, pivb = L.rref_key_from_cols(L.canon_state(L.baseline_cols()))
    Db, wtb = L.D_from_rref(kb)
    base160 = L.trie_decimal(Db, wtb, prec=160)
    base100 = L.trie_decimal(Db, wtb, prec=100)

    # ---- gather candidate keys from all search outputs ----
    keys = {}
    for p in sorted(OUT.glob("04_search_*.json")):
        with p.open() as f:
            d = json.load(f)
        tag = d.get("tag", p.stem)
        def add(k, src):
            kk = tuple(tuple(int(x) for x in row) for row in k)
            if len(kk) != L.R or any(len(row) != L.N for row in kk):
                return
            keys.setdefault(kk, {"sources": [], "float": None})
            if tag not in keys[kk]["sources"]:
                keys[kk]["sources"].append(tag)
        if "best_key" in d:
            add(d["best_key"], "best")
        for it in d.get("archive", []):
            if "key" in it:
                add(it["key"], "archive")
    # evaluate float for all candidates from RREF key directly
    cand = []
    for kk, meta in keys.items():
        try:
            D, wt = L.D_from_rref(kk)
        except Exception:
            continue
        r = L.trie_stats(D, wt)
        meta["float"] = r["R_phi"]
        meta["D"] = int(r["D_size"])
        cand.append((r["R_phi"], kk, meta))
    cand.sort(key=lambda x: x[0])
    # Decimal100 for all candidates within the new band (float < 0.430)
    near = [c for c in cand if c[0] < 0.430]
    for Rv, kk, meta in near:
        D, wt = L.D_from_rref(kk)
        dd = L.trie_decimal(D, wt, prec=100)
        meta["dec100_Rphi"] = dd["R_phi"]
        meta["dec100_R2"] = dd["R2"]
    # exact minimum among near
    near_sorted = sorted(near, key=lambda x: x[2]["dec100_Rphi"])
    best_Rv, best_kk, best_meta = near_sorted[0]
    best_D, best_wt = L.D_from_rref(best_kk)
    best_float = L.trie_stats(best_D, best_wt)
    best160 = L.trie_decimal(best_D, best_wt, prec=160)
    # any exact ties with the min
    exact_ties = [kk for Rv, kk, meta in near if meta["dec100_Rphi"] == best_meta["dec100_Rphi"]]
    exact_lower_others = [kk for Rv, kk, meta in near if meta["dec100_Rphi"] < best_meta["dec100_Rphi"]]
    assert not exact_lower_others

    K = [list(row) for row in best_kk]
    Karr = np.asarray(K, dtype=np.int64)
    # RREF canonical check
    A, piv = L.rref_mod7(K)
    rank = len(piv)
    rref_is_canonical = bool(A == [[x % 7 for x in row] for row in K])
    # hitting direct all 342 nonzero words
    V = (L.COEFFS.astype(np.int64) @ Karr) % 7    # (342,9)
    hit = (V == 3) | (V == 4)
    hits = hit.sum(axis=1)
    direct_bad = int(np.sum(hits == 0))
    hit_hist = np.bincount(hits, minlength=L.N + 1).tolist()
    cols = L.mat_to_cols(K)
    cols_canon = tuple(int(L.CANON[c]) for c in cols)
    mask_bad = int(L.cols_hit_count(cols_canon))
    # D brute scan 3^9
    t = np.arange(3 ** L.N, dtype=np.int64)
    Db_all = np.empty((3 ** L.N, L.N), dtype=np.int8)
    for j in range(L.N - 1, -1, -1):
        r = t % 3; t = t // 3
        Db_all[:, j] = np.where(r == 0, -1, np.where(r == 1, 0, 1)).astype(np.int8)
    keep = np.all((Db_all.astype(np.int64) @ Karr.T) % 7 == 0, axis=1)
    Dbrute = Db_all[keep]
    set_eq = bool(set(map(tuple, Dbrute.tolist())) == set(map(tuple, best_D.tolist())))
    sha_D = hashlib.sha256(repr(sorted(map(tuple, best_D.tolist()))).encode()).hexdigest()
    # exact order DP
    dp = L.best_order_phi(best_D, best_wt)
    opt_order = [int(x) for x in dp["order"]]
    opt_dec = L.trie_decimal(best_D, best_wt, order=opt_order, prec=160)
    identity_dec = best160
    opt_strict_lower = bool(opt_dec["R_phi"] < identity_dec["R_phi"])
    # If a coordinate reorder is strictly better, build its RREF and report it.
    reordered = None
    if opt_strict_lower:
        # permute columns of K by opt_order (new column order = old columns in opt_order)
        Kord = [[K[i][j] for j in opt_order] for i in range(L.R)]
        key_ord, piv_ord = L.rref_key_from_cols(L.mat_to_cols(Kord))
        Do, wto = L.D_from_rref(key_ord)
        do160 = L.trie_decimal(Do, wto, prec=160)
        reordered = {
            "order": opt_order,
            "RREF": [list(row) for row in key_ord],
            "pivots": list(piv_ord),
            "D": int(len(Do)),
            "D_weight_hist": np.bincount(wto, minlength=L.N + 1).tolist(),
            "decimal160_R_phi": dec_str(do160["R_phi"], 160),
            "delta_vs_identity": str(do160["R_phi"] - identity_dec["R_phi"]),
            "strictly_lower_than_identity": bool(do160["R_phi"] < identity_dec["R_phi"]),
        }
    # exhaustive single-column replacement probe around best state
    base_state = cols_canon
    Rb_state = L.eval_cols(base_state)["R_phi"]
    seen_new = set([best_kk])
    comb_best = None
    comb_counts = {"checked_vectors": 0, "feasible_full": 0, "unique_new_states": 0,
                   "float_below_1e-12": 0, "ties_1e-12": 0}
    reps = L.REPS; M = L.MASKS; ALL = L.ALL
    for j in range(L.N):
        o = 0
        for k in range(L.N):
            if k != j:
                o |= M[base_state[k]]
        U = ALL & ~o
        for v in range(L.NVEC):
            comb_counts["checked_vectors"] += 1
            if (M[v] & U) != U:
                continue
            comb_counts["feasible_full"] += 1
            cv = int(L.CANON[v])
            s2 = list(base_state); s2[j] = cv
            key2, _ = L.rref_key_from_cols(s2)
            if key2 is None or key2 in seen_new:
                continue
            seen_new.add(key2)
            comb_counts["unique_new_states"] += 1
            D2, wt2 = L.D_from_rref(key2)
            r2 = L.trie_stats(D2, wt2)
            Rv2 = r2["R_phi"]
            if Rv2 < Rb_state - 1e-12:
                comb_counts["float_below_1e-12"] += 1
            if abs(Rv2 - Rb_state) <= 1e-12:
                comb_counts["ties_1e-12"] += 1
            if comb_best is None or Rv2 < comb_best[0]:
                comb_best = (Rv2, key2, int(r2["D_size"]), s2)
    comb_decimal = None
    if comb_best is not None:
        Dc, wtc = L.D_from_rref(comb_best[1])
        dc = L.trie_decimal(Dc, wtc, prec=100)
        comb_decimal = {
            "float_R_phi": comb_best[0], "D": comb_best[2],
            "decimal100_R_phi": dec_str(dc["R_phi"], 100),
            "delta_vs_best_decimal": str(dc["R_phi"] - best160["R_phi"]),
            "strictly_below_best": bool(dc["R_phi"] < best160["R_phi"]),
            "key": [list(row) for row in comb_best[1]],
        }

    # ---- propagation ----
    n21 = Decimal(N21_RPHI)
    cur30 = Decimal(CUR30)
    new9 = best160["R_phi"]
    threshold = cur30 - n21
    n30cand = n21 + new9
    n30delta = n30cand - cur30
    triggered = bool(new9 < threshold)
    n30_summary = {
        "rule": "n30 = n21 D7721 (+) new n9 D41; rank10; D=7721*41=316561; R_phi additive",
        "n21_Rphi_witness": N21_RPHI,
        "new_n9_R_phi": dec_str(new9, 150),
        "threshold_R_phi9_to_beat_n30": dec_str(threshold, 100),
        "current_n30_record_n15sq": CUR30,
        "candidate_n30_R_phi": dec_str(n30cand, 100),
        "candidate_minus_current": dec_str(n30delta, 100),
        "triggered_beats_current_n30": triggered,
        "old_n21_plus_n9_baseline": dec_str(n21 + base160["R_phi"], 100),
    }
    # other n9-product record context
    rec = {k: Decimal(v) for k, v in RECORDS.items()}
    other = {
        "n9_squared_vs_n18": {
            "candidate": dec_str(2 * new9, 100),
            "current_n18": RECORDS["n18"],
            "threshold_Rphi9_to_beat_n18": dec_str(rec["n18"] / 2, 100),
            "beats": bool(2 * new9 < rec["n18"]),
        },
        "n9_cubed_vs_n27": {
            "candidate": dec_str(3 * new9, 100),
            "current_n27": RECORDS["n27"],
            "threshold_Rphi9_to_beat_n27": dec_str(rec["n27"] / 3, 100),
            "beats": bool(3 * new9 < rec["n27"]),
        },
        "n15_plus_n9_vs_n24": {
            "candidate": dec_str(rec["n15"] + new9, 100),
            "current_n24": RECORDS["n24"],
            "threshold_Rphi9_to_beat_n24": dec_str(rec["n24"] - rec["n15"], 100),
            "beats": bool(rec["n15"] + new9 < rec["n24"]),
        },
    }

    out = {
        "candidate_pool": {
            "unique_keys_gathered": len(keys),
            "keys_with_float_below_0.430": len(near),
            "exact_min_distinct_keys_tied": len(exact_ties),
            "sources_of_best": best_meta["sources"],
        },
        "new_best": {
            "RREF": K,
            "pivots": list(piv),
            "rank": rank,
            "rref_is_canonical": rref_is_canonical,
            "canonical_cols": [int(c) for c in base_state],
            "hitting_direct_bad": direct_bad,
            "hitting_mask_bad": mask_bad,
            "hitting_nonzero_words": int(len(V)),
            "hitting_hit_hist": hit_hist,
            "D_size_rref": int(len(best_D)),
            "D_size_brute": int(len(Dbrute)),
            "D_sets_equal_rref_vs_brute": set_eq,
            "D_weight_hist": np.bincount(best_wt, minlength=L.N + 1).tolist(),
            "D_sha256_sorted": sha_D,
            "float_metrics": {k: float(best_float[k]) for k in
                              ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                               "target", "C_full", "Z", "D_size")},
            "decimal160": {k: dec_str(best160[k], 160 if k == "R_phi" else 100)
                           for k in ("R_phi", "R2", "R_J", "R_full", "HminusL",
                                     "Ea", "target", "C_full", "Z")},
            "baseline_decimal160_R_phi": dec_str(base160["R_phi"], 160),
            "delta_R_phi_vs_baseline": str(best160["R_phi"] - base160["R_phi"]),
            "delta_R2_vs_baseline": str(best160["R2"] - base160["R2"]),
            "delta_R_J_vs_baseline": str(best160["R_J"] - base160["R_J"]),
            "delta_R_full_vs_baseline": str(best160["R_full"] - base160["R_full"]),
            "strictly_below_baseline_decimal": bool(best160["R_phi"] < base160["R_phi"]),
            "R_phi_positive": bool(best160["R_phi"] > 0),
            "R2_positive": bool(best160["R2"] > 0),
            "order_dp": {
                "opt_order": opt_order,
                "opt_R_phi_float": float(dp["R_phi_opt"]),
                "identity_R_phi_float": float(best_float["R_phi"]),
                "float_delta_opt_minus_identity": float(dp["R_phi_opt"] - best_float["R_phi"]),
                "opt_order_decimal160_R_phi": dec_str(opt_dec["R_phi"], 160),
                "opt_order_strictly_lower_decimal": opt_strict_lower,
                "reordered_candidate": reordered,
            },
        },
        "exhaustive_single_column_around_new_best": {
            **comb_counts,
            "best_combination": comb_decimal,
        },
        "propagation": {
            "n30": n30_summary,
            "other_n9_products": other,
        },
        "checks": {
            "rank3_pivots": bool(rank == 3 and piv == [0, 1, 2]),
            "rref_canonical": rref_is_canonical,
            "hitting_direct_0": direct_bad == 0,
            "hitting_mask_0": mask_bad == 0,
            "D_size_41_both": bool(len(best_D) == 41 and len(Dbrute) == 41),
            "D_sets_equal": set_eq,
            "D_weight_hist_differs_from_baseline": bool(
                np.bincount(best_wt, minlength=L.N + 1).tolist() !=
                np.bincount(wtb, minlength=L.N + 1).tolist()),
            "strictly_below_baseline_decimal": bool(best160["R_phi"] < base160["R_phi"]),
            "strictly_below_baseline_float_1e-11": bool(best_float["R_phi"] < L.baseline_eval()["R_phi"] - 1e-11),
            "R_phi_positive": bool(best160["R_phi"] > 0),
            "R2_positive": bool(best160["R2"] > 0),
            "n30_threshold_triggered": triggered,
            "no_exhaustive_single_col_strict_lower": not any(
                x["strictly_below_best"] for x in ([comb_decimal] if comb_decimal else [])),
        },
        "seconds": round(time.time() - t0, 2),
    }
    out["all_checks_pass"] = bool(all(out["checks"].values()))
    p = OUT / "05_validate_new_best.json"
    with p.open("w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({
        "candidate_pool": out["candidate_pool"],
        "new_best": {k: out["new_best"][k] for k in
                     ("RREF", "pivots", "rank", "rref_is_canonical",
                      "canonical_cols", "hitting_direct_bad", "hitting_mask_bad",
                      "D_size_rref", "D_size_brute",
                      "D_sets_equal_rref_vs_brute", "D_weight_hist",
                      "D_sha256_sorted", "delta_R_phi_vs_baseline",
                      "strictly_below_baseline_decimal")},
        "new_best_decimal160_R_phi": out["new_best"]["decimal160"]["R_phi"],
        "new_best_decimal160_R2": out["new_best"]["decimal160"]["R2"],
        "new_best_decimal160_R_J": out["new_best"]["decimal160"]["R_J"],
        "new_best_decimal160_R_full": out["new_best"]["decimal160"]["R_full"],
        "order_dp": out["new_best"]["order_dp"],
        "single_col": out["exhaustive_single_column_around_new_best"],
        "propagation": out["propagation"],
        "checks": out["checks"],
        "all_checks_pass": out["all_checks_pass"],
        "seconds": out["seconds"],
    }, indent=1))
    assert out["all_checks_pass"], out["checks"]

if __name__ == "__main__":
    main()
