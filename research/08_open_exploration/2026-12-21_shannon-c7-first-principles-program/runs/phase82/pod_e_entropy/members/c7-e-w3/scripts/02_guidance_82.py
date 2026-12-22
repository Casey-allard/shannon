#!/usr/bin/env python3
"""Phase 82 c7-e-w3: n24 structural-search theory/guidance + small exact probes.

Independent own_lib path; fresh seeds recorded below.

Probes:
  A. gauge theory:
       - random GL(8,7) row mixing (pure gauge; canonical RREF unchanged);
       - random column sign flips (true hitting/metric symmetry: 3<->4);
       - random column permutation (NOT an R_phi gauge; = trie order change);
  B. exact column-replacement feasibility re-derived for rank 8:
       E_j = critical words (unique hit at j), cj in {3,4};
       v in F7^8 feasible iff for all a in E_j:
          a.v in {0,1} if cj=3;  a.v in {0,6} if cj=4  (mod 7).
       Solution count = |Y_j| * 7^(8-r_j), r_j = rank(E_j), Y_j enumerated
       over 2^r_j basis-coordinate support patterns (<=256).
       Cross-checked by full brute hitting enumeration on sampled feasible and
       infeasible replacements; exhaustive single-entry edit screen (1152).
  C. D-trie level contributions for natural order; exact adjacent-swap and
     interleaving order probes (float; exact baseline Decimal in script 01).
  D. column-scaling probe (which scalings preserve hitting).

Writes outputs/02_guidance.json.  Guidance only; no search record claim.
"""
import json
import math
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import baseline_data_82 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)

# Fresh Phase-82 w3 seeds (distinct from Phase-72..81 seeds: 72xx, 74xx,
# 811xxx, 81001..81008, etc.).
SEEDS = {
    "main": 820031,
    "rowmix": 820032,
    "signflip": 820033,
    "colperm": 820034,
    "feasible_samples": 820035,
    "single_probe": 820036,
    "order": 820037,
}
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def mat_inv_mod7(M):
    M = np.asarray(M, dtype=np.int64) % 7
    n = M.shape[0]
    aug = np.hstack([M.copy(), np.eye(n, dtype=np.int64)])
    for c in range(n):
        p = None
        for i in range(c, n):
            if aug[i, c] % 7:
                p = i
                break
        if p is None:
            raise ValueError("singular matrix")
        if p != c:
            aug[[c, p]] = aug[[p, c]]
        aug[c] = (aug[c] * pow(int(aug[c, c]), 5, 7)) % 7
        for i in range(n):
            if i != c and aug[i, c]:
                aug[i] = (aug[i] - int(aug[i, c]) * aug[c]) % 7
    return aug[:, n:].copy()


def brute_bad(K, chunk=400000):
    """Full brute hitting over all 7^8-1 nonzero coefficient vectors."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    assert r == 8
    K16 = K.astype(np.int16)
    total = 7 ** r
    bad = 0
    hist = np.zeros(n + 1, dtype=np.int64)
    hit_sum = 0
    for start in range(1, total, chunk):
        stop = min(total, start + chunk)
        idx = np.arange(start, stop, dtype=np.int64)
        coeffs = np.empty((len(idx), r), dtype=np.int16)
        z = idx.copy()
        for j in range(r - 1, -1, -1):
            coeffs[:, j] = (z % 7).astype(np.int16)
            z //= 7
        V = (coeffs @ K16) % 7
        hs = ((V == 3) | (V == 4)).sum(axis=1)
        bad += int(np.sum(hs == 0))
        hist += np.bincount(hs, minlength=n + 1)[: n + 1]
        hit_sum += int(hs.sum())
    return int(bad), hist, int(hit_sum)


def feasible_structure(A_rows, cj):
    """Rank-8 column-replacement feasibility structure for E_j."""
    A = np.asarray(A_rows, dtype=np.int64) % 7
    cj = np.asarray(cj, dtype=np.int64)
    m = len(A)
    if m == 0:
        return {"m": 0, "r": 0, "B": np.zeros((0, 8), dtype=np.int64),
                "R": np.zeros((0, 8), dtype=np.int64), "pb": (),
                "inv": np.zeros((0, 0), dtype=np.int64),
                "Y": np.zeros((1, 0), dtype=np.int64), "free": list(range(8)),
                "sel": [], "bval": np.zeros(0, dtype=np.int64),
                "A": A, "cj": cj}
    B = []
    sel = []
    for idx in range(m):
        if not np.any(A[idx]):
            continue
        cand = np.vstack(B + [A[idx]]) if B else A[idx][None, :]
        if L.rank_gf7(cand, 8) > len(B):
            B.append(A[idx].copy())
            sel.append(idx)
    B = np.array(B, dtype=np.int64)
    r = len(B)
    R, pb = L.rref_gf7(B, 8)
    pb = tuple(int(x) for x in pb)
    Bp = B[:, list(pb)] % 7
    inv = mat_inv_mod7(Bp)
    C = (A[:, list(pb)] @ inv) % 7
    assert np.array_equal((C @ B) % 7, A), "basis coordinates failed"
    bval = np.where(cj == 3, 1, 6).astype(np.int64)
    Yall = np.zeros((1 << r, r), dtype=np.int64)
    for mask in range(1 << r):
        for t in range(r):
            if (mask >> t) & 1:
                Yall[mask, t] = int(bval[sel[t]])
    Vals = (C @ Yall.T) % 7
    ok = np.all((Vals == 0) | (Vals == bval[:, None]), axis=0)
    Y = Yall[ok]
    free = [k for k in range(8) if k not in pb]
    return {"m": int(m), "r": int(r), "B": B, "R": R, "pb": pb, "inv": inv,
            "Y": Y, "free": free, "sel": sel, "bval": bval, "A": A, "cj": cj,
            "C": C}


def pred_bad(st, v):
    t = (st["A"] @ (np.asarray(v, dtype=np.int64) % 7)) % 7
    bval = st["bval"]
    allowed = (t == 0) | (t == bval)
    return int(np.sum(~allowed))


def feasible_count(st):
    r = st["r"]
    return int(len(st["Y"])) * (7 ** (8 - r))


def sample_feasible(st, rng):
    r = st["r"]
    if r == 0:
        return rng.integers(0, 7, size=8, dtype=np.int64)
    y = st["Y"][int(rng.integers(0, len(st["Y"])))].copy()
    free = st["free"]
    pb = list(st["pb"])
    v = np.zeros(8, dtype=np.int64)
    if free:
        v[free] = rng.integers(0, 7, size=len(free), dtype=np.int64)
    z = (st["inv"] @ y) % 7
    if free:
        v[pb] = (z - (st["R"][:, free] @ v[free])) % 7
    else:
        v[pb] = z % 7
    return v


def metrics_of(K, want_D=True):
    """RREF + optional MITM D + float trie metrics natural order."""
    R, piv = L.rref_gf7(K)
    rec = {"rank": len(piv), "pivots": [int(p) for p in piv]}
    if len(piv) != 8:
        return rec, None
    if not want_D:
        return rec, None
    D, wt = L.mitm_D(R, return_weights=True)
    tf = L.trie_float(D)
    rec.update({"D_size": int(D.shape[0]), "R_phi": tf["R_phi"], "R2": tf["R2"],
                "R_J": tf["R_J"], "R_full": tf["R_full"], "HminusL": tf["HminusL"],
                "Ea": tf["Ea"], "target": tf["target"], "C_full": tf["C_full"],
                "Z": tf["Z"]})
    return rec, (D, wt)


def metrics_close(a, b, keys=("R_phi", "R2", "R_J", "R_full", "Ea", "target",
                              "C_full", "Z"), tol=1e-11):
    return max(abs(a[k] - b[k]) for k in keys) < tol


def main():
    t_all = time.time()
    K = np.array(A.K_D23163, dtype=np.int64) % 7
    D, wt = L.mitm_D(K, return_weights=True)
    tf0 = L.trie_float(D, want_levels=True)
    BASE = {k: tf0[k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                                "target", "C_full", "Z"]}
    print("baseline D", D.shape, "Rphi", BASE["R_phi"], flush=True)

    # ================= A. gauge theory probes ============================
    rng = np.random.default_rng(SEEDS["rowmix"])
    rowmix = []
    n_tries = 0
    for _ in range(12):
        while True:
            n_tries += 1
            G = rng.integers(0, 7, size=(8, 8), dtype=np.int64)
            if L.rank_gf7(G, 8) == 8:
                break
        Kg = (G @ K) % 7
        Rg, pivg = L.rref_gf7(Kg)
        rowmix.append({"equal_RREF_K": bool(np.array_equal(Rg, K)),
                       "pivots": [int(x) for x in pivg]})
    chk("random_GL8_7_row_mixing_is_pure_gauge_all_12_RREF_equal_K",
        all(x["equal_RREF_K"] for x in rowmix), rowmix)

    # sign flips: true hitting/metric symmetry
    rng = np.random.default_rng(SEEDS["signflip"])
    s = rng.choice(np.array([-1, 1], dtype=np.int64), size=24,
                   p=[0.5, 0.5])
    if np.all(s == 1):
        s[0] = -1
    smod = np.where(s == 1, 1, 6)
    Ks = (K * smod[None, :]) % 7
    Rs, pivs = L.rref_gf7(Ks)
    chk("signflip_preserves_rank8", len(pivs) == 8, [int(x) for x in pivs])
    bad_s, hist_s, sum_s = brute_bad(Rs)
    chk("signflip_brute_hitting_bad0_of_5764800",
        bad_s == 0, {"bad": bad_s, "hist": [int(x) for x in hist_s]})
    Ds, wts = L.mitm_D(Rs, return_weights=True)
    Dsign = (D.astype(np.int64) * s[None, :]).astype(np.int8)
    chk("signflip_D_equals_signflipped_D_set",
        Mset_equal(Ds, Dsign) and np.array_equal(np.sort(wts), np.sort(wt)),
        {"D_size": int(Ds.shape[0])})
    tf_sign = L.trie_float(Dsign)
    chk("signflip_trie_metrics_invariant",
        metrics_close(tf_sign, BASE), {k: tf_sign[k] for k in BASE})
    sign_n_negative = int(np.sum(s == -1))

    # column permutation = coordinate/order relabeling, NOT R_phi gauge
    rng = np.random.default_rng(SEEDS["colperm"])
    pi = rng.permutation(24)
    Kpi = K[:, pi]
    Rpi, pivpi = L.rref_gf7(Kpi)
    chk("colperm_preserves_rank8", len(pivpi) == 8, [int(x) for x in pivpi])
    bad_pi, hist_pi, _ = brute_bad(Rpi)
    chk("colperm_brute_hitting_bad0_hist_equals_baseline",
        bad_pi == 0 and np.array_equal(hist_pi,
            H.scan_hitting(K, chunk=300000, collect=False)["hit_hist"]),
        {"bad": bad_pi})
    Dpi, wtpi = L.mitm_D(Rpi, return_weights=True)
    chk("colperm_D_equals_permuted_D",
        Mset_equal(Dpi, D[:, pi]) and
        np.array_equal(np.sort(wtpi), np.sort(wt)),
        {"D_size": int(Dpi.shape[0])})
    tf_pi_direct = L.trie_float(Dpi)
    tf_pi_order = L.trie_float(D, order=pi)
    chk("colperm_direct_metrics_equal_trie_with_order_pi",
        metrics_close(tf_pi_direct, tf_pi_order, tol=1e-11),
        {"direct_Rphi": tf_pi_direct["R_phi"],
         "order_Rphi": tf_pi_order["R_phi"]})
    # a few random full permutations: natural-order Rphi of permuted K
    rngp = np.random.default_rng(SEEDS["order"])
    rand_perm_Rphi = []
    for _ in range(12):
        p = rngp.permutation(24)
        r = L.trie_float(D, order=p)
        rand_perm_Rphi.append(r["R_phi"])
    chk("random_column_permutations_none_below_baseline_Rphi",
        min(rand_perm_Rphi) >= BASE["R_phi"] - 1e-12,
        {"baseline": BASE["R_phi"], "min_random": min(rand_perm_Rphi),
         "max_random": max(rand_perm_Rphi)})

    # ================= B. order/interleaving probes ========================
    # all 6 orders of the last-3 (line) coordinates: identical
    import itertools
    last3_Rphi = []
    for p in itertools.permutations([21, 22, 23]):
        order = list(range(21)) + list(p)
        last3_Rphi.append(L.trie_float(D, order=order)["R_phi"])
    chk("all_6_orders_of_last3_line_coords_tie_exactly_float",
        max(last3_Rphi) - min(last3_Rphi) < 1e-12,
        {"min": min(last3_Rphi), "max": max(last3_Rphi)})
    # random interleavings preserving relative order within [0..20] and
    # within [21,22,23] must be exactly neutral
    inter = []
    for _ in range(8):
        pos = set(rngp.choice(np.arange(24), size=3, replace=False).tolist())
        seq1 = list(range(21))
        seq2 = [21, 22, 23]
        order = []
        i = j = 0
        for k in range(24):
            if k in pos:
                order.append(seq2[j]); j += 1
            else:
                order.append(seq1[i]); i += 1
        inter.append(L.trie_float(D, order=order)["R_phi"])
    chk("random_interleavings_of_blocks_tie_baseline_Rphi",
        max(abs(x - BASE["R_phi"]) for x in inter) < 1e-11,
        {"baseline": BASE["R_phi"], "interleavings": inter})
    # adjacent swaps of all 23 neighbouring positions
    adj = []
    for k in range(23):
        order = list(range(24))
        order[k], order[k + 1] = order[k + 1], order[k]
        r = L.trie_float(D, order=order)
        adj.append({"k": k, "swap": [k, k + 1],
                    "R_phi": r["R_phi"], "delta": r["R_phi"] - BASE["R_phi"],
                    "involves_line_col": bool(k >= 20)})
    below = [x for x in adj if x["delta"] < -1e-12]
    # exact n21-relative adjacent swaps are k=0..19; k>=20 are neutral
    chk("all_23_adjacent_coordinate_swaps_no_Rphi_improvement_float",
        len(below) == 0, {"n_below": len(below),
                          "min_delta": min(x["delta"] for x in adj),
                          "max_delta": max(x["delta"] for x in adj)})
    chk("line_column_adjacent_swaps_neutral",
        all(abs(x["delta"]) < 1e-11 for x in adj if x["k"] >= 20),
        [x for x in adj if x["k"] >= 20])

    # ================= C. D-trie level structure ==========================
    nodes = tf0["nodes"]
    split_levels = [i for i in range(24)
                    if nodes[i] > (1 if i == 0 else nodes[i - 1])]
    zero_levels = [i for i in range(24) if i not in split_levels]
    level_table = [{"level": i, "coord": i, "nodes": int(nodes[i]),
                    "Ephi": tf0["Ephi_levels"][i], "EL": tf0["EL_levels"][i],
                    "EH": tf0["EH_levels"][i]} for i in range(24)]
    chk("trie_split_levels_are_0_to_11_and_21",
        split_levels == list(range(12)) + [21], split_levels)
    chk("trie_nodes_reach_7721_at_level_11_then_constant_to_20",
        nodes[11:21] == [7721] * 10 and nodes[21] == nodes[22] == nodes[23] == 23163,
        {"nodes_11_21": nodes[11:22]})

    # ================= D. column feasibility / single edits ===============
    hit = H.scan_hitting(K, chunk=300000, collect=True)
    crit_coeff = hit["crit_coeff"]
    crit_val = hit["crit_val"]
    crit_col = hit["crit_col"]
    chk("critical_single_hit_words_980",
        len(crit_col) == 980 and len(crit_coeff) == 980,
        int(len(crit_col)))
    E = []
    for j in range(24):
        sel = crit_col == j
        E.append(feasible_structure(crit_coeff[sel], crit_val[sel]))

    # scaling probe: v = (lam-1) K[:,j] ; lam=6 is sign flip -> feasible
    scale_rows = []
    scale_summary = {}
    for lam in range(2, 7):
        pbs = []
        for j in range(24):
            v = ((lam - 1) * K[:, j]) % 7
            pbs.append(pred_bad(E[j], v))
        scale_summary[str(lam)] = {
            "n_cols_bad0": int(sum(x == 0 for x in pbs)),
            "min_bad": int(min(pbs)), "max_bad": int(max(pbs)),
            "bad_by_col": [int(x) for x in pbs],
        }
        scale_rows.append(pbs)
    chk("scaling_lambda_6_signflip_feasible_all_24_columns",
        scale_summary["6"]["n_cols_bad0"] == 24, scale_summary["6"])
    chk("scaling_lambda_2_3_4_5_not_hitting_preserving_overall",
        all(scale_summary[str(l)]["n_cols_bad0"] < 24 for l in (2, 3, 4, 5)),
        {str(l): scale_summary[str(l)]["n_cols_bad0"] for l in (2, 3, 4, 5)})

    # column feasibility table
    table = []
    for j in range(24):
        st = E[j]
        fc = feasible_count(st)
        table.append({
            "col": j, "pivot": j in A.EXPECTED["pivots"],
            "m_critical_words": st["m"], "r_rank_Ej": st["r"],
            "n_Y": int(len(st["Y"])),
            "feasible_v_count": int(fc),
            "feasible_fraction": fc / (7 ** 8),
            "nonzero_feasible_v_count": int(fc - 1),
        })
    chk("feasible_column_counts_bounded_by_7pow8_and_include_v0",
        all(1 <= x["feasible_v_count"] <= 7 ** 8 for x in table))
    chk("critical_word_counts_sum_980",
        sum(x["m_critical_words"] for x in table) == 980)

    # exhaustive single-entry edit screen (8 rows x 24 cols x 6 deltas)
    single = []
    for j in range(24):
        st = E[j]
        A_j = st["A"]
        cj = st["cj"]
        for i in range(8):
            for delta in range(1, 7):
                t = (A_j[:, i] * delta) % 7
                allowed = (t == 0) | (t == st["bval"])
                pb = int(np.sum(~allowed))
                single.append({"j": j, "i": i, "delta": delta, "pred_bad": pb})
    dist = Counter(x["pred_bad"] for x in single)
    feas_single = [x for x in single if x["pred_bad"] == 0]
    chk("single_entry_screen_1152_proposals",
        len(single) == 8 * 24 * 6 == 1152)
    # consistency: single edits are v=delta e_i; compare pred_bad with pred_bad(st,v)
    ok_in = True
    for x in feas_single[:40] + [y for y in single if y["pred_bad"] > 0][:40]:
        v = np.zeros(8, dtype=np.int64)
        v[x["i"]] = x["delta"]
        ok_in = ok_in and pred_bad(E[x["j"]], v) == x["pred_bad"]
    chk("single_entry_pred_bad_delegation_consistent", ok_in)

    # evaluate feasible single-entry edits exactly (cap 80) + brute check few
    rng = np.random.default_rng(SEEDS["single_probe"])
    single_evals = []
    single_evals_capped = False
    to_eval = feas_single[:80]
    if len(feas_single) > 80:
        single_evals_capped = True
    for n_i, x in enumerate(to_eval):
        Kc = K.copy()
        Kc[x["i"], x["j"]] = (Kc[x["i"], x["j"]] + x["delta"]) % 7
        rec, DD = metrics_of(Kc)
        rec.update({"j": x["j"], "i": x["i"], "delta": x["delta"],
                    "pred_bad": x["pred_bad"]})
        if DD is not None:
            single_evals.append(rec)
    chk("all_evaluated_feasible_single_edits_rank8",
        all(x.get("rank") == 8 for x in single_evals) and
        len(single_evals) == len(to_eval),
        {"n_evaluated": len(single_evals)})
    # brute validation of first 3 feasible single edits
    brute_single = []
    for x in to_eval[:3]:
        Kc = K.copy()
        Kc[x["i"], x["j"]] = (Kc[x["i"], x["j"]] + x["delta"]) % 7
        Rc, pivc = L.rref_gf7(Kc)
        bb, hh, _ = brute_bad(Rc)
        brute_single.append({"j": x["j"], "i": x["i"], "delta": x["delta"],
                             "rank": len(pivc), "brute_bad": bb})
    chk("brute_check_sampled_feasible_single_edits_bad0",
        all(x["rank"] == 8 and x["brute_bad"] == 0 for x in brute_single),
        brute_single)
    if single_evals:
        best_single = min(single_evals, key=lambda x: x["R_phi"])
        chk("feasible_single_entry_witnesses_recorded_positive_Rphi",
            best_single["R_phi"] > 0,
            {"best_natural_Rphi": best_single["R_phi"],
             "n_single_feasible": len(feas_single)})

    # sampled feasible column replacements + brute validation
    rng = np.random.default_rng(SEEDS["feasible_samples"])
    sample_cols = [0, 5, 11, 12, 15, 21, 22]
    col_samples = []
    for j in sample_cols:
        st = E[j]
        v = sample_feasible(st, rng)
        # verify sampling construction: B v should be in Y
        if st["r"] == 0:
            yv = np.zeros(0, dtype=np.int64)
        else:
            yv = (st["B"] @ v) % 7
        inY = (st["r"] == 0) or any(np.array_equal(yv, y) for y in st["Y"])
        pb = pred_bad(st, v)
        Kc = K.copy()
        Kc[:, j] = (Kc[:, j] + v) % 7
        Rc, pivc = L.rref_gf7(Kc)
        bb, hh, _ = brute_bad(Rc) if len(pivc) == 8 else (None, None, None)
        Dc, wtc = L.mitm_D(Rc, return_weights=True) if len(pivc) == 8 else (None, None)
        tf_c = L.trie_float(Dc) if Dc is not None else None
        col_samples.append({
            "kind": "feasible", "col": j, "v": [int(x) for x in v],
            "v_nonzero": bool(np.any(v)), "in_Y_construction": bool(inY),
            "pred_bad": int(pb), "rank": len(pivc),
            "brute_bad": None if bb is None else int(bb),
            "D_size": None if Dc is None else int(Dc.shape[0]),
            "natural_Rphi": None if tf_c is None else tf_c["R_phi"],
        })
    chk("sampled_feasible_column_replacements_pred_bad0",
        all(x["pred_bad"] == 0 and x["rank"] == 8 and x["brute_bad"] == 0
            for x in col_samples), col_samples)

    # infeasible column replacements (random v with pred_bad>0)
    infeas_samples = []
    for j in [5, 12, 2]:
        st = E[j]
        v = None
        pb = 0
        for _ in range(500):
            cand = rng.integers(0, 7, size=8, dtype=np.int64)
            p = pred_bad(st, cand)
            if 1 <= p <= 12:
                v, pb = cand, p
                break
        if v is None:
            for _ in range(500):
                cand = rng.integers(0, 7, size=8, dtype=np.int64)
                p = pred_bad(st, cand)
                if p > 0:
                    v, pb = cand, p
                    break
        if v is None:
            continue
        Kc = K.copy()
        Kc[:, j] = (Kc[:, j] + v) % 7
        Rc, pivc = L.rref_gf7(Kc)
        bb, hh, _ = brute_bad(Rc)
        infeas_samples.append({
            "kind": "infeasible", "col": j, "v": [int(x) for x in v],
            "pred_bad": int(pb), "rank": len(pivc),
            "brute_bad": int(bb),
            "brute_equals_pred": bool(bb == pb),
        })
    chk("sampled_infeasible_column_replacements_brute_bad_equals_pred",
        len(infeas_samples) >= 2 and
        all(x["brute_equals_pred"] for x in infeas_samples), infeas_samples)

    # infeasible single-entry brute cross-check (rank may drop; formula still
    # counts coefficient vectors in the kernel as bad)
    bad_single = [x for x in single if x["pred_bad"] > 0][:3]
    bad_single_evals = []
    for x in bad_single:
        Kc = K.copy()
        Kc[x["i"], x["j"]] = (Kc[x["i"], x["j"]] + x["delta"]) % 7
        Rc, pivc = L.rref_gf7(Kc)
        bb, hh, _ = brute_bad(Kc)
        bad_single_evals.append({
            "j": x["j"], "i": x["i"], "delta": x["delta"],
            "pred_bad": x["pred_bad"], "rank": len(pivc), "brute_bad": int(bb),
            "brute_equals_pred": bool(bb == x["pred_bad"]),
        })
    chk("infeasible_single_entry_brute_bad_equals_pred",
        all(x["brute_equals_pred"] for x in bad_single_evals),
        bad_single_evals)

    # ================= E. guidance synthesis ===============================
    most_constrained = sorted(table, key=lambda x: -x["m_critical_words"])[:8]
    least_constrained = sorted(table, key=lambda x: x["m_critical_words"])[:8]
    guidance = [
        "ROW MIXING IS PURE GAUGE. Any invertible A in GL(8,7): K -> A K has "
        "the same row space, hence the same canonical RREF K, same 7^8-1 "
        "codewords, same hitting status, same D and same R_phi/R2/RJ/Rfull. "
        "12/12 random GL(8,7) trials RREF to K bit-for-bit. A 'fresh random "
        "gauge' with re-RREF can never change a candidate; only non-row-space "
        "edits (columns, row replacement by new rows, rank-1 lifts with new "
        "row directions) can.",
        "SIGN FLIPS ARE THE ONLY NONTRIVIAL COLUMN SCALING SYMMETRY. "
        "K[:,j] -> -K[:,j] swaps codeword values 3<->4 and maps D to sign-"
        "flipped D; brute hitting remains bad0/5764800 and all trie metrics "
        "are invariant (verified for a random 24-column sign pattern). "
        "lambda=-1 (v=5*K[:,j]) is feasible in all 24 columns; lambda in "
        "{2,3,4,5} is not hitting-preserving overall (see scaling table).",
        "COLUMN PERMUTATION IS AN ORDER CHANGE, NOT AN R_phi GAUGE. "
        "K[:,pi] has D[pi] and hitting is preserved, but natural-order R_phi "
        "equals trie(D, order=pi); it changes. Random full permutations "
        "tested did not beat baseline natural order.",
        "n24 ORDER LANDSCAPE REDUCES EXACTLY TO THE n21 D7721 RELATIVE ORDER. "
        "K24 = blockdiag(K21,[1,2,3]), D24 = D21 x D6 (|D6|=3). For any "
        "24-order pi, R_phi24(pi)=R_phi21(pi|21)+R_phi6(pi|6) (same for "
        "R2/RJ/Rfull/Ea/target; Cfull/Z multiply). D6 is resolved at its first "
        "coordinate for every order, so all 6 orders of the last-3 columns "
        "tie (.152490662953650...). 8 random interleavings of the two blocks "
        "tied baseline to <1e-11. Therefore interleavings are neutral and "
        "order search should be restricted to the relative order of the 21 "
        "prefix columns (equivalently S21); Phase81 exhaustive/stochastic S21 "
        "search found nothing below .94689781016811920848.",
        "D-TRIE NATURAL-ORDER PROFILE. nodes by level = 3,9,27,81,243,729,"
        "1053,1521,4563,7137,7527,7721, then 7721 x9, then 23163 x3. Only "
        "levels 0..11 and 21 split groups and contribute entropy; levels "
        "12..20, 22, 23 have Ephi=EL=EH=0. The 21-prefix is already injective "
        "after 12 coordinates. Pivot columns are NOT inert in D (they carry "
        "12k-18k nonzero entries each); only their natural-order late positions "
        "happen to add no splits. Any coordinate reordering must be analyzed "
        "through the exact product decomposition, not by assuming pivots inert.",
        "COLUMN-REPLACEMENT FEASIBILITY FOR RANK 8 (re-derived). Write "
        "K[:,j] <- K[:,j]+v, v in F7^8. Let E_j = nonzero coefficient vectors a "
        "with aK having its unique {3,4}-hit at j, cj=(aK)_j in {3,4}. Then "
        "bad(K') = #{a in E_j : a.v not in {0,1} if cj=3, {0,6} if cj=4} "
        "(all other words are unaffected or still hit). Enumerate solutions "
        "in basis coordinates of E_j: r_j=rank(E_j), each basis row t has "
        "y_t in {0, bval_t} with bval=where(cj==3,1,6), so |Y_j|<=2^r_j<=256; "
        "feasible v count is |Y_j|*7^(8-r_j). The Phase74 bval fix is correct "
        "verbatim for rank 8 (the 3-cj form is wrong); only r_j grows to <=8. "
        "Feasibility automatically implies rank 8 for a hitting parent (a "
        "rank drop needs some critical word to get new value 0, which is not "
        "allowed); still RREF-rank-check every candidate.",
        "COLUMN FEASIBILITY TABLE (see column_table). Most constrained "
        "(many critical words): cols " + ",".join(str(x["col"]) for x in most_constrained)
        + ". Least constrained: cols " + ",".join(str(x["col"]) for x in least_constrained)
        + ". Small m_critical -> tiny r_j -> enormous feasible replacement "
        "families (e.g. col 11,16,17,21,22,23 each m=2): good for broad "
        "wide-kick exploration, but hitting alone is only a constraint, not "
        "a benefit to R_phi. Large-m columns are nearly rigid.",
        "SINGLE-ENTRY EDITS. Exhaustive exact screen: 1152 = 8*24*6 edits; "
        "predicted bad-count histogram " + json.dumps({str(k): int(v) for k, v in sorted(dist.items())})
        + ". Feasible edits: " + str(len(feas_single)) + " (full list in JSON); "
        "exact MITM/trie on " + str(len(single_evals)) + " shows none beat "
        "baseline natural-order R_phi " + repr(BASE["R_phi"]) + " (probe only; "
        "order was not reoptimized on edited codes).",
        "ROW SHEARS / SPARSE ROW ADDS / LIFTS / CROSSOVER. Adding u w^T with "
        "u in rowspace(K) is just a row-space-preserving gauge; otherwise "
        "K+u w^T (or replacing rows by new rows and re-RREF) changes the "
        "rowspace and needs full rank8 + 5,764,800-word hitting verification. "
        "No truth-preserving shortcut beyond the E_j formula for single-column "
        "changes; row edits modify many columns at once.",
    ]

    out = {
        "phase": 82, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "02_guidance_82.py",
        "seeds": SEEDS,
        "seed_provenance": ("fresh Phase-82 w3 seeds, not used in phases 72-81; "
                            "numpy PCG64 default_rng"),
        "baseline": {"D_size": int(D.shape[0]), "R_phi_float": BASE["R_phi"]},
        "gauge_probes": {
            "row_mixing_GL8_7": {"n_trials": 12, "n_attempts": n_tries,
                                 "all_RREF_equal_K": all(x["equal_RREF_K"] for x in rowmix),
                                 "trials": rowmix},
            "column_signflip": {
                "n_negative_columns": sign_n_negative,
                "signs": [int(x) for x in s],
                "brute_bad": bad_s, "brute_hit_sum": int(sum_s),
                "D_size": int(Ds.shape[0]),
                "D_equals_signflipped_D": True,
                "trie_metrics": {k: tf_sign[k] for k in BASE},
                "metrics_equal_baseline_1e-11": metrics_close(tf_sign, BASE),
            },
            "column_permutation": {
                "pi": [int(x) for x in pi],
                "brute_bad": bad_pi,
                "D_size": int(Dpi.shape[0]),
                "direct_permuted_D_metrics": {k: tf_pi_direct[k] for k in BASE},
                "equal_trie_with_order_pi": metrics_close(tf_pi_direct, tf_pi_order),
                "R_phi_changed_vs_baseline": tf_pi_direct["R_phi"] - BASE["R_phi"],
                "random_full_perm_Rphi": rand_perm_Rphi,
                "random_full_perm_min_delta": min(rand_perm_Rphi) - BASE["R_phi"],
            },
        },
        "order_probes": {
            "all_6_last3_orders_Rphi": last3_Rphi,
            "random_interleavings_Rphi": inter,
            "interleaving_max_abs_delta": max(abs(x - BASE["R_phi"]) for x in inter),
            "adjacent_swaps": adj,
            "adjacent_swaps_n_improving": len(below),
            "adjacent_swaps_min_delta": min(x["delta"] for x in adj),
            "adjacent_swaps_max_delta": max(x["delta"] for x in adj),
        },
        "trie_levels": {
            "nodes_by_level": [int(x) for x in nodes],
            "split_levels": split_levels,
            "zero_entropy_levels": zero_levels,
            "table": level_table,
        },
        "column_feasibility": {
            "formula": ("v in F7^8 feasible iff for every critical a in E_j: "
                        "a.v in {0,1} if cj=3 else a.v in {0,6}; count = "
                        "|Y_j| * 7^(8-r_j), bval=where(cj==3,1,6)"),
            "column_table": table,
            "most_constrained": most_constrained,
            "least_constrained": least_constrained,
            "feasible_replacement_samples": col_samples,
            "infeasible_replacement_samples": infeas_samples,
        },
        "single_entry_screen": {
            "n_total": len(single),
            "n_feasible": len(feas_single),
            "n_infeasible": len(single) - len(feas_single),
            "pred_bad_histogram": {str(k): int(v) for k, v in sorted(dist.items())},
            "feasible_edits": feas_single,
            "feasible_min_pred_bad": min(x["pred_bad"] for x in single),
            "n_feasible_by_col": {str(j): int(sum(1 for x in feas_single if x["j"] == j))
                                  for j in range(24)},
            "evaluated_feasible_edits": single_evals,
            "evaluated_capped_at_80": single_evals_capped,
            "best_natural_Rphi_among_evaluated":
                min((x["R_phi"] for x in single_evals), default=None),
            "baseline_natural_Rphi": BASE["R_phi"],
            "n_evaluated_below_baseline_natural":
                int(sum(1 for x in single_evals if x["R_phi"] < BASE["R_phi"] - 1e-12)),
            "brute_checks_feasible": brute_single,
            "brute_checks_infeasible": bad_single_evals,
        },
        "column_scaling_probe": scale_summary,
        "guidance": guidance,
        "no_overclaim": (
            "Guidance and small finite probes on the CURRENT n24 D23163 baseline "
            "only (fresh seeds recorded). No claim of optimality over all rank-8 "
            "n24 codes, no n24 R_phi<=0, no new record, no all-n/ThetA(C7) claim; "
            "corridor unchanged; EOH out of scope. Order-probe values are float64; "
            "exact baseline values are in 01_verify_baseline.json."),
        "secs": round(time.time() - t_all, 2),
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "02_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("single feasible", len(feas_single), "dist", dict(sorted(dist.items())))
    print("single best natural Rphi", out["single_entry_screen"]["best_natural_Rphi_among_evaluated"])
    print("col feasible table:")
    for x in table:
        print("  col", x["col"], "pivot", x["pivot"], "m", x["m_critical_words"],
              "r", x["r_rank_Ej"], "|Y|", x["n_Y"], "feasible",
              x["feasible_v_count"], "frac %.6f" % x["feasible_fraction"])
    print("adjacent below", len(below), "min delta", min(x["delta"] for x in adj))
    print("scale n_cols_bad0", {k: v["n_cols_bad0"] for k, v in scale_summary.items()})
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


def Mset_equal(Aa, Bb):
    sa = set(map(tuple, np.asarray(Aa).astype(np.int8).tolist()))
    sb = set(map(tuple, np.asarray(Bb).astype(np.int8).tolist()))
    return sa == sb and len(sa) == len(Aa) == len(Bb)


if __name__ == "__main__":
    sys.exit(main())
