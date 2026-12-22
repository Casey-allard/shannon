#!/usr/bin/env python3
"""Phase 78 c7-e-w3: exact fixed-order column-shear neighbourhood of D7721
plus row-shear gauge check.

Moves: K' = K E with E = I + a e_k e_j^T, i.e. K'[:,j] = K[:,j] + a K[:,k]
(j != k, a in 1..6): 21*20*6 = 2520 proposals.

Exact facts used (derived in README):
  * hitting: baseline bad=0. K' x = K(E x); for a baseline codeword cK its
    value at the modified coordinate j becomes V_j + a V_k; all other values
    are unchanged. Hence only baseline single-hit words with unique hit j can
    lose their hit; word survives iff (V_j + a V_k) mod 7 in {3,4}. Predicted
    bad count = number of these critical words failing. Exact.
  * rank: E invertible (det 1), so rank K' = rank K = 7 for every proposal.
  * D = ker(K') cap {0,+-1}^21. Write y = E x (so K y = 0, x = E^{-1} y).
    Since E only alters coordinate k, x_l = y_l in {0,+-1} for l != k, while
    y_k may be any F7 value; and x_k = (y_k - a y_j) mod 7 must be in {0,+-1}.
    Therefore D' = { x = E^{-1} y : y in ker K, y_l in {0,+-1} (l != k),
    y_k in F7, (y_k - a y_j) mod 7 in {0, 1, 6} }.
    For each k we enumerate all such extended kernel vectors y once (21 MITM
    sweeps over {0,+-1}^20, 7 syndromes per k), then assemble D' for every
    feasible shear exactly. Validated against own_lib.mitm_D on samples.
Writes outputs/03_shear.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import neighbor_lib as N  # noqa: E402
import baseline_data as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def shear_K(K, j, k, a):
    Kp = K.copy()
    Kp[:, j] = (K[:, j] + a * K[:, k]) % 7
    return Kp


def extended_kernel_Y(K, k):
    """All y with K y = 0, y_l in {0,+-1} for l != k, y_k in F7 (stored 0..6).

    MITM over the 20 cube coordinates (10+10), 7 target syndromes for y_k.
    Columns of Y holding y_k are in 0..6 (not signed).
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    idx = [q for q in range(n) if q != k]
    a = 10
    left, right = idx[:a], idx[a:]
    Ls = N.trits_signed(a)
    Rs = N.trits_signed(10)
    Lm = np.where(Ls == -1, 6, Ls).astype(np.int64)
    Rm = np.where(Rs == -1, 6, Rs).astype(np.int64)
    SL = (Lm @ K[:, left].T) % 7
    SR = (Rm @ K[:, right].T) % 7
    pw = np.array([7 ** (r - 1 - q) for q in range(r)], dtype=np.int64)
    sk = SR @ pw
    order = np.argsort(sk, kind="stable")
    rs = sk[order]
    outs = []
    for c in range(7):
        tgt = (-c * K[:, k]) % 7
        delta = (tgt[None, :] - SL) % 7
        qk = delta @ pw
        lo = np.searchsorted(rs, qk, side="left")
        hi = np.searchsorted(rs, qk, side="right")
        cnt = hi - lo
        tot = int(cnt.sum())
        if tot == 0:
            continue
        li = np.repeat(np.arange(len(qk), dtype=np.int64), cnt)
        starts = lo[li]
        cum = np.arange(tot, dtype=np.int64) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        ri = order[starts + cum]
        Y = np.zeros((tot, n), dtype=np.int8)
        Y[:, left] = Ls[li]
        Y[:, right] = Rs[ri]
        Y[:, k] = c
        outs.append(Y)
    if not outs:
        return np.zeros((0, n), dtype=np.int8)
    return np.vstack(outs)


def shear_D_from_Y(Y, k, j, a):
    """Exact D' for shear (j,k,a) from extended_kernel_Y(K,k)."""
    c = Y[:, k].astype(np.int64)
    yj = Y[:, j].astype(np.int64)
    xm = (c - a * yj) % 7
    mask = (xm == 0) | (xm == 1) | (xm == 6)
    xs = np.where(xm == 6, -1, xm).astype(np.int8)
    X = Y[mask].copy()
    X[:, k] = xs[mask]
    return X


def main():
    t_all = time.time()
    K = np.array(A.K_D7721, dtype=np.int64) % 7
    D = L.mitm_D(K)
    base_tf = L.trie_float(D)
    base = float(base_tf["R_phi"])
    n = 21
    print("baseline float R_phi", base, "D", D.shape[0], flush=True)

    # ---- critical words ---------------------------------------------------
    t0 = time.time()
    crit = H.scan_hitting(K, chunk=300000, collect=True)
    coeff = crit["crit_coeff"]
    crit_val = crit["crit_val"]
    crit_col = crit["crit_col"]
    Vcrit = (coeff @ K) % 7
    chk("critical_words_scan_bad0",
        crit["bad"] == 0 and crit["nonzero"] == 823542, int(crit["bad"]))
    chk("critical_values_match_code_coordinates",
        bool(np.all(Vcrit[np.arange(len(crit_col)), crit_col] == crit_val)),
        {"ncrit": int(len(crit_col))})
    chk("baseline_critical_values_are_3_or_4",
        bool(np.all((crit_val == 3) | (crit_val == 4))))
    t_crit = time.time() - t0
    print("critical words", len(crit_col), "secs", round(t_crit, 2), flush=True)

    # ---- loop over all 2520 shears (exact hitting screen) -----------------
    t0 = time.time()
    proposals = 0
    feasible = []
    infeasible_bad = []
    for j in range(n):
        sel = np.flatnonzero(crit_col == j)
        vj = Vcrit[sel, j] if len(sel) else np.zeros(0, dtype=np.int64)
        for k in range(n):
            if k == j:
                continue
            vk = Vcrit[sel, k] if len(sel) else np.zeros(0, dtype=np.int64)
            for a in range(1, 7):
                proposals += 1
                if len(sel):
                    nv = (vj + a * vk) % 7
                    badpred = int(np.sum((nv != 3) & (nv != 4)))
                else:
                    badpred = 0
                if badpred == 0:
                    feasible.append((j, k, a))
                else:
                    infeasible_bad.append(badpred)
    chk("shear_proposals_2520",
        proposals == 2520 and len(feasible) + len(infeasible_bad) == 2520,
        {"proposals": proposals, "feasible": len(feasible),
         "infeasible": len(infeasible_bad)})
    print("shear feasible", len(feasible), "of", proposals,
          "secs", round(time.time() - t0, 2), flush=True)

    # ---- validate exact hitting predictor on samples ----------------------
    feas_sample = (feasible[:2] + feasible[len(feasible) // 2: len(feasible) // 2 + 2]
                   + feasible[-2:]) if feasible else []
    feas_sample = list(dict.fromkeys(feas_sample))[:6]
    all_triples = [(j, k, a) for j in range(n) for k in range(n) if k != j
                   for a in range(1, 7)]
    feas_set = set(feasible)
    infeas_triples = [t for t in all_triples if t not in feas_set]
    infeas_sample = ([infeas_triples[0], infeas_triples[len(infeas_triples) // 2],
                      infeas_triples[-1]] if infeas_triples else [])

    def pred_bad(j, k, a):
        sel = np.flatnonzero(crit_col == j)
        if len(sel) == 0:
            return 0
        nv = (Vcrit[sel, j] + a * Vcrit[sel, k]) % 7
        return int(np.sum((nv != 3) & (nv != 4)))

    brute_checks = []
    for (j, k, a) in (feas_sample + infeas_sample):
        Kp = shear_K(K, j, k, a)
        hb = L.hitting_brute(Kp)
        pd = pred_bad(j, k, a)
        brute_checks.append({"shear": [int(j), int(k), int(a)],
                             "predicted_bad": pd, "brute_bad": int(hb["bad"]),
                             "match": bool(int(hb["bad"]) == pd),
                             "is_feasible": pd == 0})
    chk("shear_feasibility_predictor_matches_direct_brute_9_samples",
        len(brute_checks) == len(feas_sample) + len(infeas_sample)
        and all(r["match"] for r in brute_checks), brute_checks)

    # ---- assemble extended kernel Y_k lazily and evaluate feasible shears --
    t0 = time.time()
    Ycache = {}

    def getY(k):
        if k not in Ycache:
            Y = extended_kernel_Y(K, k)
            if Y.shape[0]:
                assert not np.any((Y.astype(np.int64) @ K.T) % 7)
            Ycache[k] = Y
        return Ycache[k]

    rows = []
    rank_fail = []
    kernel_fail = []
    feasible_set = set(feasible)
    for (j, k, a) in feasible:
        Kp = shear_K(K, j, k, a)
        if L.rank_gf7(Kp, 21) != 7:
            rank_fail.append([int(j), int(k), int(a)])
        X = shear_D_from_Y(getY(k), k, j, a)
        if X.shape[0] and np.any((X.astype(np.int64) @ Kp.T) % 7 != 0):
            kernel_fail.append([int(j), int(k), int(a)])
        tn = L.trie_float(X)
        rows.append({"shear": [int(j), int(k), int(a)], "D": int(X.shape[0]),
                     "R_phi": float(tn["R_phi"]), "R2": float(tn["R2"]),
                     "R_J": float(tn["R_J"]), "R_full": float(tn["R_full"])})
    t_eval = time.time() - t0
    chk("shear_all_feasible_rank7_and_kernel_exact",
        len(rank_fail) == 0 and len(kernel_fail) == 0 and len(rows) == len(feasible),
        {"feasible": len(feasible), "rank_fail": rank_fail[:5],
         "kernel_fail": kernel_fail[:5]})
    print("evaluated feasible shears", len(rows),
          "Y cache sizes", {k: int(v.shape[0]) for k, v in Ycache.items()},
          "secs", round(t_eval, 2), flush=True)

    # ---- validate D assembly vs own MITM on samples -----------------------
    mitm_checks = []
    for (j, k, a) in feas_sample[:4]:
        Kp = shear_K(K, j, k, a)
        X = shear_D_from_Y(getY(k), k, j, a)
        Ddirect = L.mitm_D(Kp)
        ok = (X.shape == Ddirect.shape
              and set(map(tuple, X.astype(np.int8).tolist()))
              == set(map(tuple, Ddirect.astype(np.int8).tolist())))
        t1 = L.trie_float(X)
        t2 = L.trie_float(Ddirect)
        mitm_checks.append({
            "shear": [int(j), int(k), int(a)], "n": int(X.shape[0]),
            "equals_own_MITM": bool(ok),
            "R_phi_float_equal": bool(abs(t1["R_phi"] - t2["R_phi"]) < 1e-14),
            "R2_float_equal": bool(abs(t1["R2"] - t2["R2"]) < 1e-14)})
    chk("shear_D_assembly_equals_own_MITM_on_samples",
        len(mitm_checks) > 0 and all(r["equals_own_MITM"] and r["R_phi_float_equal"]
                                     and r["R2_float_equal"] for r in mitm_checks),
        mitm_checks)

    # ---- summarize --------------------------------------------------------
    if rows:
        rp = np.array([r["R_phi"] for r in rows])
        r2 = np.array([r["R2"] for r in rows])
        rj = np.array([r["R_J"] for r in rows])
        rf = np.array([r["R_full"] for r in rows])
        dd = np.array([r["D"] for r in rows])
        Dbase = D.shape[0]
        imp = int(np.sum(rp < base - 1e-10))
        eq = int(np.sum(np.abs(rp - base) <= 1e-10))
        r2_imp = int(np.sum(r2 < base_tf["R2"] - 1e-10))
        best_i = int(np.argmin(rp))
        best_r2_i = int(np.argmin(r2))
        best_rf_i = int(np.argmin(rf))
        best_rj_i = int(np.argmin(rj))
        eq_rows = [r for r in rows if abs(r["R_phi"] - base) <= 1e-10]
        summary = {
            "feasible": len(rows), "proposals": proposals,
            "infeasible": len(infeasible_bad),
            "improving_Rphi_below_base_1e-10": imp,
            "equal_Rphi_within_1e-10": eq,
            "R2_improving_below_base_1e-10": r2_imp,
            "baseline_D_size": int(Dbase),
            "D_equals_baseline_size_count": int(np.sum(dd == Dbase)),
            "R_phi_range": [float(rp.min()), float(rp.max())],
            "R_phi_mean": float(rp.mean()),
            "R2_range": [float(r2.min()), float(r2.max())],
            "R_J_range": [float(rj.min()), float(rj.max())],
            "R_full_range": [float(rf.min()), float(rf.max())],
            "D_range": [int(dd.min()), int(dd.max())], "D_mean": float(dd.mean()),
            "corr_D_R_phi_float": float(np.corrcoef(dd, rp)[0, 1]),
            "best_R_phi": rows[best_i],
            "best_R2": rows[best_r2_i],
            "best_R_J": rows[best_rj_i],
            "best_R_full": rows[best_rf_i],
            "equal_Rphi_shears": eq_rows,
            "nontrivial_Rphi_range": ([float(min(r["R_phi"] for r in rows
                                                 if abs(r["R_phi"] - base) > 1e-10)),
                                        float(max(r["R_phi"] for r in rows))]
                                       if any(abs(r["R_phi"] - base) > 1e-10 for r in rows)
                                       else None),
        }
    else:
        summary = {"feasible": 0, "proposals": proposals,
                   "infeasible": len(infeasible_bad)}

    # ---- row-shear gauge check -------------------------------------------
    rng2 = np.random.default_rng(782)
    row_shears = []
    for trial in range(3):
        i, l = [int(x) for x in rng2.choice(7, size=2, replace=False)]
        a = int(rng2.integers(1, 7))
        Erow = np.eye(7, dtype=np.int64)
        Erow[i, l] = a
        Kp = (Erow @ K) % 7
        Rp, pivp = L.rref_gf7(Kp)
        Dp = L.mitm_D(Kp)
        tsp = L.trie_float(Dp)
        same_D = (Dp.shape == D.shape and
                  set(map(tuple, Dp.astype(np.int8).tolist()))
                  == set(map(tuple, D.astype(np.int8).tolist())))
        row_shears.append({"trial": trial, "row_op": [i, l, a],
                           "rref_equals_K": bool(np.array_equal(Rp, K)),
                           "same_D": bool(same_D),
                           "R_phi_same": bool(abs(tsp["R_phi"] - base) < 1e-12),
                           "R2_same": bool(abs(tsp["R2"] - base_tf["R2"]) < 1e-12)})
    chk("row_shears_are_exact_gauge_ties_RREF_D_metrics",
        all(r["rref_equals_K"] and r["same_D"] and r["R_phi_same"] and r["R2_same"]
            for r in row_shears), row_shears)

    out = {
        "phase": 78, "pod": "pod_e_entropy", "member": "c7-e-w3",
        "script": "03_shear.py",
        "baseline": {"label": "current n21 D7721", "R_phi_float": base,
                     "R2_float": float(base_tf["R2"]),
                     "R_J_float": float(base_tf["R_J"]),
                     "R_full_float": float(base_tf["R_full"]),
                     "D_size": int(D.shape[0])},
        "move_family": "K'[:,j] = K[:,j] + a*K[:,k], j != k, a in 1..6 (2520 proposals), fixed coordinate order",
        "critical_words": int(len(crit_col)),
        "extended_kernel_sizes_by_k": {str(k): int(v.shape[0])
                                       for k, v in sorted(Ycache.items())},
        "feasibility_predictor_direct_brute_checks": brute_checks,
        "D_assembly_MITM_checks": mitm_checks,
        "summary": summary,
        "all_feasible_shears": rows,
        "row_shear_gauge_checks": row_shears,
        "corridor": A.CORRIDOR,
        "no_overclaim": ("Exact over the finite column-shear neighbourhood of the "
                         "current D7721 RREF at fixed identity coordinate order; "
                         "no claim about other representations, multi-column edits, "
                         "colfull replacements, lifts, crossovers or order changes. "
                         "No R_phi<=0, no all-n proof, no Theta claim; corridor unchanged."),
        "secs": {"critical_words": round(t_crit, 2), "eval_feasible": round(t_eval, 2),
                 "total": round(time.time() - t_all, 2)},
        "all_checks_ok": all(c["ok"] for c in CHECKS),
        "n_checks": len(CHECKS), "checks": CHECKS,
    }
    with open(os.path.join(OUT, "03_shear.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("summary", {k: v for k, v in summary.items() if k not in
                      ("best_R_phi", "best_R2", "best_R_J", "best_R_full",
                       "equal_Rphi_shears")})
    for key in ("best_R_phi", "best_R2", "best_R_full"):
        print(key, summary.get(key))
    print("equal Rphi shears", [(r["shear"], r["D"], r["R_phi"]) for r in
                                summary.get("equal_Rphi_shears", [])])
    print("row shears ok", all(r["same_D"] for r in row_shears))
    print("checks", out["all_checks_ok"], out["n_checks"], "secs", out["secs"])
    if not out["all_checks_ok"]:
        print([c["check"] for c in CHECKS if not c["ok"]])
    return 0 if out["all_checks_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
