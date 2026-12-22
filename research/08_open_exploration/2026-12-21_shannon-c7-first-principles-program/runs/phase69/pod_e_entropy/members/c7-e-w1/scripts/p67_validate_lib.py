#!/usr/bin/env python3
"""Phase 67 w1: independent exact validation of the best n15 candidate.

Checks: rank/RREF over F7; hitting brute over all 7^5-1=16806 nonzero codewords
(two implementations); D by (7,8) and (8,7) MITM, RREF MITM, and direct 3^15
enumeration; stats by phase65 n15eval evaluator, phase66 w2 lib_eval
(independent recursion), fast15, and high-precision Decimal (60+ digits).
"""
from __future__ import annotations
import json, math, sys, time, os
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F

OUT = HERE.parent / "outputs"
RUNS = HERE.parents[4]  # .../runs
LIB2 = RUNS / "phase66" / "pod_e_entropy" / "members" / "c7-e-w2" / "scripts"
sys.path.insert(0, str(LIB2))
import lib_eval as L2

K15_BASE = [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
            [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
            [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
            [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
            [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
BASELINE_RPHI = 0.7019461729036891


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


# ----------------------------- high precision Decimal ----------------------
def dec_pi(prec=90):
    getcontext().prec = prec + 10
    def atan_inv(n):
        x = Decimal(1) / Decimal(n)
        x2 = x * x
        term = x
        s = x
        k = 1
        eps = Decimal(10) ** (-(prec + 8))
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < eps:
                break
            s += add
            k += 1
        return s
    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)


def dec_cos(x, prec=90):
    term = Decimal(1)
    s = term
    k = 1
    eps = Decimal(10) ** (-(prec + 8))
    while True:
        term = -term * x * x / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < eps:
            break
        s += term
        k += 1
    return s


def dec_consts(prec=90):
    getcontext().prec = prec + 10
    pi = dec_pi(prec)
    cos7 = dec_cos(pi / Decimal(7), prec)
    u1 = Decimal(1) / (Decimal(2) * cos7)
    ln1u = (Decimal(1) / u1).ln()
    return u1, ln1u, pi


def phi_dec(C):
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / Decimal(7):
        return ln7
    if C >= Decimal(1):
        return Decimal(0)
    # branch m in [2..7] with 1/m <= C <= 1/(m-1)
    m = 7
    for mm in range(2, 8):
        if C >= Decimal(1) / Decimal(mm):
            m = mm
            break
    V = Decimal(m) * C - Decimal(1)
    if V < 0:
        V = Decimal(0)
    d = (V / Decimal(m - 1)).sqrt()
    a = (Decimal(1) - Decimal(m - 1) * d) / Decimal(m)
    if a < 0:
        a = Decimal(0)
    b = a + d
    if b > 1:
        b = Decimal(1)
    ent = Decimal(0)
    if b > 0:
        ent -= Decimal(m - 1) * b * b.ln()
    if a > 0:
        ent -= a * a.ln()
    return ent


def decimal_stats(K, order, prec=70):
    """High precision R_phi, R2, R_J, R_full, HminusL, Ea, target."""
    u1, ln1u, pi = dec_consts(prec)
    D, wt = F.build_D_rref(tuple(tuple(int(x) for x in r) for r in K), 15)
    # order the D columns by coordinate order
    Da = D[:, order]
    n = 15
    m = len(D)
    W = [u1 ** int(w) for w in wt]
    Z = sum(W, Decimal(0))
    pr = [w / Z for w in W]
    Ea = sum((p * Decimal(int(w)) for p, w in zip(pr, wt)), Decimal(0))
    target = Ea * ln1u
    Cfull = sum((p * p for p in pr), Decimal(0))
    # prefix masses in Decimal
    lev = [dict() for _ in range(n + 1)]
    for d, p in zip(Da, pr):
        key = ()
        lev[0][key] = lev[0].get(key, Decimal(0)) + p
        for L in range(1, n + 1):
            key = key + (int(d[L - 1]),)
            lev[L][key] = lev[L].get(key, Decimal(0)) + p
    EP = [Decimal(0)] * n
    EL = [Decimal(0)] * n
    EC = [Decimal(0)] * n
    EH = [Decimal(0)] * n
    for i in range(n):
        child = {}
        for ch, cm in lev[i + 1].items():
            child.setdefault(ch[:i], []).append(cm)
        for par, mp in lev[i].items():
            C = sum(((cm / mp) ** 2 for cm in child.get(par, [])), Decimal(0))
            if C < Decimal(1) / Decimal(7):
                C = Decimal(1) / Decimal(7)
            if C > 1:
                C = Decimal(1)
            EC[i] += mp * C
            EL[i] += mp * (-C.ln())
            EP[i] += mp * phi_dec(C)
            EH[i] += mp * (-C.ln())
    R2 = sum(EL, Decimal(0)) - target
    Rphi = sum(EP, Decimal(0)) - target
    RJ = sum((-x.ln() for x in EC), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    return {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "Ea": Ea, "target": target, "Z": Z, "C_full": Cfull,
            "D_size": m, "prec": prec}


def direct_signed_kernel(K, chunk=2 ** 21):
    """Independent direct scan of all 3^15 signed vectors against K d^T = 0."""
    A = np.asarray(K, dtype=np.int16) % 7
    n = A.shape[1]
    total = 3 ** n
    out = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        raw = np.empty((en - st, n), dtype=np.int8)
        t = idx.copy()
        for j in range(n):
            raw[:, j] = (t % 3 - 1).astype(np.int8)
            t //= 3
        prod = (raw.astype(np.int16) @ A.T) % 7
        mask = np.all(prod == 0, axis=1)
        out.append(raw[mask])
    D = np.vstack(out)
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


def main():
    t0 = time.time()
    res = json.loads((OUT / "02_deep_search_results.json").read_text())
    best = res["best"]
    K = [[int(x) for x in r] for r in best["key"]]
    order = [int(x) for x in best["order"]]
    out = {"phase": 67, "worker": "c7-pod-e/p67-w1",
           "candidate_tag": best["tag"], "K": K, "order": order,
           "search_reported_R_phi": best["R_phi"],
           "search_reported_D": best["D"],
           "baseline_brief_R_phi": BASELINE_RPHI}
    # candidate may already equal baseline (no improvement)
    key = E.rref_key(K, 15, 5)
    out["rref"] = [list(r) for r in key]
    out["is_rref"] = (key == tuple(tuple(r) for r in K))
    out["rank"] = E.rank_mod7(K)
    # hitting: two brute implementations
    out["bad_n15eval"] = int(E.bad_count(K))
    out["bad_mask"] = int(F.HittingMasks().bad_count(K))
    out["hitting_nonzero_total"] = 16806
    out["hitting_ok"] = (out["bad_n15eval"] == 0 and out["bad_mask"] == 0)
    # D constructions
    D1, wt1, w1 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8), return_weights=True)
    D2, wt2 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (8, 7))
    D3, wt3 = F.build_D_rref(key, 15)
    out["D_size_mitm_7_8"] = len(D1)
    out["D_size_mitm_8_7"] = len(D2)
    out["D_size_rref_mitm"] = len(D3)
    s1 = set(map(tuple, D1.tolist())); s2 = set(map(tuple, D2.tolist()))
    s3 = set(map(tuple, D3.tolist()))
    out["D_sets_equal_7_8_vs_8_7_vs_rref"] = (s1 == s2 == s3)
    out["D_weight_histogram"] = {str(i): int(c) for i, c in enumerate(np.bincount(wt1))}
    # direct 3^15 enumeration
    t = time.time()
    Dd, wtd = direct_signed_kernel(key)
    out["D_direct_3^15_size"] = len(Dd)
    out["D_direct_equals_mitm"] = (set(map(tuple, Dd.tolist())) == s1)
    out["D_direct_wall_s"] = time.time() - t
    # stats: phase65 evaluator (numpy group + phi_np) and phase66 w2 lib_eval
    ev = E.Evaluator()
    r_ref = ev.eval_key(key, order=order, want_levels=True)
    fe = F.FastEval()
    r_fast = fe.eval_key(key, order=order, want_levels=True)
    # independent lib_eval: direct signed kernel with split=7, sequential scalar recursion
    D_l2 = L2.signed_kernel_mitm([list(r) for r in key], split=7)
    # order D_l2 columns if order != identity
    if order != list(range(15)):
        inv = [0] * 15
        for pos, col in enumerate(order):
            inv[col] = pos
        D_l2o = [(tuple(d[c] for c in order), w) for d, w in D_l2]
    else:
        D_l2o = D_l2
    st2 = L2.sequential_stats(D_l2o, n=15)
    out["lib_eval_independent"] = {k: st2[k] for k in
                                   ("D_size", "Z", "E_a", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")}
    metrics = ("D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")
    out["n15eval_ref"] = {k: r_ref[k] for k in metrics}
    out["fast15"] = {k: r_fast[k] for k in metrics}
    out["max_abs_diff_fast_vs_n15eval"] = max(abs(r_fast[k] - r_ref[k]) for k in
                                              ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"))
    k2 = {"Ea": "E_a"}
    out["max_abs_diff_libeval_vs_n15eval"] = max(abs(st2[k2.get(k, k)] - r_ref[k]) for k in
                                                  ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"))
    # high precision Decimal
    for prec in (60,):
        t = time.time()
        dbest = decimal_stats(key, order, prec)
        dbase = decimal_stats(E.rref_key(K15_BASE, 15, 5), list(range(15)), prec)
        out[f"decimal_{prec}"] = {
            "best": {k: str(v) for k, v in dbest.items()},
            "baseline": {k: str(v) for k, v in dbase.items()},
            "best_R_phi_float": float(dbest["R_phi"]),
            "baseline_R_phi_float": float(dbase["R_phi"]),
            "improvement_decimal": str(dbase["R_phi"] - dbest["R_phi"]),
            "baseline_matches_brief_exact_decimal_.7019461729036831534":
                abs(dbase["R_phi"] - Decimal("0.7019461729036831534")) < Decimal("1e-18"),
            "wall_s": time.time() - t,
        }
    d = out["decimal_60"]
    # Normalize: permute columns by the evaluation order so identity order gives
    # the same statistics; canonicalize to RREF.  Hitting is invariant under
    # coordinate permutation.  This is the row-space record in brief format.
    Kn_raw = [[K[r][order[j]] for j in range(15)] for r in range(5)]
    keyn = E.rref_key(Kn_raw, 15, 5)
    out["normalized_RREF_rows_identity_order"] = [list(r) for r in keyn] if keyn else None
    out["normalized_rank"] = E.rank_mod7(Kn_raw)
    out["normalized_bad_n15eval"] = int(E.bad_count(Kn_raw))
    out["normalized_is_hitting"] = (out["normalized_bad_n15eval"] == 0)
    rn_ref = ev.eval_key(keyn, order=list(range(15))) if keyn is not None else None
    rn_fast = fe.eval_key(keyn, order=list(range(15))) if keyn is not None else None
    dn = decimal_stats(keyn, list(range(15)), 60) if keyn is not None else None
    out["normalized_identity_metrics"] = {
        "n15eval": {k: rn_ref[k] for k in metrics} if rn_ref else None,
        "fast15": {k: rn_fast[k] for k in metrics} if rn_fast else None,
        "decimal_R_phi_str": str(dn["R_phi"]) if dn else None,
        "R_phi_matches_permuted_decimal": bool(dn is not None and abs(dn["R_phi"] - dbest["R_phi"]) < Decimal("1e-45")),
        "max_abs_diff_fast_vs_n15eval": max(abs(rn_fast[k] - rn_ref[k]) for k in
                                            ("Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")) if rn_ref else None,
    }
    out["candidate_below_baseline"] = (Decimal(d["best"]["R_phi"]) <
                                       Decimal(d["baseline"]["R_phi"]))
    out["candidate_below_original_brief_record"] = (Decimal(d["best"]["R_phi"]) <
                                                     Decimal("0.701946172904"))
    out["candidate_le_zero"] = (Decimal(d["best"]["R_phi"]) <= 0)
    out["all_validation_checks_ok"] = bool(
        out["rank"] == 5 and out["is_rref"] and out["hitting_ok"] and
        out["D_sets_equal_7_8_vs_8_7_vs_rref"] and out["D_direct_equals_mitm"] and
        out["max_abs_diff_fast_vs_n15eval"] < 1e-11 and
        out["max_abs_diff_libeval_vs_n15eval"] < 1e-11 and
        d["baseline_matches_brief_exact_decimal_.7019461729036831534"] and
        out["normalized_rank"] == 5 and out["normalized_is_hitting"] and
        out["normalized_identity_metrics"]["R_phi_matches_permuted_decimal"])
    out["wall_s"] = time.time() - t0
    (OUT / "03_validate_best.json").write_text(json.dumps(clean(out), indent=1))
    print("rank", out["rank"], "bad", out["bad_n15eval"], "D", len(D1), "Ddirect", len(Dd),
          "Ddirect==MITM", out["D_direct_equals_mitm"])
    print("R_phi ref %.16f fast %.16f" % (r_ref["R_phi"], r_fast["R_phi"]))
    print("R2 %.16f RJ %.16f Rfull %.16f H-L %.16f" %
          (r_ref["R2"], r_ref["R_J"], r_ref["R_full"], r_ref["HminusL"]))
    print("decimal best", d["best"]["R_phi"])
    print("decimal base", d["baseline"]["R_phi"])
    print("improvement", d["improvement_decimal"], "below?", out["candidate_below_baseline"],
          "below .701946172904?", out["candidate_below_original_brief_record"], "<=0?", out["candidate_le_zero"])
    print("baseline matches brief exact:", d["baseline_matches_brief_exact_decimal_.7019461729036831534"])
    print("max diffs", out["max_abs_diff_fast_vs_n15eval"], out["max_abs_diff_libeval_vs_n15eval"])
    print("all_validation_checks_ok", out["all_validation_checks_ok"], "wall", round(out["wall_s"], 2))


if __name__ == "__main__":
    main()
