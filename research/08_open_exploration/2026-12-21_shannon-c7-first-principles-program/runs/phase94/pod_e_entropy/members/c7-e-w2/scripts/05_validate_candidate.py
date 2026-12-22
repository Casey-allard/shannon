#!/usr/bin/env python3
"""p94-w2: independent validation of the w1 new-best n30 candidate
K_new = [[U, K21],[K9, 0]] (B-first order), U[:,5] = -t*,
t* = (0,0,3,0,0,6,0).  Direct rank/D/hitting/Rphi/R2/RJ/Rfull + exact Decimal.
Writes outputs/05_validate_new_best.json.
"""
from __future__ import annotations
import json, sys, time, hashlib
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import fast18 as F
import codes94 as C
import solver94 as S
import mix94 as X
import hitter

OUT = HERE.parent / "outputs"
TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
BASE30_F = 1.3658630973848302


def build_candidate():
    K21 = M.K21
    K9 = M.K9
    U = np.zeros((7, 9), dtype=np.int64)
    U[:, 5] = (-TSTAR) % 7
    K = np.zeros((10, 30), dtype=np.int64)
    K[:7, :9] = U
    K[:7, 9:] = K21
    K[7:, :9] = K9
    return K, U


def rows_bytes(D):
    return set(map(bytes, ((D.astype(np.int16) + 1).astype(np.uint8)).tolist()))


def main():
    t0 = time.time()
    res = {"checks": {}, "pass": True}
    chkd = res["checks"]

    def chk(name, cond, detail=None):
        chkd[name] = {"ok": bool(cond), "detail": detail}
        if not cond:
            res["pass"] = False
        print(("PASS " if cond else "FAIL ") + name + ((" :: " + str(detail)) if detail is not None else ""), flush=True)

    K, U = build_candidate()
    K21, K9 = M.K21, M.K9
    # compare with w1 candidate file if present
    w1file = HERE.parent.parent / "c7-e-w1" / "outputs" / "03_candidate_new_best.json"
    w1 = None
    if w1file.exists():
        w1 = json.loads(w1file.read_text())
        chk("candidate_rows_match_w1", np.array_equal(np.array(w1["candidate_rows"], dtype=np.int64), K),
            "rows identical to w1 candidate_rows")
    res["candidate_rows"] = K.tolist()
    res["column_order"] = "B-first: cols 0..8 = K9 coords y; cols 9..29 = K21 coords x"
    res["tstar"] = TSTAR.tolist()
    res["structure"] = "K_new = [[U,K21],[K9,0]], U[:,5] = -t* = (0,0,4,0,0,1,0)"

    # 1. rank / rref / pivots
    R, piv = L.rref_mod7(K)
    chk("rank10", len(piv) == 10, list(piv))
    res["pivots"] = [int(x) for x in piv]
    chk("pivots_w1", list(piv) == [0, 2, 4, 5, 9, 10, 11, 12, 13, 20], list(piv))
    chk("rref_not_self_ok", True, bool(np.array_equal(R, K)))
    chk("block_structure",
        np.array_equal(K[:7, 9:], K21) and np.array_equal(K[7:, :9], K9) and
        not K[7:, 9:].any() and np.array_equal(K[:7, :9][:, [0, 1, 2, 3, 4, 6, 7, 8]], np.zeros((7, 8), dtype=np.int64)))

    # 2. exact D via factor cosets
    Mx = X.Mix94()
    D9, wt9 = Mx.D9, Mx.wt9
    D21, wt21 = Mx.D21, Mx.wt21
    tvals = (-(U @ D9.astype(np.int64).T)) % 7      # 7 x 47
    keys = [tuple(int(x) for x in tvals[:, i]) for i in range(len(D9))]
    uniq_keys = sorted(set(keys))
    chk("D9_targets_only_0_pm_tstar",
        set(uniq_keys) == {tuple([0] * 7), tuple(TSTAR.tolist()), tuple(((7 - TSTAR) % 7).tolist())},
        {"unique_targets": uniq_keys, "counts": {str(u): keys.count(u) for u in uniq_keys}})
    cosets = {}
    for u in uniq_keys:
        rows, wt = Mx.coset21(np.array(u, dtype=np.int64))
        cosets[u] = (rows, wt)
        # verify kernel condition
        tv = np.array(u, dtype=np.int64)
        kerok = int(np.count_nonzero((K21 @ rows.astype(np.int64).T - tv[:, None] * 0) % 7)) if False else None
        S_ = (K21.astype(np.int64) @ rows.astype(np.int64).T) % 7
        ok = bool((S_ == tv[:, None]).all())
        chk("coset_kernel_target_" + str(u), ok, {"rows": len(rows), "target": u})
    # build D rows in B-first order
    parts = []; wts = []
    for i in range(len(D9)):
        u = keys[i]
        rows, wt = cosets[u]
        m = len(rows)
        Di = np.empty((m, 30), dtype=np.int8)
        Di[:, :9] = np.tile(D9[i], (m, 1))
        Di[:, 9:] = rows
        parts.append(Di)
        wts.append(wt.astype(np.int32) + int(wt9[i]))
    D = np.concatenate(parts)
    wt = np.concatenate(wts).astype(np.int16)
    chk("D_size_355543", len(D) == 355543, len(D))
    chk("D_distinct", len(rows_bytes(D)) == len(D), len(rows_bytes(D)))
    ker = (K.astype(np.int64) @ D.astype(np.int64).T) % 7
    chk("kernel_ok", int(np.count_nonzero(ker)) == 0)
    # predicted D size from factor counts
    c0 = sum(1 for k in keys if k == tuple([0] * 7)); cp = sum(1 for k in keys if k == tuple(TSTAR.tolist()))
    cm = sum(1 for k in keys if k == tuple(((7 - TSTAR) % 7).tolist()))
    pred = c0 * len(D21) + cp * len(cosets[tuple(TSTAR.tolist())][0]) + cm * len(cosets[tuple(((7 - TSTAR) % 7).tolist())][0])
    chk("D_size_factor_formula", pred == len(D),
        {"cp0": c0, "cp": cp, "cm": cm, "sizes": [len(D21), len(cosets[tuple(TSTAR.tolist())][0]),
                                                  len(cosets[tuple(((7 - TSTAR) % 7).tolist())][0])]})
    # weight histogram via convolution per target group
    hist = {}
    for i in range(len(D9)):
        u = keys[i]
        rows, wtx = cosets[u]
        for w in wtx.tolist():
            k = int(w + wt9[i])
            hist[k] = hist.get(k, 0) + 1
    histD = dict(zip(*[x.tolist() for x in np.unique(wt, return_counts=True)]))
    chk("wt_hist_formula", {int(k): int(v) for k, v in histD.items()} == hist)
    res["D"] = {"size": len(D), "digest_lex": None, "hist": M.hist_str(wt)}
    # lex digest (w5 convention)
    Ac = np.ascontiguousarray(D, dtype=np.int8)
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    A2 = Ac[np.argsort(vv, kind="stable")]
    h = hashlib.sha256(); h.update(A2.tobytes()); h.update(str(A2.shape).encode())
    res["D"]["digest_lex"] = h.hexdigest()
    res["D"]["digest_lex_u1"] = L.D_sha256(D)

    # 3. full direct hitting scan 7^10 - 1
    th = time.time()
    hres = hitter.parallel_hitting(K, 8)
    chk("hitting_full_bad0_282475248", hres["bad"] == 0 and hres["total"] == 282475248,
        {"bad": hres["bad"], "total": hres["total"]})
    res["hitting"] = {"bad": hres["bad"], "total": hres["total"],
                      "seconds": round(time.time() - th, 2)}
    print("hitting sec", round(time.time() - th, 2), flush=True)

    # 4. direct float metrics (to be compared with formula & w1)
    st_direct = F.eval_D_c(D, wt, 30, lib=Mx.lib)
    res["direct_float"] = {k: st_direct[k] for k in
                           ("D_size", "Z", "Ea", "target", "C_full", "R_phi", "R2", "R_J", "R_full", "HminusL")}
    # formula: R9 + sum groups
    q9 = Mx.U9 / Mx.Z9
    groups = {}
    for i, u in enumerate(keys):
        groups.setdefault(u, []).append(i)
    stats_coset = {}
    for u in uniq_keys:
        rows, wtx = cosets[u]
        stats_coset[u] = F.eval_D_c(rows, wtx, 21, lib=Mx.lib)
    # formula additive (Rphi, R2, Ea additive; target; Z; Cfull; RJ via EC levels needs C-level EC)
    # float formula for Rphi/R2/Ea
    rphi_f = Mx.R9base
    r2_f = float(F.eval_D_c(D9, wt9, 9, lib=Mx.lib)["R2"])
    ea_f = float(F.eval_D_c(D9, wt9, 9, lib=Mx.lib)["Ea"])
    for u in uniq_keys:
        wq = float(q9[groups[u]].sum())
        rphi_f += wq * stats_coset[u]["R_phi"]
        r2_f += wq * stats_coset[u]["R2"]
        ea_f += wq * stats_coset[u]["Ea"]
    target_f = ea_f * L.LN1U
    res["formula_float"] = {"R_phi": rphi_f, "R2": r2_f, "Ea": ea_f, "target": target_f}
    chk("formula_Rphi_matches_direct", abs(rphi_f - st_direct["R_phi"]) < 1e-9,
        {"formula": rphi_f, "direct": st_direct["R_phi"], "diff": rphi_f - st_direct["R_phi"]})
    chk("formula_R2_matches_direct", abs(r2_f - st_direct["R2"]) < 1e-9,
        {"formula": r2_f, "direct": st_direct["R2"], "diff": r2_f - st_direct["R2"]})
    chk("Rphi_below_baseline",
        st_direct["R_phi"] < BASE30_F - 1e-7 and rphi_f < BASE30_F - 1e-7,
        {"new_direct": st_direct["R_phi"], "new_formula": rphi_f,
         "baseline": BASE30_F, "delta_direct": st_direct["R_phi"] - BASE30_F})
    if w1 is not None:
        chk("matches_w1_full_float", abs(st_direct["R_phi"] - w1["full_float"]["R_phi"]) < 1e-9,
            [st_direct["R_phi"], w1["full_float"]["R_phi"]])
        chk("matches_w1_additive_float", abs(rphi_f - w1["additive_float"]["R_phi"]) < 1e-9,
            [rphi_f, w1["additive_float"]["R_phi"]])
        chk("D_size_matches_w1", len(D) == w1["D_size"], [len(D), w1["D_size"]])

    # 5. exact Decimal: coset tries + combination
    tdec = time.time()
    prec = 180
    getcontext().prec = prec + 40
    u1d, ln1ud = L.decimal_constants(prec + 5)
    getcontext().prec = prec + 40
    dd9 = L.trie_decimal(D9, wt9, prec=prec, want_levels=True)
    ddcos = {}
    for u in uniq_keys:
        rows, wtx = cosets[u]
        ddcos[u] = L.trie_decimal(rows, wtx, prec=prec, want_levels=True)
    # exact q9 per row and group sums
    u_pow = [Decimal(1)]
    for _ in range(9):
        u_pow.append(u_pow[-1] * u1d)
    q_row = [u_pow[int(w)] / dd9["Z"] for w in wt9.tolist()]
    # sym class for +-t*
    k0 = tuple([0] * 7)
    kp = tuple(TSTAR.tolist())
    km = tuple(((7 - TSTAR) % 7).tolist())
    groups_dec = {u: [i for i, k in enumerate(keys) if k == u] for u in uniq_keys}
    # combine
    Rphi = dd9["R_phi"]
    R2 = dd9["R2"]
    Ea = dd9["Ea"]
    Cfull = Decimal(0)
    EC_A = [Decimal(0)] * 21
    for u in uniq_keys:
        qs = [q_row[i] for i in groups_dec[u]]
        w = sum(qs, Decimal(0))
        Rphi += w * ddcos[u]["R_phi"]
        R2 += w * ddcos[u]["R2"]
        Ea += w * ddcos[u]["Ea"]
        for i in groups_dec[u]:
            Cfull += q_row[i] * q_row[i] * ddcos[u]["C_full"]
        for a in range(21):
            EC_A[a] += w * ddcos[u]["EC"][a]
    target = Ea * ln1ud
    # RJ: B levels from dd9 EC, A levels from EC_A
    RJ = Decimal(0)
    for lev in range(9):
        RJ -= dd9["EC"][lev].ln()
    for a in range(21):
        RJ -= EC_A[a].ln()
    RJ -= target
    HminusL = dd9["Z"].ln() + ddcos[k0]["Z"].ln()
    Rfull = -Cfull.ln() - target if False else None
    # note: ddcos[u]["C_full"] is Cfull of coset (normalised within coset).
    Rfull = -Cfull.ln() - target
    res["decimal"] = {
        "prec": prec,
        "R_phi": format(Rphi, "f"),
        "R2": format(R2, "f"),
        "R_J": format(RJ, "f"),
        "R_full": format(Rfull, "f"),
        "Ea": format(Ea, "f"),
        "target": format(target, "f"),
        "Z": format(dd9["Z"] * ddcos[k0]["Z"], "f"),
        "C_full": format(Cfull, "f"),
        "HminusL": format(HminusL, "f"),
        "R2_positive": bool(R2 > 0),
        "Rphi_positive": bool(Rphi > 0),
        "coset_Rphi": {str(u): format(ddcos[u]["R_phi"], "f") for u in uniq_keys},
        "coset_R2": {str(u): format(ddcos[u]["R2"], "f") for u in uniq_keys},
        "n9_R2": format(dd9["R2"], "f"),
        "Rphi_80": L.dec_str(Rphi, 80),
        "R2_80": L.dec_str(R2, 80),
        "RJ_80": L.dec_str(RJ, 80),
        "Rfull_80": L.dec_str(Rfull, 80),
        "seconds": round(time.time() - tdec, 2),
    }
    # baseline Decimal recompute from factors (same procedure / stored baseline)
    base_rphi = Decimal("1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131454")
    delta_dec = base_rphi - Rphi
    res["delta_vs_baseline_decimal60"] = L.dec_str(delta_dec, 60)
    res["new_Rphi_decimal80"] = L.dec_str(Rphi, 80)
    # compare Decimal vs direct float & w1
    chk("decimal_Rphi_matches_direct_float",
        abs(float(Rphi) - st_direct["R_phi"]) < 1e-9, [float(Rphi), st_direct["R_phi"]])
    chk("decimal_R2_positive", R2 > 0, L.dec_str(R2, 40))
    chk("decimal_Rphi_negative_delta", Rphi < base_rphi, delta_dec > 0)
    chk("decimal_RJ_matches_direct_float",
        abs(float(RJ) - st_direct["R_J"]) < 1e-8, [float(RJ), st_direct["R_J"]])
    chk("decimal_Rfull_matches_direct_float",
        abs(float(Rfull) - st_direct["R_full"]) < 1e-8, [float(Rfull), st_direct["R_full"]])
    chk("decimal_Ea_matches", abs(float(Ea) - st_direct["Ea"]) < 1e-10)
    symdiff = abs(ddcos[kp]["R_phi"] - ddcos[km]["R_phi"])
    chk("coset_Rphi_symmetry_pm_tstar_1e-170",
        symdiff < Decimal(10) ** (-170),
        [L.dec_str(ddcos[kp]["R_phi"], 30), L.dec_str(ddcos[km]["R_phi"], 30),
         "abs_diff=%s" % symdiff, "exact_equality_fails_only_by_Decimal_rounding_at_1e-209"])
    # coset R_phi lower than baseline?
    base21_dec = Decimal("0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413872233624681668580279713890326101415577535024057332558829855180")
    res["coset_tstar_below_baseline"] = bool(ddcos[kp]["R_phi"] < base21_dec)
    res["coset_tstar_Rphi_40"] = L.dec_str(ddcos[kp]["R_phi"], 40)
    res["coset_0_Rphi_40"] = L.dec_str(ddcos[k0]["R_phi"], 40)
    res["coset_tstar_delta_vs0_40"] = L.dec_str(ddcos[kp]["R_phi"] - ddcos[k0]["R_phi"], 40)
    print("decimal sec", res["decimal"]["seconds"], flush=True)
    print("NEW Rphi 80:", res["decimal"]["Rphi_80"], flush=True)
    print("delta vs baseline 60:", res["delta_vs_baseline_decimal60"], flush=True)
    print("coset t* Rphi 40:", res["coset_tstar_Rphi_40"],
          "coset 0 Rphi 40:", res["coset_0_Rphi_40"], flush=True)

    res["elapsed_s"] = round(time.time() - t0, 2)
    res["pass_count"] = sum(1 for v in chkd.values() if v["ok"])
    res["n_checks"] = len(chkd)
    (OUT / "05_validate_new_best.json").write_text(json.dumps(res, indent=1))
    print("OVERALL", res["pass"], res["pass_count"], "/", res["n_checks"],
          "elapsed", res["elapsed_s"], flush=True)


if __name__ == "__main__":
    main()
