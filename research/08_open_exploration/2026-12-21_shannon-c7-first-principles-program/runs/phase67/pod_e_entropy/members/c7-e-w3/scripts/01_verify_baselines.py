#!/usr/bin/env python3
"""Phase 67 c7-e-w3, script 01: independent exact verification of the
n15 record (rank 5) and the n18 record = n15 (+) line (1,2,3) (rank 6).

Everything is recomputed from scratch with own_lib.py:
  rank / RREF / pivots, brute-force hitting over all nonzero codewords,
  projective-line value-class equivalence, codeword weight enumerator,
  D = K^perp cap {0,+-1}^n via MITM, syndrome DP and full 3^15 scan (n15),
  D product theorem D18 = D15 x D3, high precision Decimal-80 metrics,
  double precision cross-check, product additivity, phi(C) validation.
"""
import json
import math
import sys
import time
from decimal import Decimal, getcontext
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

# Values recorded in PHASE67_BRIEF.md (as strings, for transparency)
REC_N15 = {
    "R_phi": "0.7019461729036891", "R2": "0.429171462758733",
    "R_J": "0.31821269425234", "R_full": "-0.18767988723644",
    "HminusL": "1.47017317685226", "Ea": "5.026707944855289",
    "target": "2.960040338810423", "C_full": "0.062514268545096",
    "Z_brief_implied": "0.062514268545096",
}
REC_N18 = {
    "R_phi_w2": "0.8544368358573498", "R_phi_w5": "0.8544368358573444",
    "R_phi_exact_decimal": "0.8544368358573334774",
    "R2": "0.510422673847398", "R_J": "0.3994639053409772",
    "R_full": "-0.10642867614778817", "HminusL": "1.7642078122227125",
    "Ea": "5.790955907966493", "target": "3.4100773858161424",
    "Z": "5.83694656835274",
}


def dec_to_json(x, digits=60):
    return format(x, "." + str(digits) + "g") if isinstance(x, Decimal) else x


def metric_block(dec, flt, keys=None):
    keys = keys or ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
    out = {}
    for k in keys:
        out[k] = {
            "decimal": dec_to_json(dec[k], 60),
            "float": float(flt[k]),
            "decimal_minus_float": float(dec[k]) - float(flt[k]),
        }
    return out


def phi_validate(dec_n15, dec_n18):
    """Validate the two-valued extremiser phi(C) independently."""
    import scipy.optimize as so
    rng = np.random.default_rng(6715)
    # (a) random distributions on 7 symbols: H(r) >= phi(sum r^2)
    n_sample = 60000
    worst = 0.0
    bad = 0
    for alpha in (0.25, 0.5, 1.0, 2.0):
        R = rng.dirichlet(np.full(7, alpha), size=n_sample // 4)
        C = (R * R).sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            H = -np.sum(np.where(R > 0, R * np.log(np.where(R > 0, R, 1.0)), 0.0), axis=1)
        phi = L.phi_vec(C)
        slack = H - phi
        worst = min(worst, float(slack.min()))
        bad += int(np.sum(slack < -1e-11))
    # (b) distinct Decimal conditional collisions from both tries
    Cs = set()
    for res in (dec_n15, dec_n18):
        for lev in res["C_values_by_level"]:
            for c in lev:
                Cs.add(c)
    Cs = sorted(Cs)
    mid = [c for c in Cs if Decimal(1) / 7 < c < Decimal(1)]
    # spread selection
    picks = []
    if mid:
        idxs = np.linspace(0, len(mid) - 1, min(14, len(mid))).round().astype(int)
        picks = [mid[i] for i in sorted(set(idxs.tolist()))]
    # (c) SLSQP minimization at selected C values, multiple starts
    slsqp_res = []
    for C in picks:
        Cf = float(C)
        best = None
        starts = [np.full(7, 1.0 / 7.0)]
        # two-level feasible starts: all pairs k/m supports
        for m in range(2, 8):
            for k in range(1, m):
                l = m - k
                val = m * Cf - 1.0
                if val < 0:
                    continue
                dd = math.sqrt(max(val, 0.0) / (k * l))
                a = (1.0 - k * dd) / m
                b = a + dd
                if a >= 0 and b > 0:
                    x = np.zeros(7)
                    x[:k] = b
                    x[k:m] = a
                    starts.append(x)
        for _ in range(4):
            x = rng.dirichlet(np.full(7, 0.7))
            x = x * math.sqrt(Cf / float((x * x).sum()))
            # project onto sum=1 by scaling then normalising (approximate start)
            x = x / x.sum()
            starts.append(np.clip(x, 0.0100001, 1))
        for x0 in starts:
            def fun(x):
                xx = np.maximum(x, 0.0)
                return float(-np.sum(np.where(xx > 0, xx * np.log(np.where(xx > 0, xx, 1.0)), 0.0)))
            cons = [
                {"type": "eq", "fun": lambda x: float(x.sum() - 1.0)},
                {"type": "eq", "fun": lambda x: float((x * x).sum() - Cf)},
            ]
            try:
                res = so.minimize(fun, x0, method="SLSQP", bounds=[(0.0, 1.0)] * 7,
                                  constraints=cons, options={"ftol": 1e-14, "maxiter": 400})
            except Exception:
                continue
            if res.success:
                h = fun(res.x)
                val = float((res.x * res.x).sum())
                if abs(val - Cf) < 1e-9 and abs(res.x.sum() - 1) < 1e-8:
                    if best is None or h < best:
                        best = h
        if best is not None:
            ph = float(L.phi_dec(C))
            slsqp_res.append({"C": float(C), "phi_decimal": ph, "slsqp_min_H": best,
                              "slsqp_minus_phi": best - ph})
    # (d) inequalities on decimal phi
    ineq_bad = 0
    max_phi_diff = 0.0
    for C in Cs:
        pdec = L.phi_dec(C)
        pfl = L.phi_scalar_float(float(C))
        max_phi_diff = max(max_phi_diff, abs(float(pdec) - pfl))
        # phi >= -ln C  and  phi <= ln 7
        if float(pdec) < float(-C.ln()) - 1e-12 or float(pdec) > math.log(7) + 1e-12:
            ineq_bad += 1
    return {
        "random_distributions_tested": n_sample,
        "min_slack_H_minus_phi": worst,
        "random_violations_beyond_1e-11": bad,
        "n_distinct_decimal_C_values": len(Cs),
        "phi_decimal_vs_float_max_abs_diff": max_phi_diff,
        "phi_inequality_violations": ineq_bad,
        "slsqp_checks": slsqp_res,
        "slsqp_max_minus_phi": max((x["slsqp_minus_phi"] for x in slsqp_res), default=None),
        "slsqp_min_minus_phi": min((x["slsqp_minus_phi"] for x in slsqp_res), default=None),
    }


def main():
    t_start = time.time()
    out = {"member": "c7-e-w3", "phase": 67, "script": "01_verify_baselines.py",
           "n15": {}, "n18": {}, "line3": {}}
    assertions = {}

    # ---- u and constants ---------------------------------------------------
    u70 = L.dec_u(prec=80).quantize(Decimal("1e-75"))
    res_u = u70 ** 3 - 2 * u70 ** 2 - u70 + 1
    # independent trig via float
    u_check = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    out["constants"] = {
        "u_80digits": format(L.dec_u(prec=80), ".70g"),
        "u_float": L.U1,
        "cos_formula": u_check,
        "cubic_residual": format(res_u, ".5e"),
        "ln1u_80": format(-L.dec_u(prec=80).ln(), ".60g"),
    }
    assertions["u_is_cos_root_to_1e-70"] = bool(abs(res_u) < Decimal("1e-70"))

    # ---- K15 ---------------------------------------------------------------
    R15, piv15 = L.rref_gf7(K15)
    isr15, piv15b = L.is_rref(K15)
    out["n15"]["input_is_rref"] = bool(isr15)
    out["n15"]["rank"] = len(piv15)
    out["n15"]["pivots"] = piv15
    out["n15"]["rref_rows"] = R15.tolist()
    out["n15"]["rref_equals_input"] = bool(np.array_equal(R15, K15 % 7))
    assertions["n15_rank5_pivots_01245"] = bool(len(piv15) == 5 and piv15 == [0, 1, 2, 4, 5])
    assertions["n15_input_is_rref"] = bool(isr15)

    t = time.time()
    hb15 = L.hitting_brute(K15)
    hp15 = L.hitting_projective(K15)
    out["n15"]["hitting_brute"] = hb15
    out["n15"]["hitting_projective"] = hp15
    out["n15"]["hitting_wall"] = round(time.time() - t, 3)
    assertions["n15_hitting_bad0_of_16806"] = bool(
        hb15["bad"] == 0 and hb15["n_nonzero_codewords"] == 16806)
    assertions["n15_projective_equiv"] = bool(
        hp15["lines_missing_a_class"] == 0 and hp15["formula_matches_brute_per_line"]
        and hp15["equivalence_hitting_iff_all_lines_cover_3_classes"])
    assertions["n15_min_codeword_weight_ge3"] = bool(hb15["codeword_weight_min"] >= 3)
    assertions["n15_projective_mean_hits_4802_per_col"] = bool(
        abs(hb15["hit_exact_sum"] - 15 * 4802) == 0)

    # D methods n15
    t = time.time()
    D15, wt15 = L.mitm_D(K15, return_weights=True)
    t_mitm15 = time.time() - t
    t = time.time()
    hist15 = L.dp_D_hist(K15)
    t_dp15 = time.time() - t
    out["n15"]["D_mitm"] = {
        "size": int(len(D15)), "weight_hist": L.weight_hist(wt15, 15),
        "all_rows_in_kernel": bool(not np.any((D15.astype(np.int64) @ K15.T) % 7)),
        "negation_closed": bool(L.set_equal_rows(D15, -D15)),
        "wall": round(t_mitm15, 4),
    }
    out["n15"]["D_dp"] = {
        "size": int(hist15.sum()), "weight_hist": [int(x) for x in hist15],
        "hist_matches_mitm": bool(np.array_equal(hist15, np.bincount(wt15, minlength=16))),
        "wall": round(t_dp15, 4),
    }
    assertions["n15_D539_mitm_dp"] = bool(
        len(D15) == 539 and int(hist15.sum()) == 539
        and np.array_equal(hist15, np.bincount(wt15, minlength=16)))
    assertions["n15_D_negation_closed"] = bool(L.set_equal_rows(D15, -D15))

    # full 3^15 scan (independent of MITM/DP)
    t = time.time()
    D15full = L.full_scan_D(K15, chunk=500000)
    out["n15"]["D_full_3pow15_scan"] = {
        "size": int(len(D15full)), "set_equal_to_mitm": bool(
            np.array_equal(L.row_keys_int(D15full), L.row_keys_int(D15))),
        "wall": round(time.time() - t, 3),
    }
    assertions["n15_D_fullscan_equals_mitm"] = bool(
        len(D15full) == 539 and np.array_equal(L.row_keys_int(D15full),
                                               L.row_keys_int(D15)))

    # ---- K18 ---------------------------------------------------------------
    R18, piv18 = L.rref_gf7(K18)
    isr18, _ = L.is_rref(K18)
    out["n18"]["input_is_rref"] = bool(isr18)
    out["n18"]["rank"] = len(piv18)
    out["n18"]["pivots"] = piv18
    out["n18"]["rref_rows"] = R18.tolist()
    out["n18"]["rows_are_n15_padded_plus_line"] = bool(
        np.array_equal(K18[:5, :15], K15) and np.array_equal(K18[5], [0] * 15 + [1, 2, 3]))
    assertions["n18_rank6_pivots_01245_15"] = bool(len(piv18) == 6 and piv18 == [0, 1, 2, 4, 5, 15])
    assertions["n18_input_is_rref"] = bool(isr18)

    t = time.time()
    hb18 = L.hitting_brute(K18)
    hp18 = L.hitting_projective(K18)
    out["n18"]["hitting_brute"] = hb18
    out["n18"]["hitting_projective"] = hp18
    out["n18"]["hitting_wall"] = round(time.time() - t, 3)
    assertions["n18_hitting_bad0_of_117648"] = bool(
        hb18["bad"] == 0 and hb18["n_nonzero_codewords"] == 117648)
    assertions["n18_projective_equiv"] = bool(
        hp18["lines_missing_a_class"] == 0 and hp18["formula_matches_brute_per_line"]
        and hp18["equivalence_hitting_iff_all_lines_cover_3_classes"])
    assertions["n18_min_codeword_weight_ge3"] = bool(hb18["codeword_weight_min"] >= 3)
    assertions["n18_hitting_from_product_theorem_predicted"] = bool(
        hb18["bad"] == 0 and len(hb18["codeword_weight_hist"]) > 0)

    t = time.time()
    D18, wt18 = L.mitm_D(K18, return_weights=True)
    t_mitm18 = time.time() - t
    t = time.time()
    hist18 = L.dp_D_hist(K18)
    t_dp18 = time.time() - t
    out["n18"]["D_mitm"] = {
        "size": int(len(D18)), "weight_hist": L.weight_hist(wt18, 18),
        "all_rows_in_kernel": bool(not np.any((D18.astype(np.int64) @ K18.T) % 7)),
        "negation_closed": bool(L.set_equal_rows(D18, -D18)),
        "wall": round(t_mitm18, 4),
    }
    out["n18"]["D_dp"] = {
        "size": int(hist18.sum()), "weight_hist": [int(x) for x in hist18],
        "hist_matches_mitm": bool(np.array_equal(hist18, np.bincount(wt18, minlength=19))),
        "wall": round(t_dp18, 4),
    }
    assertions["n18_D1617_mitm_dp"] = bool(
        len(D18) == 1617 and int(hist18.sum()) == 1617
        and np.array_equal(hist18, np.bincount(wt18, minlength=19)))

    # product theorem D18 = D15 x D3, hitting additivity, weight convolution
    D3, wt3 = L.mitm_D(LINE, return_weights=True)
    cart = L.cartesian_D(D15, D3)
    conv = np.convolve(np.bincount(wt15, minlength=16),
                       np.bincount(wt3, minlength=4))
    out["n18"]["D_product"] = {
        "D3_rows": D3.tolist(), "D3_weight_hist": L.weight_hist(wt3, 3),
        "cartesian_size": int(len(cart)),
        "set_equal_D18_to_D15_x_D3": bool(
            np.array_equal(L.row_keys_int(cart), L.row_keys_int(D18))),
        "weight_hist_convolution_equal": bool(
            np.array_equal(conv, np.bincount(wt18, minlength=19))),
        "predicted_size_539_times_3": 539 * 3,
    }
    assertions["n18_D_product_exact_1617"] = bool(
        len(D18) == 1617 and len(D3) == 3
        and np.array_equal(L.row_keys_int(cart), L.row_keys_int(D18))
        and np.array_equal(conv, np.bincount(wt18, minlength=19)))
    assertions["n18_D_negation_closed"] = bool(L.set_equal_rows(D18, -D18))

    # ---- Does D span the dual? (injectivity of K -> D, theory) -------------
    for label, K, D in (("n15", K15, D15), ("n18", K18, D18)):
        r = K.shape[0]
        n = K.shape[1]
        dual_dim = n - r
        spanD = L.rank_gf7(D.astype(np.int64), n)
        # dual basis explicit
        Bdual, Rr, pv, free = L.nullspace_gf7(K, n)
        # verify Bdual rows vanish against K
        dual_ok = bool(not np.any((Bdual @ K.T) % 7))
        out[label]["dual"] = {
            "dim": dual_dim, "explicit_basis_rows": Bdual.tolist(),
            "basis_annihilates_K": dual_ok,
            "rank_span_over_F7_of_D_rows": spanD,
            "spanD_equals_dual": bool(spanD == dual_dim),
            "D_determines_K": bool(spanD == dual_dim),
        }
        assertions[f"{label}_dual_basis_valid"] = bool(dual_ok and Bdual.shape[0] == dual_dim)
    assertions["n15_D_does_not_span_dual"] = bool(
        not out["n15"]["dual"]["spanD_equals_dual"])
    assertions["n18_D_does_not_span_dual"] = bool(
        not out["n18"]["dual"]["spanD_equals_dual"])

    # ---- metrics: Decimal-80 + float --------------------------------------
    dec15 = L.trie_decimal(D15, prec=80)
    flt15 = L.trie_float(D15, want_levels=True)
    dec18 = L.trie_decimal(D18, prec=80)
    flt18 = L.trie_float(D18, want_levels=True)
    dec3 = L.trie_decimal(D3, prec=80)
    flt3 = L.trie_float(D3)
    out["n15"]["metrics"] = metric_block(dec15, flt15)
    out["n15"]["EC_levels"] = [format(x, ".20g") for x in dec15["EC"]]
    out["n15"]["EC_exactly_one_levels"] = [i for i, x in enumerate(dec15["EC"])
                                           if x == Decimal(1)]
    out["n15"]["nodes_per_level"] = flt15["nodes"]
    out["n18"]["metrics"] = metric_block(dec18, flt18)
    out["n18"]["EC_levels"] = [format(x, ".20g") for x in dec18["EC"]]
    out["n18"]["EC_exactly_one_levels"] = [i for i, x in enumerate(dec18["EC"])
                                           if x == Decimal(1)]
    out["n18"]["nodes_per_level"] = flt18["nodes"]
    out["line3"]["metrics"] = metric_block(dec3, flt3)

    # brief comparison
    cmp15 = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full"]:
        rec = REC_N15.get(k)
        if rec is not None:
            cmp15[k] = {"recorded": rec, "exact_decimal": dec_to_json(dec15[k], 60),
                        "exact_minus_recorded": float(dec15[k] - Decimal(rec))}
    cmp18 = {}
    for key, rec in REC_N18.items():
        if key.startswith("R_phi"):
            cmp18[key] = {"recorded": rec, "exact_decimal": dec_to_json(dec18["R_phi"], 60),
                          "exact_minus_recorded": float(dec18["R_phi"] - Decimal(rec))}
        elif key == "Z":
            cmp18[key] = {"recorded": rec, "exact_decimal": dec_to_json(dec18["Z"], 60),
                          "exact_minus_recorded": float(dec18["Z"] - Decimal(rec))}
        else:
            cmp18[key] = {"recorded": rec, "exact_decimal": dec_to_json(dec18[key], 60),
                          "exact_minus_recorded": float(dec18[key] - Decimal(rec))}
    out["recorded_comparison"] = {"n15": cmp15, "n18": cmp18}

    # product additivity in Decimal
    add = {}
    for k in ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]:
        if k in ("Z",):
            diff = dec18[k] - dec15[k] * dec3[k]
        elif k in ("C_full",):
            diff = dec18[k] - dec15[k] * dec3[k]
        else:
            diff = dec18[k] - (dec15[k] + dec3[k])
        add[k] = format(diff, ".8e")
    out["n18_additivity_decimal"] = add
    assertions["n18_additivity_Z_Cfull_products"] = bool(
        abs(dec18["Z"] - dec15["Z"] * dec3["Z"]) < Decimal("1e-70")
        and abs(dec18["C_full"] - dec15["C_full"] * dec3["C_full"]) < Decimal("1e-70"))
    assertions["n18_additivity_metrics_sums_to_1e-70"] = bool(all(
        abs(dec18[k] - (dec15[k] + dec3[k])) < Decimal("1e-70")
        for k in ["Ea", "target", "R2", "R_phi", "R_J", "R_full", "HminusL"]))

    # inequalities and identities
    ineq = {}
    for label, d in (("n15", dec15), ("n18", dec18), ("line3", dec3)):
        r2, rphi, rj, rfull, hl = d["R2"], d["R_phi"], d["R_J"], d["R_full"], d["HminusL"]
        target, Z, Cf = d["target"], d["Z"], d["C_full"]
        # analytic inequality R2 >= RJ is an equality at deterministic levels
        # (line3 EC=1); allow the Decimal-80 rounding floor.
        ge = lambda a, b: bool(a >= b - Decimal("1e-70"))
        ineq[label] = {
            "R2_ge_RJ": ge(r2, rj), "RJ_ge_Rfull": ge(rj, rfull),
            "R2_gt_RJ": bool(r2 > rj), "RJ_gt_Rfull": bool(rj > rfull),
            "Rphi_ge_R2": ge(rphi, r2), "Rphi_gt_R2": bool(rphi > r2),
            "HminusL_ge_Rphi": ge(hl, rphi), "HminusL_gt_Rphi": bool(rphi < hl),
            "Rphi_le_n_ln7_minus_target": bool(rphi <= Decimal(d["n"]) * Decimal(7).ln() - target + Decimal("1e-60")),
            "Rphi_ge_minus_target": bool(rphi >= -target), "R2_ge_minus_target": bool(r2 >= -target),
            "HminusL_equals_ln_Z_residual": format(hl - Z.ln(), ".4e"),
            "HminusL_equals_ln_Z_abs_lt_1e-70": bool(abs(hl - Z.ln()) < Decimal("1e-70")),
            "Z_le_sizeD": bool(Z <= Decimal(d["D_size"])),
            "Rphi_positive": bool(rphi > 0), "R2_positive": bool(r2 > 0),
            "RJ_positive": bool(rj > 0),
        }
    out["inequalities"] = ineq
    assertions["identity_HminusL_equals_lnZ_n15_n18"] = bool(
        ineq["n15"]["HminusL_equals_ln_Z_abs_lt_1e-70"]
        and ineq["n18"]["HminusL_equals_ln_Z_abs_lt_1e-70"])
    assertions["hierarchy_Rfull_le_RJ_le_R2_le_Rphi_le_HminusL"] = bool(all(
        ineq[l]["R2_ge_RJ"] and ineq[l]["RJ_ge_Rfull"] and ineq[l]["Rphi_ge_R2"]
        and ineq[l]["HminusL_ge_Rphi"] for l in ("n15", "n18", "line3")))

    # phi validation
    out["phi_validation"] = phi_validate(dec15, dec18)
    assertions["phi_random_distributions_no_violation"] = bool(
        out["phi_validation"]["random_violations_beyond_1e-11"] == 0)
    assertions["phi_slsqp_agrees_within_1e-6"] = bool(
        out["phi_validation"]["slsqp_max_minus_phi"] is not None
        and abs(out["phi_validation"]["slsqp_max_minus_phi"]) < 1e-6)
    assertions["phi_inequalities_hold"] = bool(
        out["phi_validation"]["phi_inequality_violations"] == 0)

    # n15 exact record vs old n15 and n9 claims (record comparison)
    out["record_context"] = {
        "n15_exact_Rphi": dec_to_json(dec15["R_phi"], 60),
        "n15_exact_R2": dec_to_json(dec15["R2"], 60),
        "n18_exact_Rphi": dec_to_json(dec18["R_phi"], 60),
        "n18_exact_R2": dec_to_json(dec18["R2"], 60),
        "n9_record_Rphi_for_comparison": "0.429682791149",
        "n15_above_n9": bool(float(dec15["R_phi"]) > 0.429682791149),
        "n18_above_n9": bool(float(dec18["R_phi"]) > 0.429682791149),
        "positivity_note": "all these R_phi, R2, R_J are > 0; R_full is negative for both records; "
                           "no R_phi<=0 or negative R2 at these records; no global/all-n claim",
    }
    assertions["n18_Rphi_exceeds_n15_Rphi"] = bool(dec18["R_phi"] > dec15["R_phi"])

    # ---- timings / assertions ---------------------------------------------
    out["assertions"] = assertions
    out["all_assertions_true"] = bool(all(assertions.values()))
    out["n_assertions"] = len(assertions)
    out["wall_seconds"] = round(time.time() - t_start, 2)
    out["log"] = LOGLINES

    # print concise summary
    log("== n15 ==")
    log("rank", out["n15"]["rank"], "pivots", out["n15"]["pivots"],
        "is_rref", out["n15"]["input_is_rref"])
    log("hitting bad", hb15["bad"], "/", hb15["n_nonzero_codewords"],
        "hit min/max/mean", hb15["hit_min"], hb15["hit_max"], round(hb15["hit_mean"], 6),
        "dmin", hb15["codeword_weight_min"])
    log("D size", len(D15), "mitm=dp=fullscan", out["n15"]["D_full_3pow15_scan"]["set_equal_to_mitm"],
        "hist", out["n15"]["D_mitm"]["weight_hist"])
    log("R_phi", dec_to_json(dec15["R_phi"], 40))
    log("R2   ", dec_to_json(dec15["R2"], 40))
    log("R_J  ", dec_to_json(dec15["R_J"], 40))
    log("Rfull", dec_to_json(dec15["R_full"], 40))
    log("H-L  ", dec_to_json(dec15["HminusL"], 40),
        "lnZ residual", ineq["n15"]["HminusL_equals_ln_Z_residual"])
    log("== n18 ==")
    log("rank", out["n18"]["rank"], "pivots", out["n18"]["pivots"],
        "is_rref", out["n18"]["input_is_rref"])
    log("hitting bad", hb18["bad"], "/", hb18["n_nonzero_codewords"],
        "hit min/max/mean", hb18["hit_min"], hb18["hit_max"], round(hb18["hit_mean"], 6),
        "dmin", hb18["codeword_weight_min"])
    log("D size", len(D18), "D15xD3", out["n18"]["D_product"]["set_equal_D18_to_D15_x_D3"],
        "hist", out["n18"]["D_mitm"]["weight_hist"])
    log("R_phi", dec_to_json(dec18["R_phi"], 40))
    log("R2   ", dec_to_json(dec18["R2"], 40))
    log("R_J  ", dec_to_json(dec18["R_J"], 40))
    log("Rfull", dec_to_json(dec18["R_full"], 40))
    log("H-L  ", dec_to_json(dec18["HminusL"], 40),
        "lnZ residual", ineq["n18"]["HminusL_equals_ln_Z_residual"])
    log("additivity Rphi residual", add["R_phi"], "R2", add["R2"])
    log("D spans dual? n15", out["n15"]["dual"]["spanD_equals_dual"],
        "rank", out["n15"]["dual"]["rank_span_over_F7_of_D_rows"], "/",
        out["n15"]["dual"]["dim"], "| n18",
        out["n18"]["dual"]["spanD_equals_dual"],
        "rank", out["n18"]["dual"]["rank_span_over_F7_of_D_rows"], "/",
        out["n18"]["dual"]["dim"])
    log("phi checks: random violations", out["phi_validation"]["random_violations_beyond_1e-11"],
        "slsqp min/max minus phi", out["phi_validation"]["slsqp_min_minus_phi"],
        out["phi_validation"]["slsqp_max_minus_phi"])
    log("assertions", sum(assertions.values()), "/", len(assertions),
        "all_true", out["all_assertions_true"], "wall", out["wall_seconds"], "s")

    with open(OUT / "01_baselines.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "01_baselines.log", "w") as f:
        f.write("\n".join(LOGLINES) + "\n")
    if not out["all_assertions_true"]:
        failed = [k for k, v in assertions.items() if not v]
        raise SystemExit("FAILED assertions: %s" % failed)


if __name__ == "__main__":
    main()
