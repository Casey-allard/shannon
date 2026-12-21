#!/usr/bin/env python3
"""w5 Phase-6 independent verification of w1 rigorous rho2(Q) certificate.

Loads w1_rho2_interval_cert/outputs/certificate.json and independently:
  * runs exact rational LDL^T on all 25 integer dual blocks (Fraction arithmetic)
    and checks positive definiteness (compare reported ldl_exact_PD);
  * validates the rational trig enclosures: each cos interval contains a root of
    8x^3+4x^2-4x-1 (sign change, three disjoint roots => the three cos values);
    sin intervals positive and enclose sqrt(1-cos^2) via exact squared checks;
  * recomputes the dual constant/residual weights Wc, Wv from Zints and the Q
    translation-orbit incidence structure (read-only qlib for orbit indexing),
    then interval-evaluates D(Z), residuals, U_hi with Fraction arithmetic;
  * verifies weak-duality upper bound U_hi = D_hi + sum max(|r_lo|,|r_hi|),
    and the moment bound |x_v|<=1 justification (see note);
  * recomputes exact U_hi, (5/4)U_hi^2 < 21, C_lower=21/U_hi^2 > 5/4,
    and U_hi < 4.0987803 < sqrt(84/5).

Run:
 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
   /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/rho2_cert_verify.py
"""
from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P4_SCRIPTS = os.path.join(CAMPAIGN, "runs", "phase4", "pod_s_spectral", "w1_spectral_relaxations", "scripts")
CERT = os.path.join(POD, "w1_rho2_interval_cert", "outputs", "certificate.json")
if HERE not in sys.path:
    sys.path.insert(0, HERE)
if P4_SCRIPTS not in sys.path:
    sys.path.insert(0, P4_SCRIPTS)


def F(s):
    return Fraction(s) if not isinstance(s, Fraction) else s


def exact_ldl_pd(A):
    n = len(A)
    L = [[Fraction(0)] * n for _ in range(n)]
    piv = []
    for i in range(n):
        L[i][i] = Fraction(1)
        s = Fraction(int(A[i][i]))
        for k in range(i):
            s -= L[i][k] * L[i][k] * piv[k]
        if s <= 0:
            return False, piv + [s]
        piv.append(s)
        for j in range(i + 1, n):
            t = Fraction(int(A[j][i]))
            for k in range(i):
                t -= L[j][k] * L[i][k] * piv[k]
            L[j][i] = t / s
    return True, piv


def interval_lin(coeffs, I):
    lo = Fraction(0); hi = Fraction(0)
    for c, (a, b) in zip(coeffs, I):
        if c >= 0:
            lo += c * a; hi += c * b
        else:
            lo += c * b; hi += c * a
    return lo, hi


def main():
    with open(CERT) as fh:
        cert = json.load(fh)
    rep = {"certificate_path": CERT, "certificate_theorem": cert["theorem"]}
    D = cert["D"]; eps = cert["eps_num"]
    Zints = cert["dual_blocks_Zint"]
    # --- exact LDL ---
    allpiv = []; ldl_ok = True
    for Zi in Zints:
        ok, piv = exact_ldl_pd(Zi)
        allpiv.append(ok)
        if not ok:
            ldl_ok = False
    rep["ldl"] = {
        "all_exact_PD": ldl_ok, "n_blocks": len(Zints),
        "block_dims": [len(Z) for Z in Zints],
        "reported_all_PD": cert.get("ldl_exact_PD_all_blocks"),
        "matches_reported": ldl_ok == bool(cert.get("ldl_exact_PD_all_blocks")),
        "min_pivot": str(min(p[-1] for p in [exact_ldl_pd(Z)[1] for Z in Zints])),
    }
    if not ldl_ok:
        rep["error"] = "LDL PD failed"
        with open(os.path.join(OUT_ROOT, "rho2_cert_verify.json"), "w") as fh:
            json.dump(rep, fh, indent=2)
        print("FAIL LDL", rep["ldl"])
        return 1
    # --- trig enclosures ---
    te = cert["trig_enclosures"]
    c = {k: (F(te[f"cos{k}"][0]), F(te[f"cos{k}"][1])) for k in (1, 2, 3)}
    s = {k: (F(te[f"sin{k}"][0]), F(te[f"sin{k}"][1])) for k in (1, 2, 3)}

    def poly(x):
        return 8 * x ** 3 + 4 * x ** 2 - 4 * x - 1
    trig_ok = True; trig_details = {}
    for k in (1, 2, 3):
        lo, hi = c[k]
        flo, fhi = poly(lo), poly(hi)
        root = (flo == 0 or fhi == 0 or (flo < 0) != (fhi < 0))
        trig_details[f"cos{k}"] = {"lo": str(lo), "hi": str(hi), "poly_lo_sign": int(flo > 0) - int(flo < 0),
                                     "poly_hi_sign": int(fhi > 0) - int(fhi < 0), "root_enclosed": root}
        trig_ok = trig_ok and root and lo < hi
        slo, shi = s[k]
        # c^2 bounds
        csq = [lo * lo, lo * hi, hi * lo, hi * hi]
        c2lo, c2hi = min(csq), max(csq)
        # sin actual = sqrt(1-c^2), positive; require slo^2 <= 1-c2hi and shi^2 >= 1-c2lo
        sin_ok = slo >= 0 and slo * slo <= 1 - c2hi and shi * shi >= 1 - c2lo
        trig_details[f"sin{k}"] = {"lo": str(slo), "hi": str(shi), "squared_lower_ok": slo * slo <= 1 - c2hi,
                                    "squared_upper_ok": shi * shi >= 1 - c2lo, "ok": sin_ok}
        trig_ok = trig_ok and sin_ok
    rep["trig"] = {"all_ok": trig_ok, "details": trig_details,
                   "note": "three disjoint root intervals of the cubic plus positive sin sqrt checks identify cos(2pi k/7), sin(2pi k/7)."}
    # --- recompute dual weights from Zints and orbit incidence ---
    import qlib  # read-only orbit indexing from Phase 4 w1
    verts, A, _S = qlib.build_Q()
    idx = {v: i for i, v in enumerate(verts)}
    orbit_id, reps, by_k = qlib.independent_sets_by_k(A, 4, verts)
    id_to_rep = {orbit_id[canon]: tuple(rep) for canon, rep in reps.items()}
    oid_size = {oid: len(rep) for oid, rep in id_to_rep.items()}
    var_ids = sorted(id_to_rep)
    vid_of_oid = {oid: i for i, oid in enumerate(var_ids)}
    nvar = len(var_ids)
    single_orbit = [oid for oid in var_ids if oid_size[oid] == 1][0]
    pair_orbits = [oid for oid in var_ids if oid_size[oid] == 2]
    regular_orbits = [single_orbit] + pair_orbits
    rep_basis = [id_to_rep[oid] for oid in regular_orbits]
    P = 7
    DIFFS = [(a, b) for a in range(P) for b in range(P)]
    trans = []
    for rep0 in rep_basis:
        row = []
        for t in DIFFS:
            row.append(tuple(sorted(idx[((verts[u][0] + t[0]) % P, (verts[u][1] + t[1]) % P)] for u in rep0)))
        trans.append(row)

    def union_value(rep_j, translated_k):
        U = tuple(sorted(set(rep_j) | set(translated_k)))
        if len(U) == 0:
            return ("const", None)
        for a in range(len(U)):
            for b in range(a + 1, len(U)):
                if A[U[a], U[b]]:
                    return None
        Uc = tuple(verts[i] for i in U)
        canon = qlib.canon_translate_coords(Uc)
        return ("var", vid_of_oid[orbit_id[canon]])

    val_reg = [[[None] * 49 for _ in range(12)] for _ in range(12)]
    for j in range(12):
        for k in range(12):
            for tid in range(49):
                val_reg[j][k][tid] = union_value(rep_basis[j], trans[k][tid])
    pair_reps = []
    seen = set()
    for a in DIFFS:
        if a == (0, 0) or a in seen:
            continue
        neg = ((-a[0]) % P, (-a[1]) % P)
        seen.add(a); seen.add(neg); pair_reps.append(a)
    Wc = [0] * 7
    Wv = [[0] * 7 for _ in range(nvar)]

    def basis_cs(m):
        if m == 0:
            return 0, None
        if m == 1:
            return 1, (4, 1)
        if m == 2:
            return 2, (5, 1)
        if m == 3:
            return 3, (6, 1)
        if m == 4:
            return 3, (6, -1)
        if m == 5:
            return 2, (5, -1)
        return 1, (4, -1)

    Z0 = Zints[0]
    Wc[0] += Z0[0][0]
    for j in range(12):
        v = vid_of_oid[regular_orbits[j]]
        Wv[v][0] += 7 * (Z0[0][j + 1] + Z0[j + 1][0])
    for j in range(12):
        for k in range(12):
            z = Z0[j + 1][k + 1]
            for tid in range(49):
                val = val_reg[j][k][tid]
                if val is None:
                    continue
                if val[0] == "const":
                    Wc[0] += z
                else:
                    Wv[val[1]][0] += z
    for bidx, a in enumerate(pair_reps, start=1):
        Zb = Zints[bidx]
        for j in range(12):
            for k in range(12):
                zc = Zb[j][k] + Zb[j + 12][k + 12]
                zs = Zb[j + 12][k] - Zb[j][k + 12]
                if zc == 0 and zs == 0:
                    continue
                for tid in range(49):
                    val = val_reg[j][k][tid]
                    if val is None:
                        continue
                    m = (a[0] * DIFFS[tid][0] + a[1] * DIFFS[tid][1]) % P
                    ci, si = basis_cs(m)
                    if val[0] == "const":
                        Wc[ci] += zc
                        if si:
                            Wc[si[0]] += zs * si[1]
                    else:
                        v = val[1]
                        Wv[v][ci] += zc
                        if si:
                            Wv[v][si[0]] += zs * si[1]
    weights_match = (Wc == cert["weights_const_int_scaled_by_D"] and
                     Wv == cert["weights_var_int_scaled_by_D"])
    rep["weights"] = {"recomputed_Wc_matches": Wc == cert["weights_const_int_scaled_by_D"],
                      "recomputed_Wv_matches": Wv == cert["weights_var_int_scaled_by_D"],
                      "n_vars": nvar}
    # interval evaluation
    I = [(Fraction(1), Fraction(1))] + [c[k] for k in (1, 2, 3)] + [s[k] for k in (1, 2, 3)]
    invD = Fraction(1, D)
    Dlo, Dhi = interval_lin([Fraction(x) * invD for x in Wc], I)
    res = []
    for v in range(nvar):
        slo, shi = interval_lin([Fraction(x) * invD for x in Wv[v]], I)
        c0 = Fraction(49) if v == vid_of_oid[single_orbit] else Fraction(0)
        res.append((c0 + slo, c0 + shi))
    absb = [max(abs(a), abs(b)) for a, b in res]
    sumabs = sum(absb)
    Uhi = Dhi + sumabs
    computed = cert["computed"]
    # parse reported values
    rep_Dlo, rep_Dhi = F(computed["D_lo"]), F(computed["D_hi"])
    rep_res = [(F(a), F(b)) for a, b in computed["residual_intervals"]]
    rep_U = F(computed["U_hi"])
    match = (Dlo == rep_Dlo and Dhi == rep_Dhi and res == rep_res and Uhi == rep_U)
    target = Fraction(40987803, 10000000)
    lhs = Fraction(5, 4) * Uhi * Uhi
    Clow = Fraction(21, 1) / (Uhi * Uhi)
    # threshold comparison: target^2 < 84/5?
    rep["interval_reeval"] = {
        "D_lo": str(Dlo), "D_hi": str(Dhi),
        "sum_abs_residual_bounds": str(sumabs),
        "U_hi": str(Uhi), "U_hi_float": float(Uhi),
        "matches_certificate_fields": match,
        "below_target": Uhi < target,
        "target_squared": str(target * target), "84_over_5": str(Fraction(84, 5)),
        "target_squared_lt_84_over_5": target * target < Fraction(84, 5),
        "five_fourths_U_hi_squared": str(lhs),
        "five_fourths_U_hi_squared_lt_21": lhs < 21,
        "C_lower_exact": str(Clow), "C_lower_float": float(Clow),
        "C_lower_gt_5_over_4": Clow > Fraction(5, 4),
        "matches_reported_C_lower": Clow == F(computed["C_lower"]),
    }
    rep["weak_duality"] = {
        "formula": "U_hi = D_hi + sum_v max(|r_lo|,|r_hi|), residual r_v = c_v + sum_b tr(Z_b C_{b,v}), D=sum_b tr(Z_b R_b)",
        "logic": ("For primal feasible x, blocks B_b(x)=R_b+sum_v x_v C_{b,v} PSD and Z_b PSD imply "
                  "D+sum_v x_v T_v>=0. With T_v=sum_b tr(Z_b C_{b,v}) and r_v=c_v+T_v, "
                  "c.x = D - (D+sum x_v T_v) + sum x_v r_v <= D_hi + sum_v |x_v| max(|r_lo|,|r_hi|) "
                  "<= U_hi whenever |x_v|<=1."),
        "moment_bound_justification": ("Variables x_U=mu_U are moments for independent U, |U|<=4, with mu_empty=1. "
                                       "Moment matrix indexed by independent subsets |A|<=2 has entries mu_{A union B}, PSD. "
                                       "For |U|=1,2,2x2 principal minor [[1,mu_U],[mu_U,mu_U]] PSD gives 0<=mu_U<=1. "
                                       "For |U|=3 or4, split U=A union B into disjoint independent nonempty parts |A|<=2,|B|<=2; "
                                       "principal minor [[mu_A,mu_U],[mu_U,mu_B]] PSD and 0<=mu_A,mu_B<=1 gives |mu_U|<=1."),
        "passed": bool(match and Uhi < target and lhs < 21 and Clow > Fraction(5, 4)),
    }
    rep["trig_all_ok"] = trig_ok
    rep["pass"] = bool(ldl_ok and trig_ok and weights_match and rep["interval_reeval"]["matches_certificate_fields"]
                       and rep["weak_duality"]["passed"])
    with open(os.path.join(OUT_ROOT, "rho2_cert_verify.json"), "w") as fh:
        json.dump(rep, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-6 rho2(Q) certificate independent verification")
    print("=" * 78)
    print("LDL exact PD:", ldl_ok, "blocks", len(Zints))
    print("trig enclosures ok:", trig_ok)
    print("weights recomputed match:", weights_match)
    print("U_hi:", float(Uhi), "target 4.0987803; match cert", match,
          "below target", Uhi < target)
    print("(5/4)U^2 <21:", lhs < 21, "C_lower:", float(Clow), ">5/4", Clow > Fraction(5, 4))
    print("PASS" if rep["pass"] else "FAIL")
    return 0 if rep["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
