"""02_certify.py -- rigorous rational / interval PSD dual certificate for
rho_2(Q_H) <= U < 4.0987803.

Inputs:
  * outputs/dual_blocks.json from 01_extract_dual.py (CLARABEL dual blocks,
    numerical only; rounded here to rationals with common denominator D and a
    small positive diagonal shift eps_num/D);
  * combinatorial Q_H translation-orbit data rebuilt from phase4 qlib
    (read-only import).

Steps:
  1. Round each dual block Z_b to integers Zint_b / D, symmetrized; add
     eps_num/D * I. Verify exact positive definiteness over Q by rational
     LDL^T (Fraction arithmetic, all pivots > 0).
  2. Enclose cos(2pi k/7), sin(2pi k/7) (k=1,2,3) by rational intervals using
     exact root isolation of 8c^3+4c^2-4c-1=0 and rational sqrt bisection for
     sines (no floating point in the rigorous path).
  3. Build the same Fourier blocks symbolically as integer combinations of the
     7 trig basis elements {1,cos1,cos2,cos3,sin1,sin2,sin3}; evaluate exact
     rational weights Wc = Σ_b Z_b^* (constant) and Wv = Σ_b Z_b^* (variable)
     and interval-evaluate
        D(Z) = tr(Z Rc)  in [D_lo,D_hi],
        r_v  = c_v + Σ_b tr(Z C_{b,v}) in [r_lo,r_hi],
        U_hi = D_hi + Σ_v max(|r_lo|,|r_hi|).
     For any primal feasible x (0<=mu_U<=1, hence |x_v|<=1):
        c.x <= D(Z) + Σ_v |x_v| |r_v| <= U_hi.
  4. Exact corollary:
        alpha(Q^2)>=21 and H3 with C=5/4 would give
        21 <= rho_2(Q^2) <= (5/4) U_hi^2 < 21   (contradiction).
     Output exact rational U_hi and C_lower=21/U_hi^2>5/4.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
P4 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w1_spectral_relaxations/scripts")
sys.path.insert(0, P4)
import qlib  # noqa: E402

P = 7
DIFFS = [(a, b) for a in range(P) for b in range(P)]
D = 100000
EPS_NUM = 10  # epsilon = eps_num / D


# ---------------------------------------------------------------------------
# exact rational interval trig enclosures
# ---------------------------------------------------------------------------
def poly_cos(x):
    return 8 * x ** 3 + 4 * x ** 2 - 4 * x - 1


def refine_root(lo, hi, iters=120):
    """Bisect a sign-changing root of poly_cos in [lo,hi] using Fractions."""
    flo = poly_cos(lo)
    fhi = poly_cos(hi)
    assert flo * fhi < 0, (lo, hi, flo, fhi)
    for _ in range(iters):
        mid = (lo + hi) / 2
        fm = poly_cos(mid)
        if fm == 0:
            lo = hi = mid
            break
        if (flo < 0) == (fm < 0):
            lo = mid
            flo = fm
        else:
            hi = mid
            fhi = fm
    return lo, hi


def sqrt_lo(a, iters=120):
    """Return rational L with L^2 <= a (a>0), via bisection on [0,1]."""
    lo, hi = Fraction(0), Fraction(1)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if mid * mid <= a:
            lo = mid
        else:
            hi = mid
    return lo


def sqrt_hi(a, iters=120):
    """Return rational U with U^2 >= a (a>0)."""
    lo, hi = Fraction(0), Fraction(1)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if mid * mid >= a:
            hi = mid
        else:
            lo = mid
    return hi


def trig_enclosures(iters=120):
    # exact brackets for the three roots
    c1_lo, c1_hi = refine_root(Fraction(62, 100), Fraction(63, 100), iters)
    c2_lo, c2_hi = refine_root(Fraction(-23, 100), Fraction(-22, 100), iters)
    c3_lo, c3_hi = refine_root(Fraction(-91, 100), Fraction(-90, 100), iters)
    c = {}
    for k, (lo, hi) in [(1, (c1_lo, c1_hi)), (2, (c2_lo, c2_hi)), (3, (c3_lo, c3_hi))]:
        c[k] = (lo, hi)
    s = {}
    for k in [1, 2, 3]:
        lo, hi = c[k]
        # square interval
        vals = [lo * lo, lo * hi, hi * lo, hi * hi]
        sq_lo, sq_hi = min(vals), max(vals)
        a_lo = 1 - sq_hi
        a_hi = 1 - sq_lo
        assert a_lo > 0
        L = sqrt_lo(a_lo, iters)
        U = sqrt_hi(a_hi, iters)
        assert L * L <= a_lo and U * U >= a_hi
        s[k] = (L, U)
    return c, s


class Trig:
    def __init__(self, c, s):
        # basis order: 1, cos1, cos2, cos3, sin1, sin2, sin3
        self.I = [(Fraction(1), Fraction(1))]
        for k in [1, 2, 3]:
            self.I.append(c[k])
        for k in [1, 2, 3]:
            self.I.append(s[k])

    def lin(self, coeffs):
        """Interval of sum_k coeffs[k] * value_k; coeffs are Fractions."""
        lo = Fraction(0)
        hi = Fraction(0)
        for c, (a, b) in zip(coeffs, self.I):
            if c >= 0:
                lo += c * a
                hi += c * b
            else:
                lo += c * b
                hi += c * a
        return lo, hi


# ---------------------------------------------------------------------------
# exact rational LDL^T positive definiteness
# ---------------------------------------------------------------------------
def exact_ldl_pd(A):
    """A integer symmetric matrix. Return (is_pd, pivots Fractions, L?)."""
    n = len(A)
    F = [[Fraction(int(A[i][j])) for j in range(n)] for i in range(n)]
    L = [[Fraction(0)] * n for _ in range(n)]
    piv = []
    for i in range(n):
        L[i][i] = Fraction(1)
        s = F[i][i]
        for k in range(i):
            s -= L[i][k] * L[i][k] * piv[k]
        if s <= 0:
            return False, piv + [s], None
        piv.append(s)
        for j in range(i + 1, n):
            t = F[j][i]
            for k in range(i):
                t -= L[j][k] * L[i][k] * piv[k]
            L[j][i] = t / s
    return True, piv, L


# ---------------------------------------------------------------------------
# symbolic orbit structure (same as phase4 rho2_build)
# ---------------------------------------------------------------------------
def build_symbolic():
    verts, A, S = qlib.build_Q()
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
    trans = []
    for rep in rep_basis:
        row = []
        for t in DIFFS:
            row.append(tuple(sorted(idx[((verts[u][0] + t[0]) % P, (verts[u][1] + t[1]) % P)] for u in rep)))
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

    val_reg = [[[None for _ in range(49)] for _ in range(12)] for _ in range(12)]
    for j, rj in enumerate(rep_basis):
        for k in range(12):
            tk = trans[k]
            for tid in range(49):
                val_reg[j][k][tid] = union_value(rj, tk[tid])
    pair_reps = []
    seen = set()
    for a in DIFFS:
        if a == (0, 0) or a in seen:
            continue
        neg = ((-a[0]) % P, (-a[1]) % P)
        seen.add(a); seen.add(neg); pair_reps.append(a)
    return {
        "orbit_id": orbit_id, "id_to_rep": id_to_rep, "oid_size": oid_size,
        "var_ids": var_ids, "vid_of_oid": vid_of_oid, "nvar": nvar,
        "single_orbit": single_orbit, "pair_orbits": pair_orbits,
        "regular_orbits": regular_orbits, "rep_basis": rep_basis,
        "val_reg": val_reg, "pair_reps": pair_reps,
    }


def main():
    with open(os.path.join(OUT, "dual_blocks.json")) as f:
        ddata = json.load(f)
    raw = [np.array(B, dtype=float) for B in ddata["blocks"]]
    sym = build_symbolic()
    nvar = sym["nvar"]
    val_reg = sym["val_reg"]
    vid_of_oid = sym["vid_of_oid"]
    regular_orbits = sym["regular_orbits"]
    pair_reps = sym["pair_reps"]
    assert len(raw) == 25 and len(pair_reps) == 24

    # round dual blocks to integer matrices Zint/D (symmetrized), add eps I
    eps_num = EPS_NUM
    Zints = []
    for Z in raw:
        n = Z.shape[0]
        Zi = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                v = int(round(0.5 * (Z[i, j] + Z[j, i]) * D))
                Zi[i][j] = Zi[j][i] = v
        for i in range(n):
            Zi[i][i] += eps_num
        Zints.append(Zi)

    # exact LDL PD
    ldl_ok = True
    piv_all = []
    for Zi in Zints:
        ok, piv, _ = exact_ldl_pd(Zi)
        if not ok:
            ldl_ok = False
            print("LDL fail block dim", len(Zi), "last pivot", piv[-1])
        piv_all.append(piv)
    if not ldl_ok:
        raise SystemExit("LDL failed; increase eps_num or D")
    print("exact LDL PD passed for all 25 blocks; eps =", eps_num, "/", D)

    c, s = trig_enclosures()
    trig = Trig(c, s)

    # weight accumulators (integers scaled by D = Zint scale)
    Wc = [0] * 7
    Wv = [[0] * 7 for _ in range(nvar)]

    def basis_cos_sin(m):
        # returns (index vector for cos, sign for sin or None)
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
        if m == 6:
            return 1, (4, -1)

    # trivial block: indices 0 empty, 1+j regular j
    Z0 = Zints[0]
    for i in range(13):
        for j in range(13):
            pass
    # empty special contributions from phase4:
    # R0[0,0]=1; R0[0,j+1]=7 var; R0[j+1,0]=7 var.
    Wc[0] += Z0[0][0]
    for j in range(12):
        v = vid_of_oid[regular_orbits[j]]
        Wv[v][0] += 7 * (Z0[0][j + 1] + Z0[j + 1][0])
    # regular-regular entries
    for j in range(12):
        for k in range(12):
            zijk = Z0[j + 1][k + 1]
            for tid in range(49):
                val = val_reg[j][k][tid]
                if val is None:
                    continue
                if val[0] == "const":
                    Wc[0] += zijk
                else:
                    Wv[val[1]][0] += zijk

    # nontrivial pair blocks
    for bidx, a in enumerate(pair_reps, start=1):
        Zb = Zints[bidx]
        assert len(Zb) == 24
        d = 12
        for j in range(12):
            for k in range(12):
                zc = Zb[j][k] + Zb[j + d][k + d]
                zs = Zb[j + d][k] - Zb[j][k + d]
                if zc == 0 and zs == 0:
                    continue
                for tid in range(49):
                    val = val_reg[j][k][tid]
                    if val is None:
                        continue
                    m = (a[0] * DIFFS[tid][0] + a[1] * DIFFS[tid][1]) % P
                    ci, sin_info = basis_cos_sin(m)
                    if val[0] == "const":
                        Wc[ci] += zc
                        if sin_info:
                            Wc[sin_info[0]] += zs * sin_info[1]
                    else:
                        v = val[1]
                        Wv[v][ci] += zc
                        if sin_info:
                            Wv[v][sin_info[0]] += zs * sin_info[1]

    invD = Fraction(1, D)
    WcF = [Fraction(x) * invD for x in Wc]
    Dlo, Dhi = trig.lin(WcF)
    cvec = [Fraction(0)] * nvar
    cvec[vid_of_oid[sym["single_orbit"]]] = Fraction(49)
    res_bounds = []
    res_intervals = []
    for v in range(nvar):
        coeffs = [Fraction(x) * invD for x in Wv[v]]
        slo, shi = trig.lin(coeffs)
        rlo = cvec[v] + slo
        rhi = cvec[v] + shi
        res_intervals.append((rlo, rhi))
        res_bounds.append(max(abs(rlo), abs(rhi)))
    Uhi = Dhi + sum(res_bounds)
    target = Fraction(40987803, 10000000)  # 4.0987803
    print("D interval:", float(Dlo), float(Dhi))
    print("U_hi:", float(Uhi), "target:", float(target), "pass:", Uhi < target)
    # exact corollary
    lhs = Fraction(5, 4) * Uhi * Uhi
    cor_ok = lhs < 21
    C_lower = Fraction(21, 1) / (Uhi * Uhi)
    print("exact (5/4)U^2 < 21:", cor_ok, float(lhs), "C_lower:", float(C_lower), ">5/4:", C_lower > Fraction(5, 4))

    def fs(q):
        return f"{q.numerator}/{q.denominator}"

    cert = {
        "theorem": "rho_2(Q_H) <= U_hi < 4.0987803 (rigorous rational interval dual certificate)",
        "definition": "rho_2(Q)=max sum_v mu_v over degree-4 moment SDP; translation-Fourier reduced; dual blocks Z_b PSD over Q.",
        "D": D, "eps_num": eps_num, "epsilon": f"{eps_num}/{D}",
        "single_vid": int(vid_of_oid[sym["single_orbit"]]),
        "block_dims": [len(Z) for Z in Zints],
        "dual_blocks_Zint": Zints,
        "ldl_exact_PD_all_blocks": ldl_ok,
        "ldl_pivots": [[fs(p) for p in piv] for piv in piv_all],
        "trig_enclosures": {
            "cos1": [fs(c[1][0]), fs(c[1][1])],
            "cos2": [fs(c[2][0]), fs(c[2][1])],
            "cos3": [fs(c[3][0]), fs(c[3][1])],
            "sin1": [fs(s[1][0]), fs(s[1][1])],
            "sin2": [fs(s[2][0]), fs(s[2][1])],
            "sin3": [fs(s[3][0]), fs(s[3][1])],
            "basis_order": ["1", "cos1", "cos2", "cos3", "sin1", "sin2", "sin3"],
        },
        "trig_widths_float": {k: float(c[k][1] - c[k][0]) for k in [1, 2, 3]},
        "weights_const_int_scaled_by_D": Wc,
        "weights_var_int_scaled_by_D": Wv,
        "computed": {
            "D_lo": fs(Dlo), "D_hi": fs(Dhi),
            "residual_intervals": [[fs(a), fs(b)] for a, b in res_intervals],
            "residual_abs_bounds": [fs(x) for x in res_bounds],
            "sum_residual_bounds": fs(sum(res_bounds)),
            "U_hi": fs(Uhi), "U_hi_float": float(Uhi),
            "target": fs(target), "below_target": bool(Uhi < target),
            "five_fourths_U_hi_squared": fs(lhs),
            "five_fourths_U_hi_squared_less_21": bool(cor_ok),
            "C_lower": fs(C_lower), "C_lower_float": float(C_lower),
            "C_lower_gt_5_over_4": bool(C_lower > Fraction(5, 4)),
            "U_hi_lt_sqrt_84_over_5": bool(Uhi < target),
        },
        "corollary": "If H3 held with C=5/4, then rho_2(Q^2) <= (5/4) rho_2(Q)^2 <= (5/4) U_hi^2 < 21, contradicting alpha(Q^2)>=21 and rho_2(Q^2)>=alpha(Q^2). Hence H3 with C<=5/4 is FALSE; any H3 constant satisfies C>=21/U_hi^2>5/4.",
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "certificate.json"), "w") as f:
        json.dump(cert, f)
    # also a small corollary summary
    with open(os.path.join(OUT, "02_corollary.json"), "w") as f:
        json.dump({
            "U_hi": fs(Uhi), "U_hi_float": float(Uhi),
            "target": fs(target), "below_target": bool(Uhi < target),
            "five_fourths_U_hi_squared": fs(lhs), "less_21": bool(cor_ok),
            "C_lower": fs(C_lower), "C_lower_float": float(C_lower),
            "C_lower_gt_5_over_4": bool(C_lower > Fraction(5, 4)),
            "H3_with_C_le_5_4_is_false": bool(cor_ok),
        }, f, indent=1)
    print("wrote", os.path.join(OUT, "certificate.json"))
    print("wrote", os.path.join(OUT, "02_corollary.json"))


if __name__ == "__main__":
    main()
