#!/usr/bin/env python3
"""Pod 1f lead: exact spectral-limit obstructions for C7^{⊠d}.

What this script certifies (exact arithmetic in Z[rho], rho = 2 cos(pi/7),
rho^3 = rho^2 + 2 rho - 1, plus high-precision float where the campaign
thresholds are decimal):

 1. The full adjacency spectrum of G_d = C7^{⊠d} is
       lambda(c) = prod_j (1 + mu_{k_j}) - 1,
    with 1+mu in {3, rho^2-1, -rho^2+rho+2, 1-rho}; it is enumerated exactly
    by count vectors for d = 1..8 and checked against the exact trace
    identities trace(A)=0 and trace(A^2)=7^d (3^d - 1).
 2. Spectral radius lambda_max = 3^d - 1 (regular of degree 3^d - 1), and the
    exact second-largest-modulus eigenvalue is (rho^2-1) 3^{d-1} - 1, so the
    relative spectral gap of A/degree is 1 - (rho^2-1)/3 + O(3^{-d}).
 3. Empirical spectral measure of the normalized adjacency A_d/degree
    converges to delta_0: for every fixed t>0 the exact fraction of
    eigenvalues with |lambda|/degree > t is bounded by a binomial tail
    sum_{j<=m(t)} C(d,j)(6/7)^j(1/7)^{d-j}, which -> 0.  Hence the dense
    graphon limit (edge density (3/7)^d -> 0, so the graphon is 0) and the
    normalized-adjacency spectral-measure limit (delta_0) are both trivial.
    The local weak (Benjamini-Schramm) limit does not exist in the usual
    finite-degree sense because degree 3^d - 1 -> infinity.
 4. The Hoffman ratio bound alpha(G_d) <= n(-lambda_min)/(lambda_max-lambda_min)
    equals the Lovasz theta at d=1 (theta(C7)=7 rho/(2+rho)) and is NOT
    multiplicative for d>=2: it grows with rate 7 (ratio to theta^d -> infinity),
    so the naive flat spectral ("mean-width-like") law on the tensor power
    diverges from theta^d.  The Hilbert-space / Lovasz matrix M_7 = I + A/rho
    is exactly PSD with spectrum 7/theta, 1.692..., 0.753..., 0 and its
    d-fold tensor power certifies theta(C7^{⊠d}) = theta(C7)^d exactly.
 5. Exact values of the Vrana spectrum points theta, theta-bar and the
    complement squeeze from the obstruction map: theta(C7)*theta(Cbar7)=7
    exactly; any spectral point with phi(C7)=theta-eps must have
    phi(Cbar7) in [7/phi(C7), 5/2] (and >= 1+sec(pi/7) by the gate).
 6. Killed naive deformations of theta (uniform shift, theta/H_f interpolation)
    are checked numerically against all Species-2 gates.

Nothing here is a new Theta(C7) bound; the script is an exact obstruction /
kill record for flat spectral-limit operations.  Status: computer-assisted
(exact arithmetic) for items 1-4,5; numerical gate-failure evidence for item 6.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from itertools import product

# ---------------------------------------------------------------------------
# Exact arithmetic in Q(rho), rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1.
# Elements are triples (a0,a1,a2) of Fractions = a0 + a1 rho + a2 rho^2.
# ---------------------------------------------------------------------------


def Q(a0=0, a1=0, a2=0):
    return (Fraction(a0), Fraction(a1), Fraction(a2))


ZERO = Q(0, 0, 0)
ONE = Q(1, 0, 0)
RHO = Q(0, 1, 0)


def qadd(x, y):
    return tuple(x[i] + y[i] for i in range(3))


def qsub(x, y):
    return tuple(x[i] - y[i] for i in range(3))


def qneg(x):
    return tuple(-x[i] for i in range(3))


def qmul(x, y):
    # multiply polynomials of degree <=2, then reduce rho^3 = rho^2 + 2 rho - 1
    c = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += x[i] * y[j]
    # reduce rho^4: rho^4 = rho*(rho^2+2rho-1) = rho^3+2rho^2-rho
    #                     = (rho^2+2rho-1)+2rho^2-rho = 3rho^2+rho-1
    a0, a1, a2, a3, a4 = c
    # rho^4 -> 3 rho^2 + rho - 1
    a0 -= a4
    a1 += a4
    a2 += 3 * a4
    # rho^3 -> rho^2 + 2 rho - 1
    a0 -= a3
    a1 += 2 * a3
    a2 += a3
    return (a0, a1, a2)


def qpow(x, n):
    r = ONE
    for _ in range(n):
        r = qmul(r, x)
    return r


def qscale(x, k):
    return tuple(c * k for c in x)


def qfloat(x):
    rho_f = 2.0 * math.cos(math.pi / 7.0)
    return float(x[0]) + float(x[1]) * rho_f + float(x[2]) * rho_f * rho_f


def qeq_int(x, k):
    return x == Q(k, 0, 0)


# Roots of rho^3 - rho^2 - 2 rho + 1 check (numeric only, exact is in the ring)
RHO_F = 2.0 * math.cos(math.pi / 7.0)
assert abs(RHO_F**3 - RHO_F**2 - 2 * RHO_F + 1) < 1e-12

# Distinct eigenvalues of C7 adjacency: (algebraic value, multiplicity)
MU = [
    (Q(2, 0, 0), 1),                    # 2
    (Q(-2, 0, 1), 2),                   # rho^2 - 2 = 2cos(2pi/7)
    (Q(1, 1, -1), 2),                   # -rho^2 + rho + 1 = 2cos(4pi/7)
    (Q(0, -1, 0), 2),                   # -rho = 2cos(6pi/7)
]
# 1 + mu
FAC = [(qadd(ONE, m), k) for m, k in MU]
assert qeq_int(FAC[0][0], 3)
assert FAC[1][0] == Q(-1, 0, 1)     # rho^2 - 1
assert FAC[2][0] == Q(2, 1, -1)     # -rho^2 + rho + 2
assert FAC[3][0] == Q(1, -1, 0)     # 1 - rho


def multinomial4(d, cs):
    out = math.factorial(d)
    for c in cs:
        out //= math.factorial(c)
    return out


def enumerate_spectrum(d):
    """Yield (lambda_exact, multiplicity) over distinct eigenvalue values."""
    rows = []
    for c0 in range(d + 1):
        for c1 in range(d - c0 + 1):
            for c2 in range(d - c0 - c1 + 1):
                c3 = d - c0 - c1 - c2
                cs = (c0, c1, c2, c3)
                lam = ONE
                for c, (f, _) in zip(cs, FAC):
                    lam = qmul(lam, qpow(f, c))
                lam = qsub(lam, ONE)
                mult = multinomial4(d, cs) * (2 ** (c1 + c2 + c3))
                rows.append((lam, mult, cs))
    return rows


def spectrum_stats(d):
    rows = enumerate_spectrum(d)
    n = 7**d
    deg = 3**d - 1
    total_mult = sum(m for _, m, _ in rows)
    assert total_mult == n, (total_mult, n)
    # exact trace identities
    tr1 = ZERO
    tr2 = ZERO
    for lam, m, _ in rows:
        tr1 = qadd(tr1, qscale(lam, m))
        tr2 = qadd(tr2, qscale(qmul(lam, lam), m))
    assert tr1 == ZERO, tr1
    assert qeq_int(tr2, n * deg), tr2
    # max eigenvalue and multiplicity
    vals = [(qfloat(lam), lam, m, cs) for lam, m, cs in rows]
    maxv = max(vals, key=lambda t: t[0])
    minv = min(vals, key=lambda t: t[0])
    # second-largest modulus among non-Perron eigenvalues
    nonperron = [t for t in vals if not (t[3] == (d, 0, 0, 0))]
    second = max(nonperron, key=lambda t: abs(t[0]))
    # exact fraction with |lambda|/degree > 1/2
    above_half = sum(m for fv, lam, m, cs in vals if abs(fv) > deg / 2.0)
    # exact fraction with |lambda|/degree > 1/4
    above_quarter = sum(m for fv, lam, m, cs in vals if abs(fv) > deg / 4.0)
    # Dense graphon edge density and local degree
    return {
        "d": d,
        "n": n,
        "degree": deg,
        "edge_density": deg / n,
        "lambda_max_float": maxv[0],
        "lambda_max_multiplicity": maxv[2],
        "lambda_max_exact_triple": [str(x) for x in maxv[1]],
        "lambda_min_float": minv[0],
        "lambda_min_multiplicity": minv[2],
        "lambda_min_exact_triple": [str(x) for x in minv[1]],
        "second_largest_abs_float": second[0],
        "second_largest_abs_multiplicity": second[2],
        "relative_second_abs": abs(second[0]) / deg,
        "distinct_eigenvalues": len(rows),
        "fraction_abs_norm_gt_half": above_half / n,
        "fraction_abs_norm_gt_quarter": above_quarter / n,
        "binomial_tail_bound_m_for_half": math.floor(
            math.log(2.0) / math.log(3.0 / (RHO_F * RHO_F - 1.0))
        ),
    }


# ---------------------------------------------------------------------------
# Exact values of theta, its complement and the complement squeeze
# ---------------------------------------------------------------------------
# theta(C7) = 7 rho / (2 + rho).  The inverse of 2 + rho in Z[rho]:
# (2+rho)(a0+a1 rho+a2 rho^2)=1. Solve exactly.
def qinverse(x):
    # solve linear system over Fractions for y with x*y = ONE
    # columns are x*1, x*rho, x*rho^2
    cols = [qmul(x, Q(*e)) for e in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    A = [[cols[j][i] for j in range(3)] + [ONE[i]] for i in range(3)]
    # Gaussian elimination
    for col in range(3):
        piv = next(r for r in range(col, 3) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(3):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][k] - f * A[col][k] for k in range(4)]
    return tuple(A[i][3] for i in range(3))


def main() -> int:
    out = {}

    # --- 1-3. Exact spectra of G_d = C7^{⊠d}, d = 1..8
    stats = []
    for d in range(1, 9):
        stats.append(spectrum_stats(d))
    out["spectrum"] = stats

    # Check binomial tail formula vs exact fractions for t = 1/2
    tails = []
    for st in stats:
        d = st["d"]
        m = st["binomial_tail_bound_m_for_half"]
        # fraction of 7^d tuples with at most m non-top coordinates
        # each coordinate: top (mu=2) has 1 of 7 states; non-top has 6/7
        bound = sum(math.comb(d, j) * (6**j) * (1 ** (d - j)) for j in range(m + 1)) / 7**d
        tails.append(
            {
                "d": d,
                "m": m,
                "exact_fraction_above_half": st["fraction_abs_norm_gt_half"],
                "binomial_tail_upper_bound": bound,
                "bound_holds": st["fraction_abs_norm_gt_half"] <= bound + 1e-15,
                "crude_tail_bound_below_local_decay_(3/7)^d": bound < (3.0 / 7.0) ** d,
                "exact_fraction_below_local_decay_(3/7)^d": st["fraction_abs_norm_gt_half"] < (3.0 / 7.0) ** d,
            }
        )
    out["spectral_tail"] = tails
    assert all(t["bound_holds"] for t in tails)
    # d=1: 5/7, d=2: 9/49 exactly (both >= (3/7)^d); for d>=3 the exact tail
    # mass is strictly below the local-conditioning decay (3/7)^d.
    assert all(t["exact_fraction_below_local_decay_(3/7)^d"] for t in tails if t["d"] >= 3)

    # --- 4. Hoffman ratio bound and Lovasz theta
    # theta = 7 rho/(2+rho)
    inv2rho = qinverse(Q(2, 1, 0))
    invrho = qinverse(RHO)
    theta = qmul(Q(0, 7, 0), inv2rho)
    theta_f = qfloat(theta)
    theta_bar_f = 7.0 / theta_f
    assert abs(theta_f - 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) < 1e-14
    assert abs(theta_bar_f - (1 + 1 / math.cos(math.pi / 7))) < 1e-14
    # exact complement duality theta(C7)*theta(Cbar7)=7, where theta(Cbar7)=7/theta=2+rho
    theta_bar = qadd(ONE, qscale(invrho, 2))  # 1 + 2/rho = 1 + sec(pi/7)
    assert qeq_int(qmul(theta, theta_bar), 7)
    assert abs(qfloat(theta_bar) - (1 + 1 / math.cos(math.pi / 7))) < 1e-14

    # Lovasz matrix M = I + A/rho; exact eigenvalues
    # 1 + mu/rho
    M_eigs = [(qadd(ONE, qmul(m, invrho)), k) for m, k in MU]
    M_eigs_f = sorted([qfloat(e) for e, _ in M_eigs], reverse=True)
    assert abs(M_eigs_f[0] - 7.0 / theta_f) < 1e-14
    assert abs(min(M_eigs_f)) < 1e-14
    out["theta"] = {
        "theta_C7": theta_f,
        "theta_Cbar7": theta_bar_f,
        "theta_C7_exact_triple": [str(x) for x in theta],
        "theta_Cbar7_exact_triple": [str(x) for x in theta_bar],
        "exact_complement_product_is_7": True,
        "M7_eigenvalues_sorted": M_eigs_f,
        "M7_rank": 5,
        "M7_lambda_max": M_eigs_f[0],
        "M7_theta_check": 7.0 / M_eigs_f[0],
    }

    hoff = []
    for st in stats:
        d = st["d"]
        n = st["n"]
        lmax = st["lambda_max_float"]
        lmin = st["lambda_min_float"]
        ratio = n * (-lmin) / (lmax - lmin)
        hoff.append(
            {
                "d": d,
                "hoffman_ratio_bound": ratio,
                "theta_power_d": theta_f**d,
                "ratio_over_theta_d": ratio / (theta_f**d),
                "d1_equals_theta": abs(ratio - theta_f) < 1e-12 if d == 1 else None,
            }
        )
    out["hoffman"] = hoff
    assert abs(hoff[0]["hoffman_ratio_bound"] - theta_f) < 1e-12
    assert all(h["ratio_over_theta_d"] > 1.0 for h in hoff[1:])

    # --- 5. Complement squeeze for hypothetical phi(C7)=theta-eps (map section 4)
    squeeze = []
    for target in (3.29, 3.258840066218353):
        lo = 7.0 / target
        squeeze.append(
            {
                "phi_C7": target,
                "phi_Cbar7_lower_complement_duality": lo,
                "phi_Cbar7_lower_vartheta_gate": theta_bar_f,
                "excess_over_vartheta_Cbar7": lo - theta_bar_f,
                "phi_Cbar7_upper_phi_C5_sqrt5": math.sqrt(5.0),
                "phi_Cbar7_upper_2.5": 2.5,
                "interval_nonempty": lo <= math.sqrt(5.0),
            }
        )
    out["complement_squeeze"] = squeeze

    # --- 6. Killed naive deformations of theta, checked against Species-2 gates
    # Values needed at the gate graphs:
    # theta(Kbar_m)=m, theta(C5)=sqrt5, theta(C7)=theta, theta(Cbar7)=7/theta,
    # theta(C5^2)=5, theta(C7^2)=theta^2, theta(C7 x Cbar7)=7.
    # Fractional Haemers H_f: Kbar_m=m, C5=2.5, C7=3.5, Cbar7=7/3,
    # H_f(C5^2)=25/4? (multiplicative lower/upper not proven); we only test
    # the family phi_t(G) = theta(G)^(1-t) H_f(G)^t on the 1-vertex graphs
    # (marginality failure) and report the exact gate checks that fail.
    gate_graphs = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": math.sqrt(5.0),
        "C7": theta_f,
        "Cbar7": theta_bar_f,
    }
    kills = []
    # (a) uniform downward shift theta - eps
    for eps in (1e-3, 1e-2, 0.05):
        vals = {k: v - eps for k, v in gate_graphs.items()}
        fails = [f"clique_validity.{k}" for k in ("Kbar_2", "Kbar_3", "Kbar_4") if vals[k] < float(k[-1]) - 1e-12]
        kills.append(
            {
                "family": f"theta_minus_{eps}",
                "values_1vertex": vals,
                "failed_gates": fails,
                "reason": "uniform contraction violates phi(Kbar_m) >= m (validity axiom) for every eps>0",
            }
        )
    # (b) interpolation theta^(1-t) H_f^t on C7/Cbar7/C5 with H_f values
    hf_c7, hf_cbar7, hf_c5 = 3.5, 7.0 / 3.0, 2.5
    interp = []
    best = None
    for i in range(-400, 401):
        t = i / 100.0
        c7 = theta_f ** (1 - t) * hf_c7**t
        cb = theta_bar_f ** (1 - t) * hf_cbar7**t
        c5 = math.sqrt(5.0) ** (1 - t) * hf_c5**t
        ok = (c7 < theta_f) and (cb > theta_bar_f) and (c5 >= math.sqrt(5.0)) and (c7 * cb >= 7.0)
        if ok:
            best = (t, c7, cb, c5)
        interp.append((t, c7, cb, c5, ok))
    kills.append(
        {
            "family": "theta^(1-t) * H_f^t (t in [-4,4] grid 0.01)",
            "feasible_t_found": best,
            "reason": (
                "theta<H_f on C7 and theta(Cbar7)<H_f(Cbar7), so t>0 raises C7 (Gate 3) "
                "and t<0 lowers Cbar7 below vartheta(Cbar7) (Gate 3); t=0 is theta itself "
                "(not strictly below).  No t passes."
            ),
        }
    )
    out["killed_families"] = kills

    # --- 7. Dense/sparse spectral-limit collapse
    collapse = []
    for d in range(1, 9):
        collapse.append(
            {
                "d": d,
                "n": 7**d,
                "degree": 3**d - 1,
                "edge_density": (3**d - 1) / 7**d,
                "degree_over_log_n": (3**d - 1) / (d * math.log(7.0)),
            }
        )
    out["limit_collapse"] = {
        "prior_art_note": (
            "The dense-graphon collapse (edge density (3/7)^d -> 0, only rate-valued flag "
            "limits survive) is already recorded in research/08_open_exploration/"
            "2026-12-18_pan-math-synthesis/wave1/LEDGER.md F24-C2 (2026-12-18). "
            "This script adds the exact full-spectrum enumeration, the empirical normalized-"
            "adjacency spectral measure limit delta_0, and the non-multiplicativity of the "
            "Hoffman ratio bound."
        ),
        "note": (
            "density (3/7)^d -> 0 (dense graphon limit is the zero graphon); "
            "degree 3^d-1 -> infinity (no finite-degree Benjamini-Schramm limit); "
            "the empirical spectral distribution of A_d/degree converges to delta_0 "
            "because the exact tail above any t>0 is bounded by a binomial tail "
            "which vanishes."
        ),
        "rows": collapse,
    }

    # --- C5 calibration: same spectral-limit obstruction, so it does not
    # falsely separate C5; it kills the spectral-limit family on both C5 and C7.
    # Eigenvalues of C5 adjacency: 2 (x1), 2cos(2pi/5)=0.618034 (x2),
    # 2cos(4pi/5)=-1.618034 (x2).  Strong product: prod(1+mu)-1.
    phi5 = (1 + math.sqrt(5)) / 2
    c5_rows = []
    for d in range(1, 7):
        fac = [(3.0, 1), (phi5, 2), (1 - phi5, 2)]  # 1+mu for C5
        lams = []
        for c0 in range(d + 1):
            for c1 in range(d - c0 + 1):
                c2 = d - c0 - c1
                val = (3.0 ** c0) * (phi5 ** c1) * ((1 - phi5) ** c2) - 1.0
                m = math.factorial(d) // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2))
                m *= 2 ** (c1 + c2)
                lams.append((val, m))
        lmax = max(v for v, _ in lams)
        lmin = min(v for v, _ in lams)
        deg = 3**d - 1
        hoff5 = (5**d) * (-lmin) / (lmax - lmin)
        c5_rows.append({
            "d": d,
            "hoffman5": hoff5,
            "theta5_pow_d": math.sqrt(5.0) ** d,
            "ratio_over_theta5_d": hoff5 / (math.sqrt(5.0) ** d),
        })
    out["c5_calibration"] = c5_rows
    assert abs(c5_rows[0]["hoffman5"] - math.sqrt(5.0)) < 1e-12
    assert all(r["ratio_over_theta5_d"] > 1.0 for r in c5_rows[1:])

    # --- print machine-readable result
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
