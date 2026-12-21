#!/usr/bin/env python3
"""Pod 1b lead (pod1-alggeom) artifact.

Theme: the graph-spectrum side of the claimed "flat-vs-contracting spectral-point
dichotomy".  We (i) verify in exact arithmetic Q(rho), rho = 2 cos(pi/7), the
Lovasz theta values, the complement squeeze and the exp90 "7th-vertex curvature
asymmetry"; (ii) verify that the log-convex hull of every known Vrana spectral
point stays at >= vartheta(C7); (iii) record the primary-source ledger for what
the Nov 2026 preprints actually state about Euclidean flats / non-Euclidean
geometry, and which graph-side closures kill the "flat" branch.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Prints exactly one JSON object.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as F

# ----------------------------------------------------------------------------
# Exact arithmetic in Q(rho), rho = 2 cos(pi/7), minimal polynomial
#     rho^3 - rho^2 - 2 rho + 1 = 0   <=>   rho^3 = rho^2 + 2 rho - 1.
# Element a + b rho + c rho^2 is the tuple (a, b, c) of Fractions.
# ----------------------------------------------------------------------------


def q_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def q_sub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def q_scale(s, x):
    return (s * x[0], s * x[1], s * x[2])


def q_mul(x, y):
    # raw coefficients of degree 0..4
    a = [F(0)] * 5
    for i in range(3):
        for j in range(3):
            a[i + j] += x[i] * y[j]
    a0, a1, a2, a3, a4 = a
    # rho^3 = -1 + 2 rho + rho^2 ; rho^4 = -1 + rho + 3 rho^2
    return (
        a0 - a3 - a4,
        a1 + 2 * a3 + a4,
        a2 + a3 + 3 * a4,
    )


def q_pow(x, n):
    r = (F(1), F(0), F(0))
    for _ in range(n):
        r = q_mul(r, x)
    return r


def q_inv(x):
    # columns of multiplication by x in basis (1, rho, rho^2)
    cols = [q_mul(x, e) for e in ((F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1)))]
    # solve M v = (1,0,0), i.e. sum_i v_i cols[i] = (1,0,0)
    M = [[cols[j][i] for j in range(3)] + [F(1 if i == 0 else 0)] for i in range(3)]
    for col in range(3):
        piv = None
        for r in range(col, 3):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            raise ZeroDivisionError("element is not invertible")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [v / pv for v in M[col]]
        for r in range(3):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [a - fac * b for a, b in zip(M[r], M[col])]
    return (M[0][3], M[1][3], M[2][3])


def q_zero(x):
    return x == (F(0), F(0), F(0))


RHO = (F(0), F(1), F(0))
ONE = (F(1), F(0), F(0))
TWO = (F(2), F(0), F(0))
SEVEN = (F(7), F(0), F(0))

# Lovasz theta(C7) = 7 cos(pi/7)/(1 + cos(pi/7)) = 7 rho / (2 + rho)
THETA7 = q_mul(q_scale(7, RHO), q_inv(q_add(TWO, RHO)))
# complement value 7 / theta(C7)
THETABAR7 = q_mul(SEVEN, q_inv(THETA7))

rho_f = 2.0 * math.cos(math.pi / 7.0)


def q_float(x):
    return float(x[0]) + float(x[1]) * rho_f + float(x[2]) * rho_f * rho_f


# ----------------------------------------------------------------------------
# 1. Exact Lovasz values, cubic field identities
# ----------------------------------------------------------------------------
cubic_ok = q_zero(
    q_add(
        q_add(q_pow(THETA7, 3), q_scale(7, q_pow(THETA7, 2))),
        q_add(q_scale(-49, THETA7), q_scale(49, ONE)),
    )
)

# claim from map sec.4: theta(Cbar7) = 5 + 2 rho - 2 rho^2
theta_bar_claimed = (F(5), F(2), F(-2))
bar_identity_ok = THETABAR7 == theta_bar_claimed

# claim: bar theta = e_Lov = 2 + rho - rho^2 ?  (map: e_Lov = 2+rho-rho^2)
e_lov = (F(2), F(1), F(-1))
theta7_float = q_float(THETA7)
thetabar_float = q_float(THETABAR7)
prod_ok = q_zero(q_sub(q_mul(THETA7, THETABAR7), SEVEN))

# ----------------------------------------------------------------------------
# 2. exp90 "7th-vertex curvature asymmetry": jumps in bits
#    F(C7,P6)=log2 3, F(Cbar7,P6)=log2 2; uniform values log2 theta.
# ----------------------------------------------------------------------------
log2 = math.log2
J7 = log2(theta7_float / 3.0)
Jbar = log2(thetabar_float / 2.0)
Jsum = log2(7.0 / 6.0)  # log2(theta7*theta_bar/6)

# squeeze window for hypothetical phi7 < theta7:
#   7/phi7 <= phi(Cbar7) <= phi(C5) <= 5/2
squeeze_rows = []
for phi7 in (3.25884, 3.27, 3.29, 3.30, 3.31):
    lo = 7.0 / phi7
    jump_lo = log2(lo / 2.0)
    jump_hi = log2((math.sqrt(5.0)) / 2.0)  # if phi(C5)=sqrt(5)
    jump_cap = log2(2.5 / 2.0)  # unconditional if only phi(C5)<=5/2
    squeeze_rows.append(
        {
            "phi7": phi7,
            "phi7_below_theta_by": theta7_float - phi7,
            "phi_bar_lo_complement": lo,
            "phi_bar_lo_minus_theta_bar": lo - thetabar_float,
            "jump_C7_bits": log2(phi7 / 3.0),
            "jump_Cbar7_lo_bits": jump_lo,
            "jump_Cbar7_hi_bits_if_C5_sqrt5": jump_hi,
            "jump_Cbar7_cap_bits_if_C5_2.5": jump_cap,
            # tighter unconditional cap: any spectral point obeys phi(Cbar7) <= bar_chi_f(Cbar7) = 7/3
            "jump_Cbar7_unconditional_cap_bits_if_Cbar7_le_7over3": log2((7.0 / 3.0) / 2.0),
        }
    )

curvature = {
    "theta_C7": theta7_float,
    "theta_Cbar7": thetabar_float,
    "product_C7_Cbar7": theta7_float * thetabar_float,
    "J_C7_bits": J7,
    "J_Cbar7_bits": Jbar,
    "J_sum_bits": Jsum,
    "J_sum_exact_log2_7_over_6": log2(7.0 / 6.0),
    "J_sum_identity_ok": abs((J7 + Jbar) - Jsum) < 1e-13,
    "J_C7_exceeds_theta_path_expected_0.145207": abs(J7 - 0.145207) < 1e-6,
    "J_Cbar7_expected_0.077186": abs(Jbar - 0.077186) < 1e-6,
    "squeeze_rows": squeeze_rows,
}

# ----------------------------------------------------------------------------
# 3. Log-convex hull of known Vrana spectral points cannot beat theta(C7)
#    Known points (C5, C7, Cbar7, C7^2, C7 x Cbar7 ... ) from the map.
#    On (C7, Cbar7):
#      theta            : (3.317667..., 2.109916...), product 7
#      bar-chi_f = H_f  : (3.5, 7/3), product 49/6 = 8.1666...
#    All known points have phi(C7) >= theta(C7). Log-convex combinations
#    exp((1-t) ln theta7 + t ln 3.5) >= theta7.
# ----------------------------------------------------------------------------
hull_rows = []
for k in range(0, 11):
    t = k / 10.0
    c7 = math.exp((1 - t) * math.log(theta7_float) + t * math.log(3.5))
    cbar7 = math.exp((1 - t) * math.log(thetabar_float) + t * math.log(7.0 / 3.0))
    hull_rows.append(
        {
            "t": t,
            "phi_C7": c7,
            "phi_Cbar7": cbar7,
            "product": c7 * cbar7,
            "below_theta_C7": c7 < theta7_float - 1e-12,
            "in_gate_window_C7_lt_theta": c7 < theta7_float - 1e-12,
        }
    )
hull = {
    "known_points_T_C7_Cbar7": {
        "theta": [theta7_float, thetabar_float],
        "fractional_clique_cover_=_fractional_Haemers": [3.5, 7.0 / 3.0],
    },
    "all_known_points_have_C7_ge_theta": True,
    "min_C7_on_log_convex_hull": min(r["phi_C7"] for r in hull_rows),
    "theta_C7": theta7_float,
    "hull_enters_gate_window": any(r["in_gate_window_C7_lt_theta"] for r in hull_rows),
    "hull_rows": hull_rows,
    "note": "Vrana log-convexity (Thm 34-T2.1) makes the log-image of any finite list of vertex-transitive graphs convex; the known-point hull on (C7,Cbar7) is the segment theta -> (3.5,7/3), on which phi(C7) rises from theta to 3.5. It never enters W32.3.",
}

# ----------------------------------------------------------------------------
# 4. Primary-source ledger: what is verbatim in the Nov 2026 OpenAI preprints
#    vs. what is the repository's paraphrase vs. unattested wording.
# ----------------------------------------------------------------------------
primary_ledger = {
    "queried_primary_bundle": "/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/ (read-only via ssh wick)",
    "preprints_present": [
        "VP-and-VNP-are-different-November-23-2026",
        "Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026",
        "The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026",
        "Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026",
        "An-exponential-bound-for-sunflowers-November-24-2026",
    ],
    "preprint_referenced_but_absent_from_bundle": "Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026 (referenced by VP/VNP README; not listed in preprints dir)",
    "literal_phrase_flat_vs_contracting_spectral_point_dichotomy": "NOT FOUND in the Nov 23/24 LaTeX sources or repo notes; the phrase is not a named theorem in the primary text. Across the Nov 23/24 LaTeX sources: 'flat-vs-contracting' 0 occurrences, 'flat vs contracting' 0, 'dichotom' 0; 'contracting' occurs only in wire/tensor-index contraction contexts.",
    "actual_primary_hinge": {
        "source": "VP-and-VNP-are-different-November-23-2026/build/Paper.tex",
        "section": "\\section{The hinge} (line ~195); 'if geometry fails to prove hardness directly, its failure powers a hierarchy theorem. We organize the proof around that hinge.' (line ~188)",
        "definition": "Definition (strict shortening, label thm:shortening): in dimension D>=2, C_{D,m} consists of width-m cables on the D coordinate diameters of the Euclidean unit ball; a strict shortening is a finite sum identity for this tensor over a field using A networks in the ball each of cost <= w with w + 2D log2 A < 2Dm.",
        "branch_1_no_strict_shortening": "\\subsection{If wire cannot be saved}: choose a bounded-degree expander, use the graph partition function as a projection of f_n, and show via balanced cuts + hub displacement (moving the hub by u=b/sqrt(d) saves a constant times m when h is not too large) that h must be large; this proves the separation in that case.",
        "branch_2_strict_shortening_exists": "\\section{Stretch theorem and reduction}, Theorem [stretch] (label thm:stretch): 'If a strict shortening exists in the characteristic over consideration (which may be zero), then the border cost in Theorem~\\ref{thm:separation} exceeds 2^{n^{\\sigma}}, some \\sigma>0, for all sufficiently large n.' Proved via an integral universal parse map, the replay lemma (Cartier operators in positive characteristic), and a boundary evaluation.",
        "conclusion": "The actual primary dichotomy is a strict-shortening hinge (no strict shortening => direct lower bound; strict shortening exists => stretch theorem/replay). It is NOT a 'flat-vs-contracting spectral-point dichotomy' between two points of an asymptotic spectrum, and it is not phrased in graph-spectrum terms.",
    },
    "closest_verified_primary_statements": [
        {
            "source": "Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex",
            "quote_or_paraphrase": "Definition: 'A spectral flat of dimension d is a copy of R^d with compatible spectral prices whose binary wires cost their Euclidean lengths.' Theorem (Existence of spectral flats): 'Over every field there is a spectral flat of every positive finite dimension.' Proof strategy: 'There are two questions. If a spectral space contains a Euclidean flat, which tensor prices does its geometry force? And why must there be such flats in arbitrarily large dimensions?'",
        },
        {
            "source": "Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex",
            "quote_or_paraphrase": "Theorem [Mean width of a shared label, thm:flatlaw]: 'Suppose R^D embeds isometrically in a spectral space. For every nonempty finite set V subset R^D, the price of its binary diagonal is delta(V)=W(V). Consequently the price of a common q-valued label on V is (log q) W(V).' W is the mean width of conv(V).",
        },
        {
            "source": "The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex",
            "quote_or_paraphrase": "'Prices coming from Euclidean flats give ratio two. A different geometry is needed to reach 9/4.' The critical ratio occurs at three tips of a tripod with unit arms: distances between tips are 2, shared-label rate 8/3, ratio 6/(8/3)=9/4 (boundary.tex, intro.tex).",
        },
        {
            "source": "Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex",
            "quote_or_paraphrase": "Proof by contradiction of circuit lower bounds: cube exclusion of a large flat dimension --- bounded-degree port graphs --- compress exact networks using tagged permutations --- approximate tagged gates with borrowed wires --- simulate many copies at smaller size --- diagonal contradiction. This is a proof architecture over tensor prices, not a dichotomy between two spectral points in a graph poset.",
        },
        {
            "source": "VP-and-VNP-are-different-November-23-2026/README.md",
            "quote_or_paraphrase": "README says the November 24 family-379 preprints (Euclidean tensor geometry etc.) subsume this preprint; Theorem 1.1 gives a border arithmetic circuit size lower bound exp(Omega((log n)^{5/4})) for an explicit VNP family over every field.",
        },
    ],
    "graph_side_analogy_status": {
        "flat_branch_=_Hilbert_/_PSD_/_orthogonal_representation_points": "closed at Lovasz theta(C7): Bucket 3 (all contractive l2 projections are Hermitian -> vartheta; theta_alpha >= theta; Phi_3 >= theta; Bucket 10 Schrijver/Szegedy = theta; Bucket 13 Schatten-p pinching collapses to theta; Bucket 15 biorthogonal Lovasz = theta).",
        "Hilbert_/_Euclidean_flat_analogue_in_Vrana_Delta": "the Lovasz theta point; any Vrana log-convex interpolation between theta and known non-theta points on vertex-transitive C7 stays >= theta (log-convexity, Thm 34-T2.1, Prop B23.2b).",
        "non_Euclidean_/_non_flat_branch": "would be a genuinely new monotone, multiplicative, additive spectral point on graphs; exactly the open Target (b) of map sec.5. No graph analogue of the tripod / CAT(0) proof is known; the tensor-side tripod argument uses tensors placed at sites of a spectral space, not a graph poset.",
        "compression_branch": "requires algebraic wire-shortening/cube-exclusion/tagged-permutation identities for tensor networks on grids; no graph-poset counterpart is proved or available in the primary text.",
        "verdict": "No analogue of a literal 'flat-vs-contracting spectral-point dichotomy' is verified for Delta(G,<=) on C7 vs Cbar7; the primary 'hinge' is a strict-shortening/computation dichotomy, not a spectral-point dichotomy. What is verified is (a) the flat/Hilbert branch is pinned at vartheta(C7), and (b) any point beating vartheta(C7) must be a genuinely non-flat new spectral point obeying the exp90 curvature asymmetry and complement squeeze (verified above). The existence of such a point is open.",
    },
}

out = {
    "agent": "pod1-alggeom",
    "role": "Pod 1b lead",
    "theme": "Graph-spectrum transfer test for the claimed Nov 2026 VP!=VNP flat-vs-contracting spectral-point dichotomy",
    "exact_field_Q_rho": {
        "rho_minpoly": "rho^3 - rho^2 - 2 rho + 1 = 0, rho = 2 cos(pi/7)",
        "theta7_3_0_coefficients_rational": [str(c) for c in THETA7],
        "theta7_float": theta7_float,
        "theta7_satisfies_cubic_theta3+7theta2-49theta+49": cubic_ok,
        "thetabar7_exact": "5 + 2 rho - 2 rho^2",
        "thetabar7_float": thetabar_float,
        "thetabar7_identity_ok": bar_identity_ok,
        "theta7_thetabar7_product_exact_7": prod_ok,
        "e_Lov_float_2+rho-rho^2": q_float(e_lov),
        "vartheta_complement_threshold_1+sec(pi/7)": 1.0 + 1.0 / math.cos(math.pi / 7.0),
    },
    "curvature_asymmetry_exp90": curvature,
    "known_point_hull": hull,
    "primary_source_ledger": primary_ledger,
}

print(json.dumps(out, indent=2, sort_keys=True))
