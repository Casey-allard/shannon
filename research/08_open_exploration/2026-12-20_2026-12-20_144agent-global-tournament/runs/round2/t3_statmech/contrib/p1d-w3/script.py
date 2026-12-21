#!/usr/bin/env python3
"""Round-2 T-3 (p1d-w3): signed-cancellation / fermionic / loop-series candidates for Theta(C7).

Deliverable script. Recomputes exact independence polynomials and adjacency spectra on
the 14 gate-v7 graphs, evaluates the nine retained signed-cancellation candidates,
reproduces the v7 gate checks, cross-checks the shared verifier's gate_result.json,
and records the parameter-scan kills and exact algebraic kills.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import r2common as C
import monomer_dimer as MD

GATE_VERSION_EXPECTED = "2026-12-20-v7"
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA7B = 7.0 / THETA7
SQRT5 = math.sqrt(5.0)
THETA_LOWER_LEAN = 3.258840066218353
STRICT = 1e-9
LOWER_EPS = 1e-14


def gate_failed_checks(v):
    """Reproduce checks/verify_candidate.py GATE_VERSION 2026-12-20-v7 (Species 2, 14 keys)."""
    fails = []
    anchors = (("C5_sq", 5.0), ("C7", THETA_LOWER_LEAN), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0),
               ("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0))
    for key, lb in anchors:
        if not (v[key] >= lb - LOWER_EPS):
            fails.append(f"gate0.known_lower_bound.{key}")
    for lo, hi in (("Cbar7", "C5"), ("C5", "C7"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
                   ("P6", "Kbar_3"), ("P6", "C7")):
        if not (v[lo] <= v[hi] + 1e-12):
            fails.append(f"gate0.monotonicity.{lo}_le_{hi}")
    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        if not (v[k] >= m - 1e-12):
            fails.append(f"gate1.validity.{k}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        if not (v[lhs] <= v[a] * v[b] + 1e-12):
            fails.append(f"gate1.submultiplicative.{lhs}")
    if not (v["C5"] >= SQRT5 - 1e-12):
        fails.append("gate2.C5")
    if not (v["C7"] < THETA7 - STRICT * max(1.0, abs(THETA7))):
        fails.append("gate3.C7_below_vartheta")
    if not (v["Cbar7"] > THETA7B + STRICT * max(1.0, abs(THETA7B))):
        fails.append("gate3.Cbar7_above_vartheta")
    if not (v["C7"] * v["Cbar7"] >= 7.0 - 1e-9):
        fails.append("complement_duality.C7_Cbar7")
    return fails


CANDIDATES = [
    ("signed_hc_negfugacity", "R2-P1D-W3-SIGNED-HC-NEG-T01086", {"t": 0.1086},
     lambda k: C.hardcore_complex(k, complex(-0.1086, 0.0))),
    ("signed_hc_complex", "R2-P1D-W3-SIGNED-HC-COMPLEX", {"r": 3.0, "theta": 0.3},
     lambda k: C.hardcore_complex(k, 3.0 * complex(math.cos(0.3), math.sin(0.3)))),
    ("det_mass_signed", "R2-P1D-W3-FERMION-DET-MASS", {"s": -2.0, "x": 1.4572},
     lambda k: C.det_mass(k, -2.0, 1.4572)),
    ("ihara_zeta_loop", "R2-P1D-W3-IHARA-ZETA-LOOP", {"t": 3.0, "u": 0.11351},
     lambda k: C.ihara_det(k, 3.0, 0.11351)),
    ("vertex_det_correction", "R2-P1D-W3-VERTEX-DET", {"s": 0.65, "alpha": -0.5},
     lambda k: C.vertex_det(k, 0.65, -0.5)),
    ("quadratic_spectral_det", "R2-P1D-W3-QUAD-SPECTRAL-DET", {"a": 0.5, "b": 0.6, "c": 0.2},
     lambda k: C.quadratic_det(k, 0.5, 0.6, 0.2)),
    ("matching_polynomial", "R2-P1D-W3-MATCHING-POLY", {"x": 2.96074},
     lambda k: C.matching_poly_log(k, 2.96074, MD)),
    ("signed_monomer_dimer", "R2-P1D-W3-SIGNED-MONOMER-DIMER", {"z": -0.8665, "beta": -1.05},
     lambda k: C.signed_monomer_dimer(k, -0.8665, -1.05, MD)),
    ("pfaffian_monomer_dimer", "R2-P1D-W3-PFAFFIAN-MONOMER-DIMER", {"s": -0.2462, "beta": 2.0},
     lambda k: C.NV[k] + 2.0 * C.pfaffian_logabs(k, -0.2462)),
]


def main():
    out = {
        "agent": "p1d-w3",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "round": "round2 / T-3 (ordered reactivation ORD-6)",
        "date": "2026-12-20",
        "gate_version_expected": GATE_VERSION_EXPECTED,
        "exact_graph_data": {
            "keys": list(C.KEYS),
            "independence_polynomials_low_to_high": C.POLYS,
            "n_vertices": C.NV,
            "n_edges": C.EDGES,
            "adjacency_spectra": {k: [round(x, 12) for x in C.SPECTRA[k]] for k in C.KEYS},
            "independence_polynomials_note": "exact integer coefficients; strong-product ones from exact transfer matrix, verified in Round 1 (C7^2 matches recorded prior vector; C5^2 matches independent recursion); P3,C4,P6,C9,Pet match direct subset enumeration.",
        },
        "prior_art": {
            "cycle30_seals": "research/01_spectral_and_upper_atlas/c7_new_math/cycle30/packing/cycle30_packing.md: raw Ihara/Bartholdi Mahler measure M^{1/N}=d-1, I_G(-1) cohomology, Chertkov-Chernyak loop-series truncations and Bethe/Ihara resummations were sealed (failing G1/G3/Rule#1 or odd-loop explosion).",
            "round1_kills": "p1d-w3 Round 1 killed F_HC(lambda) (no lambda passes submultiplicativity + Gate 3), theta-HC mixture, cluster truncation, Lee-Yang radius, Mayer virial; all v5-frozen.",
            "round2_new": "Normalized Kbar_m-anchored signed/fermionic functionals: complex/negative hard-core fugacity, fermionic determinant/characteristic polynomial, generalized Ihara zeta determinant, vertex+det correction, quadratic spectral determinant, matching polynomial (monomer-dimer), signed monomer-dimer, and Pfaffian duplicated-gadget monomer-dimer, all tested on the 14-key gate v7.",
            "closed_bucket_check": "None is a fixed-level Lasserre/Terwilliger SDP (Bucket 27), l2/Hilbert/PSD relaxation (3), field/submodular/fractional Haemers rank (2,16), degree-2 RLT/Shor LP (25), or scalar 3-tensor functor (14,24). Closest buckets: 28 (Lee-Yang / independence polynomial / matching), 3 and 10 (spectral/fermionic), 1 (nonnegative packing). Closed assumption broken: positivity of the hard-core free energy / PSD/Hermitian spectral bounds; these are signed determinant/Pfaffian/alternating series.",
        },
        "v7_anchor_algebra": {
            "forced_equalities": "All normalized candidates here satisfy phi(Kbar_m)=m exactly. The v7 gate requires phi(P3)>=2, phi(C4)>=2, phi(P6)>=3 together with monotonicity phi(P3)<=phi(Kbar_2)=2, phi(C4)<=2, phi(P6)<=phi(Kbar_3)=3, hence phi(P3)=2, phi(C4)=2, phi(P6)=3 exactly (within 1e-12).",
            "negative_real_fugacity": "For phi_t(G)=ln|I_G(-t)|/ln|1-t| with 0<t<1, phi_t(P3)=2 forces |1-3t+t^2|=(1-t)^2, whose only root in (0,1) is t=1/2 (other roots t=0,2). At t=1/2, I_{C4}(-1/2)=1-2+1/2=-1/2 so phi(C4)=ln(1/2)/ln(1/2)=1 != 2. Hence no negative real fugacity satisfies the v7 anchors P3=C4=2.",
            "matching_polynomial": "mu_{P3}(x)=x^3-2x, mu_{C4}(x)=x^4-4x^2+2. For x>1, phi(P3)=ln|x^3-2x|/ln x = 2 forces |x^3-2x|=x^2: the only solution in (1,inf) is x=2 (from x^3-2x=+x^2 -> x=2). At x=2, mu_{C4}(2)=16-16+2=2 so phi(C4)=ln 2/ln 2=1 != 2. Hence no x>1 satisfies the v7 anchors P3=C4=2 for the matching polynomial family.",
            "signed_monomer_dimer_exact_anchor_point": "phi(G)=|V|+beta ln|M_G(z)|. Requiring phi(P3)=2, phi(C4)=2, phi(P6)=3 gives beta ln|1+2z|=-1, beta ln|1+4z+2z^2|=-2, beta ln|1+5z+6z^2+z^3|=-3. The first two imply |1+4z+2z^2|=(1+2z)^2, i.e. z in {0,-1/3,-1}. z=0 is singular (ln 0); z=-1 gives 1+2z=-1 (|.|=1, beta infinite); z=-1/3 gives beta=1/ln3 and indeed P3=2,C4=2,P6=3 exactly (M_{P3}=1/3, |M_{C4}|=1/9, |M_{P6}|=1/27). However M_{C9}(-1/3)=1-3+3-30/27+9/81=0 EXACTLY (Fraction check below), so phi(C9)=-infinity: the unique anchor point is singular on C9 and cannot pass the finite-value v7 gate.",
            "signed_monomer_dimer_C9_zero_exact": str(sum(Fraction(c) * Fraction(-1, 3) ** k for k, c in enumerate([1, 9, 27, 30, 9]))),
        },
        "scan_kills": {
            "note": "Recorded outputs of the exploratory parameter scans in this directory (scan_targeted.py/out, scan_targeted.out; matching_scan.py/out; pfaffian_scan.py/out; pool_search.py/out). 'zero_fails' counts exact v6/v7 gate passes; 'only_C7_fail_min_C7' is the smallest C7 among grid points passing every non-C7 check (v6 scan before the v7 monotonicity additions; the corresponding v7 failure sets are in candidate_summary).",
            "families": {
                "fermionic_det_mass_ln|det(xI-sA)|/ln x": {"grid_points": 72000, "zero_fails": 0, "only_C7_fail_count": 22, "only_C7_fail_min_C7": 10.205666, "at": "s=-3.0, x=2.05964"},
                "generalized_Ihara_zeta": {"grid_points": 18000, "zero_fails": 0, "only_C7_fail_count": 1, "only_C7_fail_min_C7": 4.698875, "at": "t=3.0, u=0.11351"},
                "vertex_count_plus_det": {"grid_points": 6000, "zero_fails": 0, "only_C7_fail_count": 0, "note": "near-theta point s=0.3, alpha=5 gives C7=3.316953<theta but Cbar7=0.065563 and many anchor/duality failures"},
                "quadratic_spectral_det": {"grid_points": 220, "zero_fails": 0, "only_C7_fail_count": 1, "only_C7_fail_min_C7": 8.893678, "at": "a=0.5,b=0.6,c=0.2"},
                "matching_polynomial": {"grid_points": 1800, "zero_fails": 0, "only_C7_fail_count": 0, "best_fewest_fails": 2, "at": "x=2.96074 (C7=6.092085, Cbar7=2.875944, C5=4.351561)", "fails_v6": ["gate1.submultiplicative.C7_x_Cbar7", "gate3.C7_below_vartheta"]},
                "signed_monomer_dimer": {"grid_points": 38640, "zero_fails": 0, "only_C7_fail_count": 1733, "only_C7_fail_min_C7": 7.120174, "at": "z=-0.8665, beta=-1.05"},
                "pfaffian_duplicated_gadget": {"grid_points": 10668, "zero_fails": 0, "only_C7_fail_count": 274, "only_C7_fail_min_C7": 6.062231, "at": "s=-0.2462, beta=2.0"},
                "complex_fugacity_independence_poly": {"grid_points": 7920, "zero_fails": 0, "signed_best_v7_fails": 5, "at": "r=3.0, theta=0.3 rad"},
                "negative_fugacity_independence_poly": {"grid_points": 400, "zero_fails": 0, "best_v7_fails": 5, "at": "t=0.1086"},
                "geometric_mixtures_theta^...F_HC^a H^b": {"H_pool_size": 287, "weight_grid": "a in 10 values, b in 16 values", "total_weight_points": 287 * 160, "hits_zero_fails": 0, "near_le1_fail": 0},
            },
        },
        "candidate_summary": {},
        "conclusion": {
            "survivors": [],
            "killed": "All nine retained signed-cancellation candidates are killed under gate v7 (exit 2, passed:false); no parameter point in any explored signed/fermionic/matching/Pfaffian family passed gate v7, and the geometric F_HC mixtures gave zero hits.",
            "precise_falsifiers": [
                "v7 forces P3=C4=2 and P6=3 exactly for every normalized (Kbar_m=m) functional; the negative-real-fugacity and matching-polynomial families have no anchor-satisfying parameter (exact algebra above).",
                "The signed monomer-dimer family has a unique anchor-satisfying point z=-1/3, beta=1/ln3, which is singular on C9 (M_{C9}(-1/3)=0 exactly); no finite v7 candidate exists in that family.",
                "Fermionic determinant / Ihara / quadratic spectral determinant families: every grid point that passes all non-C7 checks in the v6 scan still has C7 >= 4.6989 (Ihara) or C7 >= 8.89 (quadratic) or C7 >= 10.2 (det mass), far above theta(C7)=3.3176672073940954, and all fail the v7 P3/C4/P6 monotonicity anchors.",
                "At the retained v7 candidate points, all families violate the new v7 monotonicity anchors P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3 (anchors force equality to alpha) in addition to Gate-3 C7 above theta except matching polynomial (which also violates C7 x Cbar7 submultiplicativity).",
            ],
        },
    }

    # candidates: recompute values, gate reproduction, cross-check shared gate_result.json
    for dirname, cid, params, fn in CANDIDATES:
        values = {k: float(fn(k)) for k in C.KEYS}
        fails = gate_failed_checks(values)
        d = os.path.join(HERE, "candidates", dirname)
        with open(os.path.join(d, "gate_result.json"), encoding="utf-8") as f:
            gr = json.load(f)
        with open(os.path.join(d, "output.json"), encoding="utf-8") as f:
            co = json.load(f)
        out["candidate_summary"][dirname] = {
            "candidate_id": cid,
            "params": params,
            "values": values,
            "reproduced_failed_checks": fails,
            "gate_result_version": gr.get("gate_version"),
            "gate_result_passed": gr.get("passed"),
            "gate_result_failed_checks": gr.get("failed_checks"),
            "gate_result_runtime_seconds": gr.get("run", {}).get("runtime_seconds"),
            "reproduction_matches_gate": fails == gr.get("failed_checks"),
            "values_match_output_json": all(abs(values[k] - co["values"][k]) <= 1e-12 for k in C.KEYS),
        }

    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
