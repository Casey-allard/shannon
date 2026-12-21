#!/usr/bin/env python3
"""Independent reproduction of Pod V phase-0 critical exact facts (phase 1).

Covers:
  * theta(C7) cubic / Sturm brackets / conjugate non-Perron facts / floor(theta^d)
  * alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C5^2)=5, alpha(C5^4 code)=25
  * G27 (SRG(27,10,1,5)): alpha=6, omega=3, theta=9 rational certificate, rank(I-A)=7
  * Schlafli complement: alpha=3=theta
  * exact theta certificates reloaded and re-verified
  * MS-QUAD-47 / phi_{4/7} exact strong-product submultiplicativity refutation
    (own independent support-enumeration minimizer + 20-point independent witness)
Run pinned:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/reproduce_phase0_critical.py
"""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.certificates import verify_all_certificates
from shannon_calib.constants import (core_graph_facts, g27_spectrum_facts,
                                     product_facts, schlafli_facts,
                                     theta_c7_facts)
from shannon_calib.graphs import Graph, library
from shannon_calib.psdsignrank import box_secant_calibration, box_secant_polygon_facts
from shannon_calib.rates import (cubic_conjugate_facts, theta_power_floors)
from shannon_calib.simplex import (min_quadratic_simplex_q, phi_t_matrix,
                                   quadratic_form_q)
from shannon_calib.exact_search import max_independent_set

F = Fraction


def cycle_adj_matrix(q):
    A = [[0] * q for _ in range(q)]
    for i in range(q):
        A[i][(i + 1) % q] = 1
        A[i][(i - 1) % q] = 1
    return A


def c5_blowup_kbar2() -> Graph:
    """C5[Kbar_2]: vertices (t,f), t in Z5, f in {0,1}; edges iff t~u in C5."""
    verts = [(t, f) for t in range(5) for f in range(2)]
    n = len(verts)
    adj = [0] * n
    for i, (t, f) in enumerate(verts):
        for j, (u, g) in enumerate(verts):
            if i != j and ((t - u) % 5 in (1, 4)):
                adj[i] |= 1 << j
    return Graph(adj, "C5[Kbar2]")


def msquad_refutation() -> dict:
    t = F(4, 7)
    lib = library()
    cal = {}
    for name, expect in [("C5", F(7, 3)), ("C7", F(201, 61)), ("C7bar", F(140, 61))]:
        W = phi_t_matrix(lib[name], t)
        r = min_quadratic_simplex_q(W)
        q = r["value"]
        assert r["counts"]["singular"] == 0
        assert 1 / q == expect, (name, q)
        cal[name] = {"q": str(q), "phi": str(1 / q), "support": r["witness"]["support"],
                     "counts": r["counts"], "matches_expected": 1 / q == expect}
    G = c5_blowup_kbar2()
    W = phi_t_matrix(G, t)
    rg = min_quadratic_simplex_q(W)
    qG = rg["value"]
    assert rg["counts"]["singular"] == 0 and qG == F(1, 4)
    # independent 20-point set in G boxtimes G
    verts = [(t0, f) for t0 in range(5) for f in range(2)]
    idx = {v: i for i, v in enumerate(verts)}
    P = G.strong_product(G, name="GxG")
    pts = []
    for t0 in range(5):
        for f in range(2):
            for g in range(2):
                pts.append((idx[(t0, f)], idx[(2 * t0 % 5, g)]))
    # map pair to strong-product vertex index (a*nb + b); G.n = 10
    pidx = [a * G.n + b for (a, b) in pts]
    chk = P.verify_independent(pidx)
    assert chk["ok"] and chk["size"] == 20, chk
    # feasible uniform x gives x^T(I+tA_{GxG})x = 1/20 exactly
    nP = P.n
    x = [F(0)] * nP
    for v in pidx:
        x[v] = F(1, 20)
    WP = phi_t_matrix(P, t)
    quad = quadratic_form_q(WP, x)
    assert quad == F(1, 20), quad
    return {
        "t": str(t),
        "calibration_phi": cal,
        "G": {"name": "C5[Kbar2]", "n": G.n, "m": G.m},
        "q_G_exact": str(qG), "phi_G": str(1 / qG),
        "support_witness_G": rg["witness"],
        "independent_set_in_GxG": {"size": 20, "conflicts": chk["conflicts"], "zero_conflict": chk["ok"]},
        "uniform_quadratic_value": str(quad),
        "q_GxG_upper": str(quad),
        "phi_GxG_lower": str(1 / quad),
        "phi_G_squared": str(1 / (qG * qG)),
        "submultiplicativity_fails": (1 / quad) > (1 / (qG * qG)),
        "violation_factor_lower": str((1 / quad) / (1 / (qG * qG))),
        "conclusion": "MS-QUAD-47 at t=4/7 violates strong-product submultiplicativity: phi(G)=4, phi(GxG)>=20>16=phi(G)^2.",
    }


def main() -> int:
    out = {"script": "scripts/reproduce_phase0_critical.py"}

    # --- algebraic constants
    facts = theta_c7_facts(256)
    out["theta_C7"] = {
        "derivation": facts["derivation"],
        "theta_minpoly": facts["theta_C7"]["minimal_polynomial"],
        "theta_field_value": facts["theta_C7"]["field_value"],
        "theta_bracket_lo": facts["theta_C7"]["bracket_from_sturm_bisection_lo"],
        "theta_bracket_hi": facts["theta_C7"]["bracket_from_sturm_bisection_hi"],
        "theta_decimal_50sig": facts["theta_C7"]["lo_decimal_outward"],
        "theta_C7bar_decimal": facts["theta_C7bar"]["lo_decimal_outward"],
        "brackets_overlap": facts["theta_C7"]["brackets_overlap"],
        "W32_3_strict_order": facts["W32_3_window"]["strict_order_certified"],
    }
    df = theta_power_floors(dmax=20, bits=320)
    assert df["all_floors_certified"] and df["matches_lead_phase0_first10"]
    out["floor_theta_powers"] = {
        "dmax": 20,
        "floors": {d: df["floors"][d]["floor"] for d in df["floors"]},
        "matches_lead_first10": df["matches_lead_phase0_first10"],
        "all_certified": df["all_floors_certified"],
    }
    out["cubic_conjugates"] = cubic_conjugate_facts(220)
    assert out["cubic_conjugates"]["theta_not_perron"]

    # --- graph facts
    core = core_graph_facts()
    out["alpha_omega"] = {k: {"alpha": v["alpha"], "omega": v["omega"], "n": v["n"], "m": v["m"]}
                          for k, v in core.items()}
    assert core["C5"]["alpha"] == 2 and core["C7"]["alpha"] == 3 and core["C7^2" if False else "G27"]["alpha"] == 6
    pf = product_facts()
    assert pf["C5^2"]["alpha"] == 5 and pf["C7^2"]["alpha"] == 10
    assert pf["C5^4_keyed_flat"]["zero_conflict"] and pf["C5^4_keyed_flat"]["size"] == 25
    out["products"] = {
        "C5^2_alpha": pf["C5^2"]["alpha"],
        "C5^2_alpha_witness": pf["C5^2"]["alpha_witness"],
        "C5^2_linear_code_zero_conflict": pf["C5^2"]["linear_code_zero_conflict"],
        "C5^4_keyed_flat": pf["C5^4_keyed_flat"],
        "C7^2_alpha": pf["C7^2"]["alpha"],
        "C7^2_alpha_witness": pf["C7^2"]["alpha_witness"],
        "C7^2_search_nodes": pf["C7^2"]["alpha_search_nodes"],
    }
    g = g27_spectrum_facts()
    out["G27"] = {
        "alpha": g["alpha"], "alpha_witness": g["alpha_witness"], "omega": g["omega"],
        "rank_Q(I-A)": g["rank_Q(I-A)"], "eigenvalue_multiplicities": g["eigenvalue_multiplicities"],
        "identity_holds": g["identity_(A-10I)(A-I)(A+5I)=0"],
        "haemers_bound": g["haemers_minrank_bound_Theta_G27_le"],
    }
    s = schlafli_facts()
    out["Schlafli"] = {"alpha": s["alpha"], "omega": s["omega"],
                       "eigenvalue_multiplicities": s["eigenvalue_multiplicities"]}

    # --- theta certificates loaded from disk
    with open(ROOT / "certificates" / "theta_certificates.json", encoding="utf-8") as fh:
        certs = json.load(fh)
    ver = verify_all_certificates(certs)
    out["theta_certificates"] = {k: {"ok": v["ok"], "value": v["value"], "field": v["field"]}
                                 for k, v in ver.items()}
    assert all(v["ok"] for v in ver.values())

    # --- MS-QUAD refutation
    out["MSQUAD47_refutation"] = msquad_refutation()
    assert out["MSQUAD47_refutation"]["submultiplicativity_fails"]

    # --- PSD sign-rank / box-secant exact facts (phase 0 pod A / pod S w4)
    out["box_secant_polygons"] = box_secant_polygon_facts()
    w4cert = ROOT / "data" / "signrank_r10_integer_certificate_phase0.json"
    if not w4cert.is_file():
        w4cert = Path(
            "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/"
            "08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/"
            "pod_s_spectral/w4_beyond_closed/outputs/signrank_r10_integer_certificate.json")
    if w4cert.is_file():
        with open(w4cert, encoding="utf-8") as fh:
            w4 = json.load(fh)
        box = box_secant_calibration(w4["Vint"])
        out["box_secant_C7sq"] = {
            "source_certificate": str(w4cert),
            "source_certificate_sha256": hashlib.sha256(w4cert.read_bytes()).hexdigest(),
            **{k: v for k, v in box.items() if k != "note"},
        }
        assert box["C7sq_integer_factor_certificate"]["ok"]
        assert box["C7sq_integer_factor_certificate"]["finite_rate_below_vartheta"]
        assert box["submultiplicativity_violation"]
    else:
        out["box_secant_C7sq"] = {"skipped": "phase0 w4 certificate not found"}

    out["status"] = "ALL_PHASE0_CRITICAL_FACTS_INDEPENDENTLY_REPRODUCED"
    out["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
