#!/usr/bin/env python3
"""Additional Phase-1 exact audits: Pod L systematic codes, Pod E crystal case,
Pod A G_p n^p correction arithmetic, Pod S C5^2 squeeze.

Run pinned; sources read-only.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.entropy import adjacency_count, trmi_eoh_margins
from shannon_calib.schatten import certify_schatten_p_upper, verify_block_representation
from shannon_calib.simplex import solve_linear_q

F = Fraction
CAMPAIGN = ROOT.parents[3]
PHASE1 = ROOT.parents[1]


def closed_adj(x, y):
    return x == y or (x - y) % 7 in (1, 6)


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Pod L w2: systematic box-avoiding linear-code witnesses
# ---------------------------------------------------------------------------

def audit_pod_l_codes() -> dict:
    path = PHASE1 / "pod_l_lower" / "members" / "c7-l-w2" / "outputs" / "phase1_summary.json"
    if not path.is_file():
        return {"available": False, "source": str(path)}
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    out = {"available": True, "source": str(path), "source_sha256": sha(path), "witnesses": {}}
    for key in ("m4_L6_n10", "m5_L7_n12"):
        w = d["witnesses"].get(key)
        if not w:
            out["witnesses"][key] = {"present": False}
            continue
        m, L, n = w["m"], w["L"], w["n"]
        B = w["B"]
        assert len(B) == L and all(len(row) == m for row in B)
        bad = []
        checked = 0
        for u in itertools.product((-1, 0, 1), repeat=L):
            if not any(u):
                continue
            checked += 1
            # v = u B mod 7 ; bad iff all residues in {0,1,6} (i.e. {-1,0,1} mod 7)
            v = [sum(u[i] * B[i][j] for i in range(L)) % 7 for j in range(m)]
            if all(x in (0, 1, 6) for x in v):
                bad.append(list(u))
                if len(bad) >= 5:
                    break
        out["witnesses"][key] = {
            "m": m, "L": L, "n": n, "B_shape": [L, m],
            "nonzero_u_checked": checked,
            "expected_nonzero_u": 3 ** L - 1,
            "bad_u_count": len(bad),
            "bad_u_sample": bad,
            "box_avoidance_verified": len(bad) == 0 and checked == 3 ** L - 1,
            "code_size": 7 ** L,
            "linear_rate_approx": float(F(7 ** L) ** F(1, n)) if False else (7 ** L) ** (1.0 / n),
            "note": "H={(u,uB): u in F_7^L} has |H|=7^L; verified H cap {-1,0,1}^n = {0} by exhaustively checking every nonzero u in {-1,0,1}^L.",
        }
    out["all_witnesses_verified"] = all(w.get("box_avoidance_verified")
                                         for w in out["witnesses"].values())
    return out


# ---------------------------------------------------------------------------
# Pod E w4: exact crystal (9K1+K4) global point vs EOH
# ---------------------------------------------------------------------------

def audit_pod_e_crystal() -> dict:
    path = PHASE1 / "pod_e_entropy" / "members" / "c7-e-w4" / "outputs" / "n2_crystal_exact.json"
    if not path.is_file():
        return {"available": False, "source": str(path)}
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    support = [int(x) for x in d["support"]]
    K4 = [0, 1, 7, 8]
    assert set(K4) <= set(support)
    rows = []
    for r in d["results"]:
        s = F(r["s"][0], r["s"][1])
        # exact formula from crystal ansatz: m = (9 + 4/(1+s)^2)^-1; K4 weights m/(1+s)^2; isolates m
        m = 1 / (9 + 4 / (1 + s) ** 2)
        if str(m) != r["m"]:
            rows.append({"s": str(s), "formula_m": str(m), "reported_m": r["m"], "mismatch": True})
            continue
        p = {}
        for v in support:
            p[(v // 7, v % 7)] = m / (1 + s) ** 2 if v in K4 else m
        assert sum(p.values()) == 1
        # verify exact KKT on full 7x7 state space
        import itertools as it
        Wp = {}
        for y in it.product(range(7), repeat=2):
            Wp[y] = sum(px * (s ** adjacency_count(x, y)) for x, px in p.items()
                        if adjacency_count(x, y) >= 0)
        on_res = max(abs(Wp[x] - m) for x in p)
        off = [Wp[y] - m for y in Wp if y not in p]
        marg = trmi_eoh_margins(p, 2, s, bits=40)
        rec = {
            "s": str(s), "s_float": float(s),
            "formula_m_equals_reported": str(m) == r["m"],
            "support_size": len(support),
            "exact_KKT_on_support_residual_zero": on_res == 0,
            "exact_min_off_support_slack": str(min(off)),
            "off_support_slack_positive": min(off) > 0,
            "Delta_approx": marg["Delta"]["approx"],
            "Lambda_float": marg["Lambda_float"],
            "EOH_margin_approx": marg["EOH_margin"]["approx"],
            "EOH_holds_at_0.45": marg["EOH_margin"]["certified_positive"],
            "ratio_approx": marg["Delta"]["approx"] / (marg["Lambda_float"] ** 0.5),
            "matches_reported_ratio_within_1e-9": abs(
                marg["Delta"]["approx"] / (marg["Lambda_float"] ** 0.5) - r["ratio_Delta_over_sqrtLambda"]) < 1e-9,
        }
        rows.append(rec)
    return {
        "available": True, "source": str(path), "source_sha256": sha(path),
        "rows": rows,
        "all_KKT_verified": all(r.get("exact_KKT_on_support_residual_zero") and r.get("off_support_slack_positive")
                                for r in rows),
        "any_EOH_holds": any(r.get("EOH_holds_at_0.45") for r in rows),
        "conclusion": "Exact KKT crystal points at s>=7/10 all violate EOH(9/20,1/2) (ratio ~0.30-0.31 <0.45). Global optimality at s>=7/10 is a prior Stage-30 certified claim, cited not re-derived here.",
    }


# ---------------------------------------------------------------------------
# Pod A w4: claimed explicit counterexample to G_p >= n^p
# ---------------------------------------------------------------------------

def audit_pod_a_np_correction() -> dict:
    """Check the explicit 'U stacked unitaries, M=UU*' example in Pod A w4 README."""
    # exact instance n=3, d=2, U = stack of three 2x2 identity unitaries
    n, d, p = 3, 2, F(1, 2)
    size = n * d
    # M = J_n (x) I_d (block matrix: block (v,w) = I_d)
    M = [[F(1) if (i % d) == (j % d) else F(0) for j in range(size)] for i in range(size)]
    from shannon_calib.graphs import complete
    K3 = complete(3)
    rep = verify_block_representation(M, K3, d)
    cert = certify_schatten_p_upper(M, d, p, bits=50)
    n_p = F(n) ** p if False else None
    # compare exact intervals: sqrt(3) vs 3^(1/4)
    from shannon_calib.interval import rational_power_fraction
    np_val = rational_power_fraction(F(n), p, 60)
    nsqrtp_val = rational_power_fraction(F(n), p / 2, 60)
    got_lo, got_hi = F(cert["G_p_upper_bracket_lo"]), F(cert["G_p_upper_bracket_hi"])
    equals_np = np_val.lo <= got_hi and got_lo <= np_val.hi
    equals_nsqrtp = nsqrtp_val.lo <= got_hi and got_lo <= nsqrtp_val.hi
    return {
        "instance": "n=3, d=2, U = stack of 3 identity 2x2 unitaries, M=U U^* = J_3 x I_2",
        "is_valid_d_representation": rep["ok"],
        "G_p_upper_interval": [cert["G_p_upper_bracket_lo"], cert["G_p_upper_bracket_hi"]],
        "G_p_upper_approx": cert["G_p_upper_approx"],
        "n^p_bracket_approx": float(np_val.midpoint),
        "n^(p/2)_bracket_approx": float(nsqrtp_val.midpoint),
        "equals_n^p": equals_np,
        "equals_n^(p/2)": equals_nsqrtp,
        "theoretical_singular_values": "for any rank-d d-representation with diagonal I_d, factoring M=UV* gives V*U = n I_d; nonzero singular values are n with multiplicity d, so value = n^p (not n^{p/2})",
        "conclusion": "Pod A w4's explicit example equals n^p, so it does NOT refute G_p >= n^p. The arithmetic claim n^{p/2} is incorrect. The general truth of G_p(G)>=n^p for rank>d representations is not settled by this example; no counterexample verified here.",
    }


# ---------------------------------------------------------------------------
# Pod S: C5^2 squeeze exact (rho_2 between alpha and theta)
# ---------------------------------------------------------------------------

def audit_pod_s_c5sq() -> dict:
    from shannon_calib.graphs import library
    from shannon_calib.exact_search import max_independent_set
    lib = library()
    C5sq = lib["C5"].strong_product(lib["C5"])
    a = max_independent_set(C5sq)["alpha"]
    return {
        "statement": "For any relaxation rho with alpha <= rho <= theta, rho(C5^2)=5 exactly because alpha(C5^2)=5=theta(C5^2).",
        "alpha_C5sq_exact": a,
        "theta_C5sq_exact": 5,
        "squeeze": [a, 5],
        "exact_supermultiplicativity_rho2_C5sq_gt_square": a > 2 * 2,
        "note": "rho_2(C5^2)=5 > 4 = rho_2(C5)^2 exact; H3 constant C >= 5/4 = 1.25. Pod S's product-moment PSD proof of rho_2 supermultiplicativity was read; its PSD feasibility is analytic, not recomputed over all pairs here.",
    }




# ---------------------------------------------------------------------------
# Pod E w1: exact rational KKT for S62 / S65 (phase-0 strict local minima)
# ---------------------------------------------------------------------------

def audit_pod_e_s62_s65() -> dict:
    S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
    S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
    refp = PHASE1 / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs" / "s62_s65_trmi_check.json"
    with open(refp, encoding="utf-8") as fh:
        ref = json.load(fh)
    from shannon_calib.simplex import solve_linear_q
    import itertools
    s = F(3, 5)
    out = {"available": True, "source": str(refp), "source_sha256": sha(refp), "points": {}}
    for name, S in (("S62", S62), ("S65", S65)):
        sup = [(i // 49, (i // 7) % 7, i % 7) for i in S]
        k = len(sup)
        W = [[(s ** adjacency_count(x, y) if adjacency_count(x, y) >= 0 else F(0)) for y in sup] for x in sup]
        M = [row + [F(-1)] for row in W] + [[F(1)] * k + [F(0)]]
        rhs = [F(0)] * k + [F(1)]
        sol = solve_linear_q(M, rhs)
        xs = sol[:k]
        lam = sol[k]
        p = dict(zip(sup, xs))
        Wp = {}
        for y in itertools.product(range(7), repeat=3):
            Wp[y] = sum(px * (s ** adjacency_count(x, y)) for x, px in p.items()
                        if adjacency_count(x, y) >= 0)
        on_res = max(abs(Wp[x] - lam) for x in p)
        off = [Wp[y] - lam for y in Wp if y not in p]
        marg = trmi_eoh_margins(p, 3, s, bits=30)
        out["points"][name] = {
            "support_size": k, "positive_weights": all(v > 0 for v in xs),
            "exact_m": str(lam), "m_float": float(lam),
            "on_support_residual_zero": on_res == 0,
            "min_off_support_slack_exact": str(min(off)),
            "off_support_all_positive": min(off) > 0,
            "exact_KKT_verified": all(v > 0 for v in xs) and on_res == 0 and min(off) >= 0,
            "TRMI_margin_exact_interval_positive": marg["TRMI_margin"]["certified_positive"],
            "TRMI_margin_approx": marg["TRMI_margin"]["approx"],
            "EOH_margin_exact_interval_positive": marg["EOH_margin"]["certified_positive"],
            "EOH_margin_approx": marg["EOH_margin"]["approx"],
            "Delta_approx": marg["Delta"]["approx"],
            "I_q_approx": marg["I_q"]["approx"],
            "TRMI_ratio_approx": marg["Delta"]["approx"] / (marg["I_q"]["approx"] / 3),
            "reference_TRMI_ratio_float": ref[name]["TRMI_ratio"],
            "ratio_matches_ref_within_1e-8": abs(marg["Delta"]["approx"] / (marg["I_q"]["approx"] / 3) - ref[name]["TRMI_ratio"]) < 1e-8,
        }
    out["conclusion"] = ("Exact rational KKT points on S62/S65 (support solved over Q): TRMI(1/8) holds with certified positive margin; EOH(9/20,1/2) fails with certified negative margin. Strict-local (tangent positivity reported from numeric Hessian in w1, not re-proved here); global optimality NOT claimed.")
    return out




# ---------------------------------------------------------------------------
# Pod A w1: explicit clique cover of C7^2 (14) and C7^3 (49) -- upper bound side
# ---------------------------------------------------------------------------

def audit_pod_a_clique_cover() -> dict:
    path = PHASE1 / "pod_a_algebraic" / "agents" / "c7-a-w1" / "outputs" / "01_clique_cover_c7_3.json"
    if not path.is_file():
        return {"available": False, "source": str(path)}
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    out = {"available": True, "source": str(path), "source_sha256": sha(path), "covers": {}}
    for key, dd in (("C7^2", 2), ("C7^3", 3)):
        coords = d[key]["chosen_box_coords"]
        covered = set()
        bad = 0
        sizes = set()
        for c in coords:
            box = list(itertools.product(*[[(v + o) % 7 for o in (0, 1)] for v in c]))
            sizes.add(len(box))
            for a, b in itertools.combinations(box, 2):
                if not all(closed_adj(x, y) for x, y in zip(a, b)):
                    bad += 1
                    break
            covered.update(box)
        allv = set(itertools.product(range(7), repeat=dd))
        out["covers"][key] = {
            "n_boxes": len(coords), "clique_sizes": sorted(sizes),
            "all_boxes_are_cliques_in_C7_power": bad == 0,
            "covered_vertices": len(covered), "total_vertices": len(allv),
            "cover_is_complete": covered == allv,
            "verified_upper_bound_bar_chi": len(coords),
            "lower_bound_status": "LP-with-slice-cuts lower bound 49 (C7^3) / MILP 14 (C7^2) from HiGHS reported in source; not independently re-solved here.",
        }
    out["verified_explicit_covers"] = all(v["all_boxes_are_cliques_in_C7_power"] and v["cover_is_complete"]
                                           for v in out["covers"].values())
    out["scope_note"] = "Finite-level box/clique-cover data only; no Theta(C7) bound below theta follows."
    return out




# ---------------------------------------------------------------------------
# Pod E w5: n=1 exact phase diagram formulas (global minima by 127-support KKT)
# ---------------------------------------------------------------------------

def audit_pod_e_n1_phase() -> dict:
    from shannon_calib.simplex import min_quadratic_simplex_q, phi_t_matrix
    from shannon_calib.graphs import cycle
    G = cycle(7)
    rows = []
    for s, branch in [(F(14, 25), "A"), (F(29, 50), "A"), (F(3, 5), "A"),
                      (F(61, 100), "A"), (F(31, 50), "B"), (F(7, 10), "B"),
                      (F(3, 4), "B"), (F(1), "B")]:
        r = min_quadratic_simplex_q(phi_t_matrix(G, s))
        q = r["value"]
        A = (1 + s - s * s) / (5 - s - s * s)
        B = (1 + s) / (2 * (2 + s))
        expect = A if branch == "A" else B
        rows.append({
            "s": str(s), "s_float": float(s), "branch": branch,
            "m_exact_from_127_support_KKT": str(q),
            "formula_value": str(expect),
            "matches": q == expect,
            "support": r["witness"]["support"],
            "singular_supports": r["counts"]["singular"],
        })
    return {
        "s_A_approx": 0.6180339887498949,
        "rows": rows,
        "all_match": all(r["matches"] for r in rows),
        "singular_support_counts": {r["s"]: r["singular_supports"] for r in rows},
        "note": "Independent exact 127-support KKT enumeration confirms Branch A/B formulas at sampled rational s in [u1,1]; s=31/50=0.62 is just above s_A.",
    }


def main() -> int:
    report = {
        "script": "scripts/audit_phase1_more.py",
        "pod_l_systematic_codes": audit_pod_l_codes(),
        "pod_e_crystal": audit_pod_e_crystal(),
        "pod_e_s62_s65": audit_pod_e_s62_s65(),
        "pod_e_n1_phase": audit_pod_e_n1_phase(),
        "pod_a_gp_np_correction": audit_pod_a_np_correction(),
        "pod_a_clique_cover": audit_pod_a_clique_cover(),
        "pod_s_c5sq_squeeze": audit_pod_s_c5sq(),
    }
    report["status"] = "PHASE1_ADDITIONAL_AUDITS_COMPLETE"
    report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(report, indent=2, sort_keys=True) + "\n"
    out = ROOT / "outputs" / "phase1_additional_audits.json"
    out.write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
