#!/usr/bin/env python3
"""p2-w06 / hom_invariants: homomorphism-count, flag-density and looped-hom
multiplicative invariants as asymmetric upper bounds for Theta(C7).

Outputs every exact number used in README.md / submission.json.  Run with
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
All homomorphism counts are exact integers; monomial values are exact rationals
rendered to float only at output.  Helper modules and caches live in this same
directory (search_monomials.py builds q_cache.pkl when absent).
"""
from __future__ import annotations
import json, math, pickle
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
import search_monomials as sm

# ---------- graph definitions ----------
C5 = sm.cycle_masks(5)
C7 = sm.cycle_masks(7)
C7c = sm.complement_masks(C7)

def path_masks(n):
    m = [0] * n
    for i in range(n - 1):
        m[i] |= 1 << (i + 1); m[i + 1] |= 1 << i
    return tuple(m)

def petersen_masks():
    m = [0] * 10; edges = []
    for i in range(5):
        edges += [(i, (i + 1) % 5), (5 + i, 5 + (i + 2) % 5), (i, 5 + i)]
    for i, j in edges:
        m[i] |= 1 << j; m[j] |= 1 << i
    return tuple(m)

V5_GATES = {
    "Kbar_2": sm.empty_masks(2), "Kbar_3": sm.empty_masks(3), "Kbar_4": sm.empty_masks(4),
    "P3": path_masks(3), "C4": sm.cycle_masks(4), "P6": path_masks(6),
    "C9": sm.cycle_masks(9), "Pet": petersen_masks(),
    "C5": C5, "C7": C7, "Cbar7": C7c,
    "C5_sq": sm.strong_masks(C5, C5),
    "C7_sq": sm.strong_masks(C7, C7),
    "C7_x_Cbar7": sm.strong_masks(C7, C7c),
}
ALPHA = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 2, "C4": 2, "P6": 3,
         "C9": 4, "Pet": 4, "C5": 2, "C7": 3, "Cbar7": 2,
         "C5_sq": 5, "C7_sq": 10, "C7_x_Cbar7": 7}

# connected unlabeled T on 2..5 vertices (30 graphs), canonical keyed
G5 = sm.all_unlabeled_up_to(5)
conn = {c: m for c, m in G5.items() if sm.is_connected(m) and c[0] >= 2}
TKEYS = sorted(conn.keys(), key=lambda c: (c[0], c[1]))
TMASKS = [conn[c] for c in TKEYS]
NT = len(TKEYS)

# v6-gate-passing exponent vector (candidate P2-W06-LOOPED-HOM-MONOMIAL-V6-04)
B_V6 = {
    (2, 2): -1, (3, 6): -4, (3, 38): -4, (4, 14): 4, (4, 74): -4,
    (4, 78): 4, (4, 204): -4, (4, 206): -4, (4, 2254): -4, (5, 30): 4,
    (5, 154): 4, (5, 158): 2, (5, 404): -4, (5, 406): -3, (5, 412): -4,
    (5, 414): 2, (5, 924): 4, (5, 926): -4, (5, 8594): -4, (5, 8598): -2,
    (5, 8606): 4, (5, 8734): 4, (5, 8856): 3, (5, 8858): -4, (5, 8862): 4,
    (5, 9116): 4, (5, 9118): 4, (5, 25374): 4, (5, 25502): -4, (5, 549790): -4,
}

def phi_exact(masks, B):
    n = len(masks)
    val = Fraction(n)
    for i, tk in enumerate(TKEYS):
        e = B.get(tk, 0)
        if e:
            q = Fraction(sm.hom_count(TMASKS[i], masks, loops=True), n)
            val *= q ** e
    return val

def main():
    out = {}
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    theta_bar = 1 + 1 / math.cos(math.pi / 7)

    # ---- 1. exact alpha verification on the gate graphs ----
    out["alpha_exact_gate_graphs"] = {
        k: int(sm.alpha_exact(g)) for k, g in V5_GATES.items()
    }
    assert all(out["alpha_exact_gate_graphs"][k] == ALPHA[k] for k in ALPHA)

    # ---- 2. strong-product multiplicativity checks ----
    # Looped hom counts ARE exactly multiplicative: N_{G x H}=N_G kron N_H.
    mult_checks = []
    for T in [(2, 2), (3, 6), (3, 38), (4, 14), (4, 2254)]:
        tmask = conn[T]
        for gname, gm, g1, g2 in [
            ("C5_sq", V5_GATES["C5_sq"], C5, C5),
            ("C7_sq", V5_GATES["C7_sq"], C7, C7),
            ("C7_x_Cbar7", V5_GATES["C7_x_Cbar7"], C7, C7c),
        ]:
            lhs = sm.hom_count(tmask, gm, loops=True)
            rhs = sm.hom_count(tmask, g1, loops=True) * sm.hom_count(tmask, g2, loops=True)
            mult_checks.append({"T": list(T), "product": gname, "lhs": int(lhs),
                                "rhs": int(rhs), "equal": lhs == rhs})
    out["looped_hom_multiplicativity_checks"] = mult_checks
    assert all(x["equal"] for x in mult_checks)
    # Ordinary hom counts are NOT multiplicative.
    ord_checks = []
    for T in [(2, 2), (3, 38), (4, 14)]:
        tmask = conn[T]
        for gname, gm, g1, g2 in [("C5_sq", V5_GATES["C5_sq"], C5, C5),
                                  ("C7_sq", V5_GATES["C7_sq"], C7, C7)]:
            lhs = sm.hom_count(tmask, gm, loops=False)
            rhs = sm.hom_count(tmask, g1, loops=False) * sm.hom_count(tmask, g2, loops=False)
            ord_checks.append({"T": list(T), "product": gname, "hom_product": int(lhs),
                               "hom1_x_hom2": int(rhs), "equal": lhs == rhs})
    out["ordinary_hom_nonmultiplicativity"] = ord_checks

    # ---- 3. v6-gate-passing looped-hom monomial, killed by C6 ----
    vals = {}
    for name, gm in V5_GATES.items():
        if name in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
            continue
        vals[name] = phi_exact(gm, B_V6)
    vals["C5_sq"] = vals["C5"] ** 2
    vals["C7_sq"] = vals["C7"] ** 2
    vals["C7_x_Cbar7"] = vals["C7"] * vals["Cbar7"]
    C6 = sm.cycle_masks(6)
    phi_C6 = phi_exact(C6, B_V6)
    out["candidate_V6-04"] = {
        "formula": "phi(G)=n*prod_{T connected, |T|<=5} (hom(T,G^circ)/n)^{b_T}",
        "values_float": {k: float(vals[k]) for k in V5_GATES},
        "values_exact": {k: f"{vals[k].numerator}/{vals[k].denominator}" for k in V5_GATES},
        "theta_margin": theta - float(vals["C7"]),
        "C5_sqrt5_margin": float(vals["C5"]) - math.sqrt(5),
        "Cbar7_margin": float(vals["Cbar7"]) - theta_bar,
        "C6": {"n": 6, "alpha": 3, "phi_float": float(phi_C6),
               "phi_exact": f"{phi_C6.numerator}/{phi_C6.denominator}",
               "validity_deficit": float(phi_C6) - 3},
        "gate_v6_result": "PASS (gate_result.json exit 0)",
        "status": "killed by validity on C6 (not a survivor)",
    }
    assert abs(float(vals["C7"]) - 3.3074708206644825) < 1e-12
    assert float(phi_C6) < 3.0

    # ---- 4. looped-hom monomial family (no complement densities): C6 kills all ----
    with open(HERE / "q_cache.pkl", "rb") as f:
        qc = pickle.load(f)
    qgate = qc["qgate"]
    def logs(qs):
        return np.array([math.log(float(x)) for x in qs])
    r5 = logs(qgate["C5"]); r7 = logs(qgate["C7"]); rb = logs(qgate["Cbar7"])
    C6q = [Fraction(sm.hom_count(TMASKS[t], C6, loops=True), 6) for t in range(NT)]
    log6 = logs(C6q)
    log5, log7 = math.log(5.0), math.log(7.0)
    rows = [
        (r5, math.log(math.sqrt(5) / 5.0), np.inf),
        (r7, math.log(3.258840066218353 / 7.0), np.inf),
        (r7, -np.inf, math.log(theta / 7.0) - 1e-9),
        (rb, math.log(theta_bar / 7.0) + 1e-9, np.inf),
        (r7 + rb, -math.log(7.0), np.inf),
        (rb - r5, -np.inf, log5 - log7),
        (r5 - r7, -np.inf, log7 - log5),
        (log6, math.log(3.0 / 6.0), np.inf),
    ]
    # also validity alpha on all graphs <=5 (from q_cache qvals)
    for gc, qs in qc["qvals"].items():
        gm = G5[gc]
        if sm.alpha_exact(gm) == 0:
            continue
        rows.append((logs(qs), math.log(sm.alpha_exact(gm)) - math.log(len(gm)), np.inf))
    Aub = []; bub = []
    for r, lo, hi in rows:
        if np.isfinite(hi):
            Aub.append(r); bub.append(hi)
        if np.isfinite(lo):
            Aub.append(-r); bub.append(-lo)
    res = linprog(np.zeros(NT), A_ub=np.array(Aub), b_ub=np.array(bub),
                  bounds=[(None, None)] * NT, method="highs")
    out["looped_monomial_family_v6_plus_C6_LP"] = {
        "feasible": bool(res.status == 0), "status": int(res.status),
        "message": str(res.message),
        "note": "real exponents b_T on connected T<=5, phi=n*prod q_T^{b_T}; "
                "v6 gate inequalities + validity on all graphs <=5 + alpha(C6)=3 "
                "is infeasible, so C6 kills the entire real-exponent monomial family",
    }
    assert res.status != 0

    # ---- 5. ordinary hom / odd-cycle vs clique distinguishability ----
    disting = {}
    for hname, hm in [("K3", sm.cycle_masks(3)), ("C5", C5), ("C7", C7)]:
        row = {}
        for gname, gm in [("C5", C5), ("C7", C7), ("Cbar7", C7c),
                          ("C5_sq", V5_GATES["C5_sq"]), ("C7_sq", V5_GATES["C7_sq"])]:
            row[gname] = int(sm.hom_count(hm, gm, loops=False))
        disting[hname] = row
    out["odd_cycle_vs_clique_hom_counts"] = disting
    out["distinguish_E_vs_Ebar"] = {
        "hom_K3_C7": disting["K3"]["C7"], "hom_K3_Cbar7": disting["K3"]["Cbar7"],
        "hom_C5_C7": disting["C5"]["C7"], "hom_C5_Cbar7": disting["C5"]["Cbar7"],
        "note": "clique/odd-cycle hom counts do distinguish C7 from Cbar7, but these "
                "quantities are not strong-product multiplicative (see section 2).",
    }

    # ---- 6. Turan / independent-set clique bound (candidate 02) ----
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "turan_eval", HERE / "candidates/P2-W06-TURAN-CLIQUE-BOUND-02/evaluate.py")
    turan_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(turan_mod)
    tv = turan_mod.compute_values()
    out["candidate_TURAN-02"] = {
        "formula": "phi(G)=min(n(G), x_G) with C(x_G,4)=i_4(G)=hom(K4,Gbar)/24",
        "values_float": tv,
        "valid_for_all_G": True,
        "C7_fails_lower_bound": tv["C7"] < 3.258840066218353,
        "submultiplicativity_excess": {
            "C5_sq": tv["C5_sq"] - tv["C5"] ** 2,
            "C7_sq": tv["C7_sq"] - tv["C7"] ** 2,
            "C7_x_Cbar7": tv["C7_x_Cbar7"] - tv["C7"] * tv["Cbar7"],
        },
        "status": "killed by gate v6: C7<Theta lower bound and submultiplicativity fails",
    }

    # ---- 7. broad looped+complement monomial LP lead, killed at n=9 ----
    broad_path = HERE / "broad_lp_solution_n6.json"
    if broad_path.exists():
        with open(broad_path) as f:
            sol = json.load(f)
        Ts = [tuple(t) for t in sol["Tkeys"]]
        b = sol["b"]; c = sol["c"]; a = sol["a"]
        import search_broad as sb
        Tm = {k: conn[k] for k in Ts}
        Tsubs = {Ts[i]: sb.subgraphs_T(Tm[Ts[i]]) for i in range(len(Ts)) if abs(c[i]) > 1e-12}
        allsubs = set()
        for s in Tsubs.values():
            allsubs.update(s.keys())
        reps = {}
        for k in allsubs:
            nn, code = k
            rm = [0] * nn
            for i in range(nn):
                for j in range(i + 1, nn):
                    if (code >> (i * nn + j)) & 1:
                        rm[i] |= 1 << j; rm[j] |= 1 << i
            reps[k] = tuple(rm)
        def broad_logphi(masks):
            n = len(masks); lp = a * math.log(n)
            for i, t in enumerate(Ts):
                if abs(b[i]) > 1e-12:
                    lp += b[i] * math.log(sm.hom_count(Tm[t], masks, loops=True) / n)
            homs = {k: sm.hom_count(reps[k], masks, loops=False) for k in allsubs}
            for i, t in enumerate(Ts):
                if abs(c[i]) > 1e-12:
                    h = sum(coef * homs[k] for k, coef in Tsubs[t].items())
                    lp += c[i] * math.log(h / n)
            return lp
        witness = (414, 189, 371, 451, 231, 278, 412, 347, 237)
        ph = math.exp(broad_logphi(witness))
        out["broad_complement_monomial_lead"] = {
            "lp_feasible_on_v6_plus_all_graphs_le6": True,
            "nonzero_exponents": {
                "a_logn": a,
                "b_qG": {str(Ts[i]): b[i] for i in range(len(Ts)) if abs(b[i]) > 1e-12},
                "c_qGbar": {str(Ts[i]): c[i] for i in range(len(Ts)) if abs(c[i]) > 1e-12},
            },
            "n9_witness_masks": list(witness),
            "n9_alpha": int(sm.alpha_exact(witness)),
            "n9_phi": ph,
            "validity_deficit": ph - sm.alpha_exact(witness),
            "status": "killed by validity on a 9-vertex graph (phi=%.6f < alpha=3)" % ph,
        }
        assert ph < sm.alpha_exact(witness)

    # ---- 8. prior-art Motzkin-Straus Psi_{P3} kill (from Cycle 14) ----
    out["motzkin_straus_psi_P3"] = {
        "definition": "Psi_T(G)=(min_{mu in simplex} t(T,G^circ;mu))^{-1/(|T|-1)}, T=P3",
        "gate_values_reported_in_prior_art": {
            "C5": 2.0, "C7": 3.0, "Cbar7": 2.0, "C5_sq": 5.0,
            "C7_sq": 10.0, "C7_x_Cbar7": 7.0},
        "kill": "valid but supermultiplicative: Psi(C5^2)=5 > 4=Psi(C5)^2; "
                "also C5=2<sqrt5 and Cbar7=2<theta_bar(C7).",
        "prior_art": "research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle14_quorum/CYCLE14_FRONTIER_REPORT.md",
    }

    print(json.dumps(out, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
