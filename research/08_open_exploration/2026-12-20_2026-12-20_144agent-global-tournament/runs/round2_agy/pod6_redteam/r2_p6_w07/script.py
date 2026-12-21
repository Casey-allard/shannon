#!/opt/homebrew/opt/python@3.15/bin/python3
"""Run and verify the complete Gate v8 graph harness (K_2..Paley(17) & G_27)."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from graph_harness import (
    BASE_GRAPH_NAMES,
    DUAL_EIG_MIN,
    DUALITY_GAP_MAX,
    EQ_RESIDUAL_MAX,
    GATE_V8_KEY_MAP,
    build_base_graphs,
    build_gate_v8_products,
    check_gate_v8_species2_predicates,
    exact_analytic_vartheta,
    exact_clique_number,
    exact_max_independent_set,
    find_cohomomorphism,
    solve_lovasz_vartheta_clarabel,
    verify_cohomomorphism,
    verify_haemers_matrix_fit,
)

# Gate v8 mandatory co-homomorphisms + key extended poset assertions
REQUIRED_COHOMS: list[tuple[str, str, list[int] | None]] = [
    # Mandatory Gate v8 monotonicities
    ("Cbar_7", "C_5", [0, 2, 4, 1, 3, 1, 3]),
    ("C_5", "C_7", None),
    ("K_2", "Cbar_9", [0, 0]),
    ("Cbar_9", "Cbar_7", [0, 1, 2, 3, 4, 5, 6, 5, 6]),
    ("C_7", "C_9", None),
    ("C_7", "Pet", None),
    ("P_3", "Kbar_2", [0, 0, 1]),
    ("C_4", "Kbar_2", [0, 0, 1, 1]),
    ("P_6", "Kbar_3", [0, 0, 1, 1, 2, 2]),
    ("P_6", "C_7", [0, 0, 2, 2, 4, 4]),
    # Co-homomorphism equivalences (reverse directions)
    ("Kbar_2", "P_3", [0, 2]),
    ("Kbar_2", "C_4", [0, 2]),
    ("Kbar_3", "P_6", [0, 2, 4]),
    # Additional exact structural relations across the 18-graph benchmark suite
    ("K_2", "Kbar_2", [0, 0]),
    ("Kbar_2", "Kbar_3", [0, 1]),
    ("Kbar_3", "Kbar_4", [0, 1, 2]),
    ("Kbar_3", "C_7", [0, 2, 4]),
    ("Kbar_4", "C_9", [0, 2, 4, 6]),
    ("Kbar_4", "Pet", None),
    ("Kbar_2", "Cbar_9", [0, 1]),
    ("Kbar_2", "Petbar", None),
    ("C_9", "C_13", None),
    ("C_7", "C_13", None),
    ("Cbar_7", "Cbar_7 sqcup K_1", [0, 1, 2, 3, 4, 5, 6]),
    ("Kbar_3", "Cbar_7 sqcup K_1", [0, 1, 7]),
    ("Kbar_3", "Paley(17)", None),
    ("Kbar_4", "G_27", None),
    ("C_5", "C_9", None),
    ("C_5", "Pet", None),
    ("C_5", "Paley(17)", None),
    ("Cbar_7", "Petbar", None),
    ("Cbar_9", "Petbar", None),
    ("C_5", "Petbar", [0, 2, 7, 8, 6]),
]

# Key reverse / separation pairs asserted NOT to exist
REQUIRED_NON_COHOMS: list[tuple[str, str]] = [
    ("C_5", "Cbar_7"),
    ("C_7", "C_5"),
    ("C_9", "C_7"),
    ("Cbar_7", "Cbar_9"),
    ("Pet", "C_7"),
    ("Petbar", "C_5"),
    ("Kbar_3", "Cbar_7"),
    ("Kbar_3", "Cbar_9"),
    ("Kbar_3", "Petbar"),
    ("Kbar_4", "C_7"),
    ("Kbar_4", "Paley(17)"),
    ("Kbar_2", "K_2"),
    ("Cbar_7 sqcup K_1", "Cbar_7"),
    ("Cbar_7 sqcup K_1", "C_5"),
]


def main() -> int:
    t0 = time.monotonic()
    base = build_base_graphs()
    products = build_gate_v8_products(base)
    all_graphs = {**base, **products}

    # 1. Exact properties + CLARABEL Lovasz vartheta for all 18 base + 4 strong products
    graph_reports: dict[str, dict] = {}
    worst_min_dual_eig = float("inf")
    worst_min_primal_eig = float("inf")
    worst_eq_residual = 0.0
    worst_duality_gap = 0.0
    worst_analytic_err = 0.0

    for name, rec in all_graphs.items():
        A = rec.adjacency
        n = int(A.shape[0])
        m = int(np.triu(A, k=1).sum())
        degs = A.sum(axis=1)
        deg_set = sorted(set(int(d) for d in degs))
        sol = solve_lovasz_vartheta_clarabel(A, verify_receipt=True)
        receipt = sol["solver_receipt"]
        analytic = exact_analytic_vartheta(name)
        assert analytic is not None, f"missing analytic formula for {name}"
        analytic_err = abs(sol["vartheta"] - analytic)
        assert analytic_err <= 1e-8, f"{name}: analytic_err={analytic_err}"

        worst_min_dual_eig = min(worst_min_dual_eig, receipt["min_dual_eig"])
        worst_min_primal_eig = min(worst_min_primal_eig, receipt["min_primal_eig"])
        worst_eq_residual = max(worst_eq_residual, receipt["max_eq_residual"])
        worst_duality_gap = max(worst_duality_gap, receipt["duality_gap"])
        worst_analytic_err = max(worst_analytic_err, analytic_err)

        entry: dict = {
            "n": n,
            "m": m,
            "degree_set": deg_set,
            "vartheta_clarabel": sol["vartheta"],
            "vartheta_dual_clarabel": sol["vartheta_dual"],
            "vartheta_analytic": analytic,
            "analytic_abs_error": analytic_err,
            "meta": rec.meta,
            "solver_receipt": receipt,
        }
        if name in BASE_GRAPH_NAMES:
            alpha, alpha_witness = exact_max_independent_set(A)
            omega, omega_witness = exact_clique_number(A)
            assert sol["vartheta"] >= alpha - 1e-9, f"{name}: vartheta < alpha"
            entry["alpha"] = alpha
            entry["alpha_witness"] = alpha_witness
            entry["omega"] = omega
            entry["omega_witness"] = omega_witness
            # Also check exact known alpha values for benchmark sanity
            expected_alpha = {
                "K_2": 1,
                "Kbar_2": 2,
                "Kbar_3": 3,
                "Kbar_4": 4,
                "P_3": 2,
                "C_4": 2,
                "P_6": 3,
                "C_5": 2,
                "C_7": 3,
                "Cbar_7": 2,
                "C_9": 4,
                "Cbar_9": 2,
                "C_13": 6,
                "Pet": 4,
                "Petbar": 2,
                "Cbar_7 sqcup K_1": 3,
                "Paley(17)": 3,
                "G_27": 6,
            }[name]
            assert alpha == expected_alpha, f"{name}: expected alpha={expected_alpha}, got {alpha}"
            expected_omega = {
                "K_2": 2,
                "Kbar_2": 1,
                "Kbar_3": 1,
                "Kbar_4": 1,
                "P_3": 2,
                "C_4": 2,
                "P_6": 2,
                "C_5": 2,
                "C_7": 2,
                "Cbar_7": 3,
                "C_9": 2,
                "Cbar_9": 4,
                "C_13": 2,
                "Pet": 2,
                "Petbar": 4,
                "Cbar_7 sqcup K_1": 3,
                "Paley(17)": 3,
                "G_27": 3,
            }[name]
            assert omega == expected_omega, f"{name}: expected omega={expected_omega}, got {omega}"

        graph_reports[name] = entry

    # 2. Exact Haemers rank-7 witness on G_27: M = I_27 - A(G_27)
    G27 = base["G_27"].adjacency
    M_haemers = np.eye(27, dtype=np.int64) - G27.astype(np.int64)
    haemers_g27 = verify_haemers_matrix_fit(G27, M_haemers)
    assert haemers_g27["rank_Q"] == 7
    assert haemers_g27["rank_F5"] == 7
    assert haemers_g27["rank_F7"] == 7

    # 3. Verify all required co-homomorphisms
    cohom_results: list[dict] = []
    for g_name, h_name, given_map in REQUIRED_COHOMS:
        A_G = base[g_name].adjacency
        A_H = base[h_name].adjacency
        if given_map is not None:
            ok = verify_cohomomorphism(A_G, A_H, given_map)
            assert ok, f"Given co-homomorphism {g_name} <= {h_name} failed: {given_map}"
            witness = given_map
            nodes = 0
            source = "explicit_verified"
        else:
            status, witness, nodes = find_cohomomorphism(A_G, A_H)
            assert status == "exists" and witness is not None, (
                f"Expected co-homomorphism {g_name} <= {h_name}, got status={status} (nodes={nodes})"
            )
            assert verify_cohomomorphism(A_G, A_H, witness)
            source = "search_verified"
        # Check consistency with Lovasz vartheta monotonicity
        vG = graph_reports[g_name]["vartheta_clarabel"]
        vH = graph_reports[h_name]["vartheta_clarabel"]
        assert vG <= vH + 1e-8, f"vartheta monotonicity violated for {g_name} <= {h_name}: {vG} > {vH}"
        cohom_results.append(
            {
                "G": g_name,
                "H": h_name,
                "status": "exists",
                "source": source,
                "witness": witness,
                "nodes_visited": nodes,
                "vartheta_G": vG,
                "vartheta_H": vH,
                "vartheta_gap": vH - vG,
            }
        )

    # 4. Verify non-existence of key reverse / separation pairs
    non_cohom_results: list[dict] = []
    for g_name, h_name in REQUIRED_NON_COHOMS:
        status, witness, nodes = find_cohomomorphism(base[g_name].adjacency, base[h_name].adjacency)
        assert status == "nonexistent", (
            f"Expected NO co-homomorphism {g_name} <= {h_name}, got {status}, witness={witness}"
        )
        non_cohom_results.append(
            {
                "G": g_name,
                "H": h_name,
                "status": "nonexistent",
                "nodes_visited": nodes,
            }
        )

    # 5. Complement duality checks
    complement_pairs = [
        ("K_2", "Kbar_2", 2),
        ("C_5", "C_5", 5),
        ("C_7", "Cbar_7", 7),
        ("C_9", "Cbar_9", 9),
        ("Pet", "Petbar", 10),
        ("Paley(17)", "Paley(17)", 17),
    ]
    duality_checks: list[dict] = []
    for g1, g2, n in complement_pairs:
        v1 = graph_reports[g1]["vartheta_clarabel"]
        v2 = graph_reports[g2]["vartheta_clarabel"]
        prod = v1 * v2
        assert abs(prod - n) <= 1e-7, f"VT complement product mismatch {g1}*{g2}={prod} vs {n}"
        duality_checks.append(
            {
                "G": g1,
                "Gbar": g2,
                "n": n,
                "product": prod,
                "abs_error_from_n": abs(prod - n),
            }
        )

    # 6. Strong-product multiplicativity checks
    product_checks: list[dict] = []
    for p_name, a_name, b_name in [
        ("C5_sq", "C_5", "C_5"),
        ("C7_sq", "C_7", "C_7"),
        ("C9_sq", "C_9", "C_9"),
        ("C7_x_Cbar7", "C_7", "Cbar_7"),
    ]:
        vp = graph_reports[p_name]["vartheta_clarabel"]
        va = graph_reports[a_name]["vartheta_clarabel"]
        vb = graph_reports[b_name]["vartheta_clarabel"]
        err = abs(vp - va * vb)
        assert err <= 1e-7, f"Product mismatch {p_name}: {vp} vs {va*vb}"
        product_checks.append(
            {
                "product": p_name,
                "A": a_name,
                "B": b_name,
                "vartheta_product": vp,
                "vartheta_A_times_B": va * vb,
                "abs_error": err,
            }
        )

    # 7. Disjoint union additivity check for Cbar_7 sqcup K_1
    v_u = graph_reports["Cbar_7 sqcup K_1"]["vartheta_clarabel"]
    v_c7b = graph_reports["Cbar_7"]["vartheta_clarabel"]
    union_err = abs(v_u - (v_c7b + 1.0))
    assert union_err <= 1e-8

    # 8. Gate v8 Species 2 predicate baseline check on Lovasz vartheta
    v8_values_clarabel = {
        gate_k: graph_reports[h_name]["vartheta_clarabel"] for h_name, gate_k in GATE_V8_KEY_MAP.items()
    }
    v8_values_analytic = {
        gate_k: graph_reports[h_name]["vartheta_analytic"] for h_name, gate_k in GATE_V8_KEY_MAP.items()
    }
    v8_baseline_clarabel = check_gate_v8_species2_predicates(v8_values_clarabel)
    v8_baseline_analytic = check_gate_v8_species2_predicates(v8_values_analytic)
    assert v8_baseline_analytic["lower_bounds_all_pass"]
    assert v8_baseline_analytic["monotonicities_all_pass"]
    assert v8_baseline_analytic["submultiplicativity_all_pass"]
    assert v8_baseline_analytic["complement_duality_all_pass"]
    assert not v8_baseline_analytic["gate3"]["C7_below_vartheta"]
    assert not v8_baseline_analytic["gate3"]["Cbar7_above_vartheta"]
    # On raw CLARABEL primal values, complement duality passes; tight exact anchors/equivalences
    # show interior-point jitter up to ~3.5e-10 vs Gate v8's 1e-14 / 1e-12 epsilons (important Pod 6 finding).
    assert v8_baseline_clarabel["complement_duality_all_pass"]
    assert not v8_baseline_clarabel["gate3"]["C7_below_vartheta"]
    assert not v8_baseline_clarabel["gate3"]["Cbar7_above_vartheta"]
    v8_clarabel_lb_misses = [k for k, ok in v8_baseline_clarabel["lower_bounds"].items() if not ok]
    v8_clarabel_mono_misses = [k for k, ok in v8_baseline_clarabel["monotonicities"].items() if not ok]
    v8_clarabel_submult_misses = [k for k, ok in v8_baseline_clarabel["submultiplicativity"].items() if not ok]

    elapsed = time.monotonic() - t0
    output = {
        "harness": "r2_p6_w07_gate_v8_graph_harness",
        "status": "PASS",
        "runtime_seconds": round(elapsed, 4),
        "base_graph_count": len(BASE_GRAPH_NAMES),
        "base_graph_names": list(BASE_GRAPH_NAMES),
        "strong_product_count": len(products),
        "solver_receipt_thresholds": {
            "solver": "CLARABEL",
            "min_dual_eig_min": DUAL_EIG_MIN,
            "max_eq_residual_max": EQ_RESIDUAL_MAX,
            "duality_gap_max": DUALITY_GAP_MAX,
        },
        "solver_receipt_summary": {
            "all_optimal": True,
            "graphs_solved": len(all_graphs),
            "worst_min_primal_eig": worst_min_primal_eig,
            "worst_min_dual_eig": worst_min_dual_eig,
            "worst_max_eq_residual": worst_eq_residual,
            "worst_duality_gap": worst_duality_gap,
            "worst_analytic_abs_error": worst_analytic_err,
        },
        "haemers_g27_certificate": haemers_g27,
        "cbar7_sqcup_k1_additivity": {
            "vartheta_union": v_u,
            "vartheta_cbar7_plus_1": v_c7b + 1.0,
            "abs_error": union_err,
        },
        "complement_duality_checks": duality_checks,
        "strong_product_checks": product_checks,
        "cohomomorphisms_verified_count": len(cohom_results),
        "cohomomorphisms_verified": cohom_results,
        "non_cohomomorphisms_proved_count": len(non_cohom_results),
        "non_cohomomorphisms_proved": non_cohom_results,
        "gate_v8_species2_baseline_on_analytic_vartheta": v8_baseline_analytic,
        "gate_v8_species2_baseline_on_clarabel_primal": {
            **v8_baseline_clarabel,
            "note": (
                "Raw CLARABEL tol=1e-10 primal values exhibit ~1e-11..3.5e-10 interior-point jitter "
                "on tight integer anchors and co-homomorphism equivalences vs Gate v8 LOWER_BOUND_EPS=1e-14 "
                "and mono_eps=1e-12."
            ),
            "lb_misses_at_1e_14": v8_clarabel_lb_misses,
            "mono_misses_at_1e_12": v8_clarabel_mono_misses,
            "submult_misses_at_1e_12": v8_clarabel_submult_misses,
        },
        "graphs": graph_reports,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    summary = {
        "status": "PASS",
        "runtime_seconds": output["runtime_seconds"],
        "base_graphs": output["base_graph_count"],
        "strong_products": output["strong_product_count"],
        "cohomomorphisms_verified": output["cohomomorphisms_verified_count"],
        "non_cohomomorphisms_proved": output["non_cohomomorphisms_proved_count"],
        "haemers_g27_rank_Q": haemers_g27["rank_Q"],
        "worst_min_dual_eig": worst_min_dual_eig,
        "worst_max_eq_residual": worst_eq_residual,
        "worst_duality_gap": worst_duality_gap,
        "worst_analytic_abs_error": worst_analytic_err,
        "v8_analytic_non_gate3_all_pass": (
            v8_baseline_analytic["lower_bounds_all_pass"]
            and v8_baseline_analytic["monotonicities_all_pass"]
            and v8_baseline_analytic["submultiplicativity_all_pass"]
            and v8_baseline_analytic["complement_duality_all_pass"]
        ),
        "v8_analytic_gate3": v8_baseline_analytic["gate3"],
        "v8_clarabel_lb_misses_at_1e_14": v8_clarabel_lb_misses,
        "v8_clarabel_mono_misses_at_1e_12": v8_clarabel_mono_misses,
        "v8_clarabel_submult_misses_at_1e_12": v8_clarabel_submult_misses,
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
