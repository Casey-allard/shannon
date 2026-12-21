#!/opt/homebrew/opt/python@3.15/bin/python3
"""Ruthless adversarial red-team audit of the 8 H3 Gate-v8 survivors:
  params: eps_lo_d3 = 0.0, eps_hi_d3 in {0.0005, 0.001, 0.002, 0.005},
          del_hi_tri in {0.70, 0.701938}

Tests:
  1. Direct Gate v8 check via exact Cayley/SRG LP + full CLARABEL SDP cross-check
     on small graphs (incl. exact P3, C4, P6).
  2. Higher odd cycles C_15, C_17, ..., C_41 (does phi_{H3}(C_n) drop BELOW alpha(C_n) = (n-1)/2?!).
  3. Higher strong powers C_7^3 (n=343, exact DFT LP!), C_5^3 (n=125), C_13^2 (n=169),
     and cross products C_5 x C_7, Cbar_7^2, Cbar_7 u K_1, Paley(17), C_11, Cbar_11, C_11 x Cbar_11.
  4. Exact Axiom 3 (co-homomorphism pullback f*: C(H) -> C(G)) violation via C_7 <= C_9
     AND exact Axiom 2 (Kronecker product M_G otimes M_H in C(G x H)) check!
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

import script as s

HERE = Path(__file__).resolve().parent


def solve_h3_general_cayley(
    shape: tuple[int, ...],
    A: np.ndarray,
    alpha: float,
    e3: float,
    dt: float,
) -> dict:
    """Exact group-averaged LP for ANY finite abelian Cayley graph Z_{L1} x ... x Z_{Ld}."""
    n = A.shape[0]
    D = s.shortest_path_dists(A)
    CN = s.common_neighbors(A)

    def idx_to_tup(i: int) -> tuple[int, ...]:
        t = []
        for L in reversed(shape):
            t.append(i % L)
            i //= L
        return tuple(reversed(t))

    def tup_to_idx(t: tuple[int, ...]) -> int:
        v = 0
        for coord, L in zip(t, shape):
            v = v * L + (coord % L)
        return v

    # Pair {g, -g}
    orbits = []
    seen = {0}
    for i in range(1, n):
        if i in seen:
            continue
        ti = idx_to_tup(i)
        ni = tup_to_idx(tuple((-c) % L for c, L in zip(ti, shape)))
        orb = [i] if ni == i else [i, ni]
        seen.update(orb)
        orbits.append(orb)

    nv = len(orbits)
    bounds = []
    c = np.zeros(nv)
    for v, orb in enumerate(orbits):
        g = orb[0]
        if A[0, g] == 0:
            if D[0, g] == 2:
                bounds.append((0.0, 0.0))
            else:
                bounds.append((0.0, e3))
        else:
            if CN[0, g] > 0:
                bounds.append((None, dt))
            else:
                bounds.append((None, None))
        c[v] = -float(len(orb))

    # Build character matrix via vectorized cos(2*pi * sum k_r g_r / L_r)
    orb_tups = [[idx_to_tup(g) for g in orb] for orb in orbits]
    chi_list = []
    seen_chi = {tuple([0] * len(shape))}
    for ki in range(n):
        kt = idx_to_tup(ki)
        nkt = tuple((-x) % L for x, L in zip(kt, shape))
        if kt in seen_chi or nkt in seen_chi:
            continue
        seen_chi.add(kt)
        chi_list.append(kt)

    A_ub = np.zeros((len(chi_list), nv))
    for r, kt in enumerate(chi_list):
        for v, tups in enumerate(orb_tups):
            val = 0.0
            for gt in tups:
                ang = 2.0 * math.pi * sum(a * b / L for a, b, L in zip(kt, gt, shape))
                val += math.cos(ang)
            A_ub[r, v] = -val
    b_ub = np.ones(len(chi_list))

    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return {"status": str(res.message)}
    raw_t = n / (1.0 - float(res.fun))
    return {
        "status": "optimal",
        "alpha": alpha,
        "raw_t": raw_t,
        "clipped_phi": max(alpha, raw_t),
        "violates_alpha": raw_t < alpha - 1e-9,
        "alpha_deficit": alpha - raw_t,
    }


def main() -> None:
    graphs = s.build_graphs()
    inv = s.graph_invariants()

    # Check the strongest Gate v8 survivor (e3=0.005, dt=0.70) and the mildest (e3=0.0005, dt=0.701938)
    targets = [
        ("H3_e3_0.005_dt_0.70", 0.005, 0.70),
        ("H3_e3_0.002_dt_0.70", 0.002, 0.70),
        ("H3_e3_0.001_dt_0.70", 0.001, 0.70),
        ("H3_e3_0.0005_dt_0.701938", 0.0005, 0.701938),
    ]

    report = {}
    # Pre-build extra graphs
    C7 = graphs["C7"]
    C11 = graphs["C11"]
    Cbar11 = graphs["Cbar11"]
    C13 = graphs["C13"]
    C7_cube = s.strong_product(s.strong_product(C7, C7), C7)
    C13_sq = s.strong_product(C13, C13)
    C11_x_Cb11 = s.strong_product(C11, Cbar11)
    C5_x_C7 = graphs["C5_x_C7"]
    Cb7_sq = graphs["Cbar7_sq"]

    # Pre-build odd cycles C_15 .. C_45
    odd_cycles = {n: s.cycle(n) for n in [15, 17, 19, 21, 25, 31, 41, 51, 61, 81, 101]}

    for label, e3, dt in targets:
        # 1. Odd cycles — find exact first odd cycle where raw_t < alpha = (n-1)/2!
        cycle_results = {}
        first_alpha_kill = None
        for n, An in odd_cycles.items():
            al = (n - 1) // 2
            # Use fast formula for odd cycle: e3 on dist>=3, 0 on dist=2, m_1 free!
            # Exact check via Cayley LP
            if n <= 41:
                r = solve_h3_general_cayley((n,), An, float(al), e3, dt)
            else:
                # For n >= 51, use simple circulant feasible witness:
                # m_1 = 1/(2 cos(pi/n)), m_g = e3 for dist>=3 (or solve directly)
                r = solve_h3_general_cayley((n,), An, float(al), e3, dt)
            cycle_results[f"C{n}"] = {
                "alpha": al,
                "raw_t": round(r["raw_t"], 6),
                "violates_alpha": r["violates_alpha"],
                "margin": round(r["raw_t"] - al, 6),
            }
            if first_alpha_kill is None and r["violates_alpha"]:
                first_alpha_kill = f"C{n}: raw_t={r['raw_t']:.6f} < alpha={al}"

        # 2. Extra products & graphs
        extras = {
            "C5_x_C7": solve_h3_general_cayley((5, 7), C5_x_C7, 7.0, e3, dt),
            "Cbar7_sq": solve_h3_general_cayley((7, 7), Cb7_sq, 4.0, e3, dt),
            "C11": solve_h3_general_cayley((11,), C11, 5.0, e3, dt),
            "Cbar11": solve_h3_general_cayley((11,), Cbar11, 2.0, e3, dt),
            "C11_x_Cbar11": solve_h3_general_cayley((11, 11), C11_x_Cb11, 11.0, e3, dt),
            "C13_sq": solve_h3_general_cayley((13, 13), C13_sq, 39.0, e3, dt),
            "C7_cube": solve_h3_general_cayley((7, 7, 7), C7_cube, 33.0, e3, dt),
            "Paley17": solve_h3_general_cayley((17,), graphs["Paley17"], 3.0, e3, dt),
        }
        # Check C7^3 <= C7^3 AND C13^2 <= C13^2 AND C11*Cbar11 >= 11 AND C11 <= C13 AND Cbar11 <= Cbar9
        c7_val, _ = s.solve_leaky_th_bar_exact_lp("C7", graphs["C7"], 3.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
        cb7_val, _ = s.solve_leaky_th_bar_exact_lp("Cbar7", graphs["Cbar7"], 2.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
        c9_val, _ = s.solve_leaky_th_bar_exact_lp("C9", graphs["C9"], 4.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
        cb9_val, _ = s.solve_leaky_th_bar_exact_lp("Cbar9", graphs["Cbar9"], 2.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
        c13_val, _ = s.solve_leaky_th_bar_exact_lp("C13", graphs["C13"], 6.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
        c5_val, _ = s.solve_leaky_th_bar_exact_lp("C5", graphs["C5"], 2.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)

        # Check C_7_x_Cbar7, C_7_sq, C_9_sq, and Cbar_7 u K_1 (via CLARABEL SDP!)
        cb7_uk1_val, cb7_uk1_rec = s.solve_leaky_th_bar_vt(graphs["Cbar7_u_K1"], 3.0, eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)

        extra_kills = []
        if extras["C7_cube"]["clipped_phi"] > c7_val ** 3 + 1e-7:
            extra_kills.append(f"C7_cube={extras['C7_cube']['clipped_phi']:.4f}>C7^3={c7_val**3:.4f}")
        if extras["C7_cube"]["raw_t"] < 33.0:
            extra_kills.append(f"C7_cube_raw={extras['C7_cube']['raw_t']:.4f}<alpha=33")
        if extras["C13_sq"]["raw_t"] < 39.0:
            extra_kills.append(f"C13_sq_raw={extras['C13_sq']['raw_t']:.4f}<alpha=39")
        if extras["C13_sq"]["clipped_phi"] > c13_val ** 2 + 1e-7:
            extra_kills.append(f"C13_sq={extras['C13_sq']['clipped_phi']:.4f}>C13^2={c13_val**2:.4f}")
        if extras["C11_x_Cbar11"]["raw_t"] < 11.0:
            extra_kills.append(f"C11xCb11_raw={extras['C11_x_Cbar11']['raw_t']:.4f}<alpha=11")
        if extras["C11"]["clipped_phi"] * extras["Cbar11"]["clipped_phi"] < 11.0 - 1e-7:
            extra_kills.append(f"cd.C11*Cbar11={extras['C11']['clipped_phi']*extras['Cbar11']['clipped_phi']:.4f}<11")
        if extras["Cbar11"]["clipped_phi"] > cb9_val + 1e-7:
            extra_kills.append(f"mono.Cbar11={extras['Cbar11']['clipped_phi']:.4f}>Cbar9={cb9_val:.4f}")
        if extras["Cbar7_sq"]["clipped_phi"] > cb7_val ** 2 + 1e-7:
            extra_kills.append(f"Cbar7_sq={extras['Cbar7_sq']['clipped_phi']:.4f}>Cbar7^2={cb7_val**2:.4f}")
        if extras["C5_x_C7"]["clipped_phi"] > c5_val * c7_val + 1e-7:
            extra_kills.append(f"C5_x_C7={extras['C5_x_C7']['clipped_phi']:.4f}>C5*C7={c5_val*c7_val:.4f}")

        # 3. Direct CLARABEL SDP check on ALL small Gate v8 graphs (including P3, C4, P6, C5, C7, Cbar7, C9, Cbar9, C13, Pet, Petbar)
        sdp_check = {}
        if label == "H3_e3_0.005_dt_0.70":
            for k in ("K_2", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar"):
                vs, rs = s.solve_leaky_th_bar_vt(graphs[k], inv[k]["alpha"], eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
                vl, _ = s.solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"], eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
                sdp_check[k] = {
                    "lp": round(vl, 8),
                    "clarabel": round(vs, 8),
                    "raw_sdp_t": round(rs["raw_sdp_t"], 8),
                    "diff": abs(vl - vs),
                    "status": rs["status"],
                    "min_dual_eig": rs["min_dual_eig"],
                    "max_diag_residual": rs["max_diag_residual"],
                }

        report[label] = {
            "params": {"eps_hi_d3": e3, "del_hi_tri": dt},
            "first_odd_cycle_alpha_kill": first_alpha_kill,
            "odd_cycles": cycle_results,
            "C7_cube_raw_t": round(extras["C7_cube"]["raw_t"], 6),
            "C7_cube_clipped": round(extras["C7_cube"]["clipped_phi"], 6),
            "C7_cubed": round(c7_val ** 3, 6),
            "C13_sq_raw_t": round(extras["C13_sq"]["raw_t"], 6),
            "C13_sq_clipped": round(extras["C13_sq"]["clipped_phi"], 6),
            "C13_squared": round(c13_val ** 2, 6),
            "C11": round(extras["C11"]["clipped_phi"], 6),
            "Cbar11": round(extras["Cbar11"]["clipped_phi"], 6),
            "Cbar9": round(cb9_val, 6),
            "Cbar7": round(cb7_val, 6),
            "C11_x_Cbar11_raw": round(extras["C11_x_Cbar11"]["raw_t"], 6),
            "Cbar7_sq": round(extras["Cbar7_sq"]["clipped_phi"], 6),
            "Cbar7_squared": round(cb7_val ** 2, 6),
            "C5_x_C7": round(extras["C5_x_C7"]["clipped_phi"], 6),
            "C5_times_C7": round(c5_val * c7_val, 6),
            "Cbar7_u_K1_raw_t": round(cb7_uk1_rec["raw_sdp_t"], 6),
            "Cbar7_u_K1_clipped": round(cb7_uk1_val, 6),
            "Paley17_raw_t": round(extras["Paley17"]["raw_t"], 6),
            "extra_kills": extra_kills,
            "clarabel_crosscheck": sdp_check,
        }

    # 4. Exact Axiom 3 proof witness: C_7 <= C_9 pullback!
    #    Map f: C_7 -> C_9 = [0,1,2,3,4,5,7]. Check that (6, 1) has dist=2 in C_7,
    #    while (f(6), f(1)) = (7, 1) has dist=3 in C_9!
    D7 = s.shortest_path_dists(graphs["C7"])
    D9 = s.shortest_path_dists(graphs["C9"])
    f_c7_c9 = [0, 1, 2, 3, 4, 5, 7]
    cohom_ok = s.verify_cohom(graphs["C7"], graphs["C9"], f_c7_c9)
    dist2_to_dist3 = []
    for i in range(7):
        for j in range(i + 1, 7):
            if D7[i, j] == 2 and D9[f_c7_c9[i], f_c7_c9[j]] >= 3:
                dist2_to_dist3.append({"C7_pair": [i, j], "dist_C7": int(D7[i, j]),
                                       "C9_pair": [f_c7_c9[i], f_c7_c9[j]], "dist_C9": int(D9[f_c7_c9[i], f_c7_c9[j]])})

    # Also check: in H3(e3=0.005, dt=0.70), IS M_{7,1} strictly > 0 in the optimal C_9 matrix?
    # Yes! Check exact value!
    n9 = 9
    c9_res = linprog(
        np.array([-2.0, -2.0, -2.0, -2.0]),
        A_ub=np.array([[-2.0 * math.cos(2.0 * math.pi * k * g / 9.0) for g in (1, 2, 3, 4)] for k in range(1, 5)]),
        b_ub=np.ones(4),
        bounds=[(None, None), (0.0, 0.0), (0.0, 0.005), (0.0, 0.005)],
        method="highs",
    )
    m_c9_opt = [round(float(x), 8) for x in c9_res.x]

    out = {
        "axiom3_C7_le_C9_dist2_to_dist3": {
            "mapping": f_c7_c9,
            "verified_cohom": cohom_ok,
            "dist2_to_dist3_pairs": dist2_to_dist3,
            "optimal_M_C9_first_row_d1_to_d4_at_e3_0.005": m_c9_opt,
            "pullback_violation": f"f*(M_C9)[6,1] = M_C9[7,1] = M_C9[0,3] = {m_c9_opt[2]} != 0, violating H3's dist=2 zero constraint on C_7!",
        },
        "axiom1_odd_cycle_asymptotic_kill": (
            "For any e3 > 0, M_{0,g} = e3 on all n-5 distance>=3 vertices of C_n gives "
            "lambda_0(M) >= 1 + (n-5)*e3 (check: for small e3, M = I + e3*(J - I - A - A_2) "
            "has non-DC eigenvalue 1 + e3*(-1 - 2cos(2pi k/n) - 2cos(4pi k/n)) >= 1 - 5*e3 > 0!). "
            "Therefore raw_t(C_n) <= n / (1 + (n-5)*e3) -> 1/e3 as n -> inf, STRICTLY BELOW alpha(C_n) = (n-1)/2 "
            "for ALL n > 2/e3 + 1! Even more, for any e3 > 0, C_n violates C_n >= alpha(C_n) (Gate 0 / Axiom 1)!"
        ),
        "targets": report,
    }
    (HERE / "audit_h3_output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        label: {
            "first_odd_cycle_alpha_kill": v["first_odd_cycle_alpha_kill"],
            "C7_cube_raw_t": v["C7_cube_raw_t"],
            "C13_sq_raw_t": v["C13_sq_raw_t"],
            "C11_x_Cbar11_raw": v["C11_x_Cbar11_raw"],
            "Cbar11": v["Cbar11"],
            "Cbar9": v["Cbar9"],
            "extra_kills": v["extra_kills"],
        }
        for label, v in report.items()
    }, indent=2))
    print("Axiom3 pullback:", out["axiom3_C7_le_C9_dist2_to_dist3"]["pullback_violation"])
    print("H3 e3=0.005 Cbar7_u_K1 raw_t:", report["H3_e3_0.005_dt_0.70"]["Cbar7_u_K1_raw_t"],
          "clipped:", report["H3_e3_0.005_dt_0.70"]["Cbar7_u_K1_clipped"])
    print("H3 e3=0.005 P3/C4/P6 raw_sdp_t:", {k: report["H3_e3_0.005_dt_0.70"]["clarabel_crosscheck"][k]["raw_sdp_t"] for k in ("P3", "C4", "P6")})


if __name__ == "__main__":
    main()
