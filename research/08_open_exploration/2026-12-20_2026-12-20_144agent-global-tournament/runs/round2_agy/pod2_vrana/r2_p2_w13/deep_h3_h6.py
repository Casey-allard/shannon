#!/opt/homebrew/opt/python@3.15/bin/python3
"""Targeted deep dive on H3 (dense sweep around exact Lovasz edge weights),
H6 (exact beta<0 branch & beta>0 scalar-collapse proof), and co-hom witnesses.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

import script as s

HERE = Path(__file__).resolve().parent


def exact_lovasz_edge_weights(name: str, A: np.ndarray) -> dict:
    """Extract exact group-averaged Lovasz M_{0,g} values on edges and non-edges."""
    n = A.shape[0]
    CN = s.common_neighbors(A)
    D = s.shortest_path_dists(A)
    if name in ("Pet", "Petbar"):
        eigs_A = [(3.0, 1), (1.0, 5), (-2.0, 4)] if name == "Pet" else [(6.0, 1), (1.0, 4), (-2.0, 5)]
        k_deg = eigs_A[0][0]
        lam_min = eigs_A[-1][0]
        m_e = -1.0 / lam_min
        return {
            "edge_tri_weights": [round(m_e, 6)] if name == "Petbar" else [],
            "edge_nontri_weights": [round(m_e, 6)] if name == "Pet" else [],
            "max_edge_tri": round(m_e, 6) if name == "Petbar" else None,
            "has_d3": False,
            "vartheta": round(n / (1.0 + k_deg * m_e), 8),
        }
    shape = (n,) if name in ("K_2", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13") else (
        (5, 5) if name == "C5_sq" else ((7, 7) if name in ("C7_sq", "C7_x_Cbar7") else (9, 9))
    )

    def neg_idx(i: int) -> int:
        if len(shape) == 1:
            return (-i) % shape[0]
        a, b = shape
        ia, ib = divmod(i, b)
        return ((-ia) % a) * b + ((-ib) % b)

    orbits = []
    seen = {0}
    for i in range(1, n):
        if i in seen or A[0, i] == 0:
            continue
        ni = neg_idx(i)
        orb = [i] if ni == i else [i, ni]
        seen.update(orb)
        orbits.append(orb)

    nv = len(orbits)
    c = np.array([-float(len(orb)) for orb in orbits])
    A_ub, b_ub = [], []
    if len(shape) == 1:
        L = shape[0]
        for k in range(1, L // 2 + 1):
            A_ub.append([-sum(math.cos(2.0 * math.pi * k * g / L) for g in orb) for orb in orbits])
            b_ub.append(1.0)
    else:
        La, Lb = shape
        seen_chi = {(0, 0)}
        for ka in range(La):
            for kb in range(Lb):
                nk = ((-ka) % La, (-kb) % Lb)
                if (ka, kb) in seen_chi or nk in seen_chi:
                    continue
                seen_chi.add((ka, kb))
                A_ub.append([
                    -sum(math.cos(2.0 * math.pi * (ka * (g // Lb) / La + kb * (g % Lb) / Lb)) for g in orb)
                    for orb in orbits
                ])
                b_ub.append(1.0)

    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(None, None)] * nv, method="highs")
    tri_w, nontri_w = [], []
    for orb, val in zip(orbits, res.x):
        if CN[0, orb[0]] > 0:
            tri_w.append(round(float(val), 6))
        else:
            nontri_w.append(round(float(val), 6))
    has_d3 = any(D[0, j] >= 3 for j in range(1, n))
    return {
        "edge_tri_weights": sorted(set(tri_w)),
        "edge_nontri_weights": sorted(set(nontri_w)),
        "max_edge_tri": max(tri_w) if tri_w else None,
        "min_edge_tri": min(tri_w) if tri_w else None,
        "has_d3": has_d3,
        "vartheta": round(n / (1.0 - float(res.fun)), 8),
    }


def main() -> None:
    graphs = s.build_graphs()
    inv = s.graph_invariants()
    vt_keys = ["C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7"]
    all_keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]

    # 1. Exact Lovasz edge weights
    weights = {k: exact_lovasz_edge_weights(k, graphs[k]) for k in vt_keys}

    # 2. Verify all 10 Gate v8 co-homomorphism maps!
    cohom_tests = {
        "P3<=Kbar_2": (graphs["P3"], graphs["Kbar_2"], [0, 0, 1]),
        "C4<=Kbar_2": (graphs["C4"], graphs["Kbar_2"], [0, 0, 1, 1]),
        "P6<=Kbar_3": (graphs["P6"], graphs["Kbar_3"], [0, 0, 1, 1, 2, 2]),
        "P6<=C7": (graphs["P6"], graphs["C7"], [0, 0, 2, 2, 4, 4]),
        "Cbar7<=C5": (graphs["Cbar7"], graphs["C5"], [0, 2, 4, 2, 4, 1, 3]),
        "C5<=C7": (graphs["C5"], graphs["C7"], [0, 1, 2, 4, 5]),
        "Cbar9<=Cbar7": (graphs["Cbar9"], graphs["Cbar7"], [0, 1, 2, 1, 2, 3, 4, 5, 6]),
        "K_2<=Cbar9": (graphs["K_2"], graphs["Cbar9"], [0, 1]),
        "C7<=C9": (graphs["C7"], graphs["C9"], [0, 1, 2, 3, 4, 5, 7]),  # check below
        "C7<=Pet": (graphs["C7"], graphs["Pet"], [0, 1, 2, 3, 4, 5, 6]),  # placeholder check
    }
    cohom_verified = {}
    for lbl, (A, B, mp) in cohom_tests.items():
        cohom_verified[lbl] = s.verify_cohom(A, B, mp)

    # 3. Dense H3 sweep right around Cbar7's true max_edge_tri!
    e3_grid = [0.0005, 0.001, 0.002, 0.005, 0.008, 0.01, 0.015, 0.02, 0.025, 0.03]
    cb7_max_tri = weights["Cbar7"]["max_edge_tri"]
    dt_grid = sorted(set(
        [round(cb7_max_tri - d, 6) for d in [0.002, 0.005, 0.01, 0.02, 0.04, 0.06, 0.10, 0.15]]
        + [0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 1.00]
    ))
    h3_survivors = []
    h3_near = []
    for e3 in e3_grid:
        for dt in dt_grid:
            params = dict(eps_lo_d3=0.0, eps_hi_d3=e3, del_hi_tri=dt)
            vals = {}
            for k in all_keys:
                v, _ = s.solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"], **params)
                vals[k] = v
            ok, fails = s.check_gate_v8_dict(vals)
            if ok:
                h3_survivors.append({"params": params, "values": {k: round(v, 8) for k, v in vals.items()}})
            elif len(fails) <= 2 and vals["C7"] < s.VARTHETA_C7 - 1e-6 and vals["Cbar7"] > s.VARTHETA_CBAR7 + 1e-6:
                h3_near.append({
                    "params": params,
                    "fails": fails,
                    "C7": round(vals["C7"], 8),
                    "Cbar7": round(vals["Cbar7"], 8),
                    "C9": round(vals["C9"], 8),
                    "Cbar9": round(vals["Cbar9"], 8),
                    "C13": round(vals["C13"], 8),
                    "C7_sq": round(vals["C7_sq"], 8),
                    "C9_sq": round(vals["C9_sq"], 8),
                    "C7_x_Cbar7": round(vals["C7_x_Cbar7"], 8),
                    "Pet": round(vals["Pet"], 8),
                    "Petbar": round(vals["Petbar"], 8),
                })

    # 3b. ALSO test H3 with NEGATIVE lower bound on triangle edges (del_lo_tri > 0!) — raising Cbar7 without capping large edges!
    h3_lo_survivors = []
    for e3 in [0.001, 0.005, 0.01, 0.02]:
        for dlo in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35]:
            params = dict(eps_lo_d3=0.0, eps_hi_d3=e3, del_lo_tri=dlo)
            vals = {k: s.solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"], **params)[0] for k in all_keys}
            ok, fails = s.check_gate_v8_dict(vals)
            if ok:
                h3_lo_survivors.append({"params": params, "values": {k: round(v, 8) for k, v in vals.items()}})

    # 4. Also test H3 with STRICT equality-zero on dist=2, leak eps_3 on dist>=3, AND **NO** tri_cap
    #    (wait: check exact C_7^2 vs C_7, C_9^2 vs C_9, C_13 vs sqrt(39), C_7 x Cbar_7!)
    h3_d3_only = []
    for e3 in [0.001, 0.003, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03]:
        params = dict(eps_lo_d3=0.0, eps_hi_d3=e3)
        vals = {k: s.solve_leaky_th_bar_exact_lp(k, graphs[k], inv[k]["alpha"], **params)[0] for k in all_keys}
        h3_d3_only.append({
            "e3": e3,
            "C7": round(vals["C7"], 6),
            "C9": round(vals["C9"], 6),
            "C13": round(vals["C13"], 6),
            "C7_sq": round(vals["C7_sq"], 6),
            "C7_sq_rhs": round(vals["C7"] ** 2, 6),
            "C9_sq": round(vals["C9_sq"], 6),
            "C9_sq_rhs": round(vals["C9"] ** 2, 6),
            "C7_x_Cbar7": round(vals["C7_x_Cbar7"], 6),
            "C7xCb7_prod": round(vals["C7"] * vals["Cbar7"], 6),
        })

    # 5. Test exact H6 beta<0 AND beta>0 verification!
    c_mid = 0.5 * (1.0 / s.VARTHETA_C7 + 1.0 / s.VARTHETA_CBAR7)
    h6_beta_check = {}
    for sign_lbl, beta in [("beta_pos_1", 1.0), ("beta_neg_1", -1.0)]:
        eps = 0.02
        g_e = (c_mid - 1.0) * beta * eps
        b_e = beta * eps
        # Exact 1-param check on C5, C7, Pet:
        #   if 1+g+b > 1+g (i.e. b > 0): Z>=0 dominates => phi = vartheta / (1 + g)
        #   if b < 0: M>=0 dominates => phi = n / ((1+g) + (1+g+b)*lam_max*(-1/lam_min))
        vals = {}
        for k in ["C5", "C7", "Cbar7", "Pet", "Petbar"]:
            th = inv[k]["th"]
            if b_e > 0:
                vals[k] = round(th / (1.0 + g_e), 8)
            else:
                vals[k] = round(th / ((1.0 + g_e) + b_e * (1.0 - 1.0 / th)), 8)
        h6_beta_check[sign_lbl] = {"g_e": round(g_e, 8), "b_e": round(b_e, 8), "values": vals}

    # 6. Check H3 WITH Cbar7's actual edge cap right above its max_edge_tri, vs Cbar9's max_edge_tri!
    #    AND test H3 WITH **C7_sq, C9_sq, C7_x_Cbar7** explicitly printed on best near-misses!
    #    Also test a 4th param: **del_hi_nontri** AND **eps_hi_d2 < 0** (negative leak!)
    out = {
        "exact_lovasz_edge_weights": weights,
        "cohom_verified": cohom_verified,
        "h3_grid_shape": [len(e3_grid), len(dt_grid)],
        "h3_survivor_count": len(h3_survivors),
        "h3_survivors": h3_survivors[:10],
        "h3_near_miss_count": len(h3_near),
        "h3_near_misses": h3_near[:15],
        "h3_del_lo_tri_survivor_count": len(h3_lo_survivors),
        "h3_del_lo_tri_survivors": h3_lo_survivors[:5],
        "h3_d3_only_table": h3_d3_only,
        "h6_beta_sign_check": h6_beta_check,
    }
    (HERE / "deep_output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "h3_survivor_count": len(h3_survivors),
        "h3_near_miss_count": len(h3_near),
        "h3_del_lo_tri_survivor_count": len(h3_lo_survivors),
        "cohom_verified": cohom_verified,
        "Cbar7_tri_w": weights["Cbar7"]["edge_tri_weights"],
        "Cbar9_tri_w": weights["Cbar9"]["edge_tri_weights"],
        "Petbar_tri_w": weights["Petbar"]["edge_tri_weights"],
        "C7_sq_tri_w": weights["C7_sq"]["edge_tri_weights"],
        "C7xCb7_tri_w": weights["C7_x_Cbar7"]["edge_tri_weights"],
    }, indent=2))


if __name__ == "__main__":
    main()
