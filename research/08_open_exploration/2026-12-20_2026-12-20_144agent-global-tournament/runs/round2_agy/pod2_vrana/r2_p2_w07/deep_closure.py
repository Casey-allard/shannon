#!/opt/homebrew/opt/python@3.15/bin/python3
"""Leak-free deep closure operator search (M1-M8) across the 19 Gate v8 graphs
+ Cbar7 sqcup K_1, with exact provenance, exact r0 sensitivity sweep, and
cross-product MILP certification.

Also carefully separates:
  (A) Bare axioms (no TH(Gbar) background assumed on other graphs)
  (B) Background TH(Gbar) on graphs NOT leaking TH(C7) into Cbar7
  (C) Leaky TH(C7 + K_1) background on Cbar7 sqcup K_1 (reproduces c*theta(C7)=1.01805)
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from closure_engine import (
    extreme_points_k_r0_polar,
    is_in_corner,
    is_redundant_cut,
    mwis_product_milp,
    orbit_average,
)
from graph_lab import (
    R_SQRT5,
    R_THETA_C7,
    R_THETA_CBAR7,
    THETA_LOWER_LEAN,
    VARTHETA_C7,
    VARTHETA_CBAR7,
    Graph,
    build_graphs,
    find_cohom_maps,
    find_nonuniform_cohom_maps,
    lovasz_theta_weighted,
    make_paley,
    maximal_cliques,
    maximal_independent_sets,
    verify_cohom,
)


def precompute_nonunif_theta(graphs: dict[str, Graph], base_names: list[str]) -> dict[str, list[np.ndarray]]:
    out: dict[str, list[np.ndarray]] = {}
    for name in base_names:
        g = graphs[name]
        vecs = []
        _, b_unif, _ = lovasz_theta_weighted(g, np.ones(g.n))
        vecs.append(b_unif)
        if name in {"C5", "C7", "Cbar7", "C9", "Cbar9", "Pet", "Petbar"}:
            # Sample asymmetric rays matching likely co-hom multiplicity patterns
            rays = [
                np.eye(g.n)[0] + 0.5 * np.ones(g.n),
                np.eye(g.n)[0] + np.eye(g.n)[1] + 0.25 * np.ones(g.n),
                np.eye(g.n)[0] + np.eye(g.n)[2] + 0.25 * np.ones(g.n),
                np.array([2.0 if i % 2 == 0 else 1.0 for i in range(g.n)]),
            ]
            for w in rays:
                _, b, _ = lovasz_theta_weighted(g, w)
                vecs.append(b)
        if name == "Cbar7_sq_K1":
            for lam in (0.2, 0.5, 0.8):
                w = np.array([lam / 7.0] * 7 + [1.0 - lam])
                _, b, _ = lovasz_theta_weighted(g, w)
                vecs.append(b)
        out[name] = vecs
    return out


def run_mode(
    mode: str,
    r0: float,
    graphs: dict[str, Graph],
    base_names: list[str],
    cohom_edges: list[tuple[str, str, tuple[int, ...]]],
    nonunif_mults: dict[tuple[str, str], list[tuple[tuple[int, ...], tuple[int, ...]]]],
    theta_vecs: dict[str, list[np.ndarray]],
    max_iters: int = 8,
    check_nonunif_pairs: bool = True,
) -> dict:
    V: dict[str, list[np.ndarray]] = {n: [] for n in base_names}
    V_src: dict[str, list[str]] = {n: [] for n in base_names}
    A: dict[str, list[np.ndarray]] = {n: [] for n in base_names}
    A_src: dict[str, list[str]] = {n: [] for n in base_names}

    def add_point(name: str, p: np.ndarray, src: str, dedup: bool = True) -> bool:
        p = np.maximum(0.0, np.asarray(p, dtype=float))
        if np.max(p) <= 1e-12:
            return False
        if dedup and is_in_corner(V[name], p):
            return False
        V[name].append(p)
        V_src[name].append(src)
        return True

    def add_cut(name: str, a: np.ndarray, src: str, dedup: bool = True) -> bool:
        a = np.maximum(0.0, np.asarray(a, dtype=float))
        if np.max(a) <= 1e-12:
            return False
        if dedup and is_redundant_cut(A[name], a):
            return False
        A[name].append(a)
        A_src[name].append(src)
        return True

    # Base outer: STAB(G)^o
    for name in base_names:
        g = graphs[name]
        for iset in maximal_independent_sets(g):
            v = np.zeros(g.n)
            for i in iset:
                v[i] = 1.0
            A[name].append(v)
            A_src[name].append(f"MIS({name}):{list(iset)}")

    # Base inner: CLIQUE(G)
    for name in base_names:
        g = graphs[name]
        for cl in maximal_cliques(g):
            v = np.zeros(g.n)
            for i in cl:
                v[i] = 1.0
            V[name].append(v)
            V_src[name].append(f"MC({name}):{list(cl)}")

    # Mode-specific background
    if mode == "M4_bare_plus_C5_theta":
        for tv in theta_vecs["C5"]:
            add_point("C5", tv, "TH_bg(C5)")
    elif mode in {"M5_noleak_bg_polar", "M6_noleak_bg_thcap", "M7_noleak_bg_asym_unif", "M5u_noleak_bg_unifonly_polar"}:
        for name in base_names:
            if name in {"C7", "Cbar7", "Cbar7_sq_K1"}:
                continue
            if mode == "M5u_noleak_bg_unifonly_polar":
                add_point(name, theta_vecs[name][0], f"TH_unif({name})")
            else:
                for tv in theta_vecs[name]:
                    add_point(name, tv, f"TH_bg({name})")
    elif mode == "M8_leaky_Cbar7_sq_K1_bg":
        for name in base_names:
            if name in {"C7", "Cbar7"}:
                continue
            for tv in theta_vecs[name]:
                add_point(name, tv, f"TH_bg({name})")

    # Seed C7 bulge K(r0) and immediate diagonal polar cut on Cbar7
    add_point("C7", np.full(7, r0), f"seed_C7_unif({r0:.12f})")
    add_cut("Cbar7", np.full(7, r0), f"diag_polar_Cbar7_from_C7({r0:.12f})")

    # Seed Cbar7 depending on mode
    if mode in {"M2_bare_polar", "M4_bare_plus_C5_theta", "M5_noleak_bg_polar", "M5u_noleak_bg_unifonly_polar", "M8_leaky_Cbar7_sq_K1_bg"}:
        for idx, pt in enumerate(extreme_points_k_r0_polar(r0)):
            add_point("Cbar7", pt, f"K(r0)^o_ext_{idx}")
    elif mode == "M6_noleak_bg_thcap":
        W = 1.0 / r0
        add_point("Cbar7", np.full(7, W / 7.0), f"Cbar7_unif_polar({W/7:.12f})")
        for idx, tv in enumerate(theta_vecs["Cbar7"]):
            s = float(np.sum(tv))
            add_point("Cbar7", tv * (W / s) if s > W else tv, f"TH(C7)_cap_{idx}")
    elif mode in {"M3_bare_asym_unif", "M7_noleak_bg_asym_unif"}:
        r1 = 1.0 / (7.0 * r0)
        add_point("Cbar7", np.full(7, r1), f"seed_Cbar7_unif({r1:.12f})")
    elif mode == "M1_bare_clique":
        pass
    else:
        raise ValueError(mode)

    def sync_disjoint_union_cb7_k1() -> int:
        """Exact disjoint union inclusion: conv((C(Cbar7) x {0}) U ({0} x {1})) <= C(Cbar7 ⊔ K_1)."""
        cnt = 0
        for pi in range(len(V["Cbar7"])):
            ext = np.zeros(8, dtype=float)
            ext[:7] = V["Cbar7"][pi]
            if add_point("Cbar7_sq_K1", ext, f"disj_union_ext({V_src['Cbar7'][pi]})"):
                cnt += 1
        # Also uniform-balanced point if r(Cbar7) = r_c: phi = 1/r_c + 1 => r = r_c / (1 + r_c)
        rc_min, _ = get_uniform_bounds("Cbar7")
        if rc_min > 0:
            rb = rc_min / (1.0 + rc_min)
            if add_point("Cbar7_sq_K1", np.full(8, rb), f"disj_union_unif_add({rb:.10f})"):
                cnt += 1
        return cnt

    def get_uniform_bounds(name: str) -> tuple[float, float]:
        g = graphs[name]
        ones = np.ones(g.n)
        Vm = np.column_stack(V[name])
        k = Vm.shape[1]
        c = np.zeros(k + 1)
        c[0] = -1.0
        A_ub = np.hstack([ones[:, None], -Vm])
        b_ub = np.zeros(g.n)
        A_eq = np.zeros((1, k + 1))
        A_eq[0, 1:] = 1.0
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=np.array([1.0]), bounds=(0.0, None), method="highs")
        r_min = float(res.x[0]) if res.success else 0.0
        r_max = min(1.0 / float(np.sum(a)) for a in A[name] if np.sum(a) > 0)
        return r_min, r_max

    def get_bound_record(name: str) -> dict:
        rmin, rmax = get_uniform_bounds(name)
        best_ai = max(range(len(A[name])), key=lambda i: float(np.sum(A[name][i])))
        return {
            "r_min": round(rmin, 9),
            "r_max": round(rmax, 9),
            "phi_min": round(1.0 / rmax, 9) if rmax > 0 else None,
            "phi_max": round(1.0 / rmin, 9) if rmin > 0 else None,
            "binding_cut": A_src[name][best_ai],
            "n_pts": len(V[name]),
            "n_cuts": len(A[name]),
        }

    def check_contradiction(step: str) -> dict | None:
        for name in base_names:
            for pi, p in enumerate(V[name]):
                for ai, a in enumerate(A[name]):
                    val = float(a @ p)
                    if val > 1.0 + 1e-7:
                        return {
                            "step": step,
                            "graph": name,
                            "violation": val,
                            "excess": val - 1.0,
                            "inner_point": [round(float(x), 12) for x in p],
                            "inner_source": V_src[name][pi],
                            "outer_cut": [round(float(x), 12) for x in a],
                            "outer_source": A_src[name][ai],
                        }
        return None

    # Priority product pairs (all pairs involving C7, Cbar7, plus Gate v8 squares and dual pairs)
    product_pairs = [
        ("C7", "Cbar7"),
        ("C7", "C7"),
        ("C5", "C5"),
        ("C9", "C9"),
        ("C9", "Cbar9"),
        ("Pet", "Petbar"),
        ("C7", "C5"),
        ("C7", "Petbar"),
        ("C7", "Pet"),
        ("C7", "C9"),
        ("C7", "Cbar9"),
        ("C7", "Cbar7_sq_K1"),
        ("Cbar7", "Cbar7"),
        ("Cbar7", "C5"),
        ("Cbar7", "Pet"),
        ("Cbar7", "Petbar"),
        ("Cbar7", "C9"),
        ("Cbar7", "Cbar9"),
        ("Cbar7", "Cbar7_sq_K1"),
        ("C5", "Petbar"),
        ("C5", "Cbar7_sq_K1"),
        ("Cbar7_sq_K1", "Pet"),
        ("Cbar7_sq_K1", "C9"),
    ]

    contradiction = check_contradiction("init")
    history = []

    for it in range(1, max_iters + 1):
        if contradiction is not None:
            break
        added_pts = 0
        added_cuts = 0

        # 1. Symmetrize
        for name in base_names:
            for pi in range(len(V[name])):
                if add_point(name, orbit_average(graphs[name], V[name][pi]), f"sym({V_src[name][pi]})"):
                    added_pts += 1
            for ai in range(len(A[name])):
                if add_cut(name, orbit_average(graphs[name], A[name][ai]), f"sym({A_src[name][ai]})"):
                    added_cuts += 1

        # Disjoint union propagation for Cbar7_sq_K1
        added_pts += sync_disjoint_union_cb7_k1()

        contradiction = check_contradiction(f"iter{it}_sym")
        if contradiction is not None:
            break

        # 2. Co-homomorphism pullback/pushforward
        for gname, hname, f in cohom_edges:
            f_arr = np.array(f, dtype=int)
            for pi in range(len(V[hname])):
                if add_point(gname, V[hname][pi][f_arr], f"pull({gname}<={hname})({V_src[hname][pi]})"):
                    added_pts += 1
            nh = graphs[hname].n
            for ai in range(len(A[gname])):
                pf = np.zeros(nh, dtype=float)
                np.add.at(pf, f_arr, A[gname][ai])
                if add_cut(hname, pf, f"push({gname}<={hname})({A_src[gname][ai]})"):
                    added_cuts += 1

        # Non-uniform multiplicity push/pull
        for (gname, hname), mmap_list in nonunif_mults.items():
            gn = graphs[gname].n
            _, rg_max = get_uniform_bounds(gname)
            for f, mult in mmap_list:
                mult_arr = np.array(mult, dtype=float)
                if graphs[gname].vertex_transitive:
                    if add_cut(hname, mult_arr / (gn * rg_max), f"mult_push({gname}<={hname},mu={list(mult)})"):
                        added_cuts += 1
                    best_val = -1.0
                    best_src = ""
                    for pi, p in enumerate(V[hname]):
                        val = float(mult_arr @ p) / gn
                        if val > best_val:
                            best_val = val
                            best_src = V_src[hname][pi]
                    if best_val > 0:
                        if add_point(gname, np.full(gn, best_val), f"mult_pull({gname}<={hname},mu={list(mult)})({best_src})"):
                            added_pts += 1

        contradiction = check_contradiction(f"iter{it}_cohom")
        if contradiction is not None:
            break

        # 3. Kronecker closure + exact MILP separation
        def select_reps(name: str, limit: int = 8) -> list[int]:
            pts = V[name]
            if len(pts) <= limit:
                return list(range(len(pts)))
            scores = [(float(np.sum(p)), i) for i, p in enumerate(pts)]
            scores.sort(reverse=True)
            chosen = {i for _, i in scores[: limit // 2]}
            chosen.add(max(range(len(pts)), key=lambda i: float(np.min(pts[i]))))
            for i in range(len(pts) - 1, -1, -1):
                if len(chosen) >= limit:
                    break
                chosen.add(i)
            return sorted(chosen)

        # Fast exact planted independent sets for large known-alpha products
        planted_isets: dict[tuple[str, str], list[tuple[int, int]]] = {
            ("C9", "Cbar9"): [(i, i) for i in range(9)],
            ("Pet", "Petbar"): [(i, i) for i in range(10)],
            ("C7", "Cbar7"): [(i, i) for i in range(7)],
            ("C5", "C5"): [(i, (2 * i) % 5) for i in range(5)],
            ("C9", "C9"): [
                (0, 0), (0, 2), (0, 4), (0, 6),
                (2, 1), (2, 3), (2, 5), (2, 7),
                (4, 0), (4, 2), (4, 4), (4, 6),
                (6, 1), (6, 3), (6, 5), (6, 7),
            ],
        }
        # Find exact alpha=18 independent set in C9 x C9 by shift formula:
        # C9 has 9 vertices; {(i, 2i mod 9)} has size 9, add {(i, (2i+4) mod 9)}? Check:
        c9_18 = [(i, (2 * i) % 9) for i in range(9)] + [(i, (2 * i + 4) % 9) for i in range(9)]
        def _is_prod_is(ga: Graph, gb: Graph, pts: list[tuple[int, int]]) -> bool:
            for a_i in range(len(pts)):
                u1, v1 = pts[a_i]
                for b_i in range(a_i + 1, len(pts)):
                    u2, v2 = pts[b_i]
                    if ((u1 == u2) or ga.adj[u1, u2]) and ((v1 == v2) or gb.adj[v1, v2]):
                        return False
            return True
        if _is_prod_is(graphs["C9"], graphs["C9"], c9_18):
            planted_isets[("C9", "C9")] = c9_18
        else:
            # Known C9^2 alpha=18: {(0,0),(0,3),(0,6),(1,1),...} or quick shift search
            for s in range(1, 9):
                for m in range(1, 9):
                    cand = [(i, (m * i) % 9) for i in range(9)] + [(i, (m * i + s) % 9) for i in range(9)]
                    if _is_prod_is(graphs["C9"], graphs["C9"], cand):
                        planted_isets[("C9", "C9")] = cand
                        break
                if len(planted_isets[("C9", "C9")]) == 18:
                    break

        for ga_name, gb_name in product_pairs:
            ga, gb = graphs[ga_name], graphs[gb_name]
            ra_min, _ = get_uniform_bounds(ga_name)
            rb_min, _ = get_uniform_bounds(gb_name)
            if (ga_name, gb_name) in planted_isets and ga.n * gb.n >= 81:
                iset_u = planted_isets[(ga_name, gb_name)]
                val_u = len(iset_u) * ra_min * rb_min
            else:
                tlim = 10.0 if ga.n * gb.n <= 56 else 1.5
                val_u, iset_u = mwis_product_milp(ga, gb, np.full(ga.n, ra_min), np.full(gb.n, rb_min), time_limit=tlim)
            if val_u > 1.0 + 1e-7:
                contradiction = {
                    "step": f"iter{it}_kron_unif",
                    "graph": f"{ga_name}_x_{gb_name}",
                    "violation": val_u,
                    "excess": val_u - 1.0,
                    "r_a": ra_min,
                    "r_b": rb_min,
                    "alpha_used": len(iset_u),
                    "iset": iset_u,
                    "outer_source": f"MILP_MWIS({ga_name}x{gb_name})",
                }
                break
            if iset_u:
                ca = np.zeros(ga.n)
                cb = np.zeros(gb.n)
                for u, v in iset_u:
                    ca[u] += rb_min
                    cb[v] += ra_min
                if add_cut(ga_name, ca, f"kron_cut({ga_name}<-{gb_name}_unif,alpha={len(iset_u)})"):
                    added_cuts += 1
                if add_cut(gb_name, cb, f"kron_cut({gb_name}<-{ga_name}_unif,alpha={len(iset_u)})"):
                    added_cuts += 1

            if check_nonunif_pairs and {ga_name, gb_name}.issubset({"C7", "Cbar7", "C5", "Cbar7_sq_K1"}):
                reps_a = select_reps(ga_name, limit=10)
                reps_b = select_reps(gb_name, limit=10)
                for ia in reps_a:
                    pa = V[ga_name][ia]
                    if np.std(pa) < 1e-9:
                        continue
                    for ib in reps_b:
                        pb = V[gb_name][ib]
                        val, iset = mwis_product_milp(ga, gb, pa, pb, time_limit=5.0)
                        if val > 1.0 + 1e-7:
                            contradiction = {
                                "step": f"iter{it}_kron_nonunif",
                                "graph": f"{ga_name}_x_{gb_name}",
                                "violation": val,
                                "excess": val - 1.0,
                                "inner_a": [round(float(x), 10) for x in pa],
                                "inner_a_src": V_src[ga_name][ia],
                                "inner_b": [round(float(x), 10) for x in pb],
                                "inner_b_src": V_src[gb_name][ib],
                                "iset": iset,
                                "outer_source": f"MILP_MWIS({ga_name}x{gb_name})",
                            }
                            break
                        ca = np.zeros(ga.n)
                        cb = np.zeros(gb.n)
                        for u, v in iset:
                            ca[u] += pb[v]
                            cb[v] += pa[u]
                        if add_cut(ga_name, ca, f"kron_nonunif({ga_name}<-{gb_name}:{V_src[gb_name][ib]})"):
                            added_cuts += 1
                        if add_cut(gb_name, cb, f"kron_nonunif({gb_name}<-{ga_name}:{V_src[ga_name][ia]})"):
                            added_cuts += 1
                    if contradiction is not None:
                        break
            if contradiction is not None:
                break

        if contradiction is None:
            contradiction = check_contradiction(f"iter{it}_post_kron")

        history.append({
            "iter": it,
            "added_pts": added_pts,
            "added_cuts": added_cuts,
        })
        if contradiction is not None or (added_pts == 0 and added_cuts == 0):
            break

    final_bounds = {nm: get_bound_record(nm) for nm in base_names}

    # Check if final_bounds allow a uniform assignment passing Gate v8 19-key inequalities
    v8_check = None
    if contradiction is None:
        # Check r_max vs known lower bounds (phi_min <= phi_max)
        incompat = []
        for nm in base_names:
            fb = final_bounds[nm]
            if fb["r_min"] > fb["r_max"] + 1e-9:
                incompat.append((nm, fb["r_min"], fb["r_max"]))
        # Check Gate v8 uniform interval feasibility with C7 = 1/r0
        v8_check = {
            "inconsistent_intervals": incompat,
            "C7_interval": [final_bounds["C7"]["phi_min"], final_bounds["C7"]["phi_max"]],
            "Cbar7_interval": [final_bounds["Cbar7"]["phi_min"], final_bounds["Cbar7"]["phi_max"]],
            "C5_interval": [final_bounds["C5"]["phi_min"], final_bounds["C5"]["phi_max"]],
            "C9_interval": [final_bounds["C9"]["phi_min"], final_bounds["C9"]["phi_max"]],
            "Cbar9_interval": [final_bounds["Cbar9"]["phi_min"], final_bounds["Cbar9"]["phi_max"]],
            "C13_interval": [final_bounds["C13"]["phi_min"], final_bounds["C13"]["phi_max"]],
            "Pet_interval": [final_bounds["Pet"]["phi_min"], final_bounds["Pet"]["phi_max"]],
            "Petbar_interval": [final_bounds["Petbar"]["phi_min"], final_bounds["Petbar"]["phi_max"]],
            "Cbar7_sq_K1_interval": [final_bounds["Cbar7_sq_K1"]["phi_min"], final_bounds["Cbar7_sq_K1"]["phi_max"]],
            "Cbar7_le_C5_feasible": final_bounds["Cbar7"]["phi_min"] <= final_bounds["C5"]["phi_max"] + 1e-9,
            "Cbar9_le_Cbar7_feasible": final_bounds["Cbar9"]["phi_min"] <= final_bounds["Cbar7"]["phi_max"] + 1e-9,
            "C5_le_C7_feasible": final_bounds["C5"]["phi_min"] <= final_bounds["C7"]["phi_max"] + 1e-9,
            "C7_le_C9_feasible": final_bounds["C7"]["phi_min"] <= final_bounds["C9"]["phi_max"] + 1e-9,
            "C7_le_Pet_feasible": final_bounds["C7"]["phi_min"] <= final_bounds["Pet"]["phi_max"] + 1e-9,
            "C9_Cbar9_max_prod": round(final_bounds["C9"]["phi_max"] * final_bounds["Cbar9"]["phi_max"], 9),
            "Pet_Petbar_max_prod": round(final_bounds["Pet"]["phi_max"] * final_bounds["Petbar"]["phi_max"], 9),
            "C7_Cbar7_max_prod": round(final_bounds["C7"]["phi_max"] * final_bounds["Cbar7"]["phi_max"], 9),
        }

    return {
        "mode": mode,
        "r0": round(r0, 12),
        "phi_C7_seed": round(1.0 / r0, 12),
        "status": "CONTRADICTION" if contradiction is not None else "FIXED_POINT",
        "iterations": len(history),
        "contradiction": contradiction,
        "v8_check": v8_check,
        "final_bounds": final_bounds,
        "history": history,
    }


def main() -> None:
    graphs = build_graphs()
    base_names = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "Cbar7_sq_K1",
    ]
    cohom_edges: list[tuple[str, str, tuple[int, ...]]] = []
    for a in base_names:
        for b in base_names:
            if a == b:
                continue
            ga, gb = graphs[a], graphs[b]
            if ga.n > 10 and gb.n > 10:
                continue
            maps = find_cohom_maps(ga, gb, limit=1)
            if maps:
                assert verify_cohom(ga, gb, maps[0])
                cohom_edges.append((a, b, maps[0]))

    nonunif_mults: dict[tuple[str, str], list[tuple[tuple[int, ...], tuple[int, ...]]]] = {}
    key_pairs = [
        ("Cbar7", "C5"), ("C5", "C7"), ("Cbar7", "C7"), ("P6", "C7"),
        ("Cbar7", "Petbar"), ("C5", "Petbar"), ("Cbar9", "Cbar7"),
        ("C7", "C9"), ("C7", "Pet"), ("Cbar7_sq_K1", "C9"),
        ("Cbar7_sq_K1", "Pet"), ("Petbar", "Cbar7_sq_K1"),
    ]
    for a, b in key_pairs:
        ml = find_nonuniform_cohom_maps(graphs[a], graphs[b], max_distinct_mults=40)
        if ml:
            nonunif_mults[(a, b)] = ml

    theta_vecs = precompute_nonunif_theta(graphs, base_names)

    modes = [
        "M5u_noleak_bg_unifonly_polar",
        "M5_noleak_bg_polar",
        "M6_noleak_bg_thcap",
        "M7_noleak_bg_asym_unif",
        "M8_leaky_Cbar7_sq_K1_bg",
    ]
    r0_lean = 1.0 / THETA_LOWER_LEAN
    results = []
    for mode in modes:
        print(f"\n=== {mode} (r0={r0_lean:.10f}, phi={THETA_LOWER_LEAN:.6f}) ===")
        res = run_mode(
            mode=mode,
            r0=r0_lean,
            graphs=graphs,
            base_names=base_names,
            cohom_edges=cohom_edges,
            nonunif_mults=nonunif_mults,
            theta_vecs=theta_vecs,
            max_iters=6,
            check_nonunif_pairs=(mode not in {"M5u_noleak_bg_unifonly_polar"}),
        )
        print(f"  STATUS={res['status']} iters={res['iterations']}")
        if res["contradiction"]:
            c = res["contradiction"]
            print(f"  CONTRADICTION at {c['step']} on {c['graph']}: val={c['violation']:.10f} (excess={c['excess']:.10f})")
            print(f"    inner={c.get('inner_source', c.get('inner_a_src'))}")
            print(f"    outer={c.get('outer_source')}")
        else:
            for nm in ("C7", "Cbar7", "C5", "C9", "Cbar9", "C13", "Pet", "Petbar", "Cbar7_sq_K1"):
                fb = res["final_bounds"][nm]
                print(
                    f"    {nm:12s}: phi=[{fb['phi_min']:.6f}, {fb['phi_max']:.6f}] "
                    f"r=[{fb['r_min']:.6f}, {fb['r_max']:.6f}] "
                    f"(p={fb['n_pts']}, c={fb['n_cuts']}) | {fb['binding_cut']}"
                )
        results.append(res)

    # Exact sensitivity check on M5_noleak_bg_polar at r0 = 0.3015, 0.302, 0.304, and control 1/vartheta(C7)
    sweep = []
    for label, r0_val in (
        ("ctrl_theta", R_THETA_C7),
        ("just_above_theta", 0.3015),
        ("mid_0.304", 0.304),
        ("lean_lb", r0_lean),
    ):
        print(f"\n=== SWEEP M5_noleak_bg_polar [{label}] r0={r0_val:.10f} (phi={1/r0_val:.6f}) ===")
        res = run_mode(
            mode="M5_noleak_bg_polar",
            r0=r0_val,
            graphs=graphs,
            base_names=base_names,
            cohom_edges=cohom_edges,
            nonunif_mults=nonunif_mults,
            theta_vecs=theta_vecs,
            max_iters=6,
            check_nonunif_pairs=True,
        )
        res["label"] = label
        print(f"  STATUS={res['status']} iters={res['iterations']}")
        if res["contradiction"]:
            c = res["contradiction"]
            print(f"  CONTRADICTION at {c['step']} on {c['graph']}: val={c['violation']:.10f} (excess={c['excess']:.10f})")
            print(f"    inner={c.get('inner_source', c.get('inner_a_src'))}")
            print(f"    outer={c.get('outer_source')}")
        else:
            for nm in ("C7", "Cbar7", "C5", "C9", "Cbar9", "Cbar7_sq_K1"):
                fb = res["final_bounds"][nm]
                print(f"    {nm:12s}: phi=[{fb['phi_min']:.6f}, {fb['phi_max']:.6f}] | {fb['binding_cut']}")
        sweep.append(res)

    out_path = Path(__file__).resolve().parent / "deep_closure.json"
    out_path.write_text(json.dumps({"modes": results, "m5_sweep": sweep}, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
