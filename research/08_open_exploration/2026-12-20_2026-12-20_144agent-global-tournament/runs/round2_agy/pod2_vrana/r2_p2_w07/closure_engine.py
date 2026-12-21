#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact Galois-connected Kronecker + anti-blocking + co-homomorphism closure
operator across the 19 Gate v8 graphs + Cbar7 sqcup K_1.

Tracks for each base graph G:
  - Inner body C(G) = conv(V_G)^down (list of nonnegative points in R^n)
  - Outer body D(G) = {x >= 0 : a^T x <= 1 for all a in A_G}

Every inner point and every outer cut carries provenance (how it was derived).
Separations of Kronecker products G ⊠ H use exact MILP maximum-weight independent
set (scipy.optimize.milp) with explicit independence verification.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

from graph_lab import (
    R_SQRT5,
    R_THETA_C7,
    R_THETA_CBAR7,
    R_UPPER_LEAN,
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


def is_independent_set(g: Graph, idx: list[int]) -> bool:
    for i in range(len(idx)):
        u = idx[i]
        for j in range(i + 1, len(idx)):
            if g.adj[u, idx[j]]:
                return False
    return True


def mwis_milp(g: Graph, weights: np.ndarray, time_limit: float = 10.0) -> tuple[float, list[int]]:
    """Exact maximum-weight independent set via HiGHS MILP on graph g."""
    n = g.n
    w = np.asarray(weights, dtype=float)
    # Build edge constraints: x_u + x_v <= 1
    rows, cols, data = [], [], []
    row = 0
    for u in range(n):
        for v in range(u + 1, n):
            if g.adj[u, v]:
                rows.extend([row, row])
                cols.extend([u, v])
                data.extend([1.0, 1.0])
                row += 1
    if row == 0:
        idx = [i for i in range(n) if w[i] > 0]
        return float(np.sum(w[idx])), idx
    A = csc_matrix((data, (rows, cols)), shape=(row, n))
    lc = LinearConstraint(A, lb=-np.inf, ub=np.ones(row))
    res = milp(
        c=-w,
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=lc,
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        raise RuntimeError(f"MILP failed on {g.name}: {res.message}")
    sol = np.rint(res.x).astype(int)
    idx = [i for i in range(n) if sol[i] == 1]
    assert is_independent_set(g, idx), f"MILP returned non-IS on {g.name}"
    val = float(np.sum(w[idx]))
    return val, idx


def mwis_product_milp(
    ga: Graph,
    gb: Graph,
    wa: np.ndarray,
    wb: np.ndarray,
    time_limit: float = 15.0,
) -> tuple[float, list[tuple[int, int]]]:
    """Exact MWIS on strong product ga ⊠ gb with product weights wa ⊗ wb."""
    na, nb = ga.n, gb.n
    n = na * nb
    w = np.outer(wa, wb).ravel()
    # Skip zero-weight vertices for speed!
    active = [i for i in range(n) if w[i] > 1e-12]
    if not active:
        return 0.0, []
    m = len(active)
    w_act = w[active]
    coords = [(i // nb, i % nb) for i in active]
    rows, cols, data = [], [], []
    row = 0
    for p in range(m):
        u1, v1 = coords[p]
        for q in range(p + 1, m):
            u2, v2 = coords[q]
            adj_a = (u1 == u2) or bool(ga.adj[u1, u2])
            if not adj_a:
                continue
            adj_b = (v1 == v2) or bool(gb.adj[v1, v2])
            if adj_b:
                rows.extend([row, row])
                cols.extend([p, q])
                data.extend([1.0, 1.0])
                row += 1
    if row == 0:
        return float(np.sum(w_act)), coords
    A = csc_matrix((data, (rows, cols)), shape=(row, m))
    lc = LinearConstraint(A, lb=-np.inf, ub=np.ones(row))
    res = milp(
        c=-w_act,
        integrality=np.ones(m, dtype=int),
        bounds=Bounds(np.zeros(m), np.ones(m)),
        constraints=lc,
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        raise RuntimeError(f"Product MILP failed on {ga.name} x {gb.name}: {res.message}")
    sol = np.rint(res.x).astype(int)
    chosen = [coords[p] for p in range(m) if sol[p] == 1]
    # Verify independence strictly
    for i in range(len(chosen)):
        u1, v1 = chosen[i]
        for j in range(i + 1, len(chosen)):
            u2, v2 = chosen[j]
            adj_a = (u1 == u2) or bool(ga.adj[u1, u2])
            adj_b = (v1 == v2) or bool(gb.adj[v1, v2])
            assert not (adj_a and adj_b), f"Non-IS in {ga.name} x {gb.name}"
    val = float(sum(wa[u] * wb[v] for u, v in chosen))
    return val, chosen


def graph_aut_generators(g: Graph) -> list[tuple[int, ...]]:
    """Cheap deterministic symmetry subgroup generators for our known graphs."""
    n = g.n
    gens: list[tuple[int, ...]] = []
    if g.name in {"C4", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13"}:
        # Dihedral D_n
        gens.append(tuple((i + 1) % n for i in range(n)))
        gens.append(tuple((-i) % n for i in range(n)))
    elif g.name == "Cbar7_sq_K1":
        gens.append(tuple([(i + 1) % 7 for i in range(7)] + [7]))
        gens.append(tuple([(-i) % 7 for i in range(7)] + [7]))
    elif g.name in {"P3", "P6"}:
        gens.append(tuple(n - 1 - i for i in range(n)))
    elif g.name in {"K_2", "Kbar_2", "Kbar_3", "Kbar_4"}:
        for i in range(n - 1):
            p = list(range(n))
            p[i], p[i + 1] = p[i + 1], p[i]
            gens.append(tuple(p))
    elif g.name in {"Pet", "Petbar"}:
        import itertools
        verts = list(itertools.combinations(range(5), 2))
        vidx = {v: i for i, v in enumerate(verts)}
        for s in ((1, 2, 3, 4, 0), (1, 0, 2, 3, 4)):
            p = []
            for v in verts:
                nv = tuple(sorted((s[v[0]], s[v[1]])))
                p.append(vidx[nv])
            gens.append(tuple(p))
    return gens


def orbit_average(g: Graph, v: np.ndarray) -> np.ndarray:
    """Average vector v over vertex orbits (for VT graphs this is uniform)."""
    if g.vertex_transitive:
        return np.full(g.n, float(np.mean(v)), dtype=float)
    if g.name == "Cbar7_sq_K1":
        out = np.empty(8, dtype=float)
        out[:7] = float(np.mean(v[:7]))
        out[7] = float(v[7])
        return out
    if g.name in {"P3", "P6"}:
        return 0.5 * (v + v[::-1])
    return v.copy()


def is_redundant_cut(cuts: list[np.ndarray], new_a: np.ndarray, tol: float = 1e-9) -> bool:
    """Check if new_a^T x <= 1 is implied by existing cuts and x >= 0.
    By Farkas, new_a <= sum lambda_i a_i with lambda >= 0.
    Equivalently: max {new_a^T x : x >= 0, A x <= 1} <= 1 + tol.
    """
    if not cuts:
        return False
    A = np.vstack(cuts)
    res = linprog(-new_a, A_ub=A, b_ub=np.ones(len(cuts)), bounds=(0.0, None), method="highs")
    if not res.success:
        return False
    return (-float(res.fun)) <= 1.0 + tol


def is_in_corner(verts: list[np.ndarray], p: np.ndarray, tol: float = 1e-9) -> bool:
    """Check if p in conv(verts)^down: exists lambda >= 0, sum lambda = 1, V^T lambda >= p."""
    if not verts:
        return False
    V = np.column_stack(verts)  # (n, k)
    k = V.shape[1]
    res = linprog(
        np.zeros(k),
        A_ub=-V,
        b_ub=-p,
        A_eq=np.ones((1, k)),
        b_eq=np.array([1.0]),
        bounds=(0.0, None),
        method="highs",
    )
    return bool(res.success)


def extreme_points_k_r0_polar(r0: float) -> list[np.ndarray]:
    """Enumerate extreme points of K(r0)^o = {b >= 0 : b_i+b_{i+1}<=1, sum b <= 1/r0} on C7."""
    # Exact vertex enumeration via facet combinations or sampling extremal rays + LP.
    # For C7, let W = 1/r0 in (3, 3.5]. Every extreme point is in STAB(C7) or lies on sum b = W.
    W = 1.0 / r0
    pts: list[np.ndarray] = []
    # STAB(C7) vertices (independent sets)
    c7 = build_graphs()["C7"]
    for iset in maximal_independent_sets(c7):
        v = np.zeros(7)
        for i in iset:
            v[i] = 1.0
        pts.append(v)
    # Fractional extreme points on sum b = W:
    # A vertex of a 7D polytope has 7 active inequalities among:
    #   b_i >= 0 (7), b_i + b_{i+1} <= 1 (7), sum b <= W (1).
    # Total 15 constraints; C(15, 7) = 6435 (trivial to enumerate exactly!).
    rows = []
    rhs = []
    for i in range(7):
        r = np.zeros(7)
        r[i] = -1.0
        rows.append(r)
        rhs.append(0.0)
    for i in range(7):
        r = np.zeros(7)
        r[i] = 1.0
        r[(i + 1) % 7] = 1.0
        rows.append(r)
        rhs.append(1.0)
    rows.append(np.ones(7))
    rhs.append(W)
    A = np.vstack(rows)
    b = np.array(rhs)
    import itertools
    for comb in itertools.combinations(range(14), 6):
        idxs = comb + (14,)
        M = A[list(idxs), :]
        if abs(np.linalg.det(M)) < 1e-10:
            continue
        x = np.linalg.solve(M, b[list(idxs)])
        if np.all(A @ x <= b + 1e-10) and np.all(x >= -1e-10):
            x = np.maximum(0.0, x)
            if not any(np.linalg.norm(x - y, np.inf) < 1e-8 for y in pts):
                pts.append(x)
    return pts


def run_closure(
    mode: str,
    r0: float,
    graphs: dict[str, Graph],
    base_names: list[str],
    cohom_edges: list[tuple[str, str, tuple[int, ...]]],
    nonunif_mults: dict[tuple[str, str], list[tuple[tuple[int, ...], tuple[int, ...]]]],
    theta_vecs: dict[str, list[np.ndarray]],
    use_paley17: bool = False,
    max_iters: int = 8,
) -> dict:
    """Run iterative Galois-connected closure operator."""
    # Inner vertices V[name], outer cuts A[name]
    V: dict[str, list[np.ndarray]] = {}
    V_src: dict[str, list[str]] = {}
    A: dict[str, list[np.ndarray]] = {}
    A_src: dict[str, list[str]] = {}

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

    # Initialize outer bodies D^(0)(G) = STAB(G)^o
    for name in base_names:
        g = graphs[name]
        A[name] = []
        A_src[name] = []
        for iset in maximal_independent_sets(g):
            v = np.zeros(g.n)
            for i in iset:
                v[i] = 1.0
            A[name].append(v)
            A_src[name].append(f"MIS({name}):{list(iset)}")

    # Initialize inner bodies C^(0)(G)
    for name in base_names:
        g = graphs[name]
        V[name] = []
        V_src[name] = []
        # Always include maximal cliques (CLIQUE(G) <= C(G))
        for cl in maximal_cliques(g):
            v = np.zeros(g.n)
            for i in cl:
                v[i] = 1.0
            V[name].append(v)
            V_src[name].append(f"MC({name}):{list(cl)}")

    # Mode-specific background & seed
    if mode in {"S3_bg_theta_polar", "S4_bg_theta_thcap", "S5_asym_uniform_theta", "S6_bg_theta_C7bar_clique"}:
        for name in base_names:
            if name in {"C7", "Cbar7"}:
                continue
            for tv in theta_vecs[name]:
                add_point(name, tv, f"TH_bg({name})")

    # Seed on C7: K(r0) = conv(CLIQUE(C7) U {r0 * 1})^down
    add_point("C7", np.full(7, r0), f"seed_C7_unif({r0:.10f})")
    # Cut on Cbar7 immediately from r0 * 1 in C(C7) and diag of C7 x Cbar7
    add_cut("Cbar7", np.full(7, r0), f"diag_polar_from_seed_C7({r0:.10f})")

    if mode in {"S2_minimal_polar", "S3_bg_theta_polar"}:
        # C(Cbar7) = K(r0)^o (maximal polar compatible with K(r0))
        k_pts = extreme_points_k_r0_polar(r0)
        for idx, pt in enumerate(k_pts):
            add_point("Cbar7", pt, f"K(r0)^o_ext_{idx}")
    elif mode == "S4_bg_theta_thcap":
        # C(Cbar7) includes uniform r1 = 1/(7*r0) and clipped TH(C7) points scaled to sum <= 1/r0
        W = 1.0 / r0
        add_point("Cbar7", np.full(7, W / 7.0), f"Cbar7_unif_polar({W/7:.10f})")
        for idx, tv in enumerate(theta_vecs["Cbar7"]):
            s = float(np.sum(tv))
            if s > W:
                add_point("Cbar7", tv * (W / s), f"TH(C7)_scaled_{idx}")
            else:
                add_point("Cbar7", tv, f"TH(C7)_{idx}")
    elif mode in {"S5_asym_uniform_theta", "S5b_asym_uniform_clique"}:
        r1 = 1.0 / (7.0 * r0)
        add_point("Cbar7", np.full(7, r1), f"seed_Cbar7_unif({r1:.10f})")
    elif mode in {"S1_minimal_clique", "S6_bg_theta_C7bar_clique"}:
        # Leave C(Cbar7) at CLIQUE(Cbar7)
        pass
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Optional: check exact Vrana disjoint union additivity on Cbar7_sq_K1
    # (phi(Cbar7 sq K1) = phi(Cbar7) + 1) — tracked separately in report, NOT forced initially.

    contradiction = None
    history = []

    def check_contradiction(step_label: str) -> dict | None:
        for name in base_names:
            for pi, p in enumerate(V[name]):
                for ai, a in enumerate(A[name]):
                    val = float(a @ p)
                    if val > 1.0 + 1e-7:
                        return {
                            "step": step_label,
                            "graph": name,
                            "violation": val,
                            "excess": val - 1.0,
                            "inner_point": [round(float(x), 12) for x in p],
                            "inner_source": V_src[name][pi],
                            "outer_cut": [round(float(x), 12) for x in a],
                            "outer_source": A_src[name][ai],
                        }
        return None

    def get_uniform_bounds(name: str) -> tuple[float, float]:
        g = graphs[name]
        ones = np.ones(g.n)
        # r_min = max r s.t. r * 1 in conv(V)^down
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

    def get_uniform_bounds_with_src(name: str) -> tuple[float, float, str]:
        r_min, r_max = get_uniform_bounds(name)
        best_ai = max(range(len(A[name])), key=lambda i: float(np.sum(A[name][i])))
        return r_min, r_max, A_src[name][best_ai]

    contradiction = check_contradiction("init")

    # Select priority cross-products to separate via exact MILP
    product_pairs = [
        ("C7", "Cbar7"),
        ("C7", "C7"),
        ("C5", "C5"),
        ("C7", "C5"),
        ("C7", "Petbar"),
        ("C7", "Pet"),
        ("C7", "Cbar7_sq_K1"),
        ("Cbar7", "C5"),
        ("Cbar7", "Cbar7"),
        ("Cbar7", "Pet"),
        ("Cbar7", "Petbar"),
        ("Cbar7", "Cbar7_sq_K1"),
        ("Cbar7", "C9"),
        ("Cbar7", "Cbar9"),
        ("C7", "C9"),
        ("C7", "Cbar9"),
        ("C5", "Petbar"),
        ("C5", "Cbar7_sq_K1"),
        ("Pet", "Petbar"),
        ("C9", "Cbar9"),
        ("C9", "C9"),
    ]

    for it in range(1, max_iters + 1):
        if contradiction is not None:
            break
        added_pts = 0
        added_cuts = 0

        # 1. Symmetrize: add orbit-averaged representatives of every inner point & outer cut
        for name in base_names:
            for pi in range(len(V[name])):
                avg_p = orbit_average(graphs[name], V[name][pi])
                if add_point(name, avg_p, f"sym({V_src[name][pi]})"):
                    added_pts += 1
            for ai in range(len(A[name])):
                avg_a = orbit_average(graphs[name], A[name][ai])
                if add_cut(name, avg_a, f"sym({A_src[name][ai]})"):
                    added_cuts += 1

        contradiction = check_contradiction(f"iter{it}_sym")
        if contradiction is not None:
            break

        # 2. Co-homomorphism pullback (inner H -> G) & pushforward (outer G -> H)
        for gname, hname, f in cohom_edges:
            f_arr = np.array(f, dtype=int)
            # Inner pullback: p in V[h] => p[f] in V[g]
            for pi in range(len(V[hname])):
                pb = V[hname][pi][f_arr]
                if add_point(gname, pb, f"pull({gname}<={hname})({V_src[hname][pi]})"):
                    added_pts += 1
            # Outer pushforward: a in A[g] => f_* a in A[h]
            nh = graphs[hname].n
            for ai in range(len(A[gname])):
                pf = np.zeros(nh, dtype=float)
                np.add.at(pf, f_arr, A[gname][ai])
                if add_cut(hname, pf, f"push({gname}<={hname})({A_src[gname][ai]})"):
                    added_cuts += 1

        # Also test non-uniform multiplicity vectors of co-homomorphisms on orbit-averaged bounds
        for (gname, hname), mmap_list in nonunif_mults.items():
            # For each f: G <= H, for any p in V[H]: avg(p[f]) * 1_G in C(G)
            # and for any a in A[G] (if uniform = 1/(|G|*r_max(G))): mu_f . x <= |G| * r_max(G)
            gn = graphs[gname].n
            _, rg_max = get_uniform_bounds(gname)
            for f, mult in mmap_list:
                # Pullback average
                f_arr = np.array(f, dtype=int)
                mult_arr = np.array(mult, dtype=float)
                if graphs[gname].vertex_transitive:
                    cut = mult_arr / (gn * rg_max)
                    if add_cut(hname, cut, f"mult_push({gname}<={hname},mu={list(mult)})"):
                        added_cuts += 1
                # Pullback best vertex from H
                if len(V[hname]) > 0:
                    best_val = -1.0
                    best_p = None
                    best_src = ""
                    for pi, p in enumerate(V[hname]):
                        val = float(mult_arr @ p) / gn
                        if val > best_val:
                            best_val = val
                            best_p = p
                            best_src = V_src[hname][pi]
                    if best_p is not None and graphs[gname].vertex_transitive:
                        if add_point(gname, np.full(gn, best_val), f"mult_pull({gname}<={hname},mu={list(mult)})({best_src})"):
                            added_pts += 1

        contradiction = check_contradiction(f"iter{it}_cohom")
        if contradiction is not None:
            break

        # 3. Kronecker closure + exact MILP separation on cross-products
        # Keep representative set per graph (uniform + highest L1 + newest few extreme) to stay brisk
        def select_reps(name: str, limit: int = 8) -> list[int]:
            pts = V[name]
            if len(pts) <= limit:
                return list(range(len(pts)))
            # Always include uniform max, top L1 points, and most recent points
            scores = [(float(np.sum(p)), i) for i, p in enumerate(pts)]
            scores.sort(reverse=True)
            chosen = {i for _, i in scores[: limit // 2]}
            # uniform-est
            unif_best = max(range(len(pts)), key=lambda i: float(np.min(pts[i])))
            chosen.add(unif_best)
            for i in range(len(pts) - 1, -1, -1):
                if len(chosen) >= limit:
                    break
                chosen.add(i)
            return sorted(chosen)

        for ga_name, gb_name in product_pairs:
            ga, gb = graphs[ga_name], graphs[gb_name]
            reps_a = select_reps(ga_name, limit=8 if ga.n <= 10 else 3)
            reps_b = select_reps(gb_name, limit=8 if gb.n <= 10 else 3)
            # Always ensure uniform max points are checked first
            ra_min, _ = get_uniform_bounds(ga_name)
            rb_min, _ = get_uniform_bounds(gb_name)
            wa_u = np.full(ga.n, ra_min)
            wb_u = np.full(gb.n, rb_min)
            val_u, iset_u = mwis_product_milp(ga, gb, wa_u, wb_u)
            if val_u > 1.0 + 1e-7:
                contradiction = {
                    "step": f"iter{it}_kron_unif",
                    "graph": f"{ga_name}_x_{gb_name}",
                    "violation": val_u,
                    "excess": val_u - 1.0,
                    "r_a": ra_min,
                    "r_b": rb_min,
                    "alpha_used": len(iset_u),
                    "iset_sample": iset_u[:20],
                    "outer_source": f"MILP_MWIS({ga_name}x{gb_name})",
                }
                break
            # Even if not violated, add implied cut on ga and gb from uniform b_other
            if len(iset_u) > 0:
                ca = np.zeros(ga.n)
                cb = np.zeros(gb.n)
                for u, v in iset_u:
                    ca[u] += rb_min
                    cb[v] += ra_min
                if add_cut(ga_name, ca, f"kron_cut({ga_name}<-{gb_name}_unif,alpha={len(iset_u)})"):
                    added_cuts += 1
                if add_cut(gb_name, cb, f"kron_cut({gb_name}<-{ga_name}_unif,alpha={len(iset_u)})"):
                    added_cuts += 1

            # Now test non-uniform pairs (focus on C7, Cbar7, C5, Cbar7_sq_K1)
            if {ga_name, gb_name}.issubset({"C7", "Cbar7", "C5", "Cbar7_sq_K1", "Pet", "Petbar"}):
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
                        # Add induced valid cuts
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

        # 4. Record summary
        bounds = {}
        for name in ("C7", "Cbar7", "C5", "Pet", "Petbar", "C9", "Cbar9", "C13", "P6", "Cbar7_sq_K1"):
            rmin, rmax = get_uniform_bounds(name)
            bounds[name] = {
                "r_min": round(rmin, 9),
                "r_max": round(rmax, 9),
                "phi_min": round(1.0 / rmax, 9) if rmax > 0 else None,
                "phi_max": round(1.0 / rmin, 9) if rmin > 0 else None,
                "n_pts": len(V[name]),
                "n_cuts": len(A[name]),
            }
        history.append({
            "iter": it,
            "added_pts": added_pts,
            "added_cuts": added_cuts,
            "bounds": bounds,
        })
        if contradiction is not None:
            break
        if added_pts == 0 and added_cuts == 0:
            break

    # Optional Paley(17) diagnostic check
    paley_check = None
    if use_paley17:
        p17 = make_paley(17)
        th_p17, _, _ = lovasz_theta_weighted(p17, np.ones(17))
        rc7, _ = get_uniform_bounds("C7")
        rc7b, _ = get_uniform_bounds("Cbar7")
        # Also check C7 x Paley(17) and Cbar7 x Paley(17) with Paley(17) at 1/sqrt(17)
        r_p17 = 1.0 / th_p17
        val_c7, iset_c7 = mwis_product_milp(graphs["C7"], p17, np.full(7, rc7), np.full(17, r_p17), time_limit=15.0)
        val_c7b, iset_c7b = mwis_product_milp(graphs["Cbar7"], p17, np.full(7, rc7b), np.full(17, r_p17), time_limit=15.0)
        paley_check = {
            "theta_paley17": round(th_p17, 10),
            "C7_x_Paley17_alpha_witness": len(iset_c7),
            "C7_x_Paley17_weight": round(val_c7, 10),
            "Cbar7_x_Paley17_alpha_witness": len(iset_c7b),
            "Cbar7_x_Paley17_weight": round(val_c7b, 10),
        }

    final_bounds = {}
    for name in base_names:
        rmin, rmax, bsrc = get_uniform_bounds_with_src(name)
        final_bounds[name] = {
            "r_min": round(rmin, 9),
            "r_max": round(rmax, 9),
            "phi_min": round(1.0 / rmax, 9) if rmax > 0 else None,
            "phi_max": round(1.0 / rmin, 9) if rmin > 0 else None,
            "binding_cut_src": bsrc,
            "n_pts": len(V[name]),
            "n_cuts": len(A[name]),
        }

    return {
        "mode": mode,
        "r0": r0,
        "phi_C7_seed": 1.0 / r0,
        "status": "CONTRADICTION" if contradiction is not None else "FIXED_POINT",
        "iterations": len(history),
        "contradiction": contradiction,
        "final_bounds": final_bounds,
        "history": history,
        "paley17_check": paley_check,
    }


def precompute_theta_vecs(graphs: dict[str, Graph], base_names: list[str]) -> dict[str, list[np.ndarray]]:
    out: dict[str, list[np.ndarray]] = {}
    for name in base_names:
        g = graphs[name]
        vecs = []
        # Uniform optimizer
        _, b_unif, _ = lovasz_theta_weighted(g, np.ones(g.n))
        vecs.append(b_unif)
        if name == "Cbar7_sq_K1":
            for lam in (0.1, 0.3, 0.5, 0.7, 0.9):
                w = np.array([lam / 7.0] * 7 + [1.0 - lam])
                _, b, _ = lovasz_theta_weighted(g, w)
                vecs.append(b)
        elif name in {"C5", "C7", "Cbar7"}:
            # Sample a few asymmetric weight rays
            for w in (
                np.eye(g.n)[0] + 0.5 * np.ones(g.n),
                np.eye(g.n)[0] + np.eye(g.n)[1] + 0.2 * np.ones(g.n),
                np.eye(g.n)[0] + np.eye(g.n)[2] + 0.2 * np.ones(g.n),
            ):
                _, b, _ = lovasz_theta_weighted(g, w)
                vecs.append(b)
        out[name] = vecs
    return out


def main() -> None:
    graphs = build_graphs()
    base_names = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar",
        "Cbar7_sq_K1",
    ]
    print("Precomputing co-homomorphisms...")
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
    print(f"Found {len(cohom_edges)} co-homomorphism edges.")

    print("Precomputing non-uniform multiplicity vectors on key pairs...")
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
            print(f"  {a} <= {b}: {len(ml)} distinct mult vectors")

    print("Precomputing TH(Gbar) vectors...")
    theta_vecs = precompute_theta_vecs(graphs, base_names)

    results = []
    modes = [
        "S1_minimal_clique",
        "S2_minimal_polar",
        "S3_bg_theta_polar",
        "S4_bg_theta_thcap",
        "S5_asym_uniform_theta",
        "S6_bg_theta_C7bar_clique",
    ]
    r0_test = 1.0 / THETA_LOWER_LEAN  # 0.3068576489...
    for mode in modes:
        print(f"\n=== Running {mode} at r0 = {r0_test:.8f} (phi={THETA_LOWER_LEAN:.6f}) ===")
        res = run_closure(
            mode=mode,
            r0=r0_test,
            graphs=graphs,
            base_names=base_names,
            cohom_edges=cohom_edges,
            nonunif_mults=nonunif_mults,
            theta_vecs=theta_vecs,
            use_paley17=(mode in {"S2_minimal_polar", "S3_bg_theta_polar", "S5_asym_uniform_theta"}),
            max_iters=6,
        )
        print(f"  Status: {res['status']} in {res['iterations']} iters")
        if res["contradiction"]:
            c = res["contradiction"]
            print(f"  CONTRADICTION at {c['step']} on {c['graph']}: val={c['violation']:.8f} (excess={c['excess']:.8f})")
            print(f"    inner_src={c.get('inner_source', c.get('inner_a_src'))}")
            print(f"    outer_src={c.get('outer_source')}")
            if "iset" in c:
                print(f"    |iset|={len(c['iset'])} iset={c['iset'][:15]}")
        else:
            for nm in ("C7", "Cbar7", "C5", "Pet", "Petbar", "C9", "Cbar9", "C13", "Cbar7_sq_K1"):
                fb = res["final_bounds"][nm]
                print(
                    f"    {nm:12s}: r in [{fb['r_min']:.6f}, {fb['r_max']:.6f}] "
                    f"phi in [{fb['phi_min']:.6f}, {fb['phi_max']:.6f}] "
                    f"(pts={fb['n_pts']}, cuts={fb['n_cuts']}) | {fb['binding_cut_src']}"
                )
        if res.get("paley17_check"):
            print(f"  Paley(17): {res['paley17_check']}")
        results.append(res)

    # Sanity control at exact r0 = 1/vartheta(C7) for S3 and S4
    print(f"\n=== CONTROL: S3_bg_theta_polar at exact r0 = 1/vartheta(C7) = {R_THETA_C7:.10f} ===")
    ctrl = run_closure(
        mode="S3_bg_theta_polar",
        r0=R_THETA_C7,
        graphs=graphs,
        base_names=base_names,
        cohom_edges=cohom_edges,
        nonunif_mults=nonunif_mults,
        theta_vecs=theta_vecs,
        use_paley17=False,
        max_iters=4,
    )
    print(f"  Control Status: {ctrl['status']} in {ctrl['iterations']} iters")
    if ctrl["contradiction"]:
        print(f"  UNEXPECTED CONTROL CONTRADICTION: {ctrl['contradiction']}")
    results.append(ctrl)

    out_path = Path(__file__).resolve().parent / "closure_sweep.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
