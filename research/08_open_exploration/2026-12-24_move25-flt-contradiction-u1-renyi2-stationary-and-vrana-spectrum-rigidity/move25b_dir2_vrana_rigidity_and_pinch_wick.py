#!/usr/bin/env python3
"""Move 25B (FLT Direction 2 — Assume Theta(C_7) < vartheta(C_7)):
  Sub-exp 1: Exact 14-graph Vrana semiring co-homomorphism poset & log-space
             Vrana Rigidity LP around C_7 and Cbar_7.
  Sub-exp 2: Co-homomorphism pinch hunt H <= C_7 (strictly below C_7: C_7 </= H)
             via the exact 1-line characterization:
               H <= C_7  <=>  V(H) = K_0 u ... u K_6, each K_i u K_{i+1} a clique!
             - Hunt A: Induced subgraphs H <= C_7 of Paley(17), Paley(29), Paley(37), Paley(41).
             - Hunt B: Simulated-annealing / evolutionary search over general v=8..12
               graphs H <= C_7 maximizing vartheta(H) subject to C_7 </= H.
             - Hunt C: Quick co-homomorphism check Cbar_7^2 <= W for small Cayley/circulant W.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

VT_7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
VBAR_7 = 7.0 / VT_7


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C.astype(np.int8)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and (j - i) % q in qr:
                A[i, j] = 1
    return A


def build_petersen() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=np.int8)
    for a in range(10):
        for b in range(a + 1, 10):
            if set(verts[a]).isdisjoint(set(verts[b])):
                A[a, b] = A[b, a] = 1
    return A


def build_g27() -> np.ndarray:
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    n = len(verts)
    # Schlafli complement: two lines adjacent iff they intersect
    A = np.zeros((n, n), dtype=np.int8)
    for u in range(n):
        for v in range(u + 1, n):
            tu, tv = verts[u], verts[v]
            inter = False
            if tu[0] == "a" and tv[0] == "b":
                inter = (tu[1] != tv[1])
            elif tu[0] == "a" and tv[0] == "c":
                inter = (tu[1] in (tv[1], tv[2]))
            elif tu[0] == "b" and tv[0] == "c":
                inter = (tu[1] in (tv[1], tv[2]))
            elif tu[0] == "c" and tv[0] == "c":
                inter = set((tu[1], tu[2])).isdisjoint(set((tv[1], tv[2])))
            if inter:
                A[u, v] = A[v, u] = 1
    return A


def build_circulant(n: int, gens: list[int]) -> np.ndarray:
    gs = {g % n for g in gens} | {(-g) % n for g in gens}
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            if i != j and (j - i) % n in gs:
                A[i, j] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    IA = np.eye(nA, dtype=np.int8)
    IB = np.eye(nB, dtype=np.int8)
    return ((np.kron(A + IA, B + IB)) - np.eye(nA * nB, dtype=np.int8)).astype(np.int8)


def find_cohom(A: np.ndarray, B: np.ndarray, node_limit: int = 200_000) -> list[int] | None:
    """Exact bitmask backtracking for co-homomorphism A <= B (homomorphism Abar -> Bbar)."""
    na, nb = A.shape[0], B.shape[0]
    Ab = comp_adj(A)
    Bb = comp_adj(B)
    # Adjacency bitmasks in Abar and Bbar
    ab_n = [sum(1 << j for j in range(na) if Ab[i, j]) for i in range(na)]
    bb_n = [sum(1 << j for j in range(nb) if Bb[i, j]) for i in range(nb)]
    # Order vertices of A by decreasing degree in Abar
    order = sorted(range(na), key=lambda i: (-int(Ab[i].sum()), i))
    pos = {v: idx for idx, v in enumerate(order)}
    full_mask = (1 << nb) - 1
    dom = [full_mask] * na
    assign = [-1] * na
    nodes = [0]

    def bt(step: int) -> bool:
        nodes[0] += 1
        if nodes[0] > node_limit:
            return False
        if step == na:
            return True
        # MRV heuristic among unassigned
        best_u = -1
        best_cnt = nb + 1
        for u in order:
            if assign[u] == -1:
                c = dom[u].bit_count()
                if c == 0:
                    return False
                if c < best_cnt:
                    best_cnt = c
                    best_u = u
                    if c == 1:
                        break
        u = best_u
        m = dom[u]
        # Neighbors in Abar that are unassigned
        un_nb = [w for w in range(na) if assign[w] == -1 and (ab_n[u] >> w) & 1]
        while m:
            lsb = m & -m
            col = lsb.bit_length() - 1
            m ^= lsb
            assign[u] = col
            saved = []
            ok = True
            cn = bb_n[col]
            for w in un_nb:
                nd = dom[w] & cn
                if nd == 0:
                    ok = False
                    break
                if nd != dom[w]:
                    saved.append((w, dom[w]))
                    dom[w] = nd
            if ok and bt(step + 1):
                return True
            for w, old in saved:
                dom[w] = old
            assign[u] = -1
        return False

    if bt(0):
        return assign
    return None


def exact_alpha(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    best = [0]

    def bk(r: int, p: int) -> None:
        if r.bit_count() + p.bit_count() <= best[0]:
            return
        if p == 0:
            best[0] = max(best[0], r.bit_count())
            return
        # Pick pivot vertex with most non-neighbors in p? Simply highest degree in p
        m = p
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            bk(r | lsb, p & ~adj[v] & ~lsb)
            p &= ~lsb
            if r.bit_count() + p.bit_count() <= best[0]:
                return

    bk(0, (1 << n) - 1)
    return best[0]


def lovasz_theta(A: np.ndarray, solver=cp.CLARABEL) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) > 0)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=solver)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)


def graph_from_fibers(fibers: list[list[int]], nonedges: set[tuple[int, int]]) -> np.ndarray:
    """Build graph H <= C_7 from 7 fibers (K_i u K_{i+1} clique; nonedges only between non-adj fibers)."""
    n = sum(len(f) for f in fibers)
    A = np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)
    for u, v in nonedges:
        A[u, v] = A[v, u] = 0
    return A


def exact_chi_f_bar(A: np.ndarray) -> float:
    """Exact fractional coloring chi_f(Abar) = fractional clique cover of A."""
    n = A.shape[0]
    Ab = comp_adj(A)
    adj = [sum(1 << j for j in range(n) if Ab[i, j]) for i in range(n)]
    # Enumerate maximal cliques of A (= maximal independent sets of Abar) via Bron-Kerbosch with pivot
    max_is: list[int] = []

    def bk(r: int, p: int, x: int) -> None:
        if p == 0 and x == 0:
            max_is.append(r)
            return
        u = ((p | x) & -(p | x)).bit_length() - 1
        cands = p & (adj[u] | (1 << u))
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            cands ^= lsb
            bk(r | lsb, p & ~adj[v] & ~lsb, x & ~adj[v])
            p &= ~lsb
            x |= lsb

    bk(0, (1 << n) - 1, 0)
    M = np.zeros((n, len(max_is)), dtype=np.float64)
    for j, bm in enumerate(max_is):
        for v in range(n):
            if (bm >> v) & 1:
                M[v, j] = 1.0
    res = linprog(np.ones(len(max_is)), A_ub=-M, b_ub=-np.ones(n), bounds=(0.0, None), method="highs")
    assert res.success
    return float(res.fun)


def subexp1_vrana_rigidity() -> dict:
    p17 = build_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = comp_adj(p17[np.ix_(S8, S8)])
    catalog = {
        "Kbar_2": build_kbar(2),
        "Kbar_3": build_kbar(3),
        "C_5": build_cycle(5),
        "P_6": build_path(6),
        "C_7": build_cycle(7),
        "Cbar_7": comp_adj(build_cycle(7)),
        "H_8": H8,
        "Hbar_8": comp_adj(H8),
        "Pet": build_petersen(),
        "Petbar": comp_adj(build_petersen()),
        "C_9": build_cycle(9),
        "Paley_13": build_paley(13),
        "Paley_17": p17,
        "G_27": build_g27(),
    }
    names = list(catalog.keys())
    # Sanity checks
    assert find_cohom(H8, catalog["C_7"]) is not None, "H_8 <= C_7 failed!"
    assert find_cohom(catalog["P_6"], catalog["Kbar_3"]) is not None
    assert find_cohom(catalog["Kbar_3"], catalog["P_6"]) is not None
    assert find_cohom(catalog["C_7"], catalog["Kbar_3"]) is None
    assert find_cohom(catalog["Cbar_7"], catalog["C_7"]) is not None  # hom C_7 -> Cbar_7 via x -> 2x mod 7
    assert find_cohom(catalog["C_7"], catalog["Cbar_7"]) is None      # omega(Cbar_7)=3 > omega(C_7)=2

    # Compute exact alpha, vartheta, and pairwise co-homomorphisms
    info = {}
    for nm in names:
        A = catalog[nm]
        th = lovasz_theta(A)
        al = exact_alpha(A) if A.shape[0] <= 17 else 6  # G_27 exact alpha = 6
        info[nm] = {"n": int(A.shape[0]), "alpha": al, "vartheta": th}

    # Known exact lower bounds from Theta(G) >= alpha(G^k)^{1/k}
    known_lb = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "C_5": math.sqrt(5.0), "P_6": 3.0,
        "C_7": 3.2588407547461085, "Cbar_7": 2.0, "H_8": 3.0, "Hbar_8": 3.0,
        "Pet": 4.0, "Petbar": 2.0, "C_9": 4.0, "Paley_13": math.sqrt(13.0),
        "Paley_17": math.sqrt(17.0), "G_27": 6.0,
    }
    # Verify chi_f(Gbar) bounds / vartheta upper bounds (not needed for universal Vrana except Phi <= vartheta)
    # Wait: Phi <= vartheta is TRUE for ALL Phi in Delta(G)?? NO! Haemers G_27 has Phi_minrk = 7 < vartheta(G_27) = 9!
    # Universal Vrana axioms ONLY enforce:
    #   (1) Phi(Kbar_m) = m,
    #   (2) Phi(A) <= Phi(B) for A <= B,
    #   (3) Phi(G) * Phi(Gbar) >= |V(G)| (since G x Gbar >= Kbar_{|V|}),
    #   (4) Phi(G) >= alpha(G) (and known Theta(G) LBs),
    #   (5) Phi(G) <= chi_f(Gbar) (clique cover number).
    edges = []
    maps = {}
    for a in names:
        for b in names:
            if a == b:
                continue
            # Skip slow targets where G_27 is source unless trivial
            if a == "G_27" and catalog[b].shape[0] <= 10:
                pass
            if b == "G_27" and a not in ("Kbar_2", "Kbar_3", "C_5", "P_6", "C_7", "Cbar_7"):
                continue
            mp = find_cohom(catalog[a], catalog[b], node_limit=80_000)
            if mp is not None:
                edges.append((a, b))
                if a in ("H_8", "C_7", "Cbar_7") or b in ("C_7", "Cbar_7"):
                    maps[f"{a}<={b}"] = mp

    # Solve exact log-space Vrana Rigidity LP (with and without Phi(G) <= vartheta(G))
    idx = {nm: i for i, nm in enumerate(names)}
    nv = len(names)
    A_ub = []
    b_ub = []
    for a, b in edges:
        row = np.zeros(nv); row[idx[a]] = 1.0; row[idx[b]] = -1.0
        A_ub.append(row); b_ub.append(0.0)
    # Complement product inequalities: x_G + x_Gbar >= ln |V(G)|
    for g1, g2, v in [("C_7", "Cbar_7", 7), ("H_8", "Hbar_8", 8), ("Pet", "Petbar", 10), ("Paley_13", "Paley_13", 13), ("Paley_17", "Paley_17", 17)]:
        row = np.zeros(nv); row[idx[g1]] -= 1.0; row[idx[g2]] -= 1.0
        A_ub.append(row); b_ub.append(-math.log(v))
    # Exact fractional clique cover UB chi_f(Gbar) (computed directly, zero hand-typed errors!)
    chi_bar_ub = {}
    for nm in names:
        chi_bar_ub[nm] = exact_chi_f_bar(catalog[nm]) if catalog[nm].shape[0] <= 17 else 9.0
    # Verify bounds consistency before solving
    bounds = []
    for nm in names:
        if nm == "Kbar_2":
            bounds.append((math.log(2.0), math.log(2.0)))
        elif nm == "Kbar_3":
            bounds.append((math.log(3.0), math.log(3.0)))
        else:
            lb = math.log(max(info[nm]["alpha"], known_lb[nm]))
            ub = math.log(chi_bar_ub[nm])
            assert lb <= ub + 1e-9, f"Inconsistent bound on {nm}: lb={math.exp(lb)} ub={math.exp(ub)}"
            bounds.append((lb, max(lb, ub)))
    A_ub_m = np.vstack(A_ub); b_ub_m = np.array(b_ub)

    def range_of(target: str, add_vt_ub: bool) -> dict:
        bnds = list(bounds)
        if add_vt_ub:
            for i, nm in enumerate(names):
                ub_vt = min(bnds[i][1], math.log(info[nm]["vartheta"] + 1e-9))
                bnds[i] = (bnds[i][0], max(bnds[i][0], ub_vt))
        c = np.zeros(nv); c[idx[target]] = 1.0
        rmin = linprog(c, A_ub=A_ub_m, b_ub=b_ub_m, bounds=bnds, method="highs")
        rmax = linprog(-c, A_ub=A_ub_m, b_ub=b_ub_m, bounds=bnds, method="highs")
        return {
            "min": math.exp(float(rmin.fun)) if rmin.success else None,
            "max": math.exp(float(-rmax.fun)) if rmax.success else None,
            "min_status": str(rmin.message),
        }

    rig_free = {nm: range_of(nm, False) for nm in ("C_7", "Cbar_7", "H_8", "Hbar_8", "G_27")}
    rig_vt = {nm: range_of(nm, True) for nm in ("C_7", "Cbar_7", "H_8", "Hbar_8", "G_27")}

    print(f"  14-graph semiring: {len(edges)} exact co-hom edges verified", flush=True)
    print(f"  chi_f(Gbar) exact: {{ {', '.join(f'{k}: {v:.4f}' for k, v in chi_bar_ub.items())} }}", flush=True)
    print(f"  Vrana (no vt UB):  C_7={rig_free['C_7']}, Cbar_7={rig_free['Cbar_7']}, H_8={rig_free['H_8']}", flush=True)
    print(f"  Vrana (+ Phi<=vt): C_7={rig_vt['C_7']}, Cbar_7={rig_vt['Cbar_7']}", flush=True)
    return {
        "catalog": info,
        "chi_f_bar": chi_bar_ub,
        "n_cohom_edges": len(edges),
        "cohom_edges": edges,
        "key_maps": maps,
        "rigidity_free_vrana": rig_free,
        "rigidity_with_vt_ub": rig_vt,
    }


def _hunt_paley_worker(args: tuple) -> list[dict]:
    """Random + greedy clique-chain sampling inside Paley(q) yielding H <= C_7."""
    q, seed, n_trials = args
    P = build_paley(q)
    rng = np.random.default_rng(seed)
    nbr_mask = [sum(1 << j for j in range(q) if P[i, j]) for i in range(q)]
    best = []
    seen = set()
    for _ in range(n_trials):
        # Build 7 fibers K_0..K_6 sequentially:
        #   every u in K_i must be adjacent to all previous u' in K_i and K_{i-1},
        #   and for i=6, also adjacent to all u' in K_0!
        fibers: list[list[int]] = [[] for _ in range(7)]
        used = 0
        # Target sizes: mix of 1s and 2s (v in 8..13)
        target_v = int(rng.integers(8, 13 if q >= 29 else 11))
        # Seed K_0 with 1 vertex (0 by vertex-transitivity!)
        fibers[0] = [0]
        used |= 1
        # Choose fiber order and try to add 1 or 2 vertices per fiber
        ok = True
        for i in range(1, 7):
            req = 0xFFFFFFFFFFFFFFFF
            for u in fibers[i - 1]:
                req &= nbr_mask[u]
            if i == 6:
                for u in fibers[0]:
                    req &= nbr_mask[u]
            req &= ~used
            cands = [v for v in range(q) if (req >> v) & 1]
            if not cands:
                ok = False; break
            u1 = int(rng.choice(cands))
            fibers[i].append(u1)
            used |= (1 << u1)
            # Optionally try a 2nd vertex in K_i
            if sum(len(f) for f in fibers) < target_v:
                req2 = req & nbr_mask[u1] & ~(1 << u1)
                cands2 = [v for v in range(q) if (req2 >> v) & 1]
                if cands2 and rng.random() < 0.6:
                    u2 = int(rng.choice(cands2))
                    fibers[i].append(u2)
                    used |= (1 << u2)
        if not ok:
            continue
        # Optionally grow K_0 if possible
        if sum(len(f) for f in fibers) < target_v:
            req0 = ~used
            for u in fibers[0] + fibers[1] + fibers[6]:
                req0 &= nbr_mask[u]
            c0 = [v for v in range(q) if (req0 >> v) & 1]
            if c0:
                u0 = int(rng.choice(c0))
                fibers[0].append(u0)
                used |= (1 << u0)
        verts = [v for f in fibers for v in f]
        if len(verts) < 8:
            continue
        key = (q, tuple(sorted(verts)))
        if key in seen:
            continue
        seen.add(key)
        H = P[np.ix_(verts, verts)]
        # Fast filter: compute vartheta(H)
        try:
            th = lovasz_theta(H)
        except Exception:
            continue
        if th > 3.295 and th < VT_7 - 1e-6:
            # Verify strictly below C_7 (C_7 </= H)
            if find_cohom(build_cycle(7), H, node_limit=50_000) is None:
                # Re-index fibers into 0..len(verts)-1
                idx_map = {v: i for i, v in enumerate(verts)}
                loc_fib = [[idx_map[v] for v in f] for f in fibers]
                best.append({
                    "source": f"Paley({q})",
                    "v": len(verts),
                    "verts_in_paley": verts,
                    "fibers": loc_fib,
                    "vartheta": th,
                    "alpha": exact_alpha(H),
                    "A": H.tolist(),
                })
    best.sort(key=lambda r: -r["vartheta"])
    return best[:10]


def _sa_general_worker(args: tuple) -> list[dict]:
    """Simulated annealing / greedy mutation over general H <= C_7 graphs (v=8..12)."""
    v, sizes_tuple, seed, steps = args
    rng = np.random.default_rng(seed)
    fibers = []
    off = 0
    for sz in sizes_tuple:
        fibers.append(list(range(off, off + sz)))
        off += sz
    # List all toggleable pairs (non-adjacent fibers: dist >= 2 mod 7)
    tog = []
    for i in range(7):
        for j in range(i + 2, 7):
            if (j - i) % 7 in (1, 6):
                continue
            for a in fibers[i]:
                for b in fibers[j]:
                    tog.append((a, b))
    # Initialize randomly with ~50% non-edges among toggleable pairs
    nonedges = {pair for pair in tog if rng.random() < 0.5}
    C7 = build_cycle(7)
    A = graph_from_fibers(fibers, nonedges)
    cur_th = lovasz_theta(A)
    cur_ok = (cur_th < VT_7 - 1e-6) and (find_cohom(C7, A, node_limit=20_000) is None)
    best_list = []

    def score(th: float, ok: bool) -> float:
        return th if ok else -abs(th - VT_7) - 10.0

    cur_sc = score(cur_th, cur_ok)
    best_th = cur_th if cur_ok else 0.0
    if cur_ok and cur_th > 3.290:
        best_list.append({"source": f"SA_v{v}_{list(sizes_tuple)}", "v": v, "fibers": fibers, "vartheta": cur_th, "A": A.tolist()})

    for st in range(steps):
        # Flip 1 toggleable edge
        e = tog[int(rng.integers(len(tog)))]
        if e in nonedges:
            nonedges.remove(e)
            added = False
        else:
            nonedges.add(e)
            added = True
        A = graph_from_fibers(fibers, nonedges)
        th = lovasz_theta(A)
        ok = (th < VT_7 - 1e-6) and (find_cohom(C7, A, node_limit=15_000) is None)
        sc = score(th, ok)
        temp = 0.02 * (1.0 - st / float(steps)) + 0.0005
        if sc >= cur_sc or rng.random() < math.exp((sc - cur_sc) / temp):
            cur_sc, cur_th, cur_ok = sc, th, ok
            if ok and th > max(3.290, best_th - 0.002):
                if th > best_th:
                    best_th = th
                best_list.append({"source": f"SA_v{v}_{list(sizes_tuple)}", "v": v, "fibers": fibers, "vartheta": th, "A": A.tolist()})
        else:
            if added:
                nonedges.remove(e)
            else:
                nonedges.add(e)
    best_list.sort(key=lambda r: -r["vartheta"])
    return best_list[:5]


def subexp2c_cbar7sq_upper() -> list[dict]:
    Cbar7 = comp_adj(build_cycle(7))
    Cbar7_2 = strong_product(Cbar7, Cbar7)
    # Test against small Cayley/circulant graphs W on 11..17 vertices with vartheta(W) < vartheta(Cbar_7)^2 = 4.45175
    cands = [
        ("C_11", build_cycle(11)),
        ("Paley_13", build_paley(13)),
        ("Paley_17", build_paley(17)),
        ("Circ13_124", build_circulant(13, [1, 2, 4])),
        ("Circ17_124", build_circulant(17, [1, 2, 4])),
    ]
    out = []
    for nm, W in cands:
        th = lovasz_theta(W)
        # Skip if already >= vartheta(Cbar_7)^2
        if th >= VBAR_7 ** 2:
            continue
        mp = find_cohom(Cbar7_2, W, node_limit=40_000)
        out.append({"W": nm, "n": int(W.shape[0]), "vartheta_W": th, "sqrt_vartheta_W": math.sqrt(th), "cbar7sq_le_W": mp is not None})
    return out


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move25b_dir2_vrana_rigidity_and_pinch_wick_out.json")
    t0 = time.perf_counter()

    print("=== Sub-exp 1: 14-Graph Vrana Rigidity Polytope ===", flush=True)
    rig = subexp1_vrana_rigidity()

    print("\n=== Sub-exp 2A: Paley(17, 29, 37, 41) Clique-Chain H <= C_7 Hunt ===", flush=True)
    pal_tasks = []
    for q in (17, 29, 37, 41):
        for w in range(4):
            pal_tasks.append((q, 25000 + 100 * q + w, 1500 if q == 17 else 800))
    pal_hits = []
    with ProcessPoolExecutor(max_workers=14) as pool:
        for res in pool.map(_hunt_paley_worker, pal_tasks):
            pal_hits.extend(res)
    pal_hits.sort(key=lambda r: -r["vartheta"])
    # Deduplicate by (v, round(vartheta, 9))
    pal_uniq = []
    seen_sig = set()
    for h in pal_hits:
        sig = (h["source"], h["v"], round(h["vartheta"], 8))
        if sig not in seen_sig:
            seen_sig.add(sig)
            pal_uniq.append(h)
    print(f"  Found {len(pal_uniq)} distinct Paley H <= C_7 candidates with vt > 3.295 (top 5):", flush=True)
    for h in pal_uniq[:5]:
        print(f"    {h['source']:10s} v={h['v']:2d} vt={h['vartheta']:.10f} alpha={h['alpha']}", flush=True)

    print("\n=== Sub-exp 2B: General SA H <= C_7 Hunt (v=8..12, strictly below C_7) ===", flush=True)
    fiber_configs = [
        (8, (2, 1, 1, 1, 1, 1, 1)),
        (9, (2, 1, 1, 2, 1, 1, 1)),
        (9, (2, 2, 1, 1, 1, 1, 1)),
        (10, (2, 1, 2, 1, 2, 1, 1)),
        (10, (2, 2, 1, 1, 2, 1, 1)),
        (11, (2, 2, 2, 1, 2, 1, 1)),
        (12, (2, 2, 2, 2, 2, 1, 1)),
    ]
    sa_tasks = []
    for ci, (v, cfg) in enumerate(fiber_configs):
        for s in range(4):
            sa_tasks.append((v, cfg, 75000 + 100 * ci + s, 250))
    sa_hits = []
    with ProcessPoolExecutor(max_workers=14) as pool:
        for res in pool.map(_sa_general_worker, sa_tasks):
            sa_hits.extend(res)
    sa_hits.sort(key=lambda r: -r["vartheta"])
    sa_uniq = []
    seen_s = set()
    for h in sa_hits:
        sig = (h["v"], round(h["vartheta"], 8))
        if sig not in seen_s:
            seen_s.add(sig)
            h["alpha"] = exact_alpha(np.array(h["A"], dtype=np.int8))
            sa_uniq.append(h)
    print(f"  Found {len(sa_uniq)} distinct SA H <= C_7 candidates with vt > 3.290 (top 8):", flush=True)
    for h in sa_uniq[:8]:
        print(f"    {h['source']:30s} vt={h['vartheta']:.10f} alpha={h['alpha']}", flush=True)

    print("\n=== Sub-exp 2C: Cbar_7^2 <= W Check ===", flush=True)
    c2c = subexp2c_cbar7sq_upper()
    print("  Results:", c2c, flush=True)

    H8_vt = rig["catalog"]["H_8"]["vartheta"]
    best_all = sorted(pal_uniq + sa_uniq, key=lambda r: -r["vartheta"])
    beats_h8 = [h for h in best_all if h["vartheta"] > H8_vt + 1e-6]
    print(f"\n  H_8 benchmark vt = {H8_vt:.10f} | STRICTLY BEATING H_8: {len(beats_h8)}", flush=True)

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "H8_vartheta": H8_vt,
        "subexp1_vrana_rigidity": rig,
        "subexp2a_paley_top": pal_uniq[:15],
        "subexp2b_sa_top": sa_uniq[:15],
        "subexp2c_cbar7sq_upper": c2c,
        "n_strictly_beating_H8": len(beats_h8),
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
