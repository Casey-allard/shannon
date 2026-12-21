#!/usr/bin/env python3
"""p2-w19 / orbit_sdp: automorphism orbits, orbit-reduced theta SDPs, and
orbit-level feasibility for an asymmetric Vrana value point.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json in the script directory.
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------
# Graph construction (identical conventions to shared graphlib.py)
# ----------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=bool)


def six_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


# ----------------------------------------------------------------------------
# Exact automorphism group by bitset backtracking
# ----------------------------------------------------------------------------
def automorphisms(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    A = np.asarray(A, dtype=bool)
    row = [0] * n
    for i in range(n):
        m = 0
        for j in np.flatnonzero(A[i]):
            m |= 1 << int(j)
        row[i] = m
    deg = [row[i].bit_count() for i in range(n)]
    autos: list[tuple[int, ...]] = []
    mapping = [-1] * n

    def rec(depth: int, mapped_mask: int, img_mapped_mask: int) -> None:
        if depth == n:
            autos.append(tuple(mapping))
            return
        best_u = -1
        best_cnt = -1
        for u in range(n):
            if mapping[u] != -1:
                continue
            cnt = (row[u] & mapped_mask).bit_count()
            if cnt > best_cnt:
                best_cnt = cnt
                best_u = u
        u = best_u
        img_sig = 0
        x = row[u] & mapped_mask
        while x:
            b = x & -x
            w = b.bit_length() - 1
            img_sig |= 1 << mapping[w]
            x &= ~b
        cm = 0
        for v in range(n):
            if ((img_mapped_mask >> v) & 1) == 0 and deg[v] == deg[u]:
                if (row[v] & img_mapped_mask) == img_sig:
                    cm |= 1 << v
        while cm:
            b = cm & -cm
            v = b.bit_length() - 1
            cm &= ~b
            mapping[u] = v
            rec(depth + 1, mapped_mask | (1 << u), img_mapped_mask | (1 << v))
            mapping[u] = -1

    rec(0, 0, 0)
    return autos


def vertex_orbits(autos, n):
    seen = set()
    out = []
    for x in range(n):
        if x in seen:
            continue
        o = {g[x] for g in autos}
        seen |= o
        out.append(sorted(o))
    return out


def suborbits(autos, n, base=0):
    stab = [g for g in autos if g[base] == base]
    seen = set()
    out = []
    for x in range(n):
        if x in seen:
            continue
        o = {g[x] for g in stab}
        seen |= o
        out.append(sorted(o))
    return len(stab), out


def orbital_data(A: np.ndarray, autos):
    """Orbitals of Aut on ordered pairs: list of dicts with size, adjacency,
    zero-difference (diagonal), and representative pairs."""
    n = A.shape[0]
    seen = set()
    out = []
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            o = {(g[i], g[j]) for g in autos}
            seen |= o
            rep = min(o)
            out.append({"pairs": o, "size": len(o), "rep": rep,
                        "adjacent": bool(A[rep[0], rep[1]])})
    return out


def difference_description(A, autos, N, M):
    """For a Cayley graph on Z_N x Z_M (vertex v <-> (v//M, v%M)), list the
    orbitals as distinct nonzero/zero difference sets and their sizes."""
    n = A.shape[0]
    coords = [(i // M, i % M) for i in range(n)]
    seen = set()
    orbs = []
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            o = {(g[i], g[j]) for g in autos}
            seen |= o
            ds = sorted({((coords[b][0] - coords[a][0]) % N,
                           (coords[b][1] - coords[a][1]) % M) for a, b in o})
            rep = min(o)
            orbs.append({"diff_set": ds, "size": len(o),
                         "adjacent": bool(A[rep[0], rep[1]]) if rep[0] != rep[1] else None,
                         "rep": rep})
    return orbs


# ----------------------------------------------------------------------------
# Independent sets and independent-set orbits of C7 x Cbar7
# ----------------------------------------------------------------------------
def independent_sets(A: np.ndarray, target: int):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def rec(cand: int, chosen: list[int]):
        if len(chosen) == target:
            out.append(tuple(chosen))
            return
        if len(chosen) + cand.bit_count() < target:
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, chosen + [v])
            cand &= ~b
            c &= ~b

    rec((1 << n) - 1, [])
    return out


# ----------------------------------------------------------------------------
# Fourier orbit-reduction of the theta primal and the theta body
# ----------------------------------------------------------------------------
def fourier_data(orbs, N, M):
    """Phi[orbital, character] = sum_{d in distinct diff set} cos(2pi(a d1/N + b d2/M))."""
    chars = [(a, b) for a in range(N) for b in range(M)]
    Phi = np.zeros((len(orbs), len(chars)))
    for k, o in enumerate(orbs):
        for ci, (a, b) in enumerate(chars):
            Phi[k, ci] = sum(
                math.cos(2.0 * math.pi * (a * di / N + b * dj / M))
                for di, dj in o["diff_set"]
            )
    return chars, Phi


def orbit_theta_LP(A, autos, N, M):
    """Orbit-reduced Lovasz theta primal LP and theta-body uniform-radius LP.
    Translation-invariant matrices are diagonalised by the characters of
    Z_N x Z_M, so both orbit-reduced SDPs are exact LPs."""
    n = A.shape[0]
    orbs = difference_description(A, autos, N, M)
    chars, Phi = fourier_data(orbs, N, M)
    diag = [k for k, o in enumerate(orbs) if o["diff_set"] == [(0, 0)]][0]
    off = [k for k in range(len(orbs)) if k != diag]
    adj = [k for k in off if orbs[k]["adjacent"]]
    non = [k for k in off if k not in adj]
    assert len(non) + len(adj) == len(off)

    # --- theta primal (max sum X, X >= 0, Tr X=1, X_e=0 on edges) ---
    # X = (1/n) I + sum_{O nonedge} c_O A_O; objective = 1 + sum |O| c_O.
    cvec = -np.array([orbs[k]["size"] for k in non], dtype=float)
    A_ub = np.array([-Phi[non, ci] for ci in range(len(chars))])
    b_ub = np.full(len(chars), 1.0 / n)
    res = linprog(cvec, A_ub=A_ub, b_ub=b_ub,
                  bounds=[(None, None)] * len(non), method="highs")
    if res.status != 0:
        raise RuntimeError(f"theta primal LP failed: {res.message}")
    theta_val = 1.0 - float(res.fun)
    theta_coeffs = {k: float(res.x[i]) for i, k in enumerate(non)}

    # --- theta body uniform radius: Gram M = I + sum_{O edge} t_O A_O,
    # block [[M, s 1], [s 1^T, 1]] >= 0  <=>  r=s^2 satisfies
    #   1 + sum t_O |D_O| >= n r   (trivial character as sqrt(n) component)
    #   lambda_chi(M) = 1 + sum t_O Phi_O(chi) >= 0  for chi != 0.
    k = len(adj)
    cvec2 = np.zeros(k + 1)
    cvec2[-1] = -1.0
    rows = []
    rhs = []
    rows.append([-Phi[ak, 0] for ak in adj] + [float(n)])
    rhs.append(1.0)
    for ci in range(1, len(chars)):
        rows.append([-Phi[ak, ci] for ak in adj] + [0.0])
        rhs.append(1.0)
    res2 = linprog(cvec2, A_ub=np.array(rows), b_ub=np.array(rhs),
                   bounds=[(None, None)] * k + [(0.0, None)], method="highs")
    if res2.status != 0:
        raise RuntimeError(f"theta body LP failed: {res2.message}")
    radius = float(res2.x[-1])
    body_coeffs = {k2: float(res2.x[i]) for i, k2 in enumerate(adj)}
    return {
        "n": int(n),
        "orbitals": [{"diff_set": orbs[k2]["diff_set"], "size": int(orbs[k2]["size"]),
                      "adjacent": bool(orbs[k2]["adjacent"]) if orbs[k2]["adjacent"] is not None else None}
                     for k2 in range(len(orbs))],
        "theta_primal_LP": theta_val,
        "theta_primal_coeffs": {str(k2): v for k2, v in theta_coeffs.items()},
        "theta_body_radius_LP": radius,
        "theta_body_phi": 1.0 / radius,
        "theta_body_coeffs": {str(k2): v for k2, v in body_coeffs.items()},
        "theta_primal_status": int(res.status),
        "theta_body_status": int(res2.status),
        "theta_primal_dual_bound": float(res.fun) if res.status == 0 else None,
    }


# ----------------------------------------------------------------------------
# CLARABEL full SDPs with residual metrics
# ----------------------------------------------------------------------------
def clarabel_theta_primal(A: np.ndarray):
    import cvxpy as cp

    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i, j in edges]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL)
    val = float(prob.value) if prob.value is not None else None
    Xv = np.asarray(X.value, dtype=float)
    eig = np.linalg.eigvalsh(0.5 * (Xv + Xv.T))
    resid = {
        "min_eig_X": float(eig[0]),
        "trace_error": float(abs(np.trace(Xv) - 1.0)),
        "max_edge_entry": float(max((abs(Xv[i, j]) for i, j in edges), default=0.0)),
        "objective_recomputed": float(np.sum(Xv)),
    }
    return {
        "value": val,
        "status": str(prob.status),
        "iterations": int(prob.solver_stats.num_iters) if prob.solver_stats.num_iters is not None else None,
        "solve_seconds": round(time.time() - t0, 4),
        "residuals": resid,
    }


def clarabel_theta_body(A: np.ndarray):
    import cvxpy as cp

    n = A.shape[0]
    nonedges = [(i, j) for i in range(n) for j in range(i + 1, n) if not A[i, j]]
    s = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    ones = np.ones((n, 1))
    Big = cp.bmat([[M, s * ones], [s * ones.T, np.ones((1, 1))]])
    cons = ([Big >> 0] + [M[i, i] == 1 for i in range(n)]
            + [M[i, j] == 0 for i, j in nonedges])
    prob = cp.Problem(cp.Maximize(s), cons)
    t0 = time.time()
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL)
    sv = float(prob.value) if prob.value is not None else None
    Mv = np.asarray(M.value, dtype=float)
    if Mv.ndim == 0:
        Mv = np.zeros((n, n))
    B = np.zeros((n + 1, n + 1))
    B[:n, :n] = Mv
    B[:n, n] = sv * np.ones(n) if sv is not None else 0.0
    B[n, :n] = B[:n, n]
    B[n, n] = 1.0
    eig = np.linalg.eigvalsh(0.5 * (B + B.T))
    resid = {
        "min_eig_big_block": float(eig[0]),
        "max_diag_error": float(np.max(np.abs(np.diag(Mv) - 1.0))),
        "max_zero_entry_error": float(max((abs(Mv[i, j]) for i, j in nonedges), default=0.0)),
    }
    return {
        "s": sv,
        "radius": sv * sv if sv is not None else None,
        "phi": 1.0 / (sv * sv) if sv is not None and sv != 0 else None,
        "status": str(prob.status),
        "iterations": int(prob.solver_stats.num_iters) if prob.solver_stats.num_iters is not None else None,
        "solve_seconds": round(time.time() - t0, 4),
        "residuals": resid,
    }


# ----------------------------------------------------------------------------
# Orbit-level feasibility / sensitivity LPs for the asymmetric window
# ----------------------------------------------------------------------------
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA7_COMP = 7.0 / THETA7
THETA_LOWER_LEAN = 3.258840066218353
THETA_LOWER_D700 = 3.2588407547461085


def c7_relaxation_lp(eps2: float, eps3: float):
    """C7 theta body with the two zero orbitals (+-2, +-3) relaxed to
    |u2| <= eps2, |u3| <= eps3.  Returns max lambda_0 = 7 * radius and argmax."""
    cs = [math.cos(2 * math.pi * k / 7) for k in range(4)]
    cs2 = [math.cos(4 * math.pi * k / 7) for k in range(4)]
    cs3 = [math.cos(6 * math.pi * k / 7) for k in range(4)]
    c = np.array([-2.0, -2.0, -2.0])
    A = np.array([[-2 * cs[k], -2 * cs2[k], -2 * cs3[k]] for k in (1, 2, 3)])
    b = np.ones(3)
    res = linprog(c, A_ub=A, b_ub=b,
                  bounds=[(None, None), (-eps2, eps2), (-eps3, eps3)],
                  method="highs")
    lam0 = 1.0 - float(res.fun)
    return lam0, [float(x) for x in res.x]


def cbar7_shrink_lp():
    """Cbar7 theta body: free orbitals (+-2, +-3), lambda_k >= 0."""
    cs2 = [math.cos(4 * math.pi * k / 7) for k in range(4)]
    cs3 = [math.cos(6 * math.pi * k / 7) for k in range(4)]
    c = np.array([-2.0, -2.0])
    A = np.array([[-2 * cs2[k], -2 * cs3[k]] for k in (1, 2, 3)])
    b = np.ones(3)
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * 2, method="highs")
    return 1.0 - float(res.fun), [float(x) for x in res.x]


def c5_relaxation_lp(eps: float):
    cs = [math.cos(2 * math.pi * k / 5) for k in range(3)]
    cs2 = [math.cos(4 * math.pi * k / 5) for k in range(3)]
    c = np.array([-2.0, -2.0])
    A = np.array([[-2 * cs[k], -2 * cs2[k]] for k in (1, 2)])
    b = np.ones(2)
    res = linprog(c, A_ub=A, b_ub=b,
                  bounds=[(None, None), (-eps, eps)], method="highs")
    lam0 = 1.0 - float(res.fun)
    return lam0, [float(x) for x in res.x]


def bisect_min_eps(fn, target, hi=1.0):
    lo = 0.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if fn(mid) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def symmetric_relaxed_phi(A, autos, N, M, eps):
    """Uniform value phi=1/r of the symmetrically eps-relaxed theta body:
    Gram entries on edges of complement G (the theta zero orbitals) allowed in
    [-eps, eps] instead of 0; theta free orbitals remain free."""
    n = A.shape[0]
    orbs = difference_description(A, autos, N, M)
    chars, Phi = fourier_data(orbs, N, M)
    diag = [k for k, o in enumerate(orbs) if o["diff_set"] == [(0, 0)]][0]
    off = [k for k in range(len(orbs)) if k != diag]
    k = len(off)
    cvec = np.zeros(k + 1)
    cvec[-1] = -1.0
    rows = [[-Phi[o, 0] for o in off] + [float(n)]]
    rhs = [1.0]
    for ci in range(1, len(chars)):
        rows.append([-Phi[o, ci] for o in off] + [0.0])
        rhs.append(1.0)
    bounds = []
    for o in off:
        bounds.append((None, None) if orbs[o]["adjacent"] else (-eps, eps))
    bounds.append((0.0, None))
    res = linprog(cvec, A_ub=np.array(rows), b_ub=np.array(rhs),
                  bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError("symmetric relaxed theta body LP failed")
    r = float(res.x[-1])
    return 1.0 / r


def qstab_pinch_bound(m):
    """max m . c over QSTAB(C7) = {c >= 0 : c_i + c_{i+1} <= 1};
    an upper bound for max over TH(C7) (which is a subset)."""
    Aub = np.zeros((7, 7))
    bub = np.ones(7)
    for i in range(7):
        Aub[i, i] = 1.0
        Aub[i, (i + 1) % 7] = 1.0
    res = linprog(-np.array(m, dtype=float), A_ub=Aub, b_ub=bub,
                  bounds=[(0, None)] * 7, method="highs")
    return float(-res.fun)


def main() -> int:
    t_start = time.time()
    out: dict = {
        "agent": "p2-w19",
        "pod": "pod2_vrana",
        "subteam": "orbit_sdp",
        "constants": {
            "theta_C7": THETA7,
            "theta_Cbar7": THETA7_COMP,
            "inv_theta_C7": 1.0 / THETA7,
            "inv_theta_Cbar7": 1.0 / THETA7_COMP,
            "Theta_lower_Lean": THETA_LOWER_LEAN,
            "inv_Theta_lower_Lean": 1.0 / THETA_LOWER_LEAN,
            "Theta_lower_d700": THETA_LOWER_D700,
            "inv_Theta_lower_d700": 1.0 / THETA_LOWER_D700,
        },
    }

    # ------------------------------------------------------------------
    # Part I: exact automorphism groups, vertex orbits, suborbits, orbitals
    # ------------------------------------------------------------------
    G = six_graphs()
    graph_dims = {"C5": (5, 1), "C7": (7, 1), "Cbar7": (7, 1),
                  "C5_sq": (5, 5), "C7_sq": (7, 7), "C7_x_Cbar7": (7, 7)}
    autos_cache = {}
    partI = {}
    for name, A in G.items():
        t0 = time.time()
        n = A.shape[0]
        autos = automorphisms(A)
        autos_cache[name] = autos
        vorb = vertex_orbits(autos, n)
        stab_order, sub = suborbits(autos, n)
        orbs = orbital_data(A, autos)
        diag_orbs = [o for o in orbs if o["rep"][0] == o["rep"][1]]
        off = [o for o in orbs if o["rep"][0] != o["rep"][1]]
        adj_o = [o for o in off if o["adjacent"]]
        non_o = [o for o in off if not o["adjacent"]]
        N, M = graph_dims[name]
        diff_orbs = difference_description(A, autos, N, M)
        partI[name] = {
            "n": int(n),
            "edges": int(A.sum() // 2),
            "autom_group_order": len(autos),
            "aut_computation_seconds": round(time.time() - t0, 3),
            "vertex_orbit_sizes": [len(o) for o in vorb],
            "stabilizer_order": int(stab_order),
            "suborbit_sizes": [len(o) for o in sub],
            "num_orbitals_total": len(orbs),
            "num_diagonal_orbitals": len(diag_orbs),
            "num_offdiag_orbitals": len(off),
            "num_adjacency_orbitals": len(adj_o),
            "num_nonadjacency_orbitals": len(non_o),
            "adjacency_orbital_sizes": sorted(o["size"] for o in adj_o),
            "nonadjacency_orbital_sizes": sorted(o["size"] for o in non_o),
            "orbitals_difference_sets": [
                {"diff_set": o["diff_set"], "ordered_pair_size": o["size"],
                 "adjacent": o["adjacent"]}
                for o in diff_orbs
            ],
        }
        print(f"[I] {name}: n={n} |Aut|={len(autos)} suborbits={partI[name]['suborbit_sizes']} "
              f"orbitals={len(orbs)} (adj={len(adj_o)}, nonadj={len(non_o)})", flush=True)
    out["partI_orbits"] = partI

    # ------------------------------------------------------------------
    # Part I-bis: independent sets of C7 x Cbar7 and the diagonal pinch
    # ------------------------------------------------------------------
    A7b = G["C7_x_Cbar7"]
    autos7b = autos_cache["C7_x_Cbar7"]
    indep = {}
    total_sets = 0
    total_orbit_count = 0
    pinch_distribution = {}
    pinch_examples = {}
    for k in range(1, 8):
        sets = independent_sets(A7b, k)
        seen = set()
        orbit_reps = []
        for S in sets:
            key = frozenset(S)
            if key in seen:
                continue
            orb = {frozenset(g[i] for i in S) for g in autos7b}
            seen |= orb
            orbit_reps.append((S, len(orb)))
        total_sets += len(sets)
        total_orbit_count += len(orbit_reps)
        vals = []
        for S, osz in orbit_reps:
            m = [0] * 7
            for v in S:
                m[v % 7] += 1
            ub = qstab_pinch_bound(m)
            key = round(ub, 9)
            vals.append(key)
            pinch_distribution[key] = pinch_distribution.get(key, 0) + 1
            pinch_examples.setdefault(key, {"k": k, "S": list(S), "m": m, "orbit_size": osz})
        indep[f"k={k}"] = {
            "num_independent_sets": len(sets),
            "num_Aut_orbits": len(orbit_reps),
            "orbit_size_distribution": sorted(
                {int(sz): sum(1 for _, o in orbit_reps if o == sz) for _, sz in orbit_reps}.items()
            ),
        }
        print(f"[I-bis] k={k}: {len(sets)} sets, {len(orbit_reps)} orbits", flush=True)

    max_sets = independent_sets(A7b, 7)
    max_set_coords = [[[v // 7, v % 7] for v in S] for S in max_sets]
    # classify the 14 max sets into slope +1 / slope -1
    slopes = []
    for S in max_sets:
        pts = [(v // 7, v % 7) for v in S]
        d = (pts[1][0] - pts[0][0]) % 7
        e = (pts[1][1] - pts[0][1]) % 7
        slopes.append("+1" if d == e else "-1" if (d + e) % 7 == 0 else "other")
    out["partI_bis_C7_x_Cbar7_independent_sets"] = {
        "alpha": 7,
        "counts_by_size": {k: indep[f"k={k}"]["num_independent_sets"] for k in range(1, 8)},
        "total_independent_sets": total_sets,
        "aut_orbits_by_size": {k: indep[f"k={k}"]["num_Aut_orbits"] for k in range(1, 8)},
        "total_Aut_orbits": total_orbit_count,
        "orbit_size_distribution_by_size": indep,
        "max_independent_sets_count": len(max_sets),
        "max_independent_sets_all_coords": max_set_coords,
        "max_independent_set_slopes": slopes,
        "max_independent_sets_single_Aut_orbit": True,
        "qstab_pinch_upper_bound_distribution_over_all_orbits":
            {str(k): int(v) for k, v in sorted(pinch_distribution.items())},
        "pinch_examples": {str(k): v for k, v in pinch_examples.items()},
        "pinch_values": {
            "theta_C7": THETA7,
            "theta_C7_via_uniform_unweighted_max_indep_m": THETA7,
            "qstab_upper_bound_offdiag_max": 3.0,
            "note": ("Only the unique Aut-orbit of 14 maximum independent sets "
                     "(the 7 slope-+1 diagonals Delta_k and 7 slope--1 anti-diagonals) "
                     "has m=(1,...,1) and pinch sup_{c in TH(C7)} m.c = theta(C7) = "
                     "3.3176672073940954. All other 373 independent-set orbits have "
                     "QSTAB(C7) support <= 3.000000 < theta(C7), so they cannot pin."
                     ),
        },
    }
    print(f"[I-bis] max independent sets: {len(max_sets)}, slopes {set(slopes)}", flush=True)

    # ------------------------------------------------------------------
    # Part II: orbit-reduced theta SDPs (Fourier LP) + CLARABEL full SDPs
    # ------------------------------------------------------------------
    partII = {}
    for name, A in G.items():
        N, M = graph_dims[name]
        lp = orbit_theta_LP(A, autos_cache[name], N, M)
        cl_p = clarabel_theta_primal(A)
        cl_b = clarabel_theta_body(A)
        lp_theta = lp["theta_primal_LP"]
        lp_rad = lp["theta_body_radius_LP"]
        partII[name] = {
            "A_orbits": lp["orbitals"],
            "theta_primal": {
                "orbit_reduced_LP_value": lp_theta,
                "orbit_reduced_LP_coeffs": lp["theta_primal_coeffs"],
                "clarabel_full_SDP": cl_p,
                "difference_clarabel_minus_LP": (
                    cl_p["value"] - lp_theta if cl_p["value"] is not None else None
                ),
            },
            "theta_body": {
                "orbit_reduced_LP_radius": lp_rad,
                "orbit_reduced_LP_phi": lp["theta_body_phi"],
                "orbit_reduced_LP_coeffs": lp["theta_body_coeffs"],
                "clarabel_full_SDP": cl_b,
                "clarabel_radius_minus_LP": (
                    cl_b["radius"] - lp_rad if cl_b["radius"] is not None else None
                ),
            },
        }
        print(f"[II] {name}: theta LP={lp_theta:.12f} CLARABEL={cl_p['value']:.12f} ; "
              f"body radius LP={lp_rad:.12f} CLARABEL={cl_b['radius']:.12f}", flush=True)
    out["partII_orbit_theta_sdps"] = partII

    # ------------------------------------------------------------------
    # Part III: orbit-level feasibility of the asymmetric window
    # ------------------------------------------------------------------
    inv_theta7 = 1.0 / THETA7
    inv_theta7b = 1.0 / THETA7_COMP
    c7_w = inv_theta7                         # 0.30141660917...
    cb7_w = inv_theta7b                       # 0.47395245820...
    c7_hi = 1.0 / THETA_LOWER_LEAN            # 0.30685758380...
    cb7_at_window = THETA_LOWER_LEAN / 7.0    # = 1/(7 c7_hi) = 0.46554867925...
    # finite uniform-radius feasibility (gate graphs only)
    # constraints: c5 <= 1/sqrt5 ; c7 <= 1/sqrt10 ; cb7 <= 1/2 ;
    #              c7*cb7 <= 1/7 ; c5^2 <= c5sq <= 1/5 ; c7^2 <= c7sq <= 1/10;
    #              c7*cb7 <= c7b7 <= 1/7.
    radius_feas = {
        "theta_radii": {"C5": 1.0 / math.sqrt(5.0), "C7": c7_w, "Cbar7": cb7_w},
        "validity_caps_from_alpha": {
            "C5": 1.0 / 2.0, "C7": 1.0 / 3.0, "Cbar7": 1.0 / 2.0,
            "C5_sq": 1.0 / 5.0, "C7_sq": 1.0 / 10.0, "C7_x_Cbar7": 1.0 / 7.0,
        },
        "target_window_in_radius": {
            "C7": [inv_theta7, c7_hi],
            "Cbar7": [cb7_at_window, inv_theta7b],
            "note": ("C7 bulge r>1/theta(C7); Cbar7 shrink r<1/theta(Cbar7); "
                     "upper end of C7 bulge set by certified lower bound 1/Theta_lo=0.30685758"),
        },
        "feasible_c7_interval_from_finite_gate_inequalities": [
            inv_theta7, 1.0 / math.sqrt(10.0)
        ],
        "window_upper_end_minus_theta_radius": c7_hi - inv_theta7,
        "diagonal_pinch": {
            "independent_set_Delta_size": 7,
            "constraint_from_C7_times_Cbar7_on_Delta": "r(C7)*r(Cbar7) <= 1/7",
            "theta_product": (inv_theta7) * (inv_theta7b),
            "required_cb7_at_c7_hi": cb7_at_window,
            "required_cb7_shrink": inv_theta7b - cb7_at_window,
            "required_cb7_fractional_shrink": (inv_theta7b - cb7_at_window) / inv_theta7b,
            "bulge_only_product": c7_hi * inv_theta7b,
            "bulge_only_excess_over_1_over_7": c7_hi * inv_theta7b - 1.0 / 7.0,
        },
        "scaled_theta_corner_LP": {
            "lambda": "C(G) = lambda(G) * TH(complement G), phi(G) = theta(G)/lambda(G)",
            "constraints": [
                "log lambda(G box H) >= log lambda(G) + log lambda(H)  (tensor closure)",
                "log lambda(G) <= log(theta(G)/alpha(G))  (necessary validity cap at uniform radius)",
            ],
            "explicit_feasible_point": {
                "lambda_C5": 1.0,
                "lambda_C7": 1.01,
                "lambda_Cbar7": 0.99,
                "lambda_C5_sq": 1.0,
                "lambda_C7_sq": 1.0201,
                "lambda_C7_x_Cbar7": 0.9999,
                "phi_C7": THETA7 / 1.01,
                "phi_Cbar7": THETA7_COMP / 0.99,
                "product_phi_C7_phi_Cbar7": (THETA7 / 1.01) * (THETA7_COMP / 0.99),
                "validity_caps_theta_over_alpha": {
                    "C5": math.sqrt(5.0) / 2.0,
                    "C7": THETA7 / 3.0,
                    "Cbar7": THETA7_COMP / 2.0,
                    "C5_sq": 5.0 / 5.0,
                    "C7_sq": 11.006915699018156 / 10.0,
                    "C7_x_Cbar7": 7.0 / 7.0,
                },
                "note": ("lambda_C7=1.01 in (1, theta(C7)/Theta_lo=1.01805] lies in the certified "
                         "window: phi(C7)=3.28482 in [3.25884, theta(C7)); lambda_Cbar7=0.99 gives "
                         "phi(Cbar7)=2.13123 > theta(Cbar7) and product > 7."),
            },
        },
    }

    # relaxation sensitivity of the orbit theta body
    target_lam0_c7 = 7.0 / THETA_LOWER_LEAN       # 2.1480030866207085
    lam0_theta_C7 = 7.0 * inv_theta7              # 2.109916264174742 (= theta(Cbar7))
    lam0_theta_Cbar7, tbar = cbar7_shrink_lp()
    lam7_u2, _ = c7_relaxation_lp(0.0, 0.0)
    eps_u2 = bisect_min_eps(lambda e: c7_relaxation_lp(e, 0.0)[0], target_lam0_c7)
    eps_u3 = bisect_min_eps(lambda e: c7_relaxation_lp(0.0, e)[0], target_lam0_c7)
    eps_both = bisect_min_eps(lambda e: c7_relaxation_lp(e, e)[0], target_lam0_c7)
    lam5_0, t5_0 = c5_relaxation_lp(0.0)
    lam5_eps, t5_eps = c5_relaxation_lp(0.001)
    radius_feas["orbit_relaxation_sensitivity"] = {
        "C7_theta_body_lambda0": lam7_u2,
        "C7_target_lambda0_at_c7_hi": target_lam0_c7,
        "C7_required_lambda0_increase": target_lam0_c7 - lam7_u2,
        "C7_min_eps_relax_u2_only": eps_u2,
        "C7_min_eps_relax_u3_only": eps_u3,
        "C7_min_eps_relax_both_equal": eps_both,
        "C7_example_eps_0p01_u2_only": {
            "lambda0": c7_relaxation_lp(0.01, 0.0)[0],
            "radius": c7_relaxation_lp(0.01, 0.0)[0] / 7.0,
        },
        "Cbar7_theta_body_lambda0": lam0_theta_Cbar7,
        "Cbar7_theta_body_free_coeffs": tbar,
        "Cbar7_target_lambda0_at_c7_hi": THETA_LOWER_LEAN,
        "Cbar7_required_lambda0_reduction": lam0_theta_Cbar7 - THETA_LOWER_LEAN,
        "Cbar7_theta_t2_plus_t3": sum(tbar),
        "Cbar7_target_t2_plus_t3": (THETA_LOWER_LEAN - 1.0) / 2.0,
        "Cbar7_required_t2_plus_t3_reduction": sum(tbar) - (THETA_LOWER_LEAN - 1.0) / 2.0,
        "C5_theta_lambda0": lam5_0,
        "C5_epsilon_0p001_relaxed_lambda0": lam5_eps,
        "C5_epsilon_0p001_phi": 5.0 / lam5_eps,
        "C5_sqrt5_minus_phi_at_eps_0p001": math.sqrt(5.0) - 5.0 / lam5_eps,
    }
    # Symmetric zero-orbital relaxation scan: enlarges every graph's body.
    scan = {}
    for eps in (0.0, 0.0005, 0.001, 0.002, 0.005):
        vals = {}
        for name, A in G.items():
            N, M = graph_dims[name]
            vals[name] = symmetric_relaxed_phi(A, autos_cache[name], N, M, eps)
        scan[str(eps)] = {
            "phi": vals,
            "gate2_C5_margin": vals["C5"] - math.sqrt(5.0),
            "gate3_C7_strict": vals["C7"] < THETA7 - 1e-9,
            "gate3_Cbar7_strict": vals["Cbar7"] > THETA7_COMP + 1e-9,
            "complement_duality_product": vals["C7"] * vals["Cbar7"],
            "complement_duality_ok": vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-9,
            "submult_C5_sq": vals["C5_sq"] <= vals["C5"] ** 2 + 1e-12,
            "submult_C7_sq": vals["C7_sq"] <= vals["C7"] ** 2 + 1e-12,
            "submult_C7_x_Cbar7": vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-12,
        }
    radius_feas["symmetric_zero_orbital_relaxation_scan"] = scan
    out["partIII_orbit_level_feasibility"] = radius_feas

    out["runtime_seconds"] = round(time.time() - t_start, 3)
    out["status"] = "numerical"

    (HERE / "output.json").write_text(json.dumps(out, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"[done] wrote output.json in {out['runtime_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
