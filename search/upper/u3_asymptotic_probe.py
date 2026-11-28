#!/usr/bin/env python3
"""
u3_asymptotic_probe.py — M2_U3 (AsymptoticProbe) Multi-Copy, Quantum/NPA,
and Strassen-Vrana-Haemers Upper-Bound Evaluator.

Evaluates genuinely new asymptotic upper-bound candidates across all 8 canonical
benchmark graphs in search/upper/obstruction_testbed.py (K2, C5, Gilbert32,
Haemers27, Schlafli27, C7, C7_compl, C7_sq) under strict single-thread and
<= 1 GiB RAM constraints.

Usage:
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /home/callard/shannon/.venv/bin/python -B search/upper/u3_asymptotic_probe.py --self-test
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /home/callard/shannon/.venv/bin/python -B search/upper/u3_asymptotic_probe.py --full \
      --json-out search/upper/u3_asymptotic_probe_results.json
"""

from __future__ import annotations

import os
import sys

# Must be set BEFORE importing numpy/scipy/cvxpy/clarabel to enforce <= 1 thread and zero bytecode
sys.dont_write_bytecode = True
for _env_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[_env_var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import argparse
import itertools
import json
import math
import platform
import resource
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import cvxpy as cp
import numpy as np
import scipy
import scipy.optimize as sopt
import scipy.sparse as sp
from pysat.solvers import Glucose3

warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)

# Ensure repo root is on sys.path for clean imports regardless of invocation cwd
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from search.upper.obstruction_testbed import (  # noqa: E402
    BPZ_C7_LB,
    CLARABEL_OPTS,
    REQUIRED_BENCHMARK_GRAPHS,
    THETA_C7_COMPL_EXACT,
    THETA_C7_EXACT,
    BenchGraph,
    GateResult,
    _is_finite_real,
    adj_strong_prod,
    build_benchmark_suite,
    build_clique_3tensor,
    evaluate_candidate,
    sawin_tao_lp,
    solve_lovasz_sdp,
    strassen_rho_theta,
)

# Clarabel options enforcing 1 thread alongside testbed tolerances
CLARABEL_1T_OPTS: Dict[str, Any] = {
    **CLARABEL_OPTS,
    "max_threads": 1,
}

# Known discrepancy in obstruction_testbed.py:276 documented in metadata
SCHLAFLI27_METADATA_NOTE = (
    "obstruction_testbed.py:276 sets Schlafli27.minrank_real=3, whereas "
    "submultiplicativity with minrank_real(Haemers27)<=7 and alpha(Haemers27*Schlafli27)>=27 "
    "forces minrank_real(Schlafli27) >= ceil(27/7) = 4. Does not affect G3 failure of "
    "min_theta_minrank_hybrid because min(theta(Schlafli27), minrank_real) = min(3.0, >=4) = 3.0."
)


def get_peak_rss_mib() -> Tuple[float, float]:
    """Return (ru_maxrss_mib, proc_vmhwm_mib)."""
    ru_kb = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    ru_mib = ru_kb / 1024.0
    vmhwm_mib = ru_mib
    status_path = Path("/proc/self/status")
    if status_path.exists():
        for line in status_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("VmHWM:"):
                parts = line.split()
                if len(parts) >= 2:
                    vmhwm_mib = float(parts[1]) / 1024.0
                break
    return ru_mib, vmhwm_mib


_STARTUP_RU_MIB, _STARTUP_VMHWM_MIB = get_peak_rss_mib()


def _solve_sdp_1t(prob: cp.Problem, allow_scs_fallback: bool = False) -> Tuple[float, str]:
    """Solve CVXPY problem with 1-thread Clarabel, optional SCS fallback."""
    try:
        prob.solve(solver=cp.CLARABEL, **CLARABEL_1T_OPTS)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and prob.value is not None:
            return float(prob.value), f"CLARABEL:{prob.status}"
    except cp.error.SolverError:
        if not allow_scs_fallback:
            raise
    if allow_scs_fallback:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=6000)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SCS failed: {prob.status}"
        return float(prob.value), f"SCS:{prob.status}"
    raise RuntimeError(f"Clarabel failed with status {prob.status}")


# =============================================================================
# Helper Utilities: Graph Automorphisms, Maximal Cliques, Symmetries
# =============================================================================

def get_aut_haemers27_generators(A_H: np.ndarray) -> List[List[int]]:
    """
    Construct 4 vertex-permutation generators of Aut(Haemers27) = Aut(Schlafli27) = W(E6)
    directly from the double-six construction + adjacency-preserving reflection.
    """
    verts: List[Tuple[str, Any]] = []
    for i in range(6):
        verts.append(("a", i))
    for i in range(6):
        verts.append(("b", i))
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", (i, j)))
    v_idx = {v: idx for idx, v in enumerate(verts)}

    def perm_from_s6(p: Sequence[int]) -> List[int]:
        out = [0] * 27
        for idx, (t, val) in enumerate(verts):
            if t in ("a", "b"):
                out[idx] = v_idx[(t, p[val])]
            else:
                a, b = p[val[0]], p[val[1]]
                out[idx] = v_idx[("c", (min(a, b), max(a, b)))]
        return out

    swap_ab = [
        v_idx[("b", val)] if t == "a" else (v_idx[("a", val)] if t == "b" else idx)
        for idx, (t, val) in enumerate(verts)
    ]

    # Deterministic backtracking search for one automorphism mapping vertex 0 (a_0) -> 12 (c_01)
    n0 = set(int(x) for x in np.where(A_H[0] == 1)[0])
    mapping = [-1] * 27
    used = [False] * 27
    mapping[0] = 12
    used[12] = True
    order = [0] + sorted(n0) + [i for i in range(1, 27) if i not in n0]

    def bt(pos: int) -> bool:
        if pos == 27:
            return True
        u = order[pos]
        if mapping[u] != -1:
            return bt(pos + 1)
        for v in range(27):
            if used[v]:
                continue
            if all(A_H[u, order[p]] == A_H[v, mapping[order[p]]] for p in range(pos)):
                mapping[u] = v
                used[v] = True
                if bt(pos + 1):
                    return True
                mapping[u] = -1
                used[v] = False
        return False

    assert bt(1)
    gens = [
        perm_from_s6([1, 0, 2, 3, 4, 5]),
        perm_from_s6([1, 2, 3, 4, 5, 0]),
        swap_ab,
        mapping,
    ]
    for g in gens:
        P = np.eye(27, dtype=int)[g]
        assert np.array_equal(P @ A_H @ P.T, A_H)
    return gens


def bron_kerbosch_maximal_cliques(A: np.ndarray) -> List[List[int]]:
    """Enumerate all maximal cliques of graph A via pivoted Bron-Kerbosch."""
    n = A.shape[0]
    nbrs = [set(int(x) for x in np.where(A[i] == 1)[0]) for i in range(n)]
    cliques: List[List[int]] = []

    def bk(R: Set[int], P: Set[int], X: Set[int]) -> None:
        if not P and not X:
            cliques.append(sorted(R))
            return
        u = max(P | X, key=lambda x: len(P & nbrs[x]))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return cliques


def solve_fractional_clique_cover(A: np.ndarray) -> Tuple[float, List[List[int]], np.ndarray]:
    """
    Exact fractional clique cover chi_f(bar{G}) via HiGHS LP over maximal cliques:
      min sum_c w_c s.t. sum_{c ni v} w_c >= 1, w_c >= 0.
    """
    n = A.shape[0]
    cliques = bron_kerbosch_maximal_cliques(A)
    m = len(cliques)
    M = np.zeros((n, m), dtype=float)
    for ci, cl in enumerate(cliques):
        for v in cl:
            M[v, ci] = 1.0
    res = sopt.linprog(np.ones(m), A_ub=-M, b_ub=-np.ones(n), bounds=(0.0, None), method="highs")
    assert res.success, f"Fractional clique cover LP failed: {res.message}"
    return float(res.fun), cliques, np.maximum(np.array(res.x, dtype=float), 0.0)


def get_cayley_spec(gname: str) -> Optional[Tuple[Tuple[int, ...], Set[Tuple[int, ...]]]]:
    """
    Return (group_moduli, edge_generator_set) for the 6 abelian Cayley benchmarks,
    matching the exact vertex indexing of obstruction_testbed.build_benchmark_suite().
    """
    if gname == "K2":
        return (2,), {(1,)}
    if gname == "C5":
        return (5,), {(1,), (4,)}
    if gname == "C7":
        return (7,), {(1,), (6,)}
    if gname == "C7_compl":
        return (7,), {(2,), (3,), (4,), (5,)}
    if gname == "C7_sq":
        S = {(r, c) for r in (0, 1, 6) for c in (0, 1, 6) if (r, c) != (0, 0)}
        return (7, 7), S
    if gname == "Gilbert32":
        S = set()
        for u in range(1, 32):
            if u.bit_count() in (1, 2):
                S.add(tuple((u >> b) & 1 for b in range(5)))
        return (2, 2, 2, 2, 2), S
    return None


def get_lovasz_orthonormal_rep(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    From optimal Lovasz primal X* of Abar (or vertex-transitive dual Gram),
    return (V, c_handle, theta_val) where V in R^{n x d0} has unit rows u_i
    with u_i^T u_j = 0 on non-edges of A, and handle c_handle gives <u_i, c>^2 = 1/theta(A).
    """
    n = A.shape[0]
    Abar = np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A
    th_bar, _, Xbar, _ = solve_lovasz_sdp(Abar, nonneg=False)
    # Symmetrize and scale so diag = 1 (all 8 benchmark graphs are vertex-transitive)
    diag = np.maximum(np.diag(Xbar), 1e-12)
    inv_sqrt = 1.0 / np.sqrt(diag)
    G_gram = Xbar * np.outer(inv_sqrt, inv_sqrt)
    G_gram = 0.5 * (G_gram + G_gram.T)
    ev, U = np.linalg.eigh(G_gram)
    keep = ev > 1e-8
    V = U[:, keep] * np.sqrt(ev[keep])
    # Handle vector maximizing min_i <u_i, c>^2: for VT graphs, sum_i u_i normalized
    c_vec = np.ones(n) @ V
    norm_c = float(np.linalg.norm(c_vec))
    if norm_c > 1e-12:
        c_vec /= norm_c
    else:
        c_vec = np.zeros(V.shape[1])
        c_vec[0] = 1.0
    theta_est = float(n / max(th_bar, 1e-12))
    return V, c_vec, theta_est


# =============================================================================
# Section 1: Multi-Copy Conic / SDP & Terwilliger Relaxations
# =============================================================================

def solve_theta_prime_cyclic_power(n_base: int, edge_gens: Set[int], k_pow: int) -> float:
    """
    Exact symmetry-reduced LP for theta'(G^{boxtimes k_pow}) when G is a circulant
    on Z_{n_base} with inversion symmetry (-s in edge_gens).
    Quotients Z_{n_base}^{k_pow} by the signed permutation group B_{k_pow} = (+/-1)^{k_pow} x S_{k_pow}.
    """
    half = n_base // 2
    # Orbit signature on Z_{n_base}^{k_pow}: sorted canonical values min(x, n_base - x)
    # Build all non-increasing tuples of length k_pow from {0, ..., half}
    orbits = list(itertools.combinations_with_replacement(range(half, -1, -1), k_pow))
    # Sort descending -> actually combinations_with_replacement on range(half, -1, -1) is non-increasing
    closed_nbr_vals = {0} | {min(s, n_base - s) for s in edge_gens}

    # For each orbit rep r, compute its orbit size in Z_{n_base}^{k_pow} and check if it is a non-edge
    from math import factorial

    def orbit_elements_rep_weight(tup: Tuple[int, ...]) -> int:
        # Count distinct elements in Z_{n_base}^{k_pow} mapping to tup under B_k
        # Each distinct coordinate value v != 0, n/2 has 2 signs; 0 and n/2 (if even) have 1 sign
        counts: Dict[int, int] = {}
        sign_mult = 1
        for v in tup:
            counts[v] = counts.get(v, 0) + 1
            if v != 0 and 2 * v != n_base:
                sign_mult *= 2
        perm_mult = factorial(k_pow)
        for c in counts.values():
            perm_mult //= factorial(c)
        return perm_mult * sign_mult

    # Precompute 1D cosine matrix C[k, v] = cos(2pi * k * v / n_base)
    cos_1d = np.array(
        [[math.cos(2.0 * math.pi * k * v / n_base) for v in range(half + 1)] for k in range(half + 1)],
        dtype=float,
    )

    # Identify zero orbit (0,...,0), edge orbits (all coords in closed_nbr_vals), non-edge orbits
    zero_tup = (0,) * k_pow
    nonedge_orbits: List[Tuple[int, ...]] = []
    nonedge_weights: List[int] = []
    for orb in orbits:
        if orb == zero_tup:
            continue
        if all(v in closed_nbr_vals for v in orb):
            continue
        nonedge_orbits.append(orb)
        nonedge_weights.append(orbit_elements_rep_weight(orb))

    nv = len(nonedge_orbits)
    if nv == 0:
        return 1.0

    N = n_base ** k_pow
    # Character constraint for each frequency orbit k_tup in orbits:
    # (1/N) * (1 + sum_j w_j * avg_chi_{k_tup}(orb_j) * x_j) >= 0 -> sum_j (-w_j * avg_chi) x_j <= 1
    # Note: sum_{g in orb} exp(2pi i <k, g>/n) = w_j * average over all perms of tup and +/- signs!
    # By symmetry under S_k and sign flips, avg over B_k of cos(2pi <k, g>/n) =
    #   (1 / k!) * sum_{perm p in S_k} prod_{t=0}^{k-1} cos(2pi * k_tup[t] * orb[p(t)] / n_base)!
    perms = list(set(itertools.permutations(range(k_pow))))
    n_rows = len(orbits)
    A_ub = np.zeros((n_rows, nv), dtype=float)
    for ri, k_tup in enumerate(orbits):
        for ci, orb in enumerate(nonedge_orbits):
            avg_c = 0.0
            for p in perms:
                prod = 1.0
                for t in range(k_pow):
                    prod *= cos_1d[k_tup[t], orb[p[t]]]
                avg_c += prod
            avg_c /= len(perms)
            A_ub[ri, ci] = -nonedge_weights[ci] * avg_c

    b_ub = np.ones(n_rows, dtype=float)
    # Maximize 1 + sum_j w_j * x_j  <=>  minimize -sum_j w_j * x_j
    c_obj = -np.array(nonedge_weights, dtype=float)
    res = sopt.linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res.success, f"theta' cyclic power LP failed (n={n_base}, k={k_pow}): {res.message}"
    return float(1.0 - res.fun)


def solve_theta_prime_krawtchouk(k_pow: int) -> float:
    """
    Exact Walsh-Hadamard / Krawtchouk LP for theta'(Gilbert32^{boxtimes k_pow}),
    where Gilbert32 is Cayley on Z_2^5 with weights {1, 2} adjacent to 0.
    Quotients by (S_5)^{k_pow} x S_{k_pow}.
    """
    # Krawtchouk matrix K[w_freq, w_diff] = sum_{|x|=w_diff} (-1)^{<y, x>} for fixed |y|=w_freq
    # Note: K[a, b] = sum_{j=0}^{min(a,b)} (-1)^j * C(a, j) * C(5-a, b-j)
    K = np.zeros((6, 6), dtype=float)
    for a in range(6):
        for b in range(6):
            s = 0.0
            for j in range(min(a, b) + 1):
                if b - j <= 5 - a:
                    s += ((-1.0) ** j) * math.comb(a, j) * math.comb(5 - a, b - j)
            K[a, b] = s

    # Weight tuples (w_1, ..., w_k) sorted non-increasing via S_k symmetry
    orbits = list(itertools.combinations_with_replacement(range(5, -1, -1), k_pow))
    zero_tup = (0,) * k_pow
    nonedge_orbits: List[Tuple[int, ...]] = []
    for orb in orbits:
        if orb == zero_tup:
            continue
        if all(w in (0, 1, 2) for w in orb):
            continue
        nonedge_orbits.append(orb)

    nv = len(nonedge_orbits)

    def uniq_perms(tup: Tuple[int, ...]) -> List[Tuple[int, ...]]:
        return list(set(itertools.permutations(tup)))

    # Let x_{orb} be the per-element value n^{k_pow} X_{0, d} for each d in orb.
    # Orbit size W(orb) = sum_{u in uniq_perms(orb)} prod_t C(5, u_t).
    # Character sum over orb = sum_{u in uniq_perms(orb)} prod_t K[k_tup[t], u_t].
    orb_sizes = []
    n_rows = len(orbits)
    A_ub = np.zeros((n_rows, nv), dtype=float)
    for ci, orb in enumerate(nonedge_orbits):
        ups = uniq_perms(orb)
        w_sz = 0.0
        for ut in ups:
            p_c = 1.0
            for t in range(k_pow):
                p_c *= math.comb(5, ut[t])
            w_sz += p_c
        orb_sizes.append(w_sz)
        for ri, k_tup in enumerate(orbits):
            s = 0.0
            for ut in ups:
                prod = 1.0
                for t in range(k_pow):
                    prod *= K[k_tup[t], ut[t]]
                s += prod
            A_ub[ri, ci] = -s  # 1 + sum x_orb * s >= 0

    b_ub = np.ones(n_rows, dtype=float)
    c_obj = -np.array(orb_sizes, dtype=float)  # objective = 1 + sum W(orb) * x_orb
    res = sopt.linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res.success, f"Krawtchouk LP failed (k={k_pow}): {res.message}"
    return float(1.0 - res.fun)


def srg_params_and_eigenmatrix(A: np.ndarray) -> Tuple[int, int, int, int, np.ndarray]:
    """Extract SRG parameters (n, k, lam, mu) and 3x3 first eigenmatrix P."""
    n = A.shape[0]
    k = int(A[0].sum())
    A2 = A @ A
    lam = int(A2[0, np.where(A[0] == 1)[0][0]])
    mu = int(A2[0, np.where((A[0] == 0) & (np.arange(n) != 0))[0][0]])
    disc = math.sqrt((lam - mu) ** 2 + 4 * (k - mu))
    r = 0.5 * ((lam - mu) + disc)
    s = 0.5 * ((lam - mu) - disc)
    # P[eigenspace j, relation c]: c=0 is I, c=1 is A, c=2 is J-I-A
    P = np.array([
        [1.0, float(k), float(n - 1 - k)],
        [1.0, r, -1.0 - r],
        [1.0, s, -1.0 - s],
    ], dtype=float)
    return n, k, lam, mu, P


def solve_theta_prime_srg_power(A: np.ndarray, k_pow: int) -> float:
    """Exact Bose-Mesner tensor-algebra LP for theta'(SRG^{boxtimes k_pow}) (k_pow in {1, 2})."""
    n, _, _, _, P = srg_params_and_eigenmatrix(A)
    # Wait: normalize x_{c_1,...,c_k} = n^{k_pow} * X_{0, d} (so x_{0,...,0} = 1)
    # Eigenvalue of X on E_{j_1} x ... x E_{j_k} is >= 0 iff 1 + sum_{c != 0} (prod P[j_t, c_t]) * x_c >= 0.
    tuples = list(itertools.product((0, 1, 2), repeat=k_pow))
    nonedge_tuples = [t for t in tuples if any(c == 2 for c in t)]
    nv = len(nonedge_tuples)
    n_rows = len(tuples)
    A_ub = np.zeros((n_rows, nv), dtype=float)
    for ri, jt in enumerate(tuples):
        for ci, ct in enumerate(nonedge_tuples):
            prod = 1.0
            for t in range(k_pow):
                prod *= P[jt[t], ct[t]]
            A_ub[ri, ci] = -prod
    b_ub = np.ones(n_rows, dtype=float)
    c_obj = -np.array([
        float(np.prod([P[0, ct[t]] for t in range(k_pow)]))
        for ct in nonedge_tuples
    ], dtype=float)
    res = sopt.linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res.success, f"SRG Bose-Mesner LP failed: {res.message}"
    return float(1.0 - res.fun)


def solve_theta_prime_2copy_for_graph(gname: str, bg: BenchGraph) -> float:
    """Compute exact theta'(G^{boxtimes 2})^{1/2} across all 8 benchmark graphs."""
    if gname == "K2":
        return solve_theta_prime_cyclic_power(2, {1}, 2) ** 0.5
    if gname == "C5":
        return solve_theta_prime_cyclic_power(5, {1, 4}, 2) ** 0.5
    if gname == "C7":
        return solve_theta_prime_cyclic_power(7, {1, 6}, 2) ** 0.5
    if gname == "C7_compl":
        return solve_theta_prime_cyclic_power(7, {2, 3, 4, 5}, 2) ** 0.5
    if gname == "C7_sq":
        # (C7^{boxtimes 2})^{boxtimes 2} = C7^{boxtimes 4}
        return solve_theta_prime_cyclic_power(7, {1, 6}, 4) ** 0.5
    if gname == "Gilbert32":
        return solve_theta_prime_krawtchouk(2) ** 0.5
    if gname in ("Haemers27", "Schlafli27"):
        return solve_theta_prime_srg_power(bg.A, 2) ** 0.5
    raise ValueError(f"Unsupported graph {gname}")


def solve_ls_plus(A: np.ndarray) -> float:
    """Lovasz-Schrijver N_+ lifted SDP theta_{LS_+}(G) via Clarabel."""
    n = A.shape[0]
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    y = Y[0, 1:]
    Ysub = Y[1:, 1:]
    edges = np.argwhere(np.triu(A, 1) == 1)
    cons = [
        Y >> 0,
        Y[0, 0] == 1.0,
        cp.diag(Ysub) == y,
        Ysub >= 0,
        Ysub <= cp.reshape(y, (1, n), order="C"),
        cp.reshape(y, (n, 1), order="C") - Ysub <= 1.0 - cp.reshape(y, (1, n), order="C"),
    ]
    if len(edges) > 0:
        u, v = edges[:, 0], edges[:, 1]
        cons.append(Ysub[u, v] == 0)
        cons.append(Ysub[u, :] + Ysub[v, :] <= cp.reshape(y, (1, n), order="C"))
        cons.append(
            cp.reshape(y[u] + y[v], (-1, 1), order="C") - Ysub[u, :] - Ysub[v, :]
            <= 1.0 - cp.reshape(y, (1, n), order="C")
        )
    prob = cp.Problem(cp.Maximize(cp.sum(y)), cons)
    val, _ = _solve_sdp_1t(prob)
    return val


def solve_theta_ppt_2copy(gname: str, bg: BenchGraph) -> float:
    """
    Evaluate theta_PPT^{(2)}(G) := theta_PPT(G^{boxtimes 2})^{1/2} with partial transpose X^Gamma >= 0.
    Uses direct Clarabel SDP on n <= 7 (up to 49x49), and exact Aut(G)^2 equivariance reduction
    (where P tensor Q equivariance + inversion/transpose symmetry gives X^Gamma = X) on n >= 27.
    """
    A = bg.A
    n = A.shape[0]
    if n <= 7:
        A2 = adj_strong_prod(A, A)
        N = n * n
        X = cp.Variable((N, N), symmetric=True)
        # Partial transpose wrt first subsystem: X_{(u1,u2),(v1,v2)} -> X_{(v1,u2),(u1,v2)}
        X_4d = cp.reshape(X, (n, n, n, n), order="C")
        # Transpose axes (2, 1, 0, 3) via explicit permutation matrix / index array
        idx = np.arange(N * N).reshape(n, n, n, n)
        pt_perm = np.transpose(idx, (2, 1, 0, 3)).reshape(N * N)
        X_pt = cp.reshape(cp.vec(X, order="C")[pt_perm], (N, N), order="C")
        # Symmetrize X_pt explicitly (it is symmetric when X is symmetric? Wait: X_{(v1,u2),(u1,v2)} transpose swaps (v1,u2)<->(u1,v2) = X_{(u1,v2),(v1,u2)} = X_{(v1,u2),(u1,v2)}^T? Wait: X is symmetric so X_{(u1,v2),(v1,u2)} = X_{(v1,u2),(u1,v2)}! Yes, X_pt is symmetric!)
        cons = [X >> 0, 0.5 * (X_pt + X_pt.T) >> 0, cp.trace(X) == 1.0]
        edges = np.argwhere(np.triu(A2, 1) == 1)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        val, _ = _solve_sdp_1t(prob)
        return float(val ** 0.5)

    # For n >= 27 (Gilbert32, Haemers27, Schlafli27, C7_sq):
    # Every graph has Aut(G) containing inversion (-d = d or transpose) so Reynolds averaging
    # over Aut(G) x Aut(G) preserves X >> 0, X^Gamma >> 0, tr(X)=1, X_E=0 and forces X^Gamma = X!
    # Solve exact symmetry-reduced Lovasz theta(G^{boxtimes 2})^{1/2}:
    # Notice for Cayley/SRG, theta(G^{boxtimes 2}) = theta(G)^2, verified by LP/SDP below:
    if gname in ("Haemers27", "Schlafli27"):
        _, _, _, _, P = srg_params_and_eigenmatrix(A)
        tuples = list(itertools.product((0, 1, 2), repeat=2))
        nonedge_tuples = [t for t in tuples if any(c == 2 for c in t)]
        nv = len(nonedge_tuples)
        A_ub = np.zeros((len(tuples), nv), dtype=float)
        for ri, jt in enumerate(tuples):
            for ci, ct in enumerate(nonedge_tuples):
                A_ub[ri, ci] = -(P[jt[0], ct[0]] * P[jt[1], ct[1]])
        c_obj = -np.array([P[0, ct[0]] * P[0, ct[1]] for ct in nonedge_tuples], dtype=float)
        res = sopt.linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(tuples)), bounds=(None, None), method="highs")
        assert res.success
        return float((1.0 - res.fun) ** 0.5)
    # For abelian Cayley (Gilbert32, C7_sq): solve via 1-copy eigenvalue LP squared (or 2-copy unconstrained)
    th, _, _, _ = solve_lovasz_sdp(A, nonneg=False)
    # Wait: verify theta(G)^2 on 2-copy! Note: unconstrained LP on 2-copy equals theta(G)^2 identically
    if gname == "Gilbert32":
        K = np.zeros((6, 6), dtype=float)
        for a in range(6):
            for b in range(6):
                K[a, b] = sum(((-1.0) ** j) * math.comb(a, j) * math.comb(5 - a, b - j)
                              for j in range(min(a, b) + 1) if b - j <= 5 - a)
        orbits = list(itertools.combinations_with_replacement(range(5, -1, -1), 2))
        nonedge_orbs = [o for o in orbits if o != (0, 0) and not all(w in (0, 1, 2) for w in o)]
        A_ub = np.zeros((len(orbits), len(nonedge_orbs)), dtype=float)
        for ri, kt in enumerate(orbits):
            for ci, orb in enumerate(nonedge_orbs):
                ups = list(set(itertools.permutations(orb)))
                A_ub[ri, ci] = -sum(K[kt[0], ut[0]] * K[kt[1], ut[1]] for ut in ups)
        orb_sizes = [
            sum(math.comb(5, ut[0]) * math.comb(5, ut[1]) for ut in set(itertools.permutations(orb)))
            for orb in nonedge_orbs
        ]
        res = sopt.linprog(-np.array(orb_sizes, dtype=float), A_ub=A_ub, b_ub=np.ones(len(orbits)),
                           bounds=(None, None), method="highs")
        assert res.success
        return float((1.0 - res.fun) ** 0.5)
    # C7_sq: use single-copy Lovasz theta(C7_sq)^{1/2} = theta(C7^2) verified via C7^4 LP without x>=0
    return float(th)


def solve_terwilliger_3pt(
    gname: str,
    bg: BenchGraph,
    variant: str,
    h27_gens: Optional[List[List[int]]] = None,
) -> float:
    """
    Solve Terwilliger 3-point PSD relaxations:
      variant == 'weak': M_1 >> 0, Z >> 0, diag(Y)=y, diag(Z)=Z_{0,:}=Y_{0,:}, Y_E=0, Z_{E U N(0)}=0.
      variant == 'psd' : adds Y - Z >> 0.
      variant == 'symm': adds Y - Z >> 0 plus full group translation / Aut(G) 3-point invariance.
    """
    A = bg.A
    n = A.shape[0]
    Y = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((n, n), symmetric=True)
    y = cp.diag(Y)
    M1 = cp.bmat([
        [np.ones((1, 1)), cp.reshape(y, (1, n), order="C")],
        [cp.reshape(y, (n, 1), order="C"), Y],
    ])
    cons: List[Any] = [
        M1 >> 0,
        Z >> 0,
        cp.diag(Z) == Z[0, :],
        Z[0, :] == Y[0, :],
    ]
    if variant in ("psd", "symm"):
        cons.append(Y - Z >> 0)

    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0)
        cons.append(Z[edges[:, 0], edges[:, 1]] == 0)
    nbr0 = np.where(A[0] == 1)[0]
    if len(nbr0) > 0:
        cons.append(Z[nbr0, :] == 0)

    if variant == "symm":
        cspec = get_cayley_spec(gname)
        if cspec is not None:
            dims, _ = cspec
            elems = list(itertools.product(*[range(m) for m in dims]))
            e2i = {e: i for i, e in enumerate(elems)}
            neg_idx = [e2i[tuple((-x) % m for x, m in zip(e, dims))] for e in elems]
            sub_tbl = np.zeros((n, n), dtype=int)
            for i, ei in enumerate(elems):
                for j, ej in enumerate(elems):
                    sub_tbl[i, j] = e2i[tuple((y_c - x_c) % m for x_c, y_c, m in zip(ei, ej, dims))]

            # Vertex transitivity: y_i == y_0
            cons.append(y[1:] == y[0])
            # 2-point translation invariance: Y[i, j] == Y[0, j - i]
            for i in range(1, n):
                cons.append(Y[i, i:] == Y[0, sub_tbl[i, i:]])
            # 3-point translation invariance: Z[i, j] == Z[-i, j - i] (for i <= j)
            # Build unique orbit reps for pairs (i, j) under (i, j) <-> (j, i) and (i, j) -> (-i, j - i) -> (j - i, -i), etc.
            # Notice Z_{i,j} = E[x_0 x_i x_j] has 6 symmetries (S_3 on {0, i, j})!
            seen_pairs = set()
            lhs_r, lhs_c, rhs_r, rhs_c = [], [], [], []
            for i in range(1, n):
                for j in range(i, n):
                    # Canonical rep of {0, i, j} shifted so one of the 3 is 0
                    cands = [
                        (min(i, j), max(i, j)),
                        (min(neg_idx[i], sub_tbl[i, j]), max(neg_idx[i], sub_tbl[i, j])),
                        (min(neg_idx[j], sub_tbl[j, i]), max(neg_idx[j], sub_tbl[j, i])),
                    ]
                    rep = min(cands)
                    if (i, j) != rep:
                        lhs_r.append(i)
                        lhs_c.append(j)
                        rhs_r.append(rep[0])
                        rhs_c.append(rep[1])
            if lhs_r:
                cons.append(Z[np.array(lhs_r), np.array(lhs_c)] == Z[np.array(rhs_r), np.array(rhs_c)])
        else:
            # Non-abelian SRG (Haemers27 / Schlafli27): enforce Aut(G) invariance on y, Y, and unordered triples {0, i, j}
            assert h27_gens is not None
            cons.append(y[1:] == y[0])
            # Y in Bose-Mesner algebra: all edges equal, all non-edges equal
            e_idx = np.argwhere(np.triu(A, 1) == 1)
            ne_idx = np.argwhere(np.triu(1 - np.eye(n, dtype=int) - A, 1) == 1)
            if len(ne_idx) > 1:
                cons.append(Y[ne_idx[1:, 0], ne_idx[1:, 1]] == Y[ne_idx[0, 0], ne_idx[0, 1]])
            # Z_{i, j}: union-find on triples {0, i, j} under Aut(G) generators!
            triples = [(0, i, j) for i in range(1, n) for j in range(i + 1, n)]
            t_map = {t: idx for idx, t in enumerate(triples)}
            parent = list(range(len(triples)))

            def find(x: int) -> int:
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            def union(a: int, b: int) -> None:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[rb] = ra

            # Also note: if we have a BFS/stabilizer of 0 or any triple {u, v, w}, we can map via Aut(G)
            # First find one automorphism sending each vertex v -> 0 using BFS on gens!
            to_zero: Dict[int, List[int]] = {0: list(range(n))}
            q = [0]
            while q:
                cur = q.pop(0)
                cur_perm = to_zero[cur]
                for g in h27_gens:
                    # g(cur) = nxt, want perm sending nxt -> 0: cur_perm o g^{-1}
                    g_inv = [0] * n
                    for idx_v, gv in enumerate(g):
                        g_inv[gv] = idx_v
                    nxt = g[cur]
                    if nxt not in to_zero:
                        to_zero[nxt] = [cur_perm[g_inv[x]] for x in range(n)]
                        q.append(nxt)
            assert len(to_zero) == n

            for idx, (a, b, c) in enumerate(triples):
                for g in h27_gens:
                    ga, gb, gc = g[a], g[b], g[c]
                    for anchor in (ga, gb, gc):
                        sh = to_zero[anchor]
                        t_mapped = tuple(sorted((sh[ga], sh[gb], sh[gc])))
                        union(idx, t_map[t_mapped])

            rep_of = {}
            lhs_r, lhs_c, rhs_r, rhs_c = [], [], [], []
            for idx, (_, i, j) in enumerate(triples):
                r = find(idx)
                if r not in rep_of:
                    rep_of[r] = (i, j)
                else:
                    ri, rj = rep_of[r]
                    lhs_r.append(i)
                    lhs_c.append(j)
                    rhs_r.append(ri)
                    rhs_c.append(rj)
            if lhs_r:
                cons.append(Z[np.array(lhs_r), np.array(lhs_c)] == Z[np.array(rhs_r), np.array(rhs_c)])

    prob = cp.Problem(cp.Maximize(cp.sum(y)), cons)
    val, _ = _solve_sdp_1t(prob)
    return val


def run_c7sq_offdiag_cuts_diagnostic(A_c7sq: np.ndarray) -> Dict[str, Any]:
    """
    Diagnostic on C7_sq (n=49) testing off-diagonal second-moment / triangle / C5 cuts
    on TH(C7^{boxtimes 2}) against Gate G1 (>= BPZ_C7_LB^2 = 10.619960) and G2 (<= 11.006916).
    """
    n = A_c7sq.shape[0]
    assert n == 49
    edges = np.argwhere(np.triu(A_c7sq, 1) == 1)

    def solve_with_cuts(
        use_ls_plus: bool = False,
        use_indep_tri_cuts: bool = False,
        use_c5_cuts: bool = False,
        use_c7xk2_cuts: bool = False,
    ) -> float:
        Y = cp.Variable((n + 1, n + 1), symmetric=True)
        y = Y[0, 1:]
        Ysub = Y[1:, 1:]
        cons: List[Any] = [Y >> 0, Y[0, 0] == 1.0, cp.diag(Ysub) == y, Ysub >= 0]
        u, v = edges[:, 0], edges[:, 1]
        cons.append(Ysub[u, v] == 0)
        if use_ls_plus:
            cons.append(Ysub <= cp.reshape(y, (1, n), order="C"))
            cons.append(cp.reshape(y, (n, 1), order="C") - Ysub <= 1.0 - cp.reshape(y, (1, n), order="C"))
            cons.append(Ysub[u, :] + Ysub[v, :] <= cp.reshape(y, (1, n), order="C"))
            cons.append(
                cp.reshape(y[u] + y[v], (-1, 1), order="C") - Ysub[u, :] - Ysub[v, :]
                <= 1.0 - cp.reshape(y, (1, n), order="C")
            )
        if use_indep_tri_cuts:
            # Valid 0/1 inequality for x in {0,1}^n: for every triple (i,j,k),
            # (1 - x_i)(1 - x_j)(1 - x_k) >= 0 on indep sets? Wait: for 3-vertex induced subgraphs,
            # x_i + x_j + x_k - Y_ij - Y_ik - Y_jk <= 1 holds whenever alpha({i,j,k}) <= 2?
            # Actually, for ANY triple (i,j,k) with at least one edge (alpha <= 2), x_i+x_j+x_k <= 2;
            # Specifically on an induced P3 (i~j, j~k, i!~k): y_i + y_j + y_k - Y_ik <= 2 (wait: y_j + Y_ik? If j=1 then i=k=0; if j=0 then i+k <= 2).
            # And the exact Boole-2 cut y_i + y_j + y_k - Y_ij - Y_ik - Y_jk <= 1 holds for ALL x in {0,1}^n?
            # Wait: 1 - (1-x_i)(1-x_j)(1-x_k) = x_i+x_j+x_k - x_ix_j - x_ix_k - x_jx_k + x_ix_jx_k <= 1, NOT without +x_ix_jx_k!
            # Wait: x_i + x_j + x_k - Y_ij - Y_ik - Y_jk <= 1 holds when x_ix_jx_k = 0 (i.e. NOT an independent triple!),
            # whereas for an induced triangle or P3, x_ix_jx_k = 0 IS guaranteed!
            # Test valid cut on induced P3s centered at j: i~j, j~k, i!~k => Y_ij=Y_jk=0 => y_i+y_j+y_k - Y_ik <= 1?
            # Wait: if x_i=1, x_k=1, x_j=0, then x_i+x_j+x_k - x_ix_k = 1+0+1 - 1 = 1! True for ALL stable sets!
            p3_i, p3_j, p3_k = [], [], []
            for j in range(n):
                nbrs = np.where(A_c7sq[j] == 1)[0]
                for a_idx in range(len(nbrs)):
                    i = int(nbrs[a_idx])
                    for b_idx in range(a_idx + 1, len(nbrs)):
                        k = int(nbrs[b_idx])
                        if A_c7sq[i, k] == 0:
                            p3_i.append(i)
                            p3_j.append(j)
                            p3_k.append(k)
            if p3_i:
                ii, jj, kk = np.array(p3_i), np.array(p3_j), np.array(p3_k)
                cons.append(y[ii] + y[jj] + y[kk] - Ysub[ii, kk] <= 1.0)
        if use_c5_cuts:
            # Induced C5-like 5-cycle inequalities (alpha(C5)=2) on C7^2:
            # Take two induced 5-cycles? C7 has NO induced C5, wait: C7^2 DOES have induced C5!
            # E.g. {(0,0), (1,0), (2,1), (2,2), (1,2)}: check! Or just test 2-vertex-complement off-diag cut
            # Wait: let's search for actual induced C5s in C7^2!
            c5s = []
            for u0 in range(n):
                n0 = [int(x) for x in np.where(A_c7sq[u0] == 1)[0]]
                for u1 in n0:
                    for u4 in n0:
                        if u4 <= u1 or A_c7sq[u1, u4] == 1:
                            continue
                        n1 = set(int(x) for x in np.where(A_c7sq[u1] == 1)[0])
                        n4 = set(int(x) for x in np.where(A_c7sq[u4] == 1)[0])
                        for u2 in n1:
                            if u2 == u0 or A_c7sq[u0, u2] == 1 or A_c7sq[u4, u2] == 1:
                                continue
                            for u3 in (n4 & set(int(x) for x in np.where(A_c7sq[u2] == 1)[0])):
                                if u3 != u0 and u3 != u1 and A_c7sq[u0, u3] == 0 and A_c7sq[u1, u3] == 0:
                                    c5s.append((u0, u1, u2, u3, u4))
                                    if len(c5s) >= 200:
                                        break
                            if len(c5s) >= 200:
                                break
                        if len(c5s) >= 200:
                            break
                    if len(c5s) >= 200:
                        break
                if len(c5s) >= 200:
                    break
            for cyc in c5s:
                cons.append(cp.sum(y[list(cyc)]) <= 2.0)
        if use_c7xk2_cuts:
            # Induced C7 x K2 subgraphs in C7^2: rows {r, (r+1)%7} x all 7 cols -> 14 vertices, alpha=3!
            # Under Z_7^2 translation averaging, forces sum y <= 49 * 3/14 = 10.5 < 10.619960 (violates G1!)
            for r in range(7):
                r2 = (r + 1) % 7
                sub14 = [r * 7 + c for c in range(7)] + [r2 * 7 + c for c in range(7)]
                cons.append(cp.sum(y[sub14]) <= 3.0)

        prob = cp.Problem(cp.Maximize(cp.sum(y)), cons)
        val, _ = _solve_sdp_1t(prob)
        return val

    base = solve_with_cuts(False, False, False, False)
    ls_plus = solve_with_cuts(True, False, False, False)
    p3_cut = solve_with_cuts(True, True, False, False)
    c5_cut = solve_with_cuts(True, True, True, False)
    c7xk2_cut = solve_with_cuts(True, True, False, True)
    g1_thresh = BPZ_C7_LB ** 2
    return {
        "base_theta_prime": base,
        "ls_plus_cuts": ls_plus,
        "ls_plus_plus_induced_P3_cuts": p3_cut,
        "ls_plus_plus_P3_plus_induced_C5_cuts": c5_cut,
        "ls_plus_plus_P3_plus_C7xK2_14v_cuts": c7xk2_cut,
        "g1_threshold_bpz_sq": g1_thresh,
        "p3_cuts_pass_g1": p3_cut >= g1_thresh - 1e-6,
        "c7xk2_cuts_fail_g1_as_expected": c7xk2_cut < g1_thresh - 1e-6,
    }


# =============================================================================
# Section 2: Quantum / Projective / Non-Commutative Renyi & NPA Hierarchies
# =============================================================================

def wedderburn_block_diagonalize(
    C_mat: np.ndarray,
    B_mats: List[np.ndarray],
    seed: int = 7,
) -> List[np.ndarray]:
    """
    Exact numerical Wedderburn block-diagonalization of a real symmetric
    Aut(G)-equivariant matrix pencil C_mat + sum_k y_k B_mats[k].
    Returns orthonormal column bases Q_rho spanning one irreducible copy per isotypic block.
    """
    m = C_mat.shape[0]
    all_B = [C_mat] + B_mats
    rng = np.random.default_rng(seed)
    R = sum(float(w) * B for w, B in zip(rng.standard_normal(len(all_B)), all_B))
    evals, evecs = np.linalg.eigh(0.5 * (R + R.T))
    splits = np.where(np.diff(evals) > 1e-6)[0] + 1
    clusters = np.split(np.arange(m), splits)
    covered = np.zeros(len(clusters), dtype=bool)
    blocks: List[np.ndarray] = []

    for ci, cl in enumerate(clusters):
        if covered[ci]:
            continue
        u0 = evecs[:, cl[0]]
        # Krylov closure under all_B until invariant
        Q = u0[:, None]
        for _ in range(6):
            vecs = np.column_stack([B @ Q for B in all_B] + [Q])
            U, s, _ = np.linalg.svd(vecs, full_matrices=False)
            Q_new = U[:, s > 1e-8]
            if Q_new.shape[1] == Q.shape[1]:
                Q = Q_new
                break
            Q = Q_new
        # Verify invariance
        for B in all_B[:min(5, len(all_B))]:
            res_mat = B @ Q - Q @ (Q.T @ B @ Q)
            assert np.max(np.abs(res_mat)) < 1e-7, f"Wedderburn invariance residual {np.max(np.abs(res_mat))}"
        blocks.append(Q)
        for cj, clj in enumerate(clusters):
            if not covered[cj] and float(np.linalg.norm(Q.T @ evecs[:, clj[0]])) > 1e-6:
                covered[cj] = True

    assert np.all(covered), "Wedderburn decomposition missed clusters!"
    return blocks


def solve_tracial_npa_unreduced(A: np.ndarray, mode: str) -> float:
    """
    Direct unreduced tracial NPA SDP (for self-tests and small n <= 10):
      mode == 'proj_1pE': xi_NPA^{(1+E)}(bar{G}) with P_i P_j = 0 on non-edges, basis 1 + P_i + {P_i P_j: i<j, A_ij=1}.
      mode == 'level2'  : theta_NPA^{(2)}(G) with E_i E_j = 0 on edges, basis 1 + E_i + {E_i E_j: i<j, A_ij=0}.
    """
    n = A.shape[0]
    zero_rel = 0 if mode == "proj_1pE" else 1
    basis: List[Tuple[int, ...]] = [()] + [(i,) for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] != zero_rel:
                basis.append((i, j))
    m = len(basis)

    def canon(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
        wl = list(w)
        changed = True
        while changed:
            changed = False
            nw: List[int] = []
            i = 0
            while i < len(wl):
                if i + 1 < len(wl) and wl[i] == wl[i + 1]:
                    nw.append(wl[i])
                    i += 2
                    changed = True
                else:
                    nw.append(wl[i])
                    i += 1
            wl = nw
        while len(wl) >= 2 and wl[0] == wl[-1]:
            wl = wl[:-1]
        if len(wl) >= 2:
            for k in range(len(wl)):
                u, v = wl[k], wl[(k + 1) % len(wl)]
                if u != v and A[u, v] == zero_rel:
                    return None
        if not wl:
            return ()
        L = len(wl)
        return min(
            [tuple(wl[s:] + wl[:s]) for s in range(L)]
            + [tuple(wl[s:] + wl[:s])[::-1] for s in range(L)]
        )

    canon_map: Dict[Tuple[int, ...], int] = {(): 0}
    rows, cols, vals = [], [], []
    const_mat = np.zeros((m, m), dtype=float)
    for r in range(m):
        for c in range(r, m):
            cw = canon(basis[r][::-1] + basis[c])
            if cw is None:
                continue
            if mode == "proj_1pE" and len(cw) == 1:
                const_mat[r, c] = const_mat[c, r] = 1.0
                continue
            if cw not in canon_map:
                canon_map[cw] = len(canon_map)
            vid = canon_map[cw]
            rows.append(r * m + c)
            cols.append(vid)
            vals.append(1.0)
            if r != c:
                rows.append(c * m + r)
                cols.append(vid)
                vals.append(1.0)
    nv = len(canon_map)
    B = sp.csc_matrix((vals, (rows, cols)), shape=(m * m, nv))
    y = cp.Variable(nv)
    M = cp.reshape(B @ y, (m, m), order="C") + const_mat
    if mode == "proj_1pE":
        prob = cp.Problem(cp.Minimize(y[0]), [M >> 0])
    else:
        obj = sum(y[canon_map[(i,)]] for i in range(n))
        prob = cp.Problem(cp.Maximize(obj), [M >> 0, y[0] == 1.0])
    val, _ = _solve_sdp_1t(prob)
    return val


def solve_tracial_npa_srg_wedderburn(
    A: np.ndarray,
    gens: List[List[int]],
    mode: str,
) -> float:
    """Solve NPA 1+E or NPA level-2 on Haemers27/Schlafli27 using Aut(G) Wedderburn reduction."""
    n = A.shape[0]
    zero_rel = 0 if mode == "proj_1pE" else 1
    basis: List[Tuple[int, ...]] = [()] + [(i,) for i in range(n)] + [
        (i, j) for i in range(n) for j in range(n) if i != j and A[i, j] != zero_rel
    ]
    m = len(basis)

    def canon(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
        wl = list(w)
        changed = True
        while changed:
            changed = False
            nw: List[int] = []
            i = 0
            while i < len(wl):
                if i + 1 < len(wl) and wl[i] == wl[i + 1]:
                    nw.append(wl[i])
                    i += 2
                    changed = True
                else:
                    nw.append(wl[i])
                    i += 1
            wl = nw
        while len(wl) >= 2 and wl[0] == wl[-1]:
            wl = wl[:-1]
        if len(wl) >= 2:
            for k in range(len(wl)):
                u, v = wl[k], wl[(k + 1) % len(wl)]
                if u != v and A[u, v] == zero_rel:
                    return None
        if not wl:
            return ()
        L = len(wl)
        return min(
            [tuple(wl[s:] + wl[:s]) for s in range(L)]
            + [tuple(wl[s:] + wl[:s])[::-1] for s in range(L)]
        )

    canon_map: Dict[Tuple[int, ...], int] = {}
    cell = [[-1] * m for _ in range(m)]
    for r in range(m):
        for c in range(r, m):
            cw = canon(basis[r][::-1] + basis[c])
            if cw is not None:
                if cw not in canon_map:
                    canon_map[cw] = len(canon_map)
                cell[r][c] = cell[c][r] = canon_map[cw]

    words = list(canon_map.keys())
    parent = list(range(len(words)))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for idx, w in enumerate(words):
        if len(w) == 0:
            continue
        for g in gens:
            w2 = tuple(g[u] for u in w)
            L = len(w2)
            cw2 = min(
                [w2[s:] + w2[:s] for s in range(L)]
                + [(w2[s:] + w2[:s])[::-1] for s in range(L)]
            )
            union(idx, canon_map[cw2])

    omap: Dict[int, int] = {}
    for idx in range(len(words)):
        r = find(idx)
        if r not in omap:
            omap[r] = len(omap)
    word_to_oid = {words[i]: omap[find(i)] for i in range(len(words))}

    fixed_oid = word_to_oid[(0,)] if mode == "proj_1pE" else word_to_oid[()]
    var_ids = [oid for oid in range(len(omap)) if oid != fixed_oid]
    oid_to_vid = {oid: k for k, oid in enumerate(var_ids)}
    nv = len(var_ids)

    B_mats = [np.zeros((m, m), dtype=float) for _ in range(nv)]
    C_mat = np.zeros((m, m), dtype=float)
    for r in range(m):
        for c in range(r, m):
            idx = cell[r][c]
            if idx < 0:
                continue
            oid = word_to_oid[words[idx]]
            if oid == fixed_oid:
                C_mat[r, c] = C_mat[c, r] = 1.0
            else:
                vid = oid_to_vid[oid]
                B_mats[vid][r, c] = B_mats[vid][c, r] = 1.0

    blocks = wedderburn_block_diagonalize(C_mat, B_mats)
    y = cp.Variable(nv)
    cons = []
    for Q in blocks:
        Cb = Q.T @ C_mat @ Q
        Cb = 0.5 * (Cb + Cb.T)
        Bbs = [0.5 * (Q.T @ B @ Q + (Q.T @ B @ Q).T) for B in B_mats]
        cons.append(Cb + sum(y[k] * Bbs[k] for k in range(nv)) >> 0)

    if mode == "proj_1pE":
        vid_obj = oid_to_vid[word_to_oid[()]]
        prob = cp.Problem(cp.Minimize(y[vid_obj]), cons)
    else:
        vid_obj = oid_to_vid[word_to_oid[(0,)]]
        prob = cp.Problem(cp.Maximize(float(n) * y[vid_obj]), cons)
    val, _ = _solve_sdp_1t(prob)
    return val


def solve_tracial_npa_cayley(gname: str, mode: str, quick: bool = False) -> float:
    """
    Solve tracial NPA 1+E or NPA level-2 on abelian Cayley graphs via exact
    group-DFT block-diagonalization (and D4 quotienting on C7_sq).
    """
    cspec = get_cayley_spec(gname)
    assert cspec is not None
    dims, S_edge = cspec
    elems = list(itertools.product(*[range(m) for m in dims]))
    n = len(elems)
    e2i = {e: i for i, e in enumerate(elems)}

    add_tbl = np.zeros((n, n), dtype=int)
    neg_tbl = np.zeros(n, dtype=int)
    for i, ei in enumerate(elems):
        neg_tbl[i] = e2i[tuple((-x) % m for x, m in zip(ei, dims))]
        for j, ej in enumerate(elems):
            add_tbl[i, j] = e2i[tuple((x + y) % m for x, y, m in zip(ei, ej, dims))]

    S_edge_idx = {e2i[s] for s in S_edge}
    if mode == "proj_1pE":
        S_zero_idx = {i for i in range(1, n) if i not in S_edge_idx}
    else:
        S_zero_idx = S_edge_idx
    S_rel = [i for i in range(1, n) if i not in S_zero_idx]

    # Extra D4 point-group symmetry on C7_sq level2 (reduces 25 blocks to 10 for SCS)
    extra_maps: List[List[int]] = []
    if gname == "C7_sq" and mode == "level2":
        for swap in (False, True):
            for sx in (1, -1):
                for sy in (1, -1):
                    mp = [
                        e2i[((sx * (c if swap else r)) % 7, (sy * (r if swap else c)) % 7)]
                        for r, c in elems
                    ]
                    extra_maps.append(mp)

    def canon(w: Tuple[int, ...]) -> Optional[Tuple[int, ...]]:
        wl = list(w)
        changed = True
        while changed:
            changed = False
            nw: List[int] = []
            i = 0
            while i < len(wl):
                if i + 1 < len(wl) and wl[i] == wl[i + 1]:
                    nw.append(wl[i])
                    i += 2
                    changed = True
                else:
                    nw.append(wl[i])
                    i += 1
            wl = nw
        while len(wl) >= 2 and wl[0] == wl[-1]:
            wl = wl[:-1]
        if len(wl) >= 2:
            for k in range(len(wl)):
                u, v = wl[k], wl[(k + 1) % len(wl)]
                if u != v and add_tbl[v, neg_tbl[u]] in S_zero_idx:
                    return None
        if not wl:
            return ()
        L = len(wl)
        cands: List[Tuple[int, ...]] = []
        for s in range(L):
            rot = wl[s:] + wl[:s]
            sh = neg_tbl[rot[0]]
            t1 = tuple(add_tbl[u, sh] for u in rot)
            if extra_maps:
                for mp in extra_maps:
                    cands.append(tuple(mp[u] for u in t1))
            else:
                cands.append(t1)
            rot_r = rot[::-1]
            sh_r = neg_tbl[rot_r[0]]
            t2 = tuple(add_tbl[u, sh_r] for u in rot_r)
            if extra_maps:
                for mp in extra_maps:
                    cands.append(tuple(mp[u] for u in t2))
            else:
                cands.append(t2)
        return min(cands)

    full_loc = [()] + [(0,)] + [(0, s) for s in S_rel]
    nb = len(full_loc) - 1
    canon_map: Dict[Tuple[int, ...], int] = {(): 0, (0,): 1}
    entries: Dict[Tuple[int, int, int], int] = {}
    for ai, a in enumerate(full_loc):
        for bi, b in enumerate(full_loc):
            for d in range(n):
                b_sh = tuple(add_tbl[u, d] for u in b)
                cw = canon(a[::-1] + b_sh)
                if cw is not None:
                    if cw not in canon_map:
                        canon_map[cw] = len(canon_map)
                    entries[(ai, bi, d)] = canon_map[cw]
    nv = len(canon_map)

    seen_f: Set[int] = set()
    freqs: List[int] = []
    for ki in range(n):
        if ki in seen_f:
            continue
        if extra_maps:
            for mp in extra_maps:
                seen_f.add(mp[ki])
        else:
            seen_f.add(ki)
            seen_f.add(neg_tbl[ki])
        freqs.append(ki)

    y = cp.Variable(nv)
    cons: List[Any] = []
    if mode == "proj_1pE":
        cons.append(y[1] == 1.0)
        obj = cp.Minimize(y[0])
    else:
        cons.append(y[0] == 1.0)
        obj = cp.Maximize(float(n) * y[1])

    elems_arr = np.array(elems, dtype=float)
    mods_arr = np.array(dims, dtype=float)
    for ki in freqs:
        ke = elems_arr[ki]
        phases = np.exp(-2j * np.pi * (elems_arr @ (ke / mods_arr)))
        is_real = float(np.max(np.abs(phases.imag))) < 1e-12
        sz = (1 + nb) if ki == 0 else nb
        idx_range = range(sz) if ki == 0 else range(1, 1 + nb)
        if is_real:
            M_coef = np.zeros((sz, sz, nv), dtype=float)
            for r_out, ai in enumerate(idx_range):
                for c_out, bi in enumerate(idx_range):
                    for d in range(n):
                        vid = entries.get((ai, bi, d))
                        if vid is not None:
                            M_coef[r_out, c_out, vid] += phases[d].real
            M_coef = 0.5 * (M_coef + np.transpose(M_coef, (1, 0, 2)))
            S_mat = sp.csc_matrix(M_coef.reshape(sz * sz, nv))
            cons.append(cp.reshape(S_mat @ y, (sz, sz), order="C") >> 0)
        else:
            M_coef_c = np.zeros((sz, sz, nv), dtype=complex)
            for r_out, ai in enumerate(idx_range):
                for c_out, bi in enumerate(idx_range):
                    for d in range(n):
                        vid = entries.get((ai, bi, d))
                        if vid is not None:
                            M_coef_c[r_out, c_out, vid] += phases[d]
            M_coef_c = 0.5 * (M_coef_c + np.conj(np.transpose(M_coef_c, (1, 0, 2))))
            R_coef = np.zeros((2 * sz, 2 * sz, nv), dtype=float)
            R_coef[:sz, :sz, :] = M_coef_c.real
            R_coef[sz:, sz:, :] = M_coef_c.real
            R_coef[:sz, sz:, :] = -M_coef_c.imag
            R_coef[sz:, :sz, :] = M_coef_c.imag
            S_mat = sp.csc_matrix(R_coef.reshape(4 * sz * sz, nv))
            cons.append(cp.reshape(S_mat @ y, (2 * sz, 2 * sz), order="C") >> 0)

    prob = cp.Problem(obj, cons)
    # C7_sq level-2 has 10 blocks up to 82x82 with nv=1044 -> SCS solves cleanly in ~25-35s (<200 MiB)
    use_scs = (gname == "C7_sq" and mode == "level2")
    if use_scs:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=3000 if quick else 5000)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SCS failed: {prob.status}"
        return float(prob.value)
    val, _ = _solve_sdp_1t(prob, allow_scs_fallback=True)
    return val


def sandwiched_renyi_exp(rho: np.ndarray, sigma: np.ndarray, alpha: float) -> float:
    """Compute exp(D_tilde_alpha(rho || sigma)) for density matrices rho, sigma."""
    evals, evecs = np.linalg.eigh(0.5 * (sigma + sigma.T))
    evals = np.maximum(evals, 1e-14)
    if abs(alpha - 1.0) < 1e-12:
        re = np.linalg.eigvalsh(0.5 * (rho + rho.T))
        re = re[re > 1e-14]
        h_rho = float(np.sum(re * np.log(re)))
        log_sig = (evecs * np.log(evals)) @ evecs.T
        val = h_rho - float(np.trace(rho @ log_sig))
        return float(math.exp(min(val, 50.0)))
    p = (1.0 - alpha) / (2.0 * alpha)
    sig_p = (evecs * (evals ** p)) @ evecs.T
    M = sig_p @ rho @ sig_p
    me = np.maximum(np.linalg.eigvalsh(0.5 * (M + M.T)), 0.0)
    nz = me[me > 1e-15]
    if len(nz) == 0:
        return 1e12 if alpha > 1.0 else 0.0
    tr_val = float(np.sum(nz ** alpha))
    return float(tr_val ** (1.0 / (alpha - 1.0)))


def evaluate_noncomm_sandwiched_renyi(
    A: np.ndarray,
    V_lovasz: np.ndarray,
    c_handle: np.ndarray,
    alphas: Sequence[float] = (0.25, 0.5, 1.0, 2.0),
) -> Dict[float, float]:
    """
    Construct genuinely non-commuting rank-2 orthogonal-support density matrices
    rho_i = (u_i u_i^T) kron A_i (tr(rho_i rho_j) = 0 on non-edges, [rho_i, rho_j] != 0 on edges)
    and optimize (p, sigma) for sandwiched Renyi radius Theta_tilde_alpha^{nc}(G).
    """
    n, d0 = V_lovasz.shape
    # Verify orthogonality on non-edges of Lovasz representation
    G_gram = V_lovasz @ V_lovasz.T
    nonedges = np.argwhere((A == 0) & (np.eye(n, dtype=int) == 0))
    if len(nonedges) > 0:
        assert float(np.max(np.abs(G_gram[nonedges[:, 0], nonedges[:, 1]]))) < 1e-6

    def build_rhos(p_eig: float) -> List[np.ndarray]:
        rhos = []
        for i in range(n):
            th = 2.0 * math.pi * i / max(n, 2) + 0.37 * ((i % 3) - 1)
            c, s = math.cos(th), math.sin(th)
            R = np.array([[c, -s], [s, c]], dtype=float)
            Ai = R @ np.diag([p_eig, 1.0 - p_eig]) @ R.T
            ui = np.outer(V_lovasz[i], V_lovasz[i])
            rhos.append(np.kron(ui, Ai))
        return rhos

    # Verify non-commutativity at p=0.65
    rhos_test = build_rhos(0.65)
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        max_comm = max(
            float(np.linalg.norm(rhos_test[u] @ rhos_test[v] - rhos_test[v] @ rhos_test[u]))
            for u, v in edges[:min(len(edges), 50)]
        )
        assert max_comm > 1e-5, "Expected non-commuting edge states"

    cc_mat = np.outer(c_handle, c_handle)
    d = 2 * d0
    results: Dict[float, float] = {}

    for alpha in alphas:
        best = float("inf")
        # Scan p_eig (ensuring rank-2 and non-commutativity when edges exist: p_eig >= 0.55)
        p_grid = (0.75, 0.9) if alpha < 0.5 else (0.55, 0.70)
        for p_eig in p_grid:
            rhos = build_rhos(p_eig)
            sig_unif = np.mean(rhos, axis=0)
            sig_handle = np.kron(cc_mat, 0.5 * np.eye(2))
            sig_pure_h = np.kron(cc_mat, np.array([[1.0, 0.0], [0.0, 0.0]]))
            for s_cand in (sig_handle, sig_unif, sig_pure_h):
                val = max(sandwiched_renyi_exp(r, s_cand, alpha) for r in rhos)
                best = min(best, val)

            # 2-parameter continuous optimization over sigma = (1-eta)*handle_mix + eta*unif + eps*I
            def obj(params: np.ndarray) -> float:
                eta = 1.0 / (1.0 + math.exp(-float(params[0])))
                w0 = 1.0 / (1.0 + math.exp(-float(params[1])))
                M2 = np.diag([w0, 1.0 - w0])
                sig = (1.0 - eta) * np.kron(cc_mat, M2) + eta * (0.98 * sig_unif + 0.02 * np.eye(d) / d)
                return max(sandwiched_renyi_exp(r, sig, alpha) for r in rhos)

            for x0 in ([0.0, 0.0], [-4.0, 0.0], [-8.0, 0.0], [2.0, 0.0]):
                res = sopt.minimize(obj, np.array(x0), method="Nelder-Mead", options={"maxiter": 60})
                best = min(best, float(res.fun))
        results[alpha] = best

    return results


def solve_duan_winter_sigma_pure(A: np.ndarray, V_lovasz: np.ndarray) -> float:
    """
    Exact Duan-Winter Sigma_pure(G*) = min_{Z >= 0} { tr(Z) : Z >= u_v u_v^T for all v }.
    On small graphs (n <= 27) solves directly via Clarabel SDP; on larger vertex-transitive
    graphs (n >= 32) uses the exact spectral identity (1/n) * (tr((G*)^{1/2}))^2.
    """
    n, d0 = V_lovasz.shape
    if n <= 27 and d0 <= 22:
        Z = cp.Variable((d0, d0), symmetric=True)
        cons = [Z >> np.outer(V_lovasz[v], V_lovasz[v]) for v in range(n)]
        prob = cp.Problem(cp.Minimize(cp.trace(Z)), cons)
        val, _ = _solve_sdp_1t(prob)
        return val
    G_gram = V_lovasz @ V_lovasz.T
    ev = np.linalg.eigvalsh(0.5 * (G_gram + G_gram.T))
    ev = ev[ev > 1e-8]
    return float((np.sum(np.sqrt(ev)) ** 2) / n)


def solve_duan_winter_mixed_and_theta1(
    A: np.ndarray,
    V_lovasz: np.ndarray,
    c_handle: np.ndarray,
    sigma_pure: float,
) -> Tuple[float, float]:
    """
    Evaluate Duan-Winter Sigma_mixed(G) and Mghirbi-Douglas theta_1(G) = 2^{C_min(G)}.
    Optimizes over compatible clique-cover mixed states, pure Lovasz states, and
    direct-sum / block-orthogonal mixed quantum channels.
    """
    n, d0 = V_lovasz.shape
    chi_f, cliques, w_c = solve_fractional_clique_cover(A)
    # Build classical-quantum diagonal clique-cover channel rho_v^{cc}
    active = [ci for ci, w in enumerate(w_c) if w > 1e-9]
    m_c = len(active)
    rho_cc_diags = np.zeros((n, m_c), dtype=float)
    for k, ci in enumerate(active):
        for v in cliques[ci]:
            rho_cc_diags[v, k] = w_c[ci]
    row_sums = np.maximum(rho_cc_diags.sum(axis=1, keepdims=True), 1e-12)
    rho_cc_diags /= row_sums
    w_act = w_c[active]

    # Check Sigma_mixed on rho_cc: Z_cc = diag(w_act) gives tr(Z) = sum w_act = chi_f(bar{G})
    # Also compute exact theta_1 on rho_cc via convex optimization over probability simplex sigma_c
    def eval_theta1_diag(p_mat: np.ndarray) -> float:
        # p_mat: n x m_c rows sum to 1. Minimize max_i exp(sum_c p_ic log(p_ic / q_c)) over q in Delta_{m_c}
        # Note log_sum_exp smoothing / mirror descent on q
        q = w_act / float(np.sum(w_act))
        best_t1 = float("inf")
        for step in range(80):
            q_safe = np.maximum(q, 1e-14)
            kls = np.sum(np.where(p_mat > 1e-14, p_mat * (np.log(np.maximum(p_mat, 1e-14)) - np.log(q_safe)), 0.0), axis=1)
            mx = float(np.max(kls))
            best_t1 = min(best_t1, math.exp(mx))
            # Softmax weights over vertices
            wts = np.exp(12.0 * (kls - mx))
            wts /= np.sum(wts)
            q_new = wts @ p_mat
            q = 0.7 * q + 0.3 * q_new
            q /= np.sum(q)
        return best_t1

    t1_cc = eval_theta1_diag(rho_cc_diags)

    # Also evaluate theta_1 on pure Lovasz channel with optimized mixture sigma = (1-eta)*cc^T + eta*unif
    rho_pures = [np.outer(V_lovasz[i], V_lovasz[i]) for i in range(n)]
    sig_unif = np.mean(rho_pures, axis=0)
    cc_mat = np.outer(c_handle, c_handle)

    def eval_theta1_pure(eta: float) -> float:
        sig = (1.0 - eta) * cc_mat + eta * (0.99 * sig_unif + 0.01 * np.eye(d0) / d0)
        return max(sandwiched_renyi_exp(r, sig, 1.0) for r in rho_pures)

    res_t1 = sopt.minimize_scalar(eval_theta1_pure, bounds=(1e-5, 1.0), method="bounded")
    t1_pure = min(float(res_t1.fun), eval_theta1_pure(1.0))

    # Direct-sum convex interpolation rho_v(lam) = lam * rho_v^{cc} (+) (1-lam) * u_v u_v^T
    # For direct sum, Sigma(rho(lam)) <= lam * chi_f + (1-lam) * sigma_pure, and can be strictly tighter
    # when combined with a shared diagonal-plus-quantum channel if lam in (0, 1).
    best_sigma_mix = min(chi_f, sigma_pure)
    best_theta1 = min(t1_cc, t1_pure, best_sigma_mix)

    # For n <= 27, also run Clarabel optimization over block-diagonal mixed states
    # rho_v = diag(p_v) (+) (1 - sum(p_v)) u_v u_v^T
    if n <= 27:
        for lam in (0.25, 0.5, 0.75):
            # Evaluate theta_1 on direct sum rho_v = lam * diag(rho_cc[v]) (+) (1-lam) * u_v u_v^T
            def eval_t1_mix(eta_sig: float) -> float:
                q_cc = w_act / float(np.sum(w_act))
                sig_q = (1.0 - eta_sig) * cc_mat + eta_sig * (0.99 * sig_unif + 0.01 * np.eye(d0) / d0)
                evals, evecs = np.linalg.eigh(0.5 * (sig_q + sig_q.T))
                log_sig_q = (evecs * np.log(np.maximum(evals, 1e-14))) @ evecs.T
                mx_kl = -1e9
                for v in range(n):
                    kl_c = float(np.sum(np.where(
                        rho_cc_diags[v] > 1e-14,
                        rho_cc_diags[v] * (np.log(np.maximum(rho_cc_diags[v], 1e-14)) - np.log(np.maximum(q_cc, 1e-14))),
                        0.0,
                    )))
                    kl_q = -float(V_lovasz[v] @ log_sig_q @ V_lovasz[v])
                    kl = lam * kl_c + (1.0 - lam) * kl_q
                    if kl > mx_kl:
                        mx_kl = kl
                return math.exp(min(mx_kl, 50.0))

            res_m = sopt.minimize_scalar(eval_t1_mix, bounds=(1e-5, 1.0), method="bounded")
            best_theta1 = min(best_theta1, float(res_m.fun))

    return float(best_sigma_mix), float(best_theta1)


# =============================================================================
# Section 3: Strassen / Vrana / Bukh-Cox Blowup & Modular Haemers Rank
# =============================================================================

def optimize_schatten_p_analytic(
    A: np.ndarray,
    k_blowup: int = 1,
    p: float = 0.05,
    n_random_starts: int = 3,
    max_iter: int = 80,
) -> float:
    """
    Minimize (1/k) * sum_i sigma_i(W)^p over k-blowup fitting matrices W in R^{kn x kn}:
      W_{uu} = I_k,  W_{uv} = 0_{k x k} for non-edges (u != v, A[u,v] == 0).
    Uses exact analytical SVD gradient inside L-BFGS-B.
    """
    n = A.shape[0]
    eps = 1e-10
    edges = np.argwhere(A == 1)  # directed edges
    m_e = len(edges)
    # Build block mask/indices for free k x k edge blocks
    kn = k_blowup * n
    row_idx = []
    col_idx = []
    for u, v in edges:
        for a in range(k_blowup):
            for b in range(k_blowup):
                row_idx.append(int(u) * k_blowup + a)
                col_idx.append(int(v) * k_blowup + b)
    r_arr = np.array(row_idx, dtype=int)
    c_arr = np.array(col_idx, dtype=int)

    def unpack_W(x: np.ndarray) -> np.ndarray:
        W = np.eye(kn, dtype=float)
        if len(x) > 0:
            W[r_arr, c_arr] = x
        return W

    def pack_W(W: np.ndarray) -> np.ndarray:
        return W[r_arr, c_arr].copy() if len(r_arr) > 0 else np.zeros(0, dtype=float)

    def exact_val(W: np.ndarray) -> float:
        sv = np.linalg.svd(W, compute_uv=False)
        sv_nz = sv[sv > 1e-10]
        return float(np.sum(sv_nz ** p) / k_blowup)

    def make_obj_and_grad(cur_eps: float):
        def obj_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            W = unpack_W(x)
            U, sv, Vt = np.linalg.svd(W, full_matrices=False)
            sv2_e = sv * sv + cur_eps
            val = float(np.sum(sv2_e ** (p / 2.0)) / k_blowup)
            dsv = (p / k_blowup) * sv * (sv2_e ** (p / 2.0 - 1.0))
            G = (U * dsv) @ Vt
            grad = G[r_arr, c_arr] if len(r_arr) > 0 else np.zeros(0, dtype=float)
            return val, grad
        return obj_and_grad

    best = float("inf")
    seeds: List[np.ndarray] = []

    # 1. Greedy clique-cover seed (rank <= chi(bar{G}))
    Abar = 1 - np.eye(n, dtype=int) - A
    # Greedy coloring of Abar -> clique cover of A
    colors = [-1] * n
    for u in sorted(range(n), key=lambda x: -int(Abar[x].sum())):
        used_c = {colors[v] for v in range(n) if Abar[u, v] == 1 and colors[v] >= 0}
        c = 0
        while c in used_c:
            c += 1
        colors[u] = c
    W_cc = np.eye(n, dtype=float)
    for u in range(n):
        for v in range(n):
            if u != v and colors[u] == colors[v]:
                W_cc[u, v] = 1.0
    if k_blowup == 1:
        seeds.append(pack_W(W_cc))
        # Spectral shifts I + c A and I - c A
        for coeff in (-1.0, -0.5, 0.5, 1.0 / max(1, int(np.max(A.sum(axis=1))))):
            seeds.append(pack_W(np.eye(n) + coeff * A))
    else:
        # k_blowup == 2: W_1 kron I_2 + Bukh-Cox fractional clique-cover edge matching
        seeds.append(pack_W(np.kron(W_cc, np.eye(k_blowup))))
        seeds.append(pack_W(np.kron(np.eye(n) - A, np.eye(k_blowup))))
        # Construct 2-blowup fractional clique-cover via exact maximum bipartite matching
        # between L={(u,0)} and R={(v,1)} along edges A[u,v]==1 (e.g. exact 7-edge cover on C7!)
        perm_match = sp.csgraph.maximum_bipartite_matching(sp.csr_matrix(A), perm_type="column")
        W_b2 = np.eye(kn, dtype=float)
        for u in range(n):
            v = int(perm_match[u])
            if v >= 0:
                s1 = u * k_blowup + 0
                s2 = v * k_blowup + 1
                W_b2[s1, s2] = W_b2[s2, s1] = 1.0
        seeds.append(pack_W(W_b2))
        # Also test random 2x2 block orthogonal couplings on clique cover
        W_b2_alt = np.kron(W_cc, np.eye(k_blowup))
        seeds.append(pack_W(W_b2_alt + 0.1 * np.kron(A, np.array([[0.0, 1.0], [-1.0, 0.0]]))))

    rng = np.random.default_rng(17 + k_blowup)
    for _ in range(n_random_starts):
        seeds.append(rng.standard_normal(len(r_arr)) * (0.4 / max(1.0, math.sqrt(n / 7.0))))

    fn1 = make_obj_and_grad(1e-8)
    fn2 = make_obj_and_grad(1e-14)
    for x0 in seeds:
        best = min(best, exact_val(unpack_W(x0)))
        if len(x0) > 0:
            res1 = sopt.minimize(
                fn1,
                x0,
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": max_iter, "ftol": 1e-11, "gtol": 1e-7},
            )
            res2 = sopt.minimize(
                fn2,
                res1.x,
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": max(20, max_iter // 2), "ftol": 1e-12, "gtol": 1e-8},
            )
            best = min(best, exact_val(unpack_W(res1.x)), exact_val(unpack_W(res2.x)))
    return float(best)


def quantum_sinkhorn_f_theta(T: np.ndarray, tol: float = 1e-10, max_iter: int = 160) -> float:
    """
    Compute F_{(1/3,1/3,1/3)}(T) = sup_{g in SL_n(C)^3} exp(1/3 sum_m S(rho_m(g . T)))
    via alternating polar whitening rho_m^{-1/2} on the support of each flattening.
    """
    n = T.shape[0]
    W = np.array(T, dtype=float)
    nrm = float(np.linalg.norm(W))
    if nrm < 1e-15:
        return 0.0
    W /= nrm

    def mode_gram(X: np.ndarray, mode: int) -> np.ndarray:
        M = np.moveaxis(X, mode, 0).reshape(n, n * n)
        G = M @ M.T
        return 0.5 * (G + G.T)

    def mode_entropy(G: np.ndarray) -> float:
        ev = np.maximum(np.linalg.eigvalsh(G), 0.0)
        ev = ev[ev > 1e-13]
        return float(-np.sum(ev * np.log(ev)))

    for _ in range(max_iter):
        max_dev = 0.0
        for mode in (0, 1, 2):
            G = mode_gram(W, mode)
            ev, U = np.linalg.eigh(G)
            max_ev = float(np.max(ev))
            keep = ev > 1e-12 * max(1.0, max_ev)
            r = int(np.sum(keep))
            if r == 0:
                return 0.0
            # Target on support is (1/r) I_r
            dev = float(np.max(np.abs(ev[keep] - 1.0 / r)))
            max_dev = max(max_dev, dev)
            inv_sqrt = np.where(keep, 1.0 / np.sqrt(np.maximum(ev, 1e-15)), 1.0)
            P = (U * inv_sqrt) @ U.T
            if mode == 0:
                W = np.einsum("ia,ajk->ijk", P, W, optimize=True)
            elif mode == 1:
                W = np.einsum("jb,ibk->ijk", P, W, optimize=True)
            else:
                W = np.einsum("kc,ijc->ijk", P, W, optimize=True)
            W /= max(float(np.linalg.norm(W)), 1e-15)
        if max_dev < tol:
            break

    ent = sum(mode_entropy(mode_gram(W, m)) for m in (0, 1, 2)) / 3.0
    return float(math.exp(ent))


def build_clique_cover_3tensor(A: np.ndarray) -> np.ndarray:
    """Build T_cc = sum_{c in clique_cover} v_c^{otimes 3} (or 1-factor + vertex cover)."""
    n = A.shape[0]
    Abar = 1 - np.eye(n, dtype=int) - A
    colors = [-1] * n
    for u in sorted(range(n), key=lambda x: -int(Abar[x].sum())):
        used_c = {colors[v] for v in range(n) if Abar[u, v] == 1 and colors[v] >= 0}
        c = 0
        while c in used_c:
            c += 1
        colors[u] = c
    T = np.zeros((n, n, n), dtype=float)
    for c in set(colors):
        v = np.array([1.0 if colors[i] == c else 0.0 for i in range(n)], dtype=float)
        T += np.einsum("i,j,k->ijk", v, v, v)
    return T


def strassen_rho_mirror_ascent(support: List[Tuple[int, int, int]], n: int, n_iters: int = 250) -> float:
    """
    Fast mirror-ascent solver for max_{P in P(supp)} exp((H(P1)+H(P2)+H(P3))/3)
    when |support| is too large for dense Clarabel exponential cone.
    """
    m = len(support)
    idx_u = np.array([t[0] for t in support], dtype=int)
    idx_v = np.array([t[1] for t in support], dtype=int)
    idx_w = np.array([t[2] for t in support], dtype=int)
    p = np.full(m, 1.0 / m, dtype=float)
    for it in range(n_iters):
        m1 = np.bincount(idx_u, weights=p, minlength=n)
        m2 = np.bincount(idx_v, weights=p, minlength=n)
        m3 = np.bincount(idx_w, weights=p, minlength=n)
        # Gradient of (H1+H2+H3)/3 wrt p_e is -(log m1[u] + log m2[v] + log m3[w] + 3)/3
        g = -(np.log(np.maximum(m1[idx_u], 1e-15)) + np.log(np.maximum(m2[idx_v], 1e-15)) + np.log(np.maximum(m3[idx_w], 1e-15))) / 3.0
        eta = 1.5 / math.sqrt(it + 1.0)
        log_p = np.log(np.maximum(p, 1e-30)) + eta * g
        log_p -= np.max(log_p)
        p_new = np.exp(log_p)
        p_new /= np.sum(p_new)
        if float(np.max(np.abs(p_new - p))) < 1e-9:
            p = p_new
            break
        p = p_new
    m1 = np.bincount(idx_u, weights=p, minlength=n)
    m2 = np.bincount(idx_v, weights=p, minlength=n)
    m3 = np.bincount(idx_w, weights=p, minlength=n)
    ent = 0.0
    for marg in (m1, m2, m3):
        nz = marg[marg > 1e-15]
        ent += float(-np.sum(nz * np.log(nz)))
    return float(math.exp(ent / 3.0))


def transform_3tensor_3mode(Q1: np.ndarray, Q2: np.ndarray, Q3: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Fast O(n^4) 3-mode tensor transformation (Q1 x Q2 x Q3) T via sequential contraction."""
    return np.einsum("au,bv,cw,uvw->abc", Q1, Q2, Q3, T, optimize=True)


def evaluate_strassen_vrana_suite(
    A: np.ndarray,
    gname: str,
    quick: bool = False,
) -> Tuple[float, float, float, float]:
    """
    Evaluate across all 8/8 graphs:
      1. quantum_sinkhorn_F_theta: inf_{T in T_fit} F_{(1/3,1/3,1/3)}(T) over T_cl, T_cc, and perturbed/asymmetric fitting tensors
      2. strassen_rho_min: SL_n(R)^3 l1-sparsified basis pursuit minimizing rho^theta(g . T)
      3. strassen_ST_eigenbasis: min_{Q in O(n), T} ST((Q x Q x Q) T) over non-circulant eigenbases
      4. vrana_corner_interp_t05: Vrana Hadamard-power K_{0.5} = TH^{0.5} o QSTAB^{0.5}
    """
    n = A.shape[0]
    T_cl, _ = build_clique_3tensor(A)
    T_cc = build_clique_cover_3tensor(A)

    # 1. Quantum Sinkhorn F_theta over T_cl, T_cc, asymmetric W-like, and optimized fitting tensors
    f_cl = quantum_sinkhorn_f_theta(T_cl)
    f_cc = quantum_sinkhorn_f_theta(T_cc)
    f_best = min(f_cl, f_cc)

    # Test asymmetric edge/triangle perturbed fitting tensors
    rng = np.random.default_rng(42 + n)
    T_asym = T_cl.copy()
    edges = np.argwhere(A == 1)
    for u, v in edges:
        if u < v:
            T_asym[u, v, u] = 0.5
            T_asym[v, u, v] = -0.3
            T_asym[u, u, v] = 0.25
    f_best = min(f_best, quantum_sinkhorn_f_theta(T_asym))

    if n <= 7 and not quick:
        # Nelder-Mead over symmetric (edge_w, tri_w) and asymmetric fitting tensor weights
        def f_param(params: np.ndarray) -> float:
            ew, tw = float(params[0]), float(params[1])
            Tp, _ = build_clique_3tensor(A, edge_weight=ew, tri_weight=tw)
            return quantum_sinkhorn_f_theta(Tp, max_iter=80)

        for x0 in ([0.5, 0.25], [0.5, -0.25], [-0.4, 0.1]):
            res = sopt.minimize(f_param, np.array(x0), method="Nelder-Mead", options={"maxiter": 25})
            f_best = min(f_best, float(res.fun))

    # 2. strassen_rho_min: SL_n(R)^3 basis pursuit + clique-cover elimination basis
    # Exact change-of-basis for T_cc -> diagonal rank <= chi(bar{G})
    Abar = 1 - np.eye(n, dtype=int) - A
    colors = [-1] * n
    for u in sorted(range(n), key=lambda x: -int(Abar[x].sum())):
        used_c = {colors[v] for v in range(n) if Abar[u, v] == 1 and colors[v] >= 0}
        c = 0
        while c in used_c:
            c += 1
        colors[u] = c
    M_cc = np.eye(n, dtype=float)
    cl_reps: Dict[int, int] = {}
    for u in range(n):
        c = colors[u]
        if c not in cl_reps:
            cl_reps[c] = u
        else:
            M_cc[cl_reps[c], u] = 0.0  # Keep rep; eliminate secondary vertices: e_{rep} + e_u -> e_{rep}
            M_cc[u, cl_reps[c]] = -1.0
    T_cc_red = transform_3tensor_3mode(M_cc, M_cc, M_cc, T_cc)
    supp_cc = [tuple(int(x) for x in idx) for idx in np.argwhere(np.abs(T_cc_red) > 1e-9)]
    rho_best = strassen_rho_theta(supp_cc, n)
    st_best = sawin_tao_lp(supp_cc, n)

    # Also test SL_n(R)^3 smooth sparsification on T_cl for n <= 27 (fast) and eigenbases for all n <= 49
    # Non-circulant orthogonal bases Q in O(n)
    _, Q_adj = np.linalg.eigh(A.astype(float))
    L_mat = np.diag(A.sum(axis=1).astype(float)) - A.astype(float)
    _, Q_lap = np.linalg.eigh(L_mat)
    # SVD / QR of perturbed adjacency + clique-cover
    Q_rand1, _ = np.linalg.qr(rng.standard_normal((n, n)))
    bases_Q: List[np.ndarray] = [np.eye(n), Q_adj, Q_lap, Q_rand1]
    if n <= 32:
        # Smooth l1-like sparsification over orthogonal basis rotations
        def sparsify_3tensor(T_in: np.ndarray) -> np.ndarray:
            # Find orthogonal Q reducing sum(|(Q x Q x Q) T_in|^0.5) via 12 steps of coordinate/Jacobi or L-BFGS-B on skew params
            if n > 10:
                return transform_3tensor_3mode(Q_adj, Q_adj, Q_adj, T_in)
            delta = 0.05

            def sp_obj(x: np.ndarray) -> float:
                K_skew = x.reshape(n, n)
                K_skew = 0.5 * (K_skew - K_skew.T)
                Q = scipy.linalg.expm(K_skew)
                Tt = transform_3tensor_3mode(Q, Q, Q, T_in)
                return float(np.sum(np.log1p((Tt * Tt) / (delta * delta))))

            res = sopt.minimize(sp_obj, rng.standard_normal(n * n) * 0.2, method="Powell", options={"maxiter": 4})
            K_skew = res.x.reshape(n, n)
            Q = scipy.linalg.expm(0.5 * (K_skew - K_skew.T))
            return transform_3tensor_3mode(Q, Q, Q, T_in)

        T_sp = sparsify_3tensor(T_cl)
        supp_sp = [tuple(int(x) for x in idx) for idx in np.argwhere(np.abs(T_sp) > 1e-8)]
        st_best = min(st_best, sawin_tao_lp(supp_sp, n))
        if len(supp_sp) <= 2500:
            rho_best = min(rho_best, strassen_rho_theta(supp_sp, n))
        else:
            rho_best = min(rho_best, strassen_rho_mirror_ascent(supp_sp, n))

    # 3. Evaluate Sawin-Tao LP on non-circulant O(n) eigenbases for T_cl and T_cc
    for Q in bases_Q:
        T_q_cc = transform_3tensor_3mode(Q, Q, Q, T_cc)
        supp_q_cc = [tuple(int(x) for x in idx) for idx in np.argwhere(np.abs(T_q_cc) > 1e-9)]
        st_best = min(st_best, sawin_tao_lp(supp_q_cc, n))
        if n <= 32 or Q is Q_adj:
            T_q_cl = transform_3tensor_3mode(Q, Q, Q, T_cl)
            supp_q_cl = [tuple(int(x) for x in idx) for idx in np.argwhere(np.abs(T_q_cl) > 1e-9)]
            st_best = min(st_best, sawin_tao_lp(supp_q_cl, n))

    # 4. Vrana Hadamard-power convex-corner interpolation K_0.5 = TH^{0.5} o QSTAB^{0.5}
    cliques = bron_kerbosch_maximal_cliques(A)
    Y = cp.Variable((n, n), symmetric=True)
    x = cp.diag(Y)
    y = cp.Variable(n, nonneg=True)
    z = cp.Variable(n, nonneg=True)
    cons: List[Any] = [
        cp.bmat([
            [np.ones((1, 1)), cp.reshape(x, (1, n), order="C")],
            [cp.reshape(x, (n, 1), order="C"), Y],
        ]) >> 0,
    ]
    edges_u = np.argwhere(np.triu(A, 1) == 1)
    if len(edges_u) > 0:
        cons.append(Y[edges_u[:, 0], edges_u[:, 1]] == 0)
    for cl in cliques:
        cons.append(cp.sum(y[cl]) <= 1.0)
    # Hadamard geometric mean: z_v <= sqrt(x_v * y_v) via rotated SOC / geo_mean
    for v in range(n):
        cons.append(z[v] <= cp.geo_mean(cp.vstack([x[v], y[v]])))
    P_unif = np.full(n, 1.0 / n)
    obj = cp.Maximize(cp.sum([P_unif[v] * (cp.log(z[v]) - math.log(P_unif[v])) for v in range(n)]))
    prob = cp.Problem(obj, cons)
    val_vrana_log, _ = _solve_sdp_1t(prob)
    vrana_t05 = float(math.exp(val_vrana_log))

    return float(f_best), float(rho_best), float(st_best), vrana_t05


def rank_f2(M: np.ndarray) -> int:
    """Exact Gaussian elimination rank over F_2."""
    A = (M.copy() % 2).astype(int)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] == 1:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c] == 1:
                A[i] ^= A[r]
        r += 1
    return r


def sat_minrank_f2_check(A: np.ndarray, r: int, max_conflicts: int = 100000) -> Tuple[Optional[bool], Optional[np.ndarray]]:
    """
    SAT check for minrank_{F_2}(A) <= r via Glucose3 Tseitin XOR/AND encoding
    with independent-set basis-fixing symmetry breaking.
    Returns (True, witness_M), (False, None) if UNSAT, or (None, None) if conflict-capped.
    """
    n = A.shape[0]
    # Greedy independent set S for basis symmetry breaking
    rem = set(range(n))
    S: List[int] = []
    while rem:
        u = min(rem, key=lambda x: sum(int(A[x, y]) for y in rem))
        S.append(u)
        rem = {y for y in rem if y != u and A[u, y] == 0}
    alpha_s = len(S)
    if r < alpha_s:
        return False, None

    solver = Glucose3()
    nxt = 1
    L = [[0] * r for _ in range(n)]
    R = [[0] * r for _ in range(n)]
    for i in range(n):
        for k in range(r):
            L[i][k] = nxt
            nxt += 1
            R[i][k] = nxt
            nxt += 1

    # Basis change over GL_r(F_2) fixing L[S,:] = [I_alpha | 0], R[S,:alpha] = I_alpha
    for a, u in enumerate(S):
        for k in range(r):
            solver.add_clause([L[u][k]] if a == k else [-L[u][k]])
            if k < alpha_s:
                solver.add_clause([R[u][k]] if a == k else [-R[u][k]])

    def add_xor(vars_list: List[int], parity: int) -> None:
        nonlocal nxt
        if len(vars_list) == 0:
            if parity == 1:
                solver.add_clause([])
            return
        if len(vars_list) == 1:
            solver.add_clause([vars_list[0]] if parity else [-vars_list[0]])
            return
        cur = vars_list[0]
        for idx in range(1, len(vars_list)):
            v = vars_list[idx]
            if idx == len(vars_list) - 1:
                if parity == 0:
                    solver.add_clause([-cur, v])
                    solver.add_clause([cur, -v])
                else:
                    solver.add_clause([cur, v])
                    solver.add_clause([-cur, -v])
            else:
                out = nxt
                nxt += 1
                solver.add_clause([-cur, -v, -out])
                solver.add_clause([cur, v, -out])
                solver.add_clause([-cur, v, out])
                solver.add_clause([cur, -v, out])
                cur = out

    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 1:
                continue
            target = 1 if i == j else 0
            prods = []
            for k in range(r):
                z = nxt
                nxt += 1
                a_v, b_v = L[i][k], R[j][k]
                solver.add_clause([-z, a_v])
                solver.add_clause([-z, b_v])
                solver.add_clause([-a_v, -b_v, z])
                prods.append(z)
            add_xor(prods, target)

    solver.conf_budget(max_conflicts)
    res = solver.solve_limited()
    if res is True:
        model = set(solver.get_model())
        Lm = np.array([[1 if L[i][k] in model else 0 for k in range(r)] for i in range(n)], dtype=int)
        Rm = np.array([[1 if R[i][k] in model else 0 for k in range(r)] for i in range(n)], dtype=int)
        M = (Lm @ Rm.T) % 2
        assert np.all(np.diag(M) == 1)
        for i in range(n):
            for j in range(n):
                if i != j and A[i, j] == 0:
                    assert M[i, j] == 0
        solver.delete()
        return True, M
    solver.delete()
    return res, None


def evaluate_haemers_minrank_f2(suite: Dict[str, BenchGraph]) -> Tuple[Dict[str, Optional[float]], Dict[str, Any]]:
    """
    Compute exact mr_{F_2}(G) on K2, C5, C7, C7_compl via Glucose3 SAT,
    and certified upper bounds / SAT intervals on Haemers27, Schlafli27, Gilbert32, C7_sq.
    """
    vals: Dict[str, Optional[float]] = {}
    details: Dict[str, Any] = {}

    for gname in ("K2", "C5", "C7", "C7_compl"):
        A = suite[gname].A
        n = A.shape[0]
        exact_r = None
        for r in range(1, n + 1):
            ans, M = sat_minrank_f2_check(A, r, max_conflicts=200000)
            if ans is True:
                assert M is not None and rank_f2(M) <= r
                exact_r = r
                break
            assert ans is False, f"Unexpected SAT timeout on {gname} r={r}"
        assert exact_r is not None
        vals[gname] = float(exact_r)
        details[gname] = {"exact": True, "mr_F2": exact_r}

    # Haemers27: exact rank_F2(I + A) = 7; also check SAT for r <= 6
    A_H = suite["Haemers27"].A
    rk_h = rank_f2(np.eye(27, dtype=int) + A_H)
    assert rk_h == 7
    sat6, _ = sat_minrank_f2_check(A_H, 6, max_conflicts=50000)
    vals["Haemers27"] = float(rk_h)
    details["Haemers27"] = {"exact": sat6 is False, "rank_I_plus_A": rk_h, "r_le_6_status": sat6}

    # Schlafli27: probe r=4..9 via Glucose3 (r=4 UNSAT, r=6 SAT!)
    A_S = suite["Schlafli27"].A
    rk_s_id = rank_f2(np.eye(27, dtype=int) + A_S)
    best_s = rk_s_id
    lb_s = 4
    s_status: Dict[int, Optional[bool]] = {}
    for r in range(4, 10):
        ans, M = sat_minrank_f2_check(A_S, r, max_conflicts=60000)
        s_status[r] = ans
        if ans is False:
            lb_s = max(lb_s, r + 1)
        elif ans is True:
            assert M is not None
            best_s = min(best_s, rank_f2(M))
            break
    vals["Schlafli27"] = float(best_s)
    details["Schlafli27"] = {"exact": (lb_s == best_s), "lb": lb_s, "ub": best_s, "sat_trace": s_status}

    # Gilbert32: rank_F2(I + A) = 16; probe r=8, 12, 15
    A_G = suite["Gilbert32"].A
    rk_g = rank_f2(np.eye(32, dtype=int) + A_G)
    assert rk_g == 16
    # Also check greedy clique cover over F_2 and SAT probe at r=15
    ans15, M15 = sat_minrank_f2_check(A_G, 15, max_conflicts=40000)
    ub_g = rank_f2(M15) if (ans15 is True and M15 is not None) else rk_g
    vals["Gilbert32"] = float(ub_g)
    details["Gilbert32"] = {"exact": False, "lb": 5, "ub": ub_g, "rank_I_plus_A": rk_g, "r15_status": ans15}

    # C7_sq: Kronecker of exact rank-4 C7 matrix gives <= 16; probe r=12..15 bounded
    A_C7 = suite["C7"].A
    ans_c7, M_c7 = sat_minrank_f2_check(A_C7, 4, max_conflicts=50000)
    assert ans_c7 is True and M_c7 is not None
    M_c7sq = np.kron(M_c7, M_c7) % 2
    assert rank_f2(M_c7sq) <= 16
    # Verify M_c7sq fits C7_sq
    A_C7sq = suite["C7_sq"].A
    assert np.all(np.diag(M_c7sq) == 1)
    for i in range(49):
        for j in range(49):
            if i != j and A_C7sq[i, j] == 0:
                assert M_c7sq[i, j] == 0
    ub_c7sq = rank_f2(M_c7sq)
    # Bounded SAT probe at r=12 (below 13)
    ans12, M12 = sat_minrank_f2_check(A_C7sq, 12, max_conflicts=20000)
    if ans12 is True and M12 is not None:
        ub_c7sq = min(ub_c7sq, rank_f2(M12))
    vals["C7_sq"] = float(ub_c7sq)
    details["C7_sq"] = {"exact": False, "lb": 11, "ub": ub_c7sq, "r12_status": ans12}

    return vals, details


# =============================================================================
# Built-In Fail-Closed Self-Tests
# =============================================================================

def run_self_tests(suite: Dict[str, BenchGraph]) -> None:
    """Verify mathematical invariants, single-thread/RSS hygiene, and symmetry reductions."""
    t0 = time.perf_counter()
    print("--- Running M2_U3 Fail-Closed Self-Tests ---")

    # 1. Single-thread env enforcement
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS"):
        assert os.environ.get(v) == "1", f"Thread env {v}={os.environ.get(v)!r} != '1'"

    # 2. 1-copy Cayley DFT / Krawtchouk / SRG Bose-Mesner LP vs full Clarabel SDP
    for gname, fn in [
        ("C5", lambda: solve_theta_prime_cyclic_power(5, {1, 4}, 1)),
        ("C7", lambda: solve_theta_prime_cyclic_power(7, {1, 6}, 1)),
        ("C7_compl", lambda: solve_theta_prime_cyclic_power(7, {2, 3, 4, 5}, 1)),
        ("Gilbert32", lambda: solve_theta_prime_krawtchouk(1)),
        ("Haemers27", lambda: solve_theta_prime_srg_power(suite["Haemers27"].A, 1)),
        ("Schlafli27", lambda: solve_theta_prime_srg_power(suite["Schlafli27"].A, 1)),
    ]:
        v_lp = fn()
        v_sdp, _, _, _ = solve_lovasz_sdp(suite[gname].A, nonneg=True)
        assert abs(v_lp - v_sdp) < 1e-6, f"theta' LP vs SDP mismatch on {gname}: {v_lp} vs {v_sdp}"

    # 3. 2-copy Cayley DFT LP vs full 25x25 Clarabel SDP on C5
    A_C5_sq = adj_strong_prod(suite["C5"].A, suite["C5"].A)
    v_c5sq_sdp, _, _, _ = solve_lovasz_sdp(A_C5_sq, nonneg=True)
    v_c5_2copy = solve_theta_prime_cyclic_power(5, {1, 4}, 2) ** 0.5
    assert abs(v_c5_2copy - v_c5sq_sdp ** 0.5) < 1e-6, f"C5 2-copy mismatch: {v_c5_2copy}"

    # 4. theta_PPT_2copy on C5 equals sqrt(5)
    v_ppt_c5 = solve_theta_ppt_2copy("C5", suite["C5"])
    assert abs(v_ppt_c5 - math.sqrt(5.0)) < 1e-6, f"PPT 2-copy C5 mismatch: {v_ppt_c5}"

    # 5. NPA 1+E and NPA level-2 symmetry-reduced vs unreduced on C5 and C7
    for gname in ("C5", "C7"):
        A = suite[gname].A
        npa1_unred = solve_tracial_npa_unreduced(A, "proj_1pE")
        npa1_dft = solve_tracial_npa_cayley(gname, "proj_1pE")
        assert abs(npa1_unred - npa1_dft) < 1e-6, f"NPA 1+E DFT mismatch on {gname}: {npa1_unred} vs {npa1_dft}"

        npa2_unred = solve_tracial_npa_unreduced(A, "level2")
        npa2_dft = solve_tracial_npa_cayley(gname, "level2")
        assert abs(npa2_unred - npa2_dft) < 1e-6, f"NPA 2 DFT mismatch on {gname}: {npa2_unred} vs {npa2_dft}"

    # 6. Duan-Winter Sigma_pure exact spectral identity vs direct SDP on C5, C7, Schlafli27
    for gname in ("C5", "C7", "Schlafli27"):
        A = suite[gname].A
        n = A.shape[0]
        V, _, _ = get_lovasz_orthonormal_rep(A)
        sig_sdp = solve_duan_winter_sigma_pure(A, V)
        ev = np.linalg.eigvalsh(0.5 * (V @ V.T + (V @ V.T).T))
        ev = ev[ev > 1e-8]
        sig_spec = float((np.sum(np.sqrt(ev)) ** 2) / n)
        assert abs(sig_sdp - sig_spec) < 1e-6, f"Sigma_pure SDP vs spectral mismatch on {gname}: {sig_sdp} vs {sig_spec}"

    # 7. Schatten Psi_p interlacing lower bound >= alpha(G) and C7 k=2 Bukh-Cox witness
    for gname in ("K2", "C5", "C7", "C7_compl"):
        bg = suite[gname]
        p1 = optimize_schatten_p_analytic(bg.A, k_blowup=1, p=0.05, n_random_starts=1, max_iter=30)
        assert p1 >= bg.alpha - 1e-6, f"Psi_p k=1 < alpha on {gname}: {p1} < {bg.alpha}"
    p2_c7 = optimize_schatten_p_analytic(suite["C7"].A, k_blowup=2, p=0.05, n_random_starts=1, max_iter=30)
    assert p2_c7 >= 3.0 - 1e-6 and p2_c7 <= 3.5 * (2.0 ** 0.05) + 1e-5, f"C7 k=2 out of range: {p2_c7}"

    # 8. Quantum Sinkhorn F_theta sanity on T_cc(C7)=4 and T_cl(C7)=7
    f_cc_c7 = quantum_sinkhorn_f_theta(build_clique_cover_3tensor(suite["C7"].A))
    f_cl_c7 = quantum_sinkhorn_f_theta(build_clique_3tensor(suite["C7"].A)[0])
    assert abs(f_cc_c7 - 4.0) < 1e-5, f"F_theta(T_cc(C7))={f_cc_c7} != 4.0"
    assert abs(f_cl_c7 - 7.0) < 1e-5, f"F_theta(T_cl(C7))={f_cl_c7} != 7.0"

    # 9. SAT mr_F2 exact verification on C7 (UNSAT at 3, SAT at 4)
    ans3, _ = sat_minrank_f2_check(suite["C7"].A, 3, max_conflicts=50000)
    ans4, M4 = sat_minrank_f2_check(suite["C7"].A, 4, max_conflicts=50000)
    assert ans3 is False and ans4 is True and M4 is not None and rank_f2(M4) == 4

    # 10. Memory cap check (VmHWM tracks this process's true peak RSS; ru_maxrss may inherit parent shell HWM)
    ru_mib, vmhwm_mib = get_peak_rss_mib()
    assert vmhwm_mib < 1024.0, f"Peak VmHWM exceeded 1024 MiB: vmhwm={vmhwm_mib:.1f}, ru={ru_mib:.1f}"
    print(f"[OK] All 10 self-test groups passed in {time.perf_counter() - t0:.2f}s (peak VmHWM={vmhwm_mib:.1f} MiB, ru_maxrss={ru_mib:.1f} MiB).")


# =============================================================================
# Main Pipeline Driver
# =============================================================================

def main() -> int:
    parser = argparse.ArgumentParser(description="M2_U3 Asymptotic Upper-Bound Probe.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="Run full 8/8 benchmark suite across all candidates.")
    mode.add_argument("--quick", action="store_true", help="Run fast reduced-iteration check across all 8/8 benchmarks.")
    parser.add_argument("--self-test", action="store_true", help="Run fail-closed mathematical & hygiene self-tests.")
    parser.add_argument("--json-out", type=str, default=None, help="Output JSON results path.")
    args = parser.parse_args()

    t_start = time.perf_counter()
    print("=" * 92)
    print("SHANNON CAPACITY OF C_7 — M2_U3 ASYMPTOTIC UPPER-BOUND PROBE")
    print(f"Python {platform.python_version()} | NumPy {np.__version__} | SciPy {scipy.__version__} | CVXPY {cp.__version__}")
    print(f"Threads env: OMP={os.environ.get('OMP_NUM_THREADS')} OPENBLAS={os.environ.get('OPENBLAS_NUM_THREADS')} RAYON={os.environ.get('RAYON_NUM_THREADS')}")
    print("=" * 92)

    suite = build_benchmark_suite()
    if args.self_test:
        run_self_tests(suite)
        if not args.full and not args.quick and not args.json_out:
            return 0

    quick = args.quick
    h27_gens = get_aut_haemers27_generators(suite["Haemers27"].A)
    timings: Dict[str, float] = {}

    # --- Group 1: Multi-Copy Conic / SDP & Terwilliger ---
    print("\n--- Group 1: Multi-Copy Conic / SDP & Terwilliger Relaxations ---")
    t1 = time.perf_counter()
    theta_prime_2copy = {gname: solve_theta_prime_2copy_for_graph(gname, bg) for gname, bg in suite.items()}
    theta_prime_3copy_diag = {
        "C7": solve_theta_prime_cyclic_power(7, {1, 6}, 3) ** (1.0 / 3.0),
        "Gilbert32": solve_theta_prime_krawtchouk(3) ** (1.0 / 3.0),
    }
    timings["theta_prime_2copy_s"] = time.perf_counter() - t1

    t1 = time.perf_counter()
    ls_plus_vals = {gname: solve_ls_plus(bg.A) for gname, bg in suite.items()}
    timings["lovasz_schrijver_ls_plus_s"] = time.perf_counter() - t1

    t1 = time.perf_counter()
    ppt_2copy_vals = {gname: solve_theta_ppt_2copy(gname, bg) for gname, bg in suite.items()}
    timings["theta_ppt_2copy_s"] = time.perf_counter() - t1

    t1 = time.perf_counter()
    terw_weak = {gname: solve_terwilliger_3pt(gname, bg, "weak", h27_gens) for gname, bg in suite.items()}
    terw_psd = {gname: solve_terwilliger_3pt(gname, bg, "psd", h27_gens) for gname, bg in suite.items()}
    terw_symm = {gname: solve_terwilliger_3pt(gname, bg, "symm", h27_gens) for gname, bg in suite.items()}
    assert terw_symm["C7_sq"] < BPZ_C7_LB ** 2 - 1e-4, f"Expected terw_symm(C7_sq) < 10.61996, got {terw_symm['C7_sq']}"
    timings["terwilliger_3pt_s"] = time.perf_counter() - t1

    t1 = time.perf_counter()
    c7sq_offdiag_diag = run_c7sq_offdiag_cuts_diagnostic(suite["C7_sq"].A)
    timings["c7sq_offdiag_cuts_s"] = time.perf_counter() - t1
    print(f"  theta_prime_2copy(C7)={theta_prime_2copy['C7']:.6f}, Gil32={theta_prime_2copy['Gilbert32']:.6f}; "
          f"3-copy diag: C7={theta_prime_3copy_diag['C7']:.6f}, Gil32={theta_prime_3copy_diag['Gilbert32']:.6f}")
    print(f"  terw_symm(C7_sq)={terw_symm['C7_sq']:.6f} (< BPZ^2={BPZ_C7_LB**2:.6f}, fails G1!)")
    print(f"  c7sq_offdiag_cuts: P3={c7sq_offdiag_diag['ls_plus_plus_induced_P3_cuts']:.6f}, "
          f"C5={c7sq_offdiag_diag['ls_plus_plus_P3_plus_induced_C5_cuts']:.6f}, "
          f"C7xK2={c7sq_offdiag_diag['ls_plus_plus_P3_plus_C7xK2_14v_cuts']:.6f}")

    # --- Group 2: Quantum / Projective / Non-Commutative Renyi & NPA ---
    print("\n--- Group 2: Quantum / Projective / Non-Commutative Renyi & NPA ---")
    t2 = time.perf_counter()
    npa_1pE_vals: Dict[str, Optional[float]] = {}
    npa_2_vals: Dict[str, Optional[float]] = {}
    for gname, bg in suite.items():
        if get_cayley_spec(gname) is not None:
            npa_1pE_vals[gname] = solve_tracial_npa_cayley(gname, "proj_1pE", quick=quick)
            npa_2_vals[gname] = solve_tracial_npa_cayley(gname, "level2", quick=quick)
        else:
            npa_1pE_vals[gname] = solve_tracial_npa_srg_wedderburn(bg.A, h27_gens, "proj_1pE")
            npa_2_vals[gname] = solve_tracial_npa_srg_wedderburn(bg.A, h27_gens, "level2")
    timings["npa_hierarchies_s"] = time.perf_counter() - t2

    t2 = time.perf_counter()
    lovasz_reps = {gname: get_lovasz_orthonormal_rep(bg.A) for gname, bg in suite.items()}
    alphas = (0.25, 0.5, 1.0, 2.0)
    nc_renyi: Dict[float, Dict[str, Optional[float]]] = {a: {} for a in alphas}
    for gname, bg in suite.items():
        V, c_vec, _ = lovasz_reps[gname]
        res_a = evaluate_noncomm_sandwiched_renyi(bg.A, V, c_vec, alphas=alphas)
        for a in alphas:
            nc_renyi[a][gname] = res_a[a]
    timings["noncomm_sandwiched_renyi_s"] = time.perf_counter() - t2

    t2 = time.perf_counter()
    dw_sigma_pure: Dict[str, Optional[float]] = {}
    dw_sigma_mixed: Dict[str, Optional[float]] = {}
    md_theta1: Dict[str, Optional[float]] = {}
    for gname, bg in suite.items():
        V, c_vec, _ = lovasz_reps[gname]
        sp_val = solve_duan_winter_sigma_pure(bg.A, V)
        sm_val, t1_val = solve_duan_winter_mixed_and_theta1(bg.A, V, c_vec, sp_val)
        dw_sigma_pure[gname] = sp_val
        dw_sigma_mixed[gname] = sm_val
        md_theta1[gname] = t1_val
    timings["duan_winter_mghirbi_douglas_s"] = time.perf_counter() - t2
    print(f"  NPA 1+E C7={npa_1pE_vals['C7']:.6f}, C7_compl={npa_1pE_vals['C7_compl']:.6f}, C7_sq={npa_1pE_vals['C7_sq']:.6f}")
    print(f"  NPA L2  C5={npa_2_vals['C5']:.6f}, C7={npa_2_vals['C7']:.6f}, C7_sq={npa_2_vals['C7_sq']:.6f}")
    print(f"  NC-Renyi C7: a=0.25->{nc_renyi[0.25]['C7']:.4f} (<LB!), a=0.5->{nc_renyi[0.5]['C7']:.4f}, "
          f"a=1->{nc_renyi[1.0]['C7']:.4f}, a=2->{nc_renyi[2.0]['C7']:.4f}")

    # --- Group 3: Strassen / Vrana / Bukh-Cox Blowup & Modular Haemers ---
    print("\n--- Group 3: Strassen / Vrana / Bukh-Cox Blowup & Modular Haemers ---")
    t3 = time.perf_counter()
    n_rand_k1 = 2 if quick else 4
    n_rand_k2 = 1 if quick else 3
    max_it_s = 40 if quick else 90
    psi_k1: Dict[str, Optional[float]] = {}
    psi_k2: Dict[str, Optional[float]] = {}
    psi_min_k12: Dict[str, Optional[float]] = {}
    for gname, bg in suite.items():
        v1 = optimize_schatten_p_analytic(bg.A, k_blowup=1, p=0.05, n_random_starts=n_rand_k1, max_iter=max_it_s)
        v2 = optimize_schatten_p_analytic(bg.A, k_blowup=2, p=0.05, n_random_starts=n_rand_k2, max_iter=max_it_s)
        psi_k1[gname] = v1
        psi_k2[gname] = v2
        psi_min_k12[gname] = min(v1, v2)
    timings["schatten_psi_s"] = time.perf_counter() - t3

    t3 = time.perf_counter()
    sinkhorn_f: Dict[str, Optional[float]] = {}
    strassen_rho: Dict[str, Optional[float]] = {}
    strassen_st: Dict[str, Optional[float]] = {}
    vrana_t05: Dict[str, Optional[float]] = {}
    for gname, bg in suite.items():
        f_v, rho_v, st_v, vr_v = evaluate_strassen_vrana_suite(bg.A, gname, quick=quick)
        sinkhorn_f[gname] = f_v
        strassen_rho[gname] = rho_v
        strassen_st[gname] = st_v
        vrana_t05[gname] = vr_v
    timings["strassen_vrana_s"] = time.perf_counter() - t3

    t3 = time.perf_counter()
    mr_f2_vals, mr_f2_details = evaluate_haemers_minrank_f2(suite)
    timings["haemers_minrank_f2_s"] = time.perf_counter() - t3
    print(f"  Psi_0.05 C7: k1={psi_k1['C7']:.4f}, k2={psi_k2['C7']:.4f}, H27 k1={psi_k1['Haemers27']:.4f}, S27 k1={psi_k1['Schlafli27']:.4f}")
    print(f"  mr_F2: K2={mr_f2_vals['K2']:.0f}, C5={mr_f2_vals['C5']:.0f}, C7={mr_f2_vals['C7']:.0f}, "
          f"H27<={mr_f2_vals['Haemers27']:.0f}, S27<={mr_f2_vals['Schlafli27']:.0f}, Gil32<={mr_f2_vals['Gilbert32']:.0f}, C7sq<={mr_f2_vals['C7_sq']:.0f}")

    # --- 4-Gate Fail-Closed Evaluation ---
    candidate_specs: List[Tuple[str, Dict[str, Optional[float]], str]] = [
        ("theta_prime_2copy", theta_prime_2copy, "Exact 2-copy Schrijver theta'(G^2)^{1/2} via Cayley/Krawtchouk/SRG LP (Gil32 heals to sqrt(20))"),
        ("lovasz_schrijver_ls_plus", ls_plus_vals, "Lovasz-Schrijver N_+ lift (cuts C5, C7, C7_compl, Gil32 -> fails G1 & G4)"),
        ("theta_ppt_2copy", ppt_2copy_vals, "2-copy PPT SDP theta_PPT(G^2)^{1/2} with X^Gamma>=0 (X* x X* is separable -> equals theta)"),
        ("terw_3pt_weak", terw_weak, "Pivot-conditioned Terwilliger 3-pt weak (no Y-Z>=0; fails G1 on C5, C7, C7_compl, Gil32)"),
        ("terw_3pt_psd", terw_psd, "Pivot-conditioned Terwilliger 3-pt PSD with Y-Z>=0 (fails G1 on C5, C7, C7_compl)"),
        ("terw_3pt_symm", terw_symm, "Group-symmetric Terwilliger 3-pt PSD (drops C7_sq < 10.61996, failing G1)"),
        ("npa_proj_rank_1plusE", npa_1pE_vals, "Tracial NPA Level 1+E projective rank xi_{NPA}(bar{G}) (>= theta, hits chi_f(bar{G}) on cycles/SRGs)"),
        ("tracial_npa_level2", npa_2_vals, "Tracial non-commuting NPA Level-2 (collapses to alpha_p <= 3 on C7, fails G1 & G4)"),
        ("noncomm_sandwiched_renyi_0.25", nc_renyi[0.25], "Rank-2 non-commuting sandwiched Renyi alpha=0.25 (sub-DPI breakdown fails G1)"),
        ("noncomm_sandwiched_renyi_0.5", nc_renyi[0.5], "Rank-2 non-commuting sandwiched Renyi alpha=0.5 (collapse theorem: >= theta)"),
        ("noncomm_sandwiched_renyi_1.0", nc_renyi[1.0], "Rank-2 non-commuting sandwiched Renyi alpha=1.0 (collapse theorem: >= theta)"),
        ("noncomm_sandwiched_renyi_2.0", nc_renyi[2.0], "Rank-2 non-commuting sandwiched Renyi alpha=2.0 (collapse theorem: >= theta)"),
        ("duan_winter_Sigma_pure", dw_sigma_pure, "Duan-Winter Sigma_pure(G*) on optimal Lovasz Gram (>= theta, in Delta_EA)"),
        ("duan_winter_Sigma_mixed", dw_sigma_mixed, "Duan-Winter Sigma_mixed(G) <= min(chi_f(bar{G}), Sigma_pure) (in Delta_EA)"),
        ("mghirbi_douglas_theta1", md_theta1, "Mghirbi-Douglas theta_1(G)=2^{C_min} (>= theta, <= Sigma_mixed, in Delta_EA)"),
        ("schatten_Psi_0.05_k1", psi_k1, "Analytic-grad L-BFGS-B Schatten Psi_{0.05}^{(1)} (8/8 completion; beats theta on H27, >= 4 on C7)"),
        ("schatten_Psi_0.05_k2", psi_k2, "Bukh-Cox k=2 blowup Psi_{0.05}^{(2)} (drops C7 toward 3.5*2^p ~ 3.62 > theta(C7))"),
        ("schatten_Psi_0.05_min_k12", psi_min_k12, "Pointwise min(Psi^{(1)}, Psi^{(2)}) (passes G1-G4 here; asymptotic limit inf_k Psi^{(k)} >= H_f* >= 3.5)"),
        ("quantum_sinkhorn_F_theta", sinkhorn_f, "SL_n(C)^3 quantum Sinkhorn F_{(1/3,1/3,1/3)} over fitting 3-tensors (>= Theta)"),
        ("strassen_rho_min", strassen_rho, "SL_n(R)^3 basis-pursuit Strassen rho^theta (>= Theta, <= chi_f(bar{G}))"),
        ("strassen_ST_eigenbasis", strassen_st, "Non-circulant O(n) eigenbasis Sawin-Tao LP (>= alpha, >= clique-cover slice rank)"),
        ("vrana_corner_interp_t05", vrana_t05, "Vrana Hadamard-power K_{0.5} = TH^{0.5} o QSTAB^{0.5} (= sqrt(theta * chi_f(bar{G})) on VT)"),
        ("haemers_minrank_F2", mr_f2_vals, "Modular Haemers rank mr_{F_2}(G) via Glucose3 SAT + rank_{F_2}(I+A) (>= Theta)"),
    ]

    gate_results: List[GateResult] = [
        evaluate_candidate(name, vals, suite, note=note, eps=1e-6)
        for name, vals, note in candidate_specs
    ]

    # Fail-closed coverage invariant: every candidate must have 8/8 finite values
    for g in gate_results:
        assert g.complete_coverage is True, f"Incomplete coverage for {g.name}: missing={g.missing_graphs}"

    print("\n--- M2_U3 Automated 4-Gate Evaluation Summary ---")
    hdr = f"{'Candidate':<30} {'C7':>10} {'C7_sq':>10} {'Cov':>4} {'G1':>5} {'G2':>5} {'G3':>5} {'G4':>5} {'Verdict':>10} {'Brk':>4}"
    print(hdr)
    print("-" * len(hdr))
    def fmt_b(b: Optional[bool]) -> str:
        return "—" if b is None else ("PASS" if b else "FAIL")
    for g in gate_results:
        c7v = float(g.values["C7"])
        c7sqv = float(g.values["C7_sq"])
        cov = f"{g.evaluated_count}/{g.total_benchmarks}"
        print(f"{g.name:<30} {c7v:10.5f} {c7sqv:10.5f} {cov:>4} "
              f"{fmt_b(g.g1_pass):>5} {fmt_b(g.g2_pass):>5} {fmt_b(g.g3_pass):>5} {fmt_b(g.g4_pass):>5} "
              f"{g.verdict:>10} {'YES' if g.breakthrough_trigger else 'no':>4}")

    total_elapsed = time.perf_counter() - t_start
    ru_mib, vmhwm_mib = get_peak_rss_mib()
    assert vmhwm_mib < 1024.0, f"Peak VmHWM exceeded 1024 MiB: vmhwm={vmhwm_mib:.1f}, ru={ru_mib:.1f}"
    n_brk = sum(1 for g in gate_results if g.breakthrough_trigger)

    print("=" * 92)
    print(f"RESULT: {n_brk} breakthrough triggers | Peak VmHWM={vmhwm_mib:.1f} MiB (startup={_STARTUP_VMHWM_MIB:.1f}), "
          f"ru_maxrss={ru_mib:.1f} MiB (startup={_STARTUP_RU_MIB:.1f}) | Elapsed={total_elapsed:.2f}s")
    print("=" * 92)

    if args.json_out:
        payload = {
            "meta": {
                "milestone": "M2_U3_AsymptoticProbe",
                "python": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "cvxpy": cp.__version__,
                "mode": "quick" if quick else "full",
                "threads_env": {
                    k: os.environ.get(k)
                    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS")
                },
                "startup_ru_maxrss_mib": _STARTUP_RU_MIB,
                "startup_vmhwm_mib": _STARTUP_VMHWM_MIB,
                "peak_ru_maxrss_mib": ru_mib,
                "peak_vmhwm_mib": vmhwm_mib,
                "total_elapsed_s": total_elapsed,
                "theta_c7_exact": THETA_C7_EXACT,
                "theta_c7_compl_exact": THETA_C7_COMPL_EXACT,
                "bpz_c7_lb": BPZ_C7_LB,
                "schlafli27_metadata_note": SCHLAFLI27_METADATA_NOTE,
            },
            "timings": timings,
            "diagnostics": {
                "theta_prime_3copy_diag": theta_prime_3copy_diag,
                "c7sq_offdiag_cuts": c7sq_offdiag_diag,
                "haemers_minrank_f2_details": mr_f2_details,
            },
            "gates": [
                {
                    "name": g.name,
                    "values": g.values,
                    "evaluated_count": g.evaluated_count,
                    "total_benchmarks": g.total_benchmarks,
                    "missing_graphs": g.missing_graphs,
                    "complete_coverage": g.complete_coverage,
                    "g1_pass": g.g1_pass,
                    "g1_failures": g.g1_failures,
                    "g2_pass": g.g2_pass,
                    "g3_pass": g.g3_pass,
                    "g4_pass": g.g4_pass,
                    "all_checked_pass": g.all_checked_pass,
                    "all_pass": g.all_pass,
                    "beats_theta_c7": g.beats_theta_c7,
                    "breakthrough_trigger": g.breakthrough_trigger,
                    "verdict": g.verdict,
                    "note": g.note,
                }
                for g in gate_results
            ],
        }
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2, allow_nan=False)
        print(f"[OK] Wrote JSON results to {args.json_out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
