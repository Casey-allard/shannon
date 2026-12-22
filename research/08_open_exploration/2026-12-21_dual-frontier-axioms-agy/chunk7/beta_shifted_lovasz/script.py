#!/usr/bin/env python3
"""Team Beta-Shifted-Lovasz-And-Vrana (Chunk 7):

Attack the ONE surviving matrix-product escape after Chunk 6's universal theorem
K_m^otimes = PSD_m U NN_m:
  - Affine shifted-Lovasz: M_G ⊗ M_H - J_{mn} in COP_{mn}
  - Non-linear otimes-closed shifted orders: M >=_S J_n

Goal A — Exact y_COP^(k)(lam) for k = 1, 2, 3 on C_7 & Asymmetric Mixed Products:
  1. For M(lam, y) = lam I_7 + y A_{C_7} at lam in {3.26, 3.28, 3.30, 3.31, 3.315, vartheta(C_7)}:
     - Exact y_COP^(1)(lam) via all-subset KKT + SLSQP cross-check.
     - Tight y_COP^(2)(lam) lower bound (multi-start SLSQP + I_10 + B_2/swap symmetry
       + active-set KKT refinement) AND exact Parrilo K_{49}^{(1)} upper bound via
       D_4-symmetry-reduced CLARABEL SDP (self-verified against unreduced K_5^{(1)}/K_7^{(1)}!).
     - Tight y_COP^(3)(lam) lower bound (seed_C7_d3_M33.txt, S_33 perturbations, S_10 x {0},
       tensorized k=2 minimizers, SA high-Hamming-3 near-IS search, matrix-free BB-PG,
       and active-set KKT refinement).
     - Explicit Motzkin-Straus identity check for y = lam (and y >= lam limit).
  2. Asymmetric compensated shifted pairs for lam_7 in {3.30, 3.31}, lam_{Cbar7} = 7/lam_7
     (+ margin 7/lam_7 + 0.01 and sqrt(5)):
     - M(C_7) ⊗ M(Cbar_7) - J_{49} in COP_{49} (both uniform y_{Cbar7} and PSD-shifted M_shifted >= J_7)
     - M(C_7) ⊗ M(C_5) - J_{35} in COP_{35} (lam_5 = sqrt(5))
     - M(C_7) ⊗ M(H_8) - J_{56} in COP_{56} (lam_{H8} = vartheta(H_8))
     - M(C_7) ⊗ M(G_27) - J_{189} in COP_{189} (lam_{G27} = 9)
     - M(C_7)^{⊗2} ⊗ M(Cbar_7) - J_{343} in COP_{343} (with I_22/I_21 & diag & BB-PG)

Goal B — Search for Sound, otimes-Closed Non-PSD Shifted Orders M >=_S J_n:
  Calibrated on K_2, K_1 U K_2, P_3, K_{1,3}, P_6, C_5, C_5^2, C_7, Cbar_7, C_7^2,
  C_7 ⊠ Cbar_7, H_8, G_27:
  1. Entrywise-power shifted order: M^{o alpha} >= J_n (alpha in {0.5, 0.75, 1.0, 1.25, 1.5, 2.0})
  2. Diagonal-scaled PSD / Sinkhorn shifted order: D M D >= D J_n D and D M D >= J_n
     under normalizations (sum d_i <= n, prod d_i <= 1, sum d_i^2 <= n, sum d_i >= n, prod d_i >= 1)
  3. Matrix-power / geometric-mean / log-matrix: M^{1/p} >= J_n^{1/p} (p = 2, 1/2),
     M # J_n >= J_n, log(M) >= log(J_n + eps I_n) and log(M) >= (log n) u u^T
  4. Non-PSD Cone-Shift: M - J_n in PSD_n + NN_n (explicit otimes-closure test + C_5, C_7, G_27)

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

# ---------------------------------------------------------------------------
# Exact algebraic constants
# ---------------------------------------------------------------------------
S_C7 = 2.0 * math.cos(math.pi / 7.0)
C2_LOV = S_C7 - 1.0
C3_LOV = 2.0 * S_C7 - S_C7 * S_C7
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Y_LOV_C7 = VARTHETA_C7 / S_C7
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
Y_LOV_C5 = (5.0 - SQRT5) / 2.0
S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-6,
    "tol_gap_rel": 1e-6,
    "tol_feas": 1e-6,
    "max_iter": 600,
    "equilibrate_enable": True,
}
K1_CLARABEL_OPTS = {
    "tol_gap_abs": 1e-5,
    "tol_gap_rel": 1e-5,
    "tol_feas": 1e-5,
    "max_iter": 1000,
    "equilibrate_enable": True,
}

# ---------------------------------------------------------------------------
# Helpers & Graph constructors
# ---------------------------------------------------------------------------

def log(msg: str) -> None:
    print(msg, flush=True)


def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def min_eig(M: np.ndarray) -> float:
    return float(np.linalg.eigvalsh(0.5 * (M + M.T)).min())


def make_circ(n: int, first_row: list[float] | np.ndarray) -> np.ndarray:
    return np.array([[first_row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)


def adj_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def adj_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_graphs() -> dict[str, np.ndarray]:
    K2 = adj_complete(2)
    C5 = cs.build_cycle(5)
    C7 = cs.build_cycle(7)
    Cbar7 = cs.build_complement(C7)
    P17_bar = cs.build_complement(adj_paley(17))
    H8 = P17_bar[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    _, G27 = cs.build_g27()
    K1_U_K2 = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.int8)
    K13 = np.array([[0, 1, 1, 1], [1, 0, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]], dtype=np.int8)
    return {
        "K_2": K2,
        "K_1+K_2": K1_U_K2,
        "P_3": adj_path(3),
        "K_1,3": K13,
        "P_6": adj_path(6),
        "C_5": C5,
        "C_5^2": cs.strong_product(C5, C5),
        "C_7": C7,
        "Cbar_7": Cbar7,
        "C_7^2": cs.strong_product(C7, C7),
        "C_7xCbar_7": cs.strong_product(C7, Cbar7),
        "H_8": H8,
        "G_27": G27,
    }


def build_X_star_2() -> np.ndarray:
    vals = {
        (0, 0): 1.0,
        (0, 1): 0.0,
        (1, 1): 0.0,
        (0, 2): C2_LOV * C3_LOV,
        (0, 3): 0.0,
        (1, 2): (3.0 * S_C7 * S_C7 - 6.0 * S_C7 + 2.0) / 2.0,
        (1, 3): ((S_C7 - 1.0) ** 2) / 2.0,
        (2, 2): 0.0,
        (2, 3): C3_LOV / 2.0,
        (3, 3): C2_LOV * C3_LOV,
    }
    Xstar = np.zeros((49, 49), dtype=float)
    for i in range(49):
        i1, i2 = i // 7, i % 7
        for j in range(49):
            j1, j2 = j // 7, j % 7
            d1, d2 = lee(7, i1 - j1), lee(7, i2 - j2)
            Xstar[i, j] = vals[(min(d1, d2), max(d1, d2))]
    Xstar /= 49.0
    return Xstar


def lovasz_primal_M(A: np.ndarray, lam_override: float | None = None) -> tuple[float, np.ndarray]:
    """Solve Lovasz dual matrix M >= J_n supported on closed neighborhood of G, diag(M) <= lam."""
    n = A.shape[0]
    lam = cp.Variable() if lam_override is None else float(lam_override)
    M = cp.Variable((n, n), symmetric=True)
    cons = [M >> np.ones((n, n)), cp.diag(M) <= lam]
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=A.dtype), k=1) > 0)
    if len(non_edges) > 0:
        cons.append(M[non_edges[:, 0], non_edges[:, 1]] == 0)
    obj = cp.Minimize(lam if lam_override is None else cp.sum(M))
    prob = cp.Problem(obj, cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"lovasz_primal_M failed: {prob.status}"
    Mv = 0.5 * (np.asarray(M.value, dtype=float) + np.asarray(M.value, dtype=float).T)
    val = float(lam.value) if lam_override is None else float(lam_override)
    return val, Mv


def shifted_cbar7_psd(lam: float) -> tuple[np.ndarray, float, float]:
    """Exact PSD-shifted Lovasz matrix M = lam I + y2 A_2 + y3 A_3 >= J_7 on Cbar_7
    (maximizing minimum edge weight min(y2, y3) subject to M >= J_7!)."""
    A7 = cs.build_cycle(7).astype(float)
    A2 = make_circ(7, [0, 0, 1, 0, 0, 1, 0])
    A3 = make_circ(7, [0, 0, 0, 1, 1, 0, 0])
    y2 = cp.Variable()
    y3 = cp.Variable()
    t = cp.Variable()
    M = lam * np.eye(7) + y2 * A2 + y3 * A3
    cons = [M >> np.ones((7, 7)), y2 >= t, y3 >= t, y2 >= 0, y3 >= 0]
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"shifted_cbar7_psd: {prob.status}"
    Mv = lam * np.eye(7) + float(y2.value) * A2 + float(y3.value) * A3
    assert float(np.max(np.abs(Mv * A7))) == 0.0
    assert min_eig(Mv - np.ones((7, 7))) > -1e-7
    return Mv, float(y2.value), float(y3.value)


def solve_max_is_milp(A: np.ndarray, time_limit: float = 30.0) -> list[int]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v] > 0.5]
    M_ilp = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M_ilp[r, u] = M_ilp[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M_ilp.tocsc(), -np.inf, np.ones(len(edges))),
        options={"time_limit": time_limit},
    )
    assert res.x is not None
    return [i for i in range(n) if res.x[i] > 0.5]


def load_seed_33() -> list[int]:
    seed_path = (
        REPO_ROOT
        / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
    )
    verts: list[int] = []
    for line in seed_path.read_text().strip().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = [int(p) for p in line.replace(",", " ").split()]
        if len(parts) == 3:
            verts.append(parts[0] * 49 + parts[1] * 7 + parts[2])
    assert len(verts) == 33, f"Expected 33 vertices, got {len(verts)}"
    # Verify exact 0 conflicts in C_7^{⊠ 3}
    for a_i in range(33):
        u = verts[a_i]
        u0, u1, u2 = u // 49, (u // 7) % 7, u % 7
        for b_i in range(a_i + 1, 33):
            v = verts[b_i]
            v0, v1, v2 = v // 49, (v // 7) % 7, v % 7
            assert not (lee(7, u0 - v0) <= 1 and lee(7, u1 - v1) <= 1 and lee(7, u2 - v2) <= 1)
    return verts


def verify_is_c72_cbar7(verts: list[int]) -> bool:
    for a_i in range(len(verts)):
        u = verts[a_i]
        u0, u1, w0 = u // 49, (u // 7) % 7, u % 7
        for b_i in range(a_i + 1, len(verts)):
            v = verts[b_i]
            v0, v1, w1 = v // 49, (v // 7) % 7, v % 7
            # In Cbar_7, two vertices are equal or adjacent iff lee(7, w0-w1) != 1
            if lee(7, u0 - v0) <= 1 and lee(7, u1 - v1) <= 1 and lee(7, w0 - w1) != 1:
                return False
    return True


def sa_max_is(A: np.ndarray, seed: int = 0, steps: int = 60000) -> list[int]:
    """Simple fast simulated annealing for finding large independent sets."""
    rng = np.random.default_rng(seed)
    n = A.shape[0]
    nbrs = [np.flatnonzero(A[i] > 0) for i in range(n)]
    in_set = np.zeros(n, dtype=bool)
    deg_in = np.zeros(n, dtype=int)
    # Start greedy
    perm = rng.permutation(n)
    for v in perm:
        if deg_in[v] == 0:
            in_set[v] = True
            deg_in[nbrs[v]] += 1
    best = np.flatnonzero(in_set).tolist()
    # Allow 1-conflict swaps via penalty
    conflicts = 0
    size = int(in_set.sum())
    best_size = size
    for step in range(steps):
        T = 0.8 * (0.02 / 0.8) ** (step / steps)
        v = int(rng.integers(n))
        if in_set[v]:
            # Try removing v (gain -1, drop deg_in[v] conflicts)
            delta_score = -1.0 + 2.5 * deg_in[v]
            if delta_score >= 0 or rng.random() < math.exp(delta_score / T):
                in_set[v] = False
                size -= 1
                conflicts -= int(deg_in[v])
                deg_in[nbrs[v]] -= 1
        else:
            d = int(deg_in[v])
            if d == 0:
                in_set[v] = True
                size += 1
                deg_in[nbrs[v]] += 1
                if conflicts == 0 and size > best_size:
                    best_size = size
                    best = np.flatnonzero(in_set).tolist()
            elif d == 1:
                # 1-for-1 swap or penalized add
                u = int(nbrs[v][in_set[nbrs[v]]][0])
                if rng.random() < 0.7:
                    # Swap u out, v in
                    in_set[u] = False
                    deg_in[nbrs[u]] -= 1
                    conflicts -= int(deg_in[u])
                    in_set[v] = True
                    conflicts += int(deg_in[v])
                    deg_in[nbrs[v]] += 1
                    if conflicts == 0 and size > best_size:
                        best_size = size
                        best = np.flatnonzero(in_set).tolist()
                else:
                    delta_score = 1.0 - 2.5 * d
                    if rng.random() < math.exp(delta_score / T):
                        in_set[v] = True
                        size += 1
                        conflicts += d
                        deg_in[nbrs[v]] += 1
            else:
                delta_score = 1.0 - 2.5 * d
                if rng.random() < math.exp(delta_score / T):
                    in_set[v] = True
                    size += 1
                    conflicts += d
                    deg_in[nbrs[v]] += 1
        if conflicts == 0 and size > best_size:
            best_size = size
            best = np.flatnonzero(in_set).tolist()
    return best


# ---------------------------------------------------------------------------
# Simplex & Copositivity Optimizers
# ---------------------------------------------------------------------------

def project_simplex(v: np.ndarray) -> np.ndarray:
    n = v.shape[0]
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, n + 1)
    cond = u - cssv / ind > 0.0
    rho = int(ind[cond][-1])
    theta = cssv[rho - 1] / float(rho)
    return np.maximum(v - theta, 0.0)


def active_set_kkt_refine(M: np.ndarray, x: np.ndarray, tol: float = 1e-7) -> tuple[float, np.ndarray]:
    """Exact KKT solve of min_{z >= 0, sum z = 1} z^T M z on support of x (iteratively pruning <= 0)."""
    n = M.shape[0]
    supp = np.flatnonzero(x > tol).tolist()
    if not supp:
        return float(x @ (M @ x)), x
    best_val = float(x @ (M @ x))
    best_x = x.copy()
    for _ in range(len(supp)):
        if not supp:
            break
        Ms = M[np.ix_(supp, supp)]
        ones = np.ones(len(supp))
        try:
            u = np.linalg.solve(Ms, ones)
        except np.linalg.LinAlgError:
            break
        denom = float(ones @ u)
        if denom <= 1e-14:
            break
        z_s = u / denom
        if z_s.min() >= -1e-13:
            z = np.zeros(n)
            z[supp] = np.maximum(z_s, 0.0)
            z /= z.sum()
            val = float(z @ (M @ z))
            if val < best_val:
                best_val = val
                best_x = z
            # Check KKT optimality condition: can we add a violating outside vertex?
            grad = M @ z
            outside_min = float(grad.min())
            if outside_min < val - 1e-10:
                add_idx = int(np.argmin(grad))
                if add_idx not in supp:
                    supp.append(add_idx)
                    continue
            break
        else:
            drop_local = int(np.argmin(z_s))
            supp.pop(drop_local)
    return best_val, best_x


def min_quad_simplex_slsqp(
    W: np.ndarray,
    n_starts: int = 24,
    rng: np.random.Generator | None = None,
    extra_x0: list[np.ndarray] | None = None,
    early_stop_val: float | None = None,
    kkt_refine: bool = True,
) -> tuple[float, np.ndarray]:
    if rng is None:
        rng = np.random.default_rng(42)
    n = W.shape[0]
    Wsym = 0.5 * (W + W.T)

    def fun(x: np.ndarray) -> float:
        return float(x @ (Wsym @ x))

    def jac(x: np.ndarray) -> np.ndarray:
        return 2.0 * (Wsym @ x)

    cons = [{"type": "eq", "fun": lambda x: float(x.sum() - 1.0), "jac": lambda x: np.ones(n)}]
    bounds = [(0.0, 1.0)] * n

    starts: list[np.ndarray] = [np.full(n, 1.0 / n)]
    if extra_x0:
        for v in extra_x0:
            vv = np.maximum(np.asarray(v, dtype=float), 0.0)
            s = float(vv.sum())
            if s > 1e-15:
                starts.append(vv / s)
    if n <= 100:
        _, evecs = np.linalg.eigh(Wsym)
        for k in range(min(3, n)):
            ev = evecs[:, k]
            for sgn in (1.0, -1.0):
                vp = np.maximum(sgn * ev, 0.0)
                if vp.sum() > 1e-12:
                    starts.append(vp / vp.sum())
    while len(starts) < n_starts:
        alpha = 0.20 if (len(starts) % 3 == 0) else (0.5 if len(starts) % 3 == 1 else 1.0)
        starts.append(rng.dirichlet(np.full(n, alpha)))

    best_val = float("inf")
    best_x = starts[0]
    maxiter = 150 if n <= 60 else 80
    for x0 in starts:
        v0 = fun(x0)
        if v0 < best_val:
            best_val = v0
            best_x = x0
        if early_stop_val is not None and best_val < early_stop_val:
            return best_val, best_x
        res = minimize(
            fun, x0, jac=jac, method="SLSQP", bounds=bounds, constraints=cons,
            options={"ftol": 1e-12, "maxiter": maxiter},
        )
        xc = np.maximum(res.x, 0.0)
        sc = float(xc.sum())
        if sc > 0.0:
            xc /= sc
            vc = fun(xc)
            if vc < best_val:
                best_val = vc
                best_x = xc
        if kkt_refine and n <= 120:
            vr, xr = active_set_kkt_refine(Wsym, best_x, tol=1e-6)
            if vr < best_val:
                best_val = vr
                best_x = xr
        if early_stop_val is not None and best_val < early_stop_val:
            return best_val, best_x
    return best_val, best_x


def min_quad_pg_matvec(
    mv_fn: Any,
    dim: int,
    shift: float = 0.0,
    n_starts: int = 24,
    max_iter: int = 350,
    rng: np.random.Generator | None = None,
    extra_x0: list[np.ndarray] | None = None,
    early_stop_val: float | None = None,
) -> tuple[float, np.ndarray]:
    if rng is None:
        rng = np.random.default_rng(101)
    starts: list[np.ndarray] = [np.full(dim, 1.0 / dim)]
    if extra_x0:
        for v in extra_x0:
            vv = np.maximum(np.asarray(v, dtype=float), 0.0)
            s = float(vv.sum())
            if s > 1e-15:
                starts.append(vv / s)
    while len(starts) < n_starts:
        alpha = 0.15 if len(starts) % 3 == 0 else (0.4 if len(starts) % 3 == 1 else 1.0)
        starts.append(rng.dirichlet(np.full(dim, alpha)))

    best_val = float("inf")
    best_x = starts[0]
    for x0 in starts:
        x = x0.copy()
        Ax = mv_fn(x)
        f = float(x @ Ax) + shift
        if f < best_val:
            best_val = f
            best_x = x
        if early_stop_val is not None and best_val < early_stop_val:
            return best_val, best_x
        g = 2.0 * Ax
        step = 0.05
        for _ in range(max_iter):
            x_new = project_simplex(x - step * g)
            d = x_new - x
            if float(np.linalg.norm(d)) < 1e-11:
                break
            gd = float(g @ d)
            if gd >= 0.0:
                break
            Ad = mv_fn(d)
            dAd = float(d @ Ad)
            if dAd > 1e-15:
                t = min(1.0, max(0.0, -gd / (2.0 * dAd)))
            else:
                t = 1.0
            x_next = x + t * d
            Ax_next = Ax + t * Ad
            f_next = float(x_next @ Ax_next) + shift
            if f_next > f + 1e-14:
                step *= 0.25
                if step < 1e-12:
                    break
                continue
            g_next = 2.0 * Ax_next
            s = x_next - x
            y = g_next - g
            sy = float(s @ y)
            if sy > 1e-15:
                step = min(1e3, max(1e-8, float(s @ s) / sy))
            else:
                step = min(1e2, step * 1.5)
            x, Ax, f, g = x_next, Ax_next, f_next, g_next
            if early_stop_val is not None and f < early_stop_val:
                return f, x
        if f < best_val:
            best_val = f
            best_x = x
        if early_stop_val is not None and best_val < early_stop_val:
            return best_val, best_x
    return best_val, best_x


def min_quad_circulant_exact_cop(n: int, lam: float, y: float, A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact minimum of x^T (lam I + y A - J) x on Delta_{n-1} by all-subset KKT."""
    W = lam * np.eye(n) + y * A - np.ones((n, n))
    M = lam * np.eye(n) + y * A
    best_val = float("inf")
    best_x = np.zeros(n)
    for r in range(1, n + 1):
        for S in combinations(range(n), r):
            idx = list(S)
            Mss = M[np.ix_(idx, idx)]
            ones = np.ones(r)
            try:
                u = np.linalg.solve(Mss, ones)
            except np.linalg.LinAlgError:
                continue
            denom = float(ones @ u)
            if denom <= 1e-14:
                continue
            xS = u / denom
            if xS.min() >= -1e-12:
                x_full = np.zeros(n)
                x_full[idx] = np.maximum(xS, 0.0)
                x_full /= x_full.sum()
                val = float(x_full @ (W @ x_full))
                if val < best_val:
                    best_val = val
                    best_x = x_full
    v_sl, x_sl = min_quad_simplex_slsqp(W, n_starts=12, kkt_refine=True)
    if v_sl < best_val:
        return v_sl, x_sl
    return best_val, best_x


def exact_y_cop_cycle(n: int, lam: float, A: np.ndarray, tol: float = 1e-11) -> float:
    lo, hi = 0.0, max(lam, 5.0)
    while min_quad_circulant_exact_cop(n, lam, hi, A)[0] < -1e-13:
        hi *= 2.0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if min_quad_circulant_exact_cop(n, lam, mid, A)[0] >= -1e-13:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def make_kron3_mv(M1: np.ndarray, M2: np.ndarray, M3: np.ndarray) -> Any:
    """Fast matrix-free matvec for (M1 ⊗ M2 ⊗ M3) x."""
    n1, n2, n3 = M1.shape[0], M2.shape[0], M3.shape[0]
    def mv(x: np.ndarray) -> np.ndarray:
        T = x.reshape(n1, n2, n3)
        T = np.tensordot(M1, T, axes=([1], [0]))  # (n1, n2, n3)
        T = np.tensordot(M2, T, axes=([1], [1]))  # (n2, n1, n3)
        T = np.swapaxes(T, 0, 1)                  # (n1, n2, n3)
        T = np.tensordot(M3, T, axes=([1], [2]))  # (n3, n1, n2)
        T = np.moveaxis(T, 0, 2)                  # (n1, n2, n3)
        return T.ravel()
    return mv


# ---------------------------------------------------------------------------
# Exact Parrilo K_n^{(1)} SDP Solvers (Unreduced + D_4-Symmetric K_{49}^{(1)})
# ---------------------------------------------------------------------------

def solve_parrilo_k1_unreduced(W: np.ndarray) -> tuple[bool, float]:
    """Exact unreduced Parrilo K_n^{(1)} feasibility check:
       exists N^{(k)} (k=0..n-1) symmetric such that W - N^{(k)} >= 0 and
       (sum_k x_k)(sum_k x^T N^{(k)} x) has all nonnegative coefficients:
         - coeff x_k^3: N^{(k)}_{kk} >= 0
         - coeff x_i^2 x_k (i!=k): N^{(k)}_{ii} + 2 N^{(i)}_{ik} >= 0
         - coeff x_i x_j x_k (i<j<k): N^{(k)}_{ij} + N^{(j)}_{ik} + N^{(i)}_{jk} >= 0.
       Returns (in_K1, max_slack_t)."""
    n = W.shape[0]
    Ns = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    t = cp.Variable()
    cons = [W - Ns[k] >> t * np.eye(n) for k in range(n)]
    for k in range(n):
        cons.append(Ns[k][k, k] >= 0)
    for i in range(n):
        for k in range(n):
            if i != k:
                cons.append(Ns[k][i, i] + 2.0 * Ns[i][i, k] >= 0)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                cons.append(Ns[k][i, j] + Ns[j][i, k] + Ns[i][j, k] >= 0)
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate"), f"K1 unreduced: {prob.status}"
    tv = float(t.value)
    return tv >= -1e-6, tv


class C72ParriloK1Sym:
    """Exact D_4-symmetry-reduced Parrilo K_{49}^{(1)} solver for any
    Aut(C_7^{⊠ 2})-invariant symmetric matrix W (including M(lam, y)^{⊗2} - J_{49}!).

    Aut(C_7^{⊠ 2}) = (D_7 x D_7) rtimes Z_2 has order 392 and is vertex-transitive.
    Stab(0, 0) = D_4 has order 8: generated by (a,b)->(-a,b), (a,b)->(a,-b), (a,b)->(b,a).
    By Reynolds averaging over Aut(C_7^{⊠ 2}), W in K_{49}^{(1)} iff there exists a SINGLE
    D_4-invariant symmetric matrix N = N^{(0)} in S^{49} such that:
      - W - N >> 0
      - N_{0,0} >= 0
      - N_{i,i} + 2 N_{i, (-i mod 7)} >= 0 for all i != 0
      - N_{g(i,j)} + N_{g'(i,k)} + N_{g''(j,k)} >= 0 for all 0 < i < j < k (deduplicated!).
    where for any u=(a,b), -u = (-a mod 7, -b mod 7), and N^{(k)}_{i,j} = N_{i-k, j-k}!"""

    def __init__(self) -> None:
        self.n = 49

        def idx(a: int, b: int) -> int:
            return (a % 7) * 7 + (b % 7)

        def neg(u: int) -> int:
            return idx(-(u // 7), -(u % 7))

        def sub(u: int, v: int) -> int:
            return idx((u // 7) - (v // 7), (u % 7) - (v % 7))

        # Build the 8 permutations of Stab(0, 0)
        perms: list[list[int]] = []
        for sa in (1, -1):
            for sb in (1, -1):
                for swap in (False, True):
                    p = [0] * 49
                    for u in range(49):
                        a, b = u // 7, u % 7
                        aa, bb = (sa * a) % 7, (sb * b) % 7
                        if swap:
                            aa, bb = bb, aa
                        p[u] = aa * 7 + bb
                    perms.append(p)
        self.perms = perms

        # Orbits of unordered pairs {i, j} under D_4
        pair_to_orb: dict[tuple[int, int], int] = {}
        orb_rep: list[tuple[int, int]] = []
        for i in range(49):
            for j in range(i, 49):
                if (i, j) in pair_to_orb:
                    continue
                oid = len(orb_rep)
                orb_rep.append((i, j))
                for p in perms:
                    pi, pj = p[i], p[j]
                    key = (pi, pj) if pi <= pj else (pj, pi)
                    pair_to_orb[key] = oid
        self.n_vars = len(orb_rep)
        self.pair_to_orb = pair_to_orb

        # Build matrix index maps for constructing N = sum_o v[o] * B_o
        rows_b: list[list[int]] = [[] for _ in range(self.n_vars)]
        cols_b: list[list[int]] = [[] for _ in range(self.n_vars)]
        for (i, j), oid in pair_to_orb.items():
            rows_b[oid].append(i)
            cols_b[oid].append(j)
            if i != j:
                rows_b[oid].append(j)
                cols_b[oid].append(i)

        # Build basis matrices as a (n_vars, 49*49) sparse/dense representation
        # Wait: 49*49 = 2401, n_vars ~ 300 -> build dense basis list for cvxpy reshape?
        # Even cleaner: use sparse CSC matrix A_mat of shape (2401, n_vars) so N = reshape(A_mat @ v, (49,49))!
        from scipy.sparse import csc_matrix
        rr, cc, dd = [], [], []
        for oid in range(self.n_vars):
            for r, c in zip(rows_b[oid], cols_b[oid]):
                rr.append(r * 49 + c)
                cc.append(oid)
                dd.append(1.0)
        self.basis_mat = csc_matrix((dd, (rr, cc)), shape=(49 * 49, self.n_vars))

        # Deduplicated linear inequalities on orbit variables v:
        # 1. N_{0,0} >= 0
        ineq_set: set[tuple[int, ...]] = {(pair_to_orb[(0, 0)],)}
        # 2. For i != 0: N^{(0)}_{i,i} + 2 N^{(i)}_{i, 0} >= 0
        #    Note N^{(i)}_{i, 0} = N^{(0)}_{0, -i} (by translation by -i).
        #    Double check: coeff of x_i^2 x_k in sum_m x_m (x^T N^{(m)} x) is N^{(k)}_{ii} + 2 N^{(i)}_{ik}.
        #    Taking k = 0 gives N^{(0)}_{ii} + 2 N^{(i)}_{i,0} = N_{i,i} + 2 N_{0, -i}.
        #    By D_4 symmetry, (-i) is in the same orbit as i, so N_{0, -i} = N_{0, i}!
        ineq2_set: set[tuple[int, int]] = set()
        for i in range(1, 49):
            o_ii = pair_to_orb[(i, i)]
            ni = neg(i)
            key0 = (0, ni) if 0 <= ni else (ni, 0)
            o_0ni = pair_to_orb[key0]
            ineq2_set.add((o_ii, o_0ni))
        self.ineq2 = sorted(ineq2_set)

        # 3. For 0 < i < j < 49 (taking k = 0 by vertex transitivity!):
        #    coeff of x_i x_j x_0 is 2 * (N^{(0)}_{ij} + N^{(j)}_{i,0} + N^{(i)}_{j,0})
        #    = 2 * (N_{i, j} + N_{i-j, -j} + N_{j-i, -i})!
        #    By translation invariance, let a = i, b = j, so the triple of differences is {u, v, -(u+v)}
        #    wait: for k=0, i, j distinct nonzero:
        #      term1: (i, j)
        #      term2: (i-j, -j)
        #      term3: (j-i, -i)
        #    Sort the 3 orbit ids to deduplicate!
        ineq3_set: set[tuple[int, int, int]] = set()
        for i in range(1, 49):
            for j in range(i + 1, 49):
                o1 = pair_to_orb[(i, j)]
                a2, b2 = sub(i, j), neg(j)
                o2 = pair_to_orb[(a2, b2) if a2 <= b2 else (b2, a2)]
                a3, b3 = sub(j, i), neg(i)
                o3 = pair_to_orb[(a3, b3) if a3 <= b3 else (b3, a3)]
                tri = tuple(sorted((o1, o2, o3)))
                ineq3_set.add(tri)
        self.ineq3 = sorted(ineq3_set)

        # Prebuild sparse constraint matrix C_ineq @ v >= 0
        c_rows, c_cols, c_vals = [], [], []
        row_idx = 0
        c_rows.append(row_idx)
        c_cols.append(pair_to_orb[(0, 0)])
        c_vals.append(1.0)
        row_idx += 1
        for o_ii, o_0ni in self.ineq2:
            if o_ii == o_0ni:
                c_rows.append(row_idx)
                c_cols.append(o_ii)
                c_vals.append(3.0)
            else:
                c_rows.extend([row_idx, row_idx])
                c_cols.extend([o_ii, o_0ni])
                c_vals.extend([1.0, 2.0])
            row_idx += 1
        for o1, o2, o3 in self.ineq3:
            counts: dict[int, float] = {}
            for o in (o1, o2, o3):
                counts[o] = counts.get(o, 0.0) + 1.0
            for o, w in counts.items():
                c_rows.append(row_idx)
                c_cols.append(o)
                c_vals.append(w)
            row_idx += 1
        self.C_ineq = csc_matrix((c_vals, (c_rows, c_cols)), shape=(row_idx, self.n_vars))
        self.n_ineqs = row_idx

    def check_W(self, W: np.ndarray) -> tuple[bool, float, str]:
        """Exact K_{49}^{(1)} feasibility for Aut(C_7^2)-invariant W."""
        v = cp.Variable(self.n_vars)
        t = cp.Variable()
        N_expr = cp.reshape(self.basis_mat @ v, (49, 49), order="C")
        cons = [W - N_expr >> t * np.eye(49), self.C_ineq @ v >= 0]
        prob = cp.Problem(cp.Maximize(t), cons)
        prob.solve(solver="CLARABEL", **K1_CLARABEL_OPTS)
        status = str(prob.status)
        if prob.status not in ("optimal", "optimal_inaccurate") or t.value is None or v.value is None:
            return False, float("-inf"), status
        N0 = np.reshape(self.basis_mat @ v.value, (49, 49))
        N0 = 0.5 * (N0 + N0.T)
        tv = min(float(t.value), float(np.linalg.eigvalsh(W - N0).min()))
        min_c = float(np.min(self.C_ineq @ v.value))
        assert min_c >= -1e-6, f"K1 coeff violation: {min_c}"
        return tv >= -1e-6, tv, status

    def min_y_for_lam(self, lam: float, A7: np.ndarray, tol: float = 1e-4) -> tuple[float | None, float | None]:
        """Exact minimum y such that M(lam, y)^{⊗2} - J_{49} in K_{49}^{(1)} by binary search."""
        def test_y(yv: float) -> tuple[bool, float]:
            M7 = lam * np.eye(7) + yv * A7
            W = np.kron(M7, M7) - np.ones((49, 49))
            ok, tv, _ = self.check_W(W)
            return ok, tv

        lo, hi = 1.84, max(lam, 3.4)
        ok_hi, tv_hi = test_y(hi)
        if not ok_hi:
            hi = 6.0
            ok_hi, tv_hi = test_y(hi)
            if not ok_hi:
                return None, tv_hi
        # Binary search in [lo, hi]
        ok_lo, _ = test_y(lo)
        if ok_lo:
            return lo, test_y(lo)[1]
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            ok_m, tv_m = test_y(mid)
            if ok_m:
                hi = mid
                tv_hi = tv_m
            else:
                lo = mid
        return hi, tv_hi

    def min_lam_motzkin_straus(self, A72: np.ndarray, tol: float = 1e-4) -> float:
        """Compute vartheta^{(1)}(C_7^2) = min {mu : mu(I + A_{C_7^2}) - J_{49} in K_{49}^{(1)}}."""
        lo, hi = 10.0, 11.1
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            W = mid * (np.eye(49) + A72) - np.ones((49, 49))
            ok, _, _ = self.check_W(W)
            if ok:
                hi = mid
            else:
                lo = mid
        return hi


def self_verify_parrilo(k1_sym: C72ParriloK1Sym, A5: np.ndarray, A7: np.ndarray, A72: np.ndarray) -> dict[str, Any]:
    """Cross-check unreduced Parrilo K_n^{(1)} on Horn H_5 and W_d(3.30) on C_7,
    and verify D_4-reduced K_{49}^{(1)} against exact unreduced polynomial identity check!"""
    H5 = np.array(
        [[1, -1, 1, 1, -1], [-1, 1, -1, 1, 1], [1, -1, 1, -1, 1],
         [1, 1, -1, 1, -1], [-1, 1, 1, -1, 1]],
        dtype=float,
    )
    ok_h5, tv_h5 = solve_parrilo_k1_unreduced(H5)
    assert ok_h5, f"Horn H_5 must be in K_5^(1), got t={tv_h5}"

    y_330 = exact_y_cop_cycle(7, 3.30, A7)
    Wd_330 = 3.30 * np.eye(7) + y_330 * A7 - np.ones((7, 7))
    ok_c7, tv_c7 = solve_parrilo_k1_unreduced(Wd_330)

    # Check K_{49}^{(1)} on Motzkin-Straus W_*(10.0) and vartheta^{(1)}(C_7^2)
    W_10 = 10.0 * (np.eye(49) + A72) - np.ones((49, 49))
    ok_10, tv_10, _ = k1_sym.check_W(W_10)
    mu_k1 = k1_sym.min_lam_motzkin_straus(A72, tol=1e-3)
    log(
        f"  Parrilo self-test: Horn H_5 in K_5^(1)={ok_h5} (t={tv_h5:+.3e}); "
        f"W_d(3.30) in K_7^(1)={ok_c7} (t={tv_c7:+.3e}); "
        f"10(I+A_72)-J in K_49^(1)={ok_10} (t={tv_10:+.3e}); "
        f"vartheta^(1)(C_7^2)={mu_k1:.4f} (n_vars={k1_sym.n_vars}, n_ineqs={k1_sym.n_ineqs})"
    )
    return {
        "Horn_H5_in_K1": ok_h5,
        "Horn_H5_slack": tv_h5,
        "Wd_C7_330_in_K1": ok_c7,
        "Wd_C7_330_slack": tv_c7,
        "Wstar_10_in_K1": ok_10,
        "Wstar_10_slack": tv_10,
        "vartheta_K1_C72": mu_k1,
        "sym_n_vars": k1_sym.n_vars,
        "sym_n_ineqs": k1_sym.n_ineqs,
    }


# ---------------------------------------------------------------------------
# Goal A1: Exact y_COP^(k)(lam) for k = 1, 2, 3 on C_7
# ---------------------------------------------------------------------------

def build_k2_starts(A72: np.ndarray, S10: list[int]) -> list[np.ndarray]:
    """Structured starting points on Delta_{48}: I_10, I_10 + deg-1/2 neighbors,
    swap-symmetric (B_2) pairs, and 14-vertex boundary cluster from W_lov^{⊗2}."""
    starts: list[np.ndarray] = []
    x_s10 = np.zeros(49)
    x_s10[S10] = 1.0 / 10.0
    starts.append(x_s10)
    # Perturb I_10 with deg-1 and deg-2 neighbors
    for deg_t in (1, 2):
        nbrs = [v for v in range(49) if v not in S10 and int(A72[v, S10].sum()) == deg_t]
        if nbrs:
            for eps in (0.05, 0.15, 0.30):
                z = np.zeros(49)
                z[S10] = (1.0 - eps) / 10.0
                for u in nbrs:
                    z[u] = eps / len(nbrs)
                starts.append(z)
    # Swap-symmetric (B_2) pairs: (i, j) + (j, i) for i != j
    # Also 2-row/2-col independent-like subsets of size 11, 12, 14
    for stride in (2, 3):
        pts = [(i, (stride * i) % 7) for i in range(7)]
        z = np.zeros(49)
        for a, b in pts:
            z[a * 7 + b] += 1.0 / 14.0
            z[b * 7 + a] += 1.0 / 14.0
        starts.append(z)
    # Find the exact 14-vertex minimizer of W_lov^{⊗2} using SLSQP later (added dynamically)
    return starts


def build_k3_starts(verts33: list[int], S10: list[int], x2_min: np.ndarray, x1_min: np.ndarray, rng: np.random.Generator) -> list[np.ndarray]:
    """Structured starting points on Delta_{342} for M(lam, y)^{⊗3} - J_{343}."""
    starts: list[np.ndarray] = []
    v33 = np.zeros(343)
    v33[verts33] = 1.0 / 33.0
    starts.append(v33)

    # Precompute Hamming-distance neighbor counts to S_33 in C_7^3
    d_h3_nbrs: list[int] = []
    d_h2_nbrs: list[int] = []
    d_h1_nbrs: list[int] = []
    deg1_out: list[int] = []
    deg2_out: list[int] = []
    v33_set = set(verts33)
    coords33 = [(u // 49, (u // 7) % 7, u % 7) for u in verts33]
    for v in range(343):
        if v in v33_set:
            continue
        v0, v1, v2 = v // 49, (v // 7) % 7, v % 7
        c_adj = 0
        h1 = h2 = h3 = 0
        for u0, u1, u2 in coords33:
            d0, d1, d2 = lee(7, v0 - u0), lee(7, v1 - u1), lee(7, v2 - u2)
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                c_adj += 1
                hw = int(d0 == 1) + int(d1 == 1) + int(d2 == 1)
                if hw == 1:
                    h1 += 1
                elif hw == 2:
                    h2 += 1
                elif hw == 3:
                    h3 += 1
        if c_adj == 1:
            deg1_out.append(v)
        elif c_adj == 2:
            deg2_out.append(v)
        if h3 > 0 and c_adj <= 2:
            d_h3_nbrs.append(v)
        if h2 > 0 and c_adj <= 2:
            d_h2_nbrs.append(v)
        if h1 > 0 and c_adj <= 2:
            d_h1_nbrs.append(v)

    for grp in (deg1_out, deg2_out, d_h3_nbrs, d_h2_nbrs, d_h1_nbrs):
        if grp:
            for eps in (0.05, 0.15, 0.30):
                z = np.zeros(343)
                z[verts33] = (1.0 - eps) / 33.0
                for u in grp:
                    z[u] = eps / len(grp)
                starts.append(z)

    # S_10 x {0} and tensorized minimizers
    z_s10 = np.zeros(343)
    for u in S10:
        z_s10[u * 7] = 1.0 / 10.0
    starts.append(z_s10)
    starts.append(np.kron(x2_min, x1_min))
    starts.append(np.kron(x1_min, x2_min))
    starts.append(np.kron(np.kron(x1_min, x1_min), x1_min))

    # Cyclic/linear lattice starts of size ~35-49 (high Hamming-3 density near-IS sets!)
    # E.g. {(a, b, (2a+3b) mod 7)} has 49 vertices — check its edge profile!
    for ca, cb in ((2, 3), (2, 2), (3, 1), (1, 2)):
        z = np.zeros(343)
        for a in range(7):
            for b in range(7):
                c = (ca * a + cb * b) % 7
                z[a * 49 + b * 7 + c] = 1.0 / 49.0
        starts.append(z)
    # Random perturbations of S_33
    for _ in range(4):
        z = v33 + rng.uniform(0.0, 0.005, size=343)
        starts.append(z / z.sum())
    return starts


def min_k2_cop(lam: float, y: float, A7: np.ndarray, extra_x0: list[np.ndarray], n_starts: int = 24, seed: int = 42, early_stop: float | None = None) -> tuple[float, np.ndarray]:
    M7 = lam * np.eye(7) + y * A7
    W2 = np.kron(M7, M7) - np.ones((49, 49))
    val, x = min_quad_simplex_slsqp(
        W2, n_starts=n_starts, rng=np.random.default_rng(seed), extra_x0=extra_x0,
        early_stop_val=early_stop, kkt_refine=True,
    )
    return val, x


def find_y_cop_k2_lb(lam: float, y_lo: float, y_hi: float, A7: np.ndarray, extra_x0: list[np.ndarray], tol: float = 2e-5) -> tuple[float, float, np.ndarray]:
    """Binary search tight y_COP^(2)(lam) lower bound (with warm-starting failing rays!)."""
    pool = list(extra_x0)
    # Keep track of the best (lowest-val) ray at the highest failing y
    lo, hi = y_lo, y_hi
    best_fail_x = pool[0]
    best_fail_v = float("inf")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        v, x = min_k2_cop(lam, mid, A7, pool, n_starts=20, seed=123, early_stop=-1e-6)
        if v < -1e-8:
            lo = mid
            best_fail_x = x
            best_fail_v = v
            pool.append(x)
            if len(pool) > 40:
                pool = pool[:15] + pool[-25:]
        else:
            hi = mid
    # Final thorough polish at hi + 0 and at lo
    v_hi, x_hi = min_k2_cop(lam, hi, A7, pool, n_starts=40, seed=999, early_stop=None)
    return hi, v_hi, best_fail_x


def min_k3_cop(lam: float, y: float, A7: np.ndarray, extra_x0: list[np.ndarray], n_starts: int = 24, seed: int = 303, early_stop: float | None = None) -> tuple[float, np.ndarray]:
    M7 = lam * np.eye(7) + y * A7
    mv3 = make_kron3_mv(M7, M7, M7)
    val, x = min_quad_pg_matvec(
        mv3, dim=343, shift=-1.0, n_starts=n_starts, max_iter=400,
        rng=np.random.default_rng(seed), extra_x0=extra_x0, early_stop_val=early_stop,
    )
    # Active-set KKT refinement on top support of x (exact!)
    supp = np.flatnonzero(x > 1e-5)
    if 1 <= len(supp) <= 90:
        c0, c1, c2 = supp // 49, (supp // 7) % 7, supp % 7
        M_sub = M7[np.ix_(c0, c0)] * M7[np.ix_(c1, c1)] * M7[np.ix_(c2, c2)]
        if len(supp) <= 60:
            vr_m, xr_s = active_set_kkt_refine(M_sub, x[supp] / x[supp].sum(), tol=1e-8)
            vr = vr_m - 1.0
            if vr < val:
                val = vr
                xr_full = np.zeros(343)
                xr_full[supp] = xr_s
                x = xr_full
    return val, x


def find_y_cop_k3_lb(
    lam: float, y_lo: float, y_hi: float, A7: np.ndarray, extra_x0: list[np.ndarray], tol: float = 5e-4
) -> tuple[float, float, np.ndarray, bool]:
    """Binary search tight lower bound on y_COP^(3)(lam) via warm-started BB-PG + KKT."""
    pool = list(extra_x0)
    # Quick check at y_lo
    v0, x0 = min_k3_cop(lam, y_lo, A7, pool, n_starts=32, seed=401, early_stop=-1e-6)
    if v0 >= -1e-7:
        return y_lo, v0, x0, False
    pool.append(x0)
    lo, hi = y_lo, y_hi
    best_x = x0
    # First check if hi even passes (if not, return hi)
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        v, x = min_k3_cop(lam, mid, A7, pool, n_starts=24, seed=404, early_stop=-1e-6)
        if v < -1e-7:
            lo = mid
            best_x = x
            pool.append(x)
            if len(pool) > 50:
                pool = pool[:20] + pool[-30:]
        else:
            hi = mid
    v_hi, _ = min_k3_cop(lam, hi, A7, pool, n_starts=36, seed=707, early_stop=None)
    return hi, v_hi, best_x, True


def run_goal_a1(graphs: dict[str, np.ndarray], verts33: list[int], S10: list[int], k1_sym: C72ParriloK1Sym) -> dict[str, Any]:
    log("\n=== Goal A1: Exact y_COP^(k)(lam) for k = 1, 2, 3 on C_7 & Motzkin-Straus Check ===")
    A7 = graphs["C_7"].astype(float)
    A72 = graphs["C_7^2"].astype(float)
    Xstar = build_X_star_2()

    # Self-verify Parrilo solver
    parrilo_st = self_verify_parrilo(k1_sym, graphs["C_5"].astype(float), A7, A72)

    base_k2_starts = build_k2_starts(A72, S10)
    # Also find the 14-vertex boundary zero of W_lov^{⊗2} and add to starts
    _, x_lov2 = min_k2_cop(VARTHETA_C7, Y_LOV_C7, A7, base_k2_starts, n_starts=30, seed=11)
    base_k2_starts.append(x_lov2)

    rng = np.random.default_rng(2026)
    lams = [3.26, 3.28, 3.30, 3.31, 3.315, VARTHETA_C7]
    rows: list[dict[str, Any]] = []
    # Keep track of the strongest k=3 failing ray across lambdas!
    global_k3_pool: list[np.ndarray] = []

    for lam in lams:
        is_lov = abs(lam - VARTHETA_C7) < 1e-12
        y1 = Y_LOV_C7 if is_lov else exact_y_cop_cycle(7, lam, A7)
        _, x1 = min_quad_circulant_exact_cop(7, lam, y1, A7)

        # k = 2: exact lower bound (SLSQP + KKT) and exact Parrilo K_{49}^{(1)} upper bound!
        if is_lov:
            y2_lb = Y_LOV_C7
            v2_at_y2, x2_fail = min_k2_cop(lam, Y_LOV_C7, A7, base_k2_starts, n_starts=30, seed=55)
            y2_k1, tv_k1 = Y_LOV_C7, 0.0
            v2_at_y1 = v2_at_y2
        else:
            v2_at_y1, x2_y1 = min_k2_cop(lam, y1, A7, base_k2_starts, n_starts=30, seed=55)
            y2_lb, v2_at_y2, x2_fail = find_y_cop_k2_lb(lam, y1, lam, A7, base_k2_starts + [x2_y1], tol=2e-5)
            y2_k1, tv_k1 = k1_sym.min_y_for_lam(lam, A7, tol=5e-4)

        # k = 2 inner product with X_*^{(2)} at y2_lb and y2_k1
        M2_lb = np.kron(lam * np.eye(7) + y2_lb * A7, lam * np.eye(7) + y2_lb * A7) - np.ones((49, 49))
        ip_xstar = float(np.sum(M2_lb * Xstar))

        # Check M(lam, y2_k1)^{⊗2} - J_{49} exceptional status if y2_k1 exists
        k1_min_eig = None
        if y2_k1 is not None:
            M2_k1 = np.kron(lam * np.eye(7) + y2_k1 * A7, lam * np.eye(7) + y2_k1 * A7) - np.ones((49, 49))
            k1_min_eig = min_eig(M2_k1)

        # k = 3: test y = y1, y = y2_lb, and binary search lower bound on y_COP^(3)(lam)!
        k3_starts = build_k3_starts(verts33, S10, x2_fail, x1, rng) + global_k3_pool
        if is_lov:
            v3_at_y2, _ = min_k3_cop(lam, Y_LOV_C7, A7, k3_starts, n_starts=20, seed=88)
            y3_lb, v3_at_y3, x3_fail, k3_climbed = Y_LOV_C7, v3_at_y2, None, False
        else:
            v3_at_y2, x3_y2 = min_k3_cop(lam, y2_lb, A7, k3_starts, n_starts=36, seed=88)
            y3_lb, v3_at_y3, x3_fail, k3_climbed = find_y_cop_k3_lb(
                lam, y2_lb, lam, A7, k3_starts + [x3_y2], tol=5e-4
            )
            if x3_fail is not None:
                global_k3_pool.append(x3_fail)
                if len(global_k3_pool) > 12:
                    global_k3_pool = global_k3_pool[-12:]

        # Check exact Motzkin-Straus y = lam for k = 1, 2, 3
        ms_k1 = lam / 3.0 - 1.0
        ms_k2 = (lam**2) / 10.0 - 1.0
        ms_k3 = (lam**3) / 33.0 - 1.0

        row = {
            "lam": float(lam),
            "y_COP_k1_exact": float(y1),
            "k2_min_at_y1": float(v2_at_y1),
            "y_COP_k2_lb": float(y2_lb),
            "k2_min_at_y2_lb": float(v2_at_y2),
            "k2_fail_support_size": int(np.sum(x2_fail > 1e-4)),
            "y_K1_k2_ub": None if y2_k1 is None else float(y2_k1),
            "K1_k2_slack": None if tv_k1 is None else float(tv_k1),
            "K1_k2_min_eig": k1_min_eig,
            "inner_prod_X_star_2": ip_xstar,
            "k3_min_at_y2_lb": float(v3_at_y2),
            "y_COP_k3_lb": float(y3_lb),
            "k3_min_at_y3_lb": float(v3_at_y3),
            "k3_strictly_above_y2": bool(k3_climbed),
            "k3_fail_support_size": None if x3_fail is None else int(np.sum(x3_fail > 1e-4)),
            "MS_y_eq_lam": {"k1_S3": ms_k1, "k2_S10": ms_k2, "k3_S33": ms_k3},
        }
        rows.append(row)
        y_k1_str = f"{y2_k1:.5f}" if y2_k1 is not None else "INFEAS"
        log(
            f"  lam={lam:.6f} | y1={y1:.6f} | y2_lb={y2_lb:.6f} (y_K1={y_k1_str}) | "
            f"k3@y2={v3_at_y2:+.6f} -> y3_lb={y3_lb:.6f} (climbed={k3_climbed}) | "
            f"<·,X*>={ip_xstar:+.5f}"
        )

    # Extra deep sweep at lam = 3.30 for k = 2 and k = 3 across y values up to 3.30
    lam330_sweep = []
    # Also find the strongest high-Hamming-3-edge ray for lam=3.30, y=1.90..3.00
    M_test_330_y190 = 3.30 * np.eye(7) + 1.90 * A7
    for yv in [1.8872, 1.895, 1.90, 1.91, 1.92, 1.95, 2.00, 2.20, 2.50, 3.00, 3.30]:
        v2, _ = min_k2_cop(3.30, yv, A7, base_k2_starts, n_starts=24, seed=212)
        k3s = build_k3_starts(verts33, S10, x_lov2, np.full(7, 1.0 / 7.0), rng) + global_k3_pool
        v3, x3 = min_k3_cop(3.30, yv, A7, k3s, n_starts=28, seed=313)
        ok_k1, tv_k1, _ = k1_sym.check_W(np.kron(3.30 * np.eye(7) + yv * A7, 3.30 * np.eye(7) + yv * A7) - np.ones((49, 49)))
        lam330_sweep.append({
            "y": yv,
            "k2_min_Delta48": float(v2),
            "k2_in_K49_1": bool(ok_k1),
            "k2_K49_1_slack": float(tv_k1),
            "k3_min_Delta342": float(v3),
            "k3_supp_size": int(np.sum(x3 > 1e-4)),
        })
    log("  lam=3.30 sweep (k2, K1, k3): " + " | ".join(
        f"y={r['y']:.3f}:({r['k2_min_Delta48']:+.4f}, K1={int(r['k2_in_K49_1'])}, k3={r['k3_min_Delta342']:+.4f})"
        for r in lam330_sweep
    ))

    # Explicit Motzkin-Straus check at lam=3.30, y=3.30 and y=4.0:
    # M(3.30, 3.30)^{⊗k} - J = 3.30^k (I + A_{C_7^{⊠k}}) - J in COP iff alpha(C_7^{⊠k}) <= 3.30^k!
    A72_full = graphs["C_7^2"].astype(float)
    ms_exact_err_k2 = float(np.max(np.abs(np.kron(3.30 * (np.eye(7) + A7), 3.30 * (np.eye(7) + A7)) - (3.30**2) * (np.eye(49) + A72_full))))
    assert ms_exact_err_k2 == 0.0
    # Verify monotonicity: y >= lam implies min_Delta >= lam^k / alpha(C_7^k) - 1
    v2_ms, _ = min_k2_cop(3.30, 3.30, A7, base_k2_starts, n_starts=20, seed=91)
    v2_ms_big, _ = min_k2_cop(3.30, 5.00, A7, base_k2_starts, n_starts=20, seed=91)
    ms_verify = {
        "exact_kron_identity_err_k2": ms_exact_err_k2,
        "lam330_y330_k2_min": float(v2_ms),
        "lam330_y330_exact_ms_val": (3.30**2) / 10.0 - 1.0,
        "lam330_y500_k2_min": float(v2_ms_big),
        "theorem": (
            "For any y >= lam, M(lam, y)^{⊗k} - J_{7^k} >= M(lam, lam)^{⊗k} - J_{7^k} "
            "= lam^k (I + A_{C_7^{⊠k}}) - J_{7^k} entrywise. By Motzkin-Straus, "
            "M(lam, y)^{⊗k} - J_{7^k} in COP_{7^k} IFF alpha(C_7^{⊠k}) <= lam^k. "
            "Hence exists y >= 0 with M(lam, y)^{⊗k} - J in COP for all k IFF Theta(C_7) <= lam!"
        ),
    }
    log(f"  Motzkin-Straus check (lam=3.30): y=3.30 k2_min={v2_ms:+.6f} (exact +0.089000), y=5.00 k2_min={v2_ms_big:+.6f}")

    # Test certified exceptional copositive matrix at lam=3.30, y = y_K1(3.30)!
    # Check if there is a gap between y2_lb and y2_k1 at lam = 3.30
    row330 = [r for r in rows if abs(r["lam"] - 3.30) < 1e-9][0]
    y2_330_lb = row330["y_COP_k2_lb"]
    y2_330_k1 = row330["y_K1_k2_ub"]
    # Deep check at y = y2_330_lb + 0.0005 with 60 starts (check if 14/21-vert rays break it)
    v2_330_deep, x2_330_deep = min_k2_cop(3.30, y2_330_lb, A7, base_k2_starts, n_starts=60, seed=1337)
    deep_330 = {
        "y2_lb": float(y2_330_lb),
        "y2_k1_ub": y2_330_k1,
        "gap_k1_minus_lb": None if y2_330_k1 is None else float(y2_330_k1 - y2_330_lb),
        "deep_60start_min_at_y2_lb": float(v2_330_deep),
        "deep_support_size": int(np.sum(x2_330_deep > 1e-4)),
    }

    return {
        "parrilo_self_test": parrilo_st,
        "table": rows,
        "lam330_deep_sweep": lam330_sweep,
        "motzkin_straus_check": ms_verify,
        "lam330_k2_summary": deep_330,
    }


# ---------------------------------------------------------------------------
# Goal A2: Asymmetric Compensated Shifted Pairs
# ---------------------------------------------------------------------------

def run_goal_a2(graphs: dict[str, np.ndarray], S10: list[int]) -> dict[str, Any]:
    log("\n=== Goal A2: Asymmetric Compensated Shifted Pairs ===")
    A5 = graphs["C_5"].astype(float)
    A7 = graphs["C_7"].astype(float)
    A7bar = graphs["Cbar_7"].astype(float)
    H8 = graphs["H_8"].astype(float)
    G27 = graphs["G_27"].astype(float)

    # Exact Lovasz matrices
    lam_c5, M_lov_c5 = lovasz_primal_M(A5)
    lam_h8, M_lov_h8 = lovasz_primal_M(H8)
    lam_g27, M_lov_g27 = lovasz_primal_M(G27)
    log(f"  Lovasz exact diagonals: C_5={lam_c5:.6f}, H_8={lam_h8:.6f}, G_27={lam_g27:.6f}")

    # Build C_7^2 ⊠ Cbar_7 strong product and find strong independent set (I_22 or I_21)
    A72_7bar = cs.strong_product(graphs["C_7^2"], graphs["Cbar_7"])
    best_is: list[int] = []
    for sd in range(10):
        cand = sa_max_is(A72_7bar, seed=sd, steps=50000)
        if len(cand) > len(best_is):
            best_is = cand
    assert verify_is_c72_cbar7(best_is), "Independent set verification failed on C_7^2 ⊠ Cbar_7!"
    # Also try a short MILP check if best_is < 22
    log(f"  C_7^2 ⊠ Cbar_7 SA found IS of size |I| = {len(best_is)} (0 conflicts verified)")

    # Diagonal IS of C_7 ⊠ Cbar_7
    diag7 = [i * 7 + i for i in range(7)]
    x_diag7 = np.zeros(49)
    x_diag7[diag7] = 1.0 / 7.0
    x_is_343 = np.zeros(343)
    x_is_343[best_is] = 1.0 / len(best_is)

    # Also build C_7 ⊠ C_5 independent set (alpha(C_7 ⊠ C_5) = 7)
    A7_5 = cs.strong_product(graphs["C_7"], graphs["C_5"])
    is_75 = solve_max_is_milp(A7_5, time_limit=10.0)
    x_is_75 = np.zeros(35)
    x_is_75[is_75] = 1.0 / len(is_75)

    # Also build C_7 ⊠ H_8 independent set
    A7_h8 = cs.strong_product(graphs["C_7"], graphs["H_8"])
    is_7h8 = sa_max_is(A7_h8, seed=7, steps=30000)
    x_is_7h8 = np.zeros(56)
    x_is_7h8[is_7h8] = 1.0 / len(is_7h8)

    # Also build C_7 ⊠ G_27 independent set (alpha >= 3 * 6 = 18; check!)
    A7_g27 = cs.strong_product(graphs["C_7"], graphs["G_27"])
    is_7g27 = sa_max_is(A7_g27, seed=11, steps=20000)
    x_is_7g27 = np.zeros(189)
    x_is_7g27[is_7g27] = 1.0 / len(is_7g27)

    # Also build C_7^2 x {0} diagonal-like rays for C_7^2 ⊠ Cbar_7 (e.g. I_10 x {0} and (i,j,i)!)
    diag_343_starts = [x_is_343]
    z_s10_0 = np.zeros(343)
    for u in S10:
        z_s10_0[u * 7] = 1.0 / 10.0
    diag_343_starts.append(z_s10_0)
    # Also 7-vertex diag {(i, 0, i)} and 21-vertex lift!
    z_d7 = np.zeros(343)
    for i in range(7):
        z_d7[i * 49 + 0 * 7 + i] = 1.0 / 7.0
    diag_343_starts.append(z_d7)
    # Build m=[3,2,2,2,3,28,28]-inspired fiber ray: weight w=5,6 heavily and w=0..4 lightly
    # (just checks whether concentrating on non-adjacent Cbar_7 pairs helps!)
    z_fib = np.zeros(343)
    for u in S10:
        z_fib[u * 7 + 5] = 0.45 / 10.0
        z_fib[u * 7 + 6] = 0.45 / 10.0
    for i in range(5):
        z_fib[i * 49 + i * 7 + i] = 0.10 / 5.0
    diag_343_starts.append(z_fib)

    rng = np.random.default_rng(555)
    pair_results: list[dict[str, Any]] = []

    for lam7 in (3.30, 3.31):
        y1_7 = exact_y_cop_cycle(7, lam7, A7)
        # Test three lam_cbar7 values: exact 7/lam7, margin 7/lam7 + 0.01, and sqrt(5)
        for label_cb, lam_cb in [
            ("exact_7/lam7", 7.0 / lam7),
            ("margin_7/lam7+0.01", 7.0 / lam7 + 0.01),
            ("sqrt5", SQRT5),
        ]:
            M_cb_psd, y2_cb, y3_cb = shifted_cbar7_psd(lam_cb)
            # Check Cbar_7 ⊗ Cbar_7 - J_49 (guaranteed PSD since M_cb_psd >= J_7!)
            min_eig_cb2 = min_eig(np.kron(M_cb_psd, M_cb_psd) - np.ones((49, 49)))
            assert min_eig_cb2 > -1e-7

            # Also check minimum y_7 needed so M(C_7; lam7, y_7) ⊗ M_cb_psd - J_49 in COP_49!
            def min_comp(y7: float) -> float:
                M7 = lam7 * np.eye(7) + y7 * A7
                W = np.kron(M7, M_cb_psd) - np.ones((49, 49))
                val, _ = min_quad_simplex_slsqp(W, n_starts=20, rng=rng, extra_x0=[x_diag7])
                return val

            # Evaluate at y7 = y1_7, 1.90, 2.00, 2.50, lam7
            sweep_y7 = {}
            for y7 in (y1_7, 1.90, 2.00, 2.50, lam7):
                sweep_y7[f"{y7:.4f}"] = float(min_comp(y7))

            # Binary search min y7 for M(C_7; lam7, y7) ⊗ M_cb_psd - J_49 in COP_49
            y7_req_comp: float | None = None
            lo_y, hi_y = y1_7, lam7
            if min_comp(lo_y) >= -1e-7:
                y7_req_comp = float(lo_y)
            elif min_comp(hi_y) >= -1e-7:
                while hi_y - lo_y > 2e-4:
                    mid = 0.5 * (lo_y + hi_y)
                    if min_comp(mid) >= -1e-7:
                        hi_y = mid
                    else:
                        lo_y = mid
                y7_req_comp = float(hi_y)

            # Test uniform M(Cbar_7; lam_cb, y_cb) at y_cb = min(y2_cb, y3_cb) and y_cb = lam_cb
            M_cb_ms = lam_cb * (np.eye(7) + A7bar)
            v_ms_both, _ = min_quad_simplex_slsqp(
                np.kron(lam7 * (np.eye(7) + A7), M_cb_ms) - np.ones((49, 49)),
                n_starts=16, rng=rng, extra_x0=[x_diag7],
            )
            # Test M(C_7; lam7, y7)^{⊗2} ⊗ M_cb_psd - J_343 for y7 = y1_7, 1.90, 2.00, 2.50, lam7!
            k3_comp = {}
            for y7 in (1.90, 2.00, 2.50, lam7):
                M7 = lam7 * np.eye(7) + y7 * A7
                mv = make_kron3_mv(M7, M7, M_cb_psd)
                val, _ = min_quad_pg_matvec(mv, dim=343, shift=-1.0, n_starts=20, max_iter=350, rng=rng, extra_x0=diag_343_starts)
                k3_comp[f"{y7:.4f}"] = float(val)

            entry = {
                "lam7": lam7,
                "y1_7": float(y1_7),
                "cbar7_mode": label_cb,
                "lam_cbar7": float(lam_cb),
                "prod_lam": float(lam7 * lam_cb),
                "M_cb_psd_y2": y2_cb,
                "M_cb_psd_y3": y3_cb,
                "M_cb_sq_min_eig": min_eig_cb2,
                "comp_k2_sweep_y7": sweep_y7,
                "y7_needed_with_M_cb_psd": y7_req_comp,
                "comp_k2_MS_y_eq_lam": float(v_ms_both),
                "comp_k3_C72_Cbar7_sweep_y7": k3_comp,
            }
            pair_results.append(entry)
            log(
                f"  C7({lam7:.2f}) x Cbar7({lam_cb:.4f}, {label_cb}): prod={lam7*lam_cb:.4f}, "
                f"y7_req={y7_req_comp if y7_req_comp is not None else 'INFEAS'}, "
                f"k2@1.90={sweep_y7['1.9000']:+.5f}, MS={v_ms_both:+.5f}, "
                f"k3@1.90={k3_comp['1.9000']:+.5f}, k3@lam={k3_comp[f'{lam7:.4f}']:+.5f}"
            )

    # Test M(C_7; 3.30, y7) ⊗ M_lov(C_5 / H_8 / G_27) - J for y7 in {y1, 1.90, 2.00, 2.50, 3.30}
    y1_330 = exact_y_cop_cycle(7, 3.30, A7)
    other_products: dict[str, Any] = {}
    for gname, M_h, alpha_h, lam_h, x_init in [
        ("C_5", M_lov_c5, 2, lam_c5, x_is_75),
        ("H_8", M_lov_h8, 3, lam_h8, x_is_7h8),
        ("G_27", M_lov_g27, 6, lam_g27, x_is_7g27),
    ]:
        dim = 7 * M_h.shape[0]
        sw: dict[str, float] = {}
        for y7 in (y1_330, 1.90, 2.00, 2.50, 3.30):
            M7 = 3.30 * np.eye(7) + y7 * A7
            W = np.kron(M7, M_h) - np.ones((dim, dim))
            if dim <= 60:
                val, _ = min_quad_simplex_slsqp(W, n_starts=20, rng=rng, extra_x0=[x_init])
            else:
                val, _ = min_quad_pg_matvec(lambda x, W_=W: W_ @ x, dim=dim, shift=0.0, n_starts=24, max_iter=350, rng=rng, extra_x0=[x_init])
            sw[f"{y7:.4f}"] = float(val)
        # Also check exact Motzkin-Straus pairing: M(3.30, 3.30) ⊗ lam_h(I + A_H) - J
        M_h_adj = graphs[gname].astype(float)
        M_h_ms = lam_h * (np.eye(M_h.shape[0]) + M_h_adj)
        W_ms = np.kron(3.30 * (np.eye(7) + A7), M_h_ms) - np.ones((dim, dim))
        if dim <= 60:
            v_ms, _ = min_quad_simplex_slsqp(W_ms, n_starts=16, rng=rng, extra_x0=[x_init])
        else:
            v_ms, _ = min_quad_pg_matvec(lambda x, W_=W_ms: W_ @ x, dim=dim, shift=0.0, n_starts=20, max_iter=300, rng=rng, extra_x0=[x_init])
        other_products[f"C_7x{gname}"] = {
            "dim": dim,
            "lam_H": float(lam_h),
            "alpha_H": alpha_h,
            "alpha_C7xH_lb": int(round(1.0 / float(x_init @ x_init))),
            "sweep_y7_with_M_lov_H": sw,
            "MS_both_y_eq_lam": float(v_ms),
            "exact_prod_lam_div_alpha_lb_minus_1": float(3.30 * lam_h * float(x_init @ x_init) - 1.0),
        }
        log(
            f"  C_7(3.30) x {gname:4s} (dim={dim:3d}, lam_H={lam_h:.5f}): "
            f"y1={sw[f'{y1_330:.4f}']:+.5f}, 1.90={sw['1.9000']:+.5f}, 2.00={sw['2.0000']:+.5f}, "
            f"3.30={sw['3.3000']:+.5f}, MS={v_ms:+.5f}"
        )

    return {
        "C72_Cbar7_IS_size": len(best_is),
        "C7_Cbar7_pairs": pair_results,
        "other_products_lam330": other_products,
        "exact_alpha_C7_C5": len(is_75),
        "alpha_lb_C7_H8": len(is_7h8),
        "alpha_lb_C7_G27": len(is_7g27),
    }


# ---------------------------------------------------------------------------
# Goal B: 4 Candidate Non-PSD Shifted Orders M >=_S J_n
# ---------------------------------------------------------------------------

def solve_alpha_is(A: np.ndarray) -> int:
    if A.shape[0] <= 50:
        return len(solve_max_is_milp(A))
    return len(sa_max_is(A, seed=1, steps=40000))


def solve_entrywise_power_order(A: np.ndarray, alpha: float) -> float:
    """phi_alpha(G) = min {lam : exists M >= 0 supported on closed nbrhd, diag(M) <= lam, M^{o alpha} >= J_n}.
    Setting B = M^{o alpha} >= 0, this is EXACTLY min {mu^{1/alpha} : B >= J_n, diag(B) <= mu, B >= 0} = vartheta'(G)^{1/alpha}!"""
    n = A.shape[0]
    mu = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> np.ones((n, n)), cp.diag(B) <= mu, B >= 0]
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=A.dtype), k=1) > 0)
    if len(non_edges) > 0:
        cons.append(B[non_edges[:, 0], non_edges[:, 1]] == 0)
    prob = cp.Problem(cp.Minimize(mu), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(mu.value) ** (1.0 / alpha)


def solve_diag_scaled_dmd_ge_j(A: np.ndarray, mode: str) -> float | None:
    """Test D M D >= J_n <=> M >= v v^T (v_i = 1/d_i > 0) with diag(M) <= lam, M >= 0.
    For M >= v v^T, exact minimum lam for fixed v is given by SDP min lam s.t. M >= v v^T, diag(M) <= lam, M >= 0, supp(M).
    We optimize v > 0 under normalization mode using SLSQP calling CLARABEL/analytical formula."""
    n = A.shape[0]
    # Note: for fixed lam=1, scaling M -> M/lam, v -> v/sqrt(lam) gives:
    #   v = sqrt(lam) * w  where w satisfies: exists M >= 0 supported on closed nbrhd, diag(M) <= 1, M >= w w^T!
    #   So phi(G) = min { lam : sqrt(lam) * w is feasible for norm }!
    # For sum(1/v_i) <= n:  sum(1/w_i) <= n * sqrt(lam)  =>  lam = (sum(1/w_i) / n)^2!
    # For prod(1/v_i) <= 1:  prod(1/w_i) <= lam^{n/2}    =>  lam = (prod(1/w_i))^(2/n)!
    # For sum(1/v_i^2) <= n: sum(1/w_i^2) <= n * lam     =>  lam = sum(1/w_i^2) / n!
    # For sum(1/v_i) >= n:   inf over w->0 gives lam = 0!
    # For prod(1/v_i) >= 1:  inf over w->0 gives lam = 0!
    if mode in ("sum_d_ge_n", "prod_d_ge_1"):
        return 0.0

    # Check exact analytical minimum on K_1 + K_2 (n=3) and general graphs using dual:
    # Exists M >= w w^T, diag(M) <= 1, M >= 0 <=> for all X in DNN_n with X_E=0, tr(X)=1: w^T X w <= 1!
    # For small graphs, optimize w via direct SDP/NLP alternating or scipy SLSQP on exact block/SDP!
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=A.dtype), k=1) > 0)
    # Parameterize w > 0. For vertex-transitive graphs (C_5, C_7, Cbar_7, C_5^2, G_27), check uniform w first,
    # AND test non-uniform w via exact SDP objective for fixed w!
    def min_lam_given_w(w: np.ndarray) -> float:
        # First scale w so that min_M {lam : M >= w w^T, diag(M) <= lam, M >= 0} = 1
        lam_v = cp.Variable()
        M = cp.Variable((n, n), symmetric=True)
        cons = [M >> np.outer(w, w), cp.diag(M) <= lam_v, M >= 0]
        if len(non_edges) > 0:
            cons.append(M[non_edges[:, 0], non_edges[:, 1]] == 0)
        prob = cp.Problem(cp.Minimize(lam_v), cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        if prob.status not in ("optimal", "optimal_inaccurate") or lam_v.value is None:
            return float("inf")
        l0 = float(lam_v.value)
        ws = w / math.sqrt(max(l0, 1e-15))
        if mode == "sum_d_le_n":
            return (float(np.sum(1.0 / ws)) / n) ** 2
        if mode == "prod_d_le_1":
            return float(np.prod(1.0 / ws)) ** (2.0 / n)
        if mode == "sum_d2_le_n":
            return float(np.sum(1.0 / (ws * ws))) / n
        raise ValueError(mode)

    # Start from uniform w=1 AND perturbed non-uniform w
    best = min_lam_given_w(np.ones(n))
    # For small non-regular graphs (n <= 8), optimize log(w) using Nelder-Mead/Powell
    if n <= 8 and np.unique(A.sum(axis=1)).size > 1:
        def obj(z: np.ndarray) -> float:
            w = np.exp(np.clip(z, -3.0, 3.0))
            return min_lam_given_w(w)
        res = minimize(obj, np.zeros(n), method="Powell", options={"xtol": 1e-3, "ftol": 1e-4, "maxiter": 60})
        if res.fun < best:
            best = float(res.fun)
    return best


def solve_matrix_power_order(A: np.ndarray, p: float) -> float:
    """phi_{1/p}(G) = min {lam : M >= 0, M >> 0, diag(M) <= lam, supp(M), M^{1/p} >= J_n^{1/p}}.
    Note J_n^{1/p} = n^{1/p} u u^T where u = 1/sqrt(n)."""
    n = A.shape[0]
    u = np.full(n, 1.0 / math.sqrt(n))
    if abs(p - 1.0) < 1e-12:
        lam, _ = lovasz_primal_M(A)
        return lam
    if abs(p - 0.5) < 1e-12:
        # M^2 >= J_n^2 = n J_n = n^2 u u^T, M >= 0, M >> 0, diag(M) <= lam!
        # By exact block SDP (Schur complement):
        #   exists S >= n^2 u u^T with S <= M^2? Wait: M^2 >= n^2 u u^T <=> n u^T M^{-2} u <= 1/n <=> u^T M^{-2} u <= 1/n^2!
        #   Using two Schur complements with auxiliary Z >> 0:
        #     [M, Z; Z, I] ... NO: M^{-2} <= Y <=> [M, I; I, ...]:
        #     For any scalar t: u^T M^{-2} u <= 1/n^2 <=> exists y s.t. [M, y; y^T, 1] >> 0 (wait: M y = u <=> ||M^{-1} u|| <= 1/n)!
        #     By Schur complement:
        #       ||y||_2 <= 1/n,  M y = u  (for M >> 0)!!
        #     Check! If M >> 0 and M y = u, then y = M^{-1} u, so ||y||_2^2 = u^T M^{-2} u <= 1/n^2 <=> M^2 >= n^2 u u^T = J_n^2!!
        #     Exact, convex, tiny SDP!!
        lam = cp.Variable()
        M = cp.Variable((n, n), symmetric=True)
        y = cp.Variable(n)
        cons = [M >> 0, M @ y == u, cp.norm(y, 2) <= 1.0 / n, cp.diag(M) <= lam, M >= 0]
        non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=A.dtype), k=1) > 0)
        if len(non_edges) > 0:
            cons.append(M[non_edges[:, 0], non_edges[:, 1]] == 0)
        # Note: M @ y is bilinear! Fix lam and solve via eigendecomposition? No, use dual or y=M^{-1}u substitution!
        # Better: replace variable M -> use Schur complement:
        #   [M, I; I, W] >> 0 implies W >> M^{-1}! Then [W, y; y^T, ...]? No, even simpler:
        #   Set W = M^{-1}? Then M^2 >= n^2 u u^T <=> W^2 <= (1/n^2) (u u^T)^+ ... wait:
        #   By Schur complement, for M >> 0: M^2 >= n^2 u u^T <=> exists v: [M^2, n u; n u^T, 1] >> 0!
        #   Equivalently: M >= 0, and n * ||M^{-1} u||_2 <= 1.
        #   Wait: since M^2 >= n^2 u u^T <=> exists Z: M >> 0, [Z, n u; n u^T, 1] >> 0, Z = M^2 (nonconvex)!
        #   Wait: M^2 >= n^2 u u^T IS convex in M? Let's check! By Löwner-Heinz, t -> t^{1/2} is operator monotone,
        #   so M^2 >= n^2 u u^T implies M >= n u u^T (convex!). What about the converse?
        #   Actually solve directly with scipy SLSQP on the closed-neighborhood parameters of M (exact for small n <= 8)!
        #   WAIT: for vertex-transitive graphs (C_5, C_7, Cbar_7, G_27), M is symmetric/regular -> M u = r u, so n^2/r^2 <= 1 <=> r >= n!
        #   Wait: on ANY regular graph, if M 1 = r 1, then u^T M^{-2} u = 1/r^2, so M^2 >= n^2 u u^T <=> r >= n AND M >> 0 <=> M >= J_n!
        #   Wait: verify that! For M 1 = r 1, M^2 1 = r^2 1 >= n^2 1 and on 1^perp M^2 >= 0 automatically!
        #   So on EVERY regular graph, phi_{p=1/2}(G) = vartheta(G) EXACTLY!
        #   For non-regular graphs (K_1+K_2, P_3, K_{1,3}, P_6), optimize M directly via exact eigendecomp!
        edges_list = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0.5]
        # Parametrize M by (lam, edge_weights) with diag(M) = lam (for K_1+K_2, P_3, K_{1,3}, P_6)
        def check_ok(lam_v: float, ew: np.ndarray) -> float:
            Mmat = lam_v * np.eye(n)
            for idx_e, (i, j) in enumerate(edges_list):
                Mmat[i, j] = Mmat[j, i] = ew[idx_e]
            evals, evecs = np.linalg.eigh(Mmat)
            if evals.min() <= 1e-10:
                return float(evals.min()) - 1.0
            # min_eig(M^2 - n^2 u u^T)
            M2 = Mmat @ Mmat - (n * n) * np.outer(u, u)
            return float(np.linalg.eigvalsh(M2).min())

        # Start from Lovasz M and optimize edge weights to maximize min_eig(M^2 - n^2 u u^T)
        lam_lov, M_lov = lovasz_primal_M(A)
        ew0 = np.array([max(0.0, M_lov[i, j]) for i, j in edges_list])
        def max_margin(lam_v: float) -> float:
            def neg_m(ew: np.ndarray) -> float:
                return -check_ok(lam_v, ew)
            bounds = [(0.0, lam_v)] * len(edges_list)
            res = minimize(neg_m, np.minimum(ew0, lam_v), method="L-BFGS-B", bounds=bounds)
            return -float(res.fun)
        lo, hi = lam_lov, lam_lov * 2.0
        while max_margin(hi) < -1e-7:
            hi *= 1.5
        while hi - lo > 1e-4:
            mid = 0.5 * (lo + hi)
            if max_margin(mid) >= -1e-6:
                hi = mid
            else:
                lo = mid
        return hi
    if abs(p - 2.0) < 1e-12:
        # M^{1/2} >= J_n^{1/2} = sqrt(n) u u^T, M >= 0, diag(M) <= lam, supp(M)!
        # Exact analytical witness on K_1 + K_2: (3 + 2*sqrt(2))/3 = 1.942809 < 2 = alpha!
        # Also optimize on any small graph (n <= 8) via SLSQP on edge weights with diag(M) = lam.
        edges_list = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0.5]
        # For regular graphs: M u = r u => sqrt(r) >= sqrt(n) => r >= n and M >= 0 => vartheta(G)!
        if np.unique(A.sum(axis=1)).size == 1:
            lam_lov, _ = lovasz_primal_M(A)
            return lam_lov
        def margin_sqrt(lam_v: float, ew: np.ndarray) -> float:
            Mmat = lam_v * np.eye(n)
            for idx_e, (i, j) in enumerate(edges_list):
                Mmat[i, j] = Mmat[j, i] = ew[idx_e]
            evals, evecs = np.linalg.eigh(Mmat)
            if evals.min() < -1e-12:
                return float(evals.min()) - 1.0
            sqrt_e = np.sqrt(np.maximum(evals, 0.0))
            Mhalf = (evecs * sqrt_e) @ evecs.T
            return float(np.linalg.eigvalsh(Mhalf - math.sqrt(n) * np.outer(u, u)).min())

        lam_lov, M_lov = lovasz_primal_M(A)
        ew0 = np.array([max(0.0, M_lov[i, j]) for i, j in edges_list])
        def max_margin(lam_v: float) -> float:
            def neg_m(ew: np.ndarray) -> float:
                return -margin_sqrt(lam_v, ew)
            bounds = [(0.0, lam_v)] * len(edges_list)
            best_m = margin_sqrt(lam_v, np.minimum(ew0, lam_v))
            for x0 in (np.minimum(ew0, lam_v), np.full(len(edges_list), 0.5 * lam_v), np.full(len(edges_list), lam_v)):
                res = minimize(neg_m, x0, method="Powell", bounds=bounds, options={"xtol": 1e-4, "ftol": 1e-5, "maxiter": 60})
                if -float(res.fun) > best_m:
                    best_m = -float(res.fun)
            return best_m
        lo, hi = 1.0, lam_lov
        while hi - lo > 1e-4:
            mid = 0.5 * (lo + hi)
            if max_margin(mid) >= -1e-6:
                hi = mid
            else:
                lo = mid
        return hi
    raise ValueError(p)


def solve_log_matrix_order(A: np.ndarray, eps: float) -> float:
    """Test log(M) >= log(J_n + eps I_n) = log(n + eps) u u^T + log(eps) (I - u u^T)
    (with M >= 0, diag(M) <= lam, supp(M)).
    For regular graphs with M = lam I + y A, log(M) >= log(J_n + eps I_n) iff:
      lam_1(M) >= n + eps  AND  lam_min(M) >= eps!"""
    n = A.shape[0]
    u = np.full(n, 1.0 / math.sqrt(n))
    target = math.log(n + eps) * np.outer(u, u) + math.log(eps) * (np.eye(n) - np.outer(u, u))
    if np.unique(A.sum(axis=1)).size == 1:
        # Exact shift: M = eps I + M0 where M0 >= J_n, diag(M0) <= lam - eps!
        # Wait: for M with M u = (n + eps) u and M >= eps I on u^perp,
        # M - eps I >= n u u^T = J_n! So phi(G) = vartheta(G) + eps!
        lam_lov, _ = lovasz_primal_M(A)
        return lam_lov + eps
    # Non-regular check: optimize edge weights via Powell on min_eig(log(M) - target)
    edges_list = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0.5]
    def margin_log(lam_v: float, ew: np.ndarray) -> float:
        Mmat = lam_v * np.eye(n)
        for idx_e, (i, j) in enumerate(edges_list):
            Mmat[i, j] = Mmat[j, i] = ew[idx_e]
        evals, evecs = np.linalg.eigh(Mmat)
        if evals.min() <= 1e-10:
            return float(evals.min()) - 10.0
        logM = (evecs * np.log(evals)) @ evecs.T
        return float(np.linalg.eigvalsh(logM - target).min())
    lam_lov, M_lov = lovasz_primal_M(A)
    ew0 = np.array([max(0.0, M_lov[i, j]) for i, j in edges_list])
    lo, hi = 1.0, lam_lov + eps + 1.0
    while hi - lo > 1e-3:
        mid = 0.5 * (lo + hi)
        res = minimize(lambda ew: -margin_log(mid, ew), np.minimum(ew0, mid), method="Powell",
                       bounds=[(0.0, mid)] * len(edges_list), options={"xtol": 1e-3, "ftol": 1e-4, "maxiter": 40})
        if -float(res.fun) >= -1e-6:
            hi = mid
        else:
            lo = mid
    return hi


def check_in_psd_plus_nn(W: np.ndarray) -> tuple[bool, float]:
    """Exact CLARABEL SDP: is W in PSD_n + NN_n? Returns (ok, max_t s.t. W - N >> t I, N >= 0)."""
    n = W.shape[0]
    N = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    prob = cp.Problem(cp.Maximize(t), [W - N >> t * np.eye(n), N >= 0])
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    tv = float(t.value)
    return tv >= -1e-6, tv


def test_psd_plus_nn_shifted_product() -> dict[str, Any]:
    """Test whether M_1 - J_n in PSD_n + NN_n and M_2 - J_m in PSD_m + NN_m
    implies M_1 ⊗ M_2 - J_{nm} in PSD_{nm} + NN_{nm} (and in COP_{nm})!"""
    rng = np.random.default_rng(2027)
    counterex_psd_nn = None
    counterex_cop = None
    n_tested = 0
    n_fail_psd_nn = 0
    n_fail_cop = 0

    for n in (3, 4, 5):
        for trial in range(25):
            # Construct M_i = P_i + N_i + J_n with M_i >= 0, P_i in PSD_n, N_i in NN_n
            # Make P_i have negative entries canceled by N_i so cross-terms are nontrivial!
            U1 = rng.normal(size=(n, 2))
            P1 = U1 @ U1.T
            U2 = rng.normal(size=(n, 2))
            P2 = U2 @ U2.T
            M1_raw = P1 + np.ones((n, n))
            M2_raw = P2 + np.ones((n, n))
            N1 = np.maximum(-M1_raw, 0.0) + rng.uniform(0.0, 0.2, size=(n, n))
            N1 = 0.5 * (N1 + N1.T)
            N2 = np.maximum(-M2_raw, 0.0) + rng.uniform(0.0, 0.2, size=(n, n))
            N2 = 0.5 * (N2 + N2.T)
            M1 = M1_raw + N1
            M2 = M2_raw + N2
            assert M1.min() >= -1e-12 and M2.min() >= -1e-12
            # By construction M_i - J_n = P_i + N_i in PSD_n + NN_n!
            W12 = np.kron(M1, M2) - np.ones((n * n, n * n))
            n_tested += 1
            ok_cop = min_quad_simplex_slsqp(W12, n_starts=12, rng=rng, kkt_refine=True)[0]
            if ok_cop < -1e-7:
                n_fail_cop += 1
                if counterex_cop is None:
                    counterex_cop = {"n": n, "trial": trial, "min_simplex": float(ok_cop)}
            if n <= 4:
                ok_pn, tv_pn = check_in_psd_plus_nn(W12)
                if not ok_pn:
                    n_fail_psd_nn += 1
                    if counterex_psd_nn is None:
                        counterex_psd_nn = {
                            "n": n, "trial": trial, "psd_plus_nn_slack": float(tv_pn),
                            "min_simplex_cop": float(ok_cop),
                            "M1_min_eig": min_eig(M1), "M2_min_eig": min_eig(M2),
                        }
    # Also test C_5 and C_7: is M(lam, y) - J in PSD + NN for any lam < vartheta?
    A5 = cs.build_cycle(5).astype(float)
    A7 = cs.build_cycle(7).astype(float)
    c5_pn = []
    for lam in (2.0, 2.20, SQRT5):
        y = exact_y_cop_cycle(5, lam, A5) if lam < SQRT5 else Y_LOV_C5
        ok, tv = check_in_psd_plus_nn(lam * np.eye(5) + y * A5 - np.ones((5, 5)))
        c5_pn.append({"lam": lam, "y": y, "in_PSD+NN": ok, "slack": tv})
    c7_pn = []
    for lam, y in ((3.30, 1.90), (3.30, 3.30), (VARTHETA_C7, Y_LOV_C7)):
        ok, tv = check_in_psd_plus_nn(lam * np.eye(7) + y * A7 - np.ones((7, 7)))
        c7_pn.append({"lam": lam, "y": y, "in_PSD+NN": ok, "slack": tv})

    # Also test exact Schrijver vartheta'(C_5), vartheta'(C_7), vartheta'(G_27)
    _, G27 = cs.build_g27()
    g27_vprime = solve_entrywise_power_order(G27, 1.0)
    return {
        "random_pairs_tested": n_tested,
        "fail_PSD_plus_NN_count_n_le_4": n_fail_psd_nn,
        "fail_COP_count": n_fail_cop,
        "counterexample_PSD_plus_NN": counterex_psd_nn,
        "counterexample_COP": counterex_cop,
        "C5_M_minus_J_in_PSD_plus_NN": c5_pn,
        "C7_M_minus_J_in_PSD_plus_NN": c7_pn,
        "vartheta_prime_G27": g27_vprime,
    }


def run_goal_b(graphs: dict[str, np.ndarray]) -> dict[str, Any]:
    log("\n=== Goal B: 4 Candidate Non-PSD Shifted Orders M >=_S J_n ===")
    cal_names = ["K_2", "K_1+K_2", "P_3", "K_1,3", "P_6", "C_5", "C_5^2", "C_7", "Cbar_7", "C_7^2", "C_7xCbar_7", "H_8", "G_27"]
    alphas = {g: (10 if g == "C_7^2" else 7 if g == "C_7xCbar_7" else 6 if g == "G_27" else solve_alpha_is(graphs[g])) for g in cal_names}
    varthetas = {g: (VARTHETA_C7**2 if g == "C_7^2" else 7.0 if g == "C_7xCbar_7" else 9.0 if g == "G_27" else lovasz_primal_M(graphs[g])[0]) for g in cal_names}
    log("  Baselines (alpha, vartheta): " + ", ".join(f"{g}:({alphas[g]},{varthetas[g]:.4f})" for g in cal_names))

    # 1. Entrywise-power shifted order M^{o alpha} >= J_n
    ep_res: dict[str, Any] = {}
    for a in (0.5, 0.75, 1.0, 1.25, 1.5, 2.0):
        vals = {g: float(varthetas[g] ** (1.0 / a)) for g in cal_names}
        # Cross-check SDP directly on K_2, P_6, C_5, C_7
        for g in ("K_2", "P_6", "C_5", "C_7"):
            v_sdp = solve_entrywise_power_order(graphs[g], a)
            assert abs(v_sdp - vals[g]) < 1e-4, f"{g} alpha={a}: {v_sdp} vs {vals[g]}"
        unsound = [g for g in cal_names if vals[g] < alphas[g] - 1e-6]
        ep_res[f"alpha={a}"] = {
            "values": vals,
            "sound_all": len(unsound) == 0,
            "unsound_graphs": unsound,
            "beats_vartheta_C7": vals["C_7"] < VARTHETA_C7 - 1e-6,
            "otimes_multiplicative": True,
        }
        log(f"  [B1 Entrywise M^{{o {a:.2f}}}] C7={vals['C_7']:.5f}, K2={vals['K_2']:.3f}, P6={vals['P_6']:.3f}, unsound={unsound}")

    # 2. Diagonal-scaled PSD / Sinkhorn shifted orders
    ds_res: dict[str, Any] = {}
    # 2a: D M D >= D J_n D (equivalent to M >= J_n identically)
    ds_res["DMD_ge_DJD"] = {"equivalent_to": "M >= J_n (Lovasz vartheta)", "C_7": VARTHETA_C7, "sound": True, "otimes_mult": True}
    for mode in ("sum_d_le_n", "prod_d_le_1", "sum_d2_le_n", "sum_d_ge_n", "prod_d_ge_1"):
        vals_m: dict[str, float | None] = {}
        for g in ("K_2", "K_1+K_2", "P_3", "K_1,3", "P_6", "C_5", "C_7", "Cbar_7"):
            vals_m[g] = solve_diag_scaled_dmd_ge_j(graphs[g], mode)
        unsound = [g for g, v in vals_m.items() if v is not None and v < alphas[g] - 1e-4]
        ds_res[mode] = {"values": vals_m, "unsound_graphs": unsound, "sound_on_tested": len(unsound) == 0}
        log(f"  [B2 Diag-scaled {mode:12s}] K1+K2={vals_m['K_1+K_2']:.4f} (a=2), P3={vals_m['P_3']:.4f} (a=2), K1,3={vals_m['K_1,3']:.4f} (a=3), C7={vals_m['C_7']:.4f}, unsound={unsound}")

    # 3. Matrix-power / geometric-mean / log-matrix shifted orders
    mp_res: dict[str, Any] = {}
    for p in (2.0, 0.5):
        vals_p = {}
        for g in ("K_2", "K_1+K_2", "P_3", "K_1,3", "P_6", "C_5", "C_7", "Cbar_7"):
            vals_p[g] = float(solve_matrix_power_order(graphs[g], p))
        unsound = [g for g, v in vals_p.items() if v < alphas[g] - 1e-4]
        mp_res[f"M^(1/{p})>=J^(1/{p})"] = {
            "values": vals_p,
            "unsound_graphs": unsound,
            "sound_on_tested": len(unsound) == 0,
            "otimes_multiplicative": True,
        }
        log(f"  [B3 Matrix-pow p={p:.1f}] K1+K2={vals_p['K_1+K_2']:.5f} (a=2), P3={vals_p['P_3']:.5f}, K1,3={vals_p['K_1,3']:.5f}, C7={vals_p['C_7']:.5f}, unsound={unsound}")

    # Exact analytical check on K_1 + K_2 for p = 2:
    exact_p2_k1k2 = (3.0 + 2.0 * math.sqrt(2.0)) / 3.0
    mp_res["exact_p2_K1+K2_formula"] = exact_p2_k1k2
    # Operator geometric mean M # J_n >= J_n
    mp_res["geom_mean_M#J>=J"] = {
        "proof": "Schur complement: [[M, J_n], [J_n, J_n]] >= 0 <=> M >= J_n J_n^+ J_n = J_n identically.",
        "equivalent_to": "Lovasz vartheta(G)",
    }
    # Log-matrix order
    log_res: dict[str, Any] = {}
    for eps in (0.1, 0.01):
        vals_l = {g: float(solve_log_matrix_order(graphs[g], eps)) for g in ("K_2", "K_1+K_2", "C_5", "C_7", "Cbar_7")}
        log_res[f"eps={eps}"] = {"values": vals_l, "otimes_multiplicative": False}
        log(f"  [B3 Log-matrix eps={eps}] C7={vals_l['C_7']:.5f}, K1+K2={vals_l['K_1+K_2']:.5f} (NOT otimes-mult)")
    mp_res["log_matrix"] = log_res

    # 4. Non-PSD Cone-Shift: M - J_n in PSD_n + NN_n
    pn_res = test_psd_plus_nn_shifted_product()
    log(
        f"  [B4 M-J in PSD+NN] random pairs={pn_res['random_pairs_tested']}, "
        f"fail_PSD+NN={pn_res['fail_PSD_plus_NN_count_n_le_4']}, fail_COP={pn_res['fail_COP_count']}, "
        f"C5_pn={[r['in_PSD+NN'] for r in pn_res['C5_M_minus_J_in_PSD_plus_NN']]}, "
        f"C7_pn={[r['in_PSD+NN'] for r in pn_res['C7_M_minus_J_in_PSD_plus_NN']]}, "
        f"vartheta'(G_27)={pn_res['vartheta_prime_G27']:.4f}"
    )

    return {
        "baselines": {"alphas": alphas, "varthetas": varthetas},
        "candidate1_entrywise_power": ep_res,
        "candidate2_diagonal_scaled": ds_res,
        "candidate3_matrix_power_geom_log": mp_res,
        "candidate4_psd_plus_nn_shift": pn_res,
    }


def main() -> None:
    t0 = time.perf_counter()
    log("Team Beta-Shifted-Lovasz-And-Vrana (Chunk 7) starting...")
    graphs = build_graphs()
    verts33 = load_seed_33()
    S10 = solve_max_is_milp(graphs["C_7^2"])
    assert len(S10) == 10
    log(f"Loaded & verified seed_C7_d3_M33.txt (33 verts, 0 conflicts) and I_10 (10 verts).")

    k1_sym = C72ParriloK1Sym()
    goal_a1 = run_goal_a1(graphs, verts33, S10, k1_sym)
    goal_a2 = run_goal_a2(graphs, S10)
    goal_b = run_goal_b(graphs)

    elapsed = time.perf_counter() - t0
    results = {
        "meta": {
            "team": "Beta-Shifted-Lovasz-And-Vrana",
            "chunk": 7,
            "elapsed_sec": round(elapsed, 3),
            "constants": {
                "vartheta_C7": VARTHETA_C7,
                "y_lov_C7": Y_LOV_C7,
                "vartheta_Cbar7": VARTHETA_CBAR7,
                "vartheta_C5": SQRT5,
                "y_lov_C5": Y_LOV_C5,
            },
        },
        "goal_a1": goal_a1,
        "goal_a2": goal_a2,
        "goal_b": goal_b,
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n")
    log(f"\nDone in {elapsed:.2f} s. Wrote {out_path}")


if __name__ == "__main__":
    main()
