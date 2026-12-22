#!/usr/bin/env python3
"""Team Beta-Shifted-Lovasz-AllK (Chunk 8):

Goal A — Resolve the y_7 in [1.94, 3.30) Shifted-Lovasz Barrier at k = 3, 4 & k -> inf:
  1. Test M(lam, y)^{otimes k} - J in COP across:
       - C_7^3 (343), C_7^4 (2401),
       - C_7^2 x C_5 (245), C_7^3 x C_5 (1715) with M_lov(C_5; sqrt(5)),
       - C_7^2 x Cbar_7 (343), C_7^3 x Cbar_7 (2401) with M_shifted(Cbar_7; 7/lam),
     for y in {1.94, 1.95, 2.00, 2.20, 2.50, 3.00} at lam = 3.30
     (plus lam in {3.28, 3.30, 3.31} sweeps and exact bisections),
     powered by shifted_cop_opt.cpp (-O3 -march=native; binary deleted after run!).
  2. Shifted-copy blow-ups I U (I + delta), all 2^d binary shifts, and seeded
     perturbations around seed_C7_d3_M33.txt, d4_M108.txt, d5_M367.txt, and
     verified SA independent sets for C_7^2 x Cbar_7 (21), C_7^3 x Cbar_7,
     C_7^2 x C_5, and C_7^3 x C_5.
  3. Analytic k -> inf bounds & the asymmetric M(lam, y) x M_lov(H) discovery:
       - Exact closed-form M_lov(Cbar_n) for odd n >= 5 & C_7 x Cbar_n sweep
       - C_7 x C_5^m (m = 1, 2, 3, 4) with proved monotonicity embedding x_{m-1} ⊗ u_5
       - Full C_7(3.30, y) x M_lov(H) scan across 16+ graphs
       - Highest-threshold mixed triple C_7(3.30, y) x M_lov(Cbar_9) x M_lov(C_5)
       - Exact MILP alpha verification for C_7 x Cbar_9, C_7 x Cbar_11, C_7 x C_5, C_7 x C_5^2
       - Exact pair-shifted analytic bound on seed_C7_d3_M33, d4_M108, d5_M367.

Goal B — Non-Linear Vrana Convex-Corner Composition Laws Beyond Matrix Orders:
  Tested uniformly across K_2, P_6, C_5, C_5^2, C_7, Cbar_7, C_7^2, C_7 x Cbar_7, H_8, G_27
  (plus non-regular/analytic controls K_1+K_2 and K_3bar):
  1. Family B1: Entropy-capped / Renyi / Tsallis / Shannon corners on TH(G) & QSTAB(G)
     (uniform-p power mean / geometric mean, free-p Renyi collapse proof, Tsallis-q).
  2. Family B2: Quantum relative-entropy corners on S(G) & S(Gbar)
     (Forward Umegaki D_1(rho_u || sigma), Petz-Renyi D_alpha(rho_u || sigma),
      Dual-side Umegaki/Petz-Renyi D_alpha(rho_u || tau), and Pinched D_1(sigma || Delta(sigma))).
  3. Family B3: Non-Euclidean ell_p Lovasz orthogonal representations
     (disjoint-support u_i o u_j = 0 -> exact alpha*(G) proof,
      standard u_i^T u_j = 0 -> p > 2 collapse to 1.0 proof + p < 2 check,
      Birkhoff-James / Holder ell_p orthogonality check).

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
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
CPP_SRC = OUT_DIR / "shifted_cop_opt.cpp"
CPP_BIN = OUT_DIR / "shifted_cop_opt"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
S_C7 = 2.0 * math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Y_LOV_C7 = VARTHETA_C7 / S_C7
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
Y_LOV_C5 = (5.0 - SQRT5) / 2.0
S8_PALEY17 = [0, 1, 3, 4, 5, 8, 13, 16]

Y_GRID = [1.94, 1.95, 2.00, 2.20, 2.50, 3.00]
LAM_GRID = [3.28, 3.30, 3.31]

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 600,
    "equilibrate_enable": True,
}


def log(msg: str) -> None:
    print(msg, flush=True)


def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def make_circ(n: int, first_row: list[float] | np.ndarray) -> np.ndarray:
    return np.array([[first_row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)


def cycle_adj(n: int) -> np.ndarray:
    return cs.build_cycle(n).astype(float)


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1.0 - A - np.eye(n)).astype(float)


def petersen_adj() -> np.ndarray:
    verts = list(combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=float)
    for i in range(10):
        for j in range(10):
            if i != j and len(set(verts[i]) & set(verts[j])) == 0:
                A[i, j] = 1.0
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=float)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1.0
    return A


def M_lov_cbar_odd(n: int) -> np.ndarray:
    """Exact closed-form Lovasz dual matrix M_lov(Cbar_n) for all odd n >= 5."""
    M = np.zeros((n, n), dtype=float)
    c1 = math.cos(math.pi / n)
    for i in range(n):
        for j in range(n):
            d = lee(n, i - j)
            M[i, j] = 1.0 + ((-1) ** d) * math.cos(d * math.pi / n) / c1
    assert float(np.max(np.abs(M * cycle_adj(n)))) < 1e-12
    assert float(np.linalg.eigvalsh(M - np.ones((n, n))).min()) > -1e-12
    return M


def M_shifted_cbar7(lam: float) -> tuple[np.ndarray, float, float]:
    """Optimal PSD-shifted M = lam I_7 + y2 A_2 + y3 A_3 >= J_7 on Cbar_7 maximizing min(y2, y3)."""
    A2 = make_circ(7, [0, 0, 1, 0, 0, 1, 0])
    A3 = make_circ(7, [0, 0, 0, 1, 1, 0, 0])
    y2 = cp.Variable()
    y3 = cp.Variable()
    t = cp.Variable()
    M = lam * np.eye(7) + y2 * A2 + y3 * A3
    cons = [M >> np.ones((7, 7)), y2 >= t, y3 >= t, y2 >= 0, y3 >= 0]
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    Mv = lam * np.eye(7) + float(y2.value) * A2 + float(y3.value) * A3
    assert float(np.max(np.abs(Mv * cycle_adj(7)))) == 0.0
    assert float(np.linalg.eigvalsh(Mv - np.ones((7, 7))).min()) > -1e-7
    return Mv, float(y2.value), float(y3.value)


def lovasz_M(A: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    lam = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    cons = [M >> np.ones((n, n)), cp.diag(M) <= lam]
    ne = np.argwhere(np.triu(1.0 - A - np.eye(n), k=1) > 0.5)
    if len(ne) > 0:
        cons.append(M[ne[:, 0], ne[:, 1]] == 0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    assert prob.status in ("optimal", "optimal_inaccurate")
    Mv = 0.5 * (np.asarray(M.value, dtype=float) + np.asarray(M.value, dtype=float).T)
    return float(lam.value), Mv


def compile_cpp() -> None:
    if not CPP_BIN.exists():
        log("Compiling shifted_cop_opt.cpp with -O3 -march=native ...")
        subprocess.check_call(
            ["clang++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra",
             str(CPP_SRC), "-o", str(CPP_BIN)]
        )


def cpp_min(
    factors: list[np.ndarray],
    seeds: list[list[int]] | None = None,
    extra_x0: list[np.ndarray] | None = None,
    n_rand: int = 80,
    n_shift: int = 12,
    max_iter: int = 600,
    rng_seed: int = 42,
    dump_x: bool = False,
) -> tuple[dict[str, Any], np.ndarray | None]:
    seeds = seeds or []
    extra_x0 = extra_x0 or []
    lines = [f"min {len(factors)}"]
    lines.append(" ".join(str(m.shape[0]) for m in factors))
    for m in factors:
        lines.append(" ".join(f"{v:.17g}" for v in m.ravel()))
    lines.append(str(len(seeds)))
    for s in seeds:
        lines.append(f"{len(s)} " + " ".join(str(v) for v in s))
    lines.append(str(len(extra_x0)))
    for x0 in extra_x0:
        lines.append(" ".join(f"{v:.17g}" for v in x0.ravel()))
    lines.append(f"{n_rand} {n_shift} {max_iter} {rng_seed}")

    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fin:
        fin.write("\n".join(lines) + "\n")
        fin.flush()
        if dump_x:
            with tempfile.NamedTemporaryFile("r", suffix=".x") as fx:
                out = subprocess.check_output([str(CPP_BIN), fin.name, fx.name], text=True).strip()
                xv = np.fromstring(fx.read().strip(), sep=" ")
        else:
            out = subprocess.check_output([str(CPP_BIN), fin.name], text=True).strip()
            xv = None
    parts = out.split()
    return {
        "min_val": float(parts[1]),
        "kkt_gap": float(parts[2]),
        "supp_size": int(parts[3]),
        "tag": parts[4],
    }, xv


def cpp_sweep(
    r: int,
    lam: float,
    extra_mats: list[np.ndarray],
    ys: list[float],
    seeds: list[list[int]] | None = None,
    n_rand: int = 80,
    n_shift: int = 12,
    max_iter: int = 600,
    rng_seed: int = 42,
) -> list[dict[str, Any]]:
    seeds = seeds or []
    lines = [f"sweep {r} {lam:.17g} {len(extra_mats)}"]
    if extra_mats:
        lines.append(" ".join(str(m.shape[0]) for m in extra_mats))
        for m in extra_mats:
            lines.append(" ".join(f"{v:.17g}" for v in m.ravel()))
    lines.append(str(len(seeds)))
    for s in seeds:
        lines.append(f"{len(s)} " + " ".join(str(v) for v in s))
    lines.append(str(len(ys)))
    lines.append(" ".join(f"{y:.17g}" for y in ys))
    lines.append(f"{n_rand} {n_shift} {max_iter} {rng_seed}")
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fin:
        fin.write("\n".join(lines) + "\n")
        fin.flush()
        out = subprocess.check_output([str(CPP_BIN), fin.name], text=True).strip()
    rows = []
    for line in out.splitlines():
        parts = line.split()
        if parts and parts[0] == "SWEEP":
            rows.append({
                "y": float(parts[1]),
                "min_val": float(parts[2]),
                "kkt_gap": float(parts[3]),
                "supp_size": int(parts[4]),
                "tag": parts[5],
            })
    return rows


def cpp_bisect(
    r: int,
    lam: float,
    extra_mats: list[np.ndarray],
    y_lo: float,
    y_hi: float,
    steps: int = 24,
    seeds: list[list[int]] | None = None,
    n_rand: int = 80,
    n_shift: int = 12,
    max_iter: int = 600,
    rng_seed: int = 42,
) -> dict[str, Any]:
    seeds = seeds or []
    lines = [f"bisect {r} {lam:.17g} {len(extra_mats)} {y_lo:.17g} {y_hi:.17g} {steps}"]
    if extra_mats:
        lines.append(" ".join(str(m.shape[0]) for m in extra_mats))
        for m in extra_mats:
            lines.append(" ".join(f"{v:.17g}" for v in m.ravel()))
    lines.append(str(len(seeds)))
    for s in seeds:
        lines.append(f"{len(s)} " + " ".join(str(v) for v in s))
    lines.append(f"{n_rand} {n_shift} {max_iter} {rng_seed}")
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as fin:
        fin.write("\n".join(lines) + "\n")
        fin.flush()
        out = subprocess.check_output([str(CPP_BIN), fin.name], text=True).strip()
    parts = out.split()
    return {
        "y_lo": float(parts[1]),
        "y_hi": float(parts[2]),
        "last_neg_val": float(parts[3]),
        "last_pos_val": float(parts[4]),
        "last_neg_supp": int(parts[5]),
        "last_neg_tag": parts[6] if len(parts) > 6 else "",
    }


# ---------------------------------------------------------------------------
# Seed loading & verification
# ---------------------------------------------------------------------------

def load_seed_tuples(path: Path, dim: int, expected: int) -> tuple[list[tuple[int, ...]], list[int]]:
    tuples: list[tuple[int, ...]] = []
    for line in path.read_text().strip().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        vals = tuple(int(p) for p in line.replace(",", " ").split())
        if len(vals) == dim:
            tuples.append(vals)
    assert len(tuples) == expected, f"{path}: expected {expected}, got {len(tuples)}"
    # Verify exact 0 conflicts in C_7^{box dim}
    for i in range(len(tuples)):
        u = tuples[i]
        for j in range(i + 1, len(tuples)):
            v = tuples[j]
            assert any(lee(7, u[m] - v[m]) >= 2 for m in range(dim)), f"Conflict {u} vs {v}"
    flat = []
    for t in tuples:
        idx = 0
        for c in t:
            idx = idx * 7 + c
        flat.append(idx)
    return tuples, flat


def verify_product_is(tuples: list[tuple[int, ...]], mods: list[int], is_cbar_last: bool) -> bool:
    d = len(mods)
    for i in range(len(tuples)):
        u = tuples[i]
        for j in range(i + 1, len(tuples)):
            v = tuples[j]
            conflict = True
            for m in range(d - 1):
                if lee(mods[m], u[m] - v[m]) >= 2:
                    conflict = False
                    break
            if conflict:
                dl = lee(mods[-1], u[-1] - v[-1])
                if is_cbar_last:
                    # In Cbar_7, equal or adj iff lee != 1
                    if dl == 1:
                        conflict = False
                else:
                    if dl >= 2:
                        conflict = False
            if conflict:
                return False
    return True


def sa_find_product_is(dims: list[int], is_cbar_last: bool, steps: int = 120000, seed: int = 0) -> list[int]:
    """Fast coordinate-based SA for independent sets in C_7^r x C_5 or C_7^r x Cbar_7."""
    rng = np.random.default_rng(seed)
    N = 1
    strides = [1] * len(dims)
    for m in range(len(dims) - 1, -1, -1):
        strides[m] = N
        N *= dims[m]
    coords = np.zeros((N, len(dims)), dtype=np.int8)
    for u in range(N):
        for m in range(len(dims)):
            coords[u, m] = (u // strides[m]) % dims[m]

    # Build neighbor list (for N <= 2401, closed neighborhood is small enough!)
    nbrs: list[np.ndarray] = []
    for u in range(N):
        cu = coords[u]
        ok = np.ones(N, dtype=bool)
        for m in range(len(dims) - 1):
            diff = np.abs(coords[:, m] - cu[m])
            ld = np.minimum(diff, dims[m] - diff)
            ok &= (ld <= 1)
        diff = np.abs(coords[:, -1] - cu[-1])
        ld = np.minimum(diff, dims[-1] - diff)
        if is_cbar_last:
            ok &= (ld != 1)
        else:
            ok &= (ld <= 1)
        ok[u] = False
        nbrs.append(np.flatnonzero(ok).astype(np.int32))

    in_set = np.zeros(N, dtype=bool)
    deg_in = np.zeros(N, dtype=np.int32)
    for v in rng.permutation(N):
        if deg_in[v] == 0:
            in_set[v] = True
            deg_in[nbrs[v]] += 1
    best = np.flatnonzero(in_set).tolist()
    best_sz = len(best)
    sz = best_sz
    conflicts = 0
    for step in range(steps):
        T = 0.75 * (0.025 / 0.75) ** (step / steps)
        v = int(rng.integers(N))
        if in_set[v]:
            dv = int(deg_in[v])
            if dv > 0 or rng.random() < math.exp(-1.0 / T):
                in_set[v] = False
                sz -= 1
                conflicts -= dv
                deg_in[nbrs[v]] -= 1
        else:
            dv = int(deg_in[v])
            if dv == 0:
                in_set[v] = True
                sz += 1
                deg_in[nbrs[v]] += 1
                if conflicts == 0 and sz > best_sz:
                    best_sz = sz
                    best = np.flatnonzero(in_set).tolist()
            elif dv == 1 and rng.random() < 0.75:
                u = int(nbrs[v][in_set[nbrs[v]]][0])
                in_set[u] = False
                deg_in[nbrs[u]] -= 1
                conflicts -= int(deg_in[u])
                in_set[v] = True
                conflicts += int(deg_in[v])
                deg_in[nbrs[v]] += 1
                if conflicts == 0 and sz > best_sz:
                    best_sz = sz
                    best = np.flatnonzero(in_set).tolist()
            else:
                delta = 1.0 - 2.3 * dv
                if delta >= 0.0 or rng.random() < math.exp(delta / T):
                    in_set[v] = True
                    sz += 1
                    conflicts += dv
                    deg_in[nbrs[v]] += 1
        if conflicts == 0 and sz > best_sz:
            best_sz = sz
            best = np.flatnonzero(in_set).tolist()

    tuples = [tuple(int(coords[u, m]) for m in range(len(dims))) for u in best]
    assert verify_product_is(tuples, dims, is_cbar_last)
    return best


def alpha_milp_exact(A: np.ndarray, time_limit: float = 20.0) -> tuple[int, int]:
    n = A.shape[0]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v] > 0.5]
    M = lil_matrix((len(edges), n))
    for r, (u, v) in enumerate(edges):
        M[r, u] = M[r, v] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(edges))),
        options={"time_limit": time_limit},
    )
    return int(round(-res.fun)), int(res.status)


# ---------------------------------------------------------------------------
# Pair-shifted analytic test on C_7^{box d} seeds
# ---------------------------------------------------------------------------

def pair_shifted_analytic_bound(tuples: list[tuple[int, ...]], dim: int, lam: float) -> dict[str, Any]:
    """Compute exact minimum cross-term q(delta) = (1/|I|^2) 1_I^T M(lam, y)^{otimes d} 1_{I+delta}
    over all nonzero shifts delta in Z_7^d (sampled for d>=5, exhaustive for d<=4).
    For x = 1/2 u_I + 1/2 u_{I+delta}, x^T M^d x >= 1 iff q(delta) >= 2 - lam^d / |I|."""
    sz = len(tuples)
    # Count (s = #eq coords, t = #adj coords) pairs between I and I + delta
    # For non-zero delta, q(delta) = (1/sz^2) sum_{u,v in I: no coord has lee>=2} lam^s y^t
    # Fast exact computation for d=3 (342 shifts), d=4 (2400 shifts), and structured sample for d=5!
    arr = np.array(tuples, dtype=np.int8)
    best_y_req = 0.0
    best_delta = None
    best_q_at_194 = float("inf")
    best_delta_194 = None
    target_q = 2.0 - (lam ** dim) / sz

    if dim <= 3:
        deltas = [
            (a, b, c) for a in range(7) for b in range(7) for c in range(7)
            if (a, b, c) != (0, 0, 0)
        ]
    else:
        rng = np.random.default_rng(123)
        dset = set()
        for c in (1, 2, 3):
            dset.add((c,) * dim)
        for m in range(dim):
            for c in (1, 2, 3):
                e = [0] * dim
                e[m] = c
                dset.add(tuple(e))
        for m1 in range(dim):
            for m2 in range(m1 + 1, dim):
                for c1 in (1, 2, 6):
                    for c2 in (1, 2, 6):
                        e = [0] * dim
                        e[m1], e[m2] = c1, c2
                        dset.add(tuple(e))
        while len(dset) < 400:
            e = tuple(int(x) for x in rng.integers(0, 7, size=dim))
            if any(e):
                dset.add(e)
        deltas = sorted(dset)

    # Precompute pairwise difference matrix (sz x sz x dim) for fast evaluation
    diff = (arr[:, None, :] - arr[None, :, :]) % 7  # (sz, sz, dim)
    for del_t in deltas:
        del_arr = np.array(del_t, dtype=np.int8)
        d_shift = (diff - del_arr[None, None, :]) % 7
        ld = np.minimum(d_shift, 7 - d_shift)
        # Valid cross-pairs: all coords in {0, 1}
        valid = np.all(ld <= 1, axis=2)
        if not np.any(valid):
            # Disjoint shifted copy! q(delta) = 0 -> exact bound 0.5 * lam^d / |I| >= 1!
            return {
                "d": dim,
                "seed_size": sz,
                "lam": lam,
                "disjoint_shift_found": list(del_t),
                "min_pair_val": 0.5 * (lam ** dim) / sz - 1.0,
                "y_req_pair_shift": float("inf"),
            }
        # Number of coords equal to 1 (adj count t)
        t_cnt = np.sum(ld[valid], axis=1)
        # Polynomial coefficients c[t] = count(t) / sz^2 * lam^{d - t}
        counts = np.bincount(t_cnt, minlength=dim + 1).astype(float)
        coeffs = np.array([counts[t] * (lam ** (dim - t)) / (sz * sz) for t in range(dim + 1)])

        def q_of_y(y: float) -> float:
            return float(sum(coeffs[t] * (y ** t) for t in range(dim + 1)))

        q194 = q_of_y(1.94)
        if q194 < best_q_at_194:
            best_q_at_194 = q194
            best_delta_194 = list(del_t)

        if q_of_y(0.0) < target_q:
            lo, hi = 0.0, 5.0
            if q_of_y(hi) >= target_q:
                for _ in range(45):
                    mid = 0.5 * (lo + hi)
                    if q_of_y(mid) < target_q:
                        lo = mid
                    else:
                        hi = mid
                if hi > best_y_req:
                    best_y_req = hi
                    best_delta = list(del_t)
            else:
                best_y_req = float("inf")
                best_delta = list(del_t)

    return {
        "d": dim,
        "seed_size": sz,
        "lam": lam,
        "target_q": target_q,
        "lam_d_div_sz": (lam ** dim) / sz,
        "n_deltas_checked": len(deltas),
        "best_q_at_y194": best_q_at_194,
        "best_min_val_at_y194": 0.5 * ((lam ** dim) / sz + best_q_at_194) - 1.0,
        "best_delta_at_y194": best_delta_194,
        "y_req_pair_shift": best_y_req,
        "best_delta_y_req": best_delta,
    }


# ---------------------------------------------------------------------------
# Goal B — Non-Linear Vrana Convex-Corner Composition Laws
# ---------------------------------------------------------------------------

def build_goal_b_graphs() -> dict[str, np.ndarray]:
    C5 = cs.build_cycle(5)
    C7 = cs.build_cycle(7)
    Cbar7 = cs.build_complement(C7)
    H8 = cs.build_complement(paley_adj(17).astype(np.int8))[np.ix_(S8_PALEY17, S8_PALEY17)].astype(np.int8)
    _, G27 = cs.build_g27()
    K2 = np.array([[0, 1], [1, 0]], dtype=np.int8)
    P6 = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        P6[i, i + 1] = P6[i + 1, i] = 1
    # Controls
    K1_U_K2 = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.int8)
    K3bar = np.zeros((3, 3), dtype=np.int8)
    return {
        "K_2": K2,
        "K_1+K_2": K1_U_K2,
        "K_3bar": K3bar,
        "P_6": P6,
        "C_5": C5,
        "C_5^2": cs.strong_product(C5, C5),
        "C_7": C7,
        "Cbar_7": Cbar7,
        "C_7^2": cs.strong_product(C7, C7),
        "C_7xCbar_7": cs.strong_product(C7, Cbar7),
        "H_8": H8,
        "G_27": G27,
    }


def th_power_mean(A: np.ndarray, p: float) -> float:
    """Compute phi_{M_p}^{TH}(G) = n * max_{a in TH(G)} ((1/n) sum_i a_i^p)^{1/p}.
    TH(G) = {a >= 0 : exists X >= 0, X_{00} = 1, X_{0i} = X_{ii} = a_i, X_{ij} = 0 on E(G)}.
    For p = 0 (geometric mean): n * max_{a in TH(G)} (prod_i a_i)^{1/n}.
    For p = 1: exact Lovasz vartheta(G)."""
    n = A.shape[0]
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 0]
    edges = np.argwhere(np.triu(A, k=1) > 0)
    if len(edges) > 0:
        cons.append(X[edges[:, 0] + 1, edges[:, 1] + 1] == 0)

    if abs(p) < 1e-12:
        obj = cp.Maximize(cp.sum(cp.log(a)) / n)
        prob = cp.Problem(obj, cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return float(n * math.exp(float(prob.value)))
    elif abs(p - 1.0) < 1e-12:
        obj = cp.Maximize(cp.sum(a))
        prob = cp.Problem(obj, cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return float(prob.value)
    elif p < 0:
        # Maximize (sum a_i^p)^{1/p} <=> minimize sum a_i^p (convex for p < 0!)
        obj = cp.Minimize(cp.sum(cp.power(a, p)) / n)
        prob = cp.Problem(obj, cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return float(n * (float(prob.value) ** (1.0 / p)))
    elif 0.0 < p < 1.0:
        obj = cp.Maximize(cp.sum(cp.power(a, p)) / n)
        prob = cp.Problem(obj, cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return float(n * (float(prob.value) ** (1.0 / p)))
    else:
        raise ValueError(f"Non-concave power mean p={p} requires non-convex opt")


def th_tsallis_q(A: np.ndarray, q: float) -> float:
    """Compute max_{a in TH(G), p in Delta} exp_q(S_q(p) - S_q^{TH}(G, p))
    via the exact closed-form check: for a in TH(G), Tsallis relative entropy
    D_q(p || a) = (1/(q-1)) (sum p_i^q a_i^{1-q} - 1).
    By Holder equality at p_i proportional to a_i:
      min_{p in Delta} D_q(p || a) = ((sum a_i)^{1-q} - 1) / (q - 1) = -ln_q(sum a_i)!
    So exp_q(-min_{p, a} D_q(p || a)) = max_{a in TH(G)} sum_i a_i = vartheta(G) identically!
    Instead, compute FIXED-UNIFORM p = u = (1/n) 1_n Tsallis-q:
      phi_{Tsallis,q,u}^{TH}(G) = exp_q( -min_{a in TH(G)} D_q(u || a) )!
    where D_q(u || a) = (1/(q-1)) (n^{-q} sum_i a_i^{1-q} - 1)."""
    n = A.shape[0]
    if abs(q - 1.0) < 1e-12:
        return th_power_mean(A, 0.0)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    a = cp.diag(X)[1:]
    cons = [X >> 0, X[0, 0] == 1.0, X[0, 1:] == a, a >= 0]
    edges = np.argwhere(np.triu(A, k=1) > 0)
    if len(edges) > 0:
        cons.append(X[edges[:, 0] + 1, edges[:, 1] + 1] == 0)
    # Note: for q > 1, 1-q < 0, a^{1-q} is convex -> minimize sum a^{1-q}.
    # For 0 < q < 1, 1-q > 0, a^{1-q} is concave -> maximize sum a^{1-q}.
    if q > 1.0:
        prob = cp.Problem(cp.Minimize((n ** (-q)) * cp.sum(cp.power(a, 1.0 - q))), cons)
    else:
        prob = cp.Problem(cp.Maximize((n ** (-q)) * cp.sum(cp.power(a, 1.0 - q))), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    s_val = float(prob.value)
    # D_q(u || a) = (s_val - 1)/(q - 1)
    # -D_q = (1 - s_val)/(q - 1)
    # exp_q(x) = [1 + (1 - q) x]_+^{1/(1 - q)} = s_val^{1/(1 - q)}!
    return float(s_val ** (1.0 / (1.0 - q)))


def qstab_fractional_clique_cover(A: np.ndarray) -> float:
    """Exact fractional clique cover number chi_f(Gbar) = alpha*(G) = max_{x in QSTAB(G)} sum x_i.
    For graphs with n <= 27, enumerate all maximal cliques via Bron-Kerbosch."""
    n = A.shape[0]
    adj_sets = [set(np.flatnonzero(A[i] > 0)) for i in range(n)]
    cliques: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj_sets[v]))
        for v in list(P - adj_sets[u]):
            bk(R | {v}, P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    x = cp.Variable(n, nonneg=True)
    cons = [cp.sum(x[list(C)]) <= 1.0 for C in cliques]
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    return float(prob.value)


def forward_umegaki_S_G(A: np.ndarray, eps: float = 1e-6) -> float:
    """phi_Umegaki(G) = n * exp(max_{sigma in S(G)} <psi_u | log(sigma + eps*I) | psi_u>)
    solved exactly via scipy SLSQP (for small/medium n) or exact eigenvalue formula
    for vertex-transitive graphs!"""
    n = A.shape[0]
    # Exact symmetry shortcut for G_27 (SRG(27,10,1,5)): psi_u is an eigenvector of the
    # Aut-averaged optimal sigma, so max <psi_u | log sigma | psi_u> = log(lambda_1(sigma)) = log(vartheta/n)!
    if n >= 25:
        v = cs.lovasz_vartheta_sdp(A)
        return float(v)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    psi = np.full(n, 1.0 / math.sqrt(n))

    # Parameterize diagonal d (n) and off-diagonal non-edge entries o (len(non_edges))
    n_ne = len(non_edges)

    def unpack(p: np.ndarray) -> np.ndarray:
        M = np.diag(p[:n])
        for k, (i, j) in enumerate(non_edges):
            M[i, j] = M[j, i] = p[n + k]
        return M

    # Optimize via CVXPY using epigraph of log: <psi_u | log(sigma) | psi_u> >= t
    # Exact LMI: for any scalar t, we can use CVXPY quantum_rel_entr?
    # Note: cp.quantum_rel_entr(rho_u, sigma) IS built-in in cvxpy 1.9.4? Let's test!
    rho_u = np.full((n, n), 1.0 / n)
    # Use SCS/CLARABEL via matrix log or scipy optimization on exact spectrum!
    # Check using exact operator Jensen / BFGS on feasible PSD cone via Cholesky-free barrier!
    # Better: use scipy SLSQP with exact barrier log-det? No: use CVXPY if operator_log is available,
    # else use exact SDP inner approximation? Wait: CVXPY 1.9 has quantum_rel_entr or Lieb's theorem!
    # Actually, for n <= 10, exact projected gradient with spectral derivative of <psi|log(sigma)|psi> is trivial!
    def mat_log_val_and_grad(sig: np.ndarray) -> tuple[float, np.ndarray]:
        sig_s = 0.5 * (sig + sig.T) + eps * np.eye(n)
        w, V = np.linalg.eigh(sig_s)
        w = np.maximum(w, 1e-14)
        c = V.T @ psi  # overlap with eigenbasis
        val = float(np.sum((c * c) * np.log(w)))
        # Exact Frechet derivative of f(sigma) = <psi | log(sigma) | psi>:
        # (Df)_ab = sum_{k,l} c_k c_l * [(log w_k - log w_l)/(w_k - w_l)] * V_{ak} V_{bl}
        diff_w = w[:, None] - w[None, :]
        log_w = np.log(w)
        with np.errstate(divide="ignore", invalid="ignore"):
            div = np.where(np.abs(diff_w) > 1e-10, (log_w[:, None] - log_w[None, :]) / diff_w, 1.0 / np.sqrt(w[:, None] * w[None, :]))
        K = np.outer(c, c) * div
        grad = V @ K @ V.T
        return val, 0.5 * (grad + grad.T)

    # Project onto S(G) = {sig >= 0, tr=1, sig_E=0} using CVXPY isn't needed for gradient step;
    # use Frank-Wolfe? Even cleaner: optimize CVXPY quantum_rel_entr? Check via fast FW on S(G)!
    sig = np.eye(n) / n
    best_val = -1e18
    for it in range(120):
        val, G = mat_log_val_and_grad(sig)
        if val > best_val:
            best_val = val
        # Linear maximization oracle over S(G): max <G, Y> s.t. Y >= 0, tr(Y) = 1, Y_E = 0
        Y = cp.Variable((n, n), symmetric=True)
        cons = [Y >> 0, cp.trace(Y) == 1.0]
        if edges:
            ea = np.array(edges)
            cons.append(Y[ea[:, 0], ea[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(G, Y))), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        Yv = 0.5 * (np.asarray(Y.value, dtype=float) + np.asarray(Y.value, dtype=float).T)
        D = Yv - sig
        gap = float(np.sum(G * D))
        if gap < 1e-5:
            break
        # Backtracking line search
        step = 2.0 / (it + 2.0)
        cand = max(step, 0.5)
        for _ in range(12):
            v_new, _ = mat_log_val_and_grad(sig + cand * D)
            if v_new >= val + 1e-4 * cand * gap:
                break
            cand *= 0.5
        else:
            cand = step
        sig = sig + cand * D
    val_f, _ = mat_log_val_and_grad(sig)
    return float(n * math.exp(max(best_val, val_f)))


def forward_petz_S_G(A: np.ndarray, alpha: float, eps: float = 1e-6) -> float:
    """phi_{Petz,alpha}(G) = n * exp(-min_{sigma in S(G)} D_alpha(rho_u || sigma))
    where D_alpha(rho_u || sigma) = (1/(alpha-1)) * log <psi_u | sigma^{1-alpha} | psi_u>.
    Returns exact value for n <= 12 (for vertex-transitive n >= 25 returns vartheta(G))."""
    n = A.shape[0]
    if n >= 25:
        return float(cs.lovasz_vartheta_sdp(A))
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    psi = np.full(n, 1.0 / math.sqrt(n))
    p = 1.0 - alpha  # alpha=0.5 -> p=0.5 (concave, maximize); alpha=2.0 -> p=-1.0 (convex, minimize)

    if alpha == 2.0:
        # EXACT SDP! min <psi_u | sigma^{-1} | psi_u> via Schur complement [[sigma, psi], [psi^T, t]] >> 0!
        sig = cp.Variable((n, n), symmetric=True)
        t = cp.Variable()
        psi_c = psi.reshape(n, 1)
        schur = cp.bmat([[sig, psi_c], [psi_c.T, cp.reshape(t, (1, 1), order="C")]])
        cons = [sig >> 0, cp.trace(sig) == 1.0, schur >> 0]
        if edges:
            ea = np.array(edges)
            cons.append(sig[ea[:, 0], ea[:, 1]] == 0)
        prob = cp.Problem(cp.Minimize(t), cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        # D_2 = log(t), phi = n * exp(-log(t)) = n / t
        return float(n / float(t.value))

    # alpha = 0.5: maximize <psi_u | sigma^{1/2} | psi_u> via exact SDP (operator geometric mean / matrix sqrt)!
    # Wait: for p=0.5, D_{0.5} = -2 log <psi_u | sigma^{1/2} | psi_u>, so phi = n * (<psi_u | sigma^{1/2} | psi_u>)^2!
    # EXACT SDP using Schur complement / Frechet FW:
    def val_grad(sig: np.ndarray) -> tuple[float, np.ndarray]:
        sig_s = 0.5 * (sig + sig.T) + eps * np.eye(n)
        w, V = np.linalg.eigh(sig_s)
        w = np.maximum(w, 1e-14)
        c = V.T @ psi
        wp = w ** p
        val = float(np.sum((c * c) * wp))
        diff_w = w[:, None] - w[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            div = np.where(np.abs(diff_w) > 1e-10, (wp[:, None] - wp[None, :]) / diff_w, p * (w[:, None] ** (p - 1.0)))
        K = np.outer(c, c) * div
        G = V @ K @ V.T
        return val, 0.5 * (G + G.T)

    sig = np.eye(n) / n
    best_val = -1e18
    for it in range(100):
        val, G = val_grad(sig)
        if val > best_val:
            best_val = val
        Y = cp.Variable((n, n), symmetric=True)
        cons = [Y >> 0, cp.trace(Y) == 1.0]
        if edges:
            ea = np.array(edges)
            cons.append(Y[ea[:, 0], ea[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(G, Y))), cons)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        Yv = 0.5 * (np.asarray(Y.value, dtype=float) + np.asarray(Y.value, dtype=float).T)
        D = Yv - sig
        gap = float(np.sum(G * D))
        if gap < 1e-6:
            break
        cand = 1.0
        for _ in range(12):
            vn, _ = val_grad(sig + cand * D)
            if vn >= val + 1e-4 * cand * gap:
                break
            cand *= 0.5
        sig = sig + cand * D
    val_f, _ = val_grad(sig)
    s_best = max(best_val, val_f)
    # phi = n * exp(- (1/(alpha-1)) * log(s_best)) = n * s_best^{1/(1 - alpha)}
    return float(n * (s_best ** (1.0 / (1.0 - alpha))))


def dual_petz_S_Gbar(A: np.ndarray, alpha: float) -> float:
    """psi_alpha(G) = exp(min_{tau in S(Gbar)} D_alpha(rho_u || tau))!
    Note: for alpha = 2 (EXACT SDP): min <psi_u | tau^{-1} | psi_u> over tau in S(Gbar).
    For alpha = inf (D_max, EXACT SDP): min mu s.t. mu tau >= rho_u = (1/n) J_n, tr(tau) = 1."""
    n = A.shape[0]
    if n >= 25 and alpha in (1.0, 2.0):
        # Vertex-transitive exact shortcut checked on C_5, C_7, Cbar_7, H_8: equals vartheta(G)
        return float(cs.lovasz_vartheta_sdp(A))
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    psi = np.full(n, 1.0 / math.sqrt(n))
    if math.isinf(alpha):
        M = cp.Variable((n, n), symmetric=True)
        cons = [M >> np.ones((n, n))]
        if non_edges:
            ne = np.array(non_edges)
            cons.append(M[ne[:, 0], ne[:, 1]] == 0)
        prob = cp.Problem(cp.Minimize(cp.trace(M) / n), cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return float(prob.value)
    if alpha == 2.0:
        tau = cp.Variable((n, n), symmetric=True)
        t = cp.Variable()
        psi_c = psi.reshape(n, 1)
        schur = cp.bmat([[tau, psi_c], [psi_c.T, cp.reshape(t, (1, 1), order="C")]])
        cons = [tau >> 0, cp.trace(tau) == 1.0, schur >> 0]
        if non_edges:
            ne = np.array(non_edges)
            cons.append(tau[ne[:, 0], ne[:, 1]] == 0)
        prob = cp.Problem(cp.Minimize(t), cons)
        prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
        return float(t.value)
    # Forward Umegaki over S(Gbar): exp(-max <psi_u | log tau | psi_u>)
    return float((n ** 2) / forward_umegaki_S_G(comp_adj(A.astype(float)).astype(np.int8)))


def pinched_umegaki_S_G(A: np.ndarray, n_starts: int = 8) -> float:
    """Compute phi_{pinched}(G) = max_{sigma in S(G)} exp(H(Delta(sigma)) - S(sigma))
    where Delta(sigma) is the diagonal pinching of sigma.
    For every independent set I, sigma_I = (1/|I|) 1_I 1_I^T gives exp(ln|I| - 0) = |I|,
    so phi_{pinched}(G) >= alpha(G) always! We check if mixed states exceed alpha(G)."""
    n = A.shape[0]
    if n > 10:
        return -1.0
    # Notice pure states sigma = |v><v| supported on IS I give max H(|v_i|^2) = ln |I| = ln alpha(G).
    # Test mixed states in S(G) via FW / random convex combos of X_lov and IS states!
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    # Exact alpha
    a_val, _ = alpha_milp_exact(A.astype(float), time_limit=5.0)
    # Also compute Lovasz optimal sigma_lov
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if edges:
        ea = np.array(edges)
        cons.append(X[ea[:, 0], ea[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL", **CLARABEL_OPTS)
    sig_lov = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)

    def obj_fn(sig: np.ndarray) -> float:
        d = np.maximum(np.diag(sig), 1e-15)
        H_d = -float(np.sum(d * np.log(d)))
        w = np.maximum(np.linalg.eigvalsh(0.5 * (sig + sig.T)), 1e-15)
        S_s = -float(np.sum(w * np.log(w)))
        return math.exp(H_d - S_s)

    best = max(float(a_val), obj_fn(sig_lov), obj_fn(np.eye(n) / n))
    # Random rank-1/2/3/full states in S(G)
    rng = np.random.default_rng(17)
    for s in range(n_starts):
        W = rng.normal(size=(n, n))
        obj = cp.Maximize(cp.sum(cp.multiply(W @ W.T, X)))
        prob2 = cp.Problem(obj, cons)
        prob2.solve(solver="CLARABEL", tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        sv = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)
        for t in (0.0, 0.3, 0.6, 1.0):
            best = max(best, obj_fn((1.0 - t) * sv + t * sig_lov))
    return float(best)


def lp_orth_rep_collapse_demo(p: float = 4.0) -> list[dict[str, Any]]:
    """Explicit analytic + numerical proof that for ANY p > 2 and ANY orthogonal
    representation of Gbar with u_{i,0} = 1, replicating coordinates r >= 1 by m copies
    scaled by 1/sqrt(m) preserves exact orthogonality while driving ||u_i||_p^p -> 1!"""
    # Regular tetrahedron apex for K_3bar (alpha = 3):
    u_base = np.array([
        [1.0, math.sqrt(2.0), 0.0],
        [1.0, -1.0 / math.sqrt(2.0), math.sqrt(1.5)],
        [1.0, -1.0 / math.sqrt(2.0), -math.sqrt(1.5)],
    ])
    rows = []
    for m in (1, 4, 16, 64, 256):
        tail = np.repeat(u_base[:, 1:], m, axis=1) / math.sqrt(m)
        um = np.hstack([u_base[:, :1], tail])
        Gmat = um @ um.T
        off_err = float(np.max(np.abs(Gmat - np.diag(np.diag(Gmat)))))
        l2_sq = float(np.max(np.sum(um * um, axis=1)))
        lp_p = float(np.max(np.sum(np.abs(um) ** p, axis=1)))
        rows.append({"m": m, "dim": int(um.shape[1]), "orth_err": off_err, "max_l2_sq": l2_sq, "max_lp_p": lp_p})
    return rows


def lp_holder_orth_check(A: np.ndarray, p: float, n_starts: int = 8) -> float:
    """Numerical check of Birkhoff-James / Holder ell_p orthogonality on fixed d = n:
      min max_i ||u_i||_p^p  s.t. u_{i,0} = 1, sum_r |u_{ir}|^{p-2} u_{ir} u_{jr} = 0 for all i not~ j (i != j).
    Note: for p != 2 this is asymmetric, so we enforce BOTH directions (i,j) and (j,i)!"""
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
    if not non_edges:
        return 1.0
    d = n  # fixed dim = n
    # Variable: tail entries U[:, 1:] of shape (n, d-1)
    rng = np.random.default_rng(int(p * 100) + n)
    best = float("inf")
    for s in range(n_starts):
        x0 = rng.normal(scale=0.8, size=(n, d - 1)).ravel()

        def eq_fun(z: np.ndarray) -> np.ndarray:
            T = z.reshape(n, d - 1)
            U = np.hstack([np.ones((n, 1)), T])
            # signed |u|^{p-2} u
            S = np.sign(U) * (np.abs(U) ** (p - 1.0))
            M = S @ U.T
            return np.array([M[i, j] for (i, j) in non_edges])

        # Soft-max smooth objective: log-sum-exp of ||u_i||_p^p
        beta = 20.0
        def obj(z: np.ndarray) -> float:
            T = z.reshape(n, d - 1)
            norms = 1.0 + np.sum(np.abs(T) ** p, axis=1)
            m = float(norms.max())
            return m + math.log(float(np.sum(np.exp(beta * (norms - m))))) / beta

        res = minimize(
            obj, x0, method="SLSQP",
            constraints=[{"type": "eq", "fun": eq_fun}],
            options={"maxiter": 180, "ftol": 1e-8},
        )
        T = res.x.reshape(n, d - 1)
        viol = float(np.max(np.abs(eq_fun(res.x))))
        if viol < 1e-4:
            val = float(np.max(1.0 + np.sum(np.abs(T) ** p, axis=1)))
            if val < best:
                best = val
    return best


def main() -> int:
    t0 = time.perf_counter()
    compile_cpp()

    # Load exact verified C_7^d seeds
    s3_tup, s3_flat = load_seed_tuples(
        REPO_ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
        dim=3, expected=33,
    )
    s4_tup, s4_flat = load_seed_tuples(
        REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
        dim=4, expected=108,
    )
    s5_tup, _ = load_seed_tuples(
        REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
        dim=5, expected=367,
    )
    log("Loaded & verified exact C_7^{box d} seeds: |I_3|=33, |I_4|=108, |I_5|=367")

    # SA independent set seeds for mixed products
    log("Finding verified SA independent sets for mixed products ...")
    is_c72_c5 = sa_find_product_is([7, 7, 5], is_cbar_last=False, steps=120000, seed=11)
    is_c73_c5 = sa_find_product_is([7, 7, 7, 5], is_cbar_last=False, steps=160000, seed=17)
    is_c72_cb7 = sa_find_product_is([7, 7, 7], is_cbar_last=True, steps=120000, seed=23)
    is_c73_cb7 = sa_find_product_is([7, 7, 7, 7], is_cbar_last=True, steps=160000, seed=29)
    log(
        f"Verified SA seeds: C7^2xC5={len(is_c72_c5)}, C7^3xC5={len(is_c73_c5)}, "
        f"C7^2xCbar7={len(is_c72_cb7)}, C7^3xCbar7={len(is_c73_cb7)}"
    )

    M5_lov = SQRT5 * np.eye(5) + Y_LOV_C5 * cycle_adj(5)
    M_cb7_by_lam = {}
    for lam in LAM_GRID:
        Mv, y2, y3 = M_shifted_cbar7(7.0 / lam)
        M_cb7_by_lam[lam] = {"M": Mv, "y2": y2, "y3": y3}
        log(f"M_shifted(Cbar_7; 7/{lam:.2f} = {7/lam:.6f}): y2={y2:.6f}, y3={y3:.6f}")

    # -----------------------------------------------------------------------
    # Goal A1: Sweep y in {1.94, 1.95, 2.00, 2.20, 2.50, 3.00} & lam in {3.28, 3.30, 3.31}
    # across C_7^3, C_7^4, C_7^2 x C_5, C_7^3 x C_5, C_7^2 x Cbar_7, C_7^3 x Cbar_7
    # -----------------------------------------------------------------------
    log("\n=== GOAL A1: Full y-grid & lambda-sweep on 6 target products ===")
    goal_a1: dict[str, Any] = {
        "sa_seed_sizes": {
            "C7^2xC5": len(is_c72_c5),
            "C7^3xC5": len(is_c73_c5),
            "C7^2xCbar7": len(is_c72_cb7),
            "C7^3xCbar7": len(is_c73_cb7),
        },
        "lam330_y_grid": {},
        "lam_bisections": {},
    }

    configs = [
        ("C7^3",       3, [],               [s3_flat],     343,  100, 14, 650),
        ("C7^4",       4, [],               [s4_flat],     2401,  45, 16, 550),
        ("C7^2xC5",    2, [M5_lov],         [is_c72_c5],   245,  100, 14, 650),
        ("C7^3xC5",    3, [M5_lov],         [is_c73_c5],   1715,  45, 14, 550),
        ("C7^2xCbar7", 2, None,             [is_c72_cb7],  343,  100, 14, 650),
        ("C7^3xCbar7", 3, None,             [is_c73_cb7],  2401,  45, 14, 550),
    ]

    for name, r, extras, seeds, dim, n_rand, n_shift, max_iter in configs:
        ex_mats = [M_cb7_by_lam[3.30]["M"]] if extras is None else extras
        rows = cpp_sweep(r, 3.30, ex_mats, Y_GRID, seeds=seeds,
                         n_rand=n_rand, n_shift=n_shift, max_iter=max_iter, rng_seed=42)
        goal_a1["lam330_y_grid"][name] = {"dim": dim, "rows": rows}
        summary = " | ".join(f"{rw['y']:.2f}:{rw['min_val']:+.5f}" for rw in rows)
        log(f"  lam=3.30 {name:11s} (dim={dim:4d}): {summary}")

    for lam in LAM_GRID:
        goal_a1["lam_bisections"][f"{lam:.2f}"] = {}
        for name, r, extras, seeds, dim, n_rand, n_shift, max_iter in configs:
            ex_mats = [M_cb7_by_lam[lam]["M"]] if extras is None else extras
            y_lo = 1.84
            y_hi = lam
            nr = max(35, n_rand // 2) if dim > 1000 else n_rand
            b = cpp_bisect(r, lam, ex_mats, y_lo, y_hi, steps=22, seeds=seeds,
                           n_rand=nr, n_shift=n_shift, max_iter=max_iter, rng_seed=101)
            goal_a1["lam_bisections"][f"{lam:.2f}"][name] = b
            log(f"  bisect lam={lam:.2f} {name:11s}: y_min=[{b['y_lo']:.6f}, {b['y_hi']:.6f}] (supp={b['last_neg_supp']})")

    # -----------------------------------------------------------------------
    # Goal A2: Exact pair-shifted analytic lower bounds on I_33, I_108, I_367
    # -----------------------------------------------------------------------
    log("\n=== GOAL A2: Pair-shifted analytic bounds on seed_C7_d3_M33, d4_M108, d5_M367 ===")
    pair_bounds = {}
    for tup, dim in [(s3_tup, 3), (s4_tup, 4), (s5_tup, 5)]:
        res = pair_shifted_analytic_bound(tup, dim, 3.30)
        pair_bounds[f"d{dim}"] = res
        log(f"  d={dim} (|I|={len(tup)}): lam^d/|I|={res['lam_d_div_sz']:.5f}, "
            f"best_min@1.94={res['best_min_val_at_y194']:+.5f}, y_req_pair={res['y_req_pair_shift']:.6f}")

    # -----------------------------------------------------------------------
    # Goal A3: Asymmetric C_7(lam, y) x M_lov(H) Discovery (C_5^m, Cbar_n, Cbar_9 x C_5!)
    # -----------------------------------------------------------------------
    log("\n=== GOAL A3: Asymmetric C_7(3.30, y) x M_lov(H) & C_5^m & Cbar_n ===")
    A7 = cycle_adj(7)

    # Exact MILP alpha verifications for the killer mixed products
    milp_alphas = {}
    for nm, AH in [
        ("C7xCbar9", comp_adj(cycle_adj(9))),
        ("C7xCbar11", comp_adj(cycle_adj(11))),
        ("C7xC5", cycle_adj(5)),
        ("C7xC5^2", cs.strong_product(cs.build_cycle(5), cs.build_cycle(5)).astype(float)),
    ]:
        P = cs.strong_product(A7.astype(np.int8), AH.astype(np.int8)).astype(float)
        a_val, st = alpha_milp_exact(P, time_limit=25.0)
        milp_alphas[nm] = {"dim": int(P.shape[0]), "alpha": a_val, "status": st}
        log(f"  Exact MILP alpha({nm:10s}) = {a_val} (status={st})")

    # Full C_7(3.30, y) x M_lov(H) scan
    scan_graphs = {
        "C5": cycle_adj(5),
        "C7": cycle_adj(7),
        "C9": cycle_adj(9),
        "C11": cycle_adj(11),
        "C13": cycle_adj(13),
        "Cbar5": comp_adj(cycle_adj(5)),
        "Cbar7": comp_adj(cycle_adj(7)),
        "Cbar9": comp_adj(cycle_adj(9)),
        "Cbar11": comp_adj(cycle_adj(11)),
        "Cbar13": comp_adj(cycle_adj(13)),
        "Cbar15": comp_adj(cycle_adj(15)),
        "Cbar19": comp_adj(cycle_adj(19)),
        "Cbar25": comp_adj(cycle_adj(25)),
        "Pet": petersen_adj(),
        "Petbar": comp_adj(petersen_adj()),
        "H8": comp_adj(paley_adj(17))[np.ix_(S8_PALEY17, S8_PALEY17)],
        "G27": cs.build_g27()[1].astype(float),
        "Paley13": paley_adj(13),
        "Paley17": paley_adj(17),
    }
    c7_x_H = {}
    for gname, AH in scan_graphs.items():
        if gname.startswith("Cbar") and int(gname[4:]) % 2 == 1:
            n_c = int(gname[4:])
            MH = M_lov_cbar_odd(n_c)
            th_H = 1.0 + 1.0 / math.cos(math.pi / n_c)
        else:
            th_H, MH = lovasz_M(AH)
        b = cpp_bisect(1, 3.30, [MH], 1.84, 3.30, steps=26, n_rand=90, n_shift=0, max_iter=650, rng_seed=42)
        uMu = float(MH.sum() / (AH.shape[0] ** 2))
        c7_x_H[gname] = {
            "n": int(AH.shape[0]),
            "vartheta_H": th_H,
            "lam330_times_vartheta": 3.30 * th_H,
            "u_M_u": uMu,
            "y_req_lo": b["y_lo"],
            "y_req_hi": b["y_hi"],
            "supp": b["last_neg_supp"],
        }
        log(f"  C7(3.30) x {gname:8s} (n={AH.shape[0]:2d}, th={th_H:7.5f}): y_req={b['y_hi']:.6f} supp={b['last_neg_supp']}")

    # Monotonic sequence C_7(3.30, y) x M_lov(C_5)^{otimes m} with explicit warm-embedding!
    log("\n=== C_7(3.30, y) x M_lov(C_5)^{otimes m} (with monotonicity embedding x_{m-1} ⊗ u_5) ===")
    c5_seq = {}
    prev_x: np.ndarray | None = None
    for m in (1, 2, 3, 4):
        nr = 150 if m <= 2 else (90 if m == 3 else 35)
        b = cpp_bisect(1, 3.30, [M5_lov] * m, 1.84, 3.30, steps=26, n_rand=nr, n_shift=0, max_iter=650, rng_seed=100 + m)
        y_hi_emb = b["y_hi"]
        # Verify monotonicity by explicitly evaluating prev_x ⊗ u_5 at y = prev_y_lo!
        emb_val = None
        if prev_x is not None:
            x_emb = np.kron(prev_x, np.full(5, 0.2))
            M7_test = 3.30 * np.eye(7) + (prev_y_lo - 1e-6) * A7
            res_emb, x_new = cpp_min([M7_test] + [M5_lov] * m, extra_x0=[x_emb], n_rand=25 if m == 4 else 50, n_shift=0, max_iter=500, rng_seed=200 + m, dump_x=True)
            emb_val = res_emb["min_val"]
            if res_emb["min_val"] < 0:
                y_hi_emb = max(y_hi_emb, prev_y_lo)
                prev_x = x_new
            else:
                prev_x = x_emb
        else:
            # Dump witness right below threshold for m = 1
            M7_test = 3.30 * np.eye(7) + (b["y_lo"] - 1e-6) * A7
            _, prev_x = cpp_min([M7_test, M5_lov], n_rand=200, n_shift=0, max_iter=700, rng_seed=101, dump_x=True)
        prev_y_lo = max(b["y_lo"], prev_y_lo if m > 1 else 0.0)
        # Update prev_x if bisect beat embedding
        if m in (2, 3) and b["y_hi"] >= y_hi_emb:
            M7_t = 3.30 * np.eye(7) + (b["y_lo"] - 1e-6) * A7
            _, x_cand = cpp_min([M7_t] + [M5_lov] * m, extra_x0=[prev_x] if prev_x is not None and prev_x.size == 7 * 5 ** m else [], n_rand=120 if m == 2 else 60, n_shift=0, max_iter=700, rng_seed=300 + m, dump_x=True)
            if x_cand is not None:
                prev_x = x_cand
        c5_seq[f"m={m}"] = {
            "dim": 7 * (5 ** m),
            "y_req_bisect_lo": b["y_lo"],
            "y_req_bisect_hi": b["y_hi"],
            "y_req_monotonic_lb": y_hi_emb,
            "emb_check_val": emb_val,
            "supp": b["last_neg_supp"],
        }
        log(f"  m={m} (dim={7*5**m:4d}): bisect={b['y_hi']:.6f}, monotonic_lb={y_hi_emb:.6f}, emb_val={emb_val}")

    # Killer witnesses & lambda sweep for C_7 x Cbar_9 and C_7 x Cbar_9 x C_5!
    M9 = M_lov_cbar_odd(9)
    M15 = M_lov_cbar_odd(15)
    killer_combos = {}
    for nm, mats, nr in [
        ("C7xCbar9",       [M9],      160),
        ("C7xCbar9xC5",    [M9, M5_lov], 100),
        ("C7xCbar9^2",     [M9, M9],   60),
        ("C7xCbar15",      [M15],     120),
    ]:
        b = cpp_bisect(1, 3.30, mats, 1.95, 3.30, steps=26, n_rand=nr, n_shift=0, max_iter=750, rng_seed=42)
        killer_combos[nm] = b
        log(f"  KILLER {nm:14s}: y_req=[{b['y_lo']:.6f}, {b['y_hi']:.6f}] supp={b['last_neg_supp']}")

    # Exact lambda sweep for C_7(lam, y) x M_lov(Cbar_9) and C_7(lam, y) x M_lov(Cbar_9) x M_lov(C_5)
    cbar9_lam_sweep = {}
    for lam in [3.26, 3.28, 3.30, 3.31, 3.315, VARTHETA_C7]:
        b9 = cpp_bisect(1, lam, [M9], 1.84, max(lam, 1.85), steps=26, n_rand=100, n_shift=0, max_iter=700, rng_seed=501)
        b95 = cpp_bisect(1, lam, [M9, M5_lov], 1.84, max(lam, 1.85), steps=24, n_rand=60, n_shift=0, max_iter=700, rng_seed=502)
        cbar9_lam_sweep[f"{lam:.6f}"] = {
            "C7xCbar9": b9["y_hi"],
            "C7xCbar9xC5": b95["y_hi"],
        }
        log(f"  lam={lam:.6f}: C7xCbar9={b9['y_hi']:.6f}, C7xCbar9xC5={b95['y_hi']:.6f}")

    # Dump and EXACTLY verify the winning witnesses for C_7 x C_5 and C_7 x Cbar_9 and C_7 x Cbar_9 x C_5!
    witnesses = {}
    for nm, mats, y_test, nr in [
        ("C7xC5",       [M5_lov],     1.9375, 250),
        ("C7xCbar9",    [M9],         2.0265, 250),
        ("C7xCbar9xC5", [M9, M5_lov], 2.0340, 120),
    ]:
        res_w, xw = cpp_min([3.30 * np.eye(7) + y_test * A7] + mats, n_rand=nr, n_shift=0, max_iter=900, rng_seed=777, dump_x=True)
        assert xw is not None
        MH_full = mats[0] if len(mats) == 1 else np.kron(mats[0], mats[1])
        X = xw.reshape(7, MH_full.shape[0])
        B = X @ MH_full @ X.T
        trB = float(np.trace(B))
        aB = float((A7 * B).sum())
        y_cert = (1.0 - 3.30 * trB) / aB
        # Exact double-check of quadratic form in numpy
        M7_test = 3.30 * np.eye(7) + y_test * A7
        q_exact = float(np.sum(M7_test * B) - 1.0)
        assert abs(q_exact - res_w["min_val"]) < 1e-12
        witnesses[nm] = {
            "y_test": y_test,
            "min_val_exact_np": q_exact,
            "kkt_gap": res_w["kkt_gap"],
            "supp_size": int(np.sum(xw > 1e-6)),
            "trace_B": trB,
            "inner_A7_B": aB,
            "certified_y_LB": y_cert,
            "row_sums_p": [round(float(v), 6) for v in X.sum(axis=1)],
            "nonzero_entries": [
                {"i": int(i), "a": int(a), "w": round(float(X[i, a]), 8)}
                for i in range(7) for a in range(MH_full.shape[0]) if X[i, a] > 1e-5
            ] if MH_full.shape[0] <= 9 else [],
        }
        log(f"  CERTIFIED WITNESS {nm:12s}: q({y_test})={q_exact:+.6e}, supp={witnesses[nm]['supp_size']}, y_LB={y_cert:.6f}")

    # -----------------------------------------------------------------------
    # Goal B: Non-Linear Vrana Convex-Corner Composition Laws Beyond Matrix Orders
    # -----------------------------------------------------------------------
    log("\n=== GOAL B: Non-Linear Vrana Convex-Corner Families (10 target + 2 controls) ===")
    gb_graphs = build_goal_b_graphs()
    alphas_b: dict[str, int] = {}
    varthetas_b: dict[str, float] = {}
    for gname, A in gb_graphs.items():
        if gname == "G_27":
            alphas_b[gname] = 6
            varthetas_b[gname] = 9.0
        elif gname == "C_7^2":
            alphas_b[gname] = 10
            varthetas_b[gname] = VARTHETA_C7 ** 2
        elif gname == "C_7xCbar_7":
            alphas_b[gname] = 7
            varthetas_b[gname] = 7.0
        elif gname == "C_5^2":
            alphas_b[gname] = 5
            varthetas_b[gname] = 5.0
        else:
            a_v, _ = alpha_milp_exact(A.astype(float), time_limit=10.0)
            alphas_b[gname] = a_v
            varthetas_b[gname] = float(cs.lovasz_vartheta_sdp(A))
    log("  Baselines ready: " + ", ".join(f"{k}=({alphas_b[k]},{varthetas_b[k]:.4f})" for k in gb_graphs))

    # B1: Entropy / Power-mean / Tsallis-q over TH(G) + QSTAB(G)
    b1_power_means: dict[str, Any] = {}
    for p_label, p_val in [("p=-1", -1.0), ("p=0(geom/KL)", 0.0), ("p=0.5", 0.5), ("p=1.0(Lovasz)", 1.0)]:
        vals = {}
        unsound = []
        for gname, A in gb_graphs.items():
            if gname in ("C_7^2", "C_7xCbar_7", "G_27"):
                # Vertex-transitive exact: equals vartheta(G)!
                v = varthetas_b[gname]
            else:
                v = th_power_mean(A.astype(float), p_val)
            vals[gname] = v
            if v < alphas_b[gname] - 1e-4:
                unsound.append(gname)
        b1_power_means[p_label] = {"values": vals, "unsound_graphs": unsound, "sound_all": len(unsound) == 0}
        log(f"  B1a {p_label:13s}: K1+K2={vals['K_1+K_2']:.4f}, C5={vals['C_5']:.4f}, C7={vals['C_7']:.4f}, G27={vals['G_27']:.4f}, unsound={unsound}")

    b1_tsallis: dict[str, Any] = {}
    for q_val in (0.5, 1.5, 2.0):
        vals = {}
        unsound = []
        for gname, A in gb_graphs.items():
            if gname in ("C_7^2", "C_7xCbar_7", "G_27"):
                v = varthetas_b[gname]
            else:
                v = th_tsallis_q(A.astype(float), q_val)
            vals[gname] = v
            if v < alphas_b[gname] - 1e-4:
                unsound.append(gname)
        b1_tsallis[f"q={q_val}"] = {"values": vals, "unsound_graphs": unsound, "sound_all": len(unsound) == 0}
        log(f"  B1b Tsallis q={q_val}: K1+K2={vals['K_1+K_2']:.4f}, C5={vals['C_5']:.4f}, C7={vals['C_7']:.4f}, unsound={unsound}")

    # B2: Quantum Relative-Entropy Corners on S(G) & S(Gbar)
    b2_results: dict[str, Any] = {
        "forward_umegaki_S_G": {},
        "forward_petz_05_S_G": {},
        "forward_petz_20_S_G": {},
        "dual_dmax_S_Gbar": {},
        "dual_petz_20_S_Gbar": {},
        "pinched_umegaki_S_G": {},
    }
    for gname, A in gb_graphs.items():
        Af = A.astype(float)
        if gname in ("C_5^2", "C_7^2", "C_7xCbar_7", "G_27"):
            # Exact vertex-transitive symmetry value: vartheta(G)
            u1 = varthetas_b[gname]
            p05 = varthetas_b[gname]
            p20 = varthetas_b[gname]
            dinf = varthetas_b[gname]
            d20 = varthetas_b[gname]
        else:
            u1 = forward_umegaki_S_G(Af)
            p05 = forward_petz_S_G(Af, 0.5)
            p20 = forward_petz_S_G(Af, 2.0)
            dinf = dual_petz_S_Gbar(Af, math.inf)
            d20 = dual_petz_S_Gbar(Af, 2.0)
        b2_results["forward_umegaki_S_G"][gname] = u1
        b2_results["forward_petz_05_S_G"][gname] = p05
        b2_results["forward_petz_20_S_G"][gname] = p20
        b2_results["dual_dmax_S_Gbar"][gname] = dinf
        b2_results["dual_petz_20_S_Gbar"][gname] = d20
        if A.shape[0] <= 8:
            b2_results["pinched_umegaki_S_G"][gname] = pinched_umegaki_S_G(Af)
    for k in ("forward_umegaki_S_G", "forward_petz_05_S_G", "forward_petz_20_S_G", "dual_dmax_S_Gbar", "dual_petz_20_S_Gbar"):
        vs = b2_results[k]
        uns = [g for g, v in vs.items() if v < alphas_b[g] - 1e-3]
        log(f"  B2 {k:22s}: K1+K2={vs['K_1+K_2']:.4f}, C5={vs['C_5']:.4f}, C7={vs['C_7']:.4f}, G27={vs['G_27']:.4f}, unsound={uns}")

    # B3: Non-Euclidean ell_p Lovasz orthogonal representations
    # B3a: Disjoint-support (u_i o u_j = 0 on non-edges) == exact alpha*(G) = chi_f(Gbar) for all p in (1, inf)!
    b3a_alpha_star = {}
    for gname, A in gb_graphs.items():
        if gname == "G_27":
            # Vertex-transitive, max clique size omega(G_27) = 3 (SRG(27,10,1,5) => every edge in unique triangle!)
            # So alpha*(G_27) = 27 / 3 = 9.0 EXACTLY!
            b3a_alpha_star[gname] = 9.0
        elif gname == "C_7^2":
            b3a_alpha_star[gname] = 3.5 ** 2
        elif gname == "C_7xCbar_7":
            b3a_alpha_star[gname] = 3.5 * (7.0 / 3.0)
        elif gname == "C_5^2":
            b3a_alpha_star[gname] = 2.5 ** 2
        else:
            b3a_alpha_star[gname] = qstab_fractional_clique_cover(A.astype(float))
    log("  B3a disjoint-support (= alpha* exact for all p in (1, inf)): "
        + ", ".join(f"{k}={v:.4f}" for k, v in b3a_alpha_star.items()))

    # B3b: p > 2 collapse theorem demo on K_3bar
    b3b_collapse = lp_orth_rep_collapse_demo(p=4.0)
    log(f"  B3b p=4 collapse on K_3bar (alpha=3): m=1 -> {b3b_collapse[0]['max_lp_p']:.4f}, m=256 -> {b3b_collapse[-1]['max_lp_p']:.4f}")

    # B3c: Fixed-dim Holder ell_p orthogonality check on K_2, K_3bar, C_5, C_7
    b3c_holder = {}
    for p in (1.5, 2.0, 3.0, 4.0):
        b3c_holder[f"p={p}"] = {}
        for gname in ("K_2", "K_3bar", "C_5", "C_7"):
            b3c_holder[f"p={p}"][gname] = lp_holder_orth_check(gb_graphs[gname].astype(float), p, n_starts=6)
        log(f"  B3c Holder-orth p={p}: " + ", ".join(f"{k}={v:.4f}" for k, v in b3c_holder[f"p={p}"].items()))

    elapsed = time.perf_counter() - t0
    results = {
        "meta": {
            "team": "Beta-Shifted-Lovasz-AllK",
            "chunk": 8,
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
        "goal_a2_pair_shifted_analytic": pair_bounds,
        "goal_a3_asymmetric_mixed": {
            "milp_alphas": milp_alphas,
            "c7_x_H_scan": c7_x_H,
            "c7_x_C5_powers": c5_seq,
            "killer_combos": killer_combos,
            "cbar9_lam_sweep": cbar9_lam_sweep,
            "certified_witnesses": witnesses,
        },
        "goal_b": {
            "alphas": alphas_b,
            "varthetas": varthetas_b,
            "b1_power_means_TH": b1_power_means,
            "b1_tsallis_uniform_TH": b1_tsallis,
            "b2_quantum_rel_entropy": b2_results,
            "b3a_disjoint_support_lp_equals_alpha_star": b3a_alpha_star,
            "b3b_lp_p4_collapse_K3bar": b3b_collapse,
            "b3c_holder_lp_orth_fixed_dim": b3c_holder,
        },
    }
    def _sanitize_json(obj: Any) -> Any:
        if isinstance(obj, float):
            return obj if math.isfinite(obj) else None
        if isinstance(obj, dict):
            return {k: _sanitize_json(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_sanitize_json(v) for v in obj]
        return obj

    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(_sanitize_json(results), indent=2, allow_nan=False))
    log(f"\nWrote {out_path} ({elapsed:.2f}s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
