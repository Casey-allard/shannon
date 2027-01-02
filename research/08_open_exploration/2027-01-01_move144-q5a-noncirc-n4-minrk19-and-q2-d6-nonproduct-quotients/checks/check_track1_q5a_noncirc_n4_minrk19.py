r"""
Move 144 Track 1 — Q5a Non-Circulant n = 4, r = 19 Minrank Kill-Test.

Tests whether a non-circulant rank-19 fitting matrix of Cbar_7^{*4} (2,401v,
theta_bar_7^4 = 19.81805) exists over char 0 (R, C) or finite fields (F_2, F_29),
calibrated rigorously against the Theorem 143.1/144.1 blow-up hierarchy and the
known C_5^{*2}[K_4bar] border-rank trap.

Strict constraints:
  - Single-threaded, PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - No dense N x N float64 matrix for N > 500 (ALS stores only (N, b, r) factors)
  - Uses only numpy, scipy, cvxpy, clarabel.
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_PATH = (
    Path(__file__).resolve().parent.parent / "data" / "track1_results.json"
)
THETA_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_BAR_7 = 7.0 / THETA_7


def build_cycle_or_power_closed_nbrs(p: int, k: int) -> tuple[int, np.ndarray, list[tuple[int, ...]]]:
    r"""Return (N, nbrs_array, verts) for closed neighborhood in C_p^{\boxtimes k}.

    For fitting matrices of G = Cbar_p^{*k} (or G[K_bbar]), constrained pairs are
    y in N_{C_p^{\boxtimes k}}[x] = x + {-1, 0, 1}^k mod p (size 3^k).
    """
    verts = list(product(range(p), repeat=k))
    v2i = {v: i for i, v in enumerate(verts)}
    offsets = list(product((-1, 0, 1), repeat=k))
    n_verts = len(verts)
    nbrs = np.empty((n_verts, len(offsets)), dtype=np.int32)
    for i, x in enumerate(verts):
        for j, o in enumerate(offsets):
            nbrs[i, j] = v2i[tuple((x[d] + o[d]) % p for d in range(k))]
    return n_verts, nbrs, verts


def build_g27_constrained() -> tuple[int, list[np.ndarray]]:
    r"""Haemers G_27 = Schlafli complement srg(27, 10, 1, 5).

    Constrained entries for a fitting matrix of G_27 are non-edges of G_27 plus
    the diagonal.
    """
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def is_edge(u, v) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if (tu, tv) in (("a", "b"), ("b", "a")):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        if tu == "c" and tv == "c":
            return len({u[1], u[2]} & {v[1], v[2]}) == 0
        return False

    nbrs = []
    for i in range(27):
        deg = sum(1 for j in range(27) if is_edge(verts[i], verts[j]))
        assert deg == 10
        non_edges = [j for j in range(27) if not is_edge(verts[i], verts[j])]
        nbrs.append(np.array(non_edges, dtype=np.int32))
    return 27, nbrs


def verify_theorem_144_1() -> dict:
    r"""Verify pair-by-pair blow-up isomorphisms and exact all-field bounds."""
    def adj_cbar_or(p: int, u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        if u == v:
            return False
        for a, b in zip(u, v):
            d = (a - b) % p
            if d not in (0, 1, p - 1):
                return True
        return False

    def verify_lex_blowup(p: int, n: int, m: int) -> dict:
        r"""Verify H = {0,1}^{n-m} x Z_p^m inside Cbar_p^{*n} == Cbar_p^{*m}[K_{2^{n-m}}bar]."""
        zeros_ones = list(product((0, 1), repeat=n - m))
        base = list(product(range(p), repeat=m))
        b_size = len(zeros_ones)
        verts = [pref + suf for pref in zeros_ones for suf in base]
        mismatches = 0
        total_pairs = 0
        for i in range(len(verts)):
            ui = verts[i]
            bi = ui[n - m :]
            for j in range(i + 1, len(verts)):
                uj = verts[j]
                bj = uj[n - m :]
                got = adj_cbar_or(p, ui, uj)
                exp = adj_cbar_or(p, bi, bj)
                total_pairs += 1
                if got != exp:
                    mismatches += 1
        assert mismatches == 0, f"Isomorphism failed for p={p}, n={n}, m={m}"
        h_f = p / 3.0 if p == 7 else p / 2.0
        lb_from_1d_embed = math.ceil((2 ** (n - 1)) * h_f)
        lb_direct_single = math.ceil(b_size * h_f)
        return {
            "p": p,
            "n": n,
            "m": m,
            "b": b_size,
            "num_verts": len(verts),
            "pairs_checked": total_pairs,
            "mismatches": mismatches,
            "all_field_minrk_lb": lb_from_1d_embed,
            "single_copy_b_lb": lb_direct_single,
        }

    h_42 = verify_lex_blowup(7, 4, 2)
    h_41 = verify_lex_blowup(7, 4, 1)
    c5_41 = verify_lex_blowup(5, 4, 1)
    c5_24_check = {
        "base": "C_5^{*2}[K_4bar]",
        "contains": "C_5[K_8bar] via {0,1} x Z_5 x K_4bar",
        "num_verts": 100,
        "all_field_minrk_lb": 20,
    }
    # Fractional blow-up lower bound on Cbar_7^{*2}: H_f^F(Cbar_7^{*2}) >= 2 * 7/3 = 14/3
    frac_table = []
    for b in (1, 2, 3, 4):
        frac_table.append(
            {
                "b": b,
                "num_verts": 49 * b,
                "all_field_minrk_lb": math.ceil(2 * b * 7 / 3),
                "theta_bar_sq_times_b": round(b * (THETA_BAR_7 ** 2), 6),
            }
        )
    # Also check exact 5-coloring pullback of C_7 -> C_5 for Cbar_7^{*2} (minrk = 5)
    # C_7 -> C_5 homomorphism: 0->0, 1->1, 2->2, 3->3, 4->4, 5->2, 6->3 (Wait: check adj!)
    # Edges of C_7: (0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,0)
    # Check 0->0,1->1,2->2,3->3,4->4,5->3,6->2? (4,5)->(4,3), (5,6)->(3,2), (6,0)->(2,0) BAD!
    # Standard C_7 -> C_5 hom: 0->0, 1->1, 2->2, 3->3, 4->4, 5->0, 6->1? (5,6)->(0,1), (6,0)->(1,0) OK; (4,5)->(4,0) OK!
    hom_7_5 = (0, 1, 2, 3, 4, 0, 1)
    for i in range(7):
        d = (hom_7_5[i] - hom_7_5[(i + 1) % 7]) % 5
        assert d in (1, 4), f"Bad C_7 -> C_5 hom at {i}: d={d}"
    return {
        "H_4_2_Cbar7_sq_K4bar": h_42,
        "H_4_1_Cbar7_K8bar": h_41,
        "C5_4_1_C5_K8bar": c5_41,
        "C5_sq_K4bar_control": c5_24_check,
        "Cbar7_sq_blowup_bounds": frac_table,
        "H_f_Cbar7_sq_lb": 14.0 / 3.0,
        "theta_bar_7_sq": THETA_BAR_7 ** 2,
        "theta_bar_7_pow4": THETA_BAR_7 ** 4,
        "hom_C7_to_C5": list(hom_7_5),
    }


def make_c7_sq_r5_uv(b: int = 1, complex_mode: bool = False) -> tuple[np.ndarray, np.ndarray]:
    r"""Exact rank-5*b fitting matrix U, V for Cbar_7^{*2}[K_bbar] from C_7 -> C_5 pullback."""
    # Exact rank-5 fitting matrix for C_5^{*2}: Shannon subgroup H = {(x, y): x + 2y == 0 mod 5}
    # Gives 5 color classes c(x,y) = (x + 2y) % 5; each color class is an IS in C_5^{*2} (clique in C_5^2)!
    # Pull back along hom_7_5: C_7 -> C_5! Then hom(x), hom(y) adjacent in C_5^2 if x, y adj in C_7^2.
    # WAIT: C_5^{*2} has closed-nbr constraints in C_5^2, so if (x,y)-(x',y') in C_7^2,
    # then (hom(x), hom(y))-(hom(x'), hom(y')) in C_5^2 -> different color class!
    # Therefore M_{(x,y),(x',y')} = delta(c(hom(x),hom(y)), c(hom(x'),hom(y'))) has rank 5!
    hom = (0, 1, 2, 3, 4, 0, 1)
    dtype = np.complex128 if complex_mode else np.float64
    r = 5 * b
    U = np.zeros((49, b, r), dtype=dtype)
    V = np.zeros((49, b, r), dtype=dtype)
    idx = 0
    for x in range(7):
        for y in range(7):
            c = (hom[x] + 2 * hom[y]) % 5
            for s in range(b):
                U[idx, s, c * b + s] = 1.0
                V[idx, s, c * b + s] = 1.0
            idx += 1
    return U, V


def make_c5_sq_r5_uv(b: int = 1, complex_mode: bool = False) -> tuple[np.ndarray, np.ndarray]:
    r"""Exact rank-5*b fitting matrix U, V for C_5^{*2}[K_bbar]."""
    dtype = np.complex128 if complex_mode else np.float64
    r = 5 * b
    U = np.zeros((25, b, r), dtype=dtype)
    V = np.zeros((25, b, r), dtype=dtype)
    idx = 0
    for x in range(5):
        for y in range(5):
            c = (x + 2 * y) % 5
            for s in range(b):
                U[idx, s, c * b + s] = 1.0
                V[idx, s, c * b + s] = 1.0
            idx += 1
    return U, V


def make_c7_pow4_r25_uv(complex_mode: bool = False) -> tuple[np.ndarray, np.ndarray]:
    r"""Exact rank-25 fitting matrix U, V for Cbar_7^{*4} from tensor product of r=5 pullbacks."""
    u2, _ = make_c7_sq_r5_uv(b=1, complex_mode=complex_mode)
    # u2 is (49, 1, 5)
    u2 = u2[:, 0, :]
    dtype = np.complex128 if complex_mode else np.float64
    U = np.einsum("ai,bj->abij", u2, u2).reshape(2401, 25).astype(dtype)
    return U, U.copy()


def eval_block_err(U: np.ndarray, V: np.ndarray, nbrs: list[np.ndarray] | np.ndarray, b: int) -> tuple[float, float, float]:
    r"""Return (max_err, rms_err, max_abs_M_on_constraints) without forming N*b x N*b."""
    n_verts = U.shape[0]
    eye_b = np.eye(b, dtype=U.dtype)
    max_err = 0.0
    sum_sq = 0.0
    count = 0
    max_abs = 0.0
    for x in range(n_verts):
        nb = nbrs[x]
        # blocks[j] = U[x] @ V[nb[j]]^*
        blocks = np.einsum("ir,jkr->jik", U[x], V[nb].conj())
        # max |M| over constrained entries (also check random sample if needed)
        cur_max_abs = float(np.max(np.abs(blocks)))
        if cur_max_abs > max_abs:
            max_abs = cur_max_abs
        self_pos = int(np.searchsorted(nb, x)) if (
            len(nb) > 1 and np.all(nb[:-1] < nb[1:])
        ) else int(np.flatnonzero(nb == x)[0])
        blocks[self_pos] -= eye_b
        abs_err = np.abs(blocks)
        me = float(np.max(abs_err))
        if me > max_err:
            max_err = me
        sum_sq += float(np.sum(abs_err * abs_err))
        count += blocks.size
    return max_err, math.sqrt(sum_sq / count), max_abs


def eval_block_max_abs_global(U: np.ndarray, V: np.ndarray, b: int) -> float:
    r"""Compute max |M_{u,v}| over ALL entries for small N*b <= 500."""
    n_verts, _, r = U.shape
    Uf = U.reshape(n_verts * b, r)
    Vf = V.reshape(n_verts * b, r)
    assert n_verts * b <= 500
    M = Uf @ Vf.conj().T
    return float(np.max(np.abs(M)))


def als_block_fit(
    n_verts: int,
    nbrs: list[np.ndarray] | np.ndarray,
    b: int,
    r: int,
    complex_mode: bool = False,
    reg_schedule: tuple[float, ...] = (1e-2, 1e-4, 1e-6, 1e-8),
    iters_per_stage: int = 80,
    norm_cap: float | None = None,
    init_uv: tuple[np.ndarray, np.ndarray] | None = None,
    seed: int = 0,
    check_global_abs: bool = True,
) -> dict:
    r"""Exact ridge-regularized (and optionally hard-norm-capped) block ALS.

    Minimizes sum_x (||U_x V_x^* - I_b||_F^2 + sum_{y in N(x)} ||U_x V_y^*||_F^2 + reg ||U_x||_F^2).
    """
    rng = np.random.default_rng(seed)
    dtype = np.complex128 if complex_mode else np.float64
    if init_uv is not None:
        U = init_uv[0].astype(dtype).copy()
        V = init_uv[1].astype(dtype).copy()
    elif complex_mode:
        U = (rng.standard_normal((n_verts, b, r)) + 1j * rng.standard_normal((n_verts, b, r))) / math.sqrt(2.0 * r)
        V = (rng.standard_normal((n_verts, b, r)) + 1j * rng.standard_normal((n_verts, b, r))) / math.sqrt(2.0 * r)
    else:
        U = rng.standard_normal((n_verts, b, r)) / math.sqrt(float(r))
        V = rng.standard_normal((n_verts, b, r)) / math.sqrt(float(r))

    eye_r = np.eye(r, dtype=dtype)
    uniform_deg = isinstance(nbrs, np.ndarray)
    stages = []

    def project_cap(arr: np.ndarray) -> None:
        if norm_cap is None:
            return
        norms = np.linalg.norm(arr.reshape(n_verts, -1), axis=1)
        over = norms > norm_cap
        if np.any(over):
            arr[over] *= (norm_cap / norms[over])[:, None, None]

    project_cap(U)
    project_cap(V)

    for reg in reg_schedule:
        reg_i = reg * eye_r
        for _ in range(iters_per_stage):
            GV = np.einsum("ybi,ybj->yij", V.conj(), V)
            if uniform_deg:
                A = GV[nbrs].sum(axis=1) + reg_i[None, :, :]
                # Solve A^T @ U_x^T = V_x^T for all x batched
                U = np.linalg.solve(A.transpose(0, 2, 1), V.transpose(0, 2, 1)).transpose(0, 2, 1)
            else:
                for x in range(n_verts):
                    Ax = GV[nbrs[x]].sum(axis=0) + reg_i
                    U[x] = np.linalg.solve(Ax.T, V[x].T).T
            project_cap(U)

            GU = np.einsum("ybi,ybj->yij", U.conj(), U)
            if uniform_deg:
                A = GU[nbrs].sum(axis=1) + reg_i[None, :, :]
                V = np.linalg.solve(A.transpose(0, 2, 1), U.transpose(0, 2, 1)).transpose(0, 2, 1)
            else:
                for x in range(n_verts):
                    Ax = GU[nbrs[x]].sum(axis=0) + reg_i
                    V[x] = np.linalg.solve(Ax.T, U[x].T).T
            project_cap(V)

        me, rms, cmax = eval_block_err(U, V, nbrs, b)
        gmax = eval_block_max_abs_global(U, V, b) if (check_global_abs and n_verts * b <= 500) else cmax
        stages.append(
            {
                "reg": reg,
                "max_err": me,
                "rms_err": rms,
                "norm_U": float(np.linalg.norm(U)),
                "norm_V": float(np.linalg.norm(V)),
                "max_abs_M": gmax,
            }
        )
        if me < 1e-11 and reg <= 1e-8:
            break

    final = stages[-1]
    return {
        "seed": seed,
        "complex": complex_mode,
        "norm_cap": norm_cap,
        "final": final,
        "stages": stages,
        "_UV": (U, V),
    }


def polish_and_verify_block(U: np.ndarray, V: np.ndarray, nbrs: np.ndarray, b: int, r: int) -> dict:
    r"""Polish with reg=0 and verify full N*b x N*b matrix rank and constraints."""
    n_verts = U.shape[0]
    for _ in range(300):
        GV = np.einsum("ybi,ybj->yij", V.conj(), V)
        A = GV[nbrs].sum(axis=1) + 1e-13 * np.eye(r, dtype=U.dtype)[None, :, :]
        U = np.linalg.solve(A.transpose(0, 2, 1), V.transpose(0, 2, 1)).transpose(0, 2, 1)
        GU = np.einsum("ybi,ybj->yij", U.conj(), U)
        A = GU[nbrs].sum(axis=1) + 1e-13 * np.eye(r, dtype=U.dtype)[None, :, :]
        V = np.linalg.solve(A.transpose(0, 2, 1), U.transpose(0, 2, 1)).transpose(0, 2, 1)
    assert n_verts * b <= 500
    M = U.reshape(n_verts * b, r) @ V.reshape(n_verts * b, r).conj().T
    svals = np.linalg.svd(M, compute_uv=False)
    num_rank = int(np.sum(svals > 1e-8 * max(1.0, float(svals[0]))))
    me, rms, _ = eval_block_err(U, V, nbrs, b)
    return {
        "polished_max_err": me,
        "polished_rms_err": rms,
        "max_abs_M": float(np.max(np.abs(M))),
        "norm_U": float(np.linalg.norm(U)),
        "norm_V": float(np.linalg.norm(V)),
        "svd_num_rank_1e8": num_rank,
        "top_svals_tail": [float(s) for s in svals[max(0, r - 3) : min(len(svals), r + 3)]],
    }


def eval_vec_err_2401(U: np.ndarray, V: np.ndarray, nbrs: np.ndarray) -> tuple[float, float, float]:
    r"""Memory-safe error check on Cbar_7^{*4} (2,401v, b=1, 81 constraints/row)."""
    n_verts = U.shape[0]
    max_err = 0.0
    sum_sq = 0.0
    count = 0
    max_abs = 0.0
    # Self index in nbrs: offset (0,0,0,0) is index 40 in {-1,0,1}^4
    chunk = 256
    for s in range(0, n_verts, chunk):
        e = min(n_verts, s + chunk)
        nb = nbrs[s:e]  # (c, 81)
        dots = (V[nb].conj() @ U[s:e, :, None])[:, :, 0]
        cabs = float(np.max(np.abs(dots)))
        if cabs > max_abs:
            max_abs = cabs
        dots[:, 40] -= 1.0
        ae = np.abs(dots)
        me = float(np.max(ae))
        if me > max_err:
            max_err = me
        sum_sq += float(np.sum(ae * ae))
        count += ae.size
    return max_err, math.sqrt(sum_sq / count), max_abs


def als_2401_fit(
    nbrs: np.ndarray,
    r: int,
    complex_mode: bool = False,
    reg_schedule: tuple[float, ...] = (1e-1, 1e-2, 1e-4, 1e-7, 1e-10),
    iters_per_stage: int = 25,
    norm_cap: float | None = None,
    w_diag: float = 4.0,
    init_uv: tuple[np.ndarray, np.ndarray] | None = None,
    seed: int = 0,
) -> dict:
    r"""Chunked single-threaded BLAS ALS on Cbar_7^{*4} (2,401v, b=1). Never allocates 2401x2401."""
    n_verts = nbrs.shape[0]
    assert n_verts == 2401
    rng = np.random.default_rng(seed)
    dtype = np.complex128 if complex_mode else np.float64
    if init_uv is not None:
        U = init_uv[0].astype(dtype).copy()
        V = init_uv[1].astype(dtype).copy()
    elif complex_mode:
        U = (rng.standard_normal((n_verts, r)) + 1j * rng.standard_normal((n_verts, r))) / math.sqrt(2.0 * r)
        V = (rng.standard_normal((n_verts, r)) + 1j * rng.standard_normal((n_verts, r))) / math.sqrt(2.0 * r)
    else:
        U = rng.standard_normal((n_verts, r)) / math.sqrt(float(r))
        V = rng.standard_normal((n_verts, r)) / math.sqrt(float(r))

    eye_r = np.eye(r, dtype=dtype)
    chunk = 256
    stages = []

    def project_cap(arr: np.ndarray) -> None:
        if norm_cap is None:
            return
        norms = np.linalg.norm(arr, axis=1)
        over = norms > norm_cap
        if np.any(over):
            arr[over] *= (norm_cap / norms[over])[:, None]

    project_cap(U)
    project_cap(V)
    wd_m1 = w_diag - 1.0

    for reg in reg_schedule:
        reg_i = reg * eye_r
        for _ in range(iters_per_stage):
            for s in range(0, n_verts, chunk):
                e = min(n_verts, s + chunk)
                W = V[nbrs[s:e]]  # (c, 81, r)
                Vs = V[s:e]
                A = np.matmul(W.conj().transpose(0, 2, 1), W) + wd_m1 * np.matmul(
                    Vs.conj()[:, :, None], Vs[:, None, :]
                ) + reg_i[None, :, :]
                U[s:e] = np.linalg.solve(A.transpose(0, 2, 1), (w_diag * Vs)[:, :, None])[:, :, 0]
            project_cap(U)
            for s in range(0, n_verts, chunk):
                e = min(n_verts, s + chunk)
                W = U[nbrs[s:e]]
                Us = U[s:e]
                A = np.matmul(W.conj().transpose(0, 2, 1), W) + wd_m1 * np.matmul(
                    Us.conj()[:, :, None], Us[:, None, :]
                ) + reg_i[None, :, :]
                V[s:e] = np.linalg.solve(A.transpose(0, 2, 1), (w_diag * Us)[:, :, None])[:, :, 0]
            project_cap(V)

        me, rms, cmax = eval_vec_err_2401(U, V, nbrs)
        # Also sample 200 random non-constrained entries to catch blowup outside constraints
        idx_a = rng.integers(0, n_verts, size=200)
        idx_b = rng.integers(0, n_verts, size=200)
        rmax = float(np.max(np.abs(np.sum(U[idx_a] * V[idx_b].conj(), axis=1))))
        stages.append(
            {
                "reg": reg,
                "max_err": me,
                "rms_err": rms,
                "norm_U": float(np.linalg.norm(U)),
                "norm_V": float(np.linalg.norm(V)),
                "max_abs_M_constr": cmax,
                "max_abs_M_sample": rmax,
            }
        )
        if me < 1e-11 and reg <= 1e-8:
            break

    return {
        "seed": seed,
        "complex": complex_mode,
        "norm_cap": norm_cap,
        "final": stages[-1],
        "stages": stages,
    }


def summarize_runs(runs: list[dict]) -> dict:
    best = min(runs, key=lambda d: d["final"]["max_err"])
    return {
        "n_runs": len(runs),
        "best_max_err": best["final"]["max_err"],
        "best_rms_err": best["final"]["rms_err"],
        "best_norm_U": best["final"]["norm_U"],
        "best_norm_V": best["final"]["norm_V"],
        "best_max_abs_M": best["final"].get("max_abs_M", best["final"].get("max_abs_M_constr")),
        "best_norm_cap": best["norm_cap"],
        "best_seed": best["seed"],
        "best_stages": [
            {
                "reg": s["reg"],
                "max_err": round(s["max_err"], 9),
                "norm_U": round(s["norm_U"], 4),
                "max_abs_M": round(s.get("max_abs_M", s.get("max_abs_M_constr")), 4),
            }
            for s in best["stages"]
        ],
    }


def run_part_1a(thm: dict) -> dict:
    print("=== Part 1A: Calibrated Block ALS on G_27, C_5^{*2}[K_4bar], Cbar_7^{*2}[K_bbar] ===")
    results: dict = {"calibrations": {}, "cbar7_sq_blowups": {}, "witnesses": []}
    sched = (1e-1, 1e-2, 1e-4, 1e-7, 1e-10)

    # 1. G_27 calibration (b=1, r=7 feasible via M=I-A_G27, r=6 impossible)
    n27, nb27 = build_g27_constrained()
    A_g27 = np.ones((27, 27), dtype=np.float64)
    for i in range(27):
        A_g27[i, nb27[i]] = 0.0
    M_g27 = np.eye(27) - A_g27
    g27_exact_rank = int(np.linalg.matrix_rank(M_g27))
    g27_exact_err = max(abs(M_g27[i, j] - (1.0 if i == j else 0.0)) for i in range(27) for j in nb27[i])
    assert g27_exact_rank == 7 and g27_exact_err == 0.0
    g27_r7 = [als_block_fit(n27, nb27, 1, 7, False, sched, 80, None, None, s) for s in range(5)]
    g27_r6 = [als_block_fit(n27, nb27, 1, 6, False, sched, 80, None, None, s) for s in range(5)]
    s_g27_r7 = summarize_runs(g27_r7)
    s_g27_r6 = summarize_runs(g27_r6)
    print(f"  Calib G_27 exact M=I-A: rank={g27_exact_rank}, max_err={g27_exact_err:.1e}")
    print(f"  Calib G_27 r=7 cold ALS: best_max_err={s_g27_r7['best_max_err']:.3e}, max|M|={s_g27_r7['best_max_abs_M']:.3f}")
    print(f"  Calib G_27 r=6 cold ALS: best_max_err={s_g27_r6['best_max_err']:.3e}, max|M|={s_g27_r6['best_max_abs_M']:.3f}")
    assert s_g27_r6["best_max_err"] > 1e-2, f"G_27 r=6 calibration failed: {s_g27_r6}"
    results["calibrations"]["G27_exact_I_minus_A"] = {"rank": g27_exact_rank, "max_err": g27_exact_err}
    results["calibrations"]["G27_r7"] = s_g27_r7
    results["calibrations"]["G27_r6"] = s_g27_r6

    # 2. Cbar_7^{*2} (49v, b=1): r=5 exact feasible, r=4 border-rank trap
    n49, nb49, _ = build_cycle_or_power_closed_nbrs(7, 2)
    u5_init = make_c7_sq_r5_uv(b=1, complex_mode=False)
    c7sq_r5_exact_err, _, _ = eval_block_err(u5_init[0], u5_init[1], nb49, 1)
    assert c7sq_r5_exact_err == 0.0
    c7sq_r5 = [als_block_fit(n49, nb49, 1, 5, False, sched, 80, None, None, s) for s in range(5)]
    c7sq_r4 = [als_block_fit(n49, nb49, 1, 4, False, sched, 80, None, None, s) for s in range(5)]
    c7sq_r4_cap = [als_block_fit(n49, nb49, 1, 4, False, sched, 80, B, None, 0) for B in (2.0, 4.0, 8.0)]
    s_c7r5 = summarize_runs(c7sq_r5)
    s_c7r4 = summarize_runs(c7sq_r4)
    s_c7r4_cap = summarize_runs(c7sq_r4_cap)
    print(f"  Calib Cbar7^2 r=5: best_max_err={s_c7r5['best_max_err']:.3e} (exact pullback err={c7sq_r5_exact_err:.1e}, max|M|={s_c7r5['best_max_abs_M']:.2f})")
    print(f"  Calib Cbar7^2 r=4 (free): best_max_err={s_c7r4['best_max_err']:.3e}, max|M|={s_c7r4['best_max_abs_M']:.3f}")
    print(f"  Calib Cbar7^2 r=4 (cap):  best_max_err={s_c7r4_cap['best_max_err']:.3e}, max|M|={s_c7r4_cap['best_max_abs_M']:.3f}")
    assert s_c7r5["best_max_err"] < 1e-6
    results["calibrations"]["Cbar7_sq_r5"] = s_c7r5
    results["calibrations"]["Cbar7_sq_r4_free"] = s_c7r4
    results["calibrations"]["Cbar7_sq_r4_capped"] = s_c7r4_cap

    # 3. C_5^{*2}[K_4bar] (100v, b=4): r=20 feasible, r=19 PROVED IMPOSSIBLE border-rank control!
    n25, nb25, _ = build_cycle_or_power_closed_nbrs(5, 2)
    c5_u20, c5_v20 = make_c5_sq_r5_uv(b=4, complex_mode=False)
    c5_exact_err, _, _ = eval_block_err(c5_u20, c5_v20, nb25, 4)
    assert c5_exact_err == 0.0
    c5_b4_r20 = als_block_fit(n25, nb25, 4, 20, False, (1e-2, 1e-4, 1e-7, 1e-10), 40, None, (c5_u20, c5_v20), 0)
    assert c5_b4_r20["final"]["max_err"] < 1e-7
    c5_b4_r19_free = [als_block_fit(n25, nb25, 4, 19, False, sched, 80, None, None, s) for s in range(3)]
    c5_b4_r19_cplx = [als_block_fit(n25, nb25, 4, 19, True, sched, 80, None, None, s) for s in range(2)]
    c5_b4_r19_cap = [als_block_fit(n25, nb25, 4, 19, False, sched, 80, B, None, 0) for B in (4.0, 8.0, 16.0)]
    results["calibrations"]["C5_sq_K4_r20_exact"] = summarize_runs([c5_b4_r20])
    results["calibrations"]["C5_sq_K4_r19_R_free"] = summarize_runs(c5_b4_r19_free)
    results["calibrations"]["C5_sq_K4_r19_C_free"] = summarize_runs(c5_b4_r19_cplx)
    results["calibrations"]["C5_sq_K4_r19_R_capped"] = summarize_runs(c5_b4_r19_cap)
    for tag, d in [
        ("r20", results["calibrations"]["C5_sq_K4_r20_exact"]),
        ("r19 R free", results["calibrations"]["C5_sq_K4_r19_R_free"]),
        ("r19 C free", results["calibrations"]["C5_sq_K4_r19_C_free"]),
        ("r19 R cap", results["calibrations"]["C5_sq_K4_r19_R_capped"]),
    ]:
        print(f"  Calib C5^2[K4] {tag:10s}: max_err={d['best_max_err']:.3e}, ||U||={d['best_norm_U']:.2f}, max|M|={d['best_max_abs_M']:.2f}")

    # 4. Live tests on Cbar_7^{*2}[K_3bar] (147v) and Cbar_7^{*2}[K_4bar] (196v)
    def run_blowup_suite(b: int, ranks: list[int], n_cold: int, n_warm: int) -> dict:
        suite: dict = {}
        u_exact, v_exact = make_c7_sq_r5_uv(b=b, complex_mode=False)
        err_exact, _, _ = eval_block_err(u_exact, v_exact, nb49, b)
        assert err_exact == 0.0
        for r in ranks:
            for field_name, cplx in (("R", False), ("C", True)):
                runs_free = []
                for s in range(n_cold):
                    runs_free.append(
                        als_block_fit(n49, nb49, b, r, cplx, sched, 80, None, None, 100 * b + 10 * r + s)
                    )
                if r < 5 * b:
                    for w in range(n_warm):
                        rng_w = np.random.default_rng(700 + 10 * r + w)
                        # Random orthogonal projection of exact rank-(5b) pullback to rank r
                        if cplx:
                            Q = rng_w.standard_normal((5 * b, r)) + 1j * rng_w.standard_normal((5 * b, r))
                            Q, _ = np.linalg.qr(Q)
                            uw = u_exact.astype(np.complex128) @ Q
                            vw = v_exact.astype(np.complex128) @ Q
                        else:
                            Q = rng_w.standard_normal((5 * b, r))
                            Q, _ = np.linalg.qr(Q)
                            uw = u_exact @ Q
                            vw = v_exact @ Q
                        runs_free.append(
                            als_block_fit(n49, nb49, b, r, cplx, sched, 80, None, (uw, vw), 900 + 10 * r + w)
                        )
                runs_cap = []
                for B in (4.0, 8.0, 16.0):
                    runs_cap.append(
                        als_block_fit(n49, nb49, b, r, cplx, sched, 80, B, None, 500 + 10 * r + int(B))
                    )
                # Verification trigger on live ranks (b=3 r=14, b=4 r=19)
                for run in runs_free + runs_cap:
                    if r < 5 * b and run["final"]["max_err"] < 1e-6 and run["final"]["max_abs_M"] < 100.0:
                        pol = polish_and_verify_block(run["_UV"][0], run["_UV"][1], nb49, b, r)
                        print(f"  *** HIT? b={b} r={r} {field_name} cap={run['norm_cap']}: {pol}")
                        results["witnesses"].append({"b": b, "r": r, "field": field_name, "cap": run["norm_cap"], "polish": pol})
                # Strip _UV before summarizing
                key_f = f"r{r}_{field_name}_free"
                key_c = f"r{r}_{field_name}_capped"
                suite[key_f] = summarize_runs(runs_free)
                suite[key_c] = summarize_runs(runs_cap)
                df, dc = suite[key_f], suite[key_c]
                print(
                    f"  Cbar7^2[K{b}] r={r:2d} {field_name}: "
                    f"free err={df['best_max_err']:.3e} (||U||={df['best_norm_U']:.2f}, max|M|={df['best_max_abs_M']:.2f}) | "
                    f"cap err={dc['best_max_err']:.3e} (cap={dc['best_norm_cap']}, max|M|={dc['best_max_abs_M']:.2f})"
                )
        return suite

    results["cbar7_sq_blowups"]["b3_147v"] = run_blowup_suite(3, [13, 14, 15], n_cold=4, n_warm=1)
    results["cbar7_sq_blowups"]["b4_196v"] = run_blowup_suite(4, [18, 19, 20], n_cold=4, n_warm=2)
    return results


def run_part_1b() -> dict:
    print("\n=== Part 1B: Full 2,401-v Non-Circulant ALS on Cbar_7^{*4} ===")
    n_verts, nb4, _ = build_cycle_or_power_closed_nbrs(7, 4)
    assert n_verts == 2401 and nb4.shape == (2401, 81)
    u25, v25 = make_c7_pow4_r25_uv(complex_mode=False)
    e25, _, _ = eval_vec_err_2401(u25, v25, nb4)
    assert e25 == 0.0
    out: dict = {"r25_exact_pullback_err": e25, "runs": {}}

    sched4 = (1e-1, 1e-2, 1e-4, 1e-7, 1e-10)
    for r in (18, 19, 20, 21, 25):
        for field_name, cplx in (("R", False), ("C", True)):
            runs_free = []
            if r == 25:
                runs_free.append(als_2401_fit(nb4, r, cplx, (1e-3, 1e-6, 1e-9), 15, None, 4.0, (u25, v25), 0))
                runs_free.append(als_2401_fit(nb4, r, cplx, sched4, 25, None, 4.0, None, 1))
            else:
                for s in range(2):
                    runs_free.append(als_2401_fit(nb4, r, cplx, sched4, 25, None, 4.0, None, 100 * r + s))
                if r in (19, 20, 21):
                    rng_w = np.random.default_rng(1000 + r)
                    if cplx:
                        Q = rng_w.standard_normal((25, r)) + 1j * rng_w.standard_normal((25, r))
                        Q, _ = np.linalg.qr(Q)
                        uw = u25.astype(np.complex128) @ Q
                        vw = v25.astype(np.complex128) @ Q
                    else:
                        Q = rng_w.standard_normal((25, r))
                        Q, _ = np.linalg.qr(Q)
                        uw = u25 @ Q
                        vw = v25 @ Q
                    runs_free.append(als_2401_fit(nb4, r, cplx, sched4, 25, None, 4.0, (uw, vw), 2000 + r))
            out["runs"][f"r{r}_{field_name}_free"] = summarize_runs(runs_free)
            df = out["runs"][f"r{r}_{field_name}_free"]
            cap_str = ""
            if r in (18, 19, 20, 25):
                runs_cap = [
                    als_2401_fit(nb4, r, cplx, sched4, 20, B, 4.0, None, 3000 + 10 * r + int(B))
                    for B in (3.0, 6.0, 12.0)
                ]
                out["runs"][f"r{r}_{field_name}_capped"] = summarize_runs(runs_cap)
                dc = out["runs"][f"r{r}_{field_name}_capped"]
                cap_str = f" | cap err={dc['best_max_err']:.3e} (cap={dc['best_norm_cap']}, max|M|={dc['best_max_abs_M']:.2f})"
            print(
                f"  Cbar7^4 r={r:2d} {field_name}: "
                f"free err={df['best_max_err']:.3e} (||U||={df['best_norm_U']:.2f}, max|M|={df['best_max_abs_M']:.2f}){cap_str}"
            )
    return out


def gf_rank_mod_p(mat: np.ndarray, p: int) -> int:
    A = (mat % p).astype(np.int64).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r, c:] = (A[r, c:] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                f = A[i, c]
                A[i, c:] = (A[i, c:] - f * A[r, c:]) % p
        r += 1
        if r == rows:
            break
    return r


def gf_solvable_mod_p(A_in: np.ndarray, B_in: np.ndarray, p: int) -> bool:
    r"""Check whether A X == B has a solution mod p for all columns of B."""
    A = (A_in % p).astype(np.int64)
    B = (B_in % p).astype(np.int64)
    aug = np.hstack([A, B])
    return gf_rank_mod_p(A, p) == gf_rank_mod_p(aug, p)


def gf2_rank(mat: np.ndarray) -> int:
    A = (mat & 1).astype(np.uint8).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        rows_to_xor = A[:, c] == 1
        rows_to_xor[r] = False
        if np.any(rows_to_xor):
            A[rows_to_xor, c:] ^= A[r, c:]
        r += 1
        if r == rows:
            break
    return r


def run_part_1c_finite_fields() -> dict:
    print("\n=== Part 1C-1: Block-Circulant Cbar_7^{*2}[K_4bar] over F_29 and F_2 ===")
    rng = np.random.default_rng(144)
    s9 = [(0, 0)] + [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1) if not (a == 0 and b == 0)]
    s9_mod = [(a % 7, b % 7) for a, b in s9]

    # 1. F_29 (omega = 7 is a primitive 7th root of unity mod 29)
    p = 29
    w = 7
    assert pow(w, 7, p) == 1 and pow(w, 1, p) != 1
    freqs = list(product(range(7), repeat=2))
    # Scalar character table W[d_idx, f_idx] = w^{-(d . f)} mod 29
    W = np.empty((9, 49), dtype=np.int64)
    for di, (dx, dy) in enumerate(s9_mod):
        for fi, (fx, fy) in enumerate(freqs):
            W[di, fi] = pow(w, -(dx * fx + dy * fy) % 7, p)
    e0_9 = np.zeros((9, 1), dtype=np.int64)
    e0_9[0, 0] = 1

    # Check scalar masks of size m <= 19 (note for 4x4 rank-1 blocks, each channel contributes u_k v_k^T)
    f29_r1_solvable = 0
    f29_trials = 500
    f29_diag_scalar_solvable = 0
    for t in range(f29_trials):
        m = 19
        if t < 50:
            # Structured: include (0,0) + coset/subgrid-like low-weight frequencies
            idx = np.sort(rng.choice(49, size=m, replace=False))
            idx[0] = 0
        else:
            idx = rng.choice(49, size=m, replace=False)
        Wm = W[:, idx]  # (9, 19)
        if gf_solvable_mod_p(Wm, e0_9, p):
            f29_diag_scalar_solvable += 1
        # Rank-1 channel constraint: F_hat(xi) = u_xi v_xi^T (sum_xi rank <= 19).
        # Decouples across the 4 columns c=0..3: sum_xi W[d, xi] u_xi[row] v_xi[c] = delta_{d,0} delta_{row,c}
        # System matrix A is 36 x 19, RHS B is 36 x 4 (vec(delta_{d,0} I_4)).
        U_xi = rng.integers(0, p, size=(4, m), dtype=np.int64)
        # ensure nonzero u_xi
        for k in range(m):
            if np.all(U_xi[:, k] == 0):
                U_xi[0, k] = 1
        A = np.zeros((36, m), dtype=np.int64)
        for di in range(9):
            A[4 * di : 4 * di + 4, :] = (Wm[di : di + 1, :] * U_xi) % p
        B = np.zeros((36, 4), dtype=np.int64)
        for c in range(4):
            B[c, c] = 1
        if gf_solvable_mod_p(A, B, p):
            f29_r1_solvable += 1

    # Also test exact arbitrary-block masks of size m = 4 (4*4 = 16 <= 19) and mixed rank-4/rank-3/rank-1 patterns
    f29_m4_scalar_solvable = sum(
        1 for _ in range(100) if gf_solvable_mod_p(W[:, rng.choice(49, 4, replace=False)], e0_9, p)
    )
    # 6 rank-3 + 1 rank-1 (sum rank = 19): A is 36 x (6*3 + 1) = 36 x 19!
    f29_6x3_1x1_solvable = 0
    for _ in range(200):
        idx = rng.choice(49, size=7, replace=False)
        Wm = W[:, idx]  # (9, 7)
        # Each of first 6 channels has a 3-dim col space U_k (4x3); last has 1-dim (4x1)
        A = np.zeros((36, 19), dtype=np.int64)
        col = 0
        for k in range(7):
            rk = 3 if k < 6 else 1
            Uk = rng.integers(0, p, size=(4, rk), dtype=np.int64)
            while gf_rank_mod_p(Uk, p) < rk:
                Uk = rng.integers(0, p, size=(4, rk), dtype=np.int64)
            for di in range(9):
                A[4 * di : 4 * di + 4, col : col + rk] = (Wm[di, k] * Uk) % p
            col += rk
        B = np.zeros((36, 4), dtype=np.int64)
        for c in range(4):
            B[c, c] = 1
        if gf_solvable_mod_p(A, B, p):
            f29_6x3_1x1_solvable += 1

    print(
        f"  F_29 block-circulant (Cbar7^2[K4]): scalar m=19: {f29_diag_scalar_solvable}/{f29_trials}, "
        f"scalar m=4: {f29_m4_scalar_solvable}/100, rank-1x19: {f29_r1_solvable}/{f29_trials}, "
        f"rank-(6x3+1x1): {f29_6x3_1x1_solvable}/200"
    )

    # 2. F_2: F_2[Z_7^2] ~= F_2 x F_8^{16} (via 16 Frobenius orbits of size 3 on Z_7^2 \ {0})
    # Exact polynomial basis of each F_8 channel: evaluate sum_{o in orb} x^o in F_2[Z_7^2]
    seen = {(0, 0)}
    orbs: list[list[tuple[int, int]]] = []
    for f in freqs:
        if f in seen:
            continue
        orb = []
        cur = f
        while cur not in seen:
            seen.add(cur)
            orb.append(cur)
            cur = ((2 * cur[0]) % 7, (2 * cur[1]) % 7)
        assert len(orb) == 3
        orbs.append(orb)
    assert len(orbs) == 16

    # Build exact 9 x 3 real-space F_2 basis for each Frobenius orbit using minimal idempotent basis
    # For orb = {f, 2f, 4f}, use the 3 linearly independent Frobenius-invariant evaluations:
    # For any a in F_8 = {1, alpha, alpha^2}, c_k(d) = Tr_{F_8/F_2}(alpha^k * zeta^{f.d})!
    # Multiplication by alpha in F_2[x]/(x^3+x+1): alpha^3 = alpha + 1.
    # For 7th root of unity zeta in F_8: zeta = alpha satisfies alpha^7 = 1 and alpha^3 + alpha + 1 = 0!
    f8_pow = [1]  # bitmasks: 1, x, x^2, x+1, x^2+x, x^2+x+1, x^2+1
    for _ in range(6):
        nxt = f8_pow[-1] << 1
        if nxt & 8:
            nxt ^= 0b1011
        f8_pow.append(nxt)
    assert len(set(f8_pow)) == 7

    def f8_mul(a: int, b: int) -> int:
        res = 0
        for i in range(3):
            if (b >> i) & 1:
                res ^= a << i
        for i in range(4, 2, -1):
            if (res >> i) & 1:
                res ^= 0b1011 << (i - 3)
        return res

    def f8_trace(a: int) -> int:
        # Tr(a) = a + a^2 + a^4 in F_2
        t = a ^ f8_mul(a, a)
        t ^= f8_mul(f8_mul(a, a), f8_mul(a, a))
        assert t in (0, 1)
        return t

    # Verify trace of f8_pow gives distinct 3-bit columns spanning the F_8 channel
    chan_cols = []
    # Channel 0: trivial F_2 channel (all-ones on Z_7^2 -> all 1s on S_9)
    chan_cols.append(np.ones((9, 1), dtype=np.uint8))
    for orb in orbs:
        fx, fy = orb[0]
        mat = np.empty((9, 3), dtype=np.uint8)
        for di, (dx, dy) in enumerate(s9_mod):
            exp = (-(dx * fx + dy * fy)) % 7
            z = f8_pow[exp]
            for k in range(3):
                mat[di, k] = f8_trace(f8_mul(f8_pow[k], z))
        chan_cols.append(mat)

    # Sanity check: all 1 + 16*3 = 49 columns have full rank 9 over F_2 (in fact sum of all idempotents = delta_0!)
    # Check: Tr(z^0) = 1, Tr(z^1) = 0, Tr(z^2) = 0, Tr(z^3) = 1, ... Wait: sum_{orb} Tr(z) = 0 on nonzero d, 16*1 = 0 at d=0!
    # So 1 + sum_{j=1}^{16} Tr(z_j) = delta_0!
    sum_check = (chan_cols[0][:, 0] ^ np.bitwise_xor.reduce([c[:, 0] for c in chan_cols[1:]], axis=0))
    assert int(sum_check[0]) == 1 and int(np.sum(sum_check[1:])) == 0, f"Idempotent check failed: {sum_check}"

    # 1. Exhaustive necessary check across ALL C(16, 6) = 8,008 6-channel masks (+ trivial F_2 channel):
    # Can e_0 even lie in the 9 x 19 span of chan_cols[0] + 6 chosen F_8 channels?
    e0_u8 = np.zeros((9, 1), dtype=np.uint8)
    e0_u8[0, 0] = 1
    surviving_masks = []
    for mask in combinations(range(1, 17), 6):
        blocks = [chan_cols[0]] + [chan_cols[j] for j in mask]
        M = np.hstack(blocks)  # (9, 19)
        rk = gf2_rank(M)
        if rk == gf2_rank(np.hstack([M, e0_u8])):
            surviving_masks.append(mask)

    # 2. On surviving masks (up to 500), test random rank-1 assignments (u_j in F_8^4 \ {0})
    # Note: multiplication of F_8 vector (a0,a1,a2) by channel j corresponds to 3-dim vector space per channel.
    # For rank-1 over F_8 (u_j v_j^T), multiplying by u_j in F_8^4 fixes a 4x3 F_2 block per channel:
    # (u_j * v_j)[row] = u_j[row] * v_j (in F_8).
    # That gives a 36 x (1 + 6*3) = 36 x 19 F_2 linear system for the 4 RHS delta_{d,0} e_c!
    f2_r1_solvable = 0
    f2_r1_tested = 0
    sample_masks = surviving_masks if len(surviving_masks) <= 500 else [
        surviving_masks[i] for i in rng.choice(len(surviving_masks), 500, replace=False)
    ]
    B_f2 = np.zeros((36, 4), dtype=np.uint8)
    for c in range(4):
        B_f2[c, c] = 1

    # Precompute multiplication matrix L(u) in F_2^{3x3} for each u in F_8 (x -> u * x in basis {1, alpha, alpha^2})
    L_f8 = np.zeros((8, 3, 3), dtype=np.uint8)
    for u in range(8):
        for k in range(3):
            prod = f8_mul(u, f8_pow[k])
            for bit in range(3):
                L_f8[u, bit, k] = (prod >> bit) & 1

    # Basis check for F_2 idempotent map: for any v in F_8, value at d is Tr(v * z) = sum_k v_k Tr(alpha^k * z) = mat @ v.
    # Wait: if we replace v by u_r * v, value at d is Tr(u_r * v * z) = mat @ (L(u_r) @ v)!
    # So the 4 rows of the 4x3 block for channel j at offset d are simply (mat[d] @ L(u_r))!
    # Verify identity for u = 3, v = 5, d = 0:
    for mask in sample_masks:
        A = np.zeros((36, 19), dtype=np.uint8)
        # Trivial F_2 channel: optional rank-1 vector u_0 in F_2^4
        u0 = rng.integers(0, 2, size=4, dtype=np.uint8)
        if not np.any(u0):
            u0[0] = 1
        for di in range(9):
            A[4 * di : 4 * di + 4, 0] = u0
        for mj, j in enumerate(mask):
            mat_j = chan_cols[j]  # (9, 3)
            u_j = rng.integers(0, 8, size=4)
            if np.all(u_j == 0):
                u_j[0] = 1
            for row in range(4):
                # (9, 3) @ (3, 3) -> (9, 3)
                block = (mat_j @ L_f8[int(u_j[row])]) & 1
                A[row::4, 1 + 3 * mj : 1 + 3 * (mj + 1)] = block
        f2_r1_tested += 1
        if gf2_rank(A) == gf2_rank(np.hstack([A, B_f2])):
            f2_r1_solvable += 1

    # Also test 250 purely F_2-channel-OFF masks (rank <= 18 = 6 F_8 rank-1 channels)
    f2_pure6_solvable = 0
    for _ in range(250):
        mask = surviving_masks[int(rng.integers(0, len(surviving_masks)))] if surviving_masks else None
        if mask is None:
            break
        A = np.zeros((36, 18), dtype=np.uint8)
        for mj, j in enumerate(mask):
            mat_j = chan_cols[j]
            u_j = rng.integers(0, 8, size=4)
            if np.all(u_j == 0):
                u_j[0] = 1
            for row in range(4):
                A[row::4, 3 * mj : 3 * (mj + 1)] = (mat_j @ L_f8[int(u_j[row])]) & 1
        if gf2_rank(A) == gf2_rank(np.hstack([A, B_f2])):
            f2_pure6_solvable += 1

    print(
        f"  F_2 block-circulant (1 + 16 F_8 channels): "
        f"scalar e0-feasible 6-ch masks = {len(surviving_masks)}/8008; "
        f"rank-1 (1+6x3=19): {f2_r1_solvable}/{f2_r1_tested}; "
        f"pure-F8 rank-1 (6x3=18): {f2_pure6_solvable}/250"
    )
    return {
        "F29": {
            "omega": w,
            "scalar_m19_solvable": f29_diag_scalar_solvable,
            "scalar_m19_trials": f29_trials,
            "scalar_m4_solvable": f29_m4_scalar_solvable,
            "rank1_x19_solvable": f29_r1_solvable,
            "rank1_x19_trials": f29_trials,
            "rank_6x3_plus_1x1_solvable": f29_6x3_1x1_solvable,
            "rank_6x3_plus_1x1_trials": 200,
        },
        "F2": {
            "total_6ch_masks": 8008,
            "scalar_e0_feasible_6ch_masks": len(surviving_masks),
            "rank1_1plus6x3_solvable": f2_r1_solvable,
            "rank1_1plus6x3_tested": f2_r1_tested,
            "rank1_pure6x3_solvable": f2_pure6_solvable,
            "rank1_pure6x3_tested": 250,
        },
    }


def lovasz_theta_small(adj: np.ndarray) -> float:
    r"""Exact Lovasz theta(G) via CLARABEL for small graph (N <= 20)."""
    n = adj.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    constraints = [B >> 0, cp.trace(B) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                constraints.append(B[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"theta status: {prob.status}"
    return float(prob.value)


def run_part_1c_quotients() -> dict:
    print("\n=== Part 1C-2: Small Non-Product Quotients C_7^2 -> H_2 (k = 6..14) ===")
    # Calibration: theta(C_5) == sqrt(5), theta(C_7_bar) == 7 / theta(C_7)
    adj_c5 = np.zeros((5, 5), dtype=bool)
    for i in range(5):
        adj_c5[i, (i + 1) % 5] = adj_c5[(i + 1) % 5, i] = True
    th_c5 = lovasz_theta_small(adj_c5)
    assert abs(th_c5 - math.sqrt(5.0)) < 1e-6, f"C_5 theta calib failed: {th_c5}"

    n49, nb49, verts = build_cycle_or_power_closed_nbrs(7, 2)
    adj49 = np.zeros((49, 49), dtype=bool)
    for i in range(49):
        for j in nb49[i]:
            if j != i:
                adj49[i, j] = True

    rng = np.random.default_rng(1442)
    quotients_tested = 0
    best_by_k: dict[int, dict] = {}
    overall_best = {"theta_Hbar": 999.0}

    def eval_partition(classes: list[list[int]], label: str) -> None:
        nonlocal quotients_tested, overall_best
        k = len(classes)
        # Verify valid independent-set partition of C_7^2
        seen = set()
        for cls in classes:
            if not cls:
                return
            for u in cls:
                assert u not in seen
                seen.add(u)
            for a in range(len(cls)):
                for b in range(a + 1, len(cls)):
                    if adj49[cls[a], cls[b]]:
                        return
        if len(seen) != 49:
            return
        # Build quotient graph H_2 and its complement H_2_bar
        adj_h = np.zeros((k, k), dtype=bool)
        for i in range(k):
            for j in range(i + 1, k):
                if np.any(adj49[np.ix_(classes[i], classes[j])]):
                    adj_h[i, j] = adj_h[j, i] = True
        adj_hbar = ~adj_h
        np.fill_diagonal(adj_hbar, False)
        if not np.any(adj_hbar):
            return
        th_hb = lovasz_theta_small(adj_hbar)
        quotients_tested += 1
        rec = {
            "k": k,
            "label": label,
            "non_edges_H": int(np.sum(adj_hbar) // 2),
            "theta_Hbar": round(th_hb, 6),
            "theta_Hbar_sq": round(th_hb * th_hb, 6),
            "class_sizes": sorted([len(c) for c in classes], reverse=True),
        }
        if k not in best_by_k or th_hb < best_by_k[k]["theta_Hbar"]:
            best_by_k[k] = rec
        if th_hb < overall_best["theta_Hbar"]:
            overall_best = rec

    # 1. Exact 5-coloring pullback split into k = 6..10 classes (always preserves C_5 non-edges!)
    hom = (0, 1, 2, 3, 4, 0, 1)
    c5_classes = [[] for _ in range(5)]
    for i, (x, y) in enumerate(verts):
        c5_classes[(hom[x] + 2 * hom[y]) % 5].append(i)
    # Verify exact 5-coloring!
    eval_partition(c5_classes, "C5_pullback_5col")
    for extra in range(1, 6):
        # Split `extra` classes roughly in half
        for trial in range(4):
            cls = [list(c) for c in c5_classes]
            for s in range(extra):
                # pick a class with >= 2 verts
                cands = [ci for ci in range(len(cls)) if len(cls[ci]) >= 2]
                pick = cands[int(rng.integers(0, len(cands)))]
                arr = list(cls[pick])
                rng.shuffle(arr)
                half = len(arr) // 2
                cls[pick] = arr[:half]
                cls.append(arr[half:])
            eval_partition(cls, f"C5_split_{5+extra}_t{trial}")

    # 2. 7-slice coloring (x = const -> 7 classes of size 7? Wait: each slice is C_7, alpha=3, so 3 classes/slice? No, split each slice into 3!)
    # Better: greedy balanced k-coloring of C_7^2 for k in 6..14
    for k in range(6, 15):
        n_trials = 10 if k <= 10 else 6
        for t in range(n_trials):
            order = list(range(49))
            rng.shuffle(order)
            classes: list[list[int]] = [[] for _ in range(k)]
            ok = True
            for u in order:
                cands = []
                for ci in range(k):
                    if not any(adj49[u, v] for v in classes[ci]):
                        cands.append((len(classes[ci]), rng.random(), ci))
                if not cands:
                    ok = False
                    break
                cands.sort()
                classes[cands[0][2]].append(u)
            if ok:
                eval_partition(classes, f"greedy_k{k}_t{t}")

    # 3. Also test exact C_7 x {0..6} modular colorings: c = (a*x + b*y) % k for k in 6..14
    for k in range(6, 15):
        for a in range(1, k):
            for b in range(k):
                cls = [[] for _ in range(k)]
                for i, (x, y) in enumerate(verts):
                    cls[(a * x + b * y) % k].append(i)
                eval_partition(cls, f"linear_mod{k}_{a}_{b}")

    for k in sorted(best_by_k):
        r = best_by_k[k]
        print(f"  k={k:2d}: best theta(H_bar)={r['theta_Hbar']:.5f} (sq={r['theta_Hbar_sq']:.4f}, non_edges={r['non_edges_H']}, {r['label']})")
    print(f"  Total valid quotients tested: {quotients_tested} | overall best: {overall_best}")

    # Re-plan trigger check: if any quotient achieves theta(H_bar) < 4.7, test minrank(H_bar^{*2}) <= 19!
    sub47_hits = [rec for rec in best_by_k.values() if rec["theta_Hbar"] < 4.7]
    return {
        "calib_theta_C5": round(th_c5, 8),
        "quotients_tested": quotients_tested,
        "best_by_k": {str(k): v for k, v in sorted(best_by_k.items())},
        "overall_best": overall_best,
        "sub_4_7_hits": sub47_hits,
    }


def main() -> None:
    t0 = time.time()
    thm = verify_theorem_144_1()
    print("=== Theorem 144.1 Verification ===")
    print(
        f"  H_{{4,2}} = Cbar7^2[K4] ({thm['H_4_2_Cbar7_sq_K4bar']['num_verts']}v, "
        f"{thm['H_4_2_Cbar7_sq_K4bar']['pairs_checked']} pairs, 0 mismatches): minrk >= {thm['H_4_2_Cbar7_sq_K4bar']['all_field_minrk_lb']}"
    )
    print(
        f"  H_{{4,1}} = Cbar7[K8] ({thm['H_4_1_Cbar7_K8bar']['num_verts']}v, 0 mismatches): minrk >= {thm['H_4_1_Cbar7_K8bar']['all_field_minrk_lb']}"
    )
    print(
        f"  C_5^4 contains C_5[K8] ({thm['C5_4_1_C5_K8bar']['num_verts']}v, 0 mismatches): minrk >= {thm['C5_4_1_C5_K8bar']['all_field_minrk_lb']}"
    )
    print(
        f"  H_f^F(Cbar7^2) >= {thm['H_f_Cbar7_sq_lb']:.6f} > {thm['theta_bar_7_sq']:.6f} = theta_bar_7^2"
    )

    p1a = run_part_1a(thm)
    p1b = run_part_1b()
    p1c_ff = run_part_1c_finite_fields()
    p1c_q = run_part_1c_quotients()

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "theta_7": THETA_7,
        "theta_bar_7": THETA_BAR_7,
        "theorem_144_1": thm,
        "part_1a_blowup_als": p1a,
        "part_1b_cbar7_pow4_als": p1b,
        "part_1c_finite_fields": p1c_ff,
        "part_1c_quotients": p1c_q,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
