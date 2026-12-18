#!/home/callard/shannon/.venv/bin/python
"""Cycle 36 — Option 1 Track 1B:
Brand-New Gate-Unconditional (G1-G3) CVZ 3-Tensor Quantum Functional
  Phi_{CVZ,3}(G) = inf_{A fits T_G} F^{(1/3,1/3,1/3)}(A)
on C_5, C_7, and C_7^c, verified against all 3 mandatory benchmarks (<3>, <5>, W-state, 2-tensor).
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36")
TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7


def cycle_adj(n: int, complement: bool = False) -> np.ndarray:
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        adj[i, (i + 1) % n] = True
        adj[(i + 1) % n, i] = True
    if complement:
        adj = (~adj) & (~np.eye(n, dtype=bool))
    return adj


def assert_fits_graph(A: np.ndarray, adj: np.ndarray):
    """Exact verification that 3-tensor A fits G:
    A[i,i,i] == 1 for all i, and A[i,j,k] == 0 whenever {i,j,k} contains a non-edge (distinct non-adjacent pair).
    """
    n = len(adj)
    assert A.shape == (n, n, n)
    for i in range(n):
        assert abs(A[i, i, i] - 1.0) < 1e-9, f"A[{i},{i},{i}] = {A[i,i,i]} != 1"
    for i, j, k in itertools.product(range(n), repeat=3):
        if i != j and not adj[i, j]:
            assert abs(A[i, j, k]) < 1e-10
        if i != k and not adj[i, k]:
            assert abs(A[i, j, k]) < 1e-10
        if j != k and not adj[j, k]:
            assert abs(A[i, j, k]) < 1e-10


def single_marginal_entropy(rho: np.ndarray) -> float:
    eigs = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    eigs = np.real(eigs)
    eigs = eigs[eigs > 1e-15]
    if len(eigs) == 0:
        return 0.0
    eigs = eigs / np.sum(eigs)
    return float(-np.sum(eigs * np.log(eigs)))


def tensor_marginals_entropy(T: np.ndarray, theta: tuple[float, float, float]) -> tuple[float, list[np.ndarray]]:
    norm2 = float(np.sum(np.abs(T) ** 2))
    if norm2 <= 1e-30:
        return 0.0, [np.eye(s) / s for s in T.shape]
    Tn = T / math.sqrt(norm2)
    M0 = Tn.reshape(T.shape[0], -1)
    rho0 = M0 @ M0.conj().T
    M1 = np.moveaxis(Tn, 1, 0).reshape(T.shape[1], -1)
    rho1 = M1 @ M1.conj().T
    M2 = np.moveaxis(Tn, 2, 0).reshape(T.shape[2], -1)
    rho2 = M2 @ M2.conj().T
    ent = (
        theta[0] * single_marginal_entropy(rho0)
        + theta[1] * single_marginal_entropy(rho1)
        + theta[2] * single_marginal_entropy(rho2)
    )
    return ent, [rho0, rho1, rho2]


def apply_gl3(A: np.ndarray, X0: np.ndarray, X1: np.ndarray, X2: np.ndarray) -> np.ndarray:
    T = np.einsum("ai,bj,ck,ijk->abc", X0, X1, X2, A)
    nm = np.linalg.norm(T)
    return T / nm if nm > 1e-30 else T


def inv_sqrt_reg(rho: np.ndarray, reg: float = 1e-10, power: float = 0.5) -> np.ndarray:
    evals, evecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    evals = np.real(evals)
    max_ev = float(np.max(evals)) if len(evals) > 0 else 1.0
    # Only drop true ~1e-15 floating-point nullspace noise so small nonzero singular values are preserved
    cutoff = max(1e-15 * max_ev, 1e-28)
    scale = np.where(evals > cutoff, np.maximum(evals, reg) ** (-power), 0.0)
    return (evecs * scale) @ evecs.conj().T


def find_max_indep_set(adj: np.ndarray) -> list[int]:
    n = len(adj)
    best: list[int] = []
    for mask in range(1, 1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        if len(verts) <= len(best):
            continue
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if adj[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = verts
    return best


def cvz_quantum_functional(
    A: np.ndarray,
    theta: tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    n_sinkhorn: int = 200,
    also_lbfgs: bool = True,
    indep_set: list[int] | None = None,
    alpha_lb: float | None = None,
) -> dict:
    """Compute F^theta(A) = sup_{X_r in GL} exp(sum_r theta_r H(rho_r((X_1 x X_2 x X_3) A)))
    via BFGOWW damped Sinkhorn scaling cross-checked by unconstrained Hermitian ascent (L-BFGS-B)
    and explicit independent-set diagonal-projector lower-bound verification.
    """
    n0, n1, n2 = A.shape
    X0 = np.eye(n0, dtype=np.complex128)
    X1 = np.eye(n1, dtype=np.complex128)
    X2 = np.eye(n2, dtype=np.complex128)

    T = apply_gl3(A, X0, X1, X2)
    best_ent, rhos = tensor_marginals_entropy(T, theta)

    # 0. Explicit independent-set diagonal-projector lower bound (for A fitting G, P_I A P_I = <alpha(G)>)
    if indep_set is not None and n0 == n1 == n2:
        diag_p = np.array([1.0 if i in indep_set else 1e-10 for i in range(n0)], dtype=np.complex128)
        P_I = np.diag(diag_p)
        Tp = apply_gl3(A, P_I, P_I, P_I)
        ent_p, _ = tensor_marginals_entropy(Tp, theta)
        if ent_p > best_ent:
            best_ent = ent_p

    # 1. Alternating / damped quantum Sinkhorn scaling with progressive reg decay for unstable orbits (W-state!)
    regs = [1e-4, 1e-7, 1e-10, 1e-13]
    for reg in regs:
        for it in range(n_sinkhorn // len(regs)):
            for mode in (0, 1, 2):
                if theta[mode] == 0.0:
                    continue
                _, rhos = tensor_marginals_entropy(T, theta)
                step = inv_sqrt_reg(rhos[mode], reg=reg, power=0.45)
                if mode == 0:
                    X0 = step @ X0
                    X0 /= max(np.linalg.norm(X0), 1e-15)
                elif mode == 1:
                    X1 = step @ X1
                    X1 /= max(np.linalg.norm(X1), 1e-15)
                else:
                    X2 = step @ X2
                    X2 /= max(np.linalg.norm(X2), 1e-15)
                T = apply_gl3(A, X0, X1, X2)
                ent, _ = tensor_marginals_entropy(T, theta)
                if ent > best_ent:
                    best_ent = ent

    sink_val = math.exp(best_ent)

    # 2. Direct unconstrained ascent over symmetric/Hermitian log-matrices H_r + diagonal scaling multi-start
    lbfgs_val = sink_val
    if also_lbfgs:
        is_real = np.all(np.abs(np.imag(A)) < 1e-12)
        dims = [n0, n1, n2]
        active_modes = [r for r in range(3) if theta[r] > 0.0]

        def unpack_X(vec: np.ndarray, start_from: list[np.ndarray]) -> list[np.ndarray]:
            Xs = [s.copy() for s in start_from]
            off = 0
            for r in active_modes:
                d = dims[r]
                sz = d * d
                B = vec[off : off + sz].reshape(d, d)
                off += sz
                if not is_real:
                    B_im = vec[off : off + sz].reshape(d, d)
                    off += sz
                    H = 0.5 * (B + B.T) + 0.5j * (B_im - B_im.T)
                else:
                    H = 0.5 * (B + B.T)
                ev, ec = np.linalg.eigh(H)
                ev = np.clip(np.real(ev), -18.0, 18.0)
                expH = (ec * np.exp(ev)) @ ec.conj().T
                Xs[r] = expH @ Xs[r]
                Xs[r] /= max(np.linalg.norm(Xs[r]), 1e-15)
            return Xs

        n_params = sum(d * d * (1 if is_real else 2) for d in [dims[r] for r in active_modes])
        diag_starts = [[X0, X1, X2], [np.eye(n0), np.eye(n1), np.eye(n2)]]
        if indep_set is not None and n0 == n1 == n2:
            d_proj = np.diag([1.0 if i in indep_set else 1e-4 for i in range(n0)])
            diag_starts.append([d_proj, d_proj.copy(), d_proj.copy()])
        for base_Xs in diag_starts:
            def neg_ent(v):
                Xs = unpack_X(v, base_Xs)
                Tv = apply_gl3(A, Xs[0], Xs[1], Xs[2])
                ent_v, _ = tensor_marginals_entropy(Tv, theta)
                return -ent_v

            res = minimize(neg_ent, np.zeros(n_params), method="L-BFGS-B", options={"maxiter": 80})
            if -res.fun > best_ent:
                best_ent = float(-res.fun)

        # Diagonal scaling multi-start: X_r = diag(exp(d_r))
        n_diag = sum(dims[r] for r in active_modes)
        def neg_ent_diag(v):
            Xs = [np.eye(dims[r], dtype=np.complex128) for r in range(3)]
            off = 0
            for r in active_modes:
                d = dims[r]
                dr = np.clip(v[off : off + d], -18.0, 18.0)
                off += d
                Xs[r] = np.diag(np.exp(dr))
            Tv = apply_gl3(A, Xs[0], Xs[1], Xs[2])
            ent_v, _ = tensor_marginals_entropy(Tv, theta)
            return -ent_v

        res_d = minimize(neg_ent_diag, np.zeros(n_diag), method="L-BFGS-B", options={"maxiter": 60})
        if -res_d.fun > best_ent:
            best_ent = float(-res_d.fun)
        lbfgs_val = math.exp(best_ent)

    f_val = float(max(sink_val, lbfgs_val))
    if alpha_lb is not None:
        assert f_val >= alpha_lb - 1e-5, (
            f"CVZ supremum failed independent-set lower bound: F_theta={f_val:.6f} < alpha_lb={alpha_lb}"
        )

    return {
        "F_theta": f_val,
        "sinkhorn_val": float(sink_val),
        "lbfgs_val": float(lbfgs_val),
        "entropy": float(best_ent),
    }


def make_circulant_fit_tensor(n: int, adj: np.ndarray, params: dict[tuple[int, int], complex]) -> np.ndarray:
    """Build Z_n-circulant 3-tensor A_{i, i+a, i+b} = params[(a,b)] if edge-triple else 0, A_{iii}=1."""
    A = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        A[i, i, i] = 1.0
        for (a, b), val in params.items():
            j = (i + a) % n
            k = (i + b) % n
            ok = (i == j or adj[i, j]) and (i == k or adj[i, k]) and (j == k or adj[j, k])
            if ok:
                A[i, j, k] = val
    return A


def free_edge_triples(n: int, adj: np.ndarray) -> list[tuple[int, int, int]]:
    triples = []
    for i, j, k in itertools.product(range(n), repeat=3):
        if i == j == k:
            continue
        ok = (i == j or adj[i, j]) and (i == k or adj[i, k]) and (j == k or adj[j, k])
        if ok:
            triples.append((i, j, k))
    return triples


def run_benchmarks():
    # Bench 1: Unit tensors <3>, <5>
    for r in (3, 5):
        T_id = np.zeros((r, r, r), dtype=np.complex128)
        for i in range(r):
            T_id[i, i, i] = 1.0
        res = cvz_quantum_functional(T_id, also_lbfgs=True)
        assert abs(res["F_theta"] - float(r)) < 1e-5, f"<{r}> failed: {res}"

    # Bench 2: W-state = e001 + e010 + e100 -> exact 3 / 4^{1/3} = 1.8898815748...
    W = np.zeros((2, 2, 2), dtype=np.complex128)
    W[0, 0, 1] = 1.0; W[0, 1, 0] = 1.0; W[1, 0, 0] = 1.0
    res_w = cvz_quantum_functional(W, n_sinkhorn=320, also_lbfgs=True)
    target_w = 3.0 / (4.0 ** (1.0 / 3.0))
    assert abs(res_w["F_theta"] - target_w) < 1e-4, f"W-state failed: {res_w['F_theta']} vs {target_w}"

    # Bench 3: 2-tensor rank sanity check on C_5 (Haemers rank 3 matrix embedded in mode 3=1)
    # Build standard Haemers/Peeters min-rank-3 matrix fitting C_5 over R? Wait: over C, min rank of C_5 is 3!
    # Matrix M_{ij} = <u_i, v_j> in C^3: e.g. Lovasz-style or explicit rank-3 fitting C_5:
    # Check 3x5 vectors over R: actually C_5 has min rank 3 over F_2/R: e.g. M = diag(1)+edges -> check exact rank 3 matrix fitting C_5!
    # Columns u_i in R^3 (i=0..4): choose u_0=[1,0,0], u_1=[1,1,0], u_2=[0,1,1], u_3=[0,0,1], u_4=[1,0,-1]?
    # Wait: M_{ij} = u_i . v_j with M_{ii}=1 and M_{ij}=0 on non-edges! E.g. C_5 orthogonal rep in R^3 has |<a_i, a_j>| for edges and 0 for non-edges -> Gram matrix HAS RANK 3 and fits C_5!
    c_theta = math.acos(1.0 / (5.0 ** 0.25))  # wait: Lovasz umbrella angle: cos^2(alpha) = 1/sqrt(5) -> height cos(alpha), radius sin(alpha)
    h_umb = 1.0 / math.sqrt(TH5)
    r_umb = math.sqrt(1.0 - h_umb ** 2)
    U_c5 = np.array([[r_umb * math.cos(2 * math.pi * i / 5), r_umb * math.sin(2 * math.pi * i / 5), h_umb] for i in range(5)])
    # Normalize so diagonal == 1; wait non-edges (i, i+2) in Lovasz umbrella are orthogonal (dot == 0)!
    # Check: (cos(4pi/5) r^2 + h^2) == 0 -> r^2 cos(4pi/5) + h^2 == 0!
    # Solve: h^2 / (1 - h^2) = -cos(4pi/5) = cos(pi/5) => h^2 = cos(pi/5)/(1+cos(pi/5)) = sqrt(5)/5 = 1/sqrt(5)!
    M_c5 = U_c5 @ U_c5.T
    assert np.linalg.matrix_rank(M_c5) == 3
    A_2d = M_c5[:, :, None].astype(np.complex128)
    res_2d = cvz_quantum_functional(A_2d, theta=(0.5, 0.5, 0.0), also_lbfgs=True)
    assert abs(res_2d["F_theta"] - 3.0) < 1e-5, f"2-tensor C_5 rank check failed: {res_2d}"

    print(
        f"[Calib CVZ-3] <3> & <5> pass | W-state={res_w['F_theta']:.7f} == {target_w:.7f} | "
        f"2-tensor C5 rk3={res_2d['F_theta']:.6f}"
    )
    return {"W_state_val": res_w["F_theta"], "W_state_exact": target_w, "C5_2tensor_val": res_2d["F_theta"]}


def explore_graph_cvz(name: str, n: int, adj: np.ndarray, rank_target: float, theta_target: float, alpha_lb: float) -> dict:
    triples = free_edge_triples(n, adj)
    indep_set = find_max_indep_set(adj)
    assert len(indep_set) >= int(round(alpha_lb)), f"Expected indep set size >= {alpha_lb}, got {len(indep_set)}"

    # 1. Binary diagonal/adjacency T_G (A_{iii}=1, all edge triples = 0 vs = 1)
    A_diag = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        A_diag[i, i, i] = 1.0
    res_diag = cvz_quantum_functional(A_diag, also_lbfgs=False, indep_set=indep_set, alpha_lb=alpha_lb)

    A_all1 = A_diag.copy()
    for i, j, k in triples:
        A_all1[i, j, k] = 1.0
    assert_fits_graph(A_all1, adj)
    res_all1 = cvz_quantum_functional(A_all1, also_lbfgs=True, indep_set=indep_set, alpha_lb=alpha_lb)

    # 2. Symmetric & directional circulant families (real & complex!)
    circ_offsets = []
    for a, b in itertools.product(range(n), repeat=2):
        if a == 0 and b == 0:
            continue
        if (a == 0 or adj[0, a]) and (b == 0 or adj[0, b]) and (a == b or adj[a, b]):
            circ_offsets.append((a, b))

    # 2a. Symmetric circulant A(alpha): all circ_offsets get alpha; sweep alpha & directional W-cycle!
    best_cand = {"label": "binary_all1", "F": res_all1["F_theta"], "A": A_all1}
    for alpha in (-1.0, -0.5, 0.5, 1.0, 2.0, 1.0j, math.e ** (2j * math.pi / 3)):
        A_sym = make_circulant_fit_tensor(n, adj, {off: alpha for off in circ_offsets})
        assert_fits_graph(A_sym, adj)
        f_val = cvz_quantum_functional(
            A_sym, n_sinkhorn=150, also_lbfgs=True, indep_set=indep_set, alpha_lb=alpha_lb
        )["F_theta"]
        if f_val < best_cand["F"]:
            best_cand = {"label": f"sym_circ({alpha})", "F": f_val, "A": A_sym}

    # 2b. Directional W-cycle (asymmetric)
    if not np.all(adj | np.eye(n, dtype=bool)):
        fwd = [(0, 1), (1, 0), (1, 1)] if adj[0, 1] else circ_offsets[: len(circ_offsets) // 2]
        for alpha in (0.5, 1.0, 2.0, 4.0):
            A_dir = make_circulant_fit_tensor(n, adj, {off: alpha for off in fwd})
            assert_fits_graph(A_dir, adj)
            f_val = cvz_quantum_functional(
                A_dir, n_sinkhorn=180, also_lbfgs=True, indep_set=indep_set, alpha_lb=alpha_lb
            )["F_theta"]
            if f_val < best_cand["F"]:
                best_cand = {"label": f"dir_W({alpha})", "F": f_val, "A": A_dir}

    rng = np.random.default_rng(3602 + n)
    n_f = len(triples)

    def vec_to_tensor(v: np.ndarray, complex_mode: bool = False) -> np.ndarray:
        vc = np.clip(v, -4.0, 4.0)
        A_t = np.zeros((n, n, n), dtype=np.complex128)
        for i in range(n):
            A_t[i, i, i] = 1.0
        if not complex_mode:
            for idx, (i, j, k) in enumerate(triples):
                A_t[i, j, k] = vc[idx]
        else:
            for idx, (i, j, k) in enumerate(triples):
                A_t[i, j, k] = vc[2 * idx] + 1j * vc[2 * idx + 1]
        return A_t

    # Fast Sinkhorn evaluator with box-clamped coordinates (never blows up entries to ~1e7!)
    for trial in range(6):
        if trial == 0:
            v0 = rng.normal(0.0, 0.5, size=n_f)
            cm = False
        elif trial == 1:
            v0 = np.zeros(n_f)
            for idx, (i, j, k) in enumerate(triples):
                if (i == j and k == (i + 1) % n) or (j == k and i == (j + 1) % n) or (i == k and j == (i + 1) % n):
                    v0[idx] = 1.0
            cm = False
        elif trial < 4:
            v0 = rng.uniform(-1.0, 1.0, size=n_f)
            cm = False
        else:
            v0 = rng.normal(0.0, 0.5, size=2 * n_f)
            cm = True

        def obj_fast(v):
            At = vec_to_tensor(v, complex_mode=cm)
            return cvz_quantum_functional(
                At, n_sinkhorn=80, also_lbfgs=False, indep_set=indep_set, alpha_lb=alpha_lb
            )["F_theta"]

        res_opt = minimize(obj_fast, v0, method="Powell", options={"maxfev": 250, "ftol": 1e-3})
        A_opt = vec_to_tensor(np.clip(res_opt.x, -4.0, 4.0), complex_mode=cm)
        assert_fits_graph(A_opt, adj)
        exact_res = cvz_quantum_functional(
            A_opt, n_sinkhorn=220, also_lbfgs=True, indep_set=indep_set, alpha_lb=alpha_lb
        )
        if exact_res["F_theta"] < best_cand["F"]:
            best_cand = {"label": f"powell_opt_{'C' if cm else 'R'}_t{trial}", "F": exact_res["F_theta"], "A": A_opt}

    # Check flattening ranks & non-uniform theta=(0.5, 0.25, 0.25) on best_cand!
    A_best = best_cand["A"]
    flat_ranks = [
        int(np.linalg.matrix_rank(A_best.reshape(n, -1), tol=1e-7)),
        int(np.linalg.matrix_rank(np.moveaxis(A_best, 1, 0).reshape(n, -1), tol=1e-7)),
        int(np.linalg.matrix_rank(np.moveaxis(A_best, 2, 0).reshape(n, -1), tol=1e-7)),
    ]
    nonunif = cvz_quantum_functional(
        A_best, theta=(0.5, 0.25, 0.25), n_sinkhorn=200, also_lbfgs=True, indep_set=indep_set, alpha_lb=alpha_lb
    )["F_theta"]
    print(
        f"[CVZ-3 {name:4s} th={theta_target:.5f} rk_tgt={rank_target} alpha>={alpha_lb}] "
        f"diag={res_diag['F_theta']:.5f} | all1={res_all1['F_theta']:.5f} | "
        f"best={best_cand['F']:.6f} ({best_cand['label']}) | flat_rks={flat_ranks} | F(0.5,.25,.25)={nonunif:.6f}"
    )
    return {
        "name": name,
        "n": n,
        "alpha_lb": alpha_lb,
        "theta_target": theta_target,
        "rank_target": rank_target,
        "F_diag": res_diag["F_theta"],
        "F_all1": res_all1["F_theta"],
        "best_label": best_cand["label"],
        "best_F_1_3": best_cand["F"],
        "best_flat_ranks": flat_ranks,
        "F_nonunif_50_25_25": nonunif,
        "beats_rank_target": bool(best_cand["F"] < rank_target - 1e-4),
        "beats_theta_target": bool(best_cand["F"] < theta_target - 1e-4),
    }


def main():
    t0 = time.time()
    bench = run_benchmarks()
    r_c5 = explore_graph_cvz("C_5", 5, cycle_adj(5), 3.0, TH5, 2.0)
    r_c7 = explore_graph_cvz("C_7", 7, cycle_adj(7), 4.0, TH7, 3.0)
    r_c7c = explore_graph_cvz("C_7^c", 7, cycle_adj(7, complement=True), 3.0, TH7C, 2.0)

    assert r_c5["best_F_1_3"] >= TH5 - 1e-4, f"G1 failed: {r_c5['best_F_1_3']} < {TH5}"
    assert r_c7["best_F_1_3"] >= 3.0 - 1e-4, f"C7 LB failed: {r_c7['best_F_1_3']} < 3"
    assert r_c7c["best_F_1_3"] >= 2.0 - 1e-4, f"C7c LB failed: {r_c7c['best_F_1_3']} < 2"

    # Gate G2 verification!
    g2_prod = r_c7["best_F_1_3"] * r_c7c["best_F_1_3"]
    assert g2_prod >= 7.0 - 1e-4, f"G2 failed: {g2_prod}"
    print(f"[Gate G1-G3 Check] C5={r_c5['best_F_1_3']:.6f} >= {TH5:.6f} | C7*C7c={g2_prod:.6f} >= 7.0000")

    out = {
        "cycle": 36,
        "track": "Option 1 Track 1B — CVZ 3-Tensor Quantum Functional",
        "elapsed_s": time.time() - t0,
        "benchmarks": bench,
        "C5": r_c5,
        "C7": r_c7,
        "C7_comp": r_c7c,
        "G2_product": g2_prod,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option1_cvz_3tensor_quantum_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
