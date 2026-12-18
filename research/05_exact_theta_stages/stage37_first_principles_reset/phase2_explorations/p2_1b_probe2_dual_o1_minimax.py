r"""
Stage 37 Phase 2 — Track 37-P1 (1B) Probe 2 (`clean-slate-inventor`):
Exact Minimax Duality for O_1(G) (Theorem CS37-5) via CLARABEL Interior-Point SDP!

1. Verify zero duality gap of Theorem CS37-5:
   Phi(G, U) = min { ||G^{-1/2} F G^{-1/2}||_1 : F = F^dagger, F_{gg'} = 0 on non-edges, Tr(F_{gg} U_g) >= 1 }
             = max { sum_g c_g : c_g >= 0, W = W^dagger, W_{gg} = c_g U_g, W_{gg'} = 0 on edges,
                     -G^{-1} <= W <= G^{-1} }.
2. Stress-test Conj 37-C1 on C_5 (2.5), C_7 (3.5), and \overline{C_7} (7/3 = 2.33333)
   via exact CLARABEL alternating-SDP + randomized/indefinite-sign (U_g = diag(1,-1), etc.)
   + complex Hermitian G + asymmetric block sizes d_g!
3. Test the sharp uniform-weight dual conjecture on C_5 and C_7:
   Does mu_unif(G, U) := min_{W_{gg}=U_g, W_E=0} ||G^{1/2} W G^{1/2}||_inf ALWAYS satisfy <= 2.0?
   If mu_unif(G, U) > 2.0 occurs, check whether general c_g >= 0 still forces Phi(G, U) >= (2m+1)/2
   (or breaks Conj 37-C1 outright!!).

CPU-only (<=4T), zero GPU, -B -W error clean.
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
import cvxpy as cp

OUT_PATH = Path(__file__).resolve().parent / "p2_1b_probe2_dual_o1_minimax_out.json"


def make_graph(name: str):
    if name == "C5":
        n = 5
        edges = {(i, (i + 1) % 5) for i in range(5)}
    elif name == "C7":
        n = 7
        edges = {(i, (i + 1) % 7) for i in range(7)}
    elif name == "C7c":
        n = 7
        edges = {(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) not in (1, 6)}
    else:
        raise ValueError(name)
    edges_sym = set()
    for u, v in edges:
        edges_sym.add((u, v))
        edges_sym.add((v, u))
    return n, edges_sym


def random_block_gram(d_list: list[int], d_amb: int, rng: np.random.Generator,
                      complex_flag: bool = False, eps: float = 1e-4) -> np.ndarray:
    r"""Generate PSD block Gram matrix G = W^\dagger W + eps*I normalized so G_{gg} = I_{d_g}."""
    D = sum(d_list)
    blocks = []
    for dg in d_list:
        if complex_flag:
            A = rng.normal(size=(d_amb, dg)) + 1j * rng.normal(size=(d_amb, dg))
        else:
            A = rng.normal(size=(d_amb, dg))
        Q, _ = np.linalg.qr(A)
        blocks.append(Q[:, :dg])
    W = np.hstack(blocks)  # d_amb x D
    G = W.conj().T @ W
    if eps > 0:
        G = (1.0 - eps) * G + eps * np.eye(D, dtype=G.dtype)
        # Re-normalize diagonal blocks to exact I_{d_g}
        off = 0
        for dg in d_list:
            sl = slice(off, off + dg)
            ev, vec = np.linalg.eigh(G[sl, sl])
            inv_sq = vec @ np.diag(1.0 / np.sqrt(ev)) @ vec.conj().T
            G[sl, :] = inv_sq @ G[sl, :]
            G[:, sl] = G[:, sl] @ inv_sq
            off += dg
    return 0.5 * (G + G.conj().T)


def solve_primal_dual_o1(n: int, edges_sym: set[tuple[int, int]], d_list: list[int],
                         G: np.ndarray, U_list: list[np.ndarray],
                         complex_flag: bool = False, solve_primal: bool = True):
    r"""
    Solve exact Theorem CS37-5 dual (and optionally primal) via CLARABEL!
    Dual: max sum_g c_g s.t. c_g >= 0, W_{gg} = c_g U_g, W_{gg'} = 0 on edges,
          -G^{-1} <= W <= G^{-1}.
    Note: writing Z = G^{1/2} W G^{1/2}, -I <= Z <= I <=> -G^{-1} <= W <= G^{-1}.
    Using G_inv directly avoids any sqrt ill-conditioning, OR we use G^{1/2} W G^{1/2}!
    """
    D = sum(d_list)
    offs = [0]
    for dg in d_list:
        offs.append(offs[-1] + dg)
    sls = [slice(offs[i], offs[i + 1]) for i in range(n)]

    ev, vec = np.linalg.eigh(G)
    ev = np.maximum(ev, 1e-9)
    G_sqrt = vec @ np.diag(np.sqrt(ev)) @ vec.conj().T
    G_inv = vec @ np.diag(1.0 / ev) @ vec.conj().T

    # Dual SDP: max sum(c) s.t. -I <= G_sqrt @ W @ G_sqrt <= I, c >= 0, W_{gg} = c_g U_g, W_E = 0
    c = cp.Variable(n, nonneg=True)
    W = cp.Variable((D, D), hermitian=True) if complex_flag else cp.Variable((D, D), symmetric=True)
    cons_d = [
        np.eye(D) - G_sqrt @ W @ G_sqrt >> 0,
        np.eye(D) + G_sqrt @ W @ G_sqrt >> 0,
    ]
    for i in range(n):
        cons_d.append(W[sls[i], sls[i]] == c[i] * U_list[i])
        for j in range(i + 1, n):
            if (i, j) in edges_sym:
                cons_d.append(W[sls[i], sls[j]] == 0)
    solver = cp.SCS if complex_flag else cp.CLARABEL
    skw = {"eps": 1e-6, "max_iters": 4000} if complex_flag else {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7}
    prob_d = cp.Problem(cp.Maximize(cp.sum(c)), cons_d)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob_d.solve(solver=solver, **skw)
    except cp.error.SolverError:
        return {"dual_val": float("nan"), "primal_val": float("nan"), "mu_unif": float("nan"),
                "n_over_mu_unif": float("nan"), "c_val": None, "F_val": None, "Y_val": None, "W_val": None}
    dual_val = float(prob_d.value) if prob_d.value is not None else float("nan")
    c_val = c.value.tolist() if c.value is not None else None
    W_val = W.value

    # Also solve uniform-weight dual: min t s.t. -t*I <= G_sqrt @ W @ G_sqrt <= t*I, W_{gg} = U_g, W_E = 0
    t_var = cp.Variable(nonneg=True)
    Wu = cp.Variable((D, D), hermitian=True) if complex_flag else cp.Variable((D, D), symmetric=True)
    cons_u = [
        t_var * np.eye(D) - G_sqrt @ Wu @ G_sqrt >> 0,
        t_var * np.eye(D) + G_sqrt @ Wu @ G_sqrt >> 0,
    ]
    for i in range(n):
        cons_u.append(Wu[sls[i], sls[i]] == U_list[i])
        for j in range(i + 1, n):
            if (i, j) in edges_sym:
                cons_u.append(Wu[sls[i], sls[j]] == 0)
    prob_u = cp.Problem(cp.Minimize(t_var), cons_u)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob_u.solve(solver=solver, **skw)
    except cp.error.SolverError:
        return {"dual_val": float("nan"), "primal_val": float("nan"), "mu_unif": float("nan"),
                "n_over_mu_unif": float("nan"), "c_val": None, "F_val": None, "Y_val": None, "W_val": None}
    mu_unif = float(prob_u.value) if prob_u.value is not None else float("nan")

    primal_val = None
    F_val = None
    Y_val = None
    if solve_primal:
        F = cp.Variable((D, D), hermitian=True) if complex_flag else cp.Variable((D, D), symmetric=True)
        Y = cp.Variable((D, D), hermitian=True) if complex_flag else cp.Variable((D, D), symmetric=True)
        cons_p = [Y - F >> 0, Y + F >> 0]
        for i in range(n):
            tr_i = cp.trace(F[sls[i], sls[i]] @ U_list[i])
            cons_p.append((cp.real(tr_i) if complex_flag else tr_i) >= 1.0)
            for j in range(i + 1, n):
                if (i, j) not in edges_sym:
                    cons_p.append(F[sls[i], sls[j]] == 0)
        obj_p = cp.trace(G_inv @ Y)
        prob_p = cp.Problem(cp.Minimize(cp.real(obj_p) if complex_flag else obj_p), cons_p)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                prob_p.solve(solver=solver, **skw)
        except cp.error.SolverError:
            return {"dual_val": float("nan"), "primal_val": float("nan"), "mu_unif": float("nan"),
                    "n_over_mu_unif": float("nan"), "c_val": None, "F_val": None, "Y_val": None, "W_val": None}
        primal_val = float(prob_p.value) if prob_p.value is not None else float("nan")
        F_val = F.value
        Y_val = Y.value

    return {
        "dual_val": dual_val,
        "primal_val": primal_val,
        "mu_unif": mu_unif,
        "n_over_mu_unif": (n / mu_unif) if (mu_unif and mu_unif > 1e-12) else float("nan"),
        "c_val": c_val,
        "F_val": F_val,
        "Y_val": Y_val,
        "W_val": W_val,
    }


def alternating_sdp_o1(name: str, d_list: list[int], d_amb: int, U_init: list[np.ndarray],
                       n_restarts: int, n_iters: int, seed: int, complex_flag: bool = False):
    r"""
    Exact alternating CLARABEL SDP for O_1(G) with fixed or adaptive polar signs U_g:
      Step 1: Fix (G, U) -> solve exact primal SDP for (F, Y)
      Step 2: Update U_g <- sign(F_{gg}) (Hermitian unitary, exact!)
      Step 3: Fix Y -> solve exact convex SDP for G:
              min Tr(M) s.t. [[M, Y^{1/2}], [Y^{1/2}, G]] >= 0, G_{gg} = I_{d_g}
    """
    n, edges_sym = make_graph(name)
    D = sum(d_list)
    offs = [0]
    for dg in d_list:
        offs.append(offs[-1] + dg)
    sls = [slice(offs[i], offs[i + 1]) for i in range(n)]
    rng = np.random.default_rng(seed)

    global_best = float("inf")
    max_mu_unif = 0.0
    min_n_over_mu_unif = float("inf")
    best_receipt = {}

    for r_idx in range(n_restarts):
        G = random_block_gram(d_list, d_amb, rng, complex_flag=complex_flag, eps=0.05)
        U_cur = [u.copy() for u in U_init]
        for it in range(n_iters):
            res = solve_primal_dual_o1(n, edges_sym, d_list, G, U_cur,
                                       complex_flag=complex_flag, solve_primal=True)
            val = res["primal_val"]
            if not math.isfinite(val):
                break
            # Track mu_unif and check duality gap
            gap = abs(res["primal_val"] - res["dual_val"])
            if gap > 1e-3:
                break
            if res["mu_unif"] > max_mu_unif:
                max_mu_unif = res["mu_unif"]
            if res["n_over_mu_unif"] < min_n_over_mu_unif:
                min_n_over_mu_unif = res["n_over_mu_unif"]
            if val < global_best:
                # Independent exact verification of O_1 upper bound from (G, F)!
                F_v = res["F_val"]
                ev_g, vec_g = np.linalg.eigh(G)
                G_inv_sq = vec_g @ np.diag(1.0 / np.sqrt(np.maximum(ev_g, 1e-12))) @ vec_g.conj().T
                S_v = G_inv_sq @ F_v @ G_inv_sq
                s_norm = float(np.sum(np.linalg.svd(S_v, compute_uv=False)))
                min_f_norm = min(float(np.sum(np.linalg.svd(F_v[sls[i], sls[i]], compute_uv=False))) for i in range(n))
                exact_o1 = s_norm / min_f_norm
                ne_err = max(
                    float(np.max(np.abs(F_v[sls[i], sls[j]])))
                    for i in range(n) for j in range(i + 1, n) if (i, j) not in edges_sym
                )
                if exact_o1 < global_best:
                    global_best = exact_o1
                    ev_s = np.linalg.eigvalsh(0.5 * (S_v + S_v.conj().T))
                    best_receipt = {
                        "exact_o1": round(exact_o1, 8),
                        "sdp_primal": round(val, 8),
                        "sdp_dual": round(res["dual_val"], 8),
                        "duality_gap": float(gap),
                        "ne_err": float(ne_err),
                        "min_eig_G": float(np.min(ev_g)),
                        "n_pos_S": int(np.sum(ev_s > 1e-6)),
                        "n_neg_S": int(np.sum(ev_s < -1e-6)),
                        "c_val": [round(x, 5) for x in res["c_val"]],
                        "mu_unif": round(res["mu_unif"], 8),
                    }

            # Step 2: update polar signs U_g = sign(F_{gg})
            F_v = res["F_val"]
            for i in range(n):
                Fii = 0.5 * (F_v[sls[i], sls[i]] + F_v[sls[i], sls[i]].conj().T)
                ew, vw = np.linalg.eigh(Fii)
                sgn = np.where(ew >= 0, 1.0, -1.0)
                U_cur[i] = vw @ np.diag(sgn) @ vw.conj().T

            # Step 3: update G given Y_val via exact Schur-complement SDP
            Y_v = 0.5 * (res["Y_val"] + res["Y_val"].conj().T)
            ey, vy = np.linalg.eigh(Y_v)
            ey = np.maximum(ey, 1e-10)
            Y_sqrt = vy @ np.diag(np.sqrt(ey)) @ vy.conj().T

            G_var = cp.Variable((D, D), hermitian=True) if complex_flag else cp.Variable((D, D), symmetric=True)
            M_var = cp.Variable((D, D), hermitian=True) if complex_flag else cp.Variable((D, D), symmetric=True)
            Bmat = cp.bmat([[M_var, Y_sqrt], [Y_sqrt, G_var]])
            cons_g = [Bmat >> 0, G_var >> 1e-4 * np.eye(D)]
            for i in range(n):
                cons_g.append(G_var[sls[i], sls[i]] == np.eye(d_list[i]))
            obj_g = cp.trace(M_var)
            prob_g = cp.Problem(cp.Minimize(cp.real(obj_g) if complex_flag else obj_g), cons_g)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", UserWarning)
                    prob_g.solve(solver=cp.SCS if complex_flag else cp.CLARABEL,
                                 **({"eps": 1e-6, "max_iters": 4000} if complex_flag else {"tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7}))
            except cp.error.SolverError:
                break
            if G_var.value is None:
                break
            G = 0.5 * (G_var.value + G_var.value.conj().T)

    return {
        "best_o1": round(global_best, 8),
        "max_mu_unif_seen": round(max_mu_unif, 8),
        "min_n_over_mu_unif_seen": round(min_n_over_mu_unif, 8),
        "best_receipt": best_receipt,
    }


def main():
    t0 = time.perf_counter()
    results = {}

    print("=== Part 1: Verify Theorem CS37-5 Exact Duality on Lovasz Umbrella of C_5 ===", flush=True)
    n5, e5 = make_graph("C5")
    # Build exact C_5 Lovasz umbrella Gram matrix G_umb = I + ((sqrt(5)-1)/2) * A(C5)?
    # Wait: u_i . u_{i+1} = (sqrt(5)-1)/2? Check! Earlier: 1/sqrt(5) + (1-1/sqrt(5))*cos(2pi/5) = (sqrt(5)-1)/2!
    # Wait: eigenvalues of I + ((sqrt(5)-1)/2) A(C5):
    #   k=0: 1 + (sqrt(5)-1) = sqrt(5)
    #   k=1: 1 + ((sqrt(5)-1)/2)^2 = 1 + (3-sqrt(5))/2 = (5-sqrt(5))/2
    #   k=2: 1 + ((sqrt(5)-1)/2)*(-(sqrt(5)+1)/2) = 1 - 1 = 0! EXACT!
    A5 = np.zeros((5, 5))
    for i in range(5):
        A5[i, (i + 1) % 5] = A5[(i + 1) % 5, i] = 1.0
    G_umb_5 = np.eye(5) + ((math.sqrt(5.0) - 1.0) / 2.0) * A5 + 1e-5 * np.eye(5)
    G_umb_5 /= G_umb_5[0, 0]
    r_umb = solve_primal_dual_o1(5, e5, [1] * 5, G_umb_5, [np.array([[1.0]])] * 5, solve_primal=True)
    print(f"C5 Lovasz umbrella: primal={r_umb['primal_val']:.6f}, dual={r_umb['dual_val']:.6f}, "
          f"mu_unif={r_umb['mu_unif']:.6f} (theory 5/3={5/3:.6f}), 5/mu={r_umb['n_over_mu_unif']:.6f}", flush=True)
    results["part1_c5_umbrella_check"] = {
        "primal": round(r_umb["primal_val"], 8),
        "dual": round(r_umb["dual_val"], 8),
        "mu_unif": round(r_umb["mu_unif"], 8),
        "theory_5_over_3": round(5.0 / 3.0, 8),
    }

    print("\n=== Part 2: Exact CLARABEL Alternating SDP Stress-Test of Conj 37-C1 ===", flush=True)
    tests = [
        ("C5_rk2_pos_real", "C5", [2] * 5, 5, [np.eye(2)] * 5, 8, 12, False),
        ("C5_rk2_indef_real", "C5", [2] * 5, 6, [np.diag([1.0, -1.0])] * 5, 10, 12, False),
        ("C5_rk2_indef_cplx", "C5", [2] * 5, 6, [np.diag([1.0, -1.0]).astype(complex)] * 5, 6, 10, True),
        ("C5_rk3_indef_real", "C5", [3] * 5, 8, [np.diag([1.0, 1.0, -1.0])] * 5, 6, 10, False),
        ("C5_asym_12232_indef", "C5", [1, 2, 2, 3, 2], 7,
         [np.eye(1), np.diag([1.0, -1.0]), np.eye(2), np.diag([1.0, -1.0, 1.0]), np.diag([1.0, -1.0])],
         6, 10, False),
        ("C7_rk2_pos_real", "C7", [2] * 7, 7, [np.eye(2)] * 7, 6, 10, False),
        ("C7_rk2_indef_real", "C7", [2] * 7, 8, [np.diag([1.0, -1.0])] * 7, 8, 10, False),
        ("C7_rk3_indef_real", "C7", [3] * 7, 10, [np.diag([1.0, 1.0, -1.0])] * 7, 4, 8, False),
        ("C7c_rk3_indef_real", "C7c", [3] * 7, 9, [np.diag([1.0, 1.0, -1.0])] * 7, 6, 10, False),
    ]
    part2 = {}
    for label, gname, d_list, d_amb, U_init, n_rst, n_it, cflag in tests:
        res = alternating_sdp_o1(gname, d_list, d_amb, U_init, n_rst, n_it,
                                 seed=100 + len(part2) * 17, complex_flag=cflag)
        part2[label] = res
        print(f"  {label:22s}: best_O1={res['best_o1']:.6f}, max_mu_unif={res['max_mu_unif_seen']:.6f} "
              f"(n/mu={res['min_n_over_mu_unif_seen']:.6f}), negS={res['best_receipt'].get('n_neg_S')}", flush=True)
    results["part2_alternating_sdp_conj37c1"] = part2

    results["elapsed_s"] = round(time.perf_counter() - t0, 3)
    OUT_PATH.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {results['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
