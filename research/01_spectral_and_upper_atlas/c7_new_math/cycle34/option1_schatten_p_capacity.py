#!/usr/bin/env python3
"""Cycle 34 — Option 1 Track 1A:
Non-Convex Schatten-p Quasinorm Capacity Sigma_p(G) and Fractional r-Blowup Sigma_p^{(f)}(G) (0 < p < 1).

Definition:
  Sigma_p(G) = inf { sum_j sigma_j(A)^p : A in C^{n x n}, |A_{ii}| >= 1, A_{ij} = 0 for i !~ j }
  Sigma_p^{(f)}(G) = inf_{r>=1} (1/r) inf { sum_j sigma_j(A)^p : A in C^{rn x rn}, A_{ii}=I_r, A_{ij}=0 (i !~ j) }

Exact soundness:
  1. Interlacing on any IS I gives sigma_j(A) >= 1 for j=1..|I| => Sigma_p(G) >= alpha(G).
  2. Multiplicativity of singular values under Kronecker product => Sigma_p(G box H) <= Sigma_p(G) Sigma_p(H)
     => Theta(G) <= Sigma_p^{(f)}(G) <= Sigma_p(G) unconditionally.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34")
TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7


def make_graph_edges(name: str):
    if name == "K3":
        n = 3
        edges = [(i, j) for i in range(n) for j in range(n) if i != j]
    elif name == "K5":
        n = 5
        edges = [(i, j) for i in range(n) for j in range(n) if i != j]
    elif name == "C5":
        n = 5
        edges = [(i, j) for i in range(n) for j in range(n) if min((i - j) % n, (j - i) % n) == 1]
    elif name == "C7":
        n = 7
        edges = [(i, j) for i in range(n) for j in range(n) if min((i - j) % n, (j - i) % n) == 1]
    elif name == "C7c":
        n = 7
        edges = [(i, j) for i in range(n) for j in range(n) if min((i - j) % n, (j - i) % n) in (2, 3)]
    elif name == "C5_sq":
        n = 25
        edges = []
        for a in range(5):
            for b in range(5):
                u = a * 5 + b
                for a2 in range(5):
                    for b2 in range(5):
                        v = a2 * 5 + b2
                        if u != v and min((a - a2) % 5, (a2 - a) % 5) <= 1 and min((b - b2) % 5, (b2 - b) % 5) <= 1:
                            edges.append((u, v))
    elif name == "C7_sq":
        n = 49
        edges = []
        for a in range(7):
            for b in range(7):
                u = a * 7 + b
                for a2 in range(7):
                    for b2 in range(7):
                        v = a2 * 7 + b2
                        if u != v and min((a - a2) % 7, (a2 - a) % 7) <= 1 and min((b - b2) % 7, (b2 - b) % 7) <= 1:
                            edges.append((u, v))
    else:
        raise ValueError(name)
    return n, edges


def optimize_sigma_p(
    n: int,
    edges: list[tuple[int, int]],
    p: float,
    mode: str = "complex",
    r_blowup: int = 1,
    n_restarts: int = 16,
    seed: int = 0,
):
    """Optimize (1/r) sum_j sigma_j(A)^p via exact Wirtinger/real SVD gradient with
    homotopy smoothing eps: [1e-1, 1e-2, 1e-4, 1e-6].
    mode in {'real_sym', 'real_gen', 'complex'}.
    """
    rng = np.random.default_rng(seed)
    N = n * r_blowup
    # Parameterize off-diagonal blocks (u, v) in edges
    if mode == "real_sym":
        # Only u < v
        sym_edges = [(u, v) for (u, v) in edges if u < v]
        # For r_blowup > 1 symmetric: also diagonal blocks = I_r (fixed)
        m_blocks = len(sym_edges)
        n_vars = m_blocks * (r_blowup * r_blowup)
    elif mode in ("real_gen", "complex"):
        m_blocks = len(edges)
        mult = 1 if mode == "real_gen" else 2
        n_vars = m_blocks * (r_blowup * r_blowup) * mult
    else:
        raise ValueError(mode)

    I_N = np.eye(N, dtype=np.complex128 if mode == "complex" else float)

    def unpack(x: np.ndarray) -> np.ndarray:
        A = I_N.copy()
        if mode == "real_sym":
            blk = x.reshape(m_blocks, r_blowup, r_blowup)
            for idx, (u, v) in enumerate(sym_edges):
                B = blk[idx]
                A[u * r_blowup : (u + 1) * r_blowup, v * r_blowup : (v + 1) * r_blowup] = B
                A[v * r_blowup : (v + 1) * r_blowup, u * r_blowup : (u + 1) * r_blowup] = B.T
        elif mode == "real_gen":
            blk = x.reshape(m_blocks, r_blowup, r_blowup)
            for idx, (u, v) in enumerate(edges):
                A[u * r_blowup : (u + 1) * r_blowup, v * r_blowup : (v + 1) * r_blowup] = blk[idx]
        else:
            arr = x.reshape(m_blocks, 2, r_blowup, r_blowup)
            blk = arr[:, 0] + 1j * arr[:, 1]
            for idx, (u, v) in enumerate(edges):
                A[u * r_blowup : (u + 1) * r_blowup, v * r_blowup : (v + 1) * r_blowup] = blk[idx]
        return A

    def pack_grad(G: np.ndarray) -> np.ndarray:
        if mode == "real_sym":
            out = np.zeros((m_blocks, r_blowup, r_blowup), dtype=float)
            for idx, (u, v) in enumerate(sym_edges):
                Guv = G[u * r_blowup : (u + 1) * r_blowup, v * r_blowup : (v + 1) * r_blowup]
                Gvu = G[v * r_blowup : (v + 1) * r_blowup, u * r_blowup : (u + 1) * r_blowup]
                out[idx] = Guv + Gvu.T
            return out.ravel()
        elif mode == "real_gen":
            out = np.zeros((m_blocks, r_blowup, r_blowup), dtype=float)
            for idx, (u, v) in enumerate(edges):
                out[idx] = G[u * r_blowup : (u + 1) * r_blowup, v * r_blowup : (v + 1) * r_blowup]
            return out.ravel()
        else:
            out = np.zeros((m_blocks, 2, r_blowup, r_blowup), dtype=float)
            for idx, (u, v) in enumerate(edges):
                Guv = G[u * r_blowup : (u + 1) * r_blowup, v * r_blowup : (v + 1) * r_blowup]
                out[idx, 0] = Guv.real
                out[idx, 1] = Guv.imag
            return out.ravel()

    best_val = float("inf")
    best_A = None
    best_svals = None

    # Build initial starts: Lovasz-inspired, skew/circulant, and random scales
    starts = []
    # Start 0: small random perturbation around I
    for r_i in range(n_restarts):
        if r_i == 0 and r_blowup == 1 and n in (5, 7):
            # Lovasz-inspired symmetric start (all 1/(2cos(pi/n)) or -cos/(1+cos))
            val = 0.5 / math.cos(math.pi / n)
            A0 = np.eye(n, dtype=np.complex128 if mode == "complex" else float)
            for (u, v) in edges:
                A0[u, v] = val
            if mode == "complex":
                A0 = A0 + 0.05j * rng.standard_normal((n, n))
                # zero out non-edges
                mask = np.zeros((n, n), dtype=bool)
                for (u, v) in edges:
                    mask[u, v] = True
                A0 = I_N + A0 * mask
            x0 = pack_grad(A0)
            if mode == "real_sym":
                x0 *= 0.5  # pack_grad summed Guv + Gvu.T
            starts.append(x0)
        elif r_i == 1 and r_blowup == 1 and n in (5, 7) and mode == "complex":
            # Circulant complex phase start
            A0 = I_N.copy()
            for u in range(n):
                A0[u, (u + 1) % n] = 0.6 * np.exp(1j * 2 * math.pi / n)
                A0[(u + 1) % n, u] = 0.6 * np.exp(-1j * 2 * math.pi / n)
            if len(edges) > 2 * n:  # C7c
                for (u, v) in edges:
                    if A0[u, v] == 0:
                        A0[u, v] = 0.4 * np.exp(1j * 0.7)
            starts.append(pack_grad(A0))
        else:
            scale = 0.5 if r_i % 3 == 0 else (1.2 if r_i % 3 == 1 else 2.5)
            starts.append(rng.normal(0.0, scale, size=n_vars))

    eps_sched = [1e-1, 1e-2, 1e-4, 1e-7]
    for x0 in starts:
        x = x0.copy()
        for eps in eps_sched:
            eps2 = eps * eps

            def fun_grad(xv):
                A = unpack(xv)
                U, s, Vh = np.linalg.svd(A, full_matrices=False)
                s2e = s * s + eps2
                val = float(np.sum(s2e ** (0.5 * p))) / r_blowup
                w = (p * s * (s2e ** (0.5 * p - 1.0))) / r_blowup
                G = (U * w[None, :]) @ Vh
                return val, pack_grad(G)

            res = minimize(
                fun_grad,
                x,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 250 if N <= 25 else 150, "ftol": 1e-12, "gtol": 1e-9},
            )
            x = res.x

        # Exact unregularized SVD evaluation & independent structure verification
        A_opt = unpack(x)
        svals = np.linalg.svd(A_opt, compute_uv=False)
        exact_val = float(np.sum(svals ** p)) / r_blowup
        if exact_val < best_val:
            best_val = exact_val
            best_A = A_opt
            best_svals = svals

    # Rigorous verification of best_A
    edge_set = set(edges)
    for i in range(n):
        blk_ii = best_A[i * r_blowup : (i + 1) * r_blowup, i * r_blowup : (i + 1) * r_blowup]
        assert np.allclose(blk_ii, np.eye(r_blowup), atol=1e-12)
        for j in range(n):
            if i != j and (i, j) not in edge_set:
                blk_ij = best_A[i * r_blowup : (i + 1) * r_blowup, j * r_blowup : (j + 1) * r_blowup]
                assert float(np.max(np.abs(blk_ij))) == 0.0

    return {
        "n": n,
        "r_blowup": r_blowup,
        "p": p,
        "mode": mode,
        "sigma_p": best_val,
        "svals": [round(float(s), 6) for s in best_svals],
        "rank_tol_1e4": int(np.sum(best_svals > 1e-4)),
        "A_real": best_A.real.tolist() if N <= 14 else None,
        "A_imag": best_A.imag.tolist() if (mode == "complex" and N <= 14) else None,
    }


def main():
    t0 = time.time()
    print("=== Cycle 34 Track 1A: Non-Convex Schatten-p Quasinorm Capacity Sigma_p(G) ===")
    results = {"calibration": {}, "single_copy": {}, "blowups_and_2copy": {}}

    # 0. Calibration on K3, K5
    for kn in ("K3", "K5"):
        n_k, e_k = make_graph_edges(kn)
        res_k = optimize_sigma_p(n_k, e_k, 0.5, mode="complex", r_blowup=1, n_restarts=8, seed=1)
        exp_k = math.sqrt(n_k)
        print(f"[Calib {kn} p=0.5] Sigma_p = {res_k['sigma_p']:.6f} (expect {exp_k:.6f})")
        results["calibration"][kn] = res_k["sigma_p"]
        assert abs(res_k["sigma_p"] - exp_k) < 1e-4

    # 1. Single-copy sweeps across p and modes on C5, C7, C7c
    p_grid = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9]
    for gname, target_th in [("C5", TH5), ("C7", TH7), ("C7c", TH7C)]:
        n_g, e_g = make_graph_edges(gname)
        g_res = []
        best_overall = (float("inf"), None)
        print(f"\n--- Single-copy {gname} (theta={target_th:.6f}) ---")
        for p in p_grid:
            best_for_p = None
            for mode in ("real_sym", "real_gen", "complex"):
                r = optimize_sigma_p(n_g, e_g, p, mode=mode, r_blowup=1, n_restarts=18, seed=100 + int(p * 100))
                g_res.append(r)
                if best_for_p is None or r["sigma_p"] < best_for_p["sigma_p"]:
                    best_for_p = r
                if r["sigma_p"] < best_overall[0]:
                    best_overall = (r["sigma_p"], r)
            print(f"  p={p:.2f}: best={best_for_p['sigma_p']:.6f} ({best_for_p['mode']}) "
                  f"rank={best_for_p['rank_tol_1e4']} svals={best_for_p['svals'][:5]}")
        print(f"  >> {gname} MIN over p: {best_overall[0]:.6f} vs theta={target_th:.6f} "
              f"(gap={best_overall[0] - target_th:+.6f})")
        results["single_copy"][gname] = {
            "theta": target_th,
            "best_val": best_overall[0],
            "best_entry": best_overall[1],
            "all": [{k: v for k, v in e.items() if k not in ("A_real", "A_imag")} for e in g_res],
        }

    # 2. Fractional r-blowup Sigma_p^{(f)}(G) (r=2, 3) on C5 and C7
    print("\n--- Fractional r-Blowup Sigma_p^{(f)}(G) (r=2, 3) ---")
    for gname, r_list, target_th in [("C5", [2], TH5), ("C7", [2, 3], TH7), ("C7c", [2], TH7C)]:
        n_g, e_g = make_graph_edges(gname)
        b_res = []
        for rb in r_list:
            for p in (0.1, 0.25, 0.5, 0.75):
                r = optimize_sigma_p(n_g, e_g, p, mode="complex", r_blowup=rb, n_restarts=10, seed=500 + rb * 10 + int(p * 100))
                b_res.append({k: v for k, v in r.items() if k not in ("A_real", "A_imag")})
                print(f"  {gname} r={rb} p={p:.2f}: Sigma_p/r = {r['sigma_p']:.6f} (vs {target_th:.6f})")
        results["blowups_and_2copy"][f"{gname}_blowup"] = b_res

    # 3. 2-copy C5_sq (25x25) and C7_sq (49x49) check
    print("\n--- 2-Copy Check: C5^{boxtimes 2} and C7^{boxtimes 2} ---")
    for gname, target_th in [("C5_sq", TH5), ("C7_sq", TH7)]:
        n_g, e_g = make_graph_edges(gname)
        sq_res = []
        for p in (0.1, 0.3, 0.5):
            r = optimize_sigma_p(n_g, e_g, p, mode="real_gen", r_blowup=1, n_restarts=6, seed=900 + int(p * 100))
            rate = math.sqrt(r["sigma_p"])
            r_clean = {k: v for k, v in r.items() if k not in ("A_real", "A_imag")}
            r_clean["sqrt_rate"] = rate
            sq_res.append(r_clean)
            print(f"  {gname} p={p:.2f}: Sigma_p={r['sigma_p']:.6f}, sqrt={rate:.6f} (vs {target_th:.6f})")
        results["blowups_and_2copy"][gname] = sq_res

    elapsed = time.time() - t0
    results["elapsed_sec"] = elapsed
    with open(OUT_DIR / "option1_schatten_p_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved option1_schatten_p_results.json in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
