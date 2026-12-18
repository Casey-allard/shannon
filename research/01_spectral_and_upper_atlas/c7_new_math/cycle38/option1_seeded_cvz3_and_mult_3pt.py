#!/home/callard/shannon/.venv/bin/python
"""Cycle 38 — Option 1 Track 2:
1. Machine-Precision (< 1e-12) Seeded Low-Rank Tucker & CP CVZ 3-Tensors on C_5, C_7, C_7^c.
2. Exact Gate G1-G3 Ablation Study of the 3-Point Lasserre / Bachoc-Vallentin SDP on C_5, C_5^2, C_7, C_7^2.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36")
from option1_cvz_3tensor_quantum import (  # noqa: E402
    TH5,
    TH7,
    TH7C,
    assert_fits_graph,
    cvz_quantum_functional,
    cycle_adj,
    find_max_indep_set,
    free_edge_triples,
    run_benchmarks,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle38")


def fit_mask(n: int, adj: np.ndarray) -> np.ndarray:
    mask = np.zeros((n, n, n), dtype=bool)
    for i in range(n):
        mask[i, i, i] = True
    for i, j, k in free_edge_triples(n, adj):
        mask[i, j, k] = True
    return mask


def solve_tucker_trf(n: int, adj: np.ndarray, ranks: tuple[int, int, int], seed: int = 3810) -> dict:
    """Solve T_{ijk} = sum G_{abc} U0[i,a] U1[j,b] U2[k,c] fitting G to machine precision
    via Gauss-Newton Trust Region Reflective (trf) without post-hoc rank-corrupting projection.
    """
    r0, r1, r2 = ranks
    mask = fit_mask(n, adj)
    forb = ~mask
    diag_idx = np.arange(n)

    sz_c = r0 * r1 * r2
    sz0, sz1, sz2 = n * r0, n * r1, n * r2
    tot = sz_c + sz0 + sz1 + sz2

    def unpack(v):
        o = 0
        G = v[o : o + sz_c].reshape(r0, r1, r2); o += sz_c
        U0 = v[o : o + sz0].reshape(n, r0); o += sz0
        U1 = v[o : o + sz1].reshape(n, r1); o += sz1
        U2 = v[o : o + sz2].reshape(n, r2)
        return G, U0, U1, U2

    def residual(v):
        G, U0, U1, U2 = unpack(v)
        T = np.einsum("abc,ia,jb,kc->ijk", G, U0, U1, U2)
        r_diag = T[diag_idx, diag_idx, diag_idx] - 1.0
        r_forb = T[forb]
        # Tiny norm regularizer excluded from exact check? Wait: include 1e-10 penalty only if needed -> NO, pure exact residual!
        return np.concatenate([r_diag, r_forb])

    # Build Lovasz-like and random initializations
    rng = np.random.default_rng(seed)
    M_lov = np.eye(n, dtype=np.float64)
    c_edge = 1.0 / (2.0 * math.cos(math.pi / n)) if n in (5, 7) else 0.5
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                M_lov[i, j] = M_lov[j, i] = c_edge
    evals, evecs = np.linalg.eigh(M_lov)
    idx_top = np.argsort(evals)[::-1]

    best_err = float("inf")
    best_T = None
    for trial in range(6):
        if trial == 0:
            # Lovasz top eigvecs + diagonal core
            U0_0 = np.zeros((n, r0))
            k0 = min(n, r0)
            U0_0[:, :k0] = evecs[:, idx_top[:k0]] * math.sqrt(n / max(k0, 1))
            U1_0 = np.zeros((n, r1)); k1 = min(n, r1); U1_0[:, :k1] = evecs[:, idx_top[:k1]] * math.sqrt(n / max(k1, 1))
            U2_0 = np.zeros((n, r2)); k2 = min(n, r2); U2_0[:, :k2] = evecs[:, idx_top[:k2]] * math.sqrt(n / max(k2, 1))
            G0 = rng.normal(0.0, 0.2, size=(r0, r1, r2))
            for a in range(min(r0, r1, r2)):
                G0[a, a, a] = 1.0
            v0 = np.concatenate([G0.ravel(), U0_0.ravel(), U1_0.ravel(), U2_0.ravel()])
        else:
            v0 = rng.normal(0.0, 0.8, size=tot)

        res = least_squares(
            residual, v0, method="trf", ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=800
        )
        G, U0, U1, U2 = unpack(res.x)
        T = np.einsum("abc,ia,jb,kc->ijk", G, U0, U1, U2)
        err = float(max(np.max(np.abs(T[diag_idx, diag_idx, diag_idx] - 1.0)), np.max(np.abs(T[forb])) if np.any(forb) else 0.0))
        if err < best_err:
            best_err = err
            best_T = T
        if best_err < 1e-13:
            break

    return {"T": best_T, "max_entry_err": best_err}


def solve_cp_trf(n: int, adj: np.ndarray, cp_rank: int, seed: int = 3820) -> dict:
    mask = fit_mask(n, adj)
    forb = ~mask
    diag_idx = np.arange(n)

    def unpack(v):
        V = v.reshape(3, n, cp_rank)
        return V[0], V[1], V[2]

    def residual(v):
        U0, U1, U2 = unpack(v)
        T = np.einsum("ia,ja,ka->ijk", U0, U1, U2)
        return np.concatenate([T[diag_idx, diag_idx, diag_idx] - 1.0, T[forb]])

    rng = np.random.default_rng(seed)
    best_err = float("inf")
    best_T = None
    for trial in range(8):
        v0 = rng.normal(0.0, 0.8, size=3 * n * cp_rank)
        res = least_squares(
            residual, v0, method="trf", ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=1000
        )
        U0, U1, U2 = unpack(res.x)
        T = np.einsum("ia,ja,ka->ijk", U0, U1, U2)
        err = float(max(np.max(np.abs(T[diag_idx, diag_idx, diag_idx] - 1.0)), np.max(np.abs(T[forb])) if np.any(forb) else 0.0))
        if err < best_err:
            best_err = err
            best_T = T
        if best_err < 1e-13:
            break
    return {"T": best_T, "max_entry_err": best_err}


def prod_graph(mod_n: int, k_dim: int) -> tuple[np.ndarray, np.ndarray]:
    coords = np.array(list(itertools.product(range(mod_n), repeat=k_dim)), dtype=np.int32)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    lee = np.minimum(diff, mod_n - diff)
    max_lee = np.max(lee, axis=2)
    adj = (max_lee <= 1) & (np.any(lee > 0, axis=2))
    return coords, adj


def sdp_3pt_ablation(
    name: str,
    mod_n: int,
    k_dim: int,
    alpha_known: int,
    variant: str,
) -> dict:
    """Solve ablated variants of the vertex-transitive 3-point moment SDP:
    Variants:
      - 'full': M>>0, M>=0, M[0,0]=1, M[0,i]=M[i,i], M[ij]=0 on edge, M[ij]<=M[0,i],M[0,j], 1-x_i-x_j+M[ij]>=0, shift, B_k
      - 'no_incl_excl': omit 1 - x_i - x_j + M[ij] >= 0
      - 'no_upper_cap': omit M[ij] <= x_i, x_j AND incl_excl
      - 'no_nonneg': omit M >= 0 (PSD + zero on edges + caps + incl_excl)
      - 'lovasz_psd_only': M>>0, M[0,0]=1, M[0,i]=M[i,i], M[ij]=0 on edges (equals Lovasz theta!)
      - 'schrijver_psd_nonneg': M>>0, M>=0, M[0,0]=1, M[0,i]=M[i,i], M[ij]=0 on edges (equals Schrijver theta'!)
      - 'no_shift_sym': omit M_{u,v} = M_{-u, v-u} (keep caps & incl_excl & B_k)
    """
    coords, adj = prod_graph(mod_n, k_dim)
    n = len(coords)
    nc = [v for v in range(1, n) if not adj[0, v]]
    m = len(nc)
    idx_map = {v: i + 1 for i, v in enumerate(nc)}
    coord_to_v = {tuple(int(c) for c in coords[v]): v for v in range(n)}
    mod_diff = lambda a, b: tuple((int(a[j]) - int(b[j])) % mod_n for j in range(k_dim))

    M = cp.Variable((m + 1, m + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == 1.0]
    for i in range(1, m + 1):
        cons.append(M[0, i] == M[i, i])

    if variant != "no_nonneg" and variant != "lovasz_psd_only":
        cons.append(M >= 0)

    # Deduplicate linear equalities cleanly!
    eq_pairs = set()
    for i in range(m):
        u = nc[i]
        for j in range(i + 1, m):
            v = nc[j]
            if adj[u, v]:
                cons.append(M[i + 1, j + 1] == 0.0)
            elif variant not in ("lovasz_psd_only", "schrijver_psd_nonneg"):
                if variant != "no_upper_cap":
                    cons.append(M[i + 1, j + 1] <= M[0, i + 1])
                    cons.append(M[i + 1, j + 1] <= M[0, j + 1])
                if variant not in ("no_incl_excl", "no_upper_cap"):
                    cons.append(1.0 - M[0, i + 1] - M[0, j + 1] + M[i + 1, j + 1] >= 0.0)

    if variant not in ("lovasz_psd_only", "schrijver_psd_nonneg", "no_shift_sym"):
        for i in range(m):
            u = nc[i]
            cu = tuple(int(c) for c in coords[u])
            neg_u = coord_to_v[tuple((-c) % mod_n for c in cu)]
            i_neg = idx_map[neg_u]
            if i + 1 != i_neg:
                p = tuple(sorted([(0, i + 1), (0, i_neg)]))
                if p not in eq_pairs:
                    eq_pairs.add(p)
                    cons.append(M[0, i + 1] == M[0, i_neg])
            for j in range(i + 1, m):
                v = nc[j]
                if adj[u, v]:
                    continue
                cv = tuple(int(c) for c in coords[v])
                v_minus_u = coord_to_v[mod_diff(cv, cu)]
                j2 = idx_map[v_minus_u]
                a1, b1 = i + 1, j + 1
                a2, b2 = min(i_neg, j2), max(i_neg, j2)
                if (a1, b1) != (a2, b2):
                    p = tuple(sorted([(a1, b1), (a2, b2)]))
                    if p not in eq_pairs:
                        eq_pairs.add(p)
                        cons.append(M[a1, b1] == M[a2, b2])

    obj = cp.Maximize(1.0 + cp.sum(M[0, 1:]))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, max_iter=15000, tol_gap_abs=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"{name} {variant} status={prob.status}"
    val = float(prob.value)
    assert val >= alpha_known - 1e-5, f"{name} {variant} < alpha={alpha_known}: {val}"
    return {"graph": name, "variant": variant, "bound": val, "rate": val ** (1.0 / k_dim), "status": str(prob.status)}


def main():
    t0 = time.time()
    print("=== Cycle 38 Option 1 Track 2: Exact TRF Low-Rank CVZ-3 & G1-G3 3-Point SDP Ablation ===")
    bench = run_benchmarks()

    # 1. Exact Machine-Precision Low-Rank Tucker & CP 3-Tensors
    adj_c5 = cycle_adj(5)
    adj_c7 = cycle_adj(7)
    adj_c7c = cycle_adj(7, complement=True)
    indep_c5 = find_max_indep_set(adj_c5)
    indep_c7 = find_max_indep_set(adj_c7)
    indep_c7c = find_max_indep_set(adj_c7c)

    low_rank_results = []
    specs = [
        ("C_5", 5, adj_c5, indep_c5, 2.0, "tucker", (3, 3, 3)),
        ("C_5", 5, adj_c5, indep_c5, 2.0, "cp", 3),
        ("C_5", 5, adj_c5, indep_c5, 2.0, "cp", 4),
        ("C_7", 7, adj_c7, indep_c7, 3.0, "tucker", (4, 4, 4)),
        ("C_7", 7, adj_c7, indep_c7, 3.0, "tucker", (3, 4, 4)),
        ("C_7", 7, adj_c7, indep_c7, 3.0, "cp", 4),
        ("C_7", 7, adj_c7, indep_c7, 3.0, "cp", 5),
        ("C_7^c", 7, adj_c7c, indep_c7c, 2.0, "tucker", (3, 3, 3)),
        ("C_7^c", 7, adj_c7c, indep_c7c, 2.0, "cp", 3),
    ]
    for g_name, n_g, adj_g, indep_g, alb, kind, rk in specs:
        sol = solve_tucker_trf(n_g, adj_g, rk) if kind == "tucker" else solve_cp_trf(n_g, adj_g, rk)
        err = sol["max_entry_err"]
        exact_ok = err < 1e-10
        f_13, f_522, f_811, flat_rks = None, None, None, None
        if exact_ok:
            T_raw = sol["T"].astype(np.complex128)
            assert_fits_graph(T_raw, adj_g)
            flat_rks = [
                int(np.linalg.matrix_rank(T_raw.reshape(n_g, -1), tol=1e-9)),
                int(np.linalg.matrix_rank(np.moveaxis(T_raw, 1, 0).reshape(n_g, -1), tol=1e-9)),
                int(np.linalg.matrix_rank(np.moveaxis(T_raw, 2, 0).reshape(n_g, -1), tol=1e-9)),
            ]
            f_13 = cvz_quantum_functional(T_raw, (1/3, 1/3, 1/3), n_sinkhorn=220, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb)["F_theta"]
            f_522 = cvz_quantum_functional(T_raw, (0.5, 0.25, 0.25), n_sinkhorn=200, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb)["F_theta"]
            f_811 = cvz_quantum_functional(T_raw, (0.8, 0.1, 0.1), n_sinkhorn=200, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb)["F_theta"]
            if g_name == "C_5":
                assert f_13 >= TH5 - 1e-4, f"G1 failed on C5: {f_13}"
        row = {
            "graph": g_name,
            "kind": kind,
            "rank_spec": list(rk) if isinstance(rk, tuple) else rk,
            "max_entry_err": err,
            "exact_fit_1e_10": exact_ok,
            "flat_ranks": flat_rks,
            "F_1_3": f_13,
            "F_50_25_25": f_522,
            "F_80_10_10": f_811,
        }
        low_rank_results.append(row)
        print(
            f"[TRF {g_name:5s} {kind:6s} {str(rk):9s}] err={err:.2e} fit={str(exact_ok):5s} | "
            f"flat={flat_rks} | F(1/3)={f_13} F(.5)={f_522} F(.8)={f_811}"
        )

    # 2. Gate G1-G3 Ablation Study on 3-Point Lasserre SDP
    variants = ["lovasz_psd_only", "schrijver_psd_nonneg", "no_upper_cap", "no_incl_excl", "no_nonneg", "no_shift_sym", "full"]
    ablation_rows = []
    for var in variants:
        r_c5 = sdp_3pt_ablation("C_5", 5, 1, 2, var)
        r_c5_2 = sdp_3pt_ablation("C_5^2", 5, 2, 5, var)
        r_c7 = sdp_3pt_ablation("C_7", 7, 1, 3, var)
        r_c7_2 = sdp_3pt_ablation("C_7^2", 7, 2, 10, var)
        passes_g1 = r_c5["bound"] >= TH5 - 1e-4
        passes_g3_c5 = r_c5_2["bound"] <= r_c5["bound"] ** 2 + 1e-4
        ablation_rows.append({
            "variant": var,
            "C_5": r_c5["bound"],
            "C_5_sq": r_c5_2["bound"],
            "C_7": r_c7["bound"],
            "C_7_sq": r_c7_2["bound"],
            "C_7_sq_rate": r_c7_2["rate"],
            "passes_G1_C5": passes_g1,
            "passes_G3_C5": passes_g3_c5,
            "beats_TH7_at_k2": bool(r_c7_2["rate"] < TH7 - 1e-5),
            "statuses": [r_c5["status"], r_c5_2["status"], r_c7["status"], r_c7_2["status"]],
        })
        print(
            f"[3pt Abl {var:20s}] C5={r_c5['bound']:.5f}(G1={passes_g1}) C5^2={r_c5_2['bound']:.5f} | "
            f"C7={r_c7['bound']:.5f} C7^2={r_c7_2['bound']:.5f}(rate={r_c7_2['rate']:.5f})"
        )

    out = {
        "cycle": 38,
        "track": "Option 1 Track 2 — Exact TRF Low-Rank CVZ-3 & G1-G3 3-Point SDP Ablation",
        "elapsed_s": time.time() - t0,
        "benchmarks": bench,
        "trf_low_rank_cvz3": low_rank_results,
        "sdp_3pt_ablation": ablation_rows,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option1_seeded_cvz3_and_mult_3pt_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
