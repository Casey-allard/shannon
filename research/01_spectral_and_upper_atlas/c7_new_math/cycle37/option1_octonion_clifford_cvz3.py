#!/home/callard/shannon/.venv/bin/python
"""Cycle 37 — Option 1 Track 2:
Cayley Octonion / Fano G_2 / Clifford Cl(0,7) & Low-Rank Tucker/CP 3-Tensors
Evaluated with the Sound (G1-G3) CVZ 3-Tensor Quantum Functional on C_5, C_7, and C_7^c.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

# Import audited sound CVZ functional from cycle36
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
    make_circulant_fit_tensor,
    run_benchmarks,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle37")


def build_octonion_and_clifford() -> dict:
    """Build exact 8x8 octonion multiplication table & ternary Clifford Cl(0,7) matrices
    from cyclic Fano triples (i, i+1, i+3) mod 7.
    """
    # Fano directed triples: for each i in 0..6, e_{i+1} * e_{i+1+1} = e_{i+1+3} (1-indexed 1..7)
    # Using 0-indexed imaginary indices 0..6 (basis e_1..e_7): (i, i+1, i+3) mod 7
    mul = np.zeros((8, 8, 8), dtype=np.int32)  # mul[a, b, c] = coeff of e_c in e_a * e_b
    mul[0, 0, 0] = 1
    for a in range(1, 8):
        mul[0, a, a] = 1
        mul[a, 0, a] = 1
        mul[a, a, 0] = -1
    for base in range(7):
        i, j, k = (base % 7) + 1, ((base + 1) % 7) + 1, ((base + 3) % 7) + 1
        mul[i, j, k] = 1
        mul[j, k, i] = 1
        mul[k, i, j] = 1
        mul[j, i, k] = -1
        mul[k, j, i] = -1
        mul[i, k, j] = -1

    # Left multiplication matrices L_a[c, b] = <e_c, e_a * e_b> -> (L_a @ v)[c] = (e_a * v)_c
    L_mats = [mul[a, :, :].T.astype(np.float64) for a in range(8)]
    gammas = L_mats[1:]  # 7 generators gamma_0..gamma_6 of Cl(0,7)

    # Assert exact ternary entries and Clifford relations gamma_a gamma_b + gamma_b gamma_a == -2 delta_{ab} I_8
    for a in range(7):
        assert set(np.unique(gammas[a])).issubset({-1.0, 0.0, 1.0})
        for b in range(7):
            anti = gammas[a] @ gammas[b] + gammas[b] @ gammas[a]
            expected = -2.0 * (1.0 if a == b else 0.0) * np.eye(8)
            assert np.max(np.abs(anti - expected)) < 1e-12, f"Clifford relation failed for ({a},{b})"

    # Associative G_2 3-form phi[i,j,k] on imaginary octonions 0..6: <e_{i+1} * e_{j+1}, e_{k+1}>
    phi = mul[1:, 1:, 1:].astype(np.float64)
    assert int(np.sum(np.abs(phi) > 0.5)) == 42  # 7 Fano triples x 6 permutations

    return {"mul_table": mul, "L_mats": L_mats, "gammas": gammas, "phi_g2": phi}


def fit_projection_mask(n: int, adj: np.ndarray) -> np.ndarray:
    """Boolean mask of allowed entries in (n, n, n) tensor fitting G (diag + edge triples)."""
    mask = np.zeros((n, n, n), dtype=bool)
    for i in range(n):
        mask[i, i, i] = True
    for i, j, k in free_edge_triples(n, adj):
        mask[i, j, k] = True
    return mask


def project_to_fit(T: np.ndarray, mask: np.ndarray) -> np.ndarray:
    A = np.where(mask, T, 0.0 + 0.0j)
    for i in range(T.shape[0]):
        A[i, i, i] = 1.0
    return A


def construct_low_tucker_fit_tensor(
    n: int, adj: np.ndarray, ranks: tuple[int, int, int], seed: int = 0
) -> tuple[np.ndarray, float]:
    """Construct an exact tensor A fitting G whose Tucker ranks are <= ranks (or minimum residual)
    via smooth penalty L-BFGS-B + final exact hard projection and flattening-rank measurement.
    Parameterized by Tucker core G_{abc} and factors U0(n,r0), U1(n,r1), U2(n,r2):
      T_{ijk} = sum_{a,b,c} G_{abc} U0[i,a] U1[j,b] U2[k,c].
    Objective: sum_{i} |T_{iii} - 1|^2 + sum_{forbidden (i,j,k)} |T_{ijk}|^2.
    """
    rng = np.random.default_rng(seed)
    r0, r1, r2 = ranks
    mask = fit_projection_mask(n, adj)
    diag_idx = np.arange(n)

    # Parameter vector: core + 3 factors
    sz_c = r0 * r1 * r2
    sz_u0, sz_u1, sz_u2 = n * r0, n * r1, n * r2
    total = sz_c + sz_u0 + sz_u1 + sz_u2

    def unpack(v):
        o = 0
        G = v[o : o + sz_c].reshape(r0, r1, r2); o += sz_c
        U0 = v[o : o + sz_u0].reshape(n, r0); o += sz_u0
        U1 = v[o : o + sz_u1].reshape(n, r1); o += sz_u1
        U2 = v[o : o + sz_u2].reshape(n, r2)
        return G, U0, U1, U2

    def loss(v):
        G, U0, U1, U2 = unpack(v)
        T = np.einsum("abc,ia,jb,kc->ijk", G, U0, U1, U2)
        err_diag = T[diag_idx, diag_idx, diag_idx] - 1.0
        err_forb = T[~mask]
        return float(np.sum(err_diag ** 2) + np.sum(err_forb ** 2) + 1e-7 * np.sum(v ** 2))

    best_v = None
    best_loss = float("inf")
    # Include an algebraic Haemers/Lovasz umbrella initialization away from 0!
    M_gram = np.eye(n, dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                M_gram[i, j] = M_gram[j, i] = 0.5
    vals, vecs = np.linalg.eigh(M_gram)
    idx_top = np.argsort(vals)[::-1]
    U_init = vecs[:, idx_top[: min(n, r0)]]
    for trial in range(6):
        if trial == 0 and r0 == r1 == r2 and U_init.shape[1] == r0:
            G0 = np.zeros((r0, r1, r2))
            for a in range(r0):
                G0[a, a, a] = 1.0
            v0 = np.concatenate([G0.ravel(), U_init.ravel(), U_init.ravel(), U_init.ravel()])
        else:
            v0 = rng.normal(0.0, 0.8, size=total)
        res = minimize(loss, v0, method="L-BFGS-B", options={"maxiter": 1000, "ftol": 1e-16, "gtol": 1e-13})
        if res.fun < best_loss:
            best_loss = float(res.fun)
            best_v = res.x

    G, U0, U1, U2 = unpack(best_v)
    T_low = np.einsum("abc,ia,jb,kc->ijk", G, U0, U1, U2).astype(np.complex128)
    max_entry_err = float(
        max(
            np.max(np.abs(T_low[diag_idx, diag_idx, diag_idx] - 1.0)),
            np.max(np.abs(T_low[~mask])) if np.any(~mask) else 0.0,
        )
    )
    return T_low, max_entry_err


def construct_low_cp_fit_tensor(n: int, adj: np.ndarray, cp_rank: int, seed: int = 0) -> tuple[np.ndarray, float]:
    """Same for CP-rank r: T_{ijk} = sum_{a=1}^r U0[i,a] U1[j,a] U2[k,a]."""
    rng = np.random.default_rng(seed)
    mask = fit_projection_mask(n, adj)
    diag_idx = np.arange(n)

    def unpack(v):
        V = v.reshape(3, n, cp_rank)
        return V[0], V[1], V[2]

    def loss(v):
        U0, U1, U2 = unpack(v)
        T = np.einsum("ia,ja,ka->ijk", U0, U1, U2)
        err_diag = T[diag_idx, diag_idx, diag_idx] - 1.0
        err_forb = T[~mask]
        return float(np.sum(err_diag ** 2) + np.sum(err_forb ** 2) + 1e-7 * np.sum(v ** 2))

    best_v = None
    best_loss = float("inf")
    for trial in range(5):
        v0 = rng.normal(0.0, 0.6, size=3 * n * cp_rank)
        res = minimize(loss, v0, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-13, "gtol": 1e-10})
        if res.fun < best_loss:
            best_loss = float(res.fun)
            best_v = res.x

    U0, U1, U2 = unpack(best_v)
    T_cp = np.einsum("ia,ja,ka->ijk", U0, U1, U2).astype(np.complex128)
    max_entry_err = float(
        max(
            np.max(np.abs(T_cp[diag_idx, diag_idx, diag_idx] - 1.0)),
            np.max(np.abs(T_cp[~mask])) if np.any(~mask) else 0.0,
        )
    )
    return T_cp, max_entry_err


def main():
    t0 = time.time()
    print("=== Cycle 37 Option 1 Track 2: Octonion / Fano G_2 / Cl(0,7) & Low-Rank CVZ 3-Tensors ===")
    bench = run_benchmarks()
    octo = build_octonion_and_clifford()
    gammas = octo["gammas"]
    phi_g2 = octo["phi_g2"]
    print("[Calib Cl(0,7)] Exact anticommutation & G_2 3-form (42 nonzeros) verified.")

    adj_c5 = cycle_adj(5)
    adj_c7 = cycle_adj(7)
    adj_c7c = cycle_adj(7, complement=True)

    indep_c5 = find_max_indep_set(adj_c5)
    indep_c7 = find_max_indep_set(adj_c7)
    indep_c7c = find_max_indep_set(adj_c7c)

    # Family A: G_2 / Fano-induced Z_7-circulant tensors on C_7^c and C_7
    # Note: on C_7^c, {i, i+2, i+4} (cyclic differences {2,3,2}) are ALL triangles!
    # Also test phi_g2[i,j,k] masked to C_7^c and C_7 triangles!
    fam_a_results = []
    # Check Fano triangles vs C_7^c triangles
    c7c_tri_offsets = [(2, 4), (4, 2), (2, 5), (5, 2), (3, 5), (5, 3)]
    for label, params in [
        ("C7c_tri_real(+1)", {off: 1.0 for off in c7c_tri_offsets}),
        ("C7c_tri_real(-0.5)", {off: -0.5 for off in c7c_tri_offsets}),
        ("C7c_tri_dir_w3", {(2, 4): 1.0, (4, 2): -1.0, (2, 5): 0.5, (5, 2): -0.5, (3, 5): 0.5, (5, 3): -0.5}),
        ("C7c_tri_phase7", {(2, 4): np.exp(2j * math.pi / 7), (4, 2): np.exp(-2j * math.pi / 7)}),
    ]:
        A = make_circulant_fit_tensor(7, adj_c7c, params)
        assert_fits_graph(A, adj_c7c)
        res = cvz_quantum_functional(A, n_sinkhorn=180, also_lbfgs=True, indep_set=indep_c7c, alpha_lb=2.0)
        res_nu = cvz_quantum_functional(
            A, theta=(0.5, 0.25, 0.25), n_sinkhorn=160, also_lbfgs=True, indep_set=indep_c7c, alpha_lb=2.0
        )
        r = {"label": label, "F_1_3": res["F_theta"], "F_50_25_25": res_nu["F_theta"]}
        fam_a_results.append(r)
        print(f"[Fam A {label:18s}] F(1/3)={r['F_1_3']:.6f} | F(1/2,1/4,1/4)={r['F_50_25_25']:.6f}")

    # Direct G_2 3-form masked onto C_7^c and C_7 edge-triples
    for g_name, adj_g, indep_g, alb in [("C_7", adj_c7, indep_c7, 3.0), ("C_7^c", adj_c7c, indep_c7c, 2.0)]:
        mask_g = fit_projection_mask(7, adj_g)
        for coef in (0.5, 1.0, 1j):
            T_g2 = np.eye(7, dtype=np.complex128).reshape(7, 7, 1) * 0.0  # build (7,7,7)
            T_g2 = np.zeros((7, 7, 7), dtype=np.complex128)
            for i in range(7):
                T_g2[i, i, i] = 1.0
            T_g2 = np.where(mask_g, T_g2 + coef * phi_g2, 0.0)
            for i in range(7):
                T_g2[i, i, i] = 1.0
            assert_fits_graph(T_g2, adj_g)
            f_val = cvz_quantum_functional(T_g2, n_sinkhorn=160, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb)["F_theta"]
            fam_a_results.append({"label": f"{g_name}_G2phi({coef})", "F_1_3": f_val})
            print(f"[Fam A {g_name} G2phi({coef})] F(1/3)={f_val:.6f}")

    # Family B: Clifford Cl(0,7) spinor-projected 3-tensors tr(P gamma_i Q gamma_j R gamma_k) fitted/masked
    fam_b_results = []
    # Trace form T0[i,j,k] = (1/8) tr(gamma_i @ gamma_j @ gamma_k) = -phi_{ijk} (purely antisymmetric!)
    # Symmetric shifted trace form: gamma_i + s*I_8 -> normalize diagonal so T[i,i,i] = 1!
    for s_val in (1.0, 2.0):
        mats = [gammas[i] + s_val * np.eye(8) for i in range(7)]
        T_cl = np.einsum("iab,jbc,kca->ijk", np.array(mats), np.array(mats), np.array(mats))
        diag_scale = T_cl[0, 0, 0]
        T_cl = T_cl / diag_scale  # now T_cl[i,i,i] == 1 for all i!
        for g_name, adj_g, indep_g, alb in [("C_7", adj_c7, indep_c7, 3.0), ("C_7^c", adj_c7c, indep_c7c, 2.0)]:
            mask_g = fit_projection_mask(7, adj_g)
            A_cl = project_to_fit(T_cl, mask_g)
            assert_fits_graph(A_cl, adj_g)
            f_val = cvz_quantum_functional(A_cl, n_sinkhorn=160, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb)["F_theta"]
            r = {"label": f"Cl07_tr_{g_name}_s{s_val}", "F_1_3": f_val}
            fam_b_results.append(r)
            print(f"[Fam B {r['label']:20s}] F(1/3)={f_val:.6f}")

    # Family C: Explicit Low-Tucker-Rank & Low-CP-Rank 3-tensors fitting C_5, C_7, C_7^c!
    fam_c_results = []
    configs = [
        ("C_5", 5, adj_c5, indep_c5, 2.0, TH5, "tucker", (3, 3, 3)),
        ("C_5", 5, adj_c5, indep_c5, 2.0, TH5, "cp", 3),
        ("C_5", 5, adj_c5, indep_c5, 2.0, TH5, "tucker", (2, 3, 3)),
        ("C_7", 7, adj_c7, indep_c7, 3.0, TH7, "tucker", (4, 4, 4)),
        ("C_7", 7, adj_c7, indep_c7, 3.0, TH7, "tucker", (3, 4, 4)),
        ("C_7", 7, adj_c7, indep_c7, 3.0, TH7, "cp", 4),
        ("C_7", 7, adj_c7, indep_c7, 3.0, TH7, "cp", 3),
        ("C_7^c", 7, adj_c7c, indep_c7c, 2.0, TH7C, "tucker", (3, 3, 3)),
        ("C_7^c", 7, adj_c7c, indep_c7c, 2.0, TH7C, "cp", 3),
    ]
    for g_name, n_g, adj_g, indep_g, alb, th_g, kind, rk in configs:
        if kind == "tucker":
            T_raw, max_err = construct_low_tucker_fit_tensor(n_g, adj_g, rk, seed=3700 + n_g + sum(rk))
        else:
            T_raw, max_err = construct_low_cp_fit_tensor(n_g, adj_g, rk, seed=3750 + n_g + rk)
        mask_g = fit_projection_mask(n_g, adj_g)
        exact_fit = max_err < 1e-6
        if exact_fit:
            A_eval = project_to_fit(T_raw, mask_g)
            assert_fits_graph(A_eval, adj_g)
            f_uni = cvz_quantum_functional(A_eval, n_sinkhorn=180, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb)["F_theta"]
            f_nu = cvz_quantum_functional(
                A_eval, theta=(0.5, 0.25, 0.25), n_sinkhorn=180, also_lbfgs=True, indep_set=indep_g, alpha_lb=alb
            )["F_theta"]
            flat_rks_raw = [
                int(np.linalg.matrix_rank(T_raw.reshape(n_g, -1), tol=1e-7)),
                int(np.linalg.matrix_rank(np.moveaxis(T_raw, 1, 0).reshape(n_g, -1), tol=1e-7)),
                int(np.linalg.matrix_rank(np.moveaxis(T_raw, 2, 0).reshape(n_g, -1), tol=1e-7)),
            ]
            flat_rks_proj = [
                int(np.linalg.matrix_rank(A_eval.reshape(n_g, -1), tol=1e-10)),
                int(np.linalg.matrix_rank(np.moveaxis(A_eval, 1, 0).reshape(n_g, -1), tol=1e-10)),
                int(np.linalg.matrix_rank(np.moveaxis(A_eval, 2, 0).reshape(n_g, -1), tol=1e-10)),
            ]
        else:
            f_uni, f_nu, flat_rks_raw, flat_rks_proj = None, None, None, None
        row = {
            "graph": g_name,
            "kind": kind,
            "rank_spec": list(rk) if isinstance(rk, tuple) else rk,
            "max_entry_err": max_err,
            "exact_fit": exact_fit,
            "flat_ranks_raw": flat_rks_raw,
            "flat_ranks_proj": flat_rks_proj,
            "F_1_3": f_uni,
            "F_50_25_25": f_nu,
        }
        fam_c_results.append(row)
        print(
            f"[Fam C {g_name:5s} {kind:6s} {str(rk):9s}] err={max_err:.2e} fit={str(exact_fit):5s} | "
            f"raw={flat_rks_raw} proj={flat_rks_proj} | F(1/3)={f_uni} | F(.5,.25,.25)={f_nu}"
        )

    out = {
        "cycle": 37,
        "track": "Option 1 Track 2 — Octonion / Fano G_2 / Cl(0,7) & Low-Rank CVZ 3-Tensors",
        "elapsed_s": time.time() - t0,
        "benchmarks": bench,
        "family_A_g2_fano": fam_a_results,
        "family_B_clifford": fam_b_results,
        "family_C_low_rank": fam_c_results,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option1_octonion_clifford_cvz3_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
