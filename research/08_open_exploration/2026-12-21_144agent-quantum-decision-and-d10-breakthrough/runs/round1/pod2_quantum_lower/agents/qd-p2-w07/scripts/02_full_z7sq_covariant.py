#!/usr/bin/env python3
"""qd-p2-w07 / 02: full Z7^2-covariant ansatz at d = r = 7.

Contents
--------
A. Exact structural facts (checked numerically on random/structured matrices):
   - with U_g = D_g (irreducible Weyl projective rep), full site-translation
     covariance beta_i^{u+g} = D_g beta_i^u D_g^* forces rho = I_7/7,
     Tr B_i = 1/49, and cross products B_i D_s B_j = 0 for s in S={-1,0,1}^2.
   - the exact local-orthogonality obstruction: at any site u, beta_i^u
     beta_j^u = 0 for i != j and B_i PSD nonzero -> m <= rank dim = 7.
     Combined with transitivity (each nonzero B_i is nonzero at *every* site)
     this excludes m=11 at r=7, and more generally m<=7 for any multiplicity
     r=7k (proved in README; numerically confirmed by the residual floor).
B. Projected-gradient search for the best full-Z7^2-covariant near-candidate
   at r=7, m=11 (the infeasible target), saving explicit arrays and the
   c7sq.verify_ensemble residual.
C. Stabilizer-orbit / MUB classification: build the 56 stabilizer states,
   the compatibility graph  <psi_i|D_s|psi_j>=0 for all s in S, max clique,
   and verify the resulting orbit ensembles with c7sq.verify_ensemble.
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARR = os.path.join(AGENT, "arrays")
# import the shared read-only prior definitions
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
PRIOR = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2",
)
sys.path.insert(0, os.path.join(PRIOR, "common"))
import c7sq  # noqa: E402

d = 7
omega = np.exp(2j * np.pi / d)
X = np.zeros((d, d), dtype=np.complex128)
for j in range(d):
    X[(j + 1) % d, j] = 1.0
Z = np.diag(omega ** np.arange(d)).astype(np.complex128)
I7 = np.eye(d, dtype=np.complex128)


def Dop(a, b):
    return (omega ** ((4 * a * b) % d)) * (
        np.linalg.matrix_power(X, a % d) @ np.linalg.matrix_power(Z, b % d)
    )


Dmat = {(a, b): Dop(a, b) for a in range(d) for b in range(d)}
glist = [(a, b) for a in range(d) for b in range(d)]
Slist = [(a % d, b % d) for a in (-1, 0, 1) for b in (-1, 0, 1)]
D_S = [Dmat[s] for s in Slist]
D_G = [Dmat[g] for g in glist]


def herm(x):
    return 0.5 * (x + x.conj().T)


def psd_project(x):
    x = herm(x)
    ev, V = np.linalg.eigh(x)
    ev = np.clip(ev, 0.0, None)
    return (V * ev) @ V.conj().T


def proj_psd_trace(B, tr=1.0 / 49.0):
    for i in range(B.shape[0]):
        Bi = psd_project(B[i])
        t = float(np.trace(Bi).real)
        if t <= 0:
            Bi = np.eye(d, dtype=np.complex128) / d
            t = 1.0
        B[i] = Bi * (tr / t)
    return B


def full_cov_residuals(B):
    """Reduced residuals for beta_i^u = D_u B_i D_u^* on the 49 sites."""
    m = B.shape[0]
    tr = np.array([np.trace(B[i]).real for i in range(m)])
    # sum rule: sum_u beta_i^u = 7 Tr(B_i) I_7 ; rho = I_7/7
    sum_res = float(np.max(np.abs(7.0 * tr - 1.0 / d)))
    rho = I7 / d
    raw_sum_res = 0.0
    for i in range(m):
        s = 7.0 * tr[i] * I7
        raw_sum_res = max(raw_sum_res, float(np.max(np.abs(s - rho))))
    cross_max = 0.0
    F = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for Ds in D_S:
                P = B[i] @ Ds @ B[j]
                nrm = float(np.linalg.norm(P))
                cross_max = max(cross_max, nrm)
                F += nrm * nrm
    return {
        "trace_min": float(tr.min()), "trace_max": float(tr.max()),
        "sum_raw_maxabs_vs_I7_over_7": raw_sum_res,
        "sum_residual_formula_7Tr_minus_1_over_7": sum_res,
        "cross_product_fro_max_reduced": cross_max,
        "F_reduced": float(F),
        "residual_metric_reduced": max(raw_sum_res, cross_max),
    }


def assemble_full_ensemble(B):
    """Materialise rho, beta_i^u on all 49 sites, shape (11,49,7,7)."""
    m = B.shape[0]
    rho = I7 / d
    betas = np.zeros((m, c7sq.NV, d, d), dtype=np.complex128)
    for i in range(m):
        for u, (a, b) in enumerate(c7sq.VERT):
            Du = Dmat[(a % d, b % d)]
            betas[i, u] = Du @ B[i] @ Du.conj().T
    return rho, betas


def initial_B(rng, kind="random", rank=3):
    m = 11
    B = np.zeros((m, d, d), dtype=np.complex128)
    if kind == "random":
        for i in range(m):
            Y = (rng.standard_normal((d, rank)) + 1j * rng.standard_normal((d, rank))) / np.sqrt(2)
            B[i] = Y @ Y.conj().T
    elif kind == "basis":
        for i in range(m):
            v = rng.standard_normal(d) + 1j * rng.standard_normal(d)
            if i < d:
                v = np.zeros(d, complex); v[i] = 1.0
            B[i] = np.outer(v, v.conj())
    return proj_psd_trace(B)


def optimize_full_covariant(seed=20261221, rank=3, iters=1500, lr=0.03, init_kind="random",
                            verbose=True):
    rng = np.random.default_rng(seed)
    B = initial_B(rng, init_kind, rank)
    m = B.shape[0]
    m1 = np.zeros_like(B)
    m2 = np.zeros_like(B)
    b1, b2, eps = 0.9, 0.999, 1e-12
    best = {"cross_product_fro_max_reduced": np.inf}
    t0 = time.time()
    last_improve = 0
    for it in range(1, iters + 1):
        G = np.zeros_like(B)
        for i in range(m):
            acc = np.zeros((d, d), dtype=np.complex128)
            for j in range(m):
                if i == j:
                    continue
                Bj2 = B[j] @ B[j]
                for Ds in D_S:
                    M = Ds @ Bj2 @ Ds.conj().T
                    acc += M @ B[i] + B[i] @ M
            G[i] = acc
        m1 = b1 * m1 + (1 - b1) * G
        m2 = b2 * m2 + (1 - b2) * (np.abs(G) ** 2)
        mhat = m1 / (1 - b1 ** it)
        vhat = m2 / (1 - b2 ** it)
        B = B - lr * mhat / (np.sqrt(vhat) + eps)
        B = proj_psd_trace(B)
        if it % 25 == 0 or it == 1:
            rr = full_cov_residuals(B)
            if rr["cross_product_fro_max_reduced"] < best["cross_product_fro_max_reduced"]:
                best = dict(rr)
                best["iter"] = it
                best["B"] = B.copy()
                last_improve = it
            if verbose and (it % 100 == 0 or it == 1):
                print(f"  seed={seed} rank={rank} init={init_kind} it={it} cross={rr['cross_product_fro_max_reduced']:.6e} F={rr['F_reduced']:.6e} sum={rr['sum_residual_formula_7Tr_minus_1_over_7']:.2e}", flush=True)
        if it - last_improve > 60 and it > 80:
            break
    best["elapsed_s"] = time.time() - t0
    best["seed"] = seed
    best["init_rank"] = rank
    best["init_kind"] = init_kind
    best["iters"] = iters
    return best


def max_clique(n, adj):
    """Simple Bron-Kerbosch with pivoting (n=56)."""
    best = []

    def bk(R, P, X):
        nonlocal best
        if not P and not X:
            if len(R) > len(best):
                best = list(R)
            return
        if len(R) + len(P) <= len(best):
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R + [v], P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}

    bk([], set(range(n)), set())
    return best


def main():
    results = {"agent": "qd-p2-w07", "module": "02_full_z7sq_covariant", "d": d}
    rng = np.random.default_rng(7)
    checks = {}
    R = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    B0 = psd_project(R @ R.conj().T)
    tw = sum(Dmat[g] @ B0 @ Dmat[g].conj().T for g in glist) / (d * d)
    checks["twirl_formula_err"] = float(np.max(np.abs(tw - (np.trace(B0) / d) * I7)))
    su = sum(Dmat[g] @ B0 @ Dmat[g].conj().T for g in glist)
    checks["sum_over_G_formula_err"] = float(np.max(np.abs(su - 7 * np.trace(B0) * I7)))
    A = []
    for g in glist:
        Dg = Dmat[g]
        A.append(np.kron(np.eye(d), Dg) - np.kron(Dg.T, np.eye(d)))
    A = np.vstack(A)
    sv = np.linalg.svd(A, compute_uv=False)
    checks["commutant_dimension"] = int(np.sum(sv < 1e-9))
    checks["commutant_smallest_svs"] = [float(x) for x in sv[-3:]]

    # multiplicity k=2 twirl check: U_g = D_g kron I_2
    D2 = [np.kron(Dg, np.eye(2)) for Dg in D_G]
    R2 = rng.standard_normal((14, 14)) + 1j * rng.standard_normal((14, 14))
    B2 = R2 @ R2.conj().T
    su2 = sum(Dg @ B2 @ Dg.conj().T for Dg in D2)
    T = B2.reshape(d, 2, d, 2)
    pt = np.zeros((2, 2), dtype=np.complex128)
    for ii in range(2):
        for jj in range(2):
            pt[ii, jj] = sum(T[a, ii, a, jj] for a in range(d))
    checks["multiplicity2_sum_over_G_eq_7I7_tensor_Tr7_err"] = float(
        np.max(np.abs(su2 - 7 * np.kron(np.eye(d), pt)))
    )
    checks["multiplicity2_twirl_eq_I7_over_7_tensor_Tr7_err"] = float(
        np.max(np.abs(su2 / (d * d) - np.kron(np.eye(d), pt) / d))
    )
    results["structural_checks"] = checks

    print("== full-Z7^2 covariant best-residual search (m=11, r=7, infeasible target) ==", flush=True)
    runs = []
    configs = [
        dict(seed=20261221, rank=3, init_kind="random", iters=300, lr=0.03),
        dict(seed=20261222, rank=1, init_kind="random", iters=300, lr=0.03),
        dict(seed=20261223, rank=2, init_kind="random", iters=300, lr=0.03),
    ]
    best_overall = None
    for cfg in configs:
        res = optimize_full_covariant(**cfg)
        rr = {k: v for k, v in res.items() if k != "B"}
        runs.append(rr)
        if best_overall is None or res["cross_product_fro_max_reduced"] < best_overall["cross_product_fro_max_reduced"]:
            best_overall = dict(res)
    results["search_runs"] = runs
    B_best = best_overall["B"]
    rho, betas = assemble_full_ensemble(B_best)
    ver = c7sq.verify_ensemble(rho, betas)
    red = full_cov_residuals(B_best)
    results["best_full_covariant_near_candidate"] = {
        "reduced": red,
        "verify_ensemble": ver,
        "note": "infeasible target (m=11 > 7 exact cap); this is only a numerical near-candidate, NOT a code",
    }
    man = c7sq.save_candidate(
        ARR, rho, betas,
        meta={
            "agent": "qd-p2-w07",
            "ansatz": "full Z7^2-covariant, U_g=D_g at r=7, m=11",
            "infeasible_by_exact_theorem": "at most 7 messages at r=7",
            "reduced": red,
        },
        prefix="full_cov_best_r7_m11_infeasible_target",
    )
    with open(os.path.join(OUT, "02_full_cov_best_arrays_manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    results["best_arrays_manifest"] = man

    print("== stabilizer-orbit compatibility graph ==", flush=True)
    mub = np.load(os.path.join(ARR, "stabilizer_mubs_d7.npz"))
    bases = mub["bases"]
    dirs = mub["directions"]
    states = []
    state_basis = []
    for bi in range(bases.shape[0]):
        for k in range(d):
            states.append(bases[bi, :, k])
            state_basis.append(bi)
    states = np.array(states)
    nst = len(states)
    tol = 1e-9
    adj_common = [set() for _ in range(nst)]
    adj_allS = [set() for _ in range(nst)]
    for i in range(nst):
        for j in range(i + 1, nst):
            vals = [abs(np.vdot(states[i], Ds @ states[j])) for Ds in D_S]
            if vals[0] < tol:
                adj_common[i].add(j); adj_common[j].add(i)
            if max(vals) < tol:
                adj_allS[i].add(j); adj_allS[j].add(i)
    clq_common = max_clique(nst, adj_common)
    clq_allS = max_clique(nst, adj_allS)
    results["stabilizer_compatibility"] = {
        "n_states": nst,
        "edges_stabilizer_states": int(sum(len(a) for a in adj_common) // 2),
        "edges_allS_compatible": int(sum(len(a) for a in adj_allS) // 2),
        "max_clique_mere_orthogonality": [int(x) for x in clq_common],
        "max_clique_mere_orthogonality_size": len(clq_common),
        "max_clique_allS_compatible": [int(x) for x in clq_allS],
        "max_clique_allS_compatible_size": len(clq_allS),
        "compatible_pairs_detail": [
            {"i": int(i), "j": int(j), "basis_i": int(state_basis[i]), "basis_j": int(state_basis[j])}
            for i in range(nst) for j in adj_allS[i] if i < j
        ][:50],
    }

    def orbit_ensemble(clique):
        q = len(clique)
        rho_c = I7 / d
        beta_c = np.zeros((q, c7sq.NV, d, d), dtype=np.complex128)
        for a_i, si in enumerate(clique):
            v = states[si]
            for u, (x, y) in enumerate(c7sq.VERT):
                w = Dmat[(x % d, y % d)] @ v
                beta_c[a_i, u] = np.outer(w, w.conj()) / (d * d)
        return rho_c, beta_c

    q = len(clq_allS)
    results["stabilizer_orbit_ensembles"] = []
    if q >= 1:
        rho_c, beta_c = orbit_ensemble(clq_allS)
        vc = c7sq.verify_ensemble(rho_c, beta_c)
        results["stabilizer_orbit_ensembles"].append({
            "size": q, "clique": [int(x) for x in clq_allS],
            "verify_ensemble": vc,
            "construction": "beta_i^u = P_{D_u psi_i}/49, psi_i stabilizer states",
        })
        c7sq.save_candidate(ARR, rho_c, beta_c, meta={
            "agent": "qd-p2-w07", "ansatz": "stabilizer Weyl-orbit rank-one",
            "clique_size": q, "clique": [int(x) for x in clq_allS],
        }, prefix="stabilizer_orbit_max_clique")
        if q >= 2:
            rho_c2, beta_c2 = orbit_ensemble(clq_allS[:2])
            vc2 = c7sq.verify_ensemble(rho_c2, beta_c2)
            results["stabilizer_orbit_ensembles"].append({
                "size": 2, "clique": [int(x) for x in clq_allS[:2]], "verify_ensemble": vc2,
            })
    rho1, beta1 = orbit_ensemble([0])
    v1 = c7sq.verify_ensemble(rho1, beta1)
    results["single_stabilizer_orbit_povm_check"] = v1

    with open(os.path.join(OUT, "02_full_z7sq_covariant.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(json.dumps({
        "structural_checks": checks,
        "best_search": {
            "cross_product_fro_max_reduced": best_overall["cross_product_fro_max_reduced"],
            "F_reduced": best_overall["F_reduced"],
            "verify_residual_metric": ver["residual_metric"],
            "verify_cross_product_fro_max": ver["cross_product_fro_max"],
            "verify_sum_residual": ver["sum_residual"],
        },
        "stabilizer_compat": {
            "edges_allS": results["stabilizer_compatibility"]["edges_allS_compatible"],
            "max_clique_allS_size": results["stabilizer_compatibility"]["max_clique_allS_compatible_size"],
            "max_clique_mere_orth_size": results["stabilizer_compatibility"]["max_clique_mere_orthogonality_size"],
        },
        "orbit_clique_size": q,
        "orbit_verify_residual": (results["stabilizer_orbit_ensembles"][0]["verify_ensemble"]["residual_metric"]
                                   if results["stabilizer_orbit_ensembles"] else None),
    }, indent=2))


if __name__ == "__main__":
    main()
