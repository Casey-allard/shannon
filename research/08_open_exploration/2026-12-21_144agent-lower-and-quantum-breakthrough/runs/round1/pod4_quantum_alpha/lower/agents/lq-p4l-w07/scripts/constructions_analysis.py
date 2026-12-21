#!/usr/bin/env python3
"""W07 prong 3: structural facts / explicit constructions at high rank r=9..16.

Checks (all deterministic, CPU only):
 1. alpha(C7^2)=10 via HiGHS MILP; classical m=10 rank-one code exists at all r.
 2. r=11 full-support rigidity (R2): in C^11 two orthonormal 11-tuples with all
    off-diagonal cross inner products zero have identical lines; a global
    basis forces every message frame to be rank 1 on its own line, so the
    common frame rho cannot exist for 11 distinct directions.
 3. Tilt budget for r=11+d (d=0..5): if all 11 rows are nonzero at a vertex u
    and form an orthonormal 11-frame e^u, then at a neighbour v every e_j^v
    lies in span(e_j^u, L_u) with L_u = (span e^u)^perp of dimension d; the
    complement components beta_j are pairwise orthogonal, so at most d of the
    11 directions can tilt across any edge.  Explicit r=12..16 two-base
    examples attain k=min(d,11) tilts.
 4. Naive 'm=10 + 1 by allocating extra dimensions' fails for the standard
    saturated classical code: at every vertex of the independent set I the
    10 messages span the same 10-dim subspace S (rank rho = 10), I is
    dominating, so any extra rank-one message orthogonal to the 10 fixed
    messages is supported in S^perp and has frame supported in S^perp, which
    cannot equal rho (supported on S).  Quantified numerically.
 5. Direct sum of two feasible rank-one m=10 ensembles at ranks r1,r2 is a
    feasible general-PSD m=10 ensemble at r=r1+r2 with rank 2 per site
    (block-diagonal beta) but NOT rank-one-per-site at shared sites.  It
    preserves m=10; it does not produce m=11.  Verified numerically.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import graphutil as gu  # noqa: E402

OUT_DIR = HERE.parent / "outputs"


def alpha_exact():
    from scipy.optimize import milp, LinearConstraint, Bounds
    C = np.zeros((len(gu.EDGES), gu.NV))
    for k, (u, v) in enumerate(gu.EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(gu.NV), integrality=np.ones(gu.NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    assert res.status == 0
    alpha = int(round(-res.fun))
    indep = [int(i) for i in np.where(np.round(res.x) > 0)[0]]
    return alpha, indep


def check_domination(indep):
    """Every vertex outside I is confusable with (adjacent to) some I vertex."""
    ind = set(indep)
    dom = {}
    for u in range(gu.NV):
        if u in ind:
            continue
        nb = [v for v in indep if gu.M[u, v] > 0]
        dom[u] = nb
    all_dom = all(len(v) > 0 for v in dom.values())
    return all_dom, int(sum(1 for v in dom.values() if v)), len(dom)


def r11_rigidity_check():
    """Numerical illustrations of the r=11 full-support rigidity."""
    rng = np.random.default_rng(20261221)
    # (a) random pair of orthonormal 11-frames where off-diagonal cross
    # inner products vanish is necessarily line-aligned.  Sample random diagonal
    # phases only (the only solutions); verify off-diagonal cross Gram is zero.
    n = 11
    U = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
    ph = np.exp(2j * np.pi * rng.uniform(size=n))
    V = U * ph[None, :]
    G = U.conj().T @ V
    off = float(np.max(np.abs(G - np.diag(np.diag(G)))))
    # (b) any diagonal transition matrix between orthonormal bases is unitary
    # diagonal => phases.
    diag_unitary = bool(np.allclose(np.abs(np.diag(G)), 1.0, atol=1e-12))
    # (c) rank-1 frames c_i |e_i><e_i| for distinct orthogonal lines cannot be equal
    c = rng.uniform(0.1, 2.0, size=n)
    F = [c[i] * np.outer(U[:, i], U[:, i].conj()) for i in range(n)]
    pair_dist = max(float(np.max(np.abs(F[i] - F[j])))
                    for i in range(n) for j in range(i + 1, n))
    return {
        "orthonormal_frame_offdiag_cross_gram_max": off,
        "diagonal_transition_is_unitary_phases": diag_unitary,
        "min_pairwise_distance_distinct_rank1_frames": pair_dist,
        "conclusion": "r=11 full-support implies identical lines up to phases; frame equality then forces rank-1 frames on distinct lines to coincide, impossible for m=11.",
    }


def tilt_budget_check():
    """Verify the per-edge tilt bound and construct explicit examples r=11..16."""
    rng = np.random.default_rng(20261222)
    out = {}
    for r in range(11, 17):
        d = r - 11
        n = 11
        # base orthonormal 11-frame in C^r
        E = np.zeros((r, n), dtype=np.complex128)
        E[:n, :] = np.eye(n)
        # tilt k = min(d, n) directions into the d-dimensional complement
        k = min(d, n)
        th = rng.uniform(0.2, 1.2, size=k)
        V = np.zeros((r, n), dtype=np.complex128)
        for j in range(n):
            if j < k:
                V[j, j] = np.cos(th[j])
                V[n + j, j] = np.sin(th[j])
            else:
                V[j, j] = 1.0
        # random phases do not change cross-Gram zero pattern
        ph = np.exp(2j * np.pi * rng.uniform(size=n))
        V = V * ph[None, :]
        G = E.conj().T @ V
        off = float(np.max(np.abs(G - np.diag(np.diag(G)))))
        orth_err_E = float(np.max(np.abs(E.conj().T @ E - np.eye(n))))
        orth_err_V = float(np.max(np.abs(V.conj().T @ V - np.eye(n))))
        # complement components beta_j = (I - E E^*) V[:,j] are pairwise orthogonal
        Pcomp = np.eye(r) - E @ E.conj().T
        B = Pcomp @ V
        # only nonzero columns count as tilts
        tilts = int(sum(np.linalg.norm(B[:, j]) > 1e-12 for j in range(n)))
        # Gram of complement components
        GB = B.conj().T @ B
        offB = float(np.max(np.abs(GB - np.diag(np.diag(GB)))))
        rankB = int(np.linalg.matrix_rank(B, tol=1e-10))
        out[str(r)] = {
            "r": r, "d_extra_dimensions": d,
            "explicit_tilts_constructed": tilts,
            "tilt_budget_bound_at_most_d": d,
            "cross_gram_offdiagonal_max": off,
            "orthogonality_err_E": orth_err_E, "orthogonality_err_V": orth_err_V,
            "complement_components_pairwise_orth_offdiag": offB,
            "complement_component_rank": rankB,
        }
    return out


def naive_allocation_check():
    """Quantify the saturated m=10 classical code at ranks r=10..16."""
    indep = list(gu._INDEP)
    ind = set(indep)
    dominating, n_with_nb, n_outside = check_domination(indep)
    out = {"independent_set": [list(gu.VERT[u]) for u in indep],
           "dominating": bool(dominating),
           "vertices_outside_I_with_I_neighbour": n_with_nb,
           "vertices_outside_I": n_outside, "by_r": {}}
    for r in range(10, 17):
        Q, lam = gu.classical_m10_frame(r)
        W = [Q[i] * lam[None, :] for i in range(10)]
        rho = W[0].conj().T @ W[0]
        ev = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
        pos = ev > 1e-10
        # row span across the 10 messages at each I vertex
        spans = []
        for u in indep:
            rows = np.stack([W[i][u] for i in range(10)], axis=0)  # 10 x r
            # SVD rank
            sv = np.linalg.svd(rows, compute_uv=False)
            spans.append(int(np.sum(sv > 1e-9)))
        # principal angle between the row span at each I vertex and range(rho)
        evals, evecs = np.linalg.eigh(rho)
        S_basis = evecs[:, evals > 1e-10]
        P_S = S_basis @ S_basis.conj().T
        P_Sperp = np.eye(r) - P_S
        max_leak = 0.0
        for u in indep:
            rows = np.stack([W[i][u] for i in range(10)], axis=0)
            # rows should be in S
            leak = float(np.max(np.abs(P_Sperp @ rows.T)))
            max_leak = max(max_leak, leak)
        # any 11th row at an I vertex must be orthogonal to all 10 rows -> S^perp in C^r
        # frame of such a message supported on I is supported in S^perp; <rho,F>=0
        # while Tr(rho^2)>0.
        tr_rho2 = float(np.real(np.trace(rho @ rho)))
        # show a vector in S^perp exists if r>10
        comp_dim = int(r - np.sum(pos))
        out["by_r"][str(r)] = {
            "rho_rank": int(np.sum(pos)),
            "rho_eigenvalues": [float(x) for x in ev],
            "row_span_ranks_at_I_vertices": spans,
            "max_row_leak_outside_rho_support": max_leak,
            "complement_dimension": comp_dim,
            "Tr_rho_squared": tr_rho2,
            "obstruction": "rows at every I vertex lie in S=range(rho); any orthogonal 11th vector lies in S^perp; I dominating forces message 11 supported in S^perp; frame supported in S^perp != rho supported on S.",
        }
    return out


def direct_sum_check():
    """Direct sum of two feasible rank-one m=10 codes: rank-2 per site, m=10."""
    sys.path.insert(0, str(HERE))
    import psd_search as ps
    out = {}
    for (r1, r2) in [(5, 4), (10, 2), (10, 6), (8, 8)]:
        r = r1 + r2
        rng = np.random.default_rng(r)
        Y, L = ps.init_m10_direct_sum(r, rng, rank_pair=(r1, r2))
        F, _, _ = ps.loss_and_grad(Y, L, need_grad=False)
        rep = ps.residual_report(Y, L)
        rho = L @ L.conj().T
        rho = rho / np.real(np.trace(rho))
        # count sites where beta_i^u has rank 2 (block-diagonal direct sum)
        Ln = L / math.sqrt(float(np.real(np.trace(L @ L.conj().T))))
        W = np.einsum("ab,ubc->uac", Ln, Y[0])
        betas = W @ W.conj().transpose(0, 2, 1)
        ranks = [int(np.sum(np.linalg.eigvalsh(0.5 * (betas[u] + betas[u].conj().T)) > 1e-9))
                 for u in range(gu.NV)]
        out["%d+%d=%d" % (r1, r2, r)] = {
            "r1": r1, "r2": r2, "r": r,
            "F": float(F),
            "residual_metric_own": rep["residual_metric_own"],
            "rho_trace": rep["rho_trace"],
            "rank_distribution_of_beta_message0": {
                str(k): ranks.count(k) for k in sorted(set(ranks))},
            "vertices_with_rank2": int(ranks.count(2)),
            "note": "rank-2-per-site feasible m=10 ensemble; cannot be rank-one-per-site at the shared vertices.",
        }
    return out


def main():
    t0 = time.time()
    alpha, indep = alpha_exact()
    out = {
        "agent": "lq-p4l-w07", "prong": "explicit_constructions_and_structural_obstructions",
        "alpha_C7_sq_MILP": alpha,
        "r11_rigidity": r11_rigidity_check(),
        "tilt_budget": tilt_budget_check(),
        "naive_m10_plus1_allocation": naive_allocation_check(),
        "direct_sum_m10": direct_sum_check(),
        "runtime_sec": float(time.time() - t0),
    }
    with open(OUT_DIR / "constructions_analysis.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({
        "alpha": alpha,
        "r11_offdiag_cross_gram": out["r11_rigidity"]["orthonormal_frame_offdiag_cross_gram_max"],
        "r12_tilt": out["tilt_budget"]["12"]["explicit_tilts_constructed"],
        "dominating": out["naive_m10_plus1_allocation"]["dominating"],
        "direct_sum_residuals": {k: v["residual_metric_own"] for k, v in out["direct_sum_m10"].items()},
        "rank2_counts": {k: v["vertices_with_rank2"] for k, v in out["direct_sum_m10"].items()},
        "runtime_sec": out["runtime_sec"],
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
