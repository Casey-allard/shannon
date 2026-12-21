#!/usr/bin/env python3
"""Standalone reimplementation of the prior `verify_ensemble` residual audit.

Written from the definitions in the problem statement / prior common/c7sq.py
semantics, without importing prior code. Used for independent recomputation of
the reported residuals of prior near-candidates, and for exact control checks.

Definition
----------
C7 strong product C7 on V = Z7 x Z7 (49 vertices); u ~ v iff every coordinate
has cyclic distance <= 1. A general PSD beta-ensemble at rank r is
    rho >= 0 (r x r), beta_i^u >= 0 (i=0..m-1, u in V),
    sum_u beta_i^u = rho  for all i,
    beta_i^u beta_j^v = 0 for all i != j and u ~ v.
Residual metric = max(max elementwise |sum_u beta_i^u - rho|,
                      max ||beta_i^u beta_j^v||_F over i<j, u~v).
"""
from __future__ import annotations

import numpy as np

N = 7
NV = 49
VERT = [(x, y) for x in range(N) for y in range(N)]


def confusable(a, b) -> bool:
    dx = abs(a[0] - b[0])
    dy = abs(a[1] - b[1])
    return min(dx, N - dx) <= 1 and min(dy, N - dy) <= 1


M = np.array(
    [[1.0 if confusable(VERT[u], VERT[v]) else 0.0 for v in range(NV)]
     for u in range(NV)],
    dtype=np.float64,
)
assert M.shape == (NV, NV) and (M == M.T).all()
assert int(M.sum()) == NV * 9
CONF_ORDERED_PAIRS = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
assert len(CONF_ORDERED_PAIRS) == 49 * 9


def _herm_err(x: np.ndarray) -> float:
    return float(np.max(np.abs(x - x.conj().T))) if x.size else 0.0


def _min_eig(x: np.ndarray) -> float:
    h = 0.5 * (x + x.conj().T)
    return float(np.min(np.linalg.eigvalsh(h)))


def verify_ensemble_independent(rho, betas, tol: float = 1e-12) -> dict:
    """Independent residual audit with the same metric definitions as prior."""
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert r == r2 and rho.shape == (r, r) and nv == NV
    out = {"m": int(m), "r": int(r), "dim": int(NV)}

    herr_rho = _herm_err(rho)
    herr_beta = 0.0
    min_eig_beta = float("inf")
    for i in range(m):
        for u in range(nv):
            herr_beta = max(herr_beta, _herm_err(betas[i, u]))
            min_eig_beta = min(min_eig_beta, _min_eig(betas[i, u]))

    min_eig_rho = _min_eig(rho)

    sum_res = 0.0
    for i in range(m):
        s = betas[i].sum(axis=0)
        sum_res = max(sum_res, float(np.max(np.abs(s - rho))))

    worst_prod = 0.0
    worst_trace = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in CONF_ORDERED_PAIRS:
                k = betas[i, u] @ betas[j, v]
                nrm = float(np.linalg.norm(k))
                if nrm > worst_prod:
                    worst_prod = nrm
                if nrm > 1e-14:
                    tr = abs(np.trace(k))
                    if tr > worst_trace:
                        worst_trace = float(tr)

    rho_norm = float(np.linalg.norm(rho))
    out.update({
        "rho_fro": rho_norm,
        "hermiticity_rho": herr_rho,
        "hermiticity_beta_max": float(herr_beta),
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": float(min_eig_beta),
        "sum_residual": float(sum_res),
        "sum_residual_rel": float(sum_res / max(rho_norm, 1e-300)),
        "cross_product_fro_max": float(worst_prod),
        "cross_product_fro_rel": float(worst_prod / max(rho_norm ** 2, 1e-300)),
        "trace_product_abs_max_nontrivial": float(worst_trace),
    })
    out["residual_metric"] = max(out["sum_residual"], out["cross_product_fro_max"])
    out["feasible_numeric_1e-12"] = bool(
        herr_rho <= tol and herr_beta <= tol and min_eig_rho >= -tol
        and min_eig_beta >= -tol and out["sum_residual"] <= tol
        and out["residual_metric"] <= tol)
    return out


def povm_metrics_independent(rho, effects) -> dict:
    """Extra independent POVM-array metrics for controls (not the prior metric)."""
    rho = np.asarray(rho, dtype=np.complex128)
    effects = np.asarray(effects, dtype=np.complex128)
    m, nv, r, r2 = effects.shape
    assert r == r2 and rho.shape == (r, r) and nv == NV
    herm_rho = _herm_err(rho)
    herm_eff = float(np.max(np.abs(
        effects - effects.conj().transpose(0, 1, 3, 2))))
    min_eig_rho = _min_eig(rho)
    eff_min = min(_min_eig(effects[i, u]) for i in range(m) for u in range(nv))
    tr_rho = abs(complex(np.trace(rho)) - 1.0)
    sums = effects.sum(axis=1)
    comp = max(float(np.linalg.norm(sums[i] - rho)) for i in range(m))
    ortho_fro = 0.0
    ortho_abs = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in CONF_ORDERED_PAIRS:
                prod = effects[i, u] @ effects[j, v]
                ortho_fro = max(ortho_fro, float(np.linalg.norm(prod)))
                if prod.size:
                    ortho_abs = max(ortho_abs, float(np.max(np.abs(prod))))
    return {
        "trace_error": float(tr_rho),
        "hermiticity_rho": herm_rho,
        "hermiticity_effects_max": herm_eff,
        "min_eig_rho": min_eig_rho,
        "effects_min_eigenvalue": float(eff_min),
        "completeness_frobenius_max": float(comp),
        "orthogonality_frobenius_max": float(ortho_fro),
        "orthogonality_max_abs": float(ortho_abs),
        "numeric_rank_rho_gt_1e-9": int(np.sum(np.linalg.eigvalsh((rho + rho.conj().T) / 2) > 1e-9)),
    }


def _selftest() -> int:
    # rank-1 exact classical 10-code supported on a maximum independent set
    indep = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
             (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    assert len(indep) == 10
    assert all(not confusable(a, b) for i, a in enumerate(indep)
               for b in indep[i + 1:])
    effects = np.zeros((10, 49, 1, 1), dtype=np.complex128)
    for i, (x, y) in enumerate(indep):
        effects[i, x * 7 + y, 0, 0] = 1.0
    rho = np.array([[1.0 + 0j]], dtype=np.complex128)
    rho_b = rho
    betas = effects.copy()
    res = verify_ensemble_independent(rho_b, betas)
    pm = povm_metrics_independent(rho, effects)
    assert res["residual_metric"] == 0.0 and res["feasible_numeric_1e-12"]
    assert pm["orthogonality_frobenius_max"] == 0.0
    print("verify_ensemble_independent selftest ok: exact m=10 rank-1 residual 0.0")
    return 0


if __name__ == "__main__":
    raise SystemExit(_selftest())
