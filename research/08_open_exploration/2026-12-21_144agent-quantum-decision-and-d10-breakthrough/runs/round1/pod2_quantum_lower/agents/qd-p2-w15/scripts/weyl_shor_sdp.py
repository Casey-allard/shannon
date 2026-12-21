#!/usr/bin/env python3
"""Symmetry-reduced level-1 Shor / moment relaxation for the d=7
Weyl-Heisenberg-covariant m=11 ansatz on C7 (strong) C7.

Ansatz
------
r = d = 7.  Group G = Z7^2 represented by the Heisenberg-Weyl unitaries
U_g = X^{g1} Z^{g2} (ZX = w XZ).  Vertices of C7 (strong) C7 are g in Z7^2.
A covariant ensemble is fixed by 11 seed matrices B_i = beta_i^{(0,0)}:
    beta_i^g = U_g B_i U_g^*,        B_i Hermitian 7x7.
Exact constraints:
    B_i >= 0,   sum_g beta_i^g = I/7  <=>  Tr(B_i) = 1/49,
    B_i U_Delta B_j U_Delta^* = 0   for i != j, Delta in {-1,0,1}^2 mod 7.

Relaxation (level-1 moment / Shor in the 49 real coordinates of Herm_7)
------------------------------------------------------------------------
The Shor SDP is convex and invariant under
  * message permutations S_m,
  * gauge conjugation B_i -> U_a B_i U_a^* (a in G).
We average over both groups.  In an orthonormal Hermitian basis E_alpha of
Herm_7 (E_0 = I/sqrt(7), plus 24 real 2D pairs transforming under the 24
nontrivial characters of G), the gauge invariant second moment matrices are
        Sigma_{ii} = sum_rho mu_rho P_rho,
        Sigma_{ij} = sum_rho nu_rho P_rho   (i != j),
where P_0 = e_0 e_0^T and P_rho = e_a e_a^T + e_b e_b^T for the 24 pairs.
The trace constraint fixes x_i^0 = Tr(E_0 B_i) = 1/(49 sqrt 7) for every
seed, hence mu_0 = nu_0 = 1/(49^2 * 7).

The resulting relaxation is a small LP in (mu_rho, nu_rho), rho=1..24:
  * quadratic matrix equations B_i U_Delta B_j U_Delta^* = 0 for i!=j,
    Delta in N0: their expectations are linear in Sigma_{ij}; by gauge
    invariance they are scalar, so they reduce to 9 scalar equations on nu.
  * positivity 0 <= E Tr(beta_i^0 beta_j^Delta) <= 1/343.
  * PSD of the moment matrix: mu_rho - nu_rho >= 0, mu_rho + 10 nu_rho >= 0.
  * diagonal seed purity bounds 1/16807 <= E Tr(B_i^2) <= 1/2401.

Every constraint is a necessary consequence of an exact covariant ensemble;
infeasibility excludes the d=7 Weyl-covariant ansatz, NOT global alpha*.
"""
from __future__ import annotations

import json
import os
import sys
import time
import warnings

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib_c7sq as L  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")
W = np.exp(2j * np.pi / 7.0)
G = 7


def build_basis():
    """Orthonormal Hermitian basis of Herm_7, with grouping into 25 irreps."""
    U = L.WEYL
    E = [np.eye(7, dtype=complex) / np.sqrt(7.0)]
    group = [{"dim": 1, "members": [0], "g": (0, 0)}]
    reps = []
    seen = set()
    for a in range(7):
        for b in range(7):
            g = (a, b)
            if g == (0, 0) or g in seen:
                continue
            ng = ((-a) % 7, (-b) % 7)
            seen.add(g)
            seen.add(ng)
            Ug = U[g]
            Hp = (Ug + Ug.conj().T) / np.sqrt(14.0)
            Hm = (Ug - Ug.conj().T) / (1j * np.sqrt(14.0))
            assert np.max(np.abs(Hp - Hp.conj().T)) < 1e-12
            assert np.max(np.abs(Hm - Hm.conj().T)) < 1e-12
            E.append(Hp)
            E.append(Hm)
            group.append({"dim": 2, "members": [len(E) - 2, len(E) - 1], "g": g})
    E = np.array(E)
    assert E.shape == (49, 7, 7)
    # orthonormality Tr(E_a E_b) = delta_ab
    gram = np.einsum("aij,bji->ab", E, E).real
    assert np.max(np.abs(gram - np.eye(49))) < 1e-11
    return E, group


def trace_ops(E, U):
    """Q_Delta^{ab} = Tr(E_a U_Delta E_b U_Delta^dagger), real symmetric? """
    Qs = {}
    for g, Ug in U.items():
        Ugd = Ug.conj().T
        Q = np.zeros((49, 49))
        # E_a Ug E_b Ug^dagger
        T = np.einsum("aij,jk,bkl,lm->abim", E, Ug, E, Ugd)  # too big? do loop
        for a in range(49):
            AU = E[a] @ Ug
            for b in range(49):
                Q[a, b] = np.trace(AU @ E[b] @ Ugd).real
        Qs[g] = Q
    return Qs


def main():
    os.makedirs(OUT, exist_ok=True)
    E, group = build_basis()
    m = 11
    n_irr = len(group)  # 25
    dims = np.array([gr["dim"] for gr in group], dtype=float)
    print("basis built: 49 Hermitian matrices, %d irreps; dims: %s" %
          (n_irr, dims.astype(int).tolist()))
    assert len(group) == 25
    print("gauge-check...")
    # verify gauge conjugation is orthogonal and preserves the pair subspaces
    U = L.WEYL
    Ra = {}
    for a, g in enumerate([(1, 0), (0, 1)]):
        Ug = U[g]
        R = np.zeros((49, 49))
        for al in range(49):
            Bp = Ug @ E[al] @ Ug.conj().T
            for be in range(49):
                R[be, al] = np.trace(E[be] @ Bp).real
        assert np.max(np.abs(R @ R.T - np.eye(49))) < 1e-10
        Ra[g] = R

    # Build Q_Delta and irreducible weights
    t0 = time.time()
    Qs = trace_ops(E, U)
    print("traces computed in %.1fs" % (time.time() - t0))
    # weights w[rho, Delta] = sum_{alpha in block rho} Q_Delta[alpha,alpha]
    Delta_list = [(a, b) for a in range(7) for b in range(7)]
    didx = {d: k for k, d in enumerate(Delta_list)}
    w = np.zeros((n_irr, 49))
    for k, d in enumerate(Delta_list):
        Q = Qs[d]
        for rho, gr in enumerate(group):
            w[rho, k] = float(np.sum([Q[a, a] for a in gr["members"]]))
    # w for trivial irrep should be 1 for all Delta
    assert np.max(np.abs(w[0] - 1.0)) < 1e-9, w[0]
    # sum over Delta of w_rho = 0 for nontrivial rho
    print("row sums of weights (should be 49 for trivial, 0 otherwise):")
    print(np.round(w.sum(axis=1), 8))
    assert np.max(np.abs(w[0].sum() - 49.0)) < 1e-8
    assert np.max(np.abs(w[1:].sum(axis=1))) < 1e-8

    # verify gauge invariance makes T_Delta scalar for symmetric Sigma_o
    # build P_rho matrices
    Ps = []
    for gr in group:
        P = np.zeros((49, 49))
        for a in gr["members"]:
            P[a, a] = 1.0
        Ps.append(P)
    for d in [(0, 0), (1, 1), (0, 1)]:
        # random nu values giving invariant Sigma_o
        rng = np.random.default_rng(0)
        nu = rng.normal(size=n_irr)
        Sig = sum(nu[r] * Ps[r] for r in range(n_irr))
        T = np.zeros((7, 7), dtype=complex)
        for al in range(49):
            for be in range(49):
                if Sig[al, be] != 0:
                    T += Sig[al, be] * E[al] @ U[d] @ E[be] @ U[d].conj().T
        off = T - np.trace(T) / 7.0 * np.eye(7)
        print("gauge check Delta=%s: T scalar residual %.2e" % (d, np.max(np.abs(off))))
        assert np.max(np.abs(off)) < 1e-9

    # ---------------- LP/SDP ----------------
    m0 = 1.0 / (49.0 * np.sqrt(7.0))
    m0sq = m0 * m0  # 1/16807
    assert abs(m0sq - 1.0 / 16807.0) < 1e-15
    mu = cp.Variable(n_irr, name="mu")
    nu = cp.Variable(n_irr, name="nu")
    # fix trivial component (deterministic trace coordinate)
    cons = [mu[0] == m0sq, nu[0] == m0sq]
    # positivity / upper bounds of E Tr(beta_i^0 beta_j^Delta) for all Delta
    for k, d in enumerate(Delta_list):
        q = sum(w[r, k] * nu[r] for r in range(n_irr))
        p = sum(w[r, k] * mu[r] for r in range(n_irr))
        cons.append(q >= 0)
        cons.append(q <= 1.0 / 343.0)
        cons.append(p >= 0)
        cons.append(p <= 1.0 / 343.0)
    # zero constraints for i!=j on the closed neighbourhood of 0
    zero_rows = []
    for d in L.NEIGH0:
        k = didx[d]
        row = np.array([w[r, k] for r in range(n_irr)])
        # sum_rho w_rho(d) nu_rho = 0
        cons.append(sum(w[r, k] * nu[r] for r in range(n_irr)) == 0)
        zero_rows.append((d, row))
    # diagonal purity bounds E Tr(B_i^2)
    p0 = sum(w[r, didx[(0, 0)]] * mu[r] for r in range(n_irr))
    cons.append(p0 >= 1.0 / 16807.0)
    cons.append(p0 <= 1.0 / 2401.0)
    # moment matrix PSD (per irrep, 11x11 with diag mu and off nu)
    for r in range(1, n_irr):
        cons.append(mu[r] - nu[r] >= 0)
        cons.append(mu[r] + (m - 1) * nu[r] >= 0)

    # feasibility problem
    prob = cp.Problem(cp.Minimize(0), cons)
    t0 = time.time()
    rec = {"solver": "CLARABEL", "n_vars": 2 * n_irr, "n_constraints": len(cons)}
    try:
        with warnings.catch_warnings(record=True) as wlist:
            warnings.simplefilter("always")
            val = prob.solve(solver=cp.CLARABEL)
            ws = [str(x.message) for x in wlist]
        rec.update({"status": str(prob.status), "value": None if val is None else float(val),
                    "warnings": ws, "time": time.time() - t0})
    except Exception as e:  # noqa: BLE001
        rec.update({"status": "EXC:" + type(e).__name__, "time": time.time() - t0,
                    "exc": str(e)})
    print("Weyl-covariant d=7 reduced Shor SDP:", rec["status"], "time %.2fs" % rec["time"],
          "warnings:", rec.get("warnings"))
    out = {"relaxation": "weyl_covariant_d7_level1_shor",
           "ansatz": "r=d=7, Weyl-Heisenberg covariant (Z7^2), S_m x gauge averaged",
           "m": m, "status": rec["status"], "time": rec["time"],
           "n_vars": int(2 * n_irr), "n_constraints": int(len(cons)),
           "warnings": rec.get("warnings", []),
           "weights_w_rho_Delta": w.tolist(),
           "basis_note": "E0=I/sqrt7, 24 pairs (U_g+-U_g^dagger)/sqrt14",
           "group_reps": [{"dim": int(gr["dim"]), "members": gr["members"], "g": list(gr["g"])}
                          for gr in group],
           "fixed_mu0_nu0": float(m0sq),
           "zero_delta_rows": [{"delta": list(d), "row": row.tolist()}
                               for d, row in zero_rows],
           }
    if mu.value is not None and nu.value is not None:
        muv = np.asarray(mu.value).ravel()
        nuv = np.asarray(nu.value).ravel()
        out["mu"] = [float(x) for x in muv]
        out["nu"] = [float(x) for x in nuv]
        out["mu_minus_nu_min"] = float(np.min(muv[1:] - nuv[1:]))
        out["mu_plus_10nu_min"] = float(np.min(muv[1:] + 10 * nuv[1:]))
        # residual of zero equations
        zres = []
        for d, row in zero_rows:
            zres.append(float(row @ nuv))
        out["zero_equation_max_abs"] = float(np.max(np.abs(zres)))
        out["zero_equation_values"] = zres
        out["h_ij_all_delta_min"] = float(np.min([sum(w[r, k] * nuv[r] for r in range(n_irr))
                                                  for k in range(49)]))
        out["h_ij_all_delta_max"] = float(np.max([sum(w[r, k] * nuv[r] for r in range(n_irr))
                                                  for k in range(49)]))
        out["h_ii_all_delta_min"] = float(np.min([sum(w[r, k] * muv[r] for r in range(n_irr))
                                                  for k in range(49)]))
        out["h_ii_all_delta_max"] = float(np.max([sum(w[r, k] * muv[r] for r in range(n_irr))
                                                  for k in range(49)]))
        out["p0_value"] = float(sum(w[r, didx[(0, 0)]] * muv[r] for r in range(n_irr)))
    # dual variables (LP/SDP Farkas may be available if infeasible)
    try:
        out["dual_status"] = str(prob.status)
        if prob.status in ("infeasible", "infeasible_inaccurate"):
            out["dual_note"] = ("CLARABEL infeasible; dual certificate vectors can be extracted "
                                "from prob.constraints[i].dual_value")
            dvals = [None if c.dual_value is None else np.asarray(c.dual_value).tolist()
                     for c in prob.constraints]
            # compress: only non-negligible entries
            out["dual_nonzero"] = [
                {"i": i, "value": (float(dvals[i]) if not isinstance(dvals[i], list)
                                   else [float(x) for x in dvals[i]])}
                for i in range(len(dvals))
                if dvals[i] is not None and (np.max(np.abs(np.asarray(dvals[i], dtype=float))) > 1e-12)
            ]
    except Exception as e:  # noqa: BLE001
        out["dual_error"] = str(e)

    with open(os.path.join(OUT, "weyl_shor_sdp.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("written", os.path.join(OUT, "weyl_shor_sdp.json"))
    return out


if __name__ == "__main__":
    main()
