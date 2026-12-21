#!/usr/bin/env python3
"""qd-p2-w07 / 03: subgroup (line Z7 <= Z7^2) covariant ansatz, d = r = 7.

Full Z7^2 covariance is transitive on the 49 sites and is excluded for m=11
by the per-site rank bound (see README).  Here we break transitivity down to
an order-7 subgroup H=<h> (a line in Z7^2).  The site space splits into 7
H-orbits (cosets) of size 7, so messages may have partial support.

Ansatz
------
Choose a line H=<h> in Z7^2 with generator h.  Let U = D_h (7x7 Weyl
operator, 7 distinct eigenvalues) and diagonalise U = V diag(lam) V^*.  Work
in the U eigenbasis; there U = diag(lam).  For each message i in 0..m-1 and
coset c in Z7 (choosing representatives r_c of Z7^2/H), let B_i^c >= 0 (7x7)
and define
    beta_i^{r_c + t h} = U^t B_i^c U^{-t},   t in Z7.
Then the sum rule and the zero-product conditions reduce to:
  sum rule: 7 sum_c diag(B_i^c) = rho for all i (diagonal in U eigenbasis),
  cross:    B_i^c U^tau B_j^d = 0 for i != j, all cosets c,d and all
            tau in T_{c,d} := {tau in Z7 : (r_d - r_c) + tau h in S},
            S = {-1,0,1}^2 the confusability shape.

We run an Adam projected-gradient search (PSD projection + per-message trace
normalisation) on the sum of squared Frobenius norms of the cross products
plus a penalty for the sum-rule residual, for each line direction, and
report/verify the best arrays with the shared c7sq.verify_ensemble.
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


def herm(x):
    return 0.5 * (x + x.conj().T)


def psd_project(x):
    x = herm(x)
    ev, V = np.linalg.eigh(x)
    ev = np.clip(ev, 0.0, None)
    return (V * ev) @ V.conj().T


class LineCovariant:
    def __init__(self, h, m=11):
        self.h = (int(h[0]) % d, int(h[1]) % d)
        self.m = m
        a, b = self.h
        # linear functional l with l(h)=0: l(x,y) = -b*x + a*y .
        # use normal vector n=(-b,a); coset label l(v)=n.v mod 7.
        n = ((-b) % d, a % d)
        self.n = n
        # pick reps r_c with n.r_c = c
        reps = {}
        if n[0] != 0:
            inv = pow(int(n[0]), -1, d)
            for c in range(d):
                reps[c] = ((inv * c) % d, 0)
        elif n[1] != 0:
            inv = pow(int(n[1]), -1, d)
            for c in range(d):
                reps[c] = (0, (inv * c) % d)
        else:
            raise ValueError("h cannot be zero")
        self.reps = [reps[c] for c in range(d)]
        # verify reps distinct cosets and l(h)=0
        assert len({(n[0] * r[0] + n[1] * r[1]) % d for r in self.reps}) == d
        # U = D_h, diagonalise (unitary)
        self.U_std = Dop(a, b)
        ev, V = np.linalg.eig(self.U_std)
        # enforce orthonormal columns (eig of unitary should already)
        # polar cleanup of V
        Q, Rr = np.linalg.qr(V)
        V = Q * (np.diag(Rr) / np.abs(np.diag(Rr)))[None, :]
        self.V = V
        # eigenvalues in this basis: V^* U V should be diagonal up to perm
        Mdiag = V.conj().T @ self.U_std @ V
        self.lam = np.diag(Mdiag)
        # verify diagonal
        off = Mdiag - np.diag(self.lam)
        assert np.max(np.abs(off)) < 1e-9
        self.Ueig_std = self.U_std
        # T_{c,d}
        self.T = [[[] for _ in range(d)] for _ in range(d)]
        box = [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)]
        for c in range(d):
            for dd in range(d):
                w = ((self.reps[dd][0] - self.reps[c][0]) % d,
                     (self.reps[dd][1] - self.reps[c][1]) % d)
                ts = []
                for tau in range(d):
                    vv = ((w[0] + tau * a) % d, (w[1] + tau * b) % d)
                    if (vv[0] if vv[0] <= 3 else vv[0] - d) in (-1, 0, 1) and \
                       (vv[1] if vv[1] <= 3 else vv[1] - d) in (-1, 0, 1):
                        ts.append(tau)
                self.T[c][dd] = ts
        # diagonal operators U^tau in eigenbasis
        self.Ueig_pow = [np.diag(self.lam ** tau) for tau in range(d)]
        self.total_T = sum(len(self.T[c][dd]) for c in range(d) for dd in range(d))

    def residuals(self, B, lam_sum=0.0):
        """B shape (m,7,7,7): B[i,c] in U eigenbasis."""
        m = self.m
        # sum rule: rho_i diag = 7 sum_c diag(B_i^c)
        diag_sum = np.array([[np.diag(B[i, c]).real for c in range(d)] for i in range(m)])  # m,7,7
        rho_i = 7.0 * diag_sum.sum(axis=1)  # m,7 diagonal entries
        r_common = rho_i.mean(axis=0)
        sum_res = float(np.max(np.abs(rho_i - r_common[None, :])))
        trace_ok = float(np.max(np.abs(rho_i.sum(axis=1) - 1.0)))
        # cross
        cross_max = 0.0
        F = 0.0
        for i in range(m):
            for j in range(i + 1, m):
                for c in range(d):
                    for dd in range(d):
                        for tau in self.T[c][dd]:
                            U = self.Ueig_pow[tau]
                            nrm = float(np.linalg.norm(B[i, c] @ U @ B[j, dd]))
                            if nrm > cross_max:
                                cross_max = nrm
                            F += nrm * nrm
        return {
            "sum_residual": sum_res,
            "trace1_err": trace_ok,
            "cross_product_fro_max_reduced": cross_max,
            "F_cross_reduced": float(F),
            "rho_diag": [float(x) for x in r_common],
            "residual_metric_reduced": max(sum_res, cross_max),
        }

    def grad(self, B, lam_pen=10.0):
        m = self.m
        G = np.zeros_like(B)
        # cross gradient: 2 * sum over j != i, d, tau in T[c][d] of (M B + B M),
        # M = U^tau B_j^d^2 U^{-tau}
        # cache B_j^d^2
        Bsq = np.einsum("icab,icbc->icac", B, B) if False else None
        B2 = np.array([[B[j, dd] @ B[j, dd] for dd in range(d)] for j in range(m)])
        for i in range(m):
            for c in range(d):
                Bi = B[i, c]
                acc = np.zeros((d, d), dtype=np.complex128)
                for j in range(m):
                    if j == i:
                        continue
                    for dd in range(d):
                        ts = self.T[c][dd]
                        if not ts:
                            continue
                        Bj2 = B2[j, dd]
                        for tau in ts:
                            U = self.Ueig_pow[tau]
                            M = U @ Bj2 @ U.conj().T
                            acc += M @ Bi + Bi @ M
                G[i, c] = acc
        # sum-rule penalty gradient: F_sum = sum_{i,a} (7 sum_c B_i^c_aa - r_a)^2
        diag_sum = np.array([[np.diag(B[i, c]).real for c in range(d)] for i in range(m)])
        rho_i = 7.0 * diag_sum.sum(axis=1)
        r_common = rho_i.mean(axis=0)
        F_ia = rho_i - r_common[None, :]
        Gsum_diag = 14.0 * F_ia  # derivative wrt each B[i,c]_aa is same 14 F_i,a
        for i in range(m):
            for c in range(d):
                G[i, c] += lam_pen * np.diag(Gsum_diag[i])
        return G, float(np.sum(F_ia ** 2))

    def project(self, B, trace_per_msg=1.0 / 7.0):
        for i in range(self.m):
            for c in range(d):
                B[i, c] = psd_project(B[i, c])
            tot = sum(float(np.trace(B[i, c]).real) for c in range(d))
            if tot <= 0:
                B[i, 0] = np.eye(d, dtype=np.complex128) / d
                tot = 1.0
            scale = trace_per_msg / tot
            for c in range(d):
                B[i, c] *= scale
        return B

    def project_psd(self, B):
        for i in range(self.m):
            for c in range(d):
                B[i, c] = psd_project(B[i, c])
        return B

    def retract_sum(self, B):
        """PSD-preserving exact retraction onto the sum-rule constraint.

        s[i,a] = 7 sum_c diag(B_i^c)_a must be independent of i.  Raise every
        message's diagonal to target_a = max_i s[i,a] by adding a nonnegative
        diagonal matrix to coset 0 (PSD is preserved), then scale all matrices
        globally so that trace(rho)=sum_a target_a becomes 1.  Equality across
        messages is preserved by global scaling.
        """
        m = self.m
        s = np.array([[7.0 * sum(float(np.real(B[i, c, a, a])) for c in range(d))
                       for a in range(d)] for i in range(m)])
        target = s.max(axis=0)
        for i in range(m):
            delta = (target - s[i]) / d
            if np.any(delta != 0):
                B[i, 0] = B[i, 0] + np.diag(delta.astype(np.complex128))
        tot = float(target.sum())
        B *= (1.0 / tot)
        return B

    def assemble(self, B):
        """Map B (U eigenbasis) to rho, beta arrays of c7sq shape."""
        m = self.m
        # rho diagonal in U eigenbasis from message 0: rho_i = 7 sum_c diag(B_i^c)
        diag_sum = np.array([[np.diag(B[i, c]).real for c in range(d)] for i in range(m)])
        rho_i = 7.0 * diag_sum.sum(axis=1)
        rho_diag = rho_i.mean(axis=0)
        rho_eig = np.diag(rho_diag.astype(np.complex128))
        rho = self.V @ rho_eig @ self.V.conj().T
        # beta: for each site u=(x,y), find coset c and t such that u=r_c+t h
        betas = np.zeros((m, c7sq.NV, d, d), dtype=np.complex128)
        a, b = self.h
        n = self.n
        for u, (x, y) in enumerate(c7sq.VERT):
            c = (n[0] * x + n[1] * y) % d
            rx, ry = self.reps[c]
            # solve t*h = (x-rx, y-ry) mod 7
            dx, dy = (x - rx) % d, (y - ry) % d
            if a != 0:
                t = (dx * pow(a, -1, d)) % d
            else:
                t = (dy * pow(b, -1, d)) % d
            # verify
            assert (t * a) % d == dx and (t * b) % d == dy
            Ut_std = np.linalg.matrix_power(self.U_std, t) if t else np.eye(d, dtype=np.complex128)
            for i in range(m):
                B_std = self.V @ B[i, c] @ self.V.conj().T
                betas[i, u] = Ut_std @ B_std @ Ut_std.conj().T
        return rho, betas


def init_B(rng, m=11, kind="random", rank=2):
    B = np.zeros((m, d, d, d), dtype=np.complex128)
    if kind == "random":
        for i in range(m):
            for c in range(d):
                Y = (rng.standard_normal((d, rank)) + 1j * rng.standard_normal((d, rank))) / np.sqrt(2)
                B[i, c] = Y @ Y.conj().T
    elif kind == "localized":
        # each message seeded on a random single coset (helps partial support)
        for i in range(m):
            c0 = int(rng.integers(0, d))
            for c in range(d):
                if c == c0:
                    Y = (rng.standard_normal((d, 1)) + 1j * rng.standard_normal((d, 1))) / np.sqrt(2)
                    B[i, c] = Y @ Y.conj().T
                else:
                    B[i, c] = 1e-6 * np.eye(d)
    elif kind == "basis":
        for i in range(m):
            ic = i % d
            cc = (i // d) % d
            v = np.zeros(d, complex); v[ic] = 1.0
            B[i, cc] = np.outer(v, v.conj()) + 1e-6 * np.eye(d)
            for c in range(d):
                if c != cc:
                    B[i, c] = 1e-6 * np.eye(d)
    return B


def gradient_check():
    rng = np.random.default_rng(12345)
    lc = LineCovariant((0, 1), m=3)
    B = init_B(rng, m=3, kind="random", rank=2)
    B = lc.project(B)
    G, _ = lc.grad(B, lam_pen=10.0)
    # random Hermitian perturbation
    D = rng.standard_normal(B.shape) + 1j * rng.standard_normal(B.shape)
    D = 0.5 * (D + np.conj(np.transpose(D, (0, 1, 3, 2))))
    D = D - np.mean(D, axis=1, keepdims=True)
    eps = 1e-6

    def obj(Bx):
        rr = lc.residuals(Bx)
        # cross F + lam * sum F^2 computed via grad helper
        _, Fsum = lc.grad(Bx, lam_pen=10.0)
        return rr["F_cross_reduced"] + 10.0 * Fsum

    fd = (obj(B + eps * D) - obj(B - eps * D)) / (2 * eps)
    an = float(np.real(np.sum(G.conj() * D)))
    return {"fd": float(fd), "analytic": float(an), "abs_err": float(abs(fd - an)),
            "rel_err": float(abs(fd - an) / max(abs(an), 1e-30))}


def optimize_direction(h, seeds=(20261221,), iters=400, lr=0.02, lam_pen=0.0, kind="random",
                       rank=2, verbose=True, use_retract=True):
    lc = LineCovariant(h, m=11)
    out_runs = []
    best = None
    for seed in seeds:
        rng = np.random.default_rng(seed)
        B = init_B(rng, m=11, kind=kind, rank=rank)
        B = lc.project(B)
        if use_retract:
            B = lc.retract_sum(lc.project_psd(B))
        m1 = np.zeros_like(B); m2 = np.zeros_like(B)
        b1, b2, eps = 0.9, 0.999, 1e-12
        t0 = time.time()
        best_seed = None
        for it in range(1, iters + 1):
            G, Fsum = lc.grad(B, lam_pen=lam_pen)
            m1 = b1 * m1 + (1 - b1) * G
            m2 = b2 * m2 + (1 - b2) * (np.abs(G) ** 2)
            mhat = m1 / (1 - b1 ** it)
            vhat = m2 / (1 - b2 ** it)
            B = B - lr * mhat / (np.sqrt(vhat) + eps)
            if use_retract:
                B = lc.project_psd(B)
                B = lc.retract_sum(B)
            else:
                B = lc.project(B)
            if it % 25 == 0 or it == 1:
                rr = lc.residuals(B)
                metric = rr["residual_metric_reduced"]
                if best_seed is None or metric < best_seed[0]:
                    best_seed = (metric, it, dict(rr), B.copy())
                if verbose and (it % 25 == 0 or it == 1):
                    print(f"  h={lc.h} seed={seed} kind={kind} lr={lr} it={it} cross={rr['cross_product_fro_max_reduced']:.6e} sum={rr['sum_residual']:.3e} F={rr['F_cross_reduced']:.5e}", flush=True)
        metric, it, rr, Bbest = best_seed
        # verify with shared c7sq
        rho, betas = lc.assemble(Bbest)
        ver = c7sq.verify_ensemble(rho, betas)
        rec = {
            "h": list(lc.h), "seed": seed, "kind": kind, "rank": rank, "iters": iters, "lr": lr,
            "lam_pen": lam_pen, "best_iter": it, "reduced": rr, "verify_ensemble": ver,
            "elapsed_s": time.time() - t0, "total_T": lc.total_T,
        }
        out_runs.append({k: v for k, v in rec.items() if k not in ("B",)})
        if best is None or rr["residual_metric_reduced"] < best["reduced"]["residual_metric_reduced"]:
            best = {"record": rec, "B": Bbest, "lc": lc}
        if verbose:
            print(f"  -> h={lc.h} seed={seed} best_metric_reduced={metric:.6e} verify_residual_metric={ver['residual_metric']:.6e} cross={ver['cross_product_fro_max']:.6e} sum={ver['sum_residual']:.3e}", flush=True)
    return best, out_runs, lc


def optimize_direction_steepest(h, seed=20261221, iters=18, kind="random", rank=2,
                                verbose=True):
    """Steepest descent with exact PSD sum-rule retraction + backtracking."""
    lc = LineCovariant(h, m=11)
    rng = np.random.default_rng(seed)
    B = init_B(rng, m=11, kind=kind, rank=rank)
    B = lc.project(B)
    B = lc.retract_sum(lc.project_psd(B))
    t0 = time.time()
    rr = lc.residuals(B)
    F = rr["F_cross_reduced"]
    best = (rr["residual_metric_reduced"], 0, dict(rr), B.copy())
    traj = [{"iter": 0, "F_cross": F, "cross_max": rr["cross_product_fro_max_reduced"],
             "sum_res": rr["sum_residual"], "metric": rr["residual_metric_reduced"]}]
    if verbose:
        print(f"  h={lc.h} seed={seed} it=0 cross={rr['cross_product_fro_max_reduced']:.6e} sum={rr['sum_residual']:.2e} F={F:.5e}", flush=True)
    alpha = None
    for it in range(1, iters + 1):
        G, _ = lc.grad(B, lam_pen=0.0)
        ng2 = float(np.real(np.sum(G.conj() * G)))
        if ng2 <= 0:
            break
        if alpha is None:
            a = 0.2 * F / ng2
        else:
            a = alpha * 1.5
        accepted = False
        Ft = F
        for bt in range(8):
            Bt = B - a * G
            Bt = lc.retract_sum(lc.project_psd(Bt))
            rt = lc.residuals(Bt)
            Ft_try = rt["F_cross_reduced"]
            if Ft_try < F * (1.0 - 1e-7):
                accepted = True
                Bt_best = Bt
                rt_best = rt
                Ft = Ft_try
                break
            a *= 0.25
        if not accepted:
            if verbose:
                print(f"  h={lc.h} seed={seed} line-search stop at it={it} (no decrease)", flush=True)
            break
        B = Bt_best
        F = Ft
        alpha = a
        if rt_best["residual_metric_reduced"] < best[0]:
            best = (rt_best["residual_metric_reduced"], it, dict(rt_best), B.copy())
        traj.append({"iter": it, "F_cross": F, "cross_max": rt_best["cross_product_fro_max_reduced"],
                     "sum_res": rt_best["sum_residual"], "metric": rt_best["residual_metric_reduced"],
                     "alpha": a})
        if verbose:
            print(f"  h={lc.h} seed={seed} it={it} cross={rt_best['cross_product_fro_max_reduced']:.6e} sum={rt_best['sum_residual']:.2e} F={F:.5e} alpha={a:.2e}", flush=True)
    metric, itbest, rrbest, Bbest = best
    rho, betas = lc.assemble(Bbest)
    ver = c7sq.verify_ensemble(rho, betas)
    rec = {
        "h": list(lc.h), "seed": seed, "kind": kind, "rank": rank, "iters_run": len(traj) - 1,
        "best_iter": itbest, "reduced": rrbest, "verify_ensemble": ver,
        "elapsed_s": time.time() - t0, "total_T": lc.total_T, "trajectory": traj,
        "method": "steepest descent with PSD projection + exact sum-rule retraction (backtracking)",
    }
    if verbose:
        print(f"  -> h={lc.h} best_iter={itbest} metric_reduced={metric:.6e} verify_metric={ver['residual_metric']:.6e} cross={ver['cross_product_fro_max']:.6e} sum={ver['sum_residual']:.3e}", flush=True)
    return {"record": rec, "B": Bbest, "lc": lc}, [rec], lc


def main():
    import sys as _sys
    mode = _sys.argv[1] if len(_sys.argv) > 1 else "all"
    results = {"agent": "qd-p2-w07", "module": "03_subgroup_z7_covariant", "d": d}
    gc = gradient_check()
    print("gradient check:", json.dumps(gc), flush=True)
    results["gradient_check"] = gc
    # direction classes under D4 symmetry:
    #   axis (1,0), diagonal (1,1), generic (1,2), generic' (1,3), plus (0,1)
    dirs = [(0, 1), (1, 0), (1, 1), (1, 2), (1, 3)]
    if mode == "quick":
        dirs = [(0, 1), (1, 2)]
    all_runs = []
    best_overall = None
    for h in dirs:
        print(f"== H-covariant steepest-descent search with exact sum retraction, h={h} ==", flush=True)
        best, runs, lc = optimize_direction_steepest(h, seed=20261221, iters=20,
                                                     kind="random", rank=2, verbose=True)
        all_runs.extend(runs)
        if best_overall is None or best["record"]["reduced"]["residual_metric_reduced"] < best_overall["record"]["reduced"]["residual_metric_reduced"]:
            best_overall = best
    results["direction_runs"] = all_runs
    rec = best_overall["record"]
    rho, betas = best_overall["lc"].assemble(best_overall["B"])
    ver = c7sq.verify_ensemble(rho, betas)
    results["best_subgroup_covariant_near_candidate"] = {
        "record": {k: v for k, v in rec.items()},
        "verify_ensemble": ver,
        "note": "numerical near-candidate only; not a code unless all residuals <1e-12 and exact lift provided",
    }
    man = c7sq.save_candidate(
        ARR, rho, betas,
        meta={
            "agent": "qd-p2-w07",
            "ansatz": "line-subgroup Z7 covariant, U=D_h at r=7, m=11",
            "direction_h": rec["h"],
            "reduced": rec["reduced"],
        },
        prefix="subgroup_cov_best_r7_m11",
    )
    with open(os.path.join(OUT, "03_subgroup_cov_best_arrays_manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    results["best_arrays_manifest"] = man
    with open(os.path.join(OUT, "03_subgroup_z7_covariant.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("== summary ==")
    print(json.dumps({
        "best_h": rec["h"],
        "best_metric_reduced": rec["reduced"]["residual_metric_reduced"],
        "best_cross_reduced": rec["reduced"]["cross_product_fro_max_reduced"],
        "best_sum_reduced": rec["reduced"]["sum_residual"],
        "verify_residual_metric": ver["residual_metric"],
        "verify_cross_product_fro_max": ver["cross_product_fro_max"],
        "verify_sum_residual": ver["sum_residual"],
    }, indent=2))


if __name__ == "__main__":
    main()
