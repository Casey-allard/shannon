#!/usr/bin/env python3
"""Twisted-phase (momentum k0) global Bethe/BP on C7^{boxtimes d} -- 49-state reduction.

Exact CSP: x in {0,1}^{Z7^d}; every maximal clique c+{0,1}^d (|clique|=Q=2^d)
carries an at-most-one factor.  Independent sets in C7^{boxtimes d} <-> all
clique constraints satisfied.

Message family closed under BP (phase-class reduction of the twisted-covariant
family r_{x->c} = f[k0.x mod 7, k0.(x-c) mod 7]):
    s = k0.x mod 7,   a = k0.delta mod 7,  delta = x-c in {0,1}^d
    n[a] = #{delta in {0,1}^d : k0.delta = a mod 7}
    D[s,a] = 1 + sum_{a''} n[a''] f[s+a''-a, a''] - f[s,a]
    f_new[s,a] = lambda * D[s,a] / prod_{a'} D[s,a']^{n[a']}
k0=0 is the Bragg / translation-covariant fixed point (one real scalar).
k0!=0 uses complex character phases omega^{k0.x}; directional phases are
Im(log f).  Fixed points are solved with scipy.optimize.root (Newton/powell)
in log variables; the linearisation spectrum is computed from the 49x49
Jacobian.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import core  # noqa: E402


def counts_a(k0, d: int):
    k0 = np.asarray(k0, dtype=np.int64) % 7
    idx = np.arange(1 << d, dtype=np.int64)
    a = np.zeros(1 << d, dtype=np.int64)
    for j in range(d):
        a = (a + k0[j] * ((idx >> j) & 1)) % 7
    return np.bincount(a, minlength=7).astype(np.float64)


def scalar_bragg(d: int, lam: float):
    """Solve u = log lam - (Q-1) log(1 + (Q-1) e^u)."""
    Q = 1 << d
    logQm1 = np.log(Q - 1)
    from scipy.optimize import brentq
    f = lambda u: u - (np.log(lam) - (Q - 1) * np.logaddexp(0.0, u + logQm1))
    lo, hi = -60.0, 20.0
    u = brentq(f, lo, hi, xtol=1e-15, rtol=1e-15, maxiter=500)
    r = float(np.exp(u))
    D = 1.0 + (Q - 1) * r
    logR = np.log(lam) - Q * np.log(D)
    p = float(1.0 / (1.0 + np.exp(-logR)))
    return {"u": u, "r": r, "p": p, "logR": float(logR)}


def twisted_equations(U, n, lam):
    """U shape (49,) = log f[s,a] (complex). Returns residual U - U_new."""
    f = np.exp(U.reshape(7, 7))
    # D[s,a] = 1 + sum_{a''} n[a''] f[s+a''-a, a''] - f[s,a]
    # G[s,a''] = n[a''] * f[s,a'']
    G = n[None, :] * f  # (7,7)
    T = np.zeros((7, 7), dtype=np.complex128)
    for a in range(7):
        for ap in range(7):
            T[:, a] += G[(np.arange(7) + ap - a) % 7, ap]
    D = 1.0 + T - f
    logD = np.log(D)
    # U_new[s,a] = log lam + logD[s,a] - sum_{a'} n[a'] logD[s,a']
    tot = (logD * n[None, :]).sum(axis=1, keepdims=True)
    Unew = np.log(lam) + logD - tot
    return (U - Unew.reshape(-1))


def solve_twisted(d: int, k0, lam: float, seed: int = 0):
    from scipy.optimize import root
    k0 = np.asarray(k0, dtype=np.int64) % 7
    n = counts_a(k0, d)
    zero = bool((k0 == 0).all())
    if zero:
        sb = scalar_bragg(d, lam)
        # check stability of scalar map in the full 49-state space
        U = np.full(49, sb["u"], dtype=np.complex128)
        # Jacobian of full map at constant point (numerical)
        J = jacobian_fd(U, n, lam)
        eig = np.linalg.eigvals(J)
        rho = float(np.max(np.abs(eig)))
        return {
            "d": d, "k0": [int(x) for x in k0], "lambda": lam, "k0_zero": True,
            "converged": True, "residual": 0.0, "mean_density": sb["p"],
            "mean_abs_density": sb["p"], "p_s": [sb["p"]] * 7,
            "phase_imag_U": 0.0, "stability_radius": rho,
            "unstable": bool(rho > 1 + 1e-8),
            "U55": [[float(np.real(U[7 * s + a])), float(np.imag(U[7 * s + a]))] for s in range(7) for a in range(7)],
        }
    # symmetric constant candidate r solves the scalar equation with Q=2^d
    sb = scalar_bragg(d, lam)
    r = sb["r"]
    # nontrivial seeds: perturbation at the twisted momentum
    best = None
    rng = np.random.default_rng(seed)
    seeds = []
    Uc = np.full(49, np.log(r), dtype=np.complex128)
    seeds.append(Uc.copy())
    for amp in (0.05, 0.3, 1.0):
        for trial in range(3):
            pert = amp * (rng.standard_normal(49) + 1j * rng.standard_normal(49))
            # smooth in s, small in a
            pert = pert.reshape(7, 7)
            pert = 0.3 * pert + 0.7 * pert[:, :1]
            seeds.append(Uc + pert.reshape(-1))
    def resid_real(x):
        U = x[:49] + 1j * x[49:]
        F = twisted_equations(U, n, lam)
        return np.concatenate([np.real(F), np.imag(F)])

    for U0 in seeds:
        try:
            x0 = np.concatenate([np.real(U0), np.imag(U0)])
            sol = root(resid_real, x0, method="hybr",
                       options={"xtol": 1e-13, "maxfev": 5000})
        except Exception:
            continue
        U = sol.x[:49] + 1j * sol.x[49:]
        res = float(np.max(np.abs(twisted_equations(U, n, lam))))
        if not np.isfinite(res) or res > 1e-7:
            continue
        f = np.exp(U.reshape(7, 7))
        G = n[None, :] * f
        T = np.zeros((7, 7), dtype=np.complex128)
        for a in range(7):
            for ap in range(7):
                T[:, a] += G[(np.arange(7) + ap - a) % 7, ap]
        D = 1.0 + T - f
        logD = np.log(D)
        logR = np.log(lam) - (logD * n[None, :]).sum(axis=1)
        R = np.exp(logR)
        ps = R / (1 + R)
        cand = {
            "d": d, "k0": [int(x) for x in k0], "lambda": lam, "k0_zero": False,
            "converged": True, "residual": res,
            "mean_density": float(np.mean(np.real(ps))),
            "mean_abs_density": float(np.mean(np.abs(ps))),
            "p_s": [[float(np.real(z)), float(np.imag(z))] for z in ps],
            "phase_imag_U": float(np.mean(np.abs(np.imag(U)))),
            "U_imag_norm": float(np.linalg.norm(np.imag(U))),
            "U_real_range": [float(np.min(np.real(U))), float(np.max(np.real(U)))],
            "symmetric_density": sb["p"],
            "symmetry_broken": bool(np.linalg.norm(U - np.log(r)) > 1e-4),
        }
        J = jacobian_fd(U, n, lam)
        eig = np.linalg.eigvals(J)
        cand["stability_radius"] = float(np.max(np.abs(eig)))
        cand["unstable"] = bool(cand["stability_radius"] > 1 + 1e-8)
        cand["p_at_a_star"] = None
        if best is None or (cand["symmetry_broken"] and not best.get("symmetry_broken", False)):
            best = cand
        # prefer broken symmetric solutions with largest symbolic variation
        if cand["symmetry_broken"] and best is not None and not best.get("symmetry_broken", False):
            best = cand
    if best is None:
        return {"d": d, "k0": [int(x) for x in k0], "lambda": lam, "converged": False,
                "k0_zero": False}
    return best


def jacobian_fd(U, n, lam, eps=1e-6):
    """Complex Jacobian d(U_new)/dU via central differences (analytic map)."""
    U = np.asarray(U, dtype=np.complex128)
    # residual F(U)=U-Unew ; Jacobian of map J = I - dF/dU
    F0 = twisted_equations(U, n, lam)
    J = np.zeros((49, 49), dtype=np.complex128)
    for j in range(49):
        Up = U.copy(); Up[j] += eps
        Um = U.copy(); Um[j] -= eps
        dF = (twisted_equations(Up, n, lam) - twisted_equations(Um, n, lam)) / (2 * eps)
        J[:, j] = -dF
    J = J + np.eye(49)
    return J


def main():
    t0 = time.time()
    out = {"records": []}
    # 1) scalar Bragg (k0=0) densities and full-space stability for d=5,6,10,11
    for d in (5, 6, 10, 11):
        for lam in (1.0, 10.0, 1e2, 1e4):
            rec = solve_twisted(d, [0] * d, lam)
            out["records"].append(rec)
            print(f"d={d} k0=0 lam={lam:g}: p={rec['mean_density']:.6e} "
                  f"spec={rec['stability_radius']:.4g} unstable={rec['unstable']}", flush=True)
    # 2) twisted momentum sectors for d=11
    d = 11
    families = {
        "e1": [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        "all1": [1] * 11,
        "e1_2": [1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        "geom": [1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5],
        "e1_to_6": [1, 2, 3, 4, 5, 6, 0, 0, 0, 0, 0],
    }
    for name, k0 in families.items():
        for lam in (1.0, 10.0, 1e2, 1e4, 1e6):
            rec = solve_twisted(d, k0, lam, seed=1)
            rec["tag"] = name
            out["records"].append(rec)
            if rec.get("converged") and "mean_density" in rec:
                print(f"d=11 {name} lam={lam:g}: p={rec['mean_density']:.4e} |p|={rec['mean_abs_density']:.4e} "
                      f"broken={rec['symmetry_broken']} |ImU|={rec['U_imag_norm']:.3g} spec={rec['stability_radius']:.3g}")
            else:
                print(f"d=11 {name} lam={lam:g}: NOT CONVERGED")
    out["elapsed_s"] = time.time() - t0
    outp = HERE.parent / "outputs" / "twisted_phase_bp_results.json"
    outp.parent.mkdir(parents=True, exist_ok=True)
    with open(outp, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote", outp, "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
