#!/usr/bin/env python3
"""Twisted-phase (momentum k0) translation-covariant Bethe/BP on C7^{boxtimes d}.

Exact CSP: x in {0,1}^{Z7^d}, every maximal clique (translate of {0,1}^d, size
Q=2^d) carries an at-most-one factor.  This is equivalent to independence in
C7^{boxtimes d}.

Message family (closed under the BP operator):
    r_{x -> c} = rho[s, delta],   s = k0 . x mod 7,  delta = x - c in {0,1}^d,
with rho[s,delta] complex for k0 != 0 (character phases omega^{k0.x}) and real
for k0 = 0 (the Bragg / translation-covariant fixed point).  Here
omega = exp(2*pi*i/7).  The BP equations are

    D(s,delta') = 1 + sum_{delta'' != delta'} rho[s + a(delta'') - a(delta'), delta'']
    rho_new(s,delta) = lambda * prod_{delta' != delta} 1/D(s,delta')

with a(delta) = k0.delta mod 7.  Grouping by a(delta'') makes each iteration
O(7*2^d).  Occupation density is p(s) = R(s)/(1+R(s)),
R(s) = lambda * prod_delta 1/D(s,delta).  The k0=0 fixed point is the
"Bragg lock-in" reference; k0 != 0 are the phase-twisted directional sectors.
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


def delta_labels(d: int):
    """All delta in {0,1}^d as bits; index i has bit j = (i>>j)&1."""
    idx = np.arange(1 << d, dtype=np.int64)
    delta = np.stack([(idx >> j) & 1 for j in range(d)], axis=1)
    return idx, delta


def a_labels(k0, d: int):
    idx, delta = delta_labels(d)
    k0 = np.asarray(k0, dtype=np.int64)
    a = np.zeros(1 << d, dtype=np.int64)
    for j in range(d):
        a = (a + k0[j] * delta[:, j]) % 7
    return a


def iterate_twisted(d: int, k0, lam: float, u0=None, iters: int = 2000,
                    alpha: float = 0.5, tol: float = 1e-12, seed: int = 0):
    """Damped fixed-point iteration of twisted-covariant BP.

    k0 is a length-d integer vector mod 7; all-zero is k0=0 (Bragg).
    Returns dict with log-messages u, residual, p(s), mean density.
    """
    k0 = np.asarray(k0, dtype=np.int64) % 7
    Q = 1 << d
    a = a_labels(k0, d)
    zero_k0 = bool((k0 == 0).all())
    Sdim = 1 if zero_k0 else 7
    rng = np.random.default_rng(seed)
    loglam = np.log(lam)
    # symmetric (constant) reference r solves r = lam/(1+(Q-1)r)^(Q-1)
    logQm1 = np.log(Q - 1)
    u_const = 0.0
    for _ in range(500):
        un = loglam - (Q - 1) * np.logaddexp(0.0, u_const + logQm1)
        if abs(un - u_const) < 1e-15:
            u_const = un
            break
        u_const = un
    if u0 is None:
        if zero_k0:
            u = np.full((1, Q), u_const, dtype=np.float64)
        else:
            # small seed modulation at the twisted momentum
            u = np.full((7, Q), u_const, dtype=np.complex128)
            sc = np.exp(2j * np.pi * np.arange(7) / 7)
            u = u + 0.05 * rng.standard_normal((7, 1)) * sc[:, None]
    else:
        u = np.asarray(u0, dtype=np.complex128 if not zero_k0 else np.float64).copy()

    # one-hot grouping matrix M[a'']  shape (7,Q)
    onehot = np.zeros((7, Q))
    onehot[a, np.arange(Q)] = 1.0
    # index helper: S[s,a'] = sum_{a''} G[(s+a''-a')%7, a'']
    # precompute for each a' the 7 source rows r=(s+a''-a')%7 as we loop a''
    res = np.inf
    for it in range(iters):
        rho = np.exp(u)  # (Sdim, Q)
        if zero_k0:
            rho2 = rho[0]
            G = [(rho2 * onehot[0]).sum()]  # a''=0 only
            Ssum = G[0]  # scalar
            D = 1.0 + Ssum - rho2  # (Q,)
            logD = np.log(D)
            tot = logD.sum()
            u_new = (loglam - (tot - logD))[None, :]
        else:
            # G[r, a''] = sum_delta'' rho[r,delta''] [a[delta'']==a'']
            G = np.zeros((7, 7), dtype=np.complex128)
            for ap in range(7):
                G[:, ap] = (rho * onehot[ap][None, :]).sum(axis=1)
            # T[s, a'] = sum_{a''} G[(s+a''-a')%7, a'']
            T = np.zeros((7, 7), dtype=np.complex128)
            for ap in range(7):
                for app in range(7):
                    # contributes to a'=ap from a''=app
                    T[:, ap] += G[(np.arange(7) + app - ap) % 7, app]
            D = 1.0 + T[:, a] - rho  # (7,Q)
            logD = np.log(D)
            tot = logD.sum(axis=1, keepdims=True)
            u_new = loglam - (tot - logD)
        diff = np.max(np.abs(u_new - u))
        res = float(diff)
        u = (1 - alpha) * u + alpha * u_new
        if not np.isfinite(res) or res > 1e6:
            break
        if res < tol:
            break
    # final beliefs / densities
    rho = np.exp(u)
    if zero_k0:
        D = 1.0 + rho[0].sum() - rho[0]
        logD = np.log(D)
        logR = loglam - logD.sum()
        R = np.exp(logR)
        p = float((R / (1 + R)).real)
        ps = [p]
    else:
        G = np.zeros((7, 7), dtype=np.complex128)
        for ap in range(7):
            G[:, ap] = (rho * onehot[ap][None, :]).sum(axis=1)
        T = np.zeros((7, 7), dtype=np.complex128)
        for ap in range(7):
            for app in range(7):
                T[:, ap] += G[(np.arange(7) + app - ap) % 7, app]
        D = 1.0 + T[:, a] - rho
        logD = np.log(D)
        logR = loglam - logD.sum(axis=1)
        R = np.exp(logR)
        ps = (R / (1 + R)).tolist()
        p = float(np.mean(np.abs(np.asarray(ps))))
    return {
        "d": d, "k0": [int(x) for x in k0], "lambda": lam, "iters_run": it + 1,
        "residual": res, "symmetric_log_r": float(u_const), "p_s": [complex(z).real if abs(complex(z).imag)<1e-12 else [complex(z).real, complex(z).imag] for z in ps],
        "mean_density": p if zero_k0 else float(np.mean(np.real(np.asarray(ps)))),
        "mean_abs_density": float(np.mean(np.abs(np.asarray(ps)))),
    }


def stability_radius(d: int, k0, lam: float, steps: int = 80, seed: int = 0):
    """Spectral radius of the linearised twisted BP operator around the constant
    message r (r = lam/(1+(Q-1)r)^(Q-1)); matrix-free power iteration."""
    k0 = np.asarray(k0, dtype=np.int64) % 7
    Q = 1 << d
    a = a_labels(k0, d)
    zero_k0 = bool((k0 == 0).all())
    Sdim = 1 if zero_k0 else 7
    logQm1 = np.log(Q - 1)
    u = 0.0
    for _ in range(2000):
        un = np.log(lam) - (Q - 1) * np.logaddexp(0.0, u + logQm1)
        if abs(un - u) < 1e-15:
            u = un
            break
        u = un
    r = float(np.exp(u))
    d0 = 1.0 + (Q - 1) * r
    counts = np.bincount(a, minlength=7).astype(float)  # n_a
    rng = np.random.default_rng(seed)
    if zero_k0:
        h = rng.standard_normal(Q)
    else:
        h = rng.standard_normal((7, Q)) + 1j * rng.standard_normal((7, Q))
    nrm0 = np.linalg.norm(h)
    h = h / nrm0
    eig = 0.0
    for _ in range(steps):
        if zero_k0:
            h2 = h[None, :]
            H = h2.sum()
            # deltaD(delta') = r*(H - h(delta')) ; u_new = -(r/d0)*sum_{delta'!=delta} deltaD
            # = -(r/d0)*( (Q-1)H - (H - h(delta)) ) ... careful:
            # sum_{d'!=d} (H - h(d')) = (Q-1)H - (H - h(d)) = (Q-2)H + h(d)
            out = -(r / d0) * ((Q - 2) * H + h2[0])
            out = out[None, :]
        else:
            # hbar[s,a''] = sum_{delta'': a''} h[s,delta'']
            hbar = np.zeros((7, 7), dtype=np.complex128)
            for ap in range(7):
                hbar[:, ap] = h[:, a == ap].sum(axis=1)
            # T[s,a'] = sum_{a''} hbar[(s+a''-a')%7, a'']
            T = np.zeros((7, 7), dtype=np.complex128)
            for ap in range(7):
                for app in range(7):
                    T[:, ap] += hbar[(np.arange(7) + app - ap) % 7, app]
            Htot = h.sum(axis=1)  # H[s]
            # W[s] = sum_{delta'} T[s,a(delta')] = sum_{a'} n_{a'} T[s,a']
            W = T @ counts
            # sum_{d'!=d} deltaD(s,d') = r*( W[s] - T[s,a(d)] - H[s] + h[s,d] )
            out = -(r / d0) * (W[:, None] - T[:, a] - Htot[:, None] + h)
        nrm = np.linalg.norm(out)
        if nrm == 0:
            eig = 0.0
            break
        h = out / nrm
        eig = float(nrm)
    return {"d": d, "k0": [int(x) for x in k0], "lambda": lam,
            "rho_const": r, "spectral_radius": eig,
            "unstable": bool(eig > 1.0 + 1e-9)}


def main():
    out = {}
    t0 = time.time()
    ks = {
        "k0_0": None,
        "k0_e1": [1] + [0] * 10,
        "k0_all1": [1] * 11,
        "k0_alt": [1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5],
    }
    records = []
    for d in (5, 6, 10, 11):
        for lam in (1.0, 4.0, 16.0, 64.0):
            for name, base in ks.items():
                if d != 11 and name not in ("k0_0", "k0_e1", "k0_all1"):
                    continue
                if base is None:
                    k0 = [0] * d
                else:
                    k0 = base[:d]
                rec = iterate_twisted(d, k0, lam, iters=600, alpha=0.4, tol=1e-10)
                st = stability_radius(d, k0, lam, steps=40)
                rec["stability"] = st
                rec["tag"] = name
                records.append(rec)
                print(f"d={d} lam={lam} {name}: conv={rec['iters_run']} res={rec['residual']:.3e} "
                      f"rho_mean={rec['mean_density']:.6e} rho_abs={rec['mean_abs_density']:.6e} "
                      f"spec={st['spectral_radius']:.4f} unstable={st['unstable']}", flush=True)
    out["records"] = records
    out["elapsed_s"] = time.time() - t0
    outp = HERE.parent / "outputs" / "twisted_cavity_results.json"
    outp.parent.mkdir(parents=True, exist_ok=True)
    with open(outp, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote", outp)


if __name__ == "__main__":
    main()
