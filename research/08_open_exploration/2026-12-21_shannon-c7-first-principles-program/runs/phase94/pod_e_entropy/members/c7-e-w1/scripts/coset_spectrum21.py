#!/usr/bin/env python3
"""Exact full n21 coset R_phi spectrum via FFT convolutions over F7^7.

For K21 (7 x 21, rank 7, hitting) and t in F7^7 let
  A(t) = {d in {-1,0,1}^21 : K21 d = t},  weights w_d = u^{wt(d)}.
Hitting => Z(t) = sum_{d in A(t)} w_d = B21 / 7^7 is constant.
The trie functional R_phi(A(t)) decomposes by levels:
  EP[lev](t) = sum_{v in F7^7} Pre[lev](v) * f_lev(t - v) / Z
where Pre[lev] is the syndrome mass of the first lev columns and
  f_lev(q) = Suf[lev](q) * phi(C_lev(q)),
  C_lev(q) = [Suf[lev+1](q) + u^2 (Suf[lev+1](q-k) + Suf[lev+1](q+k))^2-ish] / D^2.
All EP/EL/EC level terms are convolutions over the abelian group F7^7, so the
whole spectrum over all 7^7 = 823,543 targets is computed by FFTs.
This gives R_phi(t), R2(t), R_J(t), R_full(t) for every t; validated against
direct stats_D on t=0 and random targets.
"""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n30_lib as L

SIZE = 7 ** 7
SHAPE = (7,) * 7
AXIS = [6 - i for i in range(7)]  # digit i (little endian code) -> axis


def shift_arr(arr, k):
    """out(s) = arr(s + k) (componentwise mod 7), arr indexed by code."""
    out = arr
    kk = [(int(x) % 7) for x in k]
    for i, ki in enumerate(kk):
        if ki:
            out = np.roll(out, -ki, axis=AXIS[i])
    return out


def sy_mass_tables(K):
    """Pre/Suf syndrome mass tables and weighted-mass tables for K (7 x 21)."""
    n = K.shape[1]
    u = L.U
    delta = np.zeros(SHAPE)
    delta[(0,) * 7] = 1.0
    Pre = [delta]
    PreW = [np.zeros(SHAPE)]
    for j in range(n):
        a = Pre[-1]
        aw = PreW[-1]
        k = K[:, j]
        ap = shift_arr(a, k)
        am = shift_arr(a, -k)
        nw = aw + u * (shift_arr(aw, k) + ap + shift_arr(aw, -k) + am)
        na = a + u * (ap + am)
        Pre.append(na)
        PreW.append(nw)
    # suffix: Suf[lev] mass of columns lev..n-1
    Suf = [None] * (n + 1)
    Suf[n] = delta
    for lev in range(n - 1, -1, -1):
        a = Suf[lev + 1]
        k = K[:, lev]
        Suf[lev] = a + u * (shift_arr(a, k) + shift_arr(a, -k))
    return Pre, PreW, Suf


def spectrum_n21(K=None, verbose=True, precomp=None):
    if K is None:
        K = L.K21_NP
    K = np.asarray(K, dtype=np.int64) % 7
    n = K.shape[1]
    u = L.U
    u2 = u * u
    t0 = time.time()
    if precomp is None:
        Pre, PreW, Suf = sy_mass_tables(K)
    else:
        Pre, PreW, Suf = precomp
    if verbose:
        print("DP tables sec", round(time.time() - t0, 2), flush=True)
    z = float(Suf[0][(0,) * 7])
    # Z(t) = Pre[n](t) should equal z; T_n = PreW[n]
    Tn = PreW[n]
    # accumulate transforms
    F_EP = np.zeros(SHAPE, dtype=np.complex128)
    F_EL = np.zeros(SHAPE, dtype=np.complex128)
    F_EC = [None] * n
    for lev in range(n):
        kvec = K[:, lev]
        s1 = Suf[lev + 1]
        sm = shift_arr(s1, kvec)
        sp = shift_arr(s1, -kvec)
        Dm = s1 + u * (sm + sp)
        Nm = s1 * s1 + u2 * (sm * sm + sp * sp)
        C = np.ones(SHAPE)
        pos = Dm > 0
        C[pos] = Nm[pos] / (Dm[pos] * Dm[pos])
        C = np.clip(C, 1.0 / 7.0, 1.0)
        parent = Suf[lev]
        phi = L.phi_fast(C)
        f = parent * phi
        g = parent * (-np.log(C))
        h = parent * C
        Fp = np.fft.fftn(Pre[lev])
        F_EP += Fp * np.fft.fftn(f)
        F_EL += Fp * np.fft.fftn(g)
        F_EC[lev] = np.fft.ifftn(Fp * np.fft.fftn(h)).real
    EP = np.fft.ifftn(F_EP).real.ravel() / z
    EL = np.fft.ifftn(F_EL).real.ravel() / z
    Ea = (Tn / z).ravel()
    target = Ea * L.LN1U
    Rphi = EP - target
    R2 = EL - target
    RJ = np.zeros(SIZE)
    for lev in range(n):
        ec = (F_EC[lev] / z).ravel()
        RJ += -np.log(np.maximum(ec, 1e-300))
    RJ = RJ - target
    # full collision C_full(t) = sum_d u^{2 wt d}/z^2 on coset t
    # compute with DP using u2: full syndrome mass, forward
    a = np.zeros(SHAPE)
    a[(0,) * 7] = 1.0
    for j in range(n):
        k = K[:, j]
        a = a + u2 * (shift_arr(a, k) + shift_arr(a, -k))
    Cfull = (a / (z * z)).ravel()
    Rfull = -np.log(np.maximum(Cfull, 1e-300)) - target
    if verbose:
        print("spectrum done sec", round(time.time() - t0, 2), flush=True)
    return dict(Rphi=Rphi, R2=R2, RJ=RJ, Rfull=Rfull, Ea=Ea, target=target,
                EP=EP, EL=EL, Cfull=Cfull, z=float(z))


def validate(res, targets=(0, 1, 12345, 823542)):
    out = []
    D, wt = L.build_D_rref(L.K21_NP, 21, 7)
    for tc in targets:
        tvec = np.array(L.decode_mod7(tc, 7), dtype=np.int64)
        # build coset via full enumeration of free coords? use MITM engine
        E = L.N21CosetEngine()
        rows, w = E.coset(tvec)
        r = L.stats_D(rows, w, n=21)
        out.append(dict(t=int(tc), direct_Rphi=float(r['R_phi']),
                        spec_Rphi=float(res['Rphi'][tc]),
                        diff_Rphi=float(res['Rphi'][tc] - r['R_phi']),
                        direct_R2=float(r['R2']), spec_R2=float(res['R2'][tc]),
                        size=int(len(rows))))
    return out


if __name__ == "__main__":
    t0 = time.time()
    K = L.K21_NP
    res = spectrum_n21(K)
    R = res['Rphi']
    order = np.argsort(R)
    print("min", R[order[0]], "at", int(order[0]), "argmin repeats", int((R <= R[order[0]] + 1e-9).sum()))
    print("second distinct", R[order[1]], "at", int(order[1]))
    print("max", R.max(), "at", int(R.argmax()))
    base = float(L.stats_D(*L.build_D21_direct(), n=21)['R_phi'])
    print("base direct", base, "spec[0]", R[0], "diff", R[0] - base)
    print("n below base-1e-8", int((R < base - 1e-8).sum()),
          "n below base-1e-6", int((R < base - 1e-6).sum()),
          "nonzero below base-1e-8", int((R[1:] < base - 1e-8).sum()))
    print("low10", [(int(i), float(R[i])) for i in order[:10]])
    print("elapsed", round(time.time() - t0, 2))
