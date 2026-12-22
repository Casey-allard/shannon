#!/usr/bin/env python3
"""Phase 95 w1 mixing library: components, explicit-D builders, metric formulas."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import lib95 as M
import lib94_copy as L

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

TSTAR = {
    'n12': np.array([0, 0, 0, 5], dtype=np.int64),
    'n21': np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64),
}

# record tokens (current best before this phase)
CURRENT = {
    3: 0.1524906629536505, 6: 0.29684740434135826, 9: 0.41896528721671098,
    12: 0.55908828028961521, 15: 0.68748495605098632, 18: 0.82014870366002817,
    21: 0.94689781016811920848, 24: 1.0993884731217695325,
    27: 1.23911399087673914426, 30: 1.36563321956745005411,
    33: 1.5059860904577344141, 36: 1.6343827662191206,
    39: 1.7670465138281628, 42: 1.8937956203362614,
    45: 2.0462862832899127, 48: 2.18578192322747821997,
    51: 2.31253102973556926260, 54: 2.4528839006258536,
    57: 2.58128057638722473636, 60: 2.71394432399626658283,
    63: 2.8406934305043576,
}

# Explicit single-column F2 candidates found by 04_single_column_scan.py
# (A = coset block placed last / x; B = block placed first / y).
CANDIDATES = [
    dict(tag="n24_A21_B3_j0", Aname="n21", Bname="n3", j=0, nout=24),
    dict(tag="n33_A12_B21_j10", Aname="n12", Bname="n21", j=10, nout=33),
    dict(tag="n33_A21_B12_j10", Aname="n21", Bname="n12", j=10, nout=33),
    dict(tag="n36_A21_B15_j8", Aname="n21", Bname="n15", j=8, nout=36),
    dict(tag="n39_A21_B18_j16", Aname="n21", Bname="n18", j=16, nout=39),
    dict(tag="n42_A21_B21_j10", Aname="n21", Bname="n21", j=10, nout=42),
    dict(tag="n45_A21_B24_j10", Aname="n21", Bname="n24", j=10, nout=45),
    dict(tag="n48_A21_B27_j16", Aname="n21", Bname="n27", j=16, nout=48),
    dict(tag="n51_A21_B30new_j22", Aname="n21", Bname="n30new", j=22, nout=51),
    dict(tag="n30_A21_B9_j5", Aname="n21", Bname="n9", j=5, nout=30),
]


def load_A(name):
    n = int(name[1:])
    d = dict(
        name=name, n=n, r=int(round(np.log(n) / np.log(7))) if False else {12: 4, 21: 7}[n],
        Rphi=np.load(OUT / f"spectrum_n{n}_Rphi.npy"),
        R2=np.load(OUT / f"spectrum_n{n}_R2.npy"),
        RJ=np.load(OUT / f"spectrum_n{n}_RJ.npy"),
        Rfull=np.load(OUT / f"spectrum_n{n}_Rfull.npy"),
        Ea=np.load(OUT / f"spectrum_n{n}_Ea.npy"),
        target=np.load(OUT / f"spectrum_n{n}_target.npy"),
    )
    with np.load(OUT / f"spectrum_n{n}_EClevels.npz") as z:
        d['EC_levels'] = z['EC']
    d['tA'] = TSTAR[name]
    d['tA_code'] = int(L.encode_mod7(d['tA'][None, :])[0])
    return d


def load_B_components():
    """Build D/stats for all needed B factors."""
    B = {}
    names = ['n3', 'n6', 'n9', 'n12', 'n15', 'n18', 'n21', 'n24', 'n27']
    for name in names:
        f = M.build_factor_D(name)
        st = L.stats_D(f['D'], f['wt'], n=f['n'], want_levels=True)
        f['stats'] = st
        f['R_phi'] = float(st['R_phi'])
        f['R2'] = float(st['R2'])
        f['RJ'] = float(st['R_J'])
        f['Rfull'] = float(st['R_full'])
        f['Ea'] = float(st['Ea'])
        f['target'] = float(st['target'])
        f['Cfull'] = float(st['C_full'])
        f['EC_levels'] = list(st['EC'])
        f['coord'] = M.coord_stats(f['D'], f['wt'])['coord']
        B[name] = f
    f = M.build_factor_D('n30new')
    st = L.stats_D(f['D'], f['wt'], n=30, want_levels=True)
    f['stats'] = st
    f['R_phi'] = float(st['R_phi'])
    f['R2'] = float(st['R2'])
    f['RJ'] = float(st['R_J'])
    f['Rfull'] = float(st['R_full'])
    f['Ea'] = float(st['Ea'])
    f['target'] = float(st['target'])
    f['Cfull'] = float(st['C_full'])
    f['EC_levels'] = list(st['EC'])
    f['coord'] = M.coord_stats(f['D'], f['wt'])['coord']
    B['n30new'] = f
    return B


def kernel_of_B(Bname, B):
    return B[Bname]['K']


def build_U(Aname, Bname, B, j, nB=None, rA=None):
    tA = TSTAR[Aname]
    nB = B[Bname]['n'] if nB is None else nB
    rA = {12: 4, 21: 7}[int(Aname[1:])] if rA is None else rA
    U = np.zeros((rA, nB), dtype=np.int64)
    U[:, j] = (-tA) % 7
    return U


def build_explicit_D(A, B, U):
    """Materialize D={(y,x): y in D_B, x in A_A(-U y)} in y-first order."""
    K_A = {12: M.K12_NP, 21: L.K21_NP}[A['n']]
    D_b, wt_b = B['D'], B['wt']
    tgt, tc = M.mix_targets(U, D_b)
    if A['n'] == 21:
        eng = L.N21CosetEngine()
        getter = lambda k: eng.coset(int(k))
    else:
        T = L.ternary(12)
        Tm = L.ternary_mod(12).astype(np.int32)
        S = (Tm @ M.K12_NP.T.astype(np.int32)) % 7
        cc = L.encode_mod7(S)
        wtT = (T != 0).sum(axis=1).astype(np.int16)
        cache = {}

        def getter(k):
            k = int(k)
            if k not in cache:
                idx = np.flatnonzero(cc == k)
                cache[k] = (T[idx], wtT[idx])
            return cache[k]

    uniq = {}
    for i, k in enumerate(np.asarray(tc).tolist()):
        uniq.setdefault(int(k), []).append(i)
    partsY, partsX, wts = [], [], []
    for k, ys in uniq.items():
        ys = np.asarray(ys, dtype=np.int64)
        Arows, wA = getter(k)
        m = len(Arows)
        partsY.append(np.repeat(D_b[ys], m, axis=0))
        partsX.append(np.tile(Arows, (len(ys), 1)))
        wts.append((np.repeat(wt_b[ys].astype(np.int32), m) +
                    np.tile(wA.astype(np.int32), len(ys))))
    DY = np.concatenate(partsY)
    DX = np.concatenate(partsX)
    D = np.empty((len(DY), D_b.shape[1] + Arows.shape[1]), dtype=np.int8)
    D[:, :D_b.shape[1]] = DY
    D[:, D_b.shape[1]:] = DX
    wt = np.concatenate(wts).astype(np.int16)
    return D, wt


def mix_metrics_float(A, B, U):
    """All metrics from the coset-mixture formulas (float64, exact arithmetic)."""
    D_b, wt_b = B['D'], B['wt']
    tgt, tc = M.mix_targets(U, D_b)
    tc = np.asarray(tc, dtype=np.int64)
    p = L.U ** wt_b.astype(np.float64)
    p = p / p.sum()
    Rphi = float(B['R_phi'] + p @ A['Rphi'][tc])
    R2 = float(B['R2'] + p @ A['R2'][tc])
    Ea = float(B['Ea'] + p @ A['Ea'][tc])
    target = Ea * M.LN1U
    tgtA = p @ A['target'][tc]
    Cfull = float(np.sum((p * p) * A['Cfull'] if 'Cfull' in A else (p * p) * (1.0 / 7.0) ** 0))
    # NOTE A['Cfull'] not loaded; use A['Rfull'] identity below if needed
    ECmix = A['EC_levels'][:, tc] @ p
    RJ = float(B['RJ'] + np.sum(-np.log(np.maximum(ECmix, 1e-300))) - tgtA)
    return dict(R_phi=Rphi, R2=R2, R_J=RJ, Ea=Ea, target=target,
                tc=tc, p=p, ECmix=ECmix, R2mix_target=tgtA)


def mix_metrics_float_full(A, B, U):
    """Same as mix_metrics_float but with Cfull/Rfull from Cfull table."""
    D_b, wt_b = B['D'], B['wt']
    tgt, tc = M.mix_targets(U, D_b)
    tc = np.asarray(tc, dtype=np.int64)
    p = L.U ** wt_b.astype(np.float64)
    p = p / p.sum()
    Rphi = float(B['R_phi'] + p @ A['Rphi'][tc])
    R2 = float(B['R2'] + p @ A['R2'][tc])
    Ea = float(B['Ea'] + p @ A['Ea'][tc])
    target = Ea * M.LN1U
    tgtA = p @ A['target'][tc]
    Cfull = float(np.sum(p * p * A['Cfull'][tc]))
    Rfull = float(-np.log(Cfull) - target)
    ECmix = A['EC_levels'][:, tc] @ p
    RJ = float(B['RJ'] + np.sum(-np.log(np.maximum(ECmix, 1e-300))) - tgtA)
    return dict(R_phi=Rphi, R2=R2, R_J=RJ, R_full=Rfull, Ea=Ea,
                target=target, C_full=Cfull, tc=tc, p=p, Ecmix=ECmix)


def add_full_A_tables(A):
    n = A['n']
    A['Cfull'] = np.exp(-(A['Rfull'] + A['target']))
    return A
