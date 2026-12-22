#!/usr/bin/env python3
"""p98r-w2: independent outer-A check.
(1) old atoms n3..n21 as outer A: full/summarized coset spectra, delta, q, p*, gamma.
(2) new nested bases (single-column F2 of old outer A over atom/small B):
    exact structured coset spectrum minimum over full coset space via
    R_new(t1,t2)=R_B(t2)+sum_v P_{t2}(y_j=v) R_A(t1+v t_A),
    conditional q-vectors for coset 0 and minimal coset, fixed point p*, gamma.
Float64 with exact formulas; validation against Phase95/96 exact record values.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
P97 = HERE.parents[4] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1" / "scripts"
sys.path.insert(0, str(P97))
import lib96 as L

M = L.M
L94 = L.L
U = float(L.U)
OUT = HERE.parent / "resume_outputs"
OUT.mkdir(parents=True, exist_ok=True)
P95OUT = L.P95_W1_OUT
FACT = M.FACTOR_KERNELS


def load_spec(n):
    if n in (3, 6):
        return np.asarray(M.spectrum_generic(FACT[n])["Rphi"], dtype=np.float64)
    if n == 18:
        return np.load(P95OUT / "spectrum18_Rphi.npy").astype(np.float64)
    return np.load(P95OUT / f"spectrum_n{n}_Rphi.npy").astype(np.float64)


def shift_plus(arr, k):
    """b[t] = arr[t-k] on F7^r (little-endian ravel axes)."""
    r = arr.ndim
    out = arr
    for i in range(r):
        ki = int(k[i]) % 7
        if ki:
            out = np.roll(out, ki, axis=r - 1 - i)
    return out


def group_coeff(n, exclude=None):
    """Group-algebra coefficients of prod_{l != exclude} (1+u(x^{K_l}+x^{-K_l}))."""
    K = FACT[n]
    r = K.shape[0]
    a = np.zeros((7,) * r)
    a[(0,) * r] = 1.0
    for l in range(n):
        if l == exclude:
            continue
        k = K[:, l]
        ap = a
        am = a
        for i in range(r):
            ki = int(k[i]) % 7
            if ki:
                ap = np.roll(ap, -ki, axis=r - 1 - i)
                am = np.roll(am, ki, axis=r - 1 - i)
        a = a + U * (ap + am)
    return a


def coord_value_weights(n, j):
    """Arrays W0,W+,W- indexed by coset code: weighted counts of y_j=0,+1,-1."""
    K = FACT[n]
    r = K.shape[0]
    a = group_coeff(n, exclude=j)
    k = K[:, j]
    W0 = a
    Wp = U * shift_plus(a, k @ np.array([1])) if False else U * shift_plus(a, k)
    Wm = U * shift_plus(a, (-k) % 7)
    # consistency: total = product all coords
    return W0, Wp, Wm


_engine = None


def get_engine():
    global _engine
    if _engine is None:
        _engine = L94.N21CosetEngine()
    return _engine


def coset_rows_weights(n, code):
    """Rows/weights of all ternary y in coset K_n y = code (supported atoms)."""
    if n == 21:
        return get_engine().coset(int(code))
    if n <= 12:
        T = L94.ternary(n)
        Tm = L94.ternary_mod(n).astype(np.int32)
        K = FACT[n].astype(np.int32)
        cc = L94.encode_mod7((Tm @ K.T) % 7)
        idx = np.flatnonzero(cc == int(code))
        rows = T[idx]
        wt = (rows != 0).sum(axis=1).astype(np.int16)
        return rows, wt
    if int(code) == 0:
        return L94.build_D_rref(FACT[n], n, FACT[n].shape[0])
    raise ValueError(f"coset {code} unsupported for n={n}")


def atom_q(n, code):
    rows, wt = coset_rows_weights(n, code)
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    q = np.array([float(w[rows[:, k] != 0].sum() / Z) for k in range(n)])
    return q, int(len(rows)), Z


def atom_table():
    out = {}
    for n in (3, 6, 9, 12, 15, 18, 21):
        R = load_spec(n)
        R0 = float(R[0])
        cmin = int(np.argmin(R))
        mn = float(R[cmin])
        delta = R0 - mn
        above = R[R > R0 + 1e-13]
        below = [int(x) for x in np.flatnonzero(R < R0 - 1e-13)]
        rec = dict(n=n, r=int(FACT[n].shape[0]), R0=R0, argmin=cmin,
                   argmin_vec=L94.decode_mod7(cmin, FACT[n].shape[0]),
                   min_R=mn, delta=float(delta), n_below=len(below),
                   below_codes=below[:20], loss_min_above=float(above.min() - R0) if len(above) else None,
                   rate_R0_over_n=float(R0 / n))
        if delta > 1e-14:
            q0, sz0, Z0 = atom_q(n, 0)
            qt, szt, Zt = atom_q(n, cmin)
            cand = np.where(qt > q0, q0 / (1.0 - (qt - q0)), q0)
            kstar = int(np.argmax(cand))
            pstar = float(cand[kstar])
            lam = float(qt[kstar] - q0[kstar])
            gamma = (R0 - delta * pstar) / n
            rec.update(q0=q0.tolist(), qt=qt.tolist(), kstar=kstar, pstar=pstar,
                       slope_lambda=lam, gamma=float(gamma),
                       coset_sizes=[sz0, szt], Zs=[Z0, Zt])
            if n == 21:
                rec["q0_q10"] = float(q0[10]); rec["qt_q10"] = float(qt[10])
                rec["q0_q13"] = float(q0[13]); rec["qt_q13"] = float(qt[13])
        else:
            rec["gamma"] = float(R0 / n)
        out[str(n)] = rec
        print(f"atom n={n}: R0={R0:.15f} delta={delta:.12g} nbelow={len(below)} "
              f"rateR0/n={R0/n:.15f} gamma={rec['gamma']:.15f}", flush=True)
    return out


def scalar_table(A, RA):
    tA = L.TSTAR["n%d" % A]
    rA = FACT[A].shape[0]
    codes = [int(L94.encode_mod7(((c * tA) % 7)[None, :])[0]) for c in range(7)]
    return np.array([float(RA[c]) for c in codes]), tA, rA


def candidate(A, B, j, nout, RAmap, expected=None, verbose=True):
    """Exact min-drop/q/p* for new factor K=[[U,K_A],[K_B,0]] with single column j."""
    RA = RAmap[A]
    tab, tA, rA = scalar_table(A, RA)
    RB = load_spec(B)
    nB = B
    W0, Wp, Wm = coord_value_weights(B, j)
    W0, Wp, Wm = W0.ravel(), Wp.ravel(), Wm.ravel()
    Z = W0 + Wp + Wm
    # value-indexed probs per coset t2 (vectorized over all cosets)
    pv = {0: W0 / Z, 1: Wp / Z, -1: Wm / Z}
    # E_a(t2) = sum_v p_v tab[(a+v) mod7]
    vals = np.full((7,) + RB.shape, np.inf)
    for a in range(7):
        E = (pv[1] * tab[(a + 1) % 7] + pv[0] * tab[a % 7] +
             pv[-1] * tab[(a - 1) % 7])
        vals[a] = RB + E
    # R_new(0,0)
    Rnew0 = float(RB[0] + (pv[1].flat[0] * tab[1] + pv[0].flat[0] * tab[0] +
                            pv[-1].flat[0] * tab[6]))
    flat = vals.reshape(7, -1)
    amin = np.argmin(flat, axis=0)
    vmin_per_t2 = flat[amin, np.arange(flat.shape[1])]
    t2min = int(np.argmin(vmin_per_t2))
    mn = float(vmin_per_t2[t2min])
    delta = Rnew0 - mn
    tiles = np.flatnonzero(vmin_per_t2 <= mn + 1e-12)
    rec = dict(tag=f"n{nout}_A{A}_B{B}_j{j}", A=A, B=B, j=j, nout=nout,
               Rnew0=Rnew0, Rnew0_over_n=Rnew0 / nout,
               min_R=mn, delta=float(delta), argmin_t1_a=int(amin[t2min]),
               argmin_t2_code=int(t2min),
               argmin_t2_vec=L94.decode_mod7(t2min, FACT[B].shape[0]),
               n_ties=int(len(tiles)), expected=expected,
               diff_expected=None if expected is None else float(Rnew0 - expected))
    if verbose:
        print(f"{rec['tag']}: Rnew0={Rnew0:.15f} (exp {expected}) min={mn:.15f} "
              f"delta={delta:.12g} arg(t1={amin[t2min]}*tA, t2={rec['argmin_t2_vec']})",
              flush=True)
    if delta > 1e-13:
        # evaluate p* for top minimizers (up to 12) and keep max gamma
        qA_cos = {}
        for c in range(7):
            code = int(L94.encode_mod7(((c * tA) % 7)[None, :])[0])
            if c == 0:
                code = 0
            qA_cos[c] = atom_q(A, code)[0]
        evals = []
        tile_list = tiles[(np.abs(vmin_per_t2[tiles] - mn) <= 1e-11)]
        if len(tile_list) > 24:
            tile_list = tile_list[:24]
        for t2 in tile_list:
            t2 = int(t2)
            a = int(amin[t2])
            # p_v at coset t2
            pvv = {v: float(pv[v].flat[t2]) for v in (1, 0, -1)}
            qB, szB, ZB = atom_q(B, t2)
            q0B, _, _ = atom_q(B, 0)
            qA0 = atom_q(A, 0)[0]
            # A part of q for coset (a tA, t2)
            qAt = np.zeros(FACT[A].shape[1])
            for v in (1, 0, -1):
                qAt += pvv[v] * qA_cos[(a + v) % 7]
            qA_zero = pv[0].flat[0] * qA_cos[(0 + 0) % 7] + pv[1].flat[0] * qA_cos[1] + \
                pv[-1].flat[0] * qA_cos[6]
            q0 = np.concatenate([q0B, qA_zero])
            qt = np.concatenate([qB, qAt])
            cand = np.where(qt > q0, q0 / (1.0 - (qt - q0)), q0)
            kstar = int(np.argmax(cand)); pstar = float(cand[kstar])
            lam = float(qt[kstar] - q0[kstar])
            gamma = (Rnew0 - delta * pstar) / nout
            evals.append(dict(a=a, t2=t2, pstar=pstar, kstar=kstar,
                              lambda_=lam, gamma=float(gamma),
                              q0=q0.tolist(), qt=qt.tolist()))
        evals.sort(key=lambda d: d["gamma"])
        best = evals[0]
        rec.update(best=best, evals=evals[:6])
        if verbose:
            print(f"    best p*={best['pstar']:.15f} k*={best['kstar']} "
                  f"lam={best['lambda_']:.9g} gamma={best['gamma']:.15f}", flush=True)
    else:
        rec["gamma"] = float(Rnew0 / nout)
    return rec


def main():
    t0 = time.time()
    RAmap = {n: load_spec(n) for n in (12, 21)}
    atoms = atom_table()
    # validation of Wv on n3/n9
    checks = {}
    for B, j in ((3, 0), (9, 5), (12, 10)):
        W0, Wp, Wm = coord_value_weights(B, j)
        W0, Wp, Wm = W0.ravel(), Wp.ravel(), Wm.ravel()
        Z = W0 + Wp + Wm
        # direct ternary
        T = L94.ternary(B); Tm = L94.ternary_mod(B).astype(np.int32)
        K = FACT[B].astype(np.int32)
        cc = L94.encode_mod7((Tm @ K.T) % 7)
        wt = (T != 0).sum(axis=1).astype(np.float64)
        w = U ** wt
        vals = {0: np.zeros(Z.size), 1: np.zeros(Z.size), -1: np.zeros(Z.size)}
        for v in (0, 1, -1):
            m = T[:, j] == v
            np.add.at(vals[v], cc[m], w[m])
        checks[f"B{B}_j{j}"] = dict(max_abs_Z=float(np.max(np.abs(Z - (vals[1] + vals[0] + vals[-1])))),
                                    max_abs_Wplus=float(np.max(np.abs(Wp - vals[1]))),
                                    max_abs_Wminus=float(np.max(np.abs(Wm - vals[-1]))),
                                    max_abs_W0=float(np.max(np.abs(W0 - vals[0]))))
        print("check", f"B{B}j{j}", checks[f"B{B}_j{j}"], flush=True)

    # validation of q atom n21 against known p* from phase97
    qt21 = atoms["21"]["pstar"]
    print("atom n21 p* =", qt21, " expected .5260475418008435", flush=True)

    cands = []
    specs = [
        (21, 3, 0, 24, float(L.RECORDS95[24])),
        (21, 9, 5, 30, None),
        (12, 21, 10, 33, float(L.RECORDS95[33])),
        (21, 15, 8, 36, float(L.RECORDS95[36])),
        (21, 18, 16, 39, float(L.RECORDS95[39])),
        (21, 21, 10, 42, float(L.RECORDS95[42])),
    ]
    for A, B, j, nout, exp in specs:
        try:
            cands.append(candidate(A, B, j, nout, RAmap, expected=exp))
        except Exception as e:
            print("FAILED", A, B, j, nout, repr(e), flush=True)
            cands.append(dict(tag=f"n{nout}_A{A}_B{B}_j{j}", error=repr(e)))

    out = dict(atoms=atoms, checks=checks, candidates=cands,
               baseline_gamma21=float(atoms["21"]["gamma"]),
               elapsed=round(time.time() - t0, 2))
    (OUT / "01_atoms_newA.json").write_text(json.dumps(out, indent=1))
    print("elapsed", out["elapsed"], "saved", OUT / "01_atoms_newA.json")


if __name__ == "__main__":
    main()
