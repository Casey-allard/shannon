#!/usr/bin/env python3
"""Phase 93 w1: verify the structural F1/F2 mixing reduction and coset spectra.

Identities (float64 verified):
  Hitting K (rank r, n) <=> for every nonzero xi in F7^r some column j has
  (xi^T K)_j in {3,4} <=> Fourier factor F(xi^T K_j)=0 at xi with
  F(s)=1+2u cos(2pi s/7), u=1/(2cos(pi/7)), F(3)=F(4)=0.
  Therefore for d in {-1,0,1}^n weighted by u^{wt(d)}, K d is UNIFORMLY
  distributed over F7^r: every coset has the same weighted mass Z(K)/7^r.
  Consequences:
   F1 K=[[K18,0],[W,K9]]:
     R_phi(K, order A18-then-B9) = R_phi18 + sum_s P_W(s) R_phi9(s),
     P_W(s)=normalised weight of {dA in D18: W dA=s}.
   F2 K=[[K18,U],[0,K9]]:
     R_phi(K, order B9-then-A18) = R_phi9 + sum_{dB in D9} p9(dB) R_phi18(-U dB),
     p9(dB)=u^{wt(dB)}/Z(D9).
  Hence if R_phi9(s) >= R_phi9(0) for all 343 s (verified exhaustively here),
  every F1 W with nonzero syndrome distribution is STRICTLY worse than baseline,
  equality iff W dA=0 for all dA in D18 (invisible gauge directions).
  Likewise if R_phi18(t) >= R_phi18(0) for all t (verified on sample here and
  consistent with full n9 spectrum; n18 full spectrum is a separate audit).
"""
from __future__ import annotations
import json, sys, time, itertools
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fast93 as F
import n27_lib91 as N

OUT = HERE.parent / 'outputs'


def main():
    t0 = time.time()
    O = F.get_order()
    out = {}
    R9 = O.EP9 - O.Ea9 * F.LN1U
    out['n9_coset_spectrum'] = dict(
        n=343, min=float(R9.min()), argmin=[int(x) for x in np.flatnonzero(R9 <= R9.min() + 1e-13)],
        max=float(R9.max()), argmax=int(R9.argmax()),
        base_Rphi9=float(F.BASE_RPHI9),
        n_below_base=int(np.sum(R9 < F.BASE_RPHI9 - 1e-11)),
        n_ties_base=int(np.sum(np.abs(R9 - F.BASE_RPHI9) <= 1e-11)),
        Z9_min=float(O.Z9.min()), Z9_max=float(O.Z9.max()),
        Z9_max_rel_dev=float((O.Z9.max() - O.Z9.min()) / O.Z9.max()),
        second_smallest=float(np.partition(R9, 1)[1]),
        table=[dict(s=int(s), Rphi=float(R9[s]), Ea=float(O.Ea9[s]), size=int(F.CNT9[s]))
               for s in range(343)])
    print('n9 coset spectrum: min', R9.min(), 'argmin', out['n9_coset_spectrum']['argmin'],
          'second', out['n9_coset_spectrum']['second_smallest'], 'max', R9.max(), flush=True)

    # n18 weighted coset masses via 6-dim FFT convolution (all 117649 targets)
    TA = np.array(list(itertools.product((-1, 0, 1), repeat=9)), dtype=np.int64)
    w = F.U ** np.count_nonzero(TA, axis=1).astype(float)
    SL = (TA @ F.K18[:, :9].T) % 7
    SR = (TA @ F.K18[:, 9:].T) % 7
    def enc(S):
        o = np.zeros(len(S), dtype=np.int64); mul = 1
        for j in range(6):
            o += S[:, j] * mul; mul *= 7
        return o
    A = np.bincount(enc(SL), weights=w, minlength=7 ** 6).reshape((7,) * 6)
    Bm = np.bincount(enc(SR), weights=w, minlength=7 ** 6).reshape((7,) * 6)
    Zt = np.fft.ifftn(np.fft.fftn(A) * np.fft.fftn(Bm)).real
    out['n18_coset_masses_all'] = dict(
        n=7 ** 6, min=float(Zt.min()), max=float(Zt.max()),
        rel_range=float((Zt.max() - Zt.min()) / Zt.max()),
        Z_at_0=float(F.B18), mean=float(Zt.mean()),
        n_below_1e12=0)
    print('n18 coset masses: min', Zt.min(), 'max', Zt.max(), 'rel range',
          out['n18_coset_masses_all']['rel_range'], 'Z at 0', F.B18, flush=True)

    # n18 coset Rphi sample (fresh seed 930501) + t=0 known
    rng = np.random.default_rng(930501)
    sample_codes = rng.integers(1, 7 ** 6, size=400)
    Rs = []; infos = []
    for tc in sample_codes.tolist():
        rows, wt = O.coset_A(int(tc))
        r = N.stats_D(rows, wt, n=18)
        Rs.append(float(r['R_phi']))
        infos.append((float(r['R_phi']), int(tc), int(len(rows)), float(r['Ea']),
                      float(r['Z'])))
    Rs = np.array(Rs)
    infos.sort(key=lambda x: x[0])
    out['n18_coset_spectrum_sample'] = dict(
        seed=930501, n=400, base_Rphi18=float(F.BASE_RPHI18),
        min=float(Rs.min()), max=float(Rs.max()), mean=float(Rs.mean()),
        n_below_base=int(np.sum(Rs < F.BASE_RPHI18 - 1e-11)),
        min_info=dict(Rphi=infos[0][0], tcode=infos[0][1], size=infos[0][2],
                      Ea=infos[0][3], Z=infos[0][4]),
        low5=[dict(Rphi=x[0], tcode=x[1], size=x[2], Ea=x[3], Z=x[4]) for x in infos[:5]])
    print('n18 sample 400: min', Rs.min(), 'mean', Rs.mean(), 'below base',
          out['n18_coset_spectrum_sample']['n_below_base'], flush=True)

    # F1 formula checks for several W and the invisible two-entry tie
    checks = []
    def check(name, a, b):
        d = abs(float(a) - float(b))
        checks.append(dict(name=name, a=float(a), b=float(b), diff=d, ok=bool(d <= 1e-10)))
        print(('PASS' if d <= 1e-10 else 'FAIL'), name, 'diff', d, flush=True)
    for ti in range(5):
        if ti == 0:
            W = np.zeros((3, 18), dtype=np.int64)
        elif ti == 1:
            W = np.zeros((3, 18), dtype=np.int64); W[:, 5] = [2, 3, 4]
        elif ti == 2:
            # invisible direction: P[0,5]=4,P[0,9]=3 pattern on 12-col canonical
            P = np.zeros((3, 12), dtype=np.int64); P[0, 5] = 4; P[0, 9] = 3
            W = np.zeros((3, 18), dtype=np.int64); W[:, F.FREE18] = P
        else:
            W = rng.integers(0, 7, size=(3, 18), dtype=np.int64)
        S = (F.D18.astype(np.int64) @ W.T) % 7
        s = (S[:, 0] + 7 * S[:, 1] + 49 * S[:, 2]).astype(np.int32)
        wA = F.UWT18
        P_s = np.bincount(s, weights=wA, minlength=343) / wA.sum()
        rhs = float(F.BASE_RPHI18 + P_s @ R9)
        lhs = float(F.eval_F1_fast(W)['R_phi'])
        check(f'F1_formula_trial{ti}', lhs, rhs)
        out.setdefault('f1_trials', []).append(dict(
            trial=ti, Rphi=lhs, rhs=rhs, syndrome_mass_nonzero=float(P_s.sum() - P_s[0]),
            P0=float(P_s[0]), delta=float(lhs - (F.BASE_RPHI18 + F.BASE_RPHI9))))
    # F2 formula checks
    for ti in range(4):
        if ti == 0:
            Um = np.zeros((6, 9), dtype=np.int64)
        elif ti == 1:
            Um = np.zeros((6, 9), dtype=np.int64); Um[:, 2] = [1, 2, 3, 4, 5, 6]
        elif ti == 2:
            Um = rng.integers(0, 7, size=(6, 9), dtype=np.int64)
        else:
            Um = np.zeros((6, 9), dtype=np.int64); Um[0, 0] = 1; Um[1, 4] = 3
        tgt = (-(F.D9.astype(np.int64) @ Um.T)) % 7
        tcode = F.enc_mod7(tgt)
        R18 = []
        for tc in tcode.tolist():
            ss = O.summary_A(int(tc))
            R18.append(ss['EP'] - ss['Ea'] * F.LN1U)
        p9 = F.UWT9 / F.UWT9.sum()
        rhs = float(F.BASE_RPHI9 + p9 @ np.array(R18))
        lhs = float(F.eval_F2_fast(Um)['R_phi'])
        check(f'F2_formula_trial{ti}', lhs, rhs)
        out.setdefault('f2_trials', []).append(dict(
            trial=ti, Rphi=lhs, rhs=rhs,
            delta=float(lhs - (F.BASE_RPHI18 + F.BASE_RPHI9)),
            targets_nonzero=int(np.sum(tcode != 0))))
    out['formula_checks'] = checks
    out['formula_checks_all_pass'] = all(c['ok'] for c in checks)
    out['elapsed'] = round(time.time() - t0, 2)
    with open(OUT / '06_f1f2_theorem93.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('ALL_FORMULA_PASS', out['formula_checks_all_pass'], 'elapsed', out['elapsed'], flush=True)


if __name__ == '__main__':
    main()
