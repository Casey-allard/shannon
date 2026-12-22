#!/usr/bin/env python3
"""Phase-2 spectral / log-Sobolev / correlation candidate tests at key points.
Key test: I_q <= log(1+chi^2), chi^2 = sum_{j>=1} lambda_j^2 of the reversible kernel K;
candidate sufficient inequality (SPEC): 8 n Delta >= log(1+chi^2).  Also records
spectral profile, spectral-gap quantities, and compares at S62/S65/crystals (outside window)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import (tensor_W, features, OUT, REPO, pstar_numpy, kkt_solve_support, adj_count_matrix, states)

def spectral_stats(name, p, s, n):
    p = np.asarray(p, float); p = p / p.sum()
    W = tensor_W(s, n); m = float(p @ W @ p)
    f = features(p, s, n)
    idx = np.where(p > 1e-13)[0]; ps = p[idx]; Wss = W[np.ix_(idx, idx)]
    Ssym = np.sqrt(ps)[:, None] * Wss * np.sqrt(ps)[None, :] / m
    lam = np.linalg.eigvalsh(Ssym)
    lam_sorted = np.sort(lam)[::-1]
    # remove the Perron eigenvalue 1
    j0 = int(np.argmin(np.abs(lam_sorted - 1.0)))
    lamT = np.delete(lam_sorted, j0)
    chi2 = float((lamT ** 2).sum())
    log1pchi = math.log1p(chi2)
    nD = n * f['Delta']; Iq = f['Iq']
    # eigenvalue-based candidates
    spec_ratio = 8.0 * nD / log1pchi if log1pchi > 0 else float('inf')
    # log-Sobolev-like: sum lambda/(1-lambda)? or sum -log(1-lambda)
    neglogprod = float(-np.sum(np.log(np.clip(1 - lamT, 1e-300, 1)))) if len(lamT) else 0.0
    return dict(name=name, n=n, s=s, supp=len(idx), m=m, H=f['H'], Delta=f['Delta'], Lambda=f['Lambda'],
                Iq=Iq, nDelta=nD, qx=f['qx'], lam_min_K_T=float(lam.min()), lam_max_T=float(lamT.max()) if len(lamT) else None,
                sum_lambda_T=float(lamT.sum()), chi2=chi2, log1p_chi2=log1pchi,
                Iq_le_log1pchi=bool(Iq <= log1pchi + 1e-9),
                SPEC_8nDelta_ge_log1pchi=bool(8.0 * nD >= log1pchi - 1e-9),
                SPEC_ratio_8nDelta_over_log1pchi=spec_ratio,
                sum_neglog1mlamT=neglogprod,
                nDelta_over_neglog1mlamT=(nD / neglogprod if neglogprod > 1e-12 else None))

out = []
# n=1 global
s = 0.6; den = 5 - s - s * s; p1 = np.zeros(7); p1[0] = 1 / den; p1[1] = (1 - s) / den; p1[2] = (1 - s) / den; p1[3] = 1 / den; p1[5] = (1 + s - s * s) / den
out.append(spectral_stats('n1_global', p1, 0.6, 1))
J2 = json.loads((OUT / 'n2_minimizers.json').read_text()); o2 = [o for o in J2 if abs(o['s'] - .6) < 1e-9][0]
out.append(spectral_stats('n2_global_candidate', o2['p'], 0.6, 2))
J3 = json.loads((OUT / 'n3_minimizers.json').read_text()); pstar = np.array([o for o in J3['grid'] if abs(o['s'] - .6) < 1e-9][0]['p'])
out.append(spectral_stats('n3_pstar', pstar, 0.6, 3))
# S62, S65
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
W3 = tensor_W(.6, 3)
for nm, S in [('S62_local_KKT', S62), ('S65_local_KKT', S65)]:
    k = len(S); M = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
    M[:k, :k] = W3[np.ix_(S, S)]; M[:k, k] = -1.0; M[k, :k] = 1.0; b[k] = 1.0
    sol = np.linalg.solve(M, b); p = np.zeros(343); p[S] = sol[:k]
    out.append(spectral_stats(nm, p, 0.6, 3))
# n=2 crystal points from w4 exact data (re-solve KKT exactly)
cy = json.loads((OUT / 'crystal_global_trmi.json').read_text())
for rec in cy['points']:
    sfr = F(rec['s']); sol = kkt_solve_support(2, sfr, cy['support']); pex, m = sol
    p = np.zeros(49)
    for i, v in pex.items(): p[i] = float(v)
    out.append(spectral_stats('n2_crystal_s=' + rec['s'], p, float(sfr), 2))
# s=1 crystals n=1,2,3 optional from phase1 baseline? skip or add n1 code
p1c = np.zeros(7); p1c[[0, 2, 4]] = 1 / 3
out.append(spectral_stats('n1_s1_crystal', p1c, 1.0, 1))

for r in out:
    print('%-24s n=%d s=%s supp=%3d nD=%.6f Iq=%.6f Spec8=%.4f SPEC_holds=%s Iq<=log1pchi=%s chi2=%.4f sumT=%.3f lam_min=%.2e' % (
        r['name'], r['n'], r['s'], r['supp'], r['nDelta'], r['Iq'], r['SPEC_ratio_8nDelta_over_log1pchi'],
        r['SPEC_8nDelta_ge_log1pchi'], r['Iq_le_log1pchi'], r['chi2'], r['sum_lambda_T'], r['lam_min_K_T']))
(OUT / 'spectral_candidate_tests.json').write_text(json.dumps(out, indent=1) + '\n')
print('wrote', OUT / 'spectral_candidate_tests.json')
