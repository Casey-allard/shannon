#!/usr/bin/env python3
"""Phase-1 correction: evaluate TRMI(1/8) at the exact strict local KKT minima S62/S65
of W6_C1 (n=3, s=3/5), using w4 phase-0 exact H,m,Lambda and independently solving the
KKT systems in float for full features.  Also tests the sufficient stronger bound
H(p) >= (9/8)(-ln m) (which fails at S62)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, REPO

S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
w4 = json.loads((REPO / 'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w4/outputs/kkt_counterexample_eoh.json').read_text())
W = tensor_W(0.6, 3); N = 343
out = {}
for name, S in [('S62', S62), ('S65', S65)]:
    k = len(S); M = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
    M[:k, :k] = W[np.ix_(S, S)]; M[:k, k] = -1.0; M[k, :k] = 1.0; b[k] = 1.0
    sol = np.linalg.solve(M, b); pS = sol[:k]; m = float(sol[k])
    p = np.zeros(N); p[S] = pS
    f = features(p, 0.6, 3)
    H = f['H']; Iq = f['Iq']; D = f['Delta']
    G = H + math.log(m) - 0.125 * Iq
    ell = -math.log(m) / 3
    rec = dict(support_size=k, m_float=m, m_phase0_float=w4[name]['m_float'],
               m_rel_diff=abs(m - w4[name]['m_float']) / w4[name]['m_float'],
               H=H, H_phase0=w4[name]['H'], Delta=D, Lambda=f['Lambda'],
               Iq=Iq, I_q_over_n=Iq / 3, TRMI_ratio=D / (Iq / 3),
               G_unnormalised=G, TRMI_1_8_holds=bool(G >= 0),
               beta_max_supported=D / (Iq / 3),
               ell=-math.log(m) / 3, Delta_over_ell=D / ell,
               H_over_minus_lnm=H / (-math.log(m)),
               stronger_H_ge_9_8_neg_lnm=bool(H >= 1.125 * (-math.log(m))),
               E=f['E'], Vh=f['Vh'], Vara=f['Vara'], Varr=f['Varr'], Theta=f['Theta'], C1=f['C1'], Phi=f['Phi'],
               lam_min_K_T=f['lam_min_K_T'], lam_min_Wtan=f['lam_min_Wtan'])
    out[name] = rec
    print(name, 'TRMI ratio=%.8f G=%.8f holds=%s | stronger H>=(9/8)(-ln m): %s (H/(-lnm)=%.6f) | m rel diff=%.1e' % (
        rec['TRMI_ratio'], G, rec['TRMI_1_8_holds'], rec['stronger_H_ge_9_8_neg_lnm'],
        rec['H_over_minus_lnm'], rec['m_rel_diff']))
OUT.mkdir(parents=True, exist_ok=True)
(OUT / 's62_s65_trmi_check.json').write_text(json.dumps(out, indent=1) + '\n')
print('wrote', OUT / 's62_s65_trmi_check.json')
