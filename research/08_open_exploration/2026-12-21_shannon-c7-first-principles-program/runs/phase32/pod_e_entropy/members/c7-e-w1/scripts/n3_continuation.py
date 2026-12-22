#!/usr/bin/env python3
"""n=3 continuation of the p* branch at s=0.60..0.62 (strict local KKT candidates;
global optimality open).  Locates where TRMI ratio crosses 1/8."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min
from entropy_lib import pstar_numpy

def main():
    p = pstar_numpy(); rows = []
    for s in [0.60, 0.6025, 0.605, 0.6075, 0.61, 0.6125, 0.615, 0.6175, 0.62]:
        W = tensor_W(s, 3)
        p, _ = projected_gradient(W, p, iters=6000)
        S, pf, m, on, sl, ok, log = polish_kkt(W, p)
        assert ok and on < 1e-8 and sl > -1e-8
        lam = tangent_hessian_min(W, pf, S)
        f = features(pf, s, 3)
        ratio = f['Delta'] / (f['Iq'] / 3)
        rows.append(dict(s=s, m=float(m), support_size=len(S), on=float(on), slack=float(sl),
                         lam_min_W_tangent=float(lam[0]), lam_min_K_T=float(lam[1]),
                         Delta=f['Delta'], Lambda=f['Lambda'], Iq=f['Iq'], Iq_over_3=f['Iq'] / 3,
                         TRMI_ratio=ratio, TRMI_1_8_holds=bool(ratio >= 0.125)))
        print('s=%.4f m=%.12f supp=%d D=%.8f Iq/3=%.8f ratio=%.6f holds=%s' % (
            s, m, len(S), f['Delta'], f['Iq'] / 3, ratio, ratio >= 0.125), flush=True)
        p = pf.copy()
    (OUT / 'n3_continuation.json').write_text(json.dumps(rows, indent=1) + '\n')
    print('wrote', OUT / 'n3_continuation.json')

if __name__ == '__main__':
    main()
