#!/usr/bin/env python3
"""Spectral seat: the local (per-state) form of C1 and of Theta, tested at n = 3.

Exact identities (law of total variance; any KKT point):
  D = Var_q(a) - E = V_h + E_p[d],   d(x) := Var_q(a | X = x) - E_q(a | X = x)   (conditional Poisson defect),
  Theta = 2 V_h - D = E_p[u^2 - d]                                   (FP-1 (*) of the discovery lab),
  C1 = Theta + 2 Gamma = E_p[u^2 + g - d],  g(x) := sum_y K_xy (h(x) - h(y))^2   (local Dirichlet energy, E_p g = 2 Gamma).
Pointwise sufficient conditions:  CSB  d(x) <= u(x)^2   (FP-1, tested there only at n = 2)  =>  Theta >= 0;
                                  CSB1 d(x) <= u(x)^2 + g(x)                            =>  C1 >= 0.
For each point: E_p[d], V_h, 2 Gamma, the p-mass of states violating CSB / CSB1, and where d is carried
(q-mass of the neighbour classes a = 0..3 at the worst states).  Float64.  Usage: local_budget.py out.json
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('sp', HERE / 'spectral_profile.py')
sp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sp)


def local(p_exact, s):
    S = sorted(p_exact)
    ps = np.array([float(p_exact[x]) for x in S])
    W = sp.W_float(s)[np.ix_(S, S)]
    pos = {x: t for t, x in enumerate(S)}
    A3 = np.zeros((len(S), len(S)))
    for x in S:
        for y, a, _ in sp.NB[x]:
            if y in pos:
                A3[pos[x], pos[y]] = a
    m = ps @ W @ ps
    K = W * ps[None, :] / m                                    # K_xy = p_y W_xy / m, rows sum to 1 on S
    assert np.allclose(K.sum(axis=1), 1, atol=1e-12)
    h = (K * A3).sum(axis=1)
    E = ps @ h
    u = h - E
    var_cond = (K * A3 ** 2).sum(axis=1) - h ** 2
    d = var_cond - h
    g = (K * (h[:, None] - h[None, :]) ** 2).sum(axis=1)
    Vh = ps @ u ** 2
    twoGamma = ps @ g
    Ed = ps @ d
    C1 = Vh + twoGamma - Ed
    csb = d - u ** 2
    csb1 = d - u ** 2 - g
    law = np.stack([(K * (A3 == k)).sum(axis=1) for k in range(4)], axis=1)
    worst = np.argsort(-csb1)[:3]
    offd = (W > 0) & ~np.eye(len(S), dtype=bool)                    # support neighbours y != x
    n12 = ((A3 == 1) | (A3 == 2)) & offd
    n3 = (A3 == 3) & offd
    diag = (n12.sum(axis=1) == 0) & (n3.sum(axis=1) > 0)             # 'diagonal states': every neighbour differs in all 3 coords
    return {'Vh': float(Vh), '2Gamma': float(twoGamma), 'E_p[d]': float(Ed), 'C1': float(C1), 'Theta': float(Vh - Ed),
            'CSB_violating_mass': float(ps[csb > 1e-12].sum()), 'CSB_violating_states': int((csb > 1e-12).sum()),
            'CSB1_violating_mass': float(ps[csb1 > 1e-12].sum()), 'CSB1_violating_states': int((csb1 > 1e-12).sum()),
            'max_CSB1_excess': float(csb1.max()), 'support': len(S),
            'E_p[d | d>0]_mass': float(ps[d > 0].sum()), 'E_p[d+]': float(ps @ np.maximum(d, 0)), 'E_p[d-]': float(ps @ np.minimum(d, 0)),
            'diagonal_states': int(diag.sum()), 'diagonal_state_mass': float(ps[diag].sum()),
            'diag_state_mass_violating_CSB1': float(ps[diag & (csb1 > 1e-12)].sum()),
            'mass_K(a=3)>=0.1': float(ps[law[:, 3] >= 0.1].sum()), 'E_p[d] on diagonal states': float(ps[diag] @ d[diag]),
            'worst_states_[d,u2,g,law_a0..3]': [[float(d[j]), float(u[j] ** 2), float(g[j])] + [float(v) for v in law[j]] for j in worst]}


if __name__ == '__main__':
    prof = json.loads((HERE / 'spectral_profile.json').read_text())
    out = {}
    for label in ('3/5', '123/200'):
        s = sp.Fr(label)
        pts, _ = sp.load_points(label)
        prod, _, _ = sp.product_point(s)
        items = [('product_p1xp2', prod)] + [(k, sp.kkt_exact(sorted(v), s)) for k, v in pts.items()]
        out[label] = {}
        for name, p in items:
            r = local(p, s)
            assert abs(r['C1'] - prof[label]['points'][name]['C1']) < 1e-10
            out[label][name] = r
            print('%-7s %-14s C1=%+.4f Theta=%+.4f | V_h=%.4f 2Gamma=%.4f E_p[d]=%+.4f | CSB viol mass %.3f (%2d st) | CSB1 viol mass %.3f (%2d st), max excess %+.3f | diag states %2d mass %.3f (E_p[d] there %+.3f), mass K(a=3)>=.1 %.3f'
                  % (label, name, r['C1'], r['Theta'], r['Vh'], r['2Gamma'], r['E_p[d]'], r['CSB_violating_mass'], r['CSB_violating_states'],
                     r['CSB1_violating_mass'], r['CSB1_violating_states'], r['max_CSB1_excess'], r['diagonal_states'], r['diagonal_state_mass'],
                     r['E_p[d] on diagonal states'], r['mass_K(a=3)>=0.1']), flush=True)
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + '\n')
