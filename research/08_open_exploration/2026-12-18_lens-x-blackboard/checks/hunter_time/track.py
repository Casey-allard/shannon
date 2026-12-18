#!/usr/bin/env python3
"""HUNTER x TIME seat: follow a strict local KKT minimiser of m_3(s) in s (active-set continuation, float64), with
window/pin diagnostics at every step.  Adapted from ../../../2026-12-18_spc-proof-blackboard/checks/theory/track_branch.py
(same continuation rule) with these additions:
  * T(s) = m1(s) * m2(s) uses the best-known n = 2 value over the recorded supports S21, S20, S16, S14, S13
    (lens CX-7 / TMP-13 branch), not only the S20 branch;
  * every support change is located by bisection on the old support (weight -> 0 or slack -> 0) and typed;
  * at every step: lamT (K_T), the binding PD threshold s*(S) of the current support (smallest s > current s with
    W_SS(s) singular, per king component), its null vector, the null-vector sum (pin theorem G-9: a pin needs sum 0),
    the support of the null vector and its fibre runs.
Usage: track.py support.json out.json s0 s_hi s_lo step [maxstep_thr]
  support.json holds {"support": [...]} (indices 49 x1 + 7 x2 + x3) or a bare list.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import htlib as H  # noqa: E402

def n2_supports():
    """The n = 2 supports on the lens's lowest known branch (S21, S20, S16, S14, S13; lens CX-7)."""
    ev = json.loads(Path('/home/callard/shannon/research/08_open_exploration/2026-12-18_complex-riemannian-lens/checks/'
                         'complex_n2_transitions.json').read_text())['events']
    sups = []
    for e in ev:
        for key in ('old', 'new'):
            sups.append(tuple(sorted(7 * a + b for a, b in e[key])))
    return list(dict.fromkeys(sups))


N2 = n2_supports()


def T_of(s):
    m1 = H.m1_exact_float(s)[0]
    m2, sup2 = H.m2_best(s, extra=N2)
    return m1 * m2, m1, m2, sup2


def binding(S, s, hi=1.0):
    best = None
    for C in H.components(S):
        if len(C) < 2:
            continue
        t = H.pd_threshold(C, s, hi)
        if t is not None and (best is None or t < best[0]):
            best = (t, C)
    if best is None:
        return None
    t, C = best
    ev, g = H.null_vector(t, C)
    g = g / np.abs(g).max()
    nz = [C[i] for i in np.flatnonzero(np.abs(g) > 1e-6)]
    runs = H.fibre_runs(nz)
    return {'s_star': t, 'comp_size': len(C), 'null_sum_rel': float(g.sum() / np.abs(g).sum()),
            'null_support': nz, 'null_support_size': len(nz), 'null_runs_max': [max(r) for r in runs]}


def locate(old, s_a, s_b, kind, state):
    """Bisect for the event on the old support: kind 'drop' -> weight of state hits 0; 'add' -> slack of state hits 0."""
    def f(s):
        r = H.solve_support(H.W3(s), old)
        if r is None:
            return np.nan
        p, m, sl = r
        return p[state] if kind == 'drop' else sl[state]
    fa, fb = f(s_a), f(s_b)
    if not (np.isfinite(fa) and np.isfinite(fb)) or fa * fb > 0:
        return None
    a, b = s_a, s_b
    for _ in range(60):
        c = (a + b) / 2
        fc = f(c)
        if fc * fa > 0:
            a, fa = c, fc
        else:
            b = c
    return (a + b) / 2


def main():
    arg = json.loads(Path(sys.argv[1]).read_text())
    S0 = tuple(sorted(arg['support'] if isinstance(arg, dict) else arg))
    out = Path(sys.argv[2])
    s0, s_hi, s_lo, step = (float(v) for v in sys.argv[3:7])
    rows, events = [], []
    for direction in (+1, -1):
        sup = S0
        s = s0 if direction > 0 else s0 - step
        prev_s, prev_m = None, None
        while (direction > 0 and s <= s_hi + 1e-12) or (direction < 0 and s >= s_lo - 1e-12):
            W = H.W3(s)
            r = H.kkt(W, sup)
            if r is None:
                events.append({'s': s, 'type': 'active set failed'})
                break
            p, m, sup2, sl = r
            st = H.stats(W, p)
            dropped = sorted(set(sup) - set(sup2))
            added = sorted(set(sup2) - set(sup))
            if prev_s is not None and (dropped or added):
                lo_, hi_ = (prev_s, s) if direction > 0 else (s, prev_s)
                for x in dropped:
                    events.append({'s_bracket': [lo_, hi_], 'type': 'weight->0', 'state': x,
                                   'xyz': H.STATES[x], 's_event': locate(sup, lo_, hi_, 'drop', x)})
                for x in added:
                    events.append({'s_bracket': [lo_, hi_], 'type': 'slack->0', 'state': x,
                                   'xyz': H.STATES[x], 's_event': locate(sup, lo_, hi_, 'add', x)})
            T, m1, m2, sup2_n2 = T_of(s)
            S_ix = np.array(sup2)
            row = {'s': round(s, 8), 'k': len(sup2), 'm': m, 'T': T, 'm_over_T': m / T, 'm_minus_T': m - T,
                   'C1': st['C1'], 'R': st['R'], 'D_o': st['D_o'], 'Theta': st['Theta'], 'E': st['E'],
                   'q111': st['q111'], 'y': st['y'], 'lamT': st['lamT'], 'min_weight': float(p[S_ix].min()),
                   'argmin_weight': int(S_ix[np.argmin(p[S_ix])]), 'min_slack': float(sl.min()),
                   'argmin_slack': int(np.argmin(sl)), 'runs_max': [max(rr) for rr in H.fibre_runs(sup2)],
                   'n2_support': len(sup2_n2), 'support': list(sup2)}
            row['binding'] = binding(sup2, s)
            rows.append(row)
            b = row['binding']
            print('s=%.5f |S|=%3d m/T=%.6f C1=%+.5f Th=%+.5f q111=%.4f lamT=%.2e minw=%.1e minsl=%.1e runs=%s s*=%s (%s, sum %.2e, null on %s)%s' % (
                s, row['k'], row['m_over_T'], row['C1'], row['Theta'], row['q111'], row['lamT'], row['min_weight'],
                row['min_slack'], row['runs_max'], '%.6f' % b['s_star'] if b else '-', b['comp_size'] if b else '-',
                b['null_sum_rel'] if b else 0, b['null_support_size'] if b else '-',
                (' | drop %s add %s' % ([H.STATES[x] for x in dropped], [H.STATES[x] for x in added])) if (dropped or added) else ''),
                flush=True)
            if st['lamT'] <= 1e-9:
                events.append({'s': s, 'type': 'lamT <= 1e-9 (not strict)'})
                break
            sup, prev_s, prev_m = sup2, s, m
            s += direction * step
    rows.sort(key=lambda r: r['s'])
    out.write_text(json.dumps({'start_support': list(S0), 'rows': rows, 'events': events}, indent=1, default=float) + '\n')
    for e in events:
        print(e)


if __name__ == '__main__':
    main()
