#!/usr/bin/env python3
"""Sensitivity of BPZ achievable rate (T2A tower + exact final q<=2 code) and theta ceiling to the
base realisation weights (opus-lb-architect)."""
import math, sys
from bpz_tables import T2A, apply_table, LET, TARGET5
from letter_codes import solve_q, W_BASER5
from theta_letters import theta_w

def tower_rate(w0, levels=6):
    w = dict(w0); d5 = 1; best = (0, 0)
    for k in range(levels + 1):
        m = max(w.values()); u = {l: w[l] / m for l in LET}
        for q in (1, 2):
            val, code, ub, st, secs = solve_q(q, u, time_limit=60)
            ex = sum(math.prod(w[c] for c in s) for s in code)
            r = math.exp(math.log(ex) / (d5 * q))
            if r > best[0]:
                best = (r, d5 * q)
        w = apply_table(T2A, w); d5 *= 2
    return best

if __name__ == '__main__':
    base = dict(W_BASER5)
    r0, dd = tower_rate(base)
    t0, _ = theta_w(base)
    print(f"baseR5: tower rate5={r0:.6f} (dims5={dd}) theta={t0:.4f}")
    moves = {
        'H,V +1 / B -1': dict(B=-1, H=+1, V=+1),
        'A,D +1 / N -2': dict(N=-2, A=+1, D=+1),
        'A +1 / N -1': dict(N=-1, A=+1),
        'D +1 / N -1': dict(N=-1, D=+1),
        'O +1': dict(O=+1),
        'N +1': dict(N=+1),
        'B +1': dict(B=+1),
    }
    for name, mv in moves.items():
        for s in (1, 4):
            w = dict(base)
            for l, d in mv.items():
                w[l] += d * s
            r, dd = tower_rate(w)
            t, _ = theta_w(w)
            print(f"{name} x{s}: tower rate5={r:.6f} (d={dd}) d_rate={r-r0:+.6f}  theta={t:.4f} d_theta={t-t0:+.4f}", flush=True)
    # big-port hypotheticals
    for b in (8, 10, 12, 15, 18, 21):
        for N in (322, 310, 300, 290):
            for AD in (45, 57, 67, 77):
                if N + AD > 367: continue
                w = dict(B=367 - b, N=N, A=AD // 2 - 3, D=AD - (AD // 2 - 3), O=b, H=b, V=b)
                r, dd = tower_rate(w, levels=5)
                t, _ = theta_w(w)
                flag = ' <== beats Wave25' if r > TARGET5 else ''
                print(f"hyp b={b} N={N} A+D={AD}: tower {r:.6f} theta {t:.4f}{flag}", flush=True)
