#!/usr/bin/env python3
"""theta-gradient greedy BPZ tables (opus-lb-architect).  At each level choose T maximizing
<grad theta(w_next), F_T(w)> (fixed-point iterated), apply, report best final code rate."""
import sys, math, json
from bpz_tables import *
from theta_letters import theta_w, theta_grad
from letter_codes import solve_q

def greedy_fn_factory(M, rounds=4):
    def fn(k, w):
        u = normalize(w)
        _, mu = theta_grad(u)
        mu = {l: max(mu[l], 1e-6) for l in LET}
        T = None
        for r in range(rounds):
            T, res = M.solve(u, 'linear', mu=mu)
            wn = normalize(apply_table(T, u))
            _, mu2 = theta_grad(wn)
            mu2 = {l: max(mu2[l], 1e-6) for l in LET}
            if all(abs(mu2[l] - mu[l]) < 1e-4 for l in LET):
                break
            mu = mu2
        return T
    return fn

def final_codes(w, d5, qmax=2):
    out = {}
    u = normalize(w); m = max(w.values())
    for q in range(1, qmax + 1):
        val, code, ub, st, secs = solve_q(q, u, time_limit=120)
        # val computed on normalized weights as int() -> recompute exactly
        exact = sum(math.prod(w[c] for c in s) for s in code)
        out[q] = math.exp(math.log(exact) / (d5 * q))
    return out

if __name__ == '__main__':
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    levels = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    w = dict(W_BASER5); d5 = 1
    M = TableMILP(q)
    fn = greedy_fn_factory(M)
    hist = []
    for k in range(levels):
        T = fn(k, w)
        ok, why = verify_table(T); assert ok, why
        w = apply_table(T, w); d5 *= q
        th, _ = theta_w(normalize(w))
        fc = final_codes(w, d5, qmax=2 if q ** (k + 1) <= 64 else 1)
        best = max(fc.values())
        print(f"level {k+1} dims5={d5} final-code rate5={ {kk: round(v, 6) for kk, v in fc.items()} } "
              f"best rate1={best**0.2:.12f} {'BEATS WAVE25' if best > TARGET5 else ''} |T|={[len(T[l]) for l in LET]}", flush=True)
        print("   T =", json.dumps(T), flush=True)
        hist.append(dict(level=k + 1, T=T, rate5=best))
    json.dump(hist, open(f'greedy_tables_q{q}.json', 'w'), indent=1)
