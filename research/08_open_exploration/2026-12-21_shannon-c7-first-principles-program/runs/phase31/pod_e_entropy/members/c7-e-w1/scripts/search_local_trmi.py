#!/usr/bin/env python3
"""Search for strict local KKT minima at n=3, s=3/5 that violate TRMI(1/8).
NOT a global minimizer search: a violation would only refute the 'all local KKT'
strengthening, not TRMI (which is quantified over global minimizers).
"""
import sys, os, time, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, adj_count_matrix, OUT

S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
s = 0.6; n = 3; N = 343
W = tensor_W(s, n)
A = adj_count_matrix(n).astype(float)
AW = A * W

def second_order(S):
    Wss = W[np.ix_(S, S)]
    k = len(S)
    if k < 2: return 1.0
    B = np.zeros((k, k - 1))
    for j in range(k - 1):
        B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
        B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
    return float(np.linalg.eigvalsh(B.T @ Wss @ B)[0])

def solve_kkt(S, check_second=False):
    S = sorted(S); k = len(S)
    Wss = W[np.ix_(S, S)]
    M = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
    M[:k, :k] = Wss; M[:k, k] = -1.0; M[k, :k] = 1.0; b[k] = 1.0
    try:
        sol = np.linalg.solve(M, b)
    except np.linalg.LinAlgError:
        return None
    pS = sol[:k]; m = float(sol[k])
    if pS.min() <= 1e-11:
        return None
    p = np.zeros(N); p[S] = pS
    Wp = W @ p
    on = float(np.max(np.abs(Wp[S] - m)))
    Sset = set(S)
    sl = float(min(Wp[i] - m for i in range(N) if i not in Sset))
    if on > 1e-8 or sl < -1e-8:
        return None
    H = float(-(pS * np.log(pS)).sum())
    E = float(p @ AW @ p / m)
    Iq = E * math.log(s) - math.log(m)
    D = (H + math.log(m)) / n
    G = H + math.log(m) - (1.0 / 8.0) * Iq
    lam = second_order(S) if check_second else None
    if check_second and lam < -1e-7:
        return None
    return dict(S=S, m=m, H=H, E=E, Iq=Iq, D=D, G=G, ratio=D / (Iq / n), slack=sl, lamW=lam, p=p)

def search(start, seed, nsteps=1500, nsample=30, T0=0.02, T1=1e-4):
    rng = np.random.default_rng(seed)
    cur = solve_kkt(start, check_second=True)
    best = cur
    cache = {tuple(cur['S']): cur}
    accepted = 0
    for step in range(nsteps):
        T = T0 * (T1 / T0) ** (step / max(1, nsteps - 1))
        Sset = set(cur['S']); outside = [i for i in range(N) if i not in Sset]
        cands = []
        for _ in range(nsample):
            out = int(rng.choice(outside)); inn = int(rng.choice(cur['S']))
            nS = tuple(sorted((Sset - {inn}) | {out}))
            if nS in cache:
                r = cache[nS]
            else:
                r = solve_kkt(nS, check_second=False)
                cache[nS] = r
            if r is not None and r['G'] < cur['G'] + 0.3:
                cands.append(r)
        if not cands:
            break
        # bias toward lower G, but allow uphill for exploration
        cands.sort(key=lambda r: r['G'])
        r = cands[0] if rng.random() < 0.7 else cands[int(rng.integers(len(cands)))]
        # verify second order for the move
        r2 = solve_kkt(r['S'], check_second=True)
        if r2 is None: continue
        # cap stored giant p arrays in cache? keep only metrics
        if r2['G'] < cur['G'] or rng.random() < math.exp(-(r2['G'] - cur['G']) / max(T, 1e-12)):
            cur = r2; accepted += 1
            if cur['G'] < best['G'] - 1e-12:
                best = cur
                print('step %4d accepted %4d T %.2e BEST G=%.10f ratio=%.8f m=%.10f supp=%d lamW=%.2e' % (
                    step, accepted, T, best['G'], best['ratio'], best['m'], len(best['S']), best['lamW']), flush=True)
    return best, accepted, len(cache)

def main():
    t = time.time()
    res = {}
    for name, S, seed in [('S62', S62, 7), ('S65', S65, 8)]:
        cur = solve_kkt(S, check_second=True)
        print(name, 'initial G=%.8f ratio=%.8f m=%.8f lamW=%.2e' % (cur['G'], cur['ratio'], cur['m'], cur['lamW']))
        best, acc, seen = search(S, seed, nsteps=1200, nsample=25)
        print(name, 'BEST G=%.10f ratio=%.10f m=%.12f supp=%d lamW=%.3e accepted=%d seen=%d time=%.1fs' % (
            best['G'], best['ratio'], best['m'], len(best['S']), best['lamW'], acc, seen, time.time() - t))
        res[name] = dict(initial_G=cur['G'], initial_ratio=cur['ratio'],
                         best_G=best['G'], best_ratio=best['ratio'], best_m=best['m'],
                         best_support=best['S'], best_lamW=best['lamW'], accepted=acc, seen=seen,
                         TRMI_holds_at_best=bool(best['G'] >= 0))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'local_trmi_search.json').write_text(json.dumps(res, indent=1) + '\n')
    print('wrote', OUT / 'local_trmi_search.json')

if __name__ == '__main__':
    main()
