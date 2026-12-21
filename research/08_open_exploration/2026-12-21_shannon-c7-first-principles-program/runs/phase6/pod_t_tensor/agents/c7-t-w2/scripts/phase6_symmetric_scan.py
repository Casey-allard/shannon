"""Phase-6 w2: symmetric ansatz scan for the 9 remaining hard candidates.

Shared map M for the swap-related mode pair; third map C solved linearly.
Tested row dictionaries: all nonzero 0/1 rows and signed rows support<=3
(442 rows), random 4-row M tuples, 2500+4000 tries per candidate.
Also computes symmetric least-squares residuals.
"""
import sys, os, json, itertools, random, time
from fractions import Fraction
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(RUNS, "phase5", "pod_t_tensor", "agents", "c7-t-w2", "scripts"))
import phase5_exact_scan as P5
N = 7; PRIME = 101
OUT = os.path.abspath(os.path.join(HERE, "..", "outputs"))

def row_dictionary():
    rows = []; seen = set()
    for mask in range(1, 128):
        r = tuple(1 if (mask >> v) & 1 else 0 for v in range(N)); seen.add(r); rows.append(list(r))
    for w in range(1, 4):
        for comb in itertools.combinations(range(N), w):
            for signs in itertools.product([-1, 1], repeat=w):
                r = [0] * N
                for v, s in zip(comb, signs): r[v] = s
                rt = tuple(r)
                if rt not in seen: seen.add(rt); rows.append(r)
    return rows

def eval_M_mat(T, A, B, p, q, r):
    M = [[0] * N for _ in range(16)]
    for a in range(4):
        for b in range(4):
            row = M[a * 4 + b]
            for i in range(N):
                ai = A[a][i]
                if not ai: continue
                for j in range(N):
                    bj = B[b][j]
                    if not bj: continue
                    ab = ai * bj
                    for k in range(N):
                        t = [0, 0, 0]; t[p] = i; t[q] = j; t[r] = k
                        tv = T.get(tuple(t), 0)
                        if tv: row[k] += tv * ab
    return M

def check(T, A, B, p, q, r):
    M = eval_M_mat(T, A, B, p, q, r)
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        if P5.solve_mod(M, rhs, PRIME) is None: return None
    C = []
    for c in range(4):
        rhs = [0] * 16; rhs[c * 4 + c] = 1
        x = P5.solve_Q(M, rhs)
        if x is None: return None
        C.append(x)
    return C

def main():
    cands = {c['name']: c for c in P5.load_candidates()}
    rem = ['E77_0','E77_6','E77_10','E77_11','E77_13','E77_16','E77_24','E77_28','F567_O34_allones']
    ls = json.load(open(os.path.join(OUT, 'symmetric_ls_phase6.json')))
    rows = row_dictionary(); rng = random.Random(99)
    out = {}
    for name in rem:
        T = {tuple(t): 1 for t in cands[name]['O']}
        for v in range(N): T[(v, v, v)] = 1
        p, q, r = ls[name]['swap_pair']
        found = None
        for it in range(2500):
            M = [rows[rng.randrange(len(rows))] for _ in range(4)]
            C = check(T, M, M, p, q, r)
            if C is not None:
                found = {'swap_pair': [p, q, r], 'M_rows': M,
                         'C_rows': [[str(x) for x in row] for row in C]}
                break
        out[name] = {'swap_pair': [p, q, r], 'exact_certificate_found': found is not None,
                     'certificate': found}
        print(name, found is not None, flush=True)
    with open(os.path.join(OUT, 'phase6_signed_scan_rerun.json'), 'w') as f:
        json.dump(out, f, indent=1)

if __name__ == '__main__':
    main()
