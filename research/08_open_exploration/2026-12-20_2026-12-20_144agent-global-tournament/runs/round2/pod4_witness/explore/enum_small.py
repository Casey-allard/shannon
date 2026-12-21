import itertools, json, sys, time
from fractions import Fraction as F
sys.path.insert(0, '.')
from msquad_core import from_graph6, exact_q, graph6_string, cycle, complement, path

def canon(n, A):
    best = None
    for perm in itertools.permutations(range(n)):
        bits = 0; k = 0
        for i in range(n):
            for j in range(i + 1, n):
                if A[perm[i]][perm[j]]:
                    bits |= 1 << k
                k += 1
        if best is None or bits < best:
            best = bits
    return best

def unlabeled(n):
    seen = {}
    m = n * (n - 1) // 2
    for bits in range(1 << m):
        A = from_graph6(n, bits)
        c = canon(n, A)
        if c not in seen:
            seen[c] = A
    return list(seen.values())

if __name__ == '__main__':
    out = []
    t0 = time.time()
    for n in range(1, 6):
        gs = unlabeled(n)
        print('n', n, 'unlabeled', len(gs), flush=True)
        for A in gs:
            q, info, sing = exact_q(A)
            out.append({'n': n, 'graph6': graph6_string(A), 'q': str(q), 'q_float': float(q), 'phi': float(1/q),
                        'support': list(info[0]), 'x': [str(v) for v in info[1]], 'edges': sum(sum(r) for r in A)//2})
    json.dump(out, open('small_graphs_q.json', 'w'), indent=1)
    print('total', len(out), 'time %.1f' % (time.time()-t0))
    from collections import Counter
    for n in range(1, 6):
        vals = sorted(set(o['q'] for o in out if o['n'] == n), key=lambda s: F(s))
        print('n', n, 'distinct q values', len(vals), [str(v) for v in vals[:20]])
