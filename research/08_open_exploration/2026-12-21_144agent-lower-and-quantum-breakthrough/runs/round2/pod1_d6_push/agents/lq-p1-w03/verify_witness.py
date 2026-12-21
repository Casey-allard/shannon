"""Independent exact two-method verifier for discrete Z_7^d witnesses.

Usage: python3 -B -W error verify_witness.py witness.json [witness2.json ...]

Method A (big-integer bitmasks): index points uniquely in base 7; for each point
build the big-int bitmask of its closed neighbourhood p+{-1,0,1}^d (3^d bits).
A new point is a conflict iff its own index bit already lies in the accumulated
union of the previous points' closed-neighbourhood masks.  OR its mask into the
accumulated union and continue (neighbourhood masks of *non-conflicting* points
may overlap, so disjointness of the masks is NOT the test).
Method B (direct cyclic Chebyshev distance): for every pair of points check by
plain integer arithmetic that max_i min(|x_i-y_i|, 7-|x_i-y_i|) >= 2.
Also: exact rational comparison M^(1/d) > certified baseline using fractions,
and SHA-256 of the witness file.
"""
import sys, json, hashlib
from fractions import Fraction

BASELINE = Fraction("3.2588407547461085")


def cyclic_dist(a, b, q=7):
    d = abs(a - b)
    return min(d, q - d)


def method_A(points, d):
    """big-int bitmask closed-neighbourhood overlap test; returns (ok, info)."""
    seen_idx = set()
    acc = 0
    for p in points:
        idx = 0
        for i, x in enumerate(p):
            idx += x * (7 ** i)
        if idx in seen_idx:
            return False, f'duplicate point index {idx}'
        # conflict iff some earlier point has p in its closed {-1,0,1}^d neighbourhood
        if (acc >> idx) & 1:
            return False, f'point {p} (index {idx}) lies in the closed neighbourhood union of earlier points'
        seen_idx.add(idx)
        # build big-int bitmask of all 3^d offsets p + {-1,0,1}^d mod 7
        offs = [()]
        for _ in range(d):
            offs = [o + (t,) for o in offs for t in (-1, 0, 1)]
        mask = 0
        for o in offs:
            j = 0
            for i in range(d):
                j += ((p[i] + o[i]) % 7) * (7 ** i)
            mask |= (1 << j)
        acc |= mask
    return True, f'M={len(points)} distinct, none lies in earlier closed-neighbourhood union; union popcount={bin(acc).count("1")}'


def method_B(points, d):
    """direct pairwise cyclic L_infinity (Chebyshev) check."""
    n = len(points)
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            ok_sep = False
            for k in range(d):
                if cyclic_dist(pi[k], pj[k], 7) >= 2:
                    ok_sep = True
                    break
            if not ok_sep:
                return False, f'pair ({i},{j})={pi},{pj} conflicts (all cyclic coordinate distances <=1)'
    return True, f'{n*(n-1)//2} pairs checked, all separated by cyclic distance >=2 in some coordinate'


def verify(path):
    with open(path, 'rb') as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    w = json.loads(raw.decode('utf-8'))
    errs = []
    d = w.get('d')
    if w.get('kind') != 'discrete_z7':
        errs.append('kind != discrete_z7')
    if not isinstance(d, int) or not (1 <= d <= 16):
        errs.append('bad d')
    pts = w.get('points')
    if not isinstance(pts, list):
        errs.append('points not list'); pts = []
    clean = []
    for p in pts:
        if (not isinstance(p, list)) or len(p) != d or any((not isinstance(x, int)) or isinstance(x, bool) or not (0 <= x <= 6) for x in p):
            errs.append(f'bad point {p}'); break
        clean.append(tuple(p))
    if w.get('claimed_M') != len(clean):
        errs.append(f'claimed_M {w.get("claimed_M")} != len(points) {len(clean)}')
    okA = okB = False
    infoA = infoB = ''
    if not errs:
        okA, infoA = method_A(clean, d)
        okB, infoB = method_B(clean, d)
    M = len(clean)
    rate = M ** (1.0 / d) if d else 0.0
    beats = Fraction(M) > BASELINE ** d if d else False
    print('=' * 78)
    print('witness file      :', path)
    print('witness_id        :', w.get('witness_id'))
    print('d / M             :', d, '/', M)
    print('sha256            :', sha)
    print('method A (bitmask):', 'PASS' if okA else 'FAIL', '-', infoA)
    print('method B (pairwise Chebyshev):', 'PASS' if okB else 'FAIL', '-', infoB)
    print('format errors     :', errs if errs else 'none')
    if d and d <= 12:
        print(f'M^(1/d) float     : {rate:.15f}')
        print('baseline          : 3.2588407547461085')
        print('beats certified baseline (exact Fraction M > baseline^d):', beats)
        print(f'baseline^d        : {float(BASELINE ** d):.10f}  (M={M})')
    passed = (not errs) and okA and okB
    print('VERDICT           :', 'PASS (zero-conflict exact)' if passed else 'FAIL')
    return {'path': path, 'sha256': sha, 'd': d, 'M': M, 'method_A': okA, 'method_B': okB,
            'info_A': infoA, 'info_B': infoB, 'format_errors': errs,
            'rate_float': rate, 'beats_baseline_exact': beats, 'passed': passed}


if __name__ == '__main__':
    allres = [verify(p) for p in sys.argv[1:]]
    print('=' * 78)
    print('SUMMARY:', 'ALL PASS' if all(r['passed'] for r in allres) else 'FAILURES PRESENT')
    if len(sys.argv) > 1:
        out = sys.argv[1] + '.verify.json'
    sys.exit(0 if all(r['passed'] for r in allres) else 1)
