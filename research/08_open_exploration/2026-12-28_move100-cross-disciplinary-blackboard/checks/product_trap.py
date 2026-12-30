"""Integer interval proof for one-letter pressure and its five-letter failure."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions required")

D = 100000


@lru_cache(None)
def root(s):
    """Lower grid endpoint for x^3 (x+s/D)^20 = 1, scaled by D."""
    l, h = 0, D
    while h-l > 1:
        m = (l+h)//2
        if m**3 * (m+s)**20 <= D**23:
            l = m
        else:
            h = m
    assert l**3 * (l+s)**20 <= D**23 <= h**3 * (h+s)**20
    return l


def stable(l, h):
    """Positive pivots of a diagonal lower bound on the Lagrange Hessian."""
    from fractions import Fraction as Q
    mat = [[Q(int((i-j) % 7 in (0, 1, 6))) for j in range(7)] for i in range(7)]
    for i in range(7):
        if not h[i]:
            return False
        mat[i][i] += Q(149, 1000)*(1+Q(l[i-1]+l[(i+1)%7], h[i]))
    for i in range(7):
        if mat[i][i] <= 0:
            return False
        for j in range(i+1, 7):
            for k in range(i+1, 7):
                mat[j][k] -= mat[j][i]*mat[i][k]/mat[i][i]
    return True


def certify():
    y = [9712, 9712, 8735, 10000, 8129, 10000, 8735]
    s = sum(t**17 for t in y)
    x = [t**20 for t in y]
    q = sum(t*(x[i-1]+t+x[(i+1)%7]) for i, t in enumerate(x))
    assert s**40 * 4**23 > q**17 * 13**23
    stack = [([0]*7, [D]*7)]
    count = 0
    while stack:
        l, h = stack.pop()
        count += 1
        while True:
            old = l+h
            for i in range(7):
                j = (i+1) % 7
                l[i] = max(l[i], root(h[i-1]+h[j]))
                h[i] = min(h[i], 1+root(l[i-1]+l[j]))
            if any(a > b for a, b in zip(l, h)):
                break
            energy = sum(t*(h[i-1]+t+h[(i+1)%7]) for i, t in enumerate(h))
            if energy*4 <= 13*D**2 or (energy*1000 <= 3251*D**2 and stable(l, h)):
                break
            if old == l+h:
                k = max(range(7), key=lambda i: h[i]-l[i])
                assert h[k]-l[k] >= 2, (l, h)
                m = (l[k]+h[k])//2
                a, b = l[:], h[:]
                a[k] = b[k] = m
                stack.extend([(a, h), (l, b)])
                break
    print('Certified one-letter bound 3.251 in', count, 'boxes')


def compare():
    repo = Path(__file__).resolve().parents[4]
    path = repo/'external/c7_proof_bundle/certificates/witness_k5_367.json'
    words = json.loads(path.read_text())['words']
    assert len(words) == 367
    assert all(len(w) == 5 and all(t in range(7) for t in w) for w in words)
    for a, b in combinations(words, 2):
        assert any((i-j) % 7 in (2, 3, 4, 5) for i, j in zip(a, b))
    assert 367*1000**5 > 3251**5
    print('Checked all 67161 pairs and strict product violation')


def window():
    # Reuse the rational log enclosures, including their prerequisite checks.
    from runpy import run_path
    data = run_path(str(Path(__file__).with_name('flat_profile.py')))
    log, Q, B = (data[k] for k in ('log', 'Q', 'B'))
    a, f = log(3), Q('.337748')
    assert B[0] > a[1]+Q('.245')*f
    x = [57, 57, 10, 100, 3, 100, 10]
    m = [t*(x[i-1]+t+x[(i+1)%7]) for i, t in enumerate(x)]
    z = sum(m)
    h = sum(t*log(Q(z, t))[0] for t in m)/z
    j = 2*h+2*sum(t*log(s)[0] for t, s in zip(m, x))/z-log(z)[1]
    t = Q('.293')
    assert (1-t)*j+t*h > a[1]+t*f and h > a[1]+f
    t = Q(6, 23)
    assert log('3.2588588840205')[1] < a[0]+t*Q('.318')
    assert Q('3.251') < Q('3.2588588840205')
    print('Certified price window and mixture ceiling')


if __name__ == '__main__':
    certify()
    compare()
    window()
