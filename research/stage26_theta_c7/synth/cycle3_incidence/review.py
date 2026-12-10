"""Independent exact replay of the four-point cardinality extension.

Uses explicit orbit generation by translations and isometries. Imports no
research or optimizer code. NumPy implements integer permutations and sums.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import comb, factorial, prod
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
MOMENTS = ROOT.parent / "stage22/cycle2/wedge_c/wc_c2_p3_q4_exact_cert.json"
WEIGHTS = ROOT / "dual/cycle3_incidence/triple_weights.json"
SCALE = 10**11
OUTSIDE = 3130
ORDER = 2401


def explicit_orbits():
    points = np.array(list(product(range(7), repeat=4)), dtype=np.int16)
    powers = np.array([343, 49, 7, 1])
    isometries = np.array([
        ((points[:, perm] * sign) % 7) @ powers
        for perm in permutations(range(4))
        for sign in product([-1, 1], repeat=4)
    ], dtype=np.uint16)
    difference = ((points[None, :, :] - points[:, None, :]) % 7) @ powers
    table = np.full((ORDER, ORDER), OUTSIDE, dtype=np.uint16)
    far = np.minimum(points, 7-points).max(axis=1) > 1
    reps = []
    for counts in product(range(5), repeat=4):
        if sum(counts) != 4 or counts[2] + counts[3] == 0:
            continue
        x = int(np.repeat(np.arange(4), counts) @ powers)
        for y in range(ORDER):
            if not far[y] or not far[difference[x,y]] or table[x,y] != OUTSIDE:
                continue
            index = len(reps)
            reps.append((x,y))
            for a,b,c in permutations((0,x,y)):
                table[isometries[:,difference[a,b]], isometries[:,difference[a,c]]] = index
    assert len(reps) == OUTSIDE
    return reps, table, difference


def read_enclosures():
    raw = MOMENTS.read_bytes()
    assert sha256(raw).hexdigest() == 'b590c99ce2db0e832b119843e5c7fb55aea3b7e159f26c25306a213daadc88a7'
    data = json.loads(raw)
    lo, hi = map(Fraction, data['c_bracket'])
    cubic = lambda x: 8*x**3 - 4*x**2 - 4*x + 1
    assert Fraction(9,10) < lo < hi < 1 and cubic(lo) < 0 < cubic(hi)
    targets = [None]*OUTSIDE + [(Fraction(0), Fraction(0))]
    for i, v in data['free_numerators'].items():
        targets[int(i)] = (Fraction(v, data['den_free']),)*2
    for i, coeff in data['pivot_qc'].items():
        a,b,c = map(Fraction, coeff)
        u, v = sorted((b*lo,b*hi)), sorted((c*lo**2,c*hi**2))
        targets[int(i)] = (a+u[0]+v[0], a+u[1]+v[1])
    mass_minus_three = [(7*x/(1+x))**4 - 3 for x in (lo,hi)]
    return targets, mass_minus_three


def local_inverse():
    weights = [Fraction(-1,4),Fraction(1,12),Fraction(-1,12),Fraction(1,4)]
    target = {0,1,2}
    for row in combinations(range(7),3):
        total = sum(weights[len(target & (set(row)|{j}))] for j in set(range(7))-set(row))
        assert total == (set(row) == target)
    extensions = [ORDER-81*j for j in range(3,7)]
    return sum(
        comb(4,j)*comb(ORDER-4,3-j)*abs(weights[j]) *
        sum(Fraction(factorial(4-j),prod(extensions[i] for i in slots))
            for slots in combinations(range(4),4-j))
        for j in range(4)
    )


def product_check():
    # Two independent, uniformly chosen 2-subsets of a 3-set. Their
    # Cartesian product has size 4. Repeated projected sites occur in
    # almost every row of this complete 4-point incidence test.
    local = list(map(set, combinations(range(3),2)))
    pairs = list(product(range(3),repeat=2))
    sets = [set(product(a,b)) for a,b in product(local,repeat=2)]
    def moment(t):
        return Fraction(sum(set(t) <= s for s in sets),len(sets))
    for r in range(5):
        for t in combinations(pairs,r):
            projections = [{u[i] for u in t} for i in range(2)]
            expected = prod(Fraction(sum(s <= l for l in local),3) for s in projections)
            assert moment(t) == expected
            if r == 3:
                assert sum(moment((*t,u)) for u in pairs if u not in t) == (4-r)*moment(t)


def main():
    product_check()
    kernel = local_inverse()
    targets, mass = read_enclosures()
    l = np.array([int(x*SCALE) for x,_ in targets],dtype=np.int64)
    scores = np.array(json.loads(WEIGHTS.read_bytes())+[0],dtype=np.int64)
    assert len(scores) == len(l) == OUTSIDE+1
    assert (l[:-1]>0).all() and int(l.max())*10**9 < 2**62
    assert 4*int(np.abs(scores).max())*495000000 < 2**62
    assert int(l.max())*ORDER < 2**62
    reps, table, difference = explicit_orbits()
    residual = Fraction(0)
    margin = SCALE
    face_hash = sha256()
    for i,(x,y) in enumerate(reps):
        other = np.vstack([table[x], table[y], table[difference[x,y],difference[x]]])
        face_hash.update(other.T.astype('<u2').tobytes())
        cofaces = np.vstack([np.full(ORDER,i),other])
        sums = scores[cofaces].sum(axis=0)
        shape = 500000000+(495000000*sums)//(10**8+np.abs(sums))
        caps = l[cofaces].min(axis=0)
        allocated = shape*caps//10**9
        assert np.all(allocated >= 0)
        value = Fraction(int(allocated.sum()),SCALE)
        a,b = targets[i]
        residual = max(residual,abs(value-mass[0]*a),abs(value-mass[1]*b))
        valid = caps>0
        margin = min(margin,int(allocated[valid].min()),int((caps[valid]-allocated[valid]).min()))
    assert kernel*residual < Fraction(margin,SCALE)
    assert residual < Fraction(196332,10**13)
    assert margin == 2930
    print(json.dumps({
        'tripleOrbits':len(reps),'extensionEntries':len(reps)*ORDER,
        'otherThreeFacesSHA256':face_hash.hexdigest(),
        'weightsSHA256':sha256(WEIGHTS.read_bytes()).hexdigest(),
        'absoluteResidualUpper':'0.0000000196332',
        'minimumSlack':str(Fraction(margin,SCALE)),
        'correctionAmplificationUpper':str(kernel),
        'absoluteCorrectionUpper':'0.0000000001764',
        'finiteProductExampleSites':9
    },indent=2))
    assert kernel*residual < Fraction(1764,10**13)


if __name__ == '__main__':
    main()
