"""Exact bootstrap and rounding controls for PAIRED_INPUTS.md."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("enable assertions")


def syndrome(v):
    a, b, c, d, e = v
    return (a+c+d+3*e) % 7, (b+2*c+4*d+e) % 7


def check_start():
    # Ternary differences certify separation. Covering gives positive field.
    errors = [syndrome(e) for e in product((-1, 0, 1), repeat=5)]
    assert len(set(errors)) == 49 and errors.count((0, 0)) == 1
    code = [x for x in product(range(7), repeat=5) if syndrome(x) == (0, 0)]
    assert len(code) == 343
    # Enumerate the single-copy projections. The chosen fifth and the
    # sum give both fifths, so all 4*4*2 joint choices follow.
    for a, b in product((0, 1), (2, 3)):
        assert len({(x[a], x[b], x[4]) for x in code}) == 343
    assert len({(x, (x+y) % 7) for x, y in product(range(7), repeat=2)}) == 49


def schedule(d, size, k, m):
    base = 7**d
    p, q = Q(size, base), Q(size, base**2)
    assert p > 1 > q and 7**k >= 1+size*(1/(p-1)+1/(1-q))
    h, ideal = 0, p**m
    while ideal >= base:
        h += 1
        ideal /= base
    degree = 7**k
    for j in range(m):
        degree = size*(degree//(base if j < m-h else base**2))
        assert degree > 0
    assert 1 <= degree <= ideal*7**k
    assert 7**(5*k+d*(m+h))*ideal == 7**(5*k)*size**m
    return h, degree


check_start()
for args in [(1, 10, 3, 100), (5, 343**2, 7, 100), (5, 367**2, 7, 1000)]:
    print(args, schedule(*args))


def encode(seed, k, m, h, mask, inputs, index=0):
    """Return the word as ordered pairs followed by singles, seed length 5."""
    n = 5*(k+m-h)
    assert len(mask) == n and len(inputs) == n+10*h
    pairs = [None]*n
    singles = inputs[n:]
    # New class number = batch * size + label. Recover old class number
    # = batch * 7**a + translation by visiting the blocks backwards.
    for j in reversed(range(m)):
        batch, label = divmod(index, len(seed)**2)
        x, y = divmod(label, len(seed))
        f = seed[x]+seed[y]
        if j >= m-h:
            pos = n+10*(j-m+h)
            shift = [(inputs[pos+i]-f[i]) % 7 for i in range(10)]
        else:
            pos = 5*(k+j)
            shift = [(inputs[pos+i]-f[i+5*mask[pos+i]]) % 7 for i in range(5)]
            for i, a in enumerate(shift):
                pairs[pos+i] = ((f[i]+a) % 7, (f[i+5]+a) % 7)
        index = batch
        for a in shift:
            index = 7*index+a
    assert index < 7**k
    base = [x for x in product(range(7), repeat=5) if syndrome(x) == (0, 0)]
    # Two pairs and fifth letter identify each initial five-site word.
    lookup = {(a, b, x[a], x[2+b], x[4]): x for x in base
              for a, b in product(range(2), repeat=2)}
    for pos in range(0, 5*k, 5):
        index, total = divmod(index, 7)
        selected = inputs[pos+4]
        fifths = (selected, (total-selected) % 7)
        if mask[pos+4]:
            fifths = fifths[::-1]
        pairs[pos+4] = fifths
        for j, v in zip((pos, pos+2), fifths):
            x = lookup[mask[j], mask[j+1], inputs[j], inputs[j+1], v]
            pairs[j:j+2] = x[:2], x[2:4]
    return tuple(pairs), tuple(singles)


def replay():
    import json
    from pathlib import Path
    from random import Random
    from itertools import combinations

    path = Path(__file__).resolve().parents[4]/"external/c7_proof_bundle/certificates/witness_k5_367.json"
    seed = json.loads(path.read_text())["words"]
    assert len(seed) == 367 and all(len(x) == 5 and set(x) <= set(range(7)) for x in seed)
    assert all(any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y))
               for x, y in combinations(seed, 2))
    k, m = 7, 1000
    h, degree = schedule(5, len(seed)**2, k, m)
    n = 5*(k+m-h)
    assert (n, 10*h) == (3970, 2130)
    rng = Random(257)
    data = [rng.randrange(7) for _ in range(n+10*h)]
    for index in (0, degree-1):
        pairs, singles = encode(seed, k, m, h, [0]*n, data, index)
        assert [a for a, b in pairs]+list(singles) == data
        for mask in ([1]*n, [i % 2 for i in range(n)], [rng.randrange(2) for _ in range(n)]):
            reading = [p[i] for p, i in zip(pairs, mask)]+list(singles)
            assert encode(seed, k, m, h, mask, reading, index) == (pairs, singles)
    print("6100 input letters, 10070 physical letters. Transversal replays passed.")


replay()
