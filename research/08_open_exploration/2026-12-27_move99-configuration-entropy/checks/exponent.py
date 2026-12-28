"""Exponent 7/4 on every heptagon square code, via exact Schur certificates."""
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def signatures():
    vertices = list(product(range(7), repeat=2))
    def separate(x, y):
        return any(2 <= (a-b) % 7 <= 5 for a, b in zip(x, y))
    nbr = [sum(1 << j for j, y in enumerate(vertices) if separate(x, y))
           for x in vertices]
    def cat(i):
        return 0 if not i else 1 if i in (1, 6) else 2
    weight = [1 << (4*(3*cat(a)+cat(b))) for a, b in vertices]
    # Hex digits count nine report-row types. A code has at most
    # three entries per row and at most four rows per type.
    # Hence no carry is possible.
    found = set()
    def visit(p, x, sig):
        if not p:
            if not x:
                found.add(sig)
            return
        u = ((p | x) & -(p | x)).bit_length()-1
        choices = p & ~nbr[u]
        while choices:
            bit = choices & -choices
            v = bit.bit_length()-1
            visit(p & nbr[v], x & nbr[v], sig+weight[v])
            p ^= bit
            x |= bit
            choices ^= bit
    visit((1 << 49)-1, 0, 0)
    return sorted(tuple((sig >> (4*i)) & 15 for i in range(9)) for sig in found)

# W below is rounded up entrywise. The integer weights represent
# (1-u,u) for noisy letters and exact deterministic rows.
B = 10**9
u_hi, v_hi = 554958133, 445041868
s_lo = 2317667200
bits = [(0, B), (v_hi, u_hi), (B, 0)]
rows = [tuple(i*j for i, j in product(a, b)) for a, b in product(bits, repeat=2)]
budget = [s_lo**2, B*s_lo, B*s_lo, B**2]


def certify(sig, t):
    # h_y=t_y^4. Round the fourth roots of (W h)_e up on a grid.
    total = [0]*4
    for row, count in zip(rows, sig):
        if count:
            value = sum(w*x**4 for w, x in zip(row, t))
            z = isqrt(isqrt(value*B**2))
            z += z**4 < value*B**2
            assert z**4 >= value*B**2
            for j, w in enumerate(row):
                total[j] += count*w*z**3
    return all(n <= q*x**3*B**3 for n, q, x in zip(total, budget, t))


def find(sig):
    h = [1.]*4
    for _ in range(80):
        t = [max(1, round(10**6*y**.25)) for y in h]
        if certify(sig, t):
            return True
        grad = [0.]*4
        for row, count in zip(rows, sig):
            if count:
                a = (sum(w*x for w, x in zip(row, h))/B**2)**.75
                for j, w in enumerate(row):
                    grad[j] += count*w*a/budget[j]
        h = [max(1.e-18, (y/max(grad))**(4/3)) for y in grad]
    return False


if __name__ == '__main__':
    # u^3-2u^2-u+1 decreases across [1/2, 3/5].
    def cubic(x):
        return x**3-2*x*x*B-x*B**2+B**3
    assert cubic(B-v_hi) > 0 > cubic(u_hi)
    assert 7*B**2 >= (B+s_lo)*(B+2*u_hi)
    sigs = signatures()
    fails = [sig for sig in sigs if not find(sig)]
    assert len(sigs) == 595 and max(map(sum, sigs)) == 10
    assert not fails, fails[:1]
    print("PASS: 595 square signatures at exponent 7/4")
