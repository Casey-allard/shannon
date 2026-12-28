"""Rational checks for the success ranks, occupancy bounds and conjugate."""
from fractions import Fraction as Q
from itertools import product
from terminal import ln

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(x):
    return x**3-2*x**2-x+1


lo, hi = Q("0.5549581"), Q("0.5549582")
assert cubic(-1) < 0 < cubic(0)
assert cubic(lo) > 0 > cubic(hi)
assert cubic(2) < 0 < cubic(3)
assert cubic(1) != 0  # together with -1, rules out any rational root
a, b = (1-hi)**2, (1-lo)**2
c, d = (1-b)**2, (1-a)**2
assert hi**3 < a < b < lo**2
assert hi < c < d < 1

cap = Q(".59")
lower = -(1-b)*ln(1-a, True)/b
upper = ((1-c)*cap/(1-cap)+(d-cap))/c
assert cap < c < d < 1-(1-cap)**2
assert lower > Q(".893") and upper < Q(".882")
assert (lower-upper)/(1-upper) > Q(".09")


def polynomial_mul(left, right):
    # Multiply modulo x^3 = 2*x^2 + x - 1.
    out = [0]*5
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i+j] += x*y
    for j in (4, 3):
        out[j-1] += 2*out[j]
        out[j-2] += out[j]
        out[j-3] -= out[j]
    return tuple(out[:3])


h = (0, 2, -1)
sq = polynomial_mul(h, h)
failure = (1-sq[0], -sq[1], -sq[2])
assert polynomial_mul((0, 1, 0), failure) == (1, -2, 1)
assert h == (0, 2, -1)  # class 2 failure is x(2-x), negative on (-1,0)


def gate_check():
    # On a marked top pattern, if alternatives exist some rank rises.
    options = []
    for b in (1, 2):
        for truth in product((0,1),repeat=2**b):
            options.append((b,truth))
    for l, r in product(options,repeat=2):
        def rank(gate, x):
            b, truth = gate
            return (1+b-x.bit_count())*truth[x]
        i, j = 2**l[0]-1, 2**r[0]-1
        old = rank(l,i)+rank(r,j)
        if old and max(rank(l,x)+rank(r,y)
                       for x in range(i+1) for y in range(j+1)) == old:
            assert not any(l[1][:i]) and not any(r[1][:j])


gate_check()
print("PASS: success gaps, occupancy >9%, cubic conjugation and two-gate rank transitions")


def slot_check():
    # Seven slots A,B,1,...,5. Replay all patterns and reduce probabilities.
    maximal = [set(s) for s in ("1234","125","135","45")]
    def fires(w):
        return any(w <= m for m in maximal)
    levels = [0]*6
    minimal = set()
    prob = (0,0,0)
    for mask in product((0,1),repeat=7):
        w = {key for key,bit in zip("AB12345",mask) if bit}
        if fires(w):
            levels[len(w)] += 1
            term = (1,0,0)
            for bit in mask[2:]:
                term = polynomial_mul(term, (0,1,0) if bit else (1,-1,0))
            prob = tuple(x+y for x,y in zip(prob,term))
        elif all(fires(w-{key}) for key in w):
            minimal.add("".join(sorted(w)))
    assert levels == [1,5,10,6,1,0]
    assert minimal == {"A","B","145","235","245","345"}
    assert prob == sq
    assert 1-c < lo and hi**2 < 1-d
    # Uniform nonzero conditional on silence gives mark probability u.
    assert polynomial_mul((0,1,0),polynomial_mul((1,1,0),(3,-1,0))) == (1,2,0)


slot_check()
print("PASS: G25 minimal violations, class 3 downset, mark rate and certificate thresholds")
