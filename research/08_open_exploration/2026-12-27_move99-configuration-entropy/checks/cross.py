"""Integer certificate for two classes of five-letter blocks, and the G30 control."""
from fractions import Fraction as F
from math import prod

from contact_control import ambiguity, code, ln, lower

if not __debug__:
    raise RuntimeError("Run without -O")


def gaps(x, y):
    return [min((a-b) % 7, (b-a) % 7) for a, b in zip(x, y, strict=True)]


def cross(shift):
    edges = []
    for a, x in enumerate(code):
        for b, y in enumerate(code):
            ds = gaps(x, y)
            assert (a == b) == (max(ds) < 2)
            ds = gaps(x, [s+t for s, t in zip(shift, y, strict=True)])
            if 3 in ds:
                continue
            i, j = ds.count(1), ds.count(2)
            m = 6934**i*1942**j*10000**(5-i-j)
            edges.append((a, b, i, j, m))
    l = [1]*len(code)
    for _ in range(2):
        r = [0]*len(code)
        for a, b, _, _, m in edges:
            r[b] += l[a]*m
        l = [0]*len(code)
        for a, b, _, _, m in edges:
            l[a] += r[b]*m
    assert min(l+r) > 0
    total = ones = twos = 0
    for a, b, i, j, m in edges:
        weight = l[a]*m*r[b]
        total += weight
        ones += weight*i
        twos += weight*j
    I, J = F(ones, 5*total), F(twos, 5*total)
    norm2 = prod(sum(x*x for x in vec) for vec in (l, r))
    ratio2 = F(total**2, 10000**10*norm2)
    value = lower(ratio2)/10 + I*lower(F(7230, 6934)) + J*lower(F(1850, 1942))
    return I, J, value


def bounds():
    q, r = F(".9009688679"), F(".9009688680")
    def cubic(x):
        return 8*x**3-4*x**2-4*x+1
    assert cubic(q) < 0 < cubic(r)
    u, v = 1/(2*r), 1/(2*q)
    t, T = u*u/(1+2*v), v*v/(1+2*u)
    a, A = (1+2*u*u)/(1+2*v), (1+2*v*v)/(1+2*u)
    c, C = 2*u/(1+2*v), 2*v/(1+2*u)
    d, D = 4*q-2, 4*r-2
    h, H = t*(d-2*(1-q)*A/c), T*(D-2*(1-r)*a/C)
    unshifted, shifted = cross([0]*5), cross([1, 1, 0, 1, -1])
    i, j, value = [(37*x+63*y)/100 for x, y in zip(unshifted, shifted, strict=True)]
    assert F(".498") < i < F(".4995")
    assert -F(".00005") < j+h*i-D*T <= j+H*i-d*t < F(".00005")
    assert value > F(".27144")
    print("PASS cross construction", float(i), float(j), float(value))
    lo_i, hi_i = 2*c/(1+2*v), 2*C/(1+2*u)
    lo_j, hi_j = 2*t/(1+2*v), 2*T/(1+2*u)
    assert hi_i < F(".499") and lo_j > F(".138")
    entropy = -(1-lo_i-lo_j)*ln(A, True)-lo_i*ln(C, True)-lo_j*ln(T, True)
    assert entropy > F(".68339")
    exponent = entropy+hi_i*lower(F(".723"))+hi_j*lower(F(".185"))
    assert exponent > F(".28818")
    print("Ambient exponents", float(entropy), float(exponent))


def g30():
    B = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2),
         (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    assert len(set(B)) == 10
    for mask, z in enumerate([F(".27"), F(".25"), F(".5")], start=1):
        ones = twos = entropy = 0
        for x in B:
            row = []
            for y in B:
                ds = gaps(x, y)
                assert x == y or max(ds) >= 2
                if 3 in ds or any(d == 2 and not mask & (1 << k)
                                  for k, d in enumerate(ds)):
                    continue
                row.append((ds.count(1), ds.count(2)))
            mass = sum(z**j for i, j in row)
            for i, j in row:
                p = z**j/mass
                ones += i*p
                twos += j*p
                entropy += p*lower(1/p)
        k = 10*mask.bit_count()
        assert ones/k > F(".24") and F(".34") < twos/k < F(".36")
        assert entropy/k > F(".81") > ln(F("2.18"), True)
    ambiguity(B, 7, False)
    print("PASS G30 smaller product, averaged over centers per mask")


if __name__ == "__main__":
    bounds()
    g30()
