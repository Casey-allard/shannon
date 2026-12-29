"""Cross-check the prefix and harmonic tests in WINDOW_LAWS and FIRST_MASK."""
from itertools import combinations, product
from math import cos, isclose, log, pi, prod, sqrt

u = .5 / cos(pi/7)
s = 1 + 2*u
a = s/2
phi = (1+sqrt(5))/2
K = {0: 1, 1: u, 6: u}
B = [sum(K.get(x, 0)*K.get((j-x) % 7, 0) for x in range(7))/s
     for j in range(7)]
J = [1, .1, -.6, 0, 0, -.6, .1]
assert all(sum(v*cos(2*pi*i*j/7) for j, v in enumerate(J)) > -1e-12
           for i in range(7))
arcs = [[(x+j) % 7 for j in range(k)] for x in range(7) for k in range(1, 5)]
for left, right in product(arcs, repeat=2):
    assert len({(left.index(i)-right.index(i)) % 2 for i in set(left)&set(right)}) <= 1
for x, y in combinations(range(7), 2):
    assert any(x in arc and y in arc for arc in arcs)


def brute(n):
    # Directly condition on one center. Average over independent prefix and
    # retention coins by counting the required coin outcomes for each pair.
    words = {}
    for x in product((-1, 0, 1), repeat=n):
        colors = {x[:i]: v % 2 for i, v in enumerate(x)}
        words[x] = (colors, prod(K[v % 7] for v in x))
    mass = score = 0
    for x, (f, k) in words.items():
        for y, (g, l) in words.items():
            if any(f[i] != g[i] for i in f.keys() & g.keys()):
                continue
            weight = k*l * 2**(-len(f | g)) * (.5*a**-n)**(1 + (x != y))
            mass += weight
            score += weight * sum(J[i-j]/B[i-j] for i, j in zip(x, y))
    return mass/.5, score/mass


def formula(n):
    beta, _, gamma = B[:3]
    parts = [.5*(u/a)**2*(beta/a)**h for h in range(n)]
    mass = beta**n + sum(parts)
    score = n*beta**(n-1) + sum(p*(h/beta - .6/gamma) for h, p in enumerate(parts))
    return mass, score/mass


for n in range(1, 6):
    assert all(isclose(x, y, abs_tol=1e-9) for x, y in zip(brute(n), formula(n)))
print('Interval intersections and direct triple-box pair sums agree through n=5.')
assert formula(1000)[1] < -.6
print('Relative mass, signed score at length 1000:', formula(1000))
# For each deterministic guess table check a charge certificate. An input
# outside S costs at least 1/s, a nonisolated member costs at least u/s.
for table in product((0, 1), repeat=7):
    for x in range(7):
        cost = sum(v for j, v in K.items() if table[(x+j) % 7] != int(j != 0))
        if table[x]:
            assert cost >= 1
        elif not (table[x-1] and table[(x+1) % 7]):
            assert cost >= .5
t = 2*u/s
delta = .004*s
upper = (1-delta)*t*log(phi) - delta*log(delta) - (1-delta)*log(1-delta) + delta*log(3)
assert upper < .3090 < .3097 < -t*log(u)
print('Prefix test, entropy ceiling and floor:', upper, -t*log(u))

# Verify the localized Gram matrix from translated difference filters
# directly in pitch space, without diagonalizing it.
q = cos(pi/7)
D = 1/(q*(1+q)*(q+cos(2*pi/7))*(q+cos(4*pi/7)))
def diff(v):
    return [v[(i+1) % 7]-v[i] for i in range(7)]


k = [K.get(i, 0) for i in range(7)]
filters = [(1/s, k), (q*q*D*(2*q-1.5)/2, diff(k)), (q*q*D/4, diff(diff(k)))]
for i in range(7):
    value = sum(weight*sum(row[j]*row[j-i] for j in range(7))
                for weight, row in filters)
    assert isclose(value, k[i], abs_tol=1e-13)
for triple in combinations(range(7), 3):
    assert any(all((i-j) % 7 < 5 for i in triple) for j in range(7))
print('Five-note Gram decomposition and all 35 triples checked.')
