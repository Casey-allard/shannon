"""Port-domain and row-budget inequalities for G79."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("assertions required")

J = (-1, 0, 1)
forms = [(2, 2), (2, 5), (3, 1), (3, 6), (1, 3)]
images = [[(a*(v+w)+b*(u+v-w)) % 7 for a,b in forms]
          for u,v,w in product(J, repeat=3)]
for i in range(5):
    domain = [x for x in images if x[i] in (0, 1, 6)]
    assert len(domain) >= 9
    for j in range(5):
        if i != j:
            assert {(x[j]+c) % 7 for x in domain for c in J} == set(range(7))

# Units of 1/24, columns in port order.
R, U, V, S, W = [(8, 8, *last) for last in
                 [(12,12,6), (12,9,9), (6,9,9), (6,12,12), (6,12,12)]]
assert max(map(sum, (R,U,V,S,W))) == 46
assert all(sum(row)==24 for row in [
    (8,8,8), (R[2],R[3]), (U[2],R[4],R[4]), (U[3],U[4],V[2]),
    (U[3],U[4],S[2]), (W[2],V[3],V[4]), (S[3],S[4]), (W[3],W[4])])
assert 2/(2-F(46,24)) == 24
print("20 ordered port pairs cover all residues. Board budget 23/12.")

# Any two residual signed row requirements with arbitrary other terms.
for i in range(5):
    for j in range(i):
        for a,b in product(range(7), repeat=2):
            assert any((x[i]-a)%7 in (0,1,6) and (x[j]-b)%7 in (0,1,6)
                       for x in images)
assert F(31,16)/(F(31,16)-F(46,24)) == 93
print("All two-port translates feasible, closure multiplier 93.")
