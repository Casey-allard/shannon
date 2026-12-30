"""Exact dual upper bound after removing any phase, and an 11-color comparison."""
from itertools import product

# (smaller residue, larger residue, signed change in row, entry in millionths)
# Rounding a numerical SDP dual suggests these numbers. No solver is needed.
DATA = [
    (0,1,0,6146529), (0,2,-1,3426126), (0,3,1,3238091),
    (0,3,-1,6231976), (0,4,1,5903159), (0,4,-1,3477764),
    (0,5,1,3398885), (1,2,0,6046947), (1,3,-1,3449800),
    (1,4,1,3315633), (1,4,-1,6302477), (1,5,1,5903159),
    (1,5,-1,3477764), (2,3,0,6139214), (2,4,-1,3449800),
    (2,5,1,3238091), (2,5,-1,6231976), (3,4,0,6046947),
    (3,5,-1,3426126), (4,5,0,6146529),
]
N = 42
A = [[11005100*(i == j)-10**6 for j in range(N)] for i in range(N)]
for r,s,d,v in DATA:
    assert 0 <= r < s < 6 and abs(d) <= 1 and (3*d+s-r)%7 in (0,1,6)
    for a in range(7):
        i,j = 7*r+a,7*s+(a+d)%7
        assert A[i][j] == A[j][i] == -10**6
        A[i][j] = A[j][i] = v-10**6

# Fraction-free Gaussian elimination. Pivots are leading principal minors.
prev = 1
for k in range(N):
    pivot = A[k][k]
    assert pivot > 0
    for i,j in product(range(k+1,N),repeat=2):
        A[i][j], remainder = divmod(pivot*A[i][j]-A[i][k]*A[k][j],prev)
        assert remainder == 0
    prev = pivot

# T=7c/(1+c), c=cos(pi/7). The cubic is increasing above 4/5.
from fractions import Fraction as F
c = F(900968,10**6)
assert 8*c**3-4*c**2-4*c+1 < 0
assert (7*c/(1+c))**2 > F(110051,10000) > 11
print("42 positive leading minors. Certified 11 < 11.0051 < T squared.")
