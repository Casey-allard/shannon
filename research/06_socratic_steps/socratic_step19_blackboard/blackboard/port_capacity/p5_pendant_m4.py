"""Pendant identity test at m=4: is alpha_w(H6^m) == alpha((P_d ⊔ Kbar_u)^m) := sum_j C(m,j) alpha_w(P_d^j) u^(m-j),
u = M-1-d?  (Verified exactly at m=2,3 for d=1, M=3,4,6,10.)  Here d=1 (P_1 = C_5) and d=2."""
import sys, math
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/port_capacity")
from p4_pendant_test import awpow
H6E = [(0, 2), (2, 5), (5, 4), (4, 3), (3, 0), (0, 1)]
P5E = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]
d, mp, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
aP = [1] + [awpow(5, P5E, [d, 1, 1, 1, d], j, 120)[0] for j in range(1, mp + 1)]
print("alpha_w(P_d^j), j=0..m:", aP, flush=True)
for M in [int(a) for a in sys.argv[4:]]:
    u = M - 1 - d
    pred = sum(math.comb(mp, j) * aP[j] * u ** (mp - j) for j in range(mp + 1))
    v, ub, st = awpow(6, H6E, [M - 1, M - 1 - d, 1, d, 1, 1], mp, tl)
    print(f"d={d} M={M} m={mp}: H6 alpha_w={v} [{st}, ub {ub}]  disjoint-union prediction={pred}  M^m={M**mp}", flush=True)
