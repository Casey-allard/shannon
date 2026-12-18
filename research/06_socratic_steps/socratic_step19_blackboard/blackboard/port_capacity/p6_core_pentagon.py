"""Pendant-peeling (PP) reduction of baseR5's H_6 (B,N,A,D,H,V)=(359,322,19,26,8,8):
peel N (322) off B -> core pentagon Q = C5(B,A,V,H,D) weights (37,19,8,8,26).
PP prediction: alpha_w(H6^m) == sum_j C(m,j) alpha_w(Q^j) 322^(m-j). Check vs Stage-36 exact values
(134,753 at m=2; 49,496,015 at m=3) and report alpha_w(Q^m)^(1/m) vs target 45.5485 (= 367.5485-322)."""
import sys, math
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/port_capacity")
from p4_pendant_test import awpow, theta_w
QE = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]       # order B, A, V, H, D
wQ = [37, 19, 8, 8, 26]
print("theta_w(Q) =", theta_w(5, QE, wQ), " alpha_w(Q) = 45; target 45.5485 (C23 via PP)")
H6E = [(0, 2), (2, 5), (5, 4), (4, 3), (3, 0), (0, 1)]   # B=0 N=1 A=2 D=3 H=4 V=5
wH = [359, 322, 19, 26, 8, 8]
aQ = [1]
for m in range(1, int(sys.argv[1]) + 1):
    v, ub, st = awpow(5, QE, wQ, m, int(sys.argv[2])); aQ.append(v)
    pred = sum(math.comb(m, j) * aQ[j] * 322 ** (m - j) for j in range(m + 1))
    line = f"m={m}: alpha_w(Q^m)={v} [{st} ub {ub}] root={v**(1/m):.5f} | PP-pred alpha_w(H6^m)={pred} root={pred**(1/m):.5f}"
    if m <= 3:
        vH, uH, sH = awpow(6, H6E, wH, m, int(sys.argv[2])); line += f" | direct alpha_w(H6^m)={vH} [{sH}]"
    print(line, flush=True)
