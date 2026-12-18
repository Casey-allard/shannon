"""rt10: deficit trajectory 1 - alpha_w(H^m)/Z_m, m=1..4, for the B-dominant failing instance
q=[23,13,7,6,16], n=25 (CP-SAT, product hints; status reported honestly)."""
import sys
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
q, n = [23, 13, 7, 6, 16], 25; wH = H_weights(q, n)
aQ = [1]; codesQ = {}
for m in (1, 2, 3):
    v, b, st, sel = alpha_w_highs(5, QE, q, m); aQ.append(v); codesQ[m] = sel
c2 = codesQ[2]; hintQ = [a + b for a in c2 for b in c2]
v4, ub4, st4, _ = alpha_w_cpsat(5, QE, q, 4, int(sys.argv[1]), hint=hintQ)
print(f"alpha_w(Q^4) = {v4} [{st4}, ub {ub4}]", flush=True)
for m in (1, 2, 3):
    v = alpha_w_highs(6, HE, wH, m)[0]; z = Z(m, aQ, n)
    print(f"m={m}: alpha_w(H^m)={v} Z_m={z} ratio={v/z:.7f}", flush=True)
H2 = alpha_w_highs(6, HE, wH, 2)[3]
h4, hub, hst, _ = alpha_w_cpsat(6, HE, wH, 4, int(sys.argv[1]), hint=[a + b for a in H2 for b in H2])
zlo, zhi = Z(4, aQ + [v4], n), Z(4, aQ + [ub4], n)
print(f"m=4: alpha_w(H^4) in [{h4}, {hub}] ({hst}); Z_4 in [{zlo}, {zhi}]; ratio in [{h4/zhi:.7f}, {hub/zlo:.7f}]")
