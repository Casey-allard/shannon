"""rt2: independent re-derivation of PP numbers on baseR5 and of the reported m=3 PP failure."""
import sys, math
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
q = [37, 19, 8, 8, 26]; n = 322; wH = H_weights(q, n)
for solver in ("CLARABEL", "SCS"):
    tq = theta_w(5, QE, q, solver); th = theta_w(6, HE, wH, solver)
    print(f"[{solver}] theta_w(Q)={tq:.7f} theta_w(H)={th:.7f} n+theta(Q)={n+tq:.7f}")
aQ = [1]
for m in (1, 2, 3):
    v, b, st, _ = alpha_w_highs(5, QE, q, m); aQ.append(v)
    v2, b2, st2, _ = alpha_w_cpsat(5, QE, q, m, 120)
    print(f"alpha_w(Q^{m}): HiGHS {v} (bound {b}, status {st}) | CP-SAT {v2} [{st2}, ub {b2}]")
for m in (1, 2, 3):
    v, b, st, _ = alpha_w_highs(6, HE, wH, m)
    v2, b2, st2, _ = alpha_w_cpsat(6, HE, wH, m, 300)
    print(f"alpha_w(H^{m}): HiGHS {v} (bound {b}) | CP-SAT {v2} [{st2}, ub {b2}] | Z_{m} = {Z(m, aQ, n)}")
# reported failure q=[4,4,6,6,5], n=20
q = [4, 4, 6, 6, 5]; n = 20; wH = H_weights(q, n); aQ = [1]
for m in (1, 2, 3):
    aQ.append(alpha_w_highs(5, QE, q, m)[0])
print("failure instance alpha_w(Q^j):", aQ)
for m in (2, 3):
    v, b, st, sel = alpha_w_highs(6, HE, wH, m)
    v2, b2, st2, _ = alpha_w_cpsat(6, HE, wH, m, 300)
    print(f"  alpha_w(H^{m}) HiGHS {v} bound {b} | CP-SAT {v2} [{st2}, ub {b2}] | Z_{m}={Z(m, aQ, n)}")
