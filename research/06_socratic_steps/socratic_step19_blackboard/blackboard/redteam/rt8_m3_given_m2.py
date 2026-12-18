"""rt8: among instances where m=2 PP holds AND P1,P2 hold (baseR5's situation), does m=3 PP fail?
Exact HiGHS on Q^3, H^3; failures confirmed with CP-SAT. Also records q_B/max(other)."""
import sys, random
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
from rt7_m2_mechanism import best
rng = random.Random(int(sys.argv[2])); tested = fails = 0
while tested < int(sys.argv[1]):
    qb = rng.randint(3, 45); q = [qb] + [rng.randint(1, qb) for _ in range(4)]; n = rng.randint(qb, 12 * qb)
    aq = alpha_w_highs(5, QE, q, 1)[0]
    if len(sys.argv) > 3 and q[0] <= float(sys.argv[3]) * max(q[1:]): continue
    if q[0] + max(q[2], q[3]) != aq: continue
    a2 = best(q)
    if best(q, (0, 0)) != a2: continue
    if alpha_w_highs(6, HE, H_weights(q, n), 2)[0] != Z(2, [1, aq, a2], n): continue
    tested += 1
    a3 = alpha_w_highs(5, QE, q, 3)[0]; v = alpha_w_highs(6, HE, H_weights(q, n), 3)[0]
    z = Z(3, [1, aq, a2, a3], n)
    if v != z:
        c = alpha_w_cpsat(6, HE, H_weights(q, n), 3, 200)
        fails += 1; print(f"m=3 FAIL q={q} n={n} ratio={q[0]/max(q[1:]):.3f} alpha={v} (CP-SAT {c[0]} {c[2]}) Z3={z} deficit={z-v}", flush=True)
print(f"{tested} P1&P2&PP(2) instances: {fails} m=3 failures")
