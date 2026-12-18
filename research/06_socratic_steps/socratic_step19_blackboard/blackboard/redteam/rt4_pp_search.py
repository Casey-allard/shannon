"""rt4: hunt finite-m PP failures alpha_w(H^m) < Z_m in the B-heaviest regime
(q_B > every other q, n >= q_B), m = 2 and m = 3. Exact HiGHS; failures re-solved by CP-SAT."""
import sys, math, random, time
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
M2 = int(sys.argv[2]) if len(sys.argv) > 2 else 400
M3 = int(sys.argv[3]) if len(sys.argv) > 3 else 60
def inst():
    qb = random.randint(2, 40); rest = [random.randint(1, qb - 1) for _ in range(4)]
    n = random.randint(qb, 8 * qb)
    return [qb] + rest, n
cache = {}
def aQ(q, m):
    key = (tuple(q), m)
    if key not in cache:
        cache[key] = alpha_w_highs(5, QE, q, m)[0]
    return cache[key]
fails = []
t0 = time.time()
for t in range(M2):
    q, n = inst(); a = [1, aQ(q, 1), aQ(q, 2)]
    v = alpha_w_highs(6, HE, H_weights(q, n), 2)[0]
    if v != Z(2, a, n):
        v2 = alpha_w_cpsat(6, HE, H_weights(q, n), 2, 60)
        fails.append((2, q, n, v, Z(2, a, n), v2[0], v2[2])); print("m=2 FAIL", fails[-1], flush=True)
print(f"m=2: {M2} B-heaviest instances, {sum(f[0]==2 for f in fails)} failures ({time.time()-t0:.0f}s)", flush=True)
t0 = time.time()
for t in range(M3):
    q, n = inst(); a = [1, aQ(q, 1), aQ(q, 2), aQ(q, 3)]
    v = alpha_w_highs(6, HE, H_weights(q, n), 3)[0]
    if v != Z(3, a, n):
        v2 = alpha_w_cpsat(6, HE, H_weights(q, n), 3, 120)
        fails.append((3, q, n, v, Z(3, a, n), v2[0], v2[2])); print("m=3 FAIL", fails[-1], flush=True)
print(f"m=3: {M3} B-heaviest instances, {sum(f[0]==3 for f in fails)} failures ({time.time()-t0:.0f}s)")
