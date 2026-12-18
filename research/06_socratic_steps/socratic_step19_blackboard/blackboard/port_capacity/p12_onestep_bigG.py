"""One-step lemma alpha_w(G x H) = alpha_w(G x Q) + n alpha_w(G): which hypothesis matters?
regime 'AD' : q_B >= q_A, q_D only (V,H free), n random 1..8
regime 'small_n': q_B >= all others, but n in 1..q_B-1
regime 'all' : q_B >= all, n >= q_B  (B-dominant), larger G (up to 7 vertices)"""
import random, sys
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/port_capacity")
from p7_onestep_lemma import mwis, strong, QE, HE, mk
random.seed(int(sys.argv[2])); reg = sys.argv[1]; bad = 0
for t in range(int(sys.argv[3])):
    q = [random.randint(1, 9) for _ in range(5)]
    if reg == "AD": q[0] = max(q[1], q[4]) + random.randint(0, 2); n = random.randint(1, 8)
    elif reg == "VH": q[0] = max(q[2], q[3]) + random.randint(0, 2); n = random.randint(max(1, q[0]), 3 * q[0] + 1)
    elif reg == "free": n = random.randint(1, 9)
    elif reg == "small_n": q[0] = max(q) + random.randint(1, 3); n = random.randint(1, q[0] - 1)
    else: q[0] = max(q) + random.randint(0, 3); n = random.randint(q[0], 3 * q[0])
    gv = random.randint(6, 10); p = random.random()
    GE = {(i, j) for i in range(gv) for j in range(i + 1, gv) if random.random() < p}
    Gw = [random.randint(1, 9) for _ in range(gv)]
    if random.random() < 0.3: gv, GE, Gw = 5, QE, [random.randint(1, 5) for _ in range(5)]
    aG = mwis(gv, Gw, mk(GE))
    lhs = strong(gv, Gw, mk(GE), 6, [q[0] + n] + q[1:] + [n], mk(HE)); rhs = strong(gv, Gw, mk(GE), 5, q, mk(QE)) + n * aG
    if lhs != rhs: bad += 1; print("MISMATCH", reg, q, n, gv, sorted(GE), Gw, lhs, rhs, flush=True)
print(reg, "mismatches:", bad)
