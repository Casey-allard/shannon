"""Exact PP identity test on random weights: alpha_w(H^m) == Z_m := sum_S alpha_w(Q^|S|) n^(m-|S|)
for H = C5(B,A,V,H,D) + pendant N on B, w_B = q_B + n.  m = 2, 3.  ('<=' is proved.)"""
import sys, math, random
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/port_capacity")
from p4_pendant_test import awpow
QE = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]
HE = QE + [(0, 5)]
random.seed(int(sys.argv[1])); T = int(sys.argv[2]); mp = int(sys.argv[3])
fails = 0
for t in range(T):
    q = [random.randint(1, 6) for _ in range(5)]
    if len(sys.argv) > 4 and sys.argv[4] == "bdom": q[0] = max(q) + random.randint(0, 6); n = 0
    n = random.choice([1, 2, 3, 5, 8, 20, 50]) if not (len(sys.argv) > 4 and sys.argv[4] == "bdom") else random.choice([q[0], 2 * q[0], 5 * q[0], 10 * q[0]])
    aQ = [1] + [awpow(5, QE, q, j, 60)[0] for j in range(1, mp + 1)]
    Z = sum(math.comb(mp, j) * aQ[j] * n ** (mp - j) for j in range(mp + 1))
    v, ub, st = awpow(6, HE, q + [0][:0] if False else [q[0] + n] + q[1:] + [n], mp, 60)
    tag = "OK" if v == Z else "FAIL"
    if v != Z: fails += 1
    print(f"{tag} q={q} n={n} m={mp}: alpha_w(H^m)={v} [{st}] Z_m={Z}", flush=True)
print("fails", fails, "of", T)
