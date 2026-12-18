"""rt3: is theta pendant-additive (theta_w(H) = n + theta_w(Q)) for general weights?
If theta_w(H) < n + alpha_w(Q^2)^{1/2} for some instance, then Theta_w(H) < n + Theta_w(Q)
there: an UNCONDITIONAL counterexample to pendant additivity (PP-infinity as a general law)."""
import sys, math, random
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
def report(q, n, tag=""):
    wH = H_weights(q, n)
    tq = theta_w(5, QE, q); th = theta_w(6, HE, wH)
    a2 = alpha_w_highs(5, QE, q, 2)[0]
    gap = n + tq - th; lb = n + math.sqrt(a2)
    print(f"{tag} q={q} n={n}: theta(Q)={tq:.6f} theta(H)={th:.6f} n+theta(Q)-theta(H)={gap:.6f} "
          f"n+sqrt(aQ2)={lb:.6f} -> {'KILL: theta(H) < n+Theta(Q)' if th < lb - 1e-6 else 'ok'}")
    return th, lb
report([4, 4, 6, 6, 5], 20, "reported-failure")
report([37, 19, 8, 8, 26], 322, "baseR5")
random.seed(7); kills = 0
for t in range(300):
    q = [random.randint(1, 12) for _ in range(5)]; n = random.randint(1, 40)
    wH = H_weights(q, n)
    tq = theta_w(5, QE, q); th = theta_w(6, HE, wH)
    if n + tq - th > 1e-5:
        a2 = alpha_w_highs(5, QE, q, 2)[0]
        flag = th < n + math.sqrt(a2) - 1e-6; kills += flag
        print(f"non-additive q={q} n={n}: gap={n+tq-th:.5f} theta(H)={th:.5f} n+sqrt(aQ2)={n+math.sqrt(a2):.5f} {'KILL' if flag else ''}")
print("kills:", kills)
