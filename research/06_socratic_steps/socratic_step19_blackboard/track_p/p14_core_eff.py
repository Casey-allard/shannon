"""Per-pattern-size efficiency of an order-isomorphic family: K_s = family words of length s with no N, weighted
with Q-weights (B=37); W(m) = sum_s C(m,s) w(K_s) 322^(m-s).  Prints w(K_s), w(K_s)^(1/s), e_s = w(K_s)/a_s."""
import sys, json, math, itertools
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from zmlib import A
WQd = {"B": 37, "A": 19, "V": 8, "H": 8, "D": 26}
with open(sys.argv[1]) as fh:
    fam = json.load(fh)["chosen"]
smax = int(sys.argv[2])
for s in range(1, smax + 1):
    tot = 0
    for light, marks in fam:
        t = len(light)
        if t > s:
            continue
        # only B-gaps may be nonempty (N not allowed)
        bg = [k for k in range(t + 1) if marks[k] == "B"]
        lw = math.prod(WQd[c] for c in light)
        nb = s - t
        if not bg:
            cnt = 1 if nb == 0 else 0
        else:
            cnt = math.comb(nb + len(bg) - 1, len(bg) - 1)
        tot += lw * cnt * 37 ** nb
    print(f"s={s} w(K_s)={tot} root={tot ** (1 / s):.5f} e_s={tot / A[s]:.6f}")
