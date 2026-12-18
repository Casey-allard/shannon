"""Best verified H_6^m weight per m from (a) marked-skeleton families (valid for all m) and (b) strong products of
those codes (W(a+b) >= W(a) W(b)).  usage: p16_best_per_m.py fam1.json [fam2.json ...]"""
import sys, json, math
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from p15_eval_family import fam_w, WH
from hlib import TARGET
from zmlib import Z
M = 64
best = {0: (1, "empty")}
for m in range(1, M + 1):
    cand = []
    for fn in sys.argv[1:]:
        with open(fn) as fh:
            fam = json.load(fh)["chosen"]
        cand.append((fam_w(fam, m, WH), f"{fn.split('/')[-1]}@{m}"))
    for a in range(1, m // 2 + 1):
        cand.append((best[a][0] * best[m - a][0], f"[{best[a][1]}]x[{best[m-a][1]}]"))
    best[m] = max(cand, key=lambda c: c[0])
out = {}
for m in [1, 2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64]:
    w, how = best[m]
    r = math.exp(math.log(w) / m)
    out[m] = {"W": str(w), "rate": r, "W_over_Z": w / Z(m), "W_over_target_m": math.exp(math.log(w) - m * math.log(TARGET)), "how": how}
    print(f"m={m} rate={r:.6f} W/Z={w/Z(m):.6f} W/target^m={out[m]['W_over_target_m']:.6f}  {how[:90]}")
with open("best_per_m.json", "w") as fh:
    json.dump(out, fh, indent=1)
