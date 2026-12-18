"""Evaluate a marked-skeleton family (valid for all m) on (i) H_6 weights (B359,N322) and (ii) the G_678 port
channel R (B=h 327, N=u 290, same pentagon letters) combined with the 32 isolated atom by the exact types sum
alpha(G710^m) >= sum_k C(m,k) 32^(m-k) W_R(k).  Prints per-coordinate (5-dim) rates."""
import sys, json, math
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import TARGET
from zmlib import Z
def fam_w(fam, m, w):
    tot = 0
    for light, marks in fam:
        t = len(light)
        if t > m: continue
        poly = [1] + [0] * (m - t)
        for g in marks:
            wk = w[g]; new = [0] * (m - t + 1)
            for i, c in enumerate(poly):
                if c:
                    p = c
                    for k in range(i, m - t + 1):
                        new[k] += p; p *= wk
            poly = new
        tot += math.prod(w[c] for c in light) * poly[m - t]
    return tot
WH = {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322}
WR = {"B": 327, "A": 19, "V": 8, "H": 8, "D": 26, "N": 290}
if __name__ == "__main__":
  with open(sys.argv[1]) as fh:
    fam = json.load(fh)["chosen"]
  ms = [int(a) for a in sys.argv[2].split(",")]
  WRk = {}
  for m in ms:
    WHm = fam_w(fam, m, WH)
    for k in range(m + 1):
        if k not in WRk: WRk[k] = fam_w(fam, k, WR)
    T = sum(math.comb(m, k) * 32 ** (m - k) * WRk[k] for k in range(m + 1))
    print(f"m={m}: H6 rate {math.exp(math.log(WHm)/m):.6f} (W/Z {WHm/Z(m):.6f}) | R+32 types rate {math.exp(math.log(T)/m):.6f}"
          f" | target {TARGET}")
