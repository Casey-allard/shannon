"""11_affine_prediction.py -- Round 4: a sharp falsifiable consequence of mixed-LM affineness.

If f(theta)=log Theta_mix(theta) is affine, then f(theta)=log theta + theta*(log Theta - log theta),
so at theta=1/2: Theta_mix(1/2) = sqrt(theta*Theta) and hence
    Theta = Theta_mix(1/2)^2 / theta.
Lower bounds on Theta_mix(1/2) from the (2,1),(4,2),(6,3) cells (spectral_architect R3):
  roots r_d = Psi_{d,d/2}^{1/d} = 3.2121126, 3.2510340, 3.2723437.
Aitken Delta^2 extrapolation -> 3.298128 -> implied Theta = 3.278704.
Other theta cells give weaker implied lower bounds (listed). All <= Theta_lo (consistent).
"""
import math

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_LO = 3.2588407547461085

def root(v, d): return v ** (1.0 / d)

# theta = 1/2 diagonal: (d,k) = (2,1),(4,2),(6,3)
vals = [(2, 10.317667207394095), (4, 111.708451), (6, 1227.873077)]
r = [root(v, d) for d, v in vals]
x1, x2, x3 = r
ait = x3 - (x3 - x2) ** 2 / (x3 - 2 * x2 + x1)
print("theta=1/2 roots:", r)
print("Aitken:", ait)
print("implied Theta (affine) =", ait * ait / TH)
print("chord_lo at 1/2 (using Theta_lo) =", math.sqrt(TH * THETA_LO))

cells = {"1/4": (4, 116.162210), "1/3": (6, 1237.321265), "1/2": (6, 1227.873077),
         "2/3": (6, 1221.590781), "3/4": (4, 109.483018), "5/6": (6, 1202.260124)}
imp = {}
for key, (d, v) in cells.items():
    theta = eval(key) if "/" not in key else int(key.split("/")[0]) / int(key.split("/")[1])
    rr = root(v, d)
    b = (math.log(rr) - math.log(TH)) / theta
    imp[key] = math.exp(math.log(TH) + b)
    print("theta=%s root=%.6f  implied lower bound on Theta under affine = %.5f" % (key, rr, imp[key]))
print("max implied lower bound (non-extrapolated):", max(imp.values()), " vs Theta_lo", THETA_LO)
