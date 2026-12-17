#!/usr/bin/env python3
"""Phase-0 information-theory seat: entropy-gap probe for Theta(C7).
Computes Delta_n(s) = (H(p*_n(s)) + log m_n(s))/n on the exact n=1,2 minimisers
and the n=3 candidate p3_best (from Step-23 probabilist), plus:
  - the exact Gibbs identity H(Y|X)=n(Delta_n - Lambda_n log s),
  - a random-distribution test of the entropy-energy inequality H(p)+log p^T W_s^{oT n}p >= 0,
  - the chromatic-entropy numbers H_chi(C7,U) and log(7/theta).
CPU only, no writes outside this directory.
"""
import json, math
import numpy as np

u1 = 1/(2*math.cos(math.pi/7))
th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A = np.zeros((7,7))
for i in range(7):
    A[i,(i+1)%7] = 1; A[i,(i-1)%7] = 1
def W(s): return np.eye(7) + s*A
def ent(p):
    q = p[p>0]
    return float(-(q*np.log(q)).sum())

def kr(Wv, n):
    M = np.array([[1.0]])
    for _ in range(n): M = np.kron(M, Wv)
    return M

p1 = np.load("q1_p1.npy"); p2 = np.load("p2star.npy"); p3 = np.load("p3_best.npy")
out = {"u1": u1, "theta": th, "theta_pow": {str(n): th**n for n in (1,2,3)},
       "entropy_gap": {}, "entropy_energy": {}, "chromatic_entropy": {}}

for name, p, n in [("p1", p1, 1), ("p2", p2, 2), ("p3best", p3, 3)]:
    row = {}
    for s in [u1, 0.58, 0.60, 0.70, 1.0]:
        Wn = kr(W(s), n)
        m = float(p @ Wn @ p)
        H = ent(p)
        # Lambda via finite difference (same as s*d/ds log m for a scaling family
        # W_s=t I + s A; here we use the direct derivative for the (1+s)-family only
        # by numerical central difference to stay definition-exact).
        eps = 1e-6
        dm = (float(p @ kr(W(s+eps), n) @ p) - float(p @ kr(W(s-eps), n) @ p))/(2*eps)
        lam = s*dm/m/n
        D = (H + math.log(m))/n
        row[str(round(s,6))] = {"m": m, "H": H, "Delta": D, "Lambda": lam,
                                "HYX_identity": n*(D - lam*math.log(s)), "H_over_n": H/n}
    out["entropy_gap"][name] = row

# entropy-energy inequality test on random distributions
rng = np.random.default_rng(20261216)
for s in [u1, 0.60]:
    Wn = kr(W(s), 2)
    worst = 1e9; bestH = 0.0
    for trial in range(600):
        a = [0.05, 0.3, 1.0, 5.0][trial % 4]
        p = rng.dirichlet(np.ones(49)*a)
        v = ent(p) + math.log(float(p @ Wn @ p))
        if v < worst: worst, bestH = v, ent(p)
        # sparse supports
        k = 2 + (trial % 8)
        idx = rng.choice(49, size=k, replace=False)
        q = np.zeros(49); q[idx] = rng.dirichlet(np.ones(k)); q = q/q.sum()
        v = ent(q) + math.log(float(q @ Wn @ q))
        if v < worst: worst, bestH = v, ent(q)
    out["entropy_energy"][str(round(s,6))] = {"min_random": worst, "H_at_min": bestH,
                                               "n_trials": 600, "n": 2}

# chromatic entropy C7 (uniform): H_chi = min over proper colorings of H(colour dist);
# attained by a (3,2,2) colouring: class sizes 3,2,2
q = np.array([3,2,2])/7.0
Hchi = ent(q)
out["chromatic_entropy"] = {"H_chi_C7_U": Hchi, "log7_minus_logtheta": math.log(7/th),
                             "Hchi_minus_logR": Hchi - math.log(7/th),
                             "log_chromatic_number": math.log(3),
                             "frac_chromatic": 7/3,
                             "Witsenhausen_rate_bound": 7/th}
# entropy-energy n=1 proof check
for s in [u1, 1.0]:
    Ws = W(s); worst = 1e9
    for trial in range(20000):
        p = rng.dirichlet(np.ones(7)*[0.05,0.3,1,5][trial%4])
        v = ent(p) + math.log(float(p @ Ws @ p))
        worst = min(worst, v)
    out["entropy_energy"].setdefault("n1_"+str(round(s,4)), {})["min_random"] = worst

with open("entropy_gap_results.json","w") as f:
    json.dump(out, f, indent=1)
print(json.dumps({k: out[k] for k in ("theta","theta_pow","chromatic_entropy")}, indent=1))
for k,v in out["entropy_gap"].items():
    print(k, {s: round(d["Delta"],4) for s,d in v.items()}, {s: round(d["Lambda"],4) for s,d in v.items()})
print("entropy_energy", out["entropy_energy"])

