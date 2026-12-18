"""11_r2_scalar_profile_fix.py -- re-optimise the (1-dim E) scalar profile bound properly.

Spectral_architect R2 flagged: y = .5 e_(V2,V3) + .5 e_(V3,V3)+ gives lambda=0.75,
D_eff=10.6667, bound 18.048229 < my Nelder-Mead 21.975837.
Here: verify that point; scan lambda with a convex QP min sum y^2/D s.t. P^T y >= lam*y,
sum y = 1, y >= 0; report best bound; also compare with geometry_fourier's claimed confirmation.
"""
import numpy as np, json
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
d = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
P = np.array(d["P"]); D = np.array(d["D"], float); om = d["om"]
s = 0.3887395330
print("om:", om); print("D:", D)

def bound_from_y(y):
    y = np.asarray(y, float); y = y / y.sum()
    S = P.T @ y
    lam = min(S[i] / y[i] for i in range(len(y)) if y[i] > 1e-15)
    Deff = 1.0 / float(np.sum(y ** 2 / D))
    return (1 - s) / (lam - s) * Deff, lam, Deff

y_sc = np.zeros(10); y_sc[5] = 0.5; y_sc[9] = 0.5
print("spectral_architect witness:", bound_from_y(y_sc))

# Perron (w=sqrt D) and old NM point
y_per = np.sqrt(D) / np.sqrt(D).sum()
print("perron:", bound_from_y(y_per))
# verify old NM result 21.9758 (concentrated y9)
y9 = np.zeros(10); y9[9] = 1.0
print("single (V3,V3)+:", bound_from_y(y9))

# ---- lambda-scan QP: min sum y^2/D s.t. P^T y >= lam y, sum y=1, y>=0 -------------
try:
    import cvxpy as cp
    best = (1e9, None)
    for lam in np.linspace(0.40, 0.999, 120):
        y = cp.Variable(10, nonneg=True)
        cons = [P.T @ y >= lam * y, cp.sum(y) == 1]
        prob = cp.Problem(cp.Minimize(cp.sum_squares(y / np.sqrt(D))), cons)
        try:
            prob.solve(solver=cp.CLARABEL)
        except Exception:
            prob.solve()
        if prob.value is not None and prob.status in ("optimal", "optimal_inaccurate"):
            Deff = 1.0 / prob.value
            B = (1 - s) / (lam - s) * Deff
            if B < best[0]:
                best = (B, lam, np.array(y.value), Deff)
    print("QP-scan best bound:", best[0], "lam", best[1], "Deff", best[3])
    print("y*:", np.round(best[2], 6).tolist())
    out = {"spectral_architect_point": bound_from_y(y_sc), "qp_best": float(best[0]),
           "qp_lam": float(best[1]), "qp_y": best[2].tolist()}
    json.dump(out, open(HERE + "/r2_scalar_profile_fix.json", "w"), indent=1)
except Exception as e:
    print("cvxpy failed:", repr(e))
    out = {"spectral_architect_point": bound_from_y(y_sc)}
    json.dump(out, open(HERE + "/r2_scalar_profile_fix.json", "w"), indent=1)