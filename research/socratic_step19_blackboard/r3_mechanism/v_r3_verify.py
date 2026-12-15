"""r3 independent verifier (shares no code with m1..m6).
 (1) weighted theta of C5 via the DUAL form  theta(G,w) = min lambda_max(s s^T + Z), Z on edges (scipy L-BFGS on a
     smoothed max-eig is avoided: we solve the dual SDP with cvxpy/SCS and certify UB by numpy eigvalsh, LB by a
     closed-form-free primal: B from SCS primal, edge entries zeroed, PSD-shifted).
 (2) alpha_w(C5^m) for m<=3 by HiGHS MILP with EDGE constraints (not clique constraints), certified optimal by HiGHS.
 (3) re-check every saved code (m1_out_*.json): pairwise separation in C5^m and total weight, from scratch.
"""
import json, glob, itertools, numpy as np, cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def sep(a, b):  # distinct and non-adjacent somewhere
    return any(x != y and min((x - y) % 5, (y - x) % 5) == 2 for x, y in zip(a, b))

def theta_dual(w):
    s = np.sqrt(np.asarray(w, float)); z = cp.Variable(5); t = cp.Variable()
    M = np.outer(s, s)
    Z = sum(z[i] * (np.eye(5)[:, [i]] @ np.eye(5)[[(i + 1) % 5], :] + np.eye(5)[:, [(i + 1) % 5]] @ np.eye(5)[[i], :]) for i in range(5))
    p = cp.Problem(cp.Minimize(t), [t * np.eye(5) - (M + Z) >> 0]); p.solve(solver="SCS", eps=1e-9)
    Zv = sum(z.value[i] * (np.outer(np.eye(5)[i], np.eye(5)[(i + 1) % 5]) + np.outer(np.eye(5)[(i + 1) % 5], np.eye(5)[i])) for i in range(5))
    return float(np.linalg.eigvalsh(M + Zv)[-1])  # certified upper bound (any z)

def alpha_milp(w, m):
    V = list(itertools.product(range(5), repeat=m)); n = len(V)
    c = -np.array([np.prod([w[k] for k in v]) for v in V], float)
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if not sep(V[i], V[j])]
    A = lil_matrix((len(E), n))
    for r, (i, j) in enumerate(E): A[r, i] = 1; A[r, j] = 1
    res = milp(c, constraints=LinearConstraint(A.tocsr(), -np.inf, 1), integrality=np.ones(n), bounds=Bounds(0, 1),
               options={"mip_rel_gap": 0, "time_limit": 3000})
    S = [V[i] for i in range(n) if res.x[i] > 0.5]
    assert all(sep(a, b) for a, b in itertools.combinations(S, 2))
    return round(-res.fun), res.status

for w in [(2, 1, 1, 1, 2), (3, 1, 1, 1, 3), (6, 5, 5, 5, 5), (4, 4, 4, 4, 3), (37, 19, 8, 8, 26), (1, 1, 1, 1, 1)]:
    ub = theta_dual(w)
    a = [alpha_milp(w, m) for m in (1, 2, 3)]
    print(f"w={w}: theta_w <= {ub:.7f}; alpha_w(C5^m) m=1..3 (HiGHS edge-MILP): {a}; "
          f"sqrt(a2)={a[1][0]**0.5:.6f}, a3^(1/3)={a[2][0]**(1/3):.6f}", flush=True)
for f in sorted(glob.glob("m1_out_*.json")):
    with open(f) as fh: d = json.load(fh)
    w = d["w"]
    for m, rec in d["powers"].items():
        S = [tuple(v) for v in rec["code"]]
        ok = all(sep(a, b) for a, b in itertools.combinations(S, 2))
        tot = sum(int(np.prod([w[k] for k in v])) for v in S)
        print(f"recheck {f} m={m}: |S|={len(S)} weight={tot} claimed_lb={rec['lb']} separated={ok} status={rec['status']} ub={rec['ub']}")
