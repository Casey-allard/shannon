"""KKT-MILP for n=2, s=3/5 with Stage-30 4-case symmetry reduction and cuts.

Variables p_i (49), m, z_i in {0,1}. Constraints:
  sum p=1; 0<=p_i<=1; 0<=m; z binary;
  Wp_i - m >= 0 (all i);
  Wp_i - m <= M(1-z_i) (equality on support);
  p_i <= z_i (support binary);
  p_i <= m (atom cap cut);
  p_0 >= p_i (canonical max at state 0);
  case fixes:
    A   : z0=1, z_neighbours(1,6,7,42,8,13,43,48)=0 (0 isolated)
    B2  : z0=z8=1, z_(1,6,7,42)=0 (diagonal neighbour, no Hamming-1)
    B1a : z0=z1=1, z_(7,42)=0 (horizontal neighbour, no vertical)
    B1b : z0=z1=z7=1 (both Hamming neighbours)
  cuts: 2x2 cliques sum_Q p <= 4/(1+s)^2 m;
        Hamming-1 edges p_u+p_v <= 2/(1+s) m;
        1D fibres sum_F p <= m/m1(s), m1(s)=31/101.
Objective minimize m.  HiGHS via scipy.optimize.milp.
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
n = 2; s = 0.6; N = 49
# W = W1^{tensor 2}
W1 = np.zeros((7, 7))
for i in range(7):
    W1[i, i] = 1.0; W1[i, (i + 1) % 7] = s; W1[i, (i - 1) % 7] = s
W = np.kron(W1, W1)
# variables: [p_0..p_48, m, z_0..z_48]
nv = 2 * N + 1
def idx_p(i): return i
def idx_m(): return N
def idx_z(i): return N + 1 + i
rows = []; lb = []; ub = []
def addrow(coeffs, lo, hi):
    r = np.zeros(nv)
    for k, v in coeffs.items(): r[k] += v
    rows.append(r); lb.append(lo); ub.append(hi)
# simplex
addrow({idx_p(i): 1.0 for i in range(N)}, 1.0, 1.0)
# KKT: Wp - m >= 0
for i in range(N):
    d = {idx_p(j): float(W[i, j]) for j in range(N)}
    d[idx_m()] = -1.0
    addrow(d, 0.0, np.inf)
# equality on support via tight big-M: Wp_i - m + M_i z_i <= M_i,
# M_i = rowsum_i - m_lb (max of Wp_i-m when z_i=0, using m>=m_lb)
m_lb = 92765173 / 1000000000.0
m_ub = 143104 / 1534511.0
for i in range(N):
    Mi = float(np.sum(W[i, :])) - m_lb
    d = {idx_p(j): float(W[i, j]) for j in range(N)}
    d[idx_m()] = -1.0; d[idx_z(i)] = Mi
    addrow(d, -np.inf, Mi)
# p_i <= m_ub * z_i (p_i <= m <= m_ub)
for i in range(N):
    addrow({idx_p(i): 1.0, idx_z(i): -m_ub}, -np.inf, 0.0)
# p_i <= m
for i in range(N):
    addrow({idx_p(i): 1.0, idx_m(): -1.0}, -np.inf, 0.0)
# canonical max p_0 >= p_i
for i in range(1, N):
    addrow({idx_p(0): 1.0, idx_p(i): -1.0}, 0.0, np.inf)
# 2x2 clique cuts
for a in range(7):
    for b in range(7):
        Q = [((a + da) % 7) * 7 + ((b + db) % 7) for da in (0, 1) for db in (0, 1)]
        d = {idx_p(q): 1.0 for q in Q}; d[idx_m()] = -4.0 / (1 + s) ** 2
        addrow(d, -np.inf, 0.0)
# Hamming-1 edge cuts
edges = set()
for x0 in range(7):
    for x1 in range(7):
        u = x0 * 7 + x1
        for dx, dy in [(1, 0), (0, 1)]:
            v = ((x0 + dx) % 7) * 7 + ((x1 + dy) % 7)
            edges.add((min(u, v), max(u, v)))
for u, v in edges:
    d = {idx_p(u): 1.0, idx_p(v): 1.0, idx_m(): -2.0 / (1 + s)}
    addrow(d, -np.inf, 0.0)
# 1D fibre cuts: rows x0 fixed varying x1; columns x1 fixed varying x0
m1 = 31.0 / 101.0
for x0 in range(7):
    F = [x0 * 7 + x1 for x1 in range(7)]
    d = {idx_p(q): 1.0 for q in F}; d[idx_m()] = -1.0 / m1
    addrow(d, -np.inf, 0.0)
for x1 in range(7):
    F = [x0 * 7 + x1 for x0 in range(7)]
    d = {idx_p(q): 1.0 for q in F}; d[idx_m()] = -1.0 / m1
    addrow(d, -np.inf, 0.0)
Amat = sp.csr_matrix(np.vstack(rows)); lb = np.array(lb); ub = np.array(ub)
nbr_neighbors = [1, 6, 7, 42, 8, 13, 43, 48]
cases = {
    "A": ([0], nbr_neighbors),
    "B2": ([0, 8], [1, 6, 7, 42]),
    "B1a": ([0, 1], [7, 42]),
    "B1b": ([0, 1, 7], []),
}
c = np.zeros(nv); c[idx_m()] = 1.0
lower = np.zeros(nv); upper = np.ones(nv)
lower[idx_m()] = m_lb; upper[idx_m()] = m_ub
integrality = np.zeros(nv, dtype=int); integrality[N + 1:] = 1
out = {"s": s, "n": 2, "candidate_m": 143104 / 1534511, "m_lb_K1": 0.092765173, "cases": {}}
TIME = float(sys.argv[1]) if len(sys.argv) > 1 else 45.0
for name, (fix1, fix0) in cases.items():
    lo = lower.copy(); hi = upper.copy()
    for i in fix1: lo[idx_z(i)] = 1.0; hi[idx_z(i)] = 1.0
    for i in fix0: lo[idx_z(i)] = 0.0; hi[idx_z(i)] = 0.0
    t0 = time.time()
    try:
        res = milp(c=c, integrality=integrality, bounds=Bounds(lo, hi),
                   constraints=LinearConstraint(Amat, lb, ub),
                   options={"time_limit": TIME, "mip_rel_gap": 0.0, "presolve": True, "disp": False})
        dt = time.time() - t0
        entry = {"status_code": int(res.status), "message": str(res.message), "time_s": dt,
                 "fun": (float(res.fun) if res.fun is not None else None),
                 "mip_dual_bound": (float(res.mip_dual_bound) if getattr(res, "mip_dual_bound", None) is not None else None),
                 "mip_gap": (float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None),
                 "mip_node_count": (int(res.mip_node_count) if getattr(res, "mip_node_count", None) is not None else None)}
        if res.x is not None:
            p = res.x[:N]; z = res.x[N + 1:]
            entry["support"] = [int(i) for i in np.where(z > 0.5)[0]]
            entry["support_size"] = len(entry["support"])
            entry["m_value"] = float(res.x[idx_m()])
        out["cases"][name] = entry
        print(name, entry, flush=True)
    except Exception as e:
        out["cases"][name] = {"error": repr(e), "time_s": time.time() - t0}
        print(name, "ERROR", repr(e), flush=True)
(OUT / "04b_kkt_milp_n2_lb.json").write_text(json.dumps(out, indent=2))
print("wrote", OUT / "04b_kkt_milp_n2_lb.json")
