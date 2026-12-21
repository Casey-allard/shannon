"""Lead calibration for Pod A: exact small-alpha anchors, theta values, sign-theta probes.
Runs with pinned python -B -W error. Writes JSON to ../outputs/."""
import json, math, os, sys, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(OUT, exist_ok=True)

def cycle(n):
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def strong_power(A, n):
    if n == 1:
        return A.copy()
    I = np.eye(A.shape[0], dtype=np.int64)
    B = (A.astype(np.int64) + I)
    M = B
    for _ in range(n - 1):
        M = np.kron(M, B)
    M = M - np.eye(M.shape[0], dtype=np.int64)
    return (M > 0).astype(np.int8)

def alpha_milp(A, time_limit=120.0):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    if not edges:
        return n, "trivial"
    m = len(edges)
    E = np.zeros((m, n))
    for r, (i, j) in enumerate(edges):
        E[r, i] = 1.0; E[r, j] = 1.0
    res = milp(c=-np.ones(n), integrality=np.ones(n),
               bounds=Bounds(np.zeros(n), np.ones(n)),
               constraints=LinearConstraint(E, -np.inf, np.ones(m)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    if res.x is None:
        return None, str(res.message)
    return int(round(-res.fun)), str(res.message)

def alpha_witness(A, target):
    """Find an independent set of size target via a simple greedy/randomized search + local swap."""
    n = A.shape[0]
    rng = np.random.default_rng(12345)
    best = []
    for _ in range(2000):
        order = rng.permutation(n)
        S = []
        for v in order:
            if all(A[v, u] == 0 for u in S):
                S.append(int(v))
        if len(S) > len(best):
            best = S
            if len(best) >= target:
                return sorted(best)
    return best

def theta_sdp(A):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] > 0:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), str(prob.status)

def build_g27():
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    assert len(verts) == 27
    def inter(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a": return False
        if tu == "b" and tv == "b": return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"): return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    # SRG(27,10,1,5): A^2 has 10 on diag, 1 on adjacent, 5 on non-adjacent pairs
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A

out = {}
C5 = cycle(5); C7 = cycle(7)
out["alpha"] = {}
for name, A, target, tl in [("C5", C5, 2, 30.0), ("C5^2", strong_power(C5, 2), 5, 60.0),
                            ("C7", C7, 3, 30.0), ("C7^2", strong_power(C7, 2), 10, 180.0),
                            ("C7^3", strong_power(C7, 3), 33, 300.0)]:
    val, msg = alpha_milp(A, time_limit=tl)
    w = alpha_witness(A, int(val) if val else target)
    # verify witness independence exactly
    ok = all(A[u, v] == 0 for u, v in itertools.combinations(w, 2))
    out["alpha"][name] = {"value": val, "status": msg, "witness_size": len(w),
                          "witness_independent": bool(ok), "witness": w}
    print("alpha", name, val, "witness", len(w), ok, msg)

out["theta"] = {}
for name, A in [("C5", C5), ("C7", C7), ("G27", build_g27())]:
    v, st = theta_sdp(A.astype(float))
    out["theta"][name] = {"value": v, "status": st}
    print("theta", name, v, st)
out["theta_exact"] = {
    "C5": math.sqrt(5),
    "C7": 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
    "G27": 9.0,
}
# sign-restricted theta (Schrijver-type): zero on edges, nonneg/nonpos on nonedges
def theta_sign(A, sign):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] > 0:
                cons.append(X[i, j] == 0)
            else:
                cons.append(X[i, j] >= 0 if sign == "nonneg" else X[i, j] <= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), str(prob.status)
out["theta_sign"] = {}
for name, A in [("C5", C5), ("C7", C7), ("G27", build_g27())]:
    for s in ["nonneg", "nonpos"]:
        v, st = theta_sign(A.astype(float), s)
        out["theta_sign"][f"{name}_{s}"] = {"value": v, "status": st}
        print("theta_sign", name, s, v)

# G27 Haemers rank-7 check
G27 = build_g27()
out["g27"] = {"rank_I_minus_A": int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float))),
              "rank_A_minus_I_mod2": None}
try:
    M = (np.eye(27, dtype=np.int64) - G27.astype(np.int64)) % 2
    # GF(2) rank
    M = M.copy(); r = 0
    for c in range(27):
        piv = None
        for i in range(r, 27):
            if M[i, c] % 2 == 1: piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(27):
            if i != r and M[i, c] % 2 == 1:
                M[i] ^= M[r]
        r += 1
    out["g27"]["rank_A_minus_I_mod2"] = int(r)
except Exception as e:
    out["g27"]["rank_A_minus_I_mod2"] = f"error {e}"

# explicit r_+(C5)=r_+(C7)=2 witnesses (regular polygons)
def gram_polygon(n):
    V = np.array([[math.cos(2 * math.pi * i / n), math.sin(2 * math.pi * i / n)] for i in range(n)])
    return V, V @ V.T
out["signrank_polygon"] = {}
for n in [5, 7]:
    V, G = gram_polygon(n)
    A = cycle(n)
    nonedge = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    out["signrank_polygon"][f"C{n}"] = {
        "rank": int(np.linalg.matrix_rank(G, tol=1e-12)),
        "max_nonedge_dot": float(max(G[i, j] for i, j in nonedge)),
        "all_nonedge_negative": bool(all(G[i, j] < 0 for i, j in nonedge)),
        "edge_dots_positive": bool(all(G[i, j] > 0 for i, j in [(i, (i+1) % n) for i in range(n)])),
    }
    print("polygon signrank", n, out["signrank_polygon"][f"C{n}"])

with open(os.path.join(OUT, "lead_calibration.json"), "w") as f:
    json.dump(out, f, indent=2)
print("wrote", os.path.join(OUT, "lead_calibration.json"))
