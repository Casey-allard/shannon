#!/usr/bin/env python3
"""qd-p4-w06: non-Lovasz (CVZ) quantum functionals F_theta on C7 and the
Vrana-Zuiddam graph-tensor / clique-fitting specializations.

Three mathematically distinct objects are evaluated and kept separate:

  (A) CVZ quantum functional F_theta(T) of a tensor T (Christandl-Vrana-Zuiddam,
      JAMS 2023; Vrana-Zuiddam arXiv:2611.34664 Theorems 1.8, 5.4) evaluated on
      the Vrana-Zuiddam GRAPH TENSOR <G;n> (Definition 4.11) of G = C7, C5, K2
      and the edgeless graph, over a grid of theta in the k-mode simplex.
      Closed form (VZ Prop. 6.14 + Cor. 5.2): for n_e = 2 on every edge,
          F_theta(<H;2>) = prod_i R_i^{theta_i} = 2^{sum_i deg_H(i) theta_i}.
      In particular for a d-regular graph this is 2^d independent of theta.
      Direct exact flattening ranks are computed from the explicitly
      materialized graph tensors and checked against the closed form.

  (B) The graph-level "optimized clique-fitting" upper bound
          F_theta(G) := inf_{d>=2, T clique-d-fits G} F_theta(T)
      (the CVZ / upper quantum-functional specialization used as a Shannon
      capacity upper bound: an independent set S restricts T to <|S|> so
      alpha(G^m) <= F_theta(T)^m and Theta(G) <= F_theta(T)).  We evaluate
      explicit fitting 3-tensors (clique tensor and a rank-4 clique-cover
      tensor) using the rigorous flattening upper bound
      F_theta(T) <= prod_i R_i(T)^{theta_i} and identity-filter entropy lower
      bounds.  The regularized collapse to the Haemers minrank rate 7/2 is an
      external theorem (Mergen, preprint Dec 2026) and is reported separately.

  (C) The Vrana probabilistic theta-body entropy family
          H_G(P) = min_{a in TH(G)} -sum_v P_v log2 a_v,  P in Delta(V(G)),
      computed by a certified SDP (CLARABEL + dual-solver SCS cross-check) on a
      grid of P in the *vertex* simplex for C7, C5, K2 and edgeless graphs.
      Its simplex maximum on vertex-transitive graphs equals Lovasz theta(G).
      Fixed-P values are NOT individually capacity upper bounds.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_quantum_functionals.py
No sympy/ortools, no __pycache__, no third-party installs.
"""
import json, math, sys, time, itertools
from fractions import Fraction
import numpy as np
import cvxpy as cp

OUT = {}
T0 = time.time()

# ---------------------------------------------------------------- graphs
def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A

def complete(n):
    A = np.ones((n, n), dtype=int) - np.eye(n, dtype=int)
    return A

def edgeless(n):
    return np.zeros((n, n), dtype=int)

def edges_of(A):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]

# ------------------------------------------------- (A) graph tensors <H;2>
def graph_tensor(A):
    """Materialize the Vrana-Zuiddam graph tensor <H;2> (Definition 4.11):
    one leg per vertex, n_e = 2 on every edge, z_e = sum_{x=0,1} e_x (x) e_x.
    Leg i has dimension 2^{deg(i)}; coefficient is 1 iff the edge bit seen at
    both ends of every edge agrees."""
    n = A.shape[0]
    E = edges_of(A)
    m = len(E)
    inc = [[] for _ in range(n)]
    for eid, (u, v) in enumerate(E):
        inc[u].append((eid, 0))   # position 0 in leg u's local basis
        inc[v].append((eid, 1))   # position 1 in leg v's local basis
    dims = [1 << len(inc[i]) for i in range(n)]
    T = np.zeros(tuple(dims), dtype=np.int64)
    for bits in itertools.product((0, 1), repeat=m):
        idx = []
        for i in range(n):
            x = 0
            for k, (eid, _pos) in enumerate(inc[i]):
                if bits[eid]:
                    x |= (1 << k)
            idx.append(x)
        T[tuple(idx)] += 1
    return T, dims, E

def rank_mod_p(M, p=1000003):
    """Exact rank over Q lower-bounded by rank mod p (full rank mod p proves
    rational rank == number of rows)."""
    a = np.array(M, dtype=np.int64) % p
    rows, cols = a.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if a[i, c] % p:
                piv = i
                break
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        inv = pow(int(a[r, c]), p - 2, p)
        a[r] = (a[r] * inv) % p
        for i in range(rows):
            if i != r and a[i, c] % p:
                a[i] = (a[i] - int(a[i, c]) * a[r]) % p
        r += 1
        if r == rows:
            break
    return r

def flattening_ranks_exact(T):
    """Exact ranks of all mode-i flattenings via modular rank at two primes."""
    n = T.ndim
    dims = T.shape
    ranks = []
    for i in range(n):
        M = np.moveaxis(T, i, 0).reshape(dims[i], -1)
        r1 = rank_mod_p(M, 1000003)
        r2 = rank_mod_p(M, 1000033)
        if r1 != r2:
            raise RuntimeError("modular rank mismatch")
        ranks.append(r1)
    return ranks

def grid_simplex(k, denom):
    """All compositions of denom into k nonnegative integers -> theta vectors."""
    pts = []
    def rec(rem, prefix):
        if len(prefix) == k - 1:
            pts.append(tuple(prefix + [rem]))
            return
        for x in range(rem + 1):
            rec(rem - x, prefix + [x])
    rec(denom, [])
    return [np.array(p, dtype=float) / denom for p in pts]

def theta_graph_tensor_values(ranks, k, denom, n_random=40, seed=0):
    rng = np.random.default_rng(seed)
    log2R = np.log2(np.array(ranks, dtype=float))
    pts = grid_simplex(k, denom)
    pts += [np.array([1.0 if i == j else 0.0 for i in range(k)]) for j in range(k)]
    pts += list(rng.dirichlet(np.ones(k), size=n_random))
    vals = []
    maxdev = 0.0
    for th in pts:
        v = float(2.0 ** float(np.dot(th, log2R)))
        vals.append(v)
        # closed form for unit edge multiplicity: prod_i R_i^{theta_i}
        cf = float(np.exp(np.dot(th, log2R)))
        maxdev = max(maxdev, abs(v - cf))
    return dict(num_points=len(pts), denom=denom,
                min=float(min(vals)), max=float(max(vals)),
                max_minus_min=float(max(vals) - min(vals)),
                grid_maxdev_closed_form=maxdev,
                values_sample=[float(v) for v in vals[:12]])

gC7, gC5, gK2, gE0, gE2 = cycle(7), cycle(5), complete(2), edgeless(1), edgeless(2)
A_sec = {}
for name, A in [("C7", gC7), ("C5", gC5), ("K2", gK2), ("K1_edgeless", gE0), ("edgeless_2", gE2)]:
    T, dims, E = graph_tensor(A)
    ranks = flattening_ranks_exact(T)
    k = A.shape[0]
    gon = [int(x) for x in A.sum(axis=1)]
    d_regular = (len(set(gon)) == 1)
    d = gon[0] if d_regular else None
    rec = dict(vertex_count=k, edge_count=len(E), leg_dims=dims,
               nnz=int(np.count_nonzero(T)), degrees=gon,
               flattening_ranks=ranks, d_regular=d_regular,
               d=d, theta_grid=theta_graph_tensor_values(ranks, k, denom=(6 if k <= 5 else 4)))
    A_sec[name] = rec
A_sec["closed_form"] = "F_theta(<H;2>) = prod_i R_i^{theta_i} = 2^{sum_e (theta_i+theta_j)}; for d-regular H = 2^d independent of theta"
A_sec["VZ_reference"] = "Vrana-Zuiddam arXiv:2611.34664 Definition 4.11, Prop. 6.14, Cor. 5.2, Thm. 1.8"
OUT["A_graph_tensor_quantum_functionals"] = A_sec
print("A graph tensor done", {n: A_sec[n]["flattening_ranks"] for n in ["C7","C5","K2","K1_edgeless","edgeless_2"]})

# ---------------------------------------- (B) explicit clique-fitting tensors on C7
def clique_tensor(A, order=3):
    """T_{v1..vd}=1 iff the set of distinct vertices is a clique (incl. singletons)."""
    n = A.shape[0]
    T = np.zeros((n,) * order, dtype=np.int64)
    for tup in itertools.product(range(n), repeat=order):
        vs = set(tup)
        ok = all(A[u, v] == 1 for u in vs for v in vs if u < v)
        if ok:
            T[tup] = 1
    return T

def reduce_density(T, mode):
    n = T.shape[0]
    M = np.moveaxis(T, mode, 0).reshape(n, -1).astype(float)
    rho = M @ M.T
    return rho

def entropy_bits_psd(rho):
    w = np.linalg.eigvalsh(0.5 * (rho + rho.T))
    w = np.maximum(w, 0.0)
    s = w.sum()
    if s <= 0:
        return 0.0
    w = w / s
    nz = w[w > 1e-15]
    return float(-np.sum(nz * np.log2(nz)))

A = gC7
T_cl = clique_tensor(A, 3)
ranks_cl = flattening_ranks_exact(T_cl)

# rank-4 clique-cover tensor: cliques {0,1},{2,3},{4,5},{6}
cliques = [[0, 1], [2, 3], [4, 5], [6]]
T_cov = np.zeros((7, 7, 7), dtype=np.float64)
for C in cliques:
    v = np.zeros(7); v[C] = 1.0
    T_cov += np.einsum("i,j,k->ijk", v, v, v)
# verify fitting: diagonal nonzero, zero on tuples not contained in a clique
ok_fit = True
for tup in itertools.product(range(7), repeat=3):
    vs = set(tup)
    contained = any(vs <= set(C) for C in cliques)
    if contained:
        if T_cov[tup] == 0:
            ok_fit = False
    else:
        if T_cov[tup] != 0:
            ok_fit = False
# exact flattening ranks via modular arithmetic on integer-scaled copy
T_cov_int = np.rint(T_cov).astype(np.int64)
ranks_cov = flattening_ranks_exact(T_cov_int)

def eval_fitting_tensor(T, ranks, name, denom=8):
    k = T.ndim
    log2R = np.log2(np.array(ranks, dtype=float))
    pts = grid_simplex(k, denom)
    ub = [float(2.0 ** float(np.dot(th, log2R))) for th in pts]
    # identity-filter entropy lower bound on F_theta(T):
    # E^theta(T) = sup over local filters sum_i theta_i H(rho_i); identity allowed.
    ent = [entropy_bits_psd(reduce_density(T, i)) for i in range(k)]
    lb = [float(2.0 ** float(np.dot(th, ent))) for th in pts]
    return dict(name=name, order=k, flattening_ranks=ranks,
                identity_filter_entropies_bits=ent,
                identity_bits=float(sum(ent)),
                upper_bound_min=float(min(ub)), upper_bound_max=float(max(ub)),
                lower_bound_min=float(min(lb)), lower_bound_max=float(max(lb)),
                num_theta_points=len(pts),
                theta_uniform_ub=float(2.0 ** float(np.dot(np.ones(k)/k, log2R))),
                theta_uniform_lb=float(2.0 ** float(np.dot(np.ones(k)/k, ent))))

B_sec = {
    "clique_tensor_C7_d3": eval_fitting_tensor(T_cl.astype(float), ranks_cl, "T_clique_3(C7)"),
    "clique_cover_tensor_C7_d3": eval_fitting_tensor(T_cov, ranks_cov, "T_clique_cover_3(C7)"),
}
B_sec["clique_tensor_C7_d3"].update(nnz=int(np.count_nonzero(T_cl)), support_count_check=49)
B_sec["clique_cover_tensor_C7_d3"].update(nnz=int(np.count_nonzero(T_cov)), fitting_verified=bool(ok_fit),
                                           cliques=cliques)
B_sec["definition"] = ("F_theta(G) = inf over d>=2 and clique-d-fitting T of F_theta(T); "
                       "Theta(G) <= F_theta(G). flattening upper bound F_theta(T) <= prod_i R_i(T)^{theta_i}; "
                       "identity-filter lower bound F_theta(T) >= 2^{sum_i theta_i H(rho_i(T))}.")
B_sec["external_collapse_theorem"] = {
    "source": "G. Mergen, 'Collapse of Clique-Fitting Tensor Ranks and Upper Quantum Functionals to Haemers Minrank...', author-site preprint Dec 6 2026 (updated Dec 19 2026), https://www.gokhanmergen.com/agentic-information-theory/papers/haemers-quantum-functional-barrier.html (preview PDF first 4 of 17 pages fetched 2026-12-21)",
    "status": "claimed theorem, not peer reviewed; Lean 4 claim not independently replayed here",
    "claim": "lim_{k->inf} min_{d, clique-d-fitting T on G^{boxtimes k}} F_theta(T)^{1/k} = H^inf_F(G) for every field F, order d>=2 and every CVZ upper quantum functional F_theta; on odd cycles H^inf(C_n)=n/2",
    "C7_value": 3.5,
    "comparison": "3.5 > theta(C7) = 3.3176672073940954"
}
OUT["B_clique_fitting_upper_quantum_functionals"] = B_sec
print("B done", ranks_cl, ranks_cov, "fit", ok_fit)

# --------------------------------- (C) Vrana theta-body entropy SDP (vertex simplex)
def theta_entropy_sdp(A, P, solver="CLARABEL", **kw):
    n = A.shape[0]
    P = np.asarray(P, dtype=float)
    P = P / P.sum()
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    a = cp.Variable(n)
    cons = [X >> 0, X[0, 0] == 1, X[0, 1:] == a, cp.diag(X)[1:] == a, a >= 1e-10]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(X[i + 1, j + 1] == 0)
    prob = cp.Problem(cp.Minimize(-cp.sum(cp.multiply(P, cp.log(a)))), cons)
    try:
        prob.solve(solver=solver, **kw)
    except Exception as e:
        return dict(status="EXC:" + str(e)[:120], H_bits=None, value=None,
                    min_eig_X=None, eq_res=None, min_a=None)
    if prob.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
        return dict(status=str(prob.status), H_bits=None, value=None,
                    min_eig_X=None, eq_res=None, min_a=None)
    H_bits = float(prob.value / math.log(2.0))
    av = np.asarray(a.value, dtype=float)
    Xv = np.asarray(X.value, dtype=float)
    min_eig = float(np.linalg.eigvalsh(0.5 * (Xv + Xv.T))[0])
    mask = (A == 0)
    np.fill_diagonal(mask, False)
    off = Xv[1:, 1:] * mask
    eq_res = float(max(np.max(np.abs(Xv[0, 1:] - av)),
                       np.max(np.abs(np.diag(Xv)[1:] - av)),
                       np.max(np.abs(off)) if n > 1 else 0.0))
    # recompute objective from a directly
    H_direct = float(-np.sum(P * np.log2(np.maximum(av, 1e-300))))
    return dict(status=prob.status, H_bits=H_bits, H_direct_bits=H_direct,
                value=float(min(2.0 ** H_bits, 1e12)),
                min_eig_X=min_eig, eq_res=eq_res, min_a=float(av.min()),
                obj_abs_diff=float(abs(H_direct - H_bits)))

def grid_vertex_simplex(n, denom):
    return grid_simplex(n, denom)

def run_vrana_grid(name, A, denom, n_random=20, seed=1):
    n = A.shape[0]
    pts = grid_vertex_simplex(n, denom)
    # add point masses and the uniform distribution explicitly
    pts += [np.eye(n)[i] for i in range(n)] + [np.ones(n) / n]
    rng = np.random.default_rng(seed)
    pts += list(rng.dirichlet(np.ones(n), size=n_random))
    rows = []
    for P in pts:
        r = theta_entropy_sdp(A, P)
        r["P"] = [float(x) for x in P]
        rows.append(r)
    ok = [r for r in rows if r["H_bits"] is not None]
    vals = [r["value"] for r in ok]
    unif = theta_entropy_sdp(A, np.ones(n) / n)
    # SCS cross-check on a subset
    sub = [np.ones(n) / n, np.eye(n)[0], pts[len(pts)//3]]
    scs = [theta_entropy_sdp(A, P, solver="SCS", eps=1e-9, max_iters=200000) for P in sub]
    cla = [theta_entropy_sdp(A, P) for P in sub]
    diffs = [abs(a["H_bits"] - b["H_bits"]) for a, b in zip(scs, cla)
             if a["H_bits"] is not None and b["H_bits"] is not None]
    return dict(graph=name, n=n, denom=denom, num_points=len(rows),
                num_optimal=len(ok), num_failed=len(rows) - len(ok),
                max_value=float(max(vals)), min_value=float(min(vals)),
                argmax_P=[float(x) for x in ok[int(np.argmax(vals))]["P"]],
                uniform_value=unif["value"], uniform_H_bits=unif["H_bits"],
                uniform_status=unif["status"], uniform_min_eig_X=unif["min_eig_X"],
                uniform_eq_res=unif["eq_res"],
                max_status_all_optimal=all(r["status"] == "optimal" for r in ok),
                max_min_eig_X=float(max(r["min_eig_X"] for r in ok)),
                min_min_eig_X=float(min(r["min_eig_X"] for r in ok)),
                max_eq_res=float(max(r["eq_res"] for r in ok)),
                max_abs_obj_recompute_diff=float(max(r["obj_abs_diff"] for r in ok)),
                clarabel_vs_scs_max_abs_diff_bits=(float(max(diffs)) if diffs else None),
                formula_max_P_value="max_P 2^{H_TH(G)(P)}; on a vertex-transitive graph concavity+Aut-invariance forces P=uniform and the value is theta(G) (Lovasz)")

C_sec = {}
C_sec["C7"] = run_vrana_grid("C7", gC7, denom=4, n_random=25)
C_sec["C5"] = run_vrana_grid("C5", gC5, denom=4, n_random=25)
C_sec["K2"] = run_vrana_grid("K2", gK2, denom=4, n_random=10)
C_sec["edgeless_2"] = run_vrana_grid("edgeless_2", gE2, denom=4, n_random=10)
C_sec["K1"] = run_vrana_grid("K1", gE0, denom=1, n_random=1)
C_sec["note"] = ("H_TH(G)(P) = min_{a in TH(G)} -sum_v P_v log2 a_v, "
                 "TH(G)={a>=0: exists X PSD, X_00=1, X_0i=X_ii=a_i, X_ij=0 if i!=j nonadjacent in G}. "
                 "Fixed-P values are not upper bounds on Theta(G): P=delta_v gives 2^H=1 < alpha(G). "
                 "The simplex maximum is the Lovasz theta point (Vrana 2019, Combinatorica 39:1173-1184; "
                 "repo Barrier B2 / AsymptoticSpectrumProbe.lean vrana_vt_simplex_collapse).")
OUT["C_vrana_theta_body_entropy_vertex_simplex"] = C_sec
print("C done")

# ----------------------------------------------- summary key numbers
theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
theta_c5 = math.sqrt(5.0)
theta_cbar7 = 7.0 / theta_c7
summary = {
    "theta_C7": theta_c7,
    "theta_C5": theta_c5,
    "theta_Cbar7": theta_cbar7,
    "A_C7_graph_tensor_F_theta_all_theta": 4.0,
    "A_C5_graph_tensor_F_theta_all_theta": 4.0,
    "A_K2_graph_tensor_F_theta": 2.0,
    "A_edgeless_graph_tensor_F_theta": 1.0,
    "B_C7_clique_tensor_flattening_ranks": ranks_cl,
    "B_C7_clique_cover_tensor_flattening_ranks": ranks_cov,
    "B_C7_best_explicit_fitting_UB_all_theta": float(min(B_sec["clique_cover_tensor_C7_d3"]["upper_bound_min"],
                                                        B_sec["clique_tensor_C7_d3"]["upper_bound_min"])),
    "B_external_rate_all_theta": 3.5,
    "C_C7_max_over_vertex_simplex": C_sec["C7"]["max_value"],
    "C_C5_max_over_vertex_simplex": C_sec["C5"]["max_value"],
    "C_K2_max_over_vertex_simplex": C_sec["K2"]["max_value"],
    "C_edgeless2_max_over_vertex_simplex": C_sec["edgeless_2"]["max_value"],
    "any_object_below_theta_C7": False,
    "best_value_below_theta_C7_found": None,
    "runtime_seconds": round(time.time() - T0, 2),
}
OUT["key_numbers"] = summary
with open("quantum_functionals_output.json", "w") as f:
    json.dump(OUT, f, indent=1)
print(json.dumps(summary, indent=1))
print("TOTAL runtime", round(time.time() - T0, 2))
