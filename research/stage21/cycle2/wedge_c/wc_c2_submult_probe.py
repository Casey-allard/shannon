#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-1):
Test svc + 1 submultiplicativity on the ONLY surviving non-flat regime:
circular cliques K_{p/q} with 3.5 <= p/q < 4 (all have svc = 2, (svc+1)^2 = 9, chi >= 13..16 on squares!):
  K_{7/2}^2 = (C_7^c)^2 (known svc = 8), K_{11/3}^2 (121v), K_{15/4}^2 (225v), K_{19/5}^2 (361v),
and (C_7^c)^3 (343v, (svc+1)^3 = 27 = omega).

Tests BOTH:
  1) Exact/LP invariant (Cayley) svc at dim <= 8 on K_{11/3}^2, K_{15/4}^2 (and dim <= 9, 10).
  2) Non-invariant L-BFGS svc search at k = 8, 9, 10 on K_{11/3}^2 and K_{15/4}^2.
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def circ_edges_1d(p, q):
    return [d for d in range(1, p) if q <= d <= p - q]


def inv_test_circ_sq(p, q, dim=8, exhaustive=True):
    """Test if Cay(Z_p^2, E(K_{p/q}^2)) has a translation-invariant svc of dimension <= dim."""
    t0 = time.time()
    e1 = [0] + circ_edges_1d(p, q)
    # Use symmetry: keep one representative of {z, -z} in E
    E_set = set()
    for a in e1:
        for b in e1:
            if a == 0 and b == 0:
                continue
            neg = ((-a) % p, (-b) % p)
            if neg not in E_set:
                E_set.add((a, b))
    E = sorted(E_set)
    Ez = np.array(E, dtype=float)
    # Character pairs s (one of {s, -s})
    pairs = []
    seen = set()
    for a in range(p):
        for b in range(p):
            if a == 0 and b == 0:
                continue
            if (a, b) in seen:
                continue
            seen.add((a, b))
            seen.add(((-a) % p, (-b) % p))
            pairs.append((a, b))
    # Build cosine matrix M[i, j] = 2 * cos(2*pi * E[i].pairs[j] / p)
    P_arr = np.array(pairs, dtype=float)
    M = 2.0 * np.cos(2.0 * np.pi * (Ez @ P_arr.T) / p)  # |E| x |pairs|
    print(f"K_{p}/{q}^2 invariant: |E/±|={len(E)}, |pairs|={len(pairs)}, dim={dim}", flush=True)

    # First test full LP (all pairs, no cardinality constraint) to check feasibility at all,
    # and iteratively reweighted L1 (IRL1) to find sparse supports!
    n_p = len(pairs)
    # Full LP minimizing sum(c) s.t. M c <= -1, c >= 0:
    res = linprog(np.ones(n_p), A_ub=M, b_ub=-np.ones(len(E)), bounds=[(0, None)] * n_p, method="highs")
    if res.status != 0:
        print(f"  Full LP infeasible?! status={res.status}")
        return None
    supp_full = np.where(res.x > 1e-9)[0]
    print(f"  L1-min LP feasible! support size = {len(supp_full)} pairs (dim={2*len(supp_full)}), "
          f"pairs={[pairs[i] for i in supp_full]}", flush=True)

    # Run 40 random IRL1 restarts to hunt sparse supports (dim <= dim)
    rng = np.random.default_rng(42)
    best_npairs = len(supp_full)
    best_sol = (supp_full.tolist(), res.x[supp_full].tolist())
    for trial in range(40):
        w = rng.uniform(0.5, 1.5, size=n_p)
        for it in range(12):
            r = linprog(w, A_ub=M, b_ub=-np.ones(len(E)), bounds=[(0, None)] * n_p, method="highs")
            if r.status != 0:
                break
            sp = np.where(r.x > 1e-8)[0]
            if len(sp) < best_npairs:
                best_npairs = len(sp)
                best_sol = (sp.tolist(), r.x[sp].tolist())
                print(f"    IRL1 trial {trial} it {it}: FOUND {len(sp)} pairs (dim={2*len(sp)})! "
                      f"pairs={[pairs[i] for i in sp]}", flush=True)
            w = 1.0 / (r.x + 1e-3)
        if 2 * best_npairs <= dim:
            break

    # Also test exact MILP (CP-SAT? No, scipy.optimize.milp uses HiGHS exact branch-and-bound!)
    # Check exact minimum number of character pairs (+ optional zero mode!) for K_{11/3}^2!
    if exhaustive and n_p <= 120:
        from scipy.optimize import milp, LinearConstraint, Bounds
        # Variables: c_0..c_{n_p-1} >= 0, c_const >= 0, y_0..y_{n_p-1} in {0,1}, y_const in {0,1}
        # Objective: sum(2 * y_j) + y_const (EXACT real dimension!)
        # Constraints: M c + 1 * c_const <= -1, c_j <= U * y_j (scale U = 500 -> verify tightness!)
        # Wait: normalize sum(c) <= U, or maximize margin t <= 1?
        # Even cleaner: fix sum(c) + c_const = 1, maximize margin t s.t. M c + c_const <= -t?
        # No, big-M = 1000 with M c + c_const <= -1 is safe if weights don't blow up; let's check both big-M=1000 and exhaustive 4-tuples!
        # For K_{11/3}^2: n_p = 60. Let's run HiGHS MILP with upper bound 2*sum(y) + y_0 <= dim!
        U = 1e4
        nv = 2 * (n_p + 1)
        # vars: [c_0..c_{n_p-1}, c_const, y_0..y_{n_p-1}, y_const]
        obj = np.zeros(nv)
        obj[n_p + 1: 2 * n_p + 1] = 2.0
        obj[2 * n_p + 1] = 1.0
        integrality = np.zeros(nv)
        integrality[n_p + 1:] = 1
        lb = np.zeros(nv)
        ub = np.full(nv, U)
        ub[n_p + 1:] = 1.0
        # Constraints:
        # 1) M c + 1 c_const <= -1  (|E| rows)
        # 2) c_j - U y_j <= 0       (n_p + 1 rows)
        n_e = len(E)
        A1 = np.zeros((n_e, nv))
        A1[:, :n_p] = M
        A1[:, n_p] = 1.0
        A2 = np.zeros((n_p + 1, nv))
        for j in range(n_p + 1):
            A2[j, j] = 1.0
            A2[j, n_p + 1 + j] = -U
        A_all = np.vstack([A1, A2])
        b_all = np.concatenate([-np.ones(n_e), np.zeros(n_p + 1)])
        print(f"  Running HiGHS exact MILP (bigM={U}) on K_{p}/{q}^2...", flush=True)
        mr = milp(obj, integrality=integrality, bounds=Bounds(lb, ub),
                  constraints=LinearConstraint(A_all, -np.inf, b_all),
                  options={"time_limit": 60.0})
        print(f"  MILP status={mr.status} ({mr.message}) fun={mr.fun} ({time.time()-t0:.2f}s)", flush=True)
        if mr.x is not None:
            ys = np.where(mr.x[n_p + 1: 2 * n_p + 1] > 0.5)[0]
            y0 = int(mr.x[2 * n_p + 1] > 0.5)
            cs = mr.x[ys]
            c0 = mr.x[n_p] if y0 else 0.0
            mx = float(np.max(M[:, ys] @ cs + c0))
            print(f"  MILP witness: dim={2*len(ys)+y0}, pairs={[pairs[i] for i in ys]}, use0={y0}, max_edge={mx:.6f}", flush=True)
            return {"p": p, "q": q, "min_inv_dim": int(2 * len(ys) + y0),
                    "pairs": [list(pairs[i]) for i in ys], "use0": y0,
                    "weights": cs.tolist(), "w0": float(c0), "max_edge": mx, "milp_status": int(mr.status)}
    return {"p": p, "q": q, "best_irl1_dim": int(2 * best_npairs),
            "pairs": [list(pairs[i]) for i in best_sol[0]], "weights": best_sol[1]}


def noninv_svc_circ_sq(p, q, k, restarts=12, seed=0):
    A1 = np.zeros((p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            d = (i - j) % p
            if q <= d <= p - q:
                A1[i, j] = True
    I = np.eye(p, dtype=bool)
    A = np.kron(A1 | I, A1 | I).astype(bool)
    np.fill_diagonal(A, False)
    n = len(A)
    E = np.array([(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]])
    rng = np.random.default_rng(seed)
    best = 1.0
    best_U = None
    margin = 0.01

    def f(xflat):
        X = xflat.reshape(n, k)
        nr = np.linalg.norm(X, axis=1) + 1e-12
        U = X / nr[:, None]
        c = np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])
        h = np.maximum(c + margin, 0.0)
        val = float(np.sum(h * h))
        gc = 2.0 * h
        GU = np.zeros_like(U)
        np.add.at(GU, E[:, 0], gc[:, None] * U[E[:, 1]])
        np.add.at(GU, E[:, 1], gc[:, None] * U[E[:, 0]])
        GX = (GU - np.einsum("ij,ij->i", GU, U)[:, None] * U) / nr[:, None]
        return val, GX.ravel()

    for r in range(restarts):
        res = minimize(f, rng.standard_normal(n * k), jac=True, method="L-BFGS-B",
                       options={"maxiter": 2500, "gtol": 1e-11, "ftol": 1e-15})
        X = res.x.reshape(n, k)
        U = X / np.linalg.norm(X, axis=1)[:, None]
        mx = float(np.max(np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])))
        if mx < best:
            best = mx
            best_U = U
        if mx < -1e-5:
            break
    print(f"Non-inv K_{p}/{q}^2 (n={n}, |E|={len(E)}) k={k}: best max-cos = {best:.6f}", flush=True)
    return best, best_U, E


def main():
    out = {}
    for p, q in [(7, 2), (11, 3), (15, 4), (19, 5)]:
        out[f"K_{p}/{q}^2_inv"] = inv_test_circ_sq(p, q, dim=8, exhaustive=(p <= 15))
    # Also test non-invariant K_{11/3}^2 at k = 8, 9, 10
    for k in (8, 9, 10):
        mx, U, E = noninv_svc_circ_sq(11, 3, k, restarts=10, seed=k)
        out[f"K_11/3^2_noninv_k{k}"] = mx
        if mx < -1e-5:
            Z = np.rint(U * 10**6).astype(int)
            worst = int(np.max(np.einsum("ij,ij->i", Z[E[:, 0]], Z[E[:, 1]])))
            out[f"K_11/3^2_noninv_k{k}_exact_int_max"] = worst
            if worst < 0:
                print(f"  -> EXACT INTEGER SVC WITNESS for K_11/3^2 in R^{k}! worst={worst}")
                break
    json.dump(out, open(os.path.join(HERE, "wc_c2_submult_circ.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
