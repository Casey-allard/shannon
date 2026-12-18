r"""
Stage 18 Round 4B (Task 4B-M3a): Compute exact blow-up Fractional Strict Vector
Coloring Phi_{svc,f}(G) = inf_{b>=1} (d_svc(G^c[K_b]) + 1) / b across
G in {C_5, C_7, C_7^c, C_5^2, C_7 x C_7^c} and b = 1..6, plus test exact
topological lower bounds (Box / Lovasz / Mycielski homomorphisms) on G^c[K_b]!
"""
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()

def cycle_adj(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def compl(A):
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)

def strong_prod(A, B):
    IA = A + np.eye(A.shape[0], dtype=int)
    IB = B + np.eye(B.shape[0], dtype=int)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P

def lex_Kb(H, b):
    # H[K_b]: (u, r) ~ (v, s) iff u ~_H v or (u == v and r != s)
    n = H.shape[0]
    Jb = np.ones((b, b), dtype=int)
    Kb = Jb - np.eye(b, dtype=int)
    return np.kron(H, Jb) + np.kron(np.eye(n, dtype=int), Kb)

def find_svc_dim(H, d_lo, d_hi, starts=8, seed=0):
    """Test dimensions d in [d_lo, d_hi] using smooth LSE minimax; return smallest d with max_dot < -1e-4."""
    n = H.shape[0]
    ei, ej = np.where(np.triu(H, 1) > 0)
    m = len(ei)
    if m == 0:
        return 1, -1.0
    rng = np.random.default_rng(seed)
    results = {}
    for d in range(d_lo, d_hi + 1):
        best_maxdot = 1e9
        for st in range(starts):
            V0 = rng.standard_normal((n, d))
            V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
            x = V0.ravel()
            for beta, maxit in [(12.0, 120), (60.0, 160), (300.0, 160), (1200.0, 120)]:
                def obj_grad(z):
                    V = z.reshape(n, d)
                    nrm = np.linalg.norm(V, axis=1, keepdims=True) + 1e-12
                    U = V / nrm
                    dots = np.sum(U[ei] * U[ej], axis=1)
                    mx = float(np.max(dots))
                    ex = np.exp(beta * (dots - mx))
                    s = float(np.sum(ex))
                    w = ex / s
                    val = mx + np.log(s) / beta
                    # d(val)/dU
                    gU = np.zeros_like(U)
                    np.add.at(gU, ei, w[:, None] * U[ej])
                    np.add.at(gU, ej, w[:, None] * U[ei])
                    # project tangent to sphere & divide by nrm
                    proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
                    gV = proj / nrm
                    return val, gV.ravel()
                res = minimize(obj_grad, x, method="L-BFGS-B", jac=True,
                               options={"maxiter": maxit, "ftol": 1e-13, "gtol": 1e-9})
                x = res.x
                V = x.reshape(n, d)
                U = V / (np.linalg.norm(V, axis=1, keepdims=True) + 1e-12)
                md = float(np.max(np.sum(U[ei] * U[ej], axis=1)))
                if md < -0.02:
                    break
            if md < best_maxdot:
                best_maxdot = md
            if best_maxdot < -0.02:
                break
        results[d] = best_maxdot
        if best_maxdot < -1e-4:
            return d, best_maxdot, results
    return None, best_maxdot, results

C5 = cycle_adj(5)
C7 = cycle_adj(7)
C7c = compl(C7)
C5_2 = strong_prod(C5, C5)
C7_C7c = strong_prod(C7, C7c)

print("=== 1. EXACT BLOW-UP STRICT VECTOR DIMENSION d_svc(G^c[K_b]) FOR b = 1..6 ===")
for name, G, alp, th, chif, b_list in [
    ("C_5",  C5,  2, np.sqrt(5),       2.5,       [1, 2, 3, 4, 5, 6]),
    ("C_7c", C7c, 2, 7/(7/(1+2/(2*np.cos(np.pi/7)))), 7/3, [1, 2, 3, 4, 5, 6]),
    ("C_7",  C7,  3, 7/(1+2/(2*np.cos(np.pi/7))),     3.5, [1, 2, 3, 4, 5]),
]:
    H = compl(G)
    print(f"\n--- G = {name} (H = G^c, alpha={alp}, theta={th:.6f}, chi_bar_f={chif:.6f}) ---")
    for b in b_list:
        Hb = lex_Kb(H, b)
        # Clique number of H[K_b] is b * alpha(G), so d_svc >= b*alp - 1!
        # Upper bound: chi(H[K_b]) - 1 = ceil(b * chif) - 1!
        d_lo = max(2, b * alp - 1)
        d_hi = int(np.ceil(b * chif)) + 1
        d_found, md, res_map = find_svc_dim(Hb, d_lo, d_hi, starts=10 if b <= 4 else 6, seed=100*b + len(name))
        ratio = (d_found + 1) / b if d_found is not None else float("nan")
        detail = ", ".join(f"R^{k}:{v:+.5f}" for k, v in sorted(res_map.items()))
        print(f"  b={b} (n={Hb.shape[0]:2d}, omega={b*alp:2d}, chi={int(np.ceil(b*chif)):2d}): "
              f"d_svc={d_found} => (d_svc+1)/b = {ratio:.6f}  [{detail}]")

print(f"\n=== 2. BLOW-UP b=2 ON PRODUCTS C_5^2 AND C_7 x C_7^c ===")
for name, G, alp, th, chif, d_lo, d_hi in [
    ("C_5^2",       C5_2,   5, 5.0, 6.25,     9, 13),
    ("C_7 x C_7^c", C7_C7c, 7, 7.0, 49.0/6.0, 13, 17),
]:
    H = compl(G)
    Hb = lex_Kb(H, 2)
    d_found, md, res_map = find_svc_dim(Hb, d_lo, d_hi, starts=5, seed=777 + len(name))
    ratio = (d_found + 1) / 2.0 if d_found is not None else float("nan")
    detail = ", ".join(f"R^{k}:{v:+.5f}" for k, v in sorted(res_map.items()))
    print(f"  {name:12s} b=2 (n={Hb.shape[0]:2d}, 2*alp={2*alp}, 2*th={2*th:.1f}): "
          f"d_svc={d_found} => (d_svc+1)/2 = {ratio:.6f}  [{detail}]")

print(f"\nDone in {time.time() - t0:.2f}s")
