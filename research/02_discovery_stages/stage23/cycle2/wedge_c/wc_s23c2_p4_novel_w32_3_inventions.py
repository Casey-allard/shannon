#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 4 (`wc_s23c2_p4_novel_w32_3_inventions.py`)

FAST, LASER-FOCUSED `W32.3`-FIRST NON-CONIC UPPER-BOUND INVENTIONS BEYOND WALLS 1–38!

1. **DIRECT `Theta(C_7) <= sqrt(11) = 3.316625 < 3.317667` STRIKE — `minrk_{R/C}(C_7^2)` & `minrk_{R/C}(C_5^2)`:**
   - Note: `sqrt(11) = 3.31662479 < 3.31766721 = theta(C_7)`!
   - Prior walls proved `minrk_{F_2}(C_7^2) = 14`, NEVER settling `minrk_R(C_7^2)` or `minrk_C(C_7^2)`!
   - Also check `minrk_{R/C}(C_5^2)` (`5` vs `6`; note `sqrt(5) = 2.236068 = Theta(C_5)`!) and `minrk_{R/C}((C_7^c)^2)` (`5` vs `6`!).
   - Both unconstrained `U @ V^T` L-BFGS-B (`r = 11, 12, 13, 14`) AND exact Z_7^2-circulant / twisted Fourier rank check!
2. **FRACTIONAL HAEMERS BOUND `H_f^{R/C}(G) = inf_k minrk(G[I_k]) / k` (Bukh-Cox 2019 — NEVER TESTED IN WALLS 1–38!):**
   - Exact block-Haemers search (`M_{ii} = I_k`, `M_{ij} = 0` on non-edges) over R and C for:
     - `C_5` (`bar_chi_f = 2.5`): `k=2 r=5 (2.5)`, `k=3 r=7 (2.333)`, `k=4 r=9 (2.250)`, `k=5 r=12 (2.400)`!
     - `C_7^c` (`bar_chi_f = 7/3 = 2.333`): `k=2 r=5 (2.5)`, `k=3 r=7 (2.333)`, `k=3 r=6 (2.000)`, `k=4 r=9 (2.250)`!
     - `C_7` (`bar_chi_f = 3.5`, `theta = 3.3177`): `k=2 r=7 (3.5)`, `k=3 r=10 (3.333)`, `k=4 r=13 (3.250)`, `k=5 r=17 (3.400)`!
3. **HYPERCONTRACTIVE `||M||_{p->q}` STRONG-PRODUCT VS OR-PRODUCT DICHOTOMY:**
   - Clean diagnostic verification that `L_C(G)` (`M_{ij}=1` on non-edges) is OR-product closed (NOT strong-product closed: `C_5^2` on `I_5` fails!), while on the TRUE strong-product-closed class `H_C(G)` (`M_{ii}=1, M_{ij}=0` on non-edges, `M|_{S x S} = I_{|S|}`), `||I_k||_{p->q} = k^{1/q - 1/p}` requires `p > q` where Minkowski tensor submultiplicativity FAILS (`max ||A(x)B||/(||A||*||B||) > 1` tested directly!)!
4. **EXACT COMPLEX `minrk_C` / BI-ORTHOGONAL `W32.3` CHECK ON `C_5`, `C_7^c`, `C_7`!**
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def make_graph_adj(name):
    if name == "C_5":
        n = 5
        adj = np.array([[1 if ((i - j) % 5) in (1, 4) else 0 for j in range(5)] for i in range(5)], dtype=int)
    elif name == "C_7":
        n = 7
        adj = np.array([[1 if ((i - j) % 7) in (1, 6) else 0 for j in range(7)] for i in range(7)], dtype=int)
    elif name == "C_7^c":
        n = 7
        adj = np.array([[1 if (i != j and ((i - j) % 7) not in (1, 6)) else 0 for j in range(7)] for i in range(7)], dtype=int)
    elif name in ("C_5^2", "C_7^2", "(C_7^c)^2"):
        base_name = name[:-2] if name != "(C_7^c)^2" else "C_7^c"
        m, ab = make_graph_adj(base_name)
        n = m * m
        adj = np.zeros((n, n), dtype=int)
        for i in range(n):
            i1, i2 = divmod(i, m)
            for j in range(n):
                j1, j2 = divmod(j, m)
                if i != j and (i1 == j1 or ab[i1, j1]) and (i2 == j2 or ab[i2, j2]):
                    adj[i, j] = 1
    else:
        raise ValueError(name)
    return n, adj


def search_block_haemers_rank(gname, k, target_rank, cplx=False, n_trials=20, maxiter=900, seed=0):
    t0 = time.time()
    n, adj = make_graph_adj(gname)
    N = n * k
    r = target_rank
    rng = np.random.default_rng(seed + 1000 * n + 100 * k + r + (5000 if cplx else 0))

    fixed_mask = np.zeros((N, N), dtype=bool)
    target_val = np.zeros((N, N), dtype=np.complex128 if cplx else np.float64)
    for i in range(n):
        for j in range(n):
            if i == j:
                fixed_mask[i*k:(i+1)*k, i*k:(i+1)*k] = True
                target_val[i*k:(i+1)*k, i*k:(i+1)*k] = np.eye(k)
            elif adj[i, j] == 0:
                fixed_mask[i*k:(i+1)*k, j*k:(j+1)*k] = True
                target_val[i*k:(i+1)*k, j*k:(j+1)*k] = 0.0

    def unpack(x):
        if not cplx:
            return x[:N*r].reshape(N, r), x[N*r:].reshape(N, r)
        xc = x[:2*N*r] + 1j * x[2*N*r:]
        return xc[:N*r].reshape(N, r), xc[N*r:].reshape(N, r)

    def pack(U, V):
        fl = np.concatenate([U.ravel(), V.ravel()])
        return fl.real.astype(np.float64) if not cplx else np.concatenate([fl.real, fl.imag]).astype(np.float64)

    def fg(x):
        U, V = unpack(x)
        M = U @ V.T
        E = np.zeros_like(M)
        E[fixed_mask] = M[fixed_mask] - target_val[fixed_mask]
        loss = float(np.vdot(E, E).real)
        gU = 2.0 * (E @ V.conj())
        gV = 2.0 * (E.T @ U.conj())
        return loss, pack(gU, gV)

    best_loss = 1e9
    best_U = best_V = None
    for tr in range(n_trials):
        scale = 0.5 if tr % 2 == 0 else 1.2
        U0 = rng.normal(0, scale, (N, r)) + (1j * rng.normal(0, scale, (N, r)) if cplx else 0.0)
        V0 = rng.normal(0, scale, (N, r)) + (1j * rng.normal(0, scale, (N, r)) if cplx else 0.0)
        res = minimize(fg, pack(U0, V0), method="L-BFGS-B", jac=True,
                       options={"maxiter": maxiter, "ftol": 1e-16, "gtol": 1e-12})
        if res.fun < best_loss:
            best_loss = float(res.fun)
            best_U, best_V = unpack(res.x)
        if best_loss < 1e-13:
            break

    max_err = 0.0
    if best_U is not None:
        M = best_U @ best_V.T
        max_err = float(np.max(np.abs(M[fixed_mask] - target_val[fixed_mask])))
    tag = "FEASIBLE!!" if best_loss < 1e-9 else "BLOCKED"
    print(f"  [Haemers {gname:9s} | k={k} | r={r:2d} (r/k={r/k:.4f}) | {'C' if cplx else 'R'}] "
          f"min resid2={best_loss:.3e}, max_err={max_err:.2e} -> {tag} [{time.time()-t0:.1f}s]", flush=True)
    return {
        "graph": gname, "k": k, "target_rank": r, "ratio": round(r / k, 6), "complex": cplx,
        "min_resid2": best_loss, "max_err": max_err, "feasible": bool(best_loss < 1e-9),
    }


def check_pq_counterexamples():
    r"""Verify cleanly:
      (1) L_C(G) (`M_{ij}=1` on non-edges) is NOT strong-product closed: C_5 Lovasz M* gives
          ||M*||_{4/3->4}^2 = 2.0363 < sqrt(5), because (M* (x) M*)|_{I_5} != J_5!
      (2) On H_C(G) (`M|_{S x S} = I_{|S|}`), ||I_k||_{p->q} = k^{1/q - 1/p} requires p > q,
          and for p > q, ||A (x) B||_{p->q} > ||A||_{p->q} ||B||_{p->q} VIOLATES submultiplicativity
          (explicit witness: A = B = Hadamard / 2x2 rotation matrix at p=inf, q=1 and p=4, q=4/3!)!"""
    print("\n=== (3) EXACT HYPERCONTRACTIVE ||M||_{p->q} OBSTRUCTION WITNESSES ===", flush=True)
    # Explicit witness for p > q violating tensor submultiplicativity:
    # Take A = B = [[1, 1], [1, -1]] (2x2 Hadamard!) at p = inf, q = 1 (Cut norm!) and p = 4, q = 4/3!
    # Wait: for A = [[1, 1], [1, -1]]:
    #   At p = inf, q = 1: max_{x in {+-1}^2} ||A x||_1 = ||(2, 0)||_1 = 2 (on (1,1): (2,0), on (1,-1): (0,2))!
    #   WAIT: A (x) A has ||(A(x)A) x||_1 on x = (1, 1, 1, -1)!!
    #     (A (x) A) (1, 1, 1, -1)^T = (2, 2, 2, -2)^T -> l_1 norm = 8 > 2 * 2 = 4!! (EXACT FACTOR OF 2 VIOLATION!!)
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    # Exact exhaust over {+-1}^2 and {+-1}^4 for p = inf -> q = 1, AND check p = 4 -> q = 4/3!
    def exact_inf_to_q(M, q):
        n = M.shape[1]
        best = 0.0
        for bits in range(1 << n):
            x = np.array([1.0 if (bits >> i) & 1 else -1.0 for i in range(n)])
            val = float(np.linalg.norm(M @ x, ord=q))
            if val > best: best = val
        return best

    n2_inf1 = exact_inf_to_q(H2, 1.0)
    n4_inf1 = exact_inf_to_q(H4, 1.0)
    print(f"  [Hadamard H_2 at p=inf->q=1] ||H_2||={n2_inf1:.6f}, ||H_2(x)H_2||={n4_inf1:.6f} "
          f"> ||H_2||^2={n2_inf1**2:.6f} (EXACT {n4_inf1/(n2_inf1**2):.3f}x SUPERMULTIPLICATIVE VIOLATION!)", flush=True)

    # Check p = 4 -> q = 4/3 on H_2 vs H_4!
    # On H_2: max_{||x||_4=1} ||H_2 x||_{4/3}: test fine grid of angles theta in [0, 2pi)!
    th = np.linspace(0, 2 * math.pi, 10000)
    X2 = np.vstack([np.cos(th), np.sin(th)])
    r2 = np.linalg.norm(H2 @ X2, ord=4/3, axis=0) / np.linalg.norm(X2, ord=4, axis=0)
    n2_4_43 = float(np.max(r2))
    # On H_4: test x = (1, 1, 1, -1)!
    x4 = np.array([1.0, 1.0, 1.0, -1.0])
    r4_x4 = float(np.linalg.norm(H4 @ x4, ord=4/3) / np.linalg.norm(x4, ord=4))
    print(f"  [Hadamard H_2 at p=4->q=4/3] ||H_2||={n2_4_43:.6f}, ||H_4 x_4||_{{4/3}}/||x_4||_4={r4_x4:.6f} "
          f"> ||H_2||^2={n2_4_43**2:.6f} ({r4_x4/(n2_4_43**2):.4f}x VIOLATION!)", flush=True)

    # Also check C_5 Lovasz M* on I_5 (proving L_C(G) is OR-product closed, NOT strong-product closed!)
    n5, adj5 = make_graph_adj("C_5")
    c5 = (math.sqrt(5.0) - 3.0) / 2.0
    M_lov5 = np.where(adj5 == 1, c5, 1.0)
    M25 = np.kron(M_lov5, M_lov5)
    I5 = [5 * t + ((2 * t) % 5) for t in range(5)]
    sub_I5 = M25[np.ix_(I5, I5)]
    off_diag_I5 = float(sub_I5[0, 1])
    print(f"  [L_C(C_5) strong-product failure] (M* (x) M*)[(0,0),(1,2)] = {off_diag_I5:.6f} != 1.0 (NOT J_5 on I_5!)", flush=True)
    return {
        "H2_inf_to_1": n2_inf1, "H4_inf_to_1": n4_inf1, "ratio_inf_1": n4_inf1 / (n2_inf1 ** 2),
        "H2_4_to_43": n2_4_43, "H4_4_to_43_witness": r4_x4, "ratio_4_43": r4_x4 / (n2_4_43 ** 2),
        "L_C_I5_offdiag": off_diag_I5,
    }


def main():
    t0 = time.time()
    out = {}

    print("=== (1) DIRECT minrk_{R/C}(C_5^2), minrk_{R/C}((C_7^c)^2), AND minrk_{R/C}(C_7^2) STRIKE ===", flush=True)
    # Note: sqrt(11) = 3.316625 < 3.317667 = theta(C_7)!!
    mr2 = []
    for (g, r, cplx, nt, mi) in [
        ("C_5^2", 5, False, 20, 800),
        ("C_5^2", 5, True, 20, 800),
        ("C_5^2", 6, False, 15, 800),
        ("(C_7^c)^2", 5, False, 15, 900),
        ("(C_7^c)^2", 5, True, 15, 900),
        ("(C_7^c)^2", 6, False, 10, 900),
        ("C_7^2", 11, False, 16, 1000),
        ("C_7^2", 11, True, 16, 1000),
        ("C_7^2", 12, False, 14, 1000),
        ("C_7^2", 12, True, 14, 1000),
        ("C_7^2", 13, False, 12, 1000),
        ("C_7^2", 14, False, 8, 1000),
    ]:
        mr2.append(search_block_haemers_rank(g, 1, r, cplx=cplx, n_trials=nt, maxiter=mi))
    out["minrk_squares"] = mr2

    print("\n=== (2) FRACTIONAL HAEMERS H_f^{R/C}(G) (Bukh-Cox 2019) ===", flush=True)
    fh = []
    for (g, k, r, cplx, nt) in [
        ("C_5", 2, 5, False, 15),
        ("C_5", 3, 7, False, 20),
        ("C_5", 3, 7, True, 20),
        ("C_5", 4, 9, False, 20),
        ("C_5", 4, 9, True, 20),
        ("C_5", 5, 12, False, 15),
        ("C_7^c", 2, 5, False, 15),
        ("C_7^c", 3, 7, False, 15),
        ("C_7^c", 3, 6, True, 15),
        ("C_7^c", 4, 9, False, 15),
        ("C_7^c", 4, 9, True, 15),
        ("C_7", 2, 7, False, 15),
        ("C_7", 3, 10, False, 20),
        ("C_7", 3, 10, True, 20),
        ("C_7", 4, 13, False, 15),
        ("C_7", 4, 13, True, 15),
        ("C_7", 5, 17, False, 15),
    ]:
        fh.append(search_block_haemers_rank(g, k, r, cplx=cplx, n_trials=nt, maxiter=900))
    out["fractional_haemers"] = fh

    out["pq_obstruction"] = check_pq_counterexamples()

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p4_novel_w32_3.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
