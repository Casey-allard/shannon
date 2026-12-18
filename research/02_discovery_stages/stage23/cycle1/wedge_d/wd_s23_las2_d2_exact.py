r"""Stage 23 Cycle 1 - Wedge D Strike D1-C:
Exact Midpoint-Fourier Real-Symmetric Level-2 Lasserre Las_2(C_7^2) (and C_5^2, (C_7^c)^2 calibration)
+ B_3-Symmetrized Las_2(C_7^3) Feasibility & Sub-block Analysis!

Key Theorem (Midpoint-Fourier Reality for Odd-Order Cayley Graphs):
  Since 7 is odd, every unordered non-adjacent pair {x, y} in Z_7^d has a unique midpoint
  c = 4(x + y) mod 7 and half-difference +-h = +-4(y - x) mod 7.
  Under Z_7^d translations + inversion symmetry (y_{-I} = y_I), the full Las_2 moment matrix M_2
  block-diagonalizes LOSSLESSLY into REAL SYMMETRIC matrices hat{M_2}(k) indexed by B_d-orbits of k in Z_7^d!
"""

import itertools
import json
import math
import os
import time
import numpy as np
import scipy.sparse as sp
import cvxpy as cp

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def solve_las2_midpoint_fourier(name, n_mod, d, edge_diffs_1d, nonneg_4pt=True, solver="CLARABEL"):
    r"""Exact lossless Midpoint-Fourier Real-Symmetric Las_2 for Cay(Z_{n_mod}, edge_diffs_1d)^{boxtimes d}
    (n_mod odd)."""
    t0 = time.time()
    inv2 = (n_mod + 1) // 2  # 2^{-1} mod n_mod (3 for 5, 4 for 7)
    edge_set_1d = set(edge_diffs_1d) | {0}
    verts = list(itertools.product(range(n_mod), repeat=d))
    N = len(verts)

    def is_adj(u, v):
        return u != v and all(((a - b) % n_mod) in edge_set_1d for a, b in zip(u, v))

    # Build half-differences H_half: one rep h from {h, -h} with 2h notin N[0] (i.e. {0, 2h} non-edge)
    h_list = []
    seen_h = set()
    for h in verts:
        if h == (0,) * d or h in seen_h:
            continue
        two_h = tuple((2 * x) % n_mod for x in h)
        if not is_adj((0,) * d, two_h):
            neg_h = tuple((-x) % n_mod for x in h)
            seen_h.add(h)
            seen_h.add(neg_h)
            h_list.append(h)
    m_h = len(h_list)
    # States: 0 = singleton {0}, 1..m_h = pair {-h, +h}
    n_st = 1 + m_h

    # Fast canonicalization of ANY independent set U (size 1, 2, 3, or 4) under Z_{n_mod}^d x B_d!
    # Shift each u in U to 0, sort remaining vectors, canonicalize under B_d!
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product([1, -1], repeat=d))

    def canon_iset(U_set):
        U = sorted(U_set)
        sz = len(U)
        if sz == 1:
            return (1,)
        best = None
        for u0 in U:
            shifted = [tuple((v[j] - u0[j]) % n_mod for j in range(d)) for v in U if v != u0]
            # Apply all B_d elements
            for p in perms:
                for s in signs:
                    img = tuple(sorted(
                        tuple((s[j] * v[p[j]]) % n_mod for j in range(d)) for v in shifted
                    ))
                    if best is None or img < best:
                        best = img
        return (sz, best)

    # Enumerate ALL (a, b, c) pairs -> variable orbit ID!
    # Also verify exact symmetry y(I(a,0) u I(b,c)) == y(I(a,0) u I(b,-c))!
    var_map = {}  # canon_key -> var_id (0 = size-1 singleton y_1!)
    var_map[(1,)] = 0

    def state_set(a, c):
        if a == 0:
            return (c,)
        h = h_list[a - 1]
        p1 = tuple((c[j] - h[j]) % n_mod for j in range(d))
        p2 = tuple((c[j] + h[j]) % n_mod for j in range(d))
        return (p1, p2)

    # Precompute for each (a, b) with a <= b, list of (c_idx, var_id)!
    # Note: to avoid slowness, cache canon_iset by sorted tuple of shifted diffs
    canon_cache = {}
    ab_entries = {}
    for a in range(n_st):
        Sa = state_set(a, (0,) * d)
        for b in range(a, n_st):
            entries = []
            for ci, c in enumerate(verts):
                Sb = state_set(b, c)
                U = set(Sa) | set(Sb)
                # Check if U is an independent set!
                U_list = list(U)
                ok = True
                for i in range(len(U_list)):
                    for j in range(i + 1, len(U_list)):
                        if is_adj(U_list[i], U_list[j]):
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    continue
                U_key = tuple(sorted(U))
                if U_key not in canon_cache:
                    canon_cache[U_key] = canon_iset(U)
                ck = canon_cache[U_key]
                if ck not in var_map:
                    var_map[ck] = len(var_map)
                entries.append((ci, var_map[ck]))
            ab_entries[(a, b)] = entries

    n_vars = len(var_map)
    cnt_by_sz = {}
    for ck in var_map:
        cnt_by_sz[ck[0]] = cnt_by_sz.get(ck[0], 0) + 1
    print(
        f"[Las_2 {name}] N={N}, m_h={m_h}, n_st={n_st}, total_orbs={n_vars}, by_size={cnt_by_sz} (enum {time.time()-t0:.2f}s)",
        flush=True,
    )

    # Representative frequencies k in Z_{n_mod}^d modulo B_d!
    k_orbs = {}
    for k in verts:
        ck = tuple(sorted(min(x, (-x) % n_mod) for x in k))
        if ck not in k_orbs:
            k_orbs[ck] = k
    k_reps = sorted(k_orbs.values())

    # Precompute cos(2*pi*(k . c) / n_mod) for each k_rep and c in verts!
    v_arr = np.array(verts, dtype=np.int64)
    y_var = cp.Variable(n_vars, nonneg=nonneg_4pt)
    cons = []
    # Also force sizes 1, 2, 3 >= 0 even if nonneg_4pt=False
    if not nonneg_4pt:
        s123 = [vid for ck, vid in var_map.items() if ck[0] <= 3]
        cons.append(y_var[s123] >= 0)

    # Build sparse matrices S_k for each frequency orbit k_rep!
    blk_mats = []
    for k in k_reps:
        k_arr = np.array(k, dtype=np.int64)
        cos_c = np.cos(2.0 * math.pi * (v_arr @ k_arr) / n_mod)
        sin_c = np.sin(2.0 * math.pi * (v_arr @ k_arr) / n_mod)

        is_k0 = all(x == 0 for x in k)
        dim_k = n_st + 1 if is_k0 else n_st
        off = 1 if is_k0 else 0
        # Accumulate into dict (row, col, vid) -> val
        acc = {}
        if is_k0:
            # Cross terms with apex 0: (0, 1) = sqrt(N)*y_1, (0, 1+h) = sqrt(N)*y_{0, 2h}
            sqN = math.sqrt(float(N))
            acc[(0, 1, 0)] = sqN
            acc[(1, 0, 0)] = sqN
            for hi, h in enumerate(h_list):
                U2 = tuple(sorted([(0,) * d, tuple((2 * x) % n_mod for x in h)]))
                vid2 = var_map[canon_iset(U2)]
                acc[(0, 2 + hi, vid2)] = sqN
                acc[(2 + hi, 0, vid2)] = sqN

        for a in range(n_st):
            for b in range(a, n_st):
                # Verify sine sums to ~0 per orbit!
                v_cos = {}
                v_sin = {}
                for ci, vid in ab_entries[(a, b)]:
                    v_cos[vid] = v_cos.get(vid, 0.0) + cos_c[ci]
                    v_sin[vid] = v_sin.get(vid, 0.0) + sin_c[ci]
                for vid, sv in v_sin.items():
                    assert abs(sv) < 1e-10, f"Imaginary nonzero {sv} at k={k}, a={a}, b={b}"
                ra, rb = a + off, b + off
                for vid, cv in v_cos.items():
                    if abs(cv) > 1e-14:
                        acc[(ra, rb, vid)] = acc.get((ra, rb, vid), 0.0) + cv
                        if ra != rb:
                            acc[(rb, ra, vid)] = acc.get((rb, ra, vid), 0.0) + cv

        rows = [r * dim_k + c for (r, c, vid) in acc.keys()]
        cols = [vid for (r, c, vid) in acc.keys()]
        vals = list(acc.values())
        Sk = sp.csc_matrix((vals, (rows, cols)), shape=(dim_k * dim_k, n_vars))
        Mk = cp.reshape(Sk @ y_var, (dim_k, dim_k), order="C")
        if is_k0:
            E00 = np.zeros((dim_k, dim_k))
            E00[0, 0] = 1.0
            cb = (E00 + Mk >> 0)
        else:
            cb = (Mk >> 0)
        cons.append(cb)
        blk_mats.append((is_k0, dim_k, Sk, cb))

    prob = cp.Problem(cp.Maximize(float(N) * y_var[0]), cons)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    else:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)

    # Rigorous dual UB certification!
    c_vec = np.zeros(n_vars)
    c_vec[0] = float(N)
    const_d = 0.0
    for is_k0, dim_k, Sk, cb in blk_mats:
        Zk = cb.dual_value
        Zk = 0.5 * (Zk + Zk.T)
        vals, vecs = np.linalg.eigh(Zk)
        Zk_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
        if is_k0:
            const_d += float(Zk_psd[0, 0])
        c_vec += Sk.T @ Zk_psd.reshape(-1)
    pad = float(np.sum(np.maximum(c_vec, 0.0))) if nonneg_4pt else float(np.sum(np.abs(c_vec)))
    dual_ub = const_d + pad

    res = {
        "graph": name,
        "N": N,
        "n_k_blocks": len(k_reps),
        "max_block_dim": n_st + 1,
        "n_vars": n_vars,
        "orbs_by_size": cnt_by_sz,
        "nonneg_4pt": nonneg_4pt,
        "status": str(prob.status),
        "primal_val": float(prob.value),
        "dual_cert_ub": dual_ub,
        "elapsed_s": time.time() - t0,
    }
    print(
        f"  => [Las_2 {name:10s} nn={nonneg_4pt}] status={prob.status}, val={prob.value:.8f}, "
        f"dual_cert_ub={dual_ub:.8f} ({time.time()-t0:.2f}s)",
        flush=True,
    )
    return res


def main():
    out = []
    for name, nm, d, ed in [
        ("C_5^2", 5, 2, [1, 4]),
        ("(C_7^c)^2", 7, 2, [2, 3, 4, 5]),
        ("C_7^2", 7, 2, [1, 6]),
    ]:
        out.append(solve_las2_midpoint_fourier(name, nm, d, ed, nonneg_4pt=True))
        out.append(solve_las2_midpoint_fourier(name, nm, d, ed, nonneg_4pt=False))
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_las2_d2_exact.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved exact Las_2 d=2 calibration to {out_path}", flush=True)


if __name__ == "__main__":
    main()
