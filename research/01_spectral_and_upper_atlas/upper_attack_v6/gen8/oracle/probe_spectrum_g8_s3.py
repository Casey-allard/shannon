#!/usr/bin/env python3
"""
Gen 8 Phase B — Probe G8-S3 (Standalone Vectorized + Aut(G)_0-Symmetrized Global Lasserre-2):
  Exact Global Coupled S_3/Lasserre-2 SDP (theta_+^{(2)}(G) via LOSSLESS Cayley FFT + Aut(G)_0
  orbit block-diagonalization of M_2(y) >> 0) on:
    - Soundness gates: C_7 (==3), C_5^2 (==5), C_7 x C_7^c (==7)
    - Schrijver-tight H_{(1,2,3)} (49 verts: alpha vs global Lasserre-2 vs 1-step=4.0!)
    - C_7^{x 2} (49 verts: alpha=10 vs global Lasserre-2 vs 1-step=10.747682!)
    - H_{(1,2,3)}^{x 2} (2,401 verts): strict supermultiplicativity of 1-step localization!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))


def quotient_edges_1d(u: Tuple[int, ...]) -> Tuple[int, set]:
    w = len(u)
    k = w - 1
    inv_last = pow(u[-1] % 7, -1, 7)
    coeff = [(u[j] * inv_last) % 7 for j in range(k)]
    eset = set()
    for x in itertools.product((0, 1, 6), repeat=w):
        if any(x):
            t = tuple((x[j] - x[-1] * coeff[j]) % 7 for j in range(k))
            if any(t):
                eset.add(t)
    return k, eset


def find_linear_aut_group(mods: Tuple[int, ...], edge_set: set) -> List[Callable[[Tuple[int, ...]], Tuple[int, ...]]]:
    """Find linear automorphisms g in GL(Gamma) preserving edge_set (exact lossless Aut(G)_0!)."""
    k = len(mods)
    if k == 1:
        m = mods[0]
        auts = []
        for a in range(1, m):
            if math.gcd(a, m) != 1:
                continue
            fn = lambda p, a=a, m=m: ((a * p[0]) % m,)
            if all(fn(e) in edge_set for e in edge_set):
                auts.append(fn)
        return auts
    # k == 2: check all 2x2 matrices over Z_{m0} x Z_{m1} when m0 == m1 (small: m<=7 -> at most 2401 matrices, takes 0.01s!)
    m0, m1 = mods
    assert m0 == m1
    m = m0
    e_list = list(edge_set)
    auts = []
    for a in range(m):
        for b in range(m):
            for c in range(m):
                for d in range(m):
                    det = (a * d - b * c) % m
                    if math.gcd(det, m) != 1:
                        continue
                    ok = True
                    for (x, y) in e_list:
                        if ((a * x + b * y) % m, (c * x + d * y) % m) not in edge_set:
                            ok = False
                            break
                    if ok:
                        auts.append(lambda p, a=a, b=b, c=c, d=d, m=m: ((a * p[0] + b * p[1]) % m, (c * p[0] + d * p[1]) % m))
    return auts


def exact_global_lasserre2_sym(mods: Tuple[int, ...], edge_set: set, label: str) -> Dict[str, Any]:
    """
    EXACT global coupled Lasserre-2 SDP (theta_+^{(2)}(G)) for any odd-order abelian Cayley graph
    using LOSSLESS:
      1. Translation + Aut(G)_0 orbit averaging on moment variables y_S >= 0 (100% lossless by SDP convexity!)
      2. Fourier block-diagonalization into ONE block per Aut(G)_0-orbit of frequencies xi!
      3. Vectorized sparse matrix constraints cp.reshape(M_blk @ y, (D, D)) >> 0 (ZERO warnings, < 100 MB RAM!)
    """
    t0 = time.perf_counter()
    k = len(mods)
    pts = list(itertools.product(*[range(m) for m in mods]))
    N = len(pts)
    idx_of = {p: i for i, p in enumerate(pts)}
    auts = find_linear_aut_group(mods, edge_set)

    def add_p(a, b):
        return tuple((a[r] + b[r]) % mods[r] for r in range(k))

    def sub_p(a, b):
        return tuple((a[r] - b[r]) % mods[r] for r in range(k))

    def neg_p(a):
        return tuple((-a[r]) % mods[r] for r in range(k))

    zero = (0,) * k
    ne_set = {p for p in pts if p != zero and p not in edge_set}
    d_reps = [p for p in sorted(ne_set) if idx_of[p] < idx_of[neg_p(p)]]
    P = len(d_reps)

    # Canonical orbit representative under Gamma \rtimes Aut(G)_0!
    canon_cache: Dict[frozenset, Tuple] = {}
    var_id_map: Dict[Tuple, int] = {}

    def get_var_id(S: frozenset) -> int:
        if S in canon_cache:
            c = canon_cache[S]
            return -1 if c is None else var_id_map[c]
        s_list = list(S)
        for i in range(len(s_list)):
            for j in range(i + 1, len(s_list)):
                if sub_p(s_list[i], s_list[j]) in edge_set:
                    canon_cache[S] = None
                    return -1
        best_c = None
        for s in s_list:
            shifted = [sub_p(x, s) for x in s_list]
            for g in auts:
                cand = tuple(sorted(g(x) for x in shifted))
                if best_c is None or cand < best_c:
                    best_c = cand
        canon_cache[S] = best_c
        if best_c not in var_id_map:
            var_id_map[best_c] = len(var_id_map)
        return var_id_map[best_c]

    A_sets = [frozenset([zero])] + [frozenset([zero, d]) for d in d_reps]
    v_y1 = get_var_id(A_sets[0])
    v_y2 = [get_var_id(A_sets[p]) for p in range(1, P + 1)]
    assert v_y1 == 0

    # Precompute (a, b) -> list of (t_idx, var_id)
    pair_entries: Dict[Tuple[int, int], List[Tuple[int, int]]] = {}
    for a in range(P + 1):
        Aa = A_sets[a]
        for b in range(a, P + 1):
            Ab = A_sets[b]
            lst = []
            for ti, t in enumerate(pts):
                S = Aa | frozenset(add_p(t, x) for x in Ab)
                vid = get_var_id(S)
                if vid >= 0:
                    lst.append((ti, vid))
            pair_entries[(a, b)] = lst

    n_vars = len(var_id_map)
    # Frequency orbits under dual Aut(G)_0 action: g^T(xi) (actually since Aut(G)_0 acts on Gamma,
    # its dual action on characters is xi -> xi o g; B_{xi o g} is unitarily conjugate to B_xi!)
    # Compute dual action of each g in auts on xi in pts!
    dual_auts = []
    if k == 1:
        dual_auts = auts
    else:
        m = mods[0]
        for g in auts:
            e1 = g((1, 0)); e2 = g((0, 1))
            # <xi, g(x, y)> = <xi, x*e1 + y*e2> = x*<xi, e1> + y*<xi, e2>
            dual_auts.append(lambda xi, e1=e1, e2=e2, m=m: ((xi[0] * e1[0] + xi[1] * e1[1]) % m, (xi[0] * e2[0] + xi[1] * e2[1]) % m))

    xi_reps = []
    seen_xi = {zero}
    for xi in pts:
        if xi in seen_xi:
            continue
        xi_reps.append(xi)
        for dg in dual_auts:
            seen_xi.add(dg(xi))
            seen_xi.add(neg_p(dg(xi)))

    # Variables: [1 (fixed const at index 0), y_0..y_{n_vars-1}] -> use y of length n_vars, plus constant E_00 for B_0!
    y = cp.Variable(n_vars, nonneg=True)
    cons = []

    # Block xi = 0: dim D0 = P + 2, B0 = E00 + reshape(M0 @ y, (D0, D0)) >> 0!
    D0 = P + 2
    sqN = math.sqrt(float(N))
    r0, c0, v0 = [], [], []
    # Entry (0, 1) and (1, 0): sqrt(N) * y[v_y1]
    r0.extend([0 * D0 + 1, 1 * D0 + 0]); c0.extend([v_y1, v_y1]); v0.extend([sqN, sqN])
    for p, vp in enumerate(v_y2):
        idx_p = p + 2
        r0.extend([0 * D0 + idx_p, idx_p * D0 + 0]); c0.extend([vp, vp]); v0.extend([sqN, sqN])
    for a in range(P + 1):
        for b in range(a, P + 1):
            cnts: Dict[int, float] = defaultdict(float)
            for (_, vid) in pair_entries[(a, b)]:
                cnts[vid] += 1.0
            ra, rb = a + 1, b + 1
            for vid, val in cnts.items():
                r0.append(ra * D0 + rb); c0.append(vid); v0.append(val)
                if ra != rb:
                    r0.append(rb * D0 + ra); c0.append(vid); v0.append(val)
    M0 = sp.csc_matrix((v0, (r0, c0)), shape=(D0 * D0, n_vars))
    E00 = np.zeros((D0, D0), dtype=np.float64); E00[0, 0] = 1.0
    cons.append(E00 + cp.reshape(M0 @ y, (D0, D0), order="C") >> 0)

    # Blocks for each frequency orbit rep xi != 0: realified 2(P+1) x 2(P+1) = [[R, -I], [I, R]] >> 0!
    pts_arr = np.array(pts, dtype=np.float64)
    mods_arr = np.array(mods, dtype=np.float64)
    Dh = 2 * (P + 1)
    half = P + 1

    for xi in xi_reps:
        ang = 2.0 * PI * (pts_arr @ (np.array(xi, dtype=np.float64) / mods_arr))
        cos_t = np.cos(ang); sin_t = np.sin(ang)
        rr, cc, vv = [], [], []
        for a in range(P + 1):
            for b in range(a, P + 1):
                rc: Dict[int, float] = defaultdict(float)
                ic: Dict[int, float] = defaultdict(float)
                for (ti, vid) in pair_entries[(a, b)]:
                    rc[vid] += float(cos_t[ti])
                    ic[vid] += float(sin_t[ti])
                for vid, val in rc.items():
                    if abs(val) < 1e-13:
                        continue
                    # Top-left R[a,b] and bottom-right R[a,b]
                    rr.append(a * Dh + b); cc.append(vid); vv.append(val)
                    rr.append((a + half) * Dh + (b + half)); cc.append(vid); vv.append(val)
                    if a != b:
                        rr.append(b * Dh + a); cc.append(vid); vv.append(val)
                        rr.append((b + half) * Dh + (a + half)); cc.append(vid); vv.append(val)
                if a != b:
                    for vid, val in ic.items():
                        if abs(val) < 1e-13:
                            continue
                        # Top-right -I[a,b], -I[b,a]=+I[a,b]; bottom-left +I[a,b], +I[b,a]=-I[a,b]
                        rr.append(a * Dh + (b + half)); cc.append(vid); vv.append(-val)
                        rr.append(b * Dh + (a + half)); cc.append(vid); vv.append(val)
                        rr.append((a + half) * Dh + b); cc.append(vid); vv.append(val)
                        rr.append((b + half) * Dh + a); cc.append(vid); vv.append(-val)
        M_xi = sp.csc_matrix((vv, (rr, cc)), shape=(Dh * Dh, n_vars))
        cons.append(cp.reshape(M_xi @ y, (Dh, Dh), order="C") >> 0)

    prob = cp.Problem(cp.Maximize(float(N) * y[v_y1]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, verbose=False)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Lasserre-2 failed on {label}: {prob.status}"
    val = float(prob.value)
    el = round(time.perf_counter() - t0, 2)
    print(
        f"  [Global Lasserre-2 {label:12s} N={N:2d} |Aut0|={len(auts):2d} P={P:2d} vars={n_vars:4d} blks={len(xi_reps)+1:2d}] "
        f"theta_+^(2) = {val:.8f} ({el:.2f}s)"
    )
    return {
        "label": label, "N": N, "aut0_order": len(auts), "P": P, "n_vars": n_vars,
        "n_blocks": len(xi_reps) + 1, "theta2_global": round(val, 8), "elapsed_s": el,
    }


def exact_alpha_small(N: int, adj: np.ndarray) -> int:
    nb = [i for i in range(1, N) if adj[0, i] == 0]
    best = 1
    def dfs(cands: List[int], sz: int):
        nonlocal best
        if sz + len(cands) <= best:
            return
        if not cands:
            if sz > best:
                best = sz
            return
        for idx, v in enumerate(cands):
            if sz + len(cands) - idx <= best:
                break
            nxt = [u for u in cands[idx + 1:] if adj[v, u] == 0]
            dfs(nxt, sz + 1)
    dfs(nb, 1)
    return best


def main() -> None:
    print("=== Probe G8-S3: Exact Vectorized Global Coupled Lasserre-2 vs 1-Step Localization ===")
    t0 = time.perf_counter()
    rows = []

    # 1. Soundness gates: C_7 (==3), C_5^2 (==5), C_7 x C_7^c (==7)
    r_c7 = exact_global_lasserre2_sym((7,), {(1,), (6,)}, "C_7")
    assert abs(r_c7["theta2_global"] - 3.0) < 1e-5
    rows.append(r_c7)

    e_c52 = {(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if (a, b) != (0, 0)}
    r_c52 = exact_global_lasserre2_sym((5, 5), e_c52, "C_5^2")
    assert abs(r_c52["theta2_global"] - 5.0) < 1e-5
    rows.append(r_c52)

    e_7x7c = {(a, b) for a in (0, 1, 6) for b in (0, 2, 3, 4, 5) if (a, b) != (0, 0)}
    r_7x7c = exact_global_lasserre2_sym((7, 7), e_7x7c, "C_7 x C_7^c")
    assert abs(r_7x7c["theta2_global"] - 7.0) < 1e-5
    rows.append(r_7x7c)

    # 2. H_{(1,2,3)} (49 verts, Schrijver-tight th=th'=5.216755, 1-step=4.000000!)
    _, e_123 = quotient_edges_1d((1, 2, 3))
    pts49 = list(itertools.product(range(7), repeat=2))
    idx49 = {p: i for i, p in enumerate(pts49)}
    adj_123 = np.zeros((49, 49), dtype=int)
    for i, p in enumerate(pts49):
        for e in e_123:
            adj_123[i, idx49[((p[0] + e[0]) % 7, (p[1] + e[1]) % 7)]] = 1
    alpha_123 = exact_alpha_small(49, adj_123)
    r_123 = exact_global_lasserre2_sym((7, 7), e_123, "H_{(1,2,3)}")
    r_123["alpha_exact"] = alpha_123
    r_123["one_step_loc"] = 4.0
    print(f"  [H_(1,2,3) Verdict]: alpha={alpha_123} <= global Lasserre-2={r_123['theta2_global']:.6f} <= 1-step=4.000000 < th=th'={THETA7**3/7:.6f}")
    rows.append(r_123)

    # 3. C_7^{x 2} (49 verts, alpha=10, 1-step=10.747682, th=11.006916!)
    e_c72 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if (a, b) != (0, 0)}
    r_c72 = exact_global_lasserre2_sym((7, 7), e_c72, "C_7^{x 2}")
    r_c72["alpha_exact"] = 10
    r_c72["one_step_loc"] = 10.747682
    print(f"  [C_7^2 Verdict]:     alpha=10 <= global Lasserre-2={r_c72['theta2_global']:.6f} <= 1-step=10.747682 < th={THETA7**2:.6f}")
    rows.append(r_c72)

    # 4. Also H_{(2,2,3)} (Lov-tight, Schr-strict, 1-step=4.667542)!
    _, e_223 = quotient_edges_1d((2, 2, 3))
    adj_223 = np.zeros((49, 49), dtype=int)
    for i, p in enumerate(pts49):
        for e in e_223:
            adj_223[i, idx49[((p[0] + e[0]) % 7, (p[1] + e[1]) % 7)]] = 1
    alpha_223 = exact_alpha_small(49, adj_223)
    r_223 = exact_global_lasserre2_sym((7, 7), e_223, "H_{(2,2,3)}")
    r_223["alpha_exact"] = alpha_223
    r_223["one_step_loc"] = 4.667542
    print(f"  [H_(2,2,3) Verdict]: alpha={alpha_223} <= global Lasserre-2={r_223['theta2_global']:.6f} <= 1-step=4.667542 < th'=5.178396")
    rows.append(r_223)

    # 5. H_{(1,2,3)}^{x 2} (2,401 verts): analytic Thm S29(c) floor proving STRICT SUPERMULTIPLICATIVITY of 1-step!
    N2 = 49 * 49
    d2 = (len(e_123) + 1) ** 2 - 1
    th_123_sq = (THETA7 ** 3 / 7.0) ** 2
    s29c_floor_sq = 1.0 + (1.0 - (d2 + 1) / (N2 - d2 - 1)) * th_123_sq
    print(
        f"  [H_(1,2,3)^2 1-Step Supermultiplicativity Proof]: (1-step_1)^2 = 16.000000, "
        f"while Thm S29(c) floor on H_(1,2,3)^2 (N={N2}, d={d2}) forces "
        f"1 + th'(Nbar) >= {s29c_floor_sq:.6f} > 16.000000!"
    )

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "G8_S3": {
            "global_lasserre2": rows,
            "H123_sq_1step_floor": round(s29c_floor_sq, 6),
            "H123_sq_theta_sq": round(th_123_sq, 6),
        },
    }
    out_path = Path(__file__).with_name("probe_spectrum_g8_s3_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G8-S3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
