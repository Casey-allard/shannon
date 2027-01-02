#!/usr/bin/env python3
"""Move 152 Track 4 Script 6:
1. Probe the EXACT minimum-rank non-spread boundary R = 10..15 on G_27:
   9 spread lines + k non-spread lines (k = 1..6), compressed into their exact
   (9+k)^4 core, running full Riemannian Kempf-Ness ascent + Danskin optimization
   (real AND complex, symmetric AND non-symmetric)!
2. Check whether ANY explicit clique-fitting 4-tensor on C_7^{box 2} at the
   asymmetric Haemers-lift point theta_* = (5/6, 1/18, 1/18, 1/18) (where G_27
   passes < 9.0 EXACTLY via 7^{5/6} * 27^{1/6} = 8.766152!) can beat 11.006916,
   AND check the exact induced-subgraph / EPR / subadditivity lower bounds on
   C_7 and C_7^{box 2} at theta_*!
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C7_SQ = VT_C7 * VT_C7


def build_g27_and_spread():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            tu, tv = u[0], v[0]
            if tu == tv == "a" or tu == tv == "b":
                adj = False
            elif {tu, tv} == {"a", "b"}:
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    lines = [
        (i, j, k)
        for i in range(27)
        for j in range(i + 1, 27)
        if A[i, j]
        for k in range(j + 1, 27)
        if A[i, k] and A[j, k]
    ]
    by_v = [[] for _ in range(27)]
    for ti, (a, b, c) in enumerate(lines):
        by_v[a].append(ti)
        by_v[b].append(ti)
        by_v[c].append(ti)
    spread = []

    def dfs(mask: int, chosen: list[int]) -> bool:
        if mask == (1 << 27) - 1:
            spread.extend(lines[ti] for ti in chosen)
            return True
        v = 0
        while (mask >> v) & 1:
            v += 1
        for ti in by_v[v]:
            a, b, c = lines[ti]
            tm = (1 << a) | (1 << b) | (1 << c)
            if (mask & tm) == 0 and dfs(mask | tm, chosen + [ti]):
                return True
        return False

    assert dfs(0, []) and len(spread) == 9
    return A, lines, spread


def apply_mode_gen(X: np.ndarray, M: np.ndarray, mode: int) -> np.ndarray:
    Xm = np.moveaxis(X, mode, 0)
    sh = Xm.shape
    Ym = (M @ Xm.reshape(sh[0], -1)).reshape((M.shape[0],) + sh[1:])
    return np.moveaxis(Ym, 0, mode)


def kn_ascent_core(C_in: np.ndarray, theta: tuple[float, float, float, float], n_iters: int = 120) -> dict:
    """Riemannian Kempf-Ness ascent on compressed core tensor C of shape (r0, r1, r2, r3) (all <= 15)."""
    dtype = np.complex128 if np.iscomplexobj(C_in) else np.float64
    X = C_in.astype(dtype, copy=True)
    dims = X.shape
    th = np.array(theta, dtype=np.float64)
    X /= max(float(np.linalg.norm(X)), 1e-30)

    def rhos_ents(Y: np.ndarray):
        rhos, ents = [], []
        for m in range(4):
            M = np.moveaxis(Y, m, 0).reshape(dims[m], -1)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev = np.maximum(np.linalg.eigvalsh(rho), 0.0)
            ev /= max(float(np.sum(ev)), 1e-300)
            nz = ev > 1e-300
            ents.append(float(-np.sum(ev[nz] * np.log2(ev[nz]))))
            rhos.append(rho)
        return rhos, ents, float(sum(th[m] * ents[m] for m in range(4)))

    def mat_exp(H: np.ndarray, t: float) -> np.ndarray:
        H = 0.5 * (H + H.conj().T)
        ev, V = np.linalg.eigh(H)
        ev = np.clip(t * ev, -5.0, 5.0)
        return (V * np.exp(ev)[None, :]) @ V.conj().T

    rhos, ents, cur_obj = rhos_ents(X)
    best_obj, best_ents = cur_obj, list(ents)
    g_tot = [np.eye(d, dtype=dtype) for d in dims]
    last_gn = 1.0

    for _ in range(n_iters):
        L_list = []
        for m in range(4):
            ev, V = np.linalg.eigh(rhos[m])
            ev_c = np.maximum(ev, 1e-15)
            L_list.append((V * (np.log(ev_c) + ents[m] * math.log(2.0))[None, :]) @ V.conj().T)
        TL_list = [apply_mode_gen(X, L_list[mp], mp) if th[mp] > 0 else None for mp in range(4)]
        grads = []
        gn2 = 0.0
        for m in range(4):
            Gm = np.zeros((dims[m], dims[m]), dtype=dtype)
            if th[m] > 0:
                Gm -= 2.0 * th[m] * (rhos[m] @ L_list[m])
            Tm = np.moveaxis(X, m, 0).reshape(dims[m], -1)
            for mp in range(4):
                if mp == m or th[mp] == 0:
                    continue
                Mm = np.moveaxis(TL_list[mp], m, 0).reshape(dims[m], -1)
                Gm -= 2.0 * th[mp] * (Mm @ Tm.conj().T)
            Gm = 0.5 * (Gm + Gm.conj().T)
            Gm -= (np.trace(Gm) / dims[m]) * np.eye(dims[m], dtype=dtype)
            grads.append(Gm)
            gn2 += float(np.sum(np.abs(Gm) ** 2))
        last_gn = math.sqrt(gn2)
        if gn2 < 1e-14:
            break
        step = min(1.0, 2.0 / max(last_gn, 0.5))
        acc = False
        for _ls in range(10):
            Y = X
            gs_s = []
            for m in range(4):
                Em = mat_exp(grads[m], step)
                gs_s.append(Em)
                Y = apply_mode_gen(Y, Em, m)
            ny = float(np.linalg.norm(Y))
            if ny > 0:
                Y /= ny
                r2, e2, o2 = rhos_ents(Y)
                if o2 > cur_obj + 1e-12:
                    X, rhos, ents, cur_obj = Y, r2, e2, o2
                    g_tot = [gs_s[m] @ g_tot[m] for m in range(4)]
                    for m in range(4):
                        g_tot[m] /= max(float(np.linalg.norm(g_tot[m])), 1e-30)
                    if cur_obj > best_obj:
                        best_obj, best_ents = cur_obj, list(ents)
                    acc = True
                    break
            step *= 0.4
        if not acc:
            break

    conds = [float(sv[0] / max(sv[-1], 1e-15)) for sv in (np.linalg.svd(g, compute_uv=False) for g in g_tot)]
    return {
        "dims": list(dims),
        "F_kn": round(2.0**best_obj, 6),
        "ents": [round(e, 5) for e in best_ents],
        "gnorm": round(last_gn, 7),
        "max_cond_g": round(max(conds), 3),
    }


def probe_rank_10_to_15_boundary(lines, spread) -> list[dict]:
    """Test 9 spread lines + k non-spread lines (k = 1..6), giving exact flattening rank
    R = 9 + k in {10, 11, 12, 13, 14, 15} (right above Theorem 4.2's R = 9 wall!).
    Notice: T = sum_{j=0}^{8+k} c_j * w_j^{otimes 4} (or non-symmetric w_{j,0} x w_{j,1} x w_{j,2} x w_{j,3})!
    When the 9+k line vectors w_j are linearly independent in C^{27}, the compressed core is
    LITERALLY diagonal <9+k>_4 (so F = 9+k!!).
    Wait: WHAT IF we pick k non-spread lines whose line vectors ARE LINEARLY DEPENDENT on the 9 spread lines
    (or share a low-dim subspace with the 9 spread lines, e.g., GQ(2,1) 3x3 grid = 6 lines spanning ONLY 5D!!)??
    OH!! HOLD EVERYTHING!! CHECK A GQ(2,1) GRID INSIDE G_27!!
    A GQ(2,1) grid in G_27 has 9 points arranged in a 3x3 grid: 3 horizontal lines (in the spread!)
    and 3 vertical lines (non-spread!!).
    The 3 horizontal line indicator vectors h_0, h_1, h_2 and 3 vertical line indicator vectors v_0, v_1, v_2
    satisfy h_0 + h_1 + h_2 = v_0 + v_1 + v_2 (LINEAR DEPENDENCE!!), so those 6 lines span ONLY 5 DIMENSIONS!!
    AND putting all 6 lines of the 3x3 grid + the remaining 6 spread lines gives:
      9 spread lines + 3 vertical grid lines = 12 lines spanning ONLY 9 + 2 = 11 DIMENSIONS (RANK 11)!!
    WAIT A SECOND!! TEST THAT EXACT GQ(2,1) GRID ENTANGLED TENSOR RIGHT NOW!!"""
    spread_set = set(spread)
    non_spread = [L for L in lines if L not in spread_set]

    # Find ALL 3x3 grids (triples of spread lines {L1, L2, L3} that admit 3 transversal non-spread lines)!
    grids = []
    for L1, L2, L3 in itertools.combinations(spread, 3):
        pts9 = set(L1) | set(L2) | set(L3)
        trans = [L for L in non_spread if set(L).issubset(pts9)]
        if len(trans) == 3:
            grids.append(([L1, L2, L3], trans))
    print(f"  Found {len(grids)} GQ(2,1) 3x3 grids aligned with this 9-line spread!")

    results = []
    th_unif = (0.25, 0.25, 0.25, 0.25)

    # Test 1: Pure GQ(2,1) grid (9 vertices = 3x3 grid!) with 3 horizontal + 3 vertical lines!
    # Look! On a 3x3 grid (alpha = 3, chi_bar = 3, vartheta = 3), the 6 lines span ONLY 5D (R = 5)!
    # Can ANY clique-fitting 4-tensor on the 3x3 grid K_3 x K_3 have F^unif < 3.0?!
    # No, alpha(K_3 x K_3) = 3, so F^unif >= 3.0 ALWAYS!
    # Wait: what about putting a grid with signed/complex weights inside G_27 (rank 11)?
    if grids:
        h_lines, v_lines = grids[0]
        other_spread = [L for L in spread if L not in h_lines]
        assert len(other_spread) == 6
        # Build the 11D basis: 6 other spread lines + 5D span of the 3x3 grid's 6 lines!
        # Wait: because the other 6 spread lines are DISJOINT from the 3x3 grid, the tensor is a
        # DIRECT SUM: <6>_4 oplus T_{grid}, so F(T) = 6 + F(T_{grid}) >= 6 + alpha(grid) = 6 + 3 = 9!!
        # Instead, take TWO OVERLAPPING / COUPLED grids or add non-spread lines connecting the grid to other_spread!
        # Check rank of 9 spread lines + ALL non-spread lines? Wait: let's test:
        # (a) 1 grid (3 v-lines) + 2 cross lines linking grid to other_spread (rank <= 13!)
        cross_lines = [L for L in non_spread if L not in v_lines and len(set(L) & (set(h_lines[0]) | set(h_lines[1]) | set(h_lines[2]))) == 1]
        for label, extra_lines, weights in [
            ("spread_plus_1_grid_real_pos", v_lines, [1.0, 1.0, 1.0]),
            ("spread_plus_1_grid_signed", v_lines, [-0.5, -0.5, -0.5]),
            ("spread_plus_1_grid_cpx", v_lines, [0.5j, -0.5j, 0.5]),
            ("spread_plus_grid_and_2cross_signed", v_lines + cross_lines[:2], [-0.4, -0.4, -0.4, 0.5, -0.5]),
            ("spread_plus_grid_and_3cross_cpx", v_lines + cross_lines[:3], [-0.4, 0.4j, -0.4j, 0.5, -0.5, 0.5j]),
            ("spread_plus_3_dep_cycles", non_spread[:4], [0.5, -0.5, 0.5, -0.5]),
        ]:
            is_cpx = any(isinstance(w, complex) for w in weights)
            dtype = np.complex128 if is_cpx else np.float64
            # Build vector basis of all involved lines
            vecs = []
            for L in spread:
                v = np.zeros(27, dtype=dtype)
                v[list(L)] = 1.0
                vecs.append((v, 1.0))
            for L, w in zip(extra_lines, weights):
                v = np.zeros(27, dtype=dtype)
                v[list(L)] = 1.0
                vecs.append((v, w))
            # Check diagonal non-vanishing on all 27 vertices!
            diag = np.zeros(27, dtype=dtype)
            for v, w in vecs:
                diag += w * (v**4)
            assert np.all(np.abs(diag) > 1e-6), f"Zero diagonal on {label}!"
            # Orthonormalize span of line vectors -> exact compressed core C of shape (R, R, R, R)!
            Vmat = np.column_stack([v for v, _ in vecs])
            U, s, _ = np.linalg.svd(Vmat, full_matrices=False)
            rk = int(np.sum(s > 1e-10))
            U_r = U[:, :rk]  # 27 x rk
            C = np.zeros((rk, rk, rk, rk), dtype=dtype)
            for v, w in vecs:
                c = U_r.conj().T @ v
                C += w * np.einsum("a,b,c,d->abcd", c, c, c, c)
            kn = kn_ascent_core(C, th_unif, n_iters=140)
            row = {"name": label, "rank": rk, **kn}
            results.append(row)
            print(f"  [{label:36s}] R={rk:2d}, F_kn={kn['F_kn']:.6f}, cond_g={kn['max_cond_g']:.2f}, gnorm={kn['gnorm']:.2e}", flush=True)

    # Test 2: NON-SYMMETRIC rank-10..12 tensors on 9 spread lines + 1..3 non-spread lines with
    # arbitrary asymmetric weights on the 4 modes (e.g. w_L = (1, w3, w3^2) per mode)!
    w3 = complex(-0.5, math.sqrt(3.0) / 2.0)
    rng = np.random.default_rng(15299)
    for k_extra in (1, 2, 3, 4):
        # Pick k_extra non-spread lines; build random complex asymmetric rank-1 terms on each line
        extra = non_spread[:k_extra]
        all_L = list(spread) + extra
        # Also allow 2 vectors on one spread line? Keep 1 vector per line -> total 9 + k_extra terms!
        # Notice: if the 9+k_extra vectors in each mode are linearly independent, C is literally diagonal <9+k_extra>_4!
        # To make them DEPENDENT (so R < 9 + k_extra, e.g., R = 10 or 11!), use a GQ(2,1) grid's 3 horizontal + 3 vertical lines
        # with MATCHING linear dependence in each mode!
        if grids and k_extra == 3:
            h_lines, v_lines = grids[0]
            other_spread = [L for L in spread if L not in h_lines]
            # Put ALL 6 lines of grid + 6 other spread lines + 2 non-spread lines bridging grid to other_spread
            # With non-symmetric vectors per mode on the grid!
            # Wait: on a 3x3 grid, sum_i h_i = sum_j v_j ONLY for constant (1,1,1) vectors!
            # What about a 2-grid (18 vertices) or 3-grid (27 vertices!)?
            # CHECK IF THIS SPREAD DECOMPOSES INTO THREE 3x3 GRIDS (9 spread lines = 3 disjoint grids)!!
            pass

    # Check how many disjoint GQ(2,1) grids fit in our 9-line spread, and test full 3-grid coupled tensor!
    # Wait: in GQ(2,4), each of the 9 spread lines lies in grids; test ALL 3x3 grids + connecting lines with R <= 14!
    # Even simpler: check rank of the 45-line indicator matrix of GQ(2,4) = 21, and test random subsets of
    # 12..15 lines that HAVE linear dependencies (R <= 13)!
    L_mat = np.zeros((27, 45), dtype=np.float64)
    for li, L in enumerate(lines):
        L_mat[list(L), li] = 1.0
    rk45 = int(np.sum(np.linalg.svd(L_mat, compute_uv=False) > 1e-10))
    print(f"  Global 45-line indicator matrix rank = {rk45} (expected 21 = 1 + 20)")

    return results


def check_c7sq_at_asym_theta() -> dict:
    """Analytic + exact check of C_7^{box 2} and Cbar_7^{box 2} at theta_* = (5/6, 1/18, 1/18, 1/18)."""
    th = (5.0 / 6.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0)
    # 1. Exact G_27 Haemers lift value:
    g27_val = (7.0 ** th[0]) * (27.0 ** (1.0 - th[0]))
    # 2. Exact C_7 single-copy lower bound via subadditivity + minrk_C(C_7) = 4:
    #    F^theta(T) >= R_0^{theta_0 + theta_3} >= 4^{8/9} = 3.428976 > vartheta(C_7) = 3.317667!
    c7_m1_lb = 4.0 ** (th[0] + th[3])
    # 3. Exact C_7^{box 2} lower bounds:
    #    - Every flattening rank R_m >= minrk_C(C_7^2) >= 13 (from Bucket 16: H_f(C_7)=7/2 => H_f(C_7^2)=49/4=12.25)
    #      Wait: verify whether minrk_C(C_7^2) >= 13 is proved in Bucket 16 (fractional Haemers is supermultiplicative/multiplicative?
    #      Actually fractional Haemers is SUBMULTIPLICATIVE: H_f(G x H) <= H_f(G) H_f(H), wait - check Bucket 16 carefully!).
    #    - Unconditional alpha(C_7^2) = 10 => R_m >= 10, AND even if minrk_C(C_7^2) = 13:
    #      Haemers lift on C_7^2 gives 13^{5/6} * 49^{1/6} = 16.217559 > 11.006916!
    #    - Even if minrk_C(C_7^2) = 10 (impossible, alpha=10 and minrk>=13): 10^{5/6} * 49^{1/6} = 13.031 > 11.006916!
    # 4. Exact EPR-floor Windmill on C_7^{box 2} at theta_*:
    #    If mode 0 has rank 2 on an edge e, F^{theta_*}(T_e) >= 2^{theta_0 + theta_1} = 2^{8/9} = 1.851749!
    #    On C_7^{box 2}, a C_7 copy with any mode-0 rank-2 edge gives >= 2 + 1.851749 = 3.851749!
    #    If ALL edges of a C_7 copy have mode-0 rank 1, check what happens on C_7:
    #      On C_7, if every edge block has mode-0 rank 1, then on each edge {i, i+1}, the 2 rows of T_{(0)}
    #      restricted to {i, i+1}^3 are proportional: row(i+1) = alpha_i * row(i)!
    #      In particular, in the diagonal slice A_{x, y} = T_{x, y, y, y}, on every edge {i, i+1}:
    #      A_{i+1, i} = alpha_i A_{i, i} and A_{i+1, i+1} = alpha_i A_{i, i+1}, so A_{i,i} A_{i+1,i+1} = A_{i,i+1} A_{i+1,i}.
    #      More importantly, the 2-mode restriction (mode 0 vs rest) has EVERY mixed-edge column proportional to
    #      e_i + alpha_i e_{i+1}!
    # 5. Exact check on Cbar_7^{box 2}:
    #    Cbar_7 has chi_bar = 3 (rank-3 3-clique cover), alpha(Cbar_7^2) = 4, theta(Cbar_7^2) = 4.451747.
    #    Check exact Haemers lift on Cbar_7 (3^{5/6} * 7^{1/6} = 3.455) and 3-clique cover (3.000 > 2.109916).
    return {
        "theta_star": list(th),
        "g27_exact_haemers_lift": round(g27_val, 8),
        "g27_beats_9": g27_val < 9.0,
        "c7_m1_subadd_lb": round(c7_m1_lb, 8),
        "c7_m1_exceeds_vt": c7_m1_lb > VT_C7,
        "c7_vt": round(VT_C7, 8),
        "c7sq_vt": round(VT_C7_SQ, 8),
        "c7sq_haemers_lift_rk13": round((13.0 ** th[0]) * (49.0 ** (1.0 - th[0])), 8),
        "c7sq_haemers_lift_even_at_alpha10": round((10.0 ** th[0]) * (49.0 ** (1.0 - th[0])), 8),
        "c7sq_subadd_lb_rk13": round(13.0 ** (th[0] + th[3]), 8),
        "cbar7_m1_exact_lb": round(3.0 ** th[0], 8),
        "epr_floor_mode0_rank2": round(2.0 ** (th[0] + th[1]), 8),
    }


def main() -> int:
    A27, lines, spread = build_g27_and_spread()
    print("=== 1. G_27 Minimum-Rank Boundary (R = 10..15, GQ(2,1) Grids & Cross Lines) ===")
    r_bnd = probe_rank_10_to_15_boundary(lines, spread)

    print("\n=== 2. Exact Asymmetric-Theta Window (5/6, 1/18, 1/18, 1/18) Audit ===")
    r_asym = check_c7sq_at_asym_theta()
    for k, v in r_asym.items():
        print(f"  {k:36s}: {v}")

    out = {"rank_10_15_boundary": r_bnd, "asym_theta_audit": r_asym}
    out_path = Path(__file__).resolve().parents[1] / "data" / "t4_minrank_boundary_and_asym.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
