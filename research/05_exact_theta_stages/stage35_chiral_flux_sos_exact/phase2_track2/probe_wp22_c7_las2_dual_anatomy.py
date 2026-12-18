"""Stage 35 Phase 2 (Track 35-T2, WP2.2): Exact Dual Anatomy & Frequency-Mode Ablations of
Las_2(C_7^1) and Las_2(C_7^2) via Midpoint-Fourier B_n Block-Diagonalization + CLARABEL.

Directly cross-pollinates with Track 35-T1 (Thm 35-T1.2: k=(0..0,3) 2x2 block & c_3=0 Umklapp):
  1. Exact optimal dual blocks Z_k* for every B_n frequency orbit k at n=1 (val=3) and n=2 (val=10).
  2. Exact mode-subspace ablations at n=1,2:
       - ONLY {0, 3}^n (pure stop-band + apex, C_7 analogue of {1, 20}^n on G_27!)
       - ONLY c_3 >= 1 + apex (ALL stop-band blocks, dropping ALL c_3=0 Umklapp blocks!)
       - ONLY c_3 == 0 (pure Umklapp, dropping ALL stop-band blocks!)
       - DROP ONLY k=(0,3), DROP ONLY k=(3,3), DROP ALL odd-parity blocks!
  3. Exact primal X-ray of y*(C_7^2): measures 1D-fiber spiking vs M_{01} k=(0,3) cancellation!
"""
import json
import time
from itertools import product
import numpy as np
import cvxpy as cp


def canon_set_bn(pts, n):
    """Canonical B_n (D_7 wr S_n) orbit key of a subset of Z_7^n (sizes 1..4)."""
    pts = list(dict.fromkeys(pts))
    k = len(pts)
    # Check independence: no distinct pair has difference in {-1, 0, 1}^n
    for i in range(k):
        for j in range(i + 1, k):
            diff = [(pts[i][c] - pts[j][c]) % 7 for c in range(n)]
            if all(d in (0, 1, 6) for d in diff):
                return None
    if k == 1:
        return (1,)
    # Translate each point p to origin, sort coordinate columns (each col is k-tuple up to sign flip)
    # For n <= 2 (and small k <= 4), exact full B_n canonicalization over 2^n * n! * k shifts is instant!
    best = None
    perms = [(0,)] if n == 1 else [(0, 1), (1, 0)]
    signs = list(product((-1, 1), repeat=n))
    for anchor in pts:
        shifted = [tuple((p[c] - anchor[c]) % 7 for c in range(n)) for p in pts]
        for perm in perms:
            for sgn in signs:
                tr = tuple(sorted(
                    tuple((sgn[c] * p[perm[c]]) % 7 for c in range(n))
                    for p in shifted
                ))
                if best is None or tr < best:
                    best = tr
    return (k, best)


def build_c7_midpoint_fourier(n):
    """Build exact B_n-reduced Midpoint-Fourier Las_2(C_7^n) blocks for n=1, 2."""
    t0 = time.time()
    verts = list(product(range(7), repeat=n))
    # Canonical half-gaps D_n: {0} union unordered {d, -d} with 2d not an edge (i.e., d not in {0, 3, 4}^n)
    half_gaps = [tuple([0] * n)]
    seen = {tuple([0] * n)}
    for d in verts:
        if all(x in (0, 3, 4) for x in d):
            continue
        md = tuple((-x) % 7 for x in d)
        rep = min(d, md)
        if rep not in seen:
            seen.add(rep)
            half_gaps.append(rep)
    m_d = len(half_gaps)

    # B_n frequency orbits k in {0, 1, 2, 3}^n sorted non-decreasing
    if n == 1:
        k_orbs = [(0,), (1,), (2,), (3,)]
    else:
        k_orbs = [(a, b) for a in range(4) for b in range(a, 4)]

    # Enumerate orbits & build M_k(y) coefficient matrices for every k in k_orbs!
    orb_map = {}
    orb_list = []
    # Precompute for each (i, j, s) the orbit id of {d_i, -d_i} U {s + d_j, s - d_j}
    # For n=2: m_d=21, 21*21*49 = 21,609 evaluations -> ~0.15s!
    # Cache canon_set_bn by raw sorted point tuple for speed!
    cache = {}
    def get_orb(pts):
        key = tuple(sorted(set(pts)))
        if key in cache:
            return cache[key]
        co = canon_set_bn(key, n)
        if co is None:
            cache[key] = -1
            return -1
        v = orb_map.get(co)
        if v is None:
            v = len(orb_list)
            orb_map[co] = v
            orb_list.append(co)
        cache[key] = v
        return v

    # Collect (i, j, s) -> v
    triples = []
    for i, di in enumerate(half_gaps):
        mdi = tuple((-x) % 7 for x in di)
        pi = (di,) if di == mdi else (di, mdi)
        for j in range(i, m_d):
            dj = half_gaps[j]
            mdj = tuple((-x) % 7 for x in dj)
            for s in verts:
                p1 = tuple((s[c] + dj[c]) % 7 for c in range(n))
                p2 = tuple((s[c] + mdj[c]) % 7 for c in range(n))
                pj = (p1,) if p1 == p2 else (p1, p2)
                v = get_orb(pi + pj)
                if v >= 0:
                    triples.append((i, j, s, v))

    n_vars = len(orb_list)
    by_k = {sz: sum(1 for o in orb_list if o[0] == sz) for sz in (1, 2, 3, 4)}
    print(f"[C_7^{n}] m_d={m_d}, {len(k_orbs)} freq orbits, {n_vars} Las_2 vars {by_k} ({time.time()-t0:.2f}s)", flush=True)

    # Assemble real symmetric matrices B_k[v] for each k in k_orbs
    cos_lut = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    B_by_k = {}
    for k in k_orbs:
        mats = [np.zeros((m_d, m_d), dtype=np.float64) for _ in range(n_vars)]
        for i, j, s, v in triples:
            dot = sum(k[c] * s[c] for c in range(n)) % 7
            w = cos_lut[dot]
            mats[v][i, j] += w
            if i != j:
                mats[v][j, i] += w
        B_by_k[k] = mats

    # Apex row at k=(0,...,0): entry i corresponds to half-gap d_i -> sqrt(7^n) * y({d_i, -d_i})!
    ap_v = np.empty(m_d, dtype=np.int32)
    for i, di in enumerate(half_gaps):
        mdi = tuple((-x) % 7 for x in di)
        ap_v[i] = get_orb((di,) if di == mdi else (di, mdi))
    ap_wt = np.sqrt(float(7**n))
    return half_gaps, k_orbs, orb_list, orb_map, B_by_k, ap_v, ap_wt


def analyze_c7_n(n):
    print(f"\n================ n = {n}: FULL Las_2(C_7^{n}) DUAL ANATOMY & ABLATIONS ================", flush=True)
    half_gaps, k_orbs, orb_list, orb_map, B_by_k, ap_v, ap_wt = build_c7_midpoint_fourier(n)
    m_d = len(half_gaps)
    n_vars = len(orb_list)
    i1_v = orb_map[(1,)]
    k0 = tuple([0] * n)
    # Multiplicity of each B_n frequency orbit in Z_7^n (for true global trace share!)
    def k_mult(k):
        # Count distinct vectors in Z_7^n in B_n-orbit of k
        s = set()
        perms = [(0,)] if n == 1 else [(0, 1), (1, 0)]
        for p in perms:
            for sgn in product((-1, 1), repeat=n):
                s.add(tuple((sgn[c] * k[p[c]]) % 7 for c in range(n)))
        return len(s)

    def solve_subset(allowed_ks, label, return_duals=False, box_on_ablation=True):
        y = cp.Variable(n_vars)
        cons = []
        used_k = []
        for k in k_orbs:
            if k not in allowed_ks:
                continue
            mats = B_by_k[k]
            M_expr = sum(mats[v] * y[v] for v in range(n_vars) if np.max(np.abs(mats[v])) > 1e-13)
            if k == k0:
                ap_vec = cp.hstack([ap_wt * y[ap_v[i]] for i in range(m_d)])
                cons.append(
                    cp.bmat([
                        [np.array([[1.0]]), cp.reshape(ap_vec, (1, m_d), order="C")],
                        [cp.reshape(ap_vec, (m_d, 1), order="C"), M_expr],
                    ]) >> 0
                )
            else:
                cons.append(M_expr >> 0)
            used_k.append(k)
        box = [] if (return_duals or not box_on_ablation) else [y >= -1.0, y <= 1.0]
        prob = cp.Problem(cp.Maximize(float(7**n) * y[i1_v]), cons + box)
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        except Exception:
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
        val = float(prob.value) if prob.value is not None else float("nan")
        print(f"  [C_7^{n} {label:42s}] status={prob.status:12s} val={val:10.6f} (n_k={len(used_k):2d})", flush=True)
        if return_duals:
            return prob, cons, used_k, y.value
        return val

    prob, cons, used_k, yopt = solve_subset(set(k_orbs), f"FULL Las_2 (all {len(k_orbs)} freq blocks)", return_duals=True)
    tot_tr = sum(float(np.trace(c.dual_value)) for c in cons)
    print(f"  --- Dual Blocks of FULL Las_2(C_7^{n}) (val={prob.value:.6f}, Z_00={cons[0].dual_value[0,0]:.6f}, tot_tr={tot_tr:.4f}) ---", flush=True)
    dual_summary = []
    for k, c in zip(used_k, cons):
        Z = c.dual_value
        tr = float(np.trace(Z))
        ev = np.linalg.eigvalsh(Z)
        rk = int(np.sum(ev > 1e-5))
        c3 = sum(1 for x in k if x == 3)
        top_ev = np.round(ev[::-1][:min(5, rk)], 4).tolist()
        # Diagonal weight on singleton {0} vs pairs in Z_k (if k==k0, idx 0 is apex, idx 1 is singleton {0})
        if k == k0:
            z_sing = float(Z[1, 1])
            z_pair_tr = float(np.trace(Z[2:, 2:]))
        else:
            z_sing = float(Z[0, 0])
            z_pair_tr = float(np.trace(Z[1:, 1:]))
        print(f"    k={str(k):8s} (c3={c3}, mult={k_mult(k):2d}) | tr={tr:9.4f} ({100*tr/tot_tr:5.2f}%) | rk={rk:2d} | sing={z_sing:7.3f}, pairs={z_pair_tr:7.3f} | top_eigs={top_ev}", flush=True)
        dual_summary.append({
            "k": list(k), "c3": c3, "mult": k_mult(k), "trace": round(tr, 4),
            "share_pct": round(100.0 * tr / tot_tr, 2), "rank": rk,
            "sing_diag": round(z_sing, 4), "pair_trace": round(z_pair_tr, 4), "top_eigs": top_ev,
        })

    # Primal X-ray of yopt at n=2!
    primal_xray = {}
    if n == 2:
        y1 = float(yopt[i1_v])
        print(f"\n  --- Primal X-Ray of Optimal Las_2(C_7^2) (M={49*y1:.6f}, y1={y1:.6f}) ---", flush=True)
        # Check y_2 / y_1^2 across ALL pair half-gaps (1D-fiber (0,1),(0,2) vs bulk!)
        for idx, o in enumerate(orb_list):
            if o[0] == 2:
                pts = o[1]
                ratio = float(yopt[idx]) / (y1**2)
                print(f"    I_2 orbit {pts}: y2={yopt[idx]:.6f}, y2/y1^2={ratio:.4f}", flush=True)
                primal_xray[str(pts)] = round(ratio, 4)
        # Check M_{(0,3)} 2x2 submatrix (singleton 0 vs 1D-fiber d*=(0,1)!) on optimal yopt!
        idx_dstar = half_gaps.index((0, 1))
        M03 = sum(B_by_k[(0, 3)][v] * yopt[v] for v in range(n_vars))
        M03_2x2 = M03[np.ix_([0, idx_dstar], [0, idx_dstar])]
        print(f"    M_(0,3) 2x2 [singleton 0 vs d*=(0,1)] on OPTIMAL y*:\n{np.round(M03_2x2, 6)} | eigs={np.round(np.linalg.eigvalsh(M03_2x2), 6)}", flush=True)
        # Also check M_{(0,3)} full eigenvalues
        print(f"    M_(0,3) min/max eig={np.linalg.eigvalsh(M03)[0]:.2e} / {np.linalg.eigvalsh(M03)[-1]:.4f}", flush=True)
        primal_xray["M03_2x2"] = M03_2x2.tolist()

    # Mode-Subspace Dual Ablations!
    abls = {}
    print(f"\n  --- Decisive Mode-Subspace Dual Ablations on C_7^{n} (vs Lovasz th^{n}={(3.3176672074)**n:.4f}) ---", flush=True)
    abls["full"] = prob.value
    if n == 1:
        abls["only_0_3"] = solve_subset({(0,), (3,)}, "ONLY {0, 3} (apex + stop-band)")
        abls["drop_3"] = solve_subset({(0,), (1,), (2,)}, "DROP k=3 (ONLY c_3=0 Umklapp)")
        abls["only_0_1_3"] = solve_subset({(0,), (1,), (3,)}, "ONLY {0, 1, 3}")
        abls["only_0_2_3"] = solve_subset({(0,), (2,), (3,)}, "ONLY {0, 2, 3}")
    else:
        abls["only_0_3_sq"] = solve_subset({(0,0), (0,3), (3,3)}, "ONLY {0, 3}^2 (3 blocks)")
        abls["only_c3_ge_1_plus_00"] = solve_subset({k for k in k_orbs if (k == k0 or 3 in k)}, "ONLY c_3 >= 1 + apex (DROP ALL c_3=0!)")
        abls["only_c3_eq_0"] = solve_subset({k for k in k_orbs if 3 not in k}, "ONLY c_3 == 0 (DROP ALL stop-band!)")
        abls["drop_03_only"] = solve_subset(set(k_orbs) - {(0,3)}, "DROP ONLY k=(0,3)")
        abls["drop_33_only"] = solve_subset(set(k_orbs) - {(3,3)}, "DROP ONLY k=(3,3)")
        abls["drop_13_23"] = solve_subset(set(k_orbs) - {(1,3), (2,3)}, "DROP mixed stop-band (1,3) & (2,3)")
        abls["only_00_03_13_23"] = solve_subset({(0,0), (0,3), (1,3), (2,3)}, "ONLY c_3=1 + apex (DROP (3,3) & c_3=0)")
        abls["only_00_03_11_22_33"] = solve_subset({(0,0), (0,3), (1,1), (2,2), (3,3)}, "ONLY diag + (0,3)")
    return {"val": round(prob.value, 6), "dual_blocks": dual_summary, "primal_xray": primal_xray, "ablations": {k: round(float(v), 6) for k, v in abls.items()}}


def main():
    out1 = analyze_c7_n(1)
    out2 = analyze_c7_n(2)
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/wp22_c7_las2_dual_anatomy_out.json"
    with open(out_path, "w") as f:
        json.dump({"n1": out1, "n2": out2}, f, indent=2)
    print(f"\nSaved C_7^1,2 Las_2 dual anatomy to {out_path}", flush=True)


if __name__ == "__main__":
    main()
