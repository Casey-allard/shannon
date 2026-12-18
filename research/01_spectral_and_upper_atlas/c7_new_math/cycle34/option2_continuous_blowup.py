#!/home/callard/shannon/.venv/bin/python
"""Cycle 34 — Option 2 Track 2A: Continuous-Alphabet Weighted-Graph Blowup Operator B_d(T_{3.5}).

Computes exact weighted Lovasz theta(H_d, w)^{1/d} and concrete lower-bound blowups
(weighted C_5-homomorphism, C_7 / I_5 substitution, 2-copy products) for:
  - d = 1: circ7m(m) continuous refinement m = 1, 2, 3 (all IS subsets up to size 3)
  - d = 2: M_2 (det=10, lam=0.3 > 2/7) continuous shifts + trims on T_1^2, and I_2 (10 pts)
  - d = 3: M_3 (det=31, lam=0.2903 > 2/7) and I_3 (33 pts) shift-and-trim separation graphs.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle34")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THRESH = 2.0 / 7.0


def weighted_lovasz_sdp(adj: np.ndarray, weights: np.ndarray) -> float:
    """Exact weighted Lovasz theta(H, w) = max { sum_{u,v} sqrt(w_u w_v) X_{uv} : X>=0, Tr(X)=1, X_uv=0 on E }."""
    n = len(weights)
    if n == 0:
        return 0.0
    if n == 1:
        return float(weights[0])
    X = cp.Variable((n, n), symmetric=True)
    sw = np.sqrt(weights.astype(float))
    W_mat = np.outer(sw, sw)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    eu, ev = np.where(np.triu(adj, 1) > 0)
    if len(eu) > 0:
        constraints.append(X[eu, ev] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), constraints)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        prob.solve(solver=cp.SCS, verbose=False)
    return float(prob.value)


def weighted_lovasz_cyclic_orbits(n_shifts: int, orb_weights: np.ndarray, sep_orb_adj: np.ndarray) -> float:
    """Exact block-circulant symmetry-reduced weighted Lovasz theta(H, w) for K orbits of size n_shifts.
    sep_orb_adj[a, b, d] == 1 iff (orbit a at 0) CONFLICTS with (orbit b at shift d mod n_shifts).
    By Z_{n_shifts} invariance, primal X is block-circulant with n_shifts blocks -> decomposes via FFT!
    Actually check: X[(a, s), (b, t)] = x_{a,b}((t - s) mod n_shifts).
    sum_{(a,s),(b,t)} sqrt(w_a w_b) x_{a,b}(t-s) = n_shifts * sum_{a,b} sqrt(w_a w_b) x_hat_{a,b}(0)!
    And Tr(X) = n_shifts * sum_a x_{a,a}(0) = 1 => sum_a sum_{omega} x_hat_{a,a}(omega) / n_shifts = 1/n_shifts!
    Let Y_omega = (1/n_shifts) * x_hat(omega) (shape K x K Hermitian PSD, Y_omega = Y_{-omega}^*):
      Objective: max n_shifts * sum_{a,b} sqrt(w_a w_b) Re(Y_0[a,b])
      Wait: Tr(X) = n_shifts * sum_omega Tr(Y_omega) = 1? Wait:
      x_{a,b}(d) = (1/n_shifts) sum_omega x_hat_{a,b}(omega) exp(2pi i omega d / n_shifts) = sum_omega Y_omega[a,b] exp(...).
      So sum_d x_{a,b}(d) = n_shifts * Y_0[a,b], and objective sum_{a,s,b,t} = n_shifts^2 * sum_{a,b} sqrt(w_a w_b) Y_0[a,b]!
      And Tr(X) = n_shifts * sum_a x_{a,a}(0) = n_shifts * sum_omega Tr(Y_omega) = 1!
    """
    K = len(orb_weights)
    # Use rfft symmetry: omega = 0..n_shifts//2
    max_om = n_shifts // 2
    # Complex Hermitian PSD blocks via 2K x 2K real symmetric matrix [[R, -I], [I, R]]
    Y_vars = []
    mults = []
    constraints = []
    tr_expr = 0
    for om in range(max_om + 1):
        if om == 0 or (n_shifts % 2 == 0 and om == n_shifts // 2):
            Y = cp.Variable((K, K), symmetric=True)
            constraints.append(Y >> 0)
            Y_vars.append((om, Y, None))
            m = 1.0
        else:
            R = cp.Variable((K, K), symmetric=True)
            I = cp.Variable((K, K))
            constraints.append(I == -I.T)
            H_blk = cp.bmat([[R, -I], [I, R]])
            constraints.append(H_blk >> 0)
            Y_vars.append((om, R, I))
            m = 2.0
        mults.append(m)
        if om == 0 or (n_shifts % 2 == 0 and om == n_shifts // 2):
            tr_expr += m * cp.trace(Y_vars[-1][1])
        else:
            tr_expr += m * cp.trace(Y_vars[-1][1])

    constraints.append(n_shifts * tr_expr == 1.0)

    # Conflict constraints: for every (a, b, d) with sep_orb_adj[a, b, d] == 1,
    # Re(sum_om mult(om) * Y_om[a, b] * exp(2pi i om d / n_shifts)) == 0
    # (Wait: for om not 0, n/2: Y_om * e^{i theta} + conj(Y_om) * e^{-i theta} = 2*(R cos(theta) - I sin(theta))!)
    for a in range(K):
        for b in range(a, K):
            for d in range(n_shifts):
                if a == b and (d == 0 or d > n_shifts // 2):
                    continue
                if sep_orb_adj[a, b, d]:
                    expr = 0
                    for om, R, I in Y_vars:
                        ang = 2.0 * math.pi * om * d / n_shifts
                        if I is None:
                            expr += math.cos(ang) * R[a, b]
                        else:
                            expr += 2.0 * (math.cos(ang) * R[a, b] - math.sin(ang) * I[a, b])
                    constraints.append(expr == 0)

    sw = np.sqrt(orb_weights.astype(float))
    W_mat = np.outer(sw, sw)
    obj = (n_shifts ** 2) * cp.sum(cp.multiply(W_mat, Y_vars[0][1]))
    prob = cp.Problem(cp.Maximize(obj), constraints)
    try:
        prob.solve(solver=cp.CLARABEL, verbose=False)
    except Exception:
        pass
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        prob.solve(solver=cp.SCS, verbose=False)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status={prob.status}"
    return float(prob.value)


def best_c5_homomorphism(adj: np.ndarray, weights: np.ndarray, n_trials: int = 3000, seed: int = 0) -> float:
    """Find best 5-tuple (v0, v1, v2, v3, v4) in V(H) such that v_t !~ v_{t+2} (mod 5) for all t,
    maximizing (sum_{t=0}^4 w(v_t) w(v_{2t}))^{1/2} (valid IS of H box H!).
    Actually, any pair of 5-tuples (u_0..u_4) with u_t !~ u_{t+2} and (v_0..v_4) with v_t !~ v_{t+1}?
    If v_t = u'_{2t}, u'_s !~ u'_{s+2} => v_t !~ v_{t+1}! So using u' = u gives sum w(u_t) w(u_{2t}),
    or using independent u, u' gives (sum w(u_t) w(u'_{2t}))^{1/2}!
    """
    n = len(weights)
    sep = (adj == 0)
    np.fill_diagonal(sep, False)  # strict separation: distinct vertices!
    order = np.argsort(-weights)
    top_n = min(n, 45)
    cands = order[:top_n]
    rng = np.random.default_rng(seed)
    cycles = []
    sep_sub = sep[np.ix_(cands, cands)]
    adj_list = [np.where(sep_sub[i])[0] for i in range(top_n)]
    for _ in range(n_trials):
        v0 = int(rng.integers(top_n))
        if len(adj_list[v0]) == 0:
            continue
        v1 = int(rng.choice(adj_list[v0]))
        if len(adj_list[v1]) == 0:
            continue
        v2 = int(rng.choice(adj_list[v1]))
        if len(adj_list[v2]) == 0:
            continue
        v3 = int(rng.choice(adj_list[v2]))
        c4_ok = [v4 for v4 in adj_list[v3] if sep_sub[v4, v0]]
        if c4_ok:
            v4 = int(rng.choice(c4_ok))
            cycles.append([cands[v0], cands[v1], cands[v2], cands[v3], cands[v4]])
    for i0 in range(min(top_n, 15)):
        for i1 in adj_list[i0][:6]:
            for i2 in adj_list[i1][:5]:
                for i3 in adj_list[i2][:5]:
                    for i4 in adj_list[i3]:
                        if sep_sub[i4, i0]:
                            cycles.append([cands[i0], cands[i1], cands[i2], cands[i3], cands[i4]])
                            if len(cycles) > 3000:
                                break
                    if len(cycles) > 3000:
                        break
                if len(cycles) > 3000:
                    break
            if len(cycles) > 3000:
                break
        if len(cycles) > 3000:
            break

    if not cycles:
        return 0.0
    # Deduplicate cycles by sorted tuple + preserve order
    uniq_cyc = []
    seen_c = set()
    for c in cycles:
        ct = tuple(c)
        if ct not in seen_c:
            seen_c.add(ct)
            uniq_cyc.append(c)
    uniq_cyc = uniq_cyc[:300]
    W_z = np.array([[weights[v] for v in c] for c in uniq_cyc], dtype=float)
    W_u = W_z[:, [0, 3, 1, 4, 2]]
    prod_mat = W_u @ W_z.T
    # Verify top match has ALL 10 pairs truly non-adjacent in H box H!
    flat_order = np.argsort(-prod_mat.ravel())
    best_sq = 0.0
    for idx in flat_order[:200]:
        i = int(idx // len(uniq_cyc))
        j = int(idx % len(uniq_cyc))
        cu = [uniq_cyc[i][k] for k in (0, 3, 1, 4, 2)]
        cv = uniq_cyc[j]
        ok = True
        for t in range(5):
            for s in range(t + 1, 5):
                if not ((cu[t] != cu[s] and adj[cu[t], cu[s]] == 0) or (cv[t] != cv[s] and adj[cv[t], cv[s]] == 0)):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best_sq = float(prod_mat[i, j])
            break
    return math.sqrt(best_sq)


def part1_d1_circ7m() -> list[dict]:
    """d=1 continuous refinement via circ7m(m) for m = 1, 2, 3."""
    out = []
    for m in (1, 2, 3):
        n_v = 7 * m
        min_d = 2 * m
        def dist_m(a, b):
            d = (a - b) % n_v
            return min(d, n_v - d)

        # Canonical orbits of IS's of size 1, 2, 3 (smallest element = 0, sorted elements)
        orbits = []
        seen_canon = set()
        # Size 1
        orbits.append((0,))
        # Size 2
        for a in range(min_d, n_v - min_d + 1):
            s = (0, a)
            # canonical under cyclic shift
            rots = [tuple(sorted((x - r) % n_v for x in s)) for r in s]
            c = min(rots)
            if c not in seen_canon:
                seen_canon.add(c)
                orbits.append(c)
        # Size 3
        for a in range(min_d, n_v - 2 * min_d + 1):
            for b in range(a + min_d, n_v - min_d + 1):
                s = (0, a, b)
                rots = [tuple(sorted((x - r) % n_v for x in s)) for r in s]
                c = min(rots)
                if c not in seen_canon:
                    seen_canon.add(c)
                    orbits.append(c)

        K = len(orbits)
        orb_w = np.array([len(o) for o in orbits], dtype=float)
        # Build conflict tensor sep_orb_adj[a, b, shift]: 1 iff conflict (dist < min_d), 0 iff separated!
        sep_orb_adj = np.zeros((K, K, n_v), dtype=int)
        for a in range(K):
            for b in range(K):
                for s in range(n_v):
                    conflict = False
                    for x in orbits[a]:
                        for y in orbits[b]:
                            if dist_m(x, (y + s) % n_v) < min_d:
                                conflict = True
                                break
                        if conflict:
                            break
                    sep_orb_adj[a, b, s] = 1 if conflict else 0

        th_w = weighted_lovasz_cyclic_orbits(n_v, orb_w, sep_orb_adj)
        # Build full explicit graph for C5 homomorphism check
        N_full = K * n_v
        full_adj = np.zeros((N_full, N_full), dtype=int)
        full_w = np.zeros(N_full, dtype=float)
        for a in range(K):
            for s in range(n_v):
                u = a * n_v + s
                full_w[u] = orb_w[a]
                for b in range(K):
                    for t in range(n_v):
                        v = b * n_v + t
                        full_adj[u, v] = sep_orb_adj[a, b, (t - s) % n_v]
        np.fill_diagonal(full_adj, 0)
        c5_lb = best_c5_homomorphism(full_adj, full_w, n_trials=4000, seed=m)
        out.append({
            "m": m,
            "n_shifts": n_v,
            "n_orbits": K,
            "total_vertices": N_full,
            "weighted_lovasz": th_w,
            "c5_hom_lb": c5_lb,
        })
        print(f"  [d=1 circ7m({m})] orbits={K} verts={N_full} theta_w={th_w:.6f} (TH7={TH7:.6f}) c5_lb={c5_lb:.6f}")
    return out


def part2_d2_m2_and_i2() -> dict:
    """d=2 continuous shift-and-trim operator over M_2 (det=10, lam=0.3 > 2/7) and I_2 (10 pts)."""
    # 1) M_2 points in T_1^2: P_0 = { (k/10, (3k % 10)/10) : k=0..9 }
    P0 = np.array([[k / 10.0, ((3 * k) % 10) / 10.0] for k in range(10)], dtype=float)

    def torus_conflict(A: np.ndarray, B: np.ndarray) -> bool:
        diff = np.abs(A[:, None, :] - B[None, :, :])
        diff = np.minimum(diff, 1.0 - diff)
        return bool(np.any(np.max(diff, axis=2) < THRESH - 1e-12))

    # Grid of shifts theta in [0, 0.5) x [0, 0.5) or rather full T_1^2 / M_2^{-1} Z^2 fundamental cell
    # Wait: fundamental cell of M_2 has area 1/10: param by u, v in (0, 1/10) or grid 14 x 14 mod 1 (circ7m(2)^2)!
    # Using grid g/14 (g = 0..13): check distinct shifts up to P_0 translation (i.e. shift (a/14, b/14))
    sets = []
    # Base P_0 (weight 10)
    sets.append(P0.copy())
    # Trimmed subsets of P_0 + theta against P_0 (and against other shifts)
    rng = np.random.default_rng(77)
    grid_vals = [i / 20.0 for i in range(20)]  # resolution 0.05 (1/20 divides 1/10 too!)
    for dx in (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35):
        for dy in (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35):
            if dx == 0 and dy == 0:
                continue
            P_sh = (P0 + np.array([dx, dy])) % 1.0
            # Keep subset of P_sh that has ZERO conflicts with P0!
            diff = np.abs(P_sh[:, None, :] - P0[None, :, :])
            diff = np.minimum(diff, 1.0 - diff)
            ok_mask = np.all(np.max(diff, axis=2) >= THRESH - 1e-12, axis=1)
            P_trim = P_sh[ok_mask]
            if len(P_trim) >= 4:
                sets.append(P_trim)
    # Also include discrete I_2 = witness_k2_10 shifted by ALL (a, b) in Z_7^2 (49 shifts!) + trims!
    with open(CERT_DIR / "witness_k2_10.json") as f:
        i2_pts = np.array(json.load(f)["words"], dtype=int)
    # For discrete Z_7^2: generate all 49 shifts and trims against P_{0,0}
    i2_t1 = i2_pts / 7.0
    sets_i2 = []
    for sx in range(7):
        for sy in range(7):
            sh = ((i2_pts + np.array([sx, sy])) % 7) / 7.0
            sets_i2.append(sh)
            if sx != 0 or sy != 0:
                diff = np.abs(sh[:, None, :] - i2_t1[None, :, :])
                diff = np.minimum(diff, 1.0 - diff)
                ok = np.all(np.max(diff, axis=2) >= THRESH - 1e-12, axis=1)
                if int(np.sum(ok)) >= 4:
                    sets_i2.append(sh[ok])

    # Deduplicate sets_i2 and sets
    def dedup_and_eval(raw_sets, label):
        uniq = []
        seen_hashes = set()
        for S in raw_sets:
            key = tuple(sorted(tuple(np.round(r, 6)) for r in S))
            if key not in seen_hashes:
                seen_hashes.add(key)
                uniq.append(S)
        # Keep up to 90 highest-weight sets for fast exact SDP
        uniq.sort(key=lambda s: -len(s))
        uniq = uniq[:90]
        m_s = len(uniq)
        w = np.array([len(s) for s in uniq], dtype=float)
        adj = np.zeros((m_s, m_s), dtype=int)
        for i in range(m_s):
            for j in range(i + 1, m_s):
                if torus_conflict(uniq[i], uniq[j]):
                    adj[i, j] = adj[j, i] = 1
        th_w = weighted_lovasz_sdp(adj, w)
        c5_lb = best_c5_homomorphism(adj, w, n_trials=4000, seed=42)
        # Verify explicit separation of best C5? Already verified via adj[i,j]==0!
        print(f"  [d=2 {label}] sets={m_s} (max_w={int(w[0])}) theta_w^(1/2)={math.sqrt(th_w):.6f} c5_lb^(1/2)={math.sqrt(c5_lb):.6f}")
        return {
            "label": label,
            "n_sets": m_s,
            "max_weight": int(w[0]),
            "theta_w": th_w,
            "theta_rate": math.sqrt(th_w),
            "c5_lb_rate": math.sqrt(c5_lb),
        }

    res_m2 = dedup_and_eval(sets, "M2_continuous_trim")
    res_i2 = dedup_and_eval(sets_i2, "I2_discrete_trim")
    return {"M2": res_m2, "I2": res_i2}


def part3_d3_m3_and_i3() -> dict:
    """d=3 shift-and-trim operator over M_3 (det=31, lam=0.2903 > 2/7) and I_3 (33 pts)."""
    # M_3 matrix from cycle33: col 0 of M^{-1} is (1, 3, 9)/31
    P0_m3 = np.array([[k / 31.0, ((3 * k) % 31) / 31.0, ((9 * k) % 31) / 31.0] for k in range(31)], dtype=float)
    with open(CERT_DIR / "witness_k3_33.json") as f:
        i3_pts = np.array(json.load(f)["words"], dtype=int)
    P0_i3 = i3_pts / 7.0

    def eval_d3(base_pts: np.ndarray, shifts: list[np.ndarray], label: str) -> dict:
        sets = [base_pts]
        # Take shifts and trims against base_pts
        cands = []
        for sh_vec in shifts:
            sh = (base_pts + sh_vec) % 1.0
            diff = np.abs(sh[:, None, :] - base_pts[None, :, :])
            diff = np.minimum(diff, 1.0 - diff)
            ok = np.all(np.max(diff, axis=2) >= THRESH - 1e-12, axis=1)
            cnt = int(np.sum(ok))
            if cnt >= 10:
                cands.append((cnt, sh[ok]))
        cands.sort(key=lambda x: -x[0])
        for _, pts in cands[:45]:
            sets.append(pts)
        # Also include top full shifts
        for sh_vec in shifts[:25]:
            sets.append((base_pts + sh_vec) % 1.0)

        # Deduplicate & cap at 85 sets
        uniq = []
        seen = set()
        for S in sets:
            key = tuple(sorted(tuple(np.round(r, 6)) for r in S))
            if key not in seen:
                seen.add(key)
                uniq.append(S)
        uniq.sort(key=lambda s: -len(s))
        uniq = uniq[:85]
        m_s = len(uniq)
        w = np.array([len(s) for s in uniq], dtype=float)
        adj = np.zeros((m_s, m_s), dtype=int)
        for i in range(m_s):
            for j in range(i + 1, m_s):
                diff = np.abs(uniq[i][:, None, :] - uniq[j][None, :, :])
                diff = np.minimum(diff, 1.0 - diff)
                if np.any(np.max(diff, axis=2) < THRESH - 1e-12):
                    adj[i, j] = adj[j, i] = 1
        th_w = weighted_lovasz_sdp(adj, w)
        c5_lb = best_c5_homomorphism(adj, w, n_trials=4000, seed=99)
        print(f"  [d=3 {label}] sets={m_s} (max_w={int(w[0])}) theta_w^(1/3)={th_w**(1/3):.6f} c5_lb^(1/3)={c5_lb**(1/3):.6f}")
        return {
            "label": label,
            "n_sets": m_s,
            "max_weight": int(w[0]),
            "theta_w": th_w,
            "theta_rate": th_w ** (1.0 / 3.0),
            "c5_lb_rate": c5_lb ** (1.0 / 3.0),
        }

    # Generate structured shifts in 3D
    shifts_m3 = [np.array([a / 14.0, b / 14.0, c / 14.0])
                 for a in (0, 2, 4, 6, 7) for b in (0, 2, 4, 6, 7) for c in (0, 2, 4, 6, 7)
                 if (a, b, c) != (0, 0, 0)]
    shifts_i3 = [np.array([a / 7.0, b / 7.0, c / 7.0])
                 for a in range(7) for b in range(7) for c in range(7)
                 if (a, b, c) != (0, 0, 0)]
    res_m3 = eval_d3(P0_m3, shifts_m3, "M3_31_trim")
    res_i3 = eval_d3(P0_i3, shifts_i3, "I3_33_trim")
    return {"M3": res_m3, "I3": res_i3}


def main():
    t0 = time.time()
    print("=== Cycle 34 Track 2A: Continuous-Alphabet Weighted Blowup B_d(T_{3.5}) ===")
    print("--- Part 1: d=1 circ7m(m) Continuous Refinement ---")
    p1 = part1_d1_circ7m()
    print("--- Part 2: d=2 M_2 & I_2 Shift-and-Trim ---")
    p2 = part2_d2_m2_and_i2()
    print("--- Part 3: d=3 M_3 & I_3 Shift-and-Trim ---")
    p3 = part3_d3_m3_and_i3()

    out = {"d1_circ7m": p1, "d2_blowup": p2, "d3_blowup": p3, "elapsed_sec": time.time() - t0}
    with open(OUT_DIR / "option2_continuous_blowup_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved option2_continuous_blowup_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
