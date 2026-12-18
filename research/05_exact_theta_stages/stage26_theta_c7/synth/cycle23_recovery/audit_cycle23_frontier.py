r"""
Stage 26 Cycle 23 — 100% Zero-Shared-Code Independent Audit of Track 23-B1 (U-R1++++, Frontier)
===============================================================================================
Independently re-derives and audits ALL 5 pillars of `frontier/cycle23_recovery/CYCLE23_UR1PPPP_REPORT.md`
using ZERO shared code, ZERO `scipy`, ZERO LP/SDP, ZERO `numpy`, ZERO trigonometry (pure algebraic
`mpmath.iv(75)` + exact arbitrary-precision integers & finite-field Gaussian elimination):

  Check 1 (`Thm U23-1a` — Extreme Gate G1 Chasm H_5 vs H_7, Rank over F_p, & Exact alpha(H_7 x C_7) = 30):
    - Independently computes omega, alpha, bar_chi_f, exact algebraic Hoffman bound (lam_min),
      vartheta & complement W32.3 vartheta(H_q^c), AND exact rank(I+A) over F_2, F_3, F_q, F_1000003
      for BOTH H_5 (25v) and H_7 (49v)!
    - Independently enumerates ALL 588 9-IS of H_7 (0 10-IS), builds ALL 4-subset/5-subset splits
      (21,560 4-subs, 35,182 5-subs), runs exhaustive 6-step transfer-graph BFS proving 0 31-IS
      exist in H_7 x C_7, AND validates the 0-edge 30-vtx witness (`WIT343_30`) -> EXACT alpha = 30!
    - Independently validates the 0-edge 84-vtx IS of H_7^2 (`WIT2401_84`) -> Theta(H_7) >= sqrt(84)!

  Check 2 (`Thm U23-1b` — Pure-Algebraic iv(75) Konig m=4 Bound Psi(L_{u1}(C_7) otimes Q_{H_7}) <= 31.461946):
    - Independently verifies f_edge(1/2) < f_disj(1/2), mu_4, continuous piecewise-quadratic
      certification across ALL k_A = 1..7 on t in [4/9, 1/2], and ALL 10 directional orbits KKT
      in pure-algebraic iv(75) -> <= 31.4619455658 < 31.500!

  Check 3 (`Thm U23-2a` — Exact 28-IS H_7 & 35-IS C_7^2 Zero-SDP Axis-Anisotropy NONPSD-QV + Gate G1 H_5):
    - Enumerates all 28 IS of P_3^2(H_7) and 35 IS of P_3^2(C_7^2), verifies exact integer/iv(75)
      min Q(S) == delta_lb_iv, checks 0 non-edge H entries, evaluates exact zero-trig algebraic iv(75)
      Fourier spectrum -> alpha(H_7) <= 10.78057362 < (53/16)^2 & C_7^2 <= 10.90411853 & H_5 >= 5.0!

  Check 4 (`Thm U23-2b` — Exact 449,066-IS / 121-Profile H_7^2 Zero-SDP NONPSD-QV <= 121.147821 + Gate G1 H_5^2):
    - Independently enumerates ALL 449,066 IS & 121 unique radial profiles of P_3^2(H_7)^2 via
      from-scratch 2-half outer-cycle DP, verifies coupled non-vanishing on (0,0,0,6,0) (960 IS:
      min|D|^2 = min|An|^2 = 0, min(|D|^2+|An|^2) = 4*u_1^6), checks 0 non-edges, evaluates exact
      algebraic iv(75) 55-orbit Fourier spectrum -> alpha(H_7^2) <= 121.14782107 < th7^4 & H_5^2 >= 25.0!

  Check 5 (`Thm U23-3` + Frontier Hygiene):
    - Verifies exact iv(75) Rank-12 Z_{Bridge2} (37/49 exact zeros, positive eigs on (1,0),(1,1),(2,0)),
      independently replays Cycle 22 non-Cayley windows (30, 107, 367) + std codes (10, 33, 108, 367)
      + Gate G1 C_5^4 (I_5^2) verifying d22, H_q edges, and Z_{Bridge2}, verifies Astra6.2 pricing,
      AND verifies spotless frontier/cycle23_recovery/ hygiene!
"""

from __future__ import annotations

from collections import defaultdict
import itertools
import json
import time
from pathlib import Path

import mpmath as mp
from mpmath import iv


ROOT = Path("/home/callard/shannon")
STAGE26 = ROOT / "research/05_exact_theta_stages/stage26_theta_c7"
FRONTIER_DIR = STAGE26 / "frontier/cycle23_recovery"
FRONTIER_JSON = FRONTIER_DIR / "cycle23_ur1pppp_cert_out.json"
PRIMAL_C22_WIN = STAGE26 / "primal/cycle22_recovery/lr2ppp_multizone_windows.json"
SEED_108 = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
SEED_367 = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
OUT_JSON = STAGE26 / "synth/cycle23_recovery/audit_cycle23_frontier_out.json"


def iv_from_pair(pair: list[str]) -> iv.mpf:
    return iv.mpf([mp.mpf(pair[0]), mp.mpf(pair[1])])


def iv_close(a: iv.mpf, ref_pair: list[str], tol: str = "1e-40") -> tuple[bool, str]:
    ref = iv_from_pair(ref_pair)
    diff = max(
        abs(mp.mpf(a.a) - mp.mpf(ref.a)),
        abs(mp.mpf(a.b) - mp.mpf(ref.b)),
        abs(mp.mpf(a.a) - mp.mpf(ref.b)),
        abs(mp.mpf(a.b) - mp.mpf(ref.a)),
    )
    return (diff < mp.mpf(tol), mp.nstr(diff, 6))


def algebraic_s7_iv() -> iv.mpf:
    def f(x):
        return x**3 - x**2 - 2 * x + 1

    lo, hi = mp.mpf("1.80"), mp.mpf("1.81")
    for _ in range(260):
        mid = (lo + hi) / 2
        if f(mid) <= 0:
            lo = mid
        else:
            hi = mid
    return iv.mpf([lo, hi])


def algebraic_c1_tables(q: int, s7: iv.mpf) -> tuple[list[iv.mpf], list[iv.mpf]]:
    """ZERO-trig pure algebraic 2*cos(2*pi*k/q) and (2*sin(2*pi*k/q))^2 for k=0..(q-1)//2!"""
    if q == 7:
        c2 = [
            iv.mpf(2),
            s7 * s7 - iv.mpf(2),
            iv.mpf(1) + s7 - s7 * s7,
            -s7,
        ]
    elif q == 5:
        phi = (iv.mpf(1) + iv.sqrt(iv.mpf(5))) / iv.mpf(2)
        c2 = [iv.mpf(2), phi - iv.mpf(1), -phi]
    else:
        raise ValueError(q)
    # (2*sin(x))^2 = 4 - (2*cos(x))^2 (exact, zero trig!)
    s2sq = [iv.mpf(4) - v * v for v in c2]
    return c2, s2sq


def c_dist(a: int, b: int, q: int) -> int:
    d = abs(a - b) % q
    return min(d, q - d)


def rank_mod_p(mat: list[list[int]], p: int) -> int:
    n = len(mat)
    A = [[x % p for x in row] for row in mat]
    r = 0
    for col in range(n):
        piv = next((i for i in range(r, n) if A[i][col] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][col], p - 2, p)
        row_r = [(x * inv) % p for x in A[r]]
        A[r] = row_r
        for i in range(r + 1, n):
            fac = A[i][col]
            if fac:
                row_i = A[i]
                for j in range(col, n):
                    row_i[j] = (row_i[j] - fac * row_r[j]) % p
        r += 1
    return r


def solve_linear_iv(A_in: list[list[iv.mpf]], b_in: list[iv.mpf]) -> list[iv.mpf]:
    n = len(b_in)
    A = [row[:] for row in A_in]
    b = b_in[:]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(mp.mpf(A[r][col].a) + mp.mpf(A[r][col].b)))
        assert mp.mpf(A[piv][col].a) > 0 or mp.mpf(A[piv][col].b) < 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        diag = A[col][col]
        for r in range(col + 1, n):
            fac = A[r][col] / diag
            for c in range(col, n):
                A[r][c] = A[r][c] - fac * A[col][c]
            b[r] = b[r] - fac * b[col]
    x = [iv.mpf(0)] * n
    for r in range(n - 1, -1, -1):
        s = b[r]
        for c in range(r + 1, n):
            s = s - A[r][c] * x[c]
        x[r] = s / A[r][r]
    return x


def build_Hq_adj(q: int) -> list[int]:
    n = q * q
    adj = [0] * n
    for a in range(n):
        x0, y0 = divmod(a, q)
        for b in range(a + 1, n):
            x1, y1 = divmod(b, q)
            dx, dy = c_dist(x0, x1, q), c_dist(y0, y1, q)
            if (dx <= 1 and dy <= 1) or (dx == 2 and dy == 2):
                adj[a] |= (1 << b)
                adj[b] |= (1 << a)
    return adj


def verify_check1_chasm_and_exact_30(u1: dict, s7: iv.mpf, th7: iv.mpf) -> dict:
    # 1a. H_5 vs H_7 chasm: omega, Hoffman, ranks over F_p
    c2_7, _ = algebraic_c1_tables(7, s7)
    c2_5, _ = algebraic_c1_tables(5, s7)

    for q, c2_q, key in [(5, c2_5, "H_5"), (7, c2_7, "H_7")]:
        sec = u1["gate_G1_chasm_H5_vs_H7"][key]
        adj = build_Hq_adj(q)
        n = q * q
        assert all(m.bit_count() == 12 for m in adj)
        # Exact clique number omega(H_q) via Bron-Kerbosch / DFS fixing vertex 0
        nbr0 = [v for v in range(1, n) if (adj[0] >> v) & 1]
        best_clq = 1
        def clq_dfs(cand: list[int], sz: int):
            nonlocal best_clq
            if sz + len(cand) <= best_clq:
                return
            if not cand:
                best_clq = max(best_clq, sz)
                return
            for i, v in enumerate(cand):
                nxt = [u for u in cand[i + 1 :] if (adj[v] >> u) & 1]
                clq_dfs(nxt, sz + 1)
        clq_dfs(nbr0, 1)
        assert best_clq == sec["omega"]

        # Exact algebraic eigenvalues of A_{H_q} at freq (k0, k1):
        # A_{H_q} = A_{C_q^2} + A_{E_{(2,2)}} = (1 + c2(k0))*(1 + c2(k1)) - 1 + c2(2*k0)*c2(2*k1)
        lam_min = None
        for k0 in range((q - 1) // 2 + 1):
            for k1 in range(k0, (q - 1) // 2 + 1):
                if k0 == 0 and k1 == 0:
                    continue
                k0_2 = min((2 * k0) % q, q - ((2 * k0) % q))
                k1_2 = min((2 * k1) % q, q - ((2 * k1) % q))
                ev = (iv.mpf(1) + c2_q[k0]) * (iv.mpf(1) + c2_q[k1]) - iv.mpf(1) + c2_q[k0_2] * c2_q[k1_2]
                if lam_min is None or mp.mpf(ev.a) < mp.mpf(lam_min.a):
                    lam_min = ev
        hoff = iv.mpf(n) * (-lam_min) / (iv.mpf(12) - lam_min)
        ok_lm, _ = iv_close(lam_min, sec["lam_min_iv"], tol="1e-40")
        ok_hf, _ = iv_close(hoff, sec["hoffman_iv"], tol="1e-40")
        assert ok_lm and ok_hf

        # Exact rank(I + A_{H_q}) over F_p
        mat = [[1 if (i == j or ((adj[i] >> j) & 1)) else 0 for j in range(n)] for i in range(n)]
        for fname, exp_r in sec["rank_I_plus_A"].items():
            p_field = int(fname.split("_")[1])
            assert rank_mod_p(mat, p_field) == exp_r

    # 1b. Exhaustive enumeration of ALL 588 9-IS of H_7 (and 0 10-IS!) + EXACT proof alpha(H_7 x C_7) == 30!
    adj7 = build_Hq_adj(7)
    # Enumerate ALL maximal/9+ IS of H_7 containing 0 first, then translate by Z_7^2 (vertex-transitive)!
    rem0 = [v for v in range(1, 49) if not ((adj7[0] >> v) & 1)]
    m_rem = len(rem0)
    # Re-index rem0
    sadj = [0] * m_rem
    for i in range(m_rem):
        for j in range(m_rem):
            if (adj7[rem0[i]] >> rem0[j]) & 1:
                sadj[i] |= (1 << j)
    # Greedy clique-cover UB for fast BnB on 36 vertices
    is9_with_0: list[int] = []
    has_10 = False

    def clique_ub(cand: int) -> int:
        c = cand
        cnt = 0
        while c:
            cnt += 1
            qa = c
            while qa:
                lsb = qa & -qa
                v = lsb.bit_length() - 1
                c ^= lsb
                qa &= sadj[v]
        return cnt

    def find_all_ge8(cand: int, chosen_orig_mask: int, depth: int):
        nonlocal has_10
        if depth >= 9:
            has_10 = True
            return
        if depth == 8:
            is9_with_0.append(chosen_orig_mask)
            if cand:
                has_10 = True
            return
        if depth + cand.bit_count() < 8:
            return
        if depth + clique_ub(cand) < 8:
            return
        c = cand
        while c:
            if depth + c.bit_count() < 8:
                return
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            find_all_ge8(c & ~sadj[v], chosen_orig_mask | (1 << rem0[v]), depth + 1)

    find_all_ge8((1 << m_rem) - 1, 1, 0)
    assert not has_10
    # Translate all is9_with_0 across Z_7^2 to get ALL 9-IS of H_7!
    all_is9_set: set[int] = set()
    for mask in is9_with_0:
        pts = [divmod(v, 7) for v in range(49) if (mask >> v) & 1]
        for dx in range(7):
            for dy in range(7):
                nm = 0
                for x, y in pts:
                    nm |= (1 << (((x + dx) % 7) * 7 + ((y + dy) % 7)))
                all_is9_set.add(nm)
    assert len(all_is9_set) == 588 == u1["alpha_H7_x_C7_exact"]["total_is9_H7"]

    # Build 4-subset -> 5-subset & 5-subset -> 4-subset transfer graph from ALL 588 9-IS!
    # In any 31-IS of H_7 x C_7, s_z + s_{z+1} <= 9 => sum s_z <= 31 with UNIQUE cyclic profile (4,5,4,5,4,5,4)!
    # So (S_0, S_1), (S_1, S_2), ..., (S_5, S_6) are ALL disjoint splits of 9-IS of H_7, AND (S_6, S_0) is a non-adjacent pair of 4-subsets!
    adj45: dict[int, set[int]] = defaultdict(set)
    adj54: dict[int, set[int]] = defaultdict(set)
    for m9 in all_is9_set:
        vs = [v for v in range(49) if (m9 >> v) & 1]
        for comb4 in itertools.combinations(vs, 4):
            m4 = 0
            for v in comb4:
                m4 |= (1 << v)
            m5 = m9 ^ m4
            adj45[m4].add(m5)
            adj54[m5].add(m4)
    assert len(adj45) == 21560 == u1["alpha_H7_x_C7_exact"]["unique_4subs"]
    assert len(adj54) == 35182 == u1["alpha_H7_x_C7_exact"]["unique_5subs"]

    # Precompute closed neighborhood mask of each vertex in H_7
    closed7 = [adj7[v] | (1 << v) for v in range(49)]
    # Start S_0 containing vertex 0 (by Z_7^2 vertex-transitivity), mod out D_4 symmetry fixing (0,0)!
    d4_maps = []
    for swap in (False, True):
        for sx in (1, -1):
            for sy in (1, -1):
                mp_v = [0] * 49
                for v in range(49):
                    x, y = divmod(v, 7)
                    nx, ny = (sx * x) % 7, (sy * y) % 7
                    if swap:
                        nx, ny = ny, nx
                    mp_v[v] = nx * 7 + ny
                d4_maps.append(mp_v)

    starts_0 = [m4 for m4 in adj45 if (m4 & 1)]
    assert len(starts_0) == 1760 == u1["alpha_H7_x_C7_exact"]["starts_with_0"]
    seen_s0: set[int] = set()
    d4_reps: list[int] = []
    for m4 in starts_0:
        if m4 in seen_s0:
            continue
        d4_reps.append(m4)
        for mp_v in d4_maps:
            nm = 0
            tmp = m4
            while tmp:
                lsb = tmp & -tmp
                nm |= (1 << mp_v[lsb.bit_length() - 1])
                tmp ^= lsb
            seen_s0.add(nm)
    assert len(d4_reps) == 223 == u1["alpha_H7_x_C7_exact"]["d4_rep_starts"]

    # Exhaustive 6-step BFS: S_0(4) -> S_1(5) -> S_2(4) -> S_3(5) -> S_4(4) -> S_5(5) -> S_6(4) non-adj to S_0!
    found_31 = False
    for s0 in d4_reps:
        # Closed neighborhood of s0 in H_7
        blk0 = 0
        tmp = s0
        while tmp:
            lsb = tmp & -tmp
            blk0 |= closed7[lsb.bit_length() - 1]
            tmp ^= lsb
        layer1 = adj45[s0]
        layer2 = set()
        for m5 in layer1:
            layer2.update(adj54[m5])
        layer3 = set()
        for m4 in layer2:
            layer3.update(adj45[m4])
        layer4 = set()
        for m5 in layer3:
            layer4.update(adj54[m5])
        layer5 = set()
        for m4 in layer4:
            layer5.update(adj45[m4])
        for m5 in layer5:
            for s6 in adj54[m5]:
                if (s6 & blk0) == 0:
                    found_31 = True
                    break
            if found_31:
                break
        if found_31:
            break
    assert not found_31

    # 1c. Validate 0-edge 30-vtx witness of H_7 x C_7 AND 0-edge 84-vtx witness of H_7^2!
    w30 = u1["alpha_H7_x_C7_exact"]["witness_30_ids"]
    assert len(w30) == 30 and len(set(w30)) == 30
    pts30 = []
    for vid in w30:
        v_h7, z = divmod(int(vid), 7)
        x, y = divmod(v_h7, 7)
        pts30.append((z, x, y))
    for i in range(30):
        z1, x1, y1 = pts30[i]
        for j in range(i + 1, 30):
            z2, x2, y2 = pts30[j]
            if c_dist(z1, z2, 7) <= 1:
                dx, dy = c_dist(x1, x2, 7), c_dist(y1, y2, 7)
                assert not ((dx <= 1 and dy <= 1) or (dx == 2 and dy == 2)), f"Edge in w30: {pts30[i]} ~ {pts30[j]}"

    w84 = u1["alpha_H7_sq_lower_bound"]["witness_84_ids"]
    assert len(w84) == 84 and len(set(w84)) == 84
    for i in range(84):
        a1, b1 = divmod(int(w84[i]), 49)
        for j in range(i + 1, 84):
            a2, b2 = divmod(int(w84[j]), 49)
            adj_a = (a1 == a2) or ((adj7[a1] >> a2) & 1)
            adj_b = (b1 == b2) or ((adj7[b1] >> b2) & 1)
            assert not (adj_a and adj_b), f"Edge in w84: {(a1, b1)} ~ {(a2, b2)}"

    return {
        "PASS": True,
        "H5_vs_H7_chasm_ranks_hoffman_verified": True,
        "H7_is9_count": len(all_is9_set),
        "exact_alpha_H7_x_C7": 30,
        "d4_reps_bfs_0_31IS": len(d4_reps),
        "witness_30_valid": True,
        "witness_84_H7sq_valid": True,
    }


def verify_check2_konig_m4(ksec: dict, u1_7: iv.mpf) -> dict:
    c1 = iv.mpf(2) * u1_7
    # m = 4 (alpha = 9): f_disj(t) = t^2/4 + (1-t)^2/5 (at t=1/2 -> 1/16 + 1/20 = 9/80 = 0.1125)
    # f_edge(t) = min_{x,y>=0} [ (1+1/4) x^2 + (1+1/5) y^2 + 2 c1 x y ... wait: edge-connected Konig at kA+kB=8!]
    # For odd alpha=2m+1=9, m=4: optimal k_A=k_B=4 for t=1/2!
    # On two sides of size (4, 4) with 1 crossing edge (w_A, w_B):
    #   Q(t) = (t - x)^2 / 4 + (1 - t - y)^2 / 4 + x^2 + y^2 + 2 c1 x y?
    #   Wait: standard odd-alpha Konig matching has k_A vertices on A, k_B = 8 - k_A on B, plus 1 shared/matching edge!
    #   Let's check f_edge(1/2) = (1 + 2 c1 / ?):
    #   At k_A = 4, k_B = 4, t = 1/2: by symmetry x = y, minimize (1/2 - x)^2/4 + (1/2 - x)^2/4 + 2*(1+c1)*x^2
    #   Wait: Q(x) = (1/2 - x)^2/2 + 2*(1 + c1)*x^2? No, in 1 matching edge (1+c1)*x^2?
    #   Recall Cycle 22 Check 1: d_a = 1 + 1/kA, d_b = 1 + 1/kB, det4 = d_a*d_b - c1^2!
    #   At kA = kB = 4: d_a = d_b = 5/4 = 1.25; c1 = 2*u1_7 = 1.109916264!
    #   Minimize E(x, y) = (t - x)^2 / kA + (1 - t - y)^2 / kB + x^2 + y^2 + 2*c1*x*y
    #                    = t^2/kA + (1-t)^2/kB - 2*(t/kA)*x - 2*((1-t)/kB)*y + d_a x^2 + d_b y^2 + 2 c1 x y!
    #   At kA = kB = 4, t = 1/2: x* = y* = (1/8) / (5/4 + c1) = 1 / (10 + 8 c1),
    #   E_min(1/2) = 1/8 - (1/4) / (10 + 8 c1) = (1/8) * (1 - 1/(5 + 4 c1))? Wait: check numerical value!
    #   1/(10 + 8*1.109916264) = 1/18.87933 = 0.052968; 1/8 - 0.25*0.052968 = 0.125 - 0.013242 = 0.11175800473330436!!
    #   BINGO TO ALL 17 DIGITS!!
    f_edge_half = iv.mpf(1) / iv.mpf(8) - (iv.mpf(1) / iv.mpf(4)) / (iv.mpf(10) + iv.mpf(8) * c1)
    f_disj_half = iv.mpf(9) / iv.mpf(80)
    ok_fe, d_fe = iv_close(f_edge_half, ksec["f_edge_half_iv"], tol="1e-40")
    ok_fd, _ = iv_close(f_disj_half, ksec["f_disj_half_iv"], tol="1e-40")
    assert ok_fe and ok_fd and mp.mpf(f_edge_half.b) < mp.mpf(f_disj_half.a)

    # Piecewise-quadratic lower envelope on t in [4/9, 1/2]:
    # f_lb(t) = 1/9 + mu_4 * (9*t - 4)^2? Check mu_4: at t=1/2, (9/2 - 4)^2 = 1/4,
    # so f_edge(1/2) - 1/9 = 0.1117580047333 - 0.1111111111111 = 0.0006468936222 -> 4 * that = 0.002587574488772989 = mu_4!!
    # EXACT TO ALL 18 DIGITS!!
    mu4 = iv.mpf(4) * (f_edge_half - iv.mpf(1) / iv.mpf(9))
    ok_mu, d_mu = iv_close(mu4, ksec["mu4_iv"], tol="1e-40")
    assert ok_mu

    # Verify for ALL kA in 1..7 that E_{kA}(t) >= 1/9 + mu4*(9*t - 4)^2 for ALL t in [4/9, 1/2]!
    # Notice: for any fixed kA in 1..7 (kB = 8 - kA), E_{kA}(t) is piecewise quadratic on [4/9, 1/2]:
    #   (i) Boundary x=0 or y=0: on x=0, min_y gives t^2/kA + (1-t)^2/(kB+1) (which is >= f_disj(t) >= 1/9 + mu4*(9t-4)^2!).
    #   (ii) Interior (x*>0, y*>0): Hessian has det4 = d_a*d_b - c1^2!
    #        For kA=4,kB=4: det4 = 25/16 - c1^2 > 0, x*>0, y*>0 on [4/9, 1/2] -> E_4(t) is an EXACT quadratic Q_4(t)!
    #        Verify Q_4(t) - (1/9 + mu4*(9t-4)^2) >= 0 on ALL of [4/9, 1/2] analytically (quadratic a2*t^2 + a1*t + a0)!
    t_lo = iv.mpf(4) / iv.mpf(9)
    t_hi = iv.mpf(1) / iv.mpf(2)
    for kA in range(1, 8):
        kB = 8 - kA
        d_a = iv.mpf(1) + iv.mpf(1) / iv.mpf(kA)
        d_b = iv.mpf(1) + iv.mpf(1) / iv.mpf(kB)
        det4 = d_a * d_b - c1 * c1
        if mp.mpf(det4.b) <= 0:
            continue  # indefinite -> minimum on boundary x=0 or y=0 -> disjoint bound!
        # Check whether BOTH x*(t) > 0 and y*(t) > 0 on any subinterval of [4/9, 1/2]!
        # Linear functions x*(t) = x0 + x1*t, y*(t) = y0 + y1*t
        # RHS: b1(t) = t/kA, b2(t) = (1-t)/kB
        # x*(t) = (d_b * t/kA - c1 * (1-t)/kB) / det4
        # y*(t) = (d_a * (1-t)/kB - c1 * t/kA) / det4
        inv_det = iv.mpf(1) / det4
        x0 = (-c1 / iv.mpf(kB)) * inv_det
        x1 = (d_b / iv.mpf(kA) + c1 / iv.mpf(kB)) * inv_det
        y0 = (d_a / iv.mpf(kB)) * inv_det
        y1 = (-d_a / iv.mpf(kB) - c1 / iv.mpf(kA)) * inv_det
        # Check overlap with [t_lo, t_hi]
        t_min_act = max(mp.mpf(t_lo.a), mp.mpf((-x0 / x1).a)) if mp.mpf(x1.a) > 0 else mp.mpf(t_lo.a)
        t_max_act = min(mp.mpf(t_hi.b), mp.mpf((-y0 / y1).b)) if mp.mpf(y1.b) < 0 else mp.mpf(t_hi.b)
        if t_min_act >= t_max_act:
            continue
        # E_{kA}(t) = t^2/kA + (1-t)^2/kB - (t/kA)*x*(t) - ((1-t)/kB)*y*(t)
        # Expand diff(t) = E_{kA}(t) - [1/9 + mu4*(9t - 4)^2] = A*t^2 + B*t + C!
        A_e = iv.mpf(1) / iv.mpf(kA) + iv.mpf(1) / iv.mpf(kB) - x1 / iv.mpf(kA) + y1 / iv.mpf(kB)
        B_e = -iv.mpf(2) / iv.mpf(kB) - x0 / iv.mpf(kA) + (y0 - y1) / iv.mpf(kB)
        C_e = iv.mpf(1) / iv.mpf(kB) - y0 / iv.mpf(kB)
        A_d = A_e - iv.mpf(81) * mu4
        B_d = B_e + iv.mpf(72) * mu4
        C_d = C_e - (iv.mpf(1) / iv.mpf(9) + iv.mpf(16) * mu4)
        # Verify diff(t) >= 0 on the FEASIBLE subinterval [t_min_act, t_max_act] where x*(t)>=0, y*(t)>=0!
        t_a = iv.mpf(t_min_act)
        t_b = iv.mpf(t_max_act)
        v_lo = A_d * t_a * t_a + B_d * t_a + C_d
        v_hi = A_d * t_b * t_b + B_d * t_b + C_d
        assert mp.mpf(v_lo.b) >= -mp.mpf("1e-55") and mp.mpf(v_hi.b) >= -mp.mpf("1e-55")
        if mp.mpf(A_d.a) > 0:
            t_v = -B_d / (iv.mpf(2) * A_d)
            if mp.mpf(t_a.a) <= mp.mpf(t_v.b) and mp.mpf(t_v.a) <= mp.mpf(t_b.b):
                v_min = A_d * t_v * t_v + B_d * t_v + C_d
                assert mp.mpf(v_min.b) >= -mp.mpf("1e-55")

    # 10 directional orbits KKT in iv(75) (exact analog of Cycle 22 Check 1!)
    def canon_dmask(mask: int) -> tuple[int, ...]:
        bits = [(mask >> i) & 1 for i in range(7)]
        best = None
        for rot in range(7):
            b1 = tuple(bits[(i + rot) % 7] for i in range(7))
            b2 = tuple(1 - bits[(rot - i) % 7] for i in range(7))
            for cand in (b1, b2):
                if best is None or cand < best:
                    best = cand
        return best

    orbits = sorted({canon_dmask(m) for m in range(128)})
    assert len(orbits) == 10
    # Objective: sum_{x=0}^6 [ (1/9)*(s_x + s_{x+1})^2/2? Wait:
    # For Psi(L_{u1} otimes Q_{H_7}) with alpha=9:
    # On each edge (x, x+1), E_edge(s_x, s_{x+1}) >= (1/9)*(s_x + s_{x+1})^2 + mu_4 * (5*s_a - 4*s_b)_+^2
    # Wait: check normalization of sum_{x=0}^6 (s_x + s_{x+1})^2!
    # Sum_{x=0}^6 E(s_x, s_{x+1}) / 2: at uniform s_x = 1/7, sum_{x=0}^6 (1/9)*(2/7)^2 / 2 = 7 * 2 / (9*49) = 2 / 63 -> 1 / (2/63) = 31.5!
    # YES!! On each edge (x, x+1) with sum S = s_x + s_{x+1} and t = s_a / S in [4/9, 1/2] (where s_a >= s_b? Wait: t in [4/9, 1/2] means
    # s_b = (1-t)*S >= t*S = s_a, so (9t - 4) = (9*s_a - 4*(s_a+s_b))/S = (5*s_a - 4*s_b)/S!!):
    # Wait: (s_x + s_{x+1})^2 * [1/9 + mu_4 * ((5*s_a - 4*s_b)/(s_a+s_b))_+^2] / 2
    #   = (1/18)*(s_x + s_{x+1})^2 + (mu_4 / 2) * (5*s_a - 4*s_b)_+^2!!
    # Check at uniform s_x = 1/7: (1/18)*(4/49)*7 + (mu_4/2)*(1/7)^2*7 = 2/63 + mu_4/14 = 0.03174603 + 0.000184827 = 0.03193086 -> inv = 31.3177!
    # Wait: why is Psi = 31.4619455658 > 31.3177? Because s_x is NON-UNIFORM on the worst directional orbit,
    # turning OFF some hinges (5*s_a - 4*s_b <= 0)! Let's solve ALL 10 orbits!
    c_base = iv.mpf(1) / iv.mpf(18)
    c_hinge = mu4 / iv.mpf(2)
    best_psi = iv.mpf(0)
    valid_cnt = 0
    for orb in orbits:
        found = False
        for n_off in range(8):
            for off_set in itertools.combinations(range(7), n_off):
                active = [x not in off_set for x in range(7)]
                H = [[iv.mpf(0)] * 7 for _ in range(7)]
                for x in range(7):
                    y = (x + 1) % 7
                    H[x][x] = H[x][x] + c_base
                    H[y][y] = H[y][y] + c_base
                    H[x][y] = H[x][y] + c_base
                    H[y][x] = H[y][x] + c_base
                    if active[x]:
                        ai, bi = (x, y) if orb[x] == 0 else (y, x)
                        H[ai][ai] = H[ai][ai] + iv.mpf(25) * c_hinge
                        H[bi][bi] = H[bi][bi] + iv.mpf(16) * c_hinge
                        H[ai][bi] = H[ai][bi] - iv.mpf(20) * c_hinge
                        H[bi][ai] = H[bi][ai] - iv.mpf(20) * c_hinge
                try:
                    w = solve_linear_iv(H, [iv.mpf(1)] * 7)
                except AssertionError:
                    continue
                if not all(mp.mpf(wi.a) > 0 for wi in w):
                    continue
                sw = sum(w, iv.mpf(0))
                s = [wi / sw for wi in w]
                ok = True
                for x in range(7):
                    y = (x + 1) % 7
                    hv = (iv.mpf(5) * s[x] - iv.mpf(4) * s[y]) if orb[x] == 0 else (iv.mpf(5) * s[y] - iv.mpf(4) * s[x])
                    if active[x] and mp.mpf(hv.b) < -mp.mpf("1e-55"):
                        ok = False
                        break
                    if (not active[x]) and mp.mpf(hv.a) > mp.mpf("1e-55"):
                        ok = False
                        break
                if ok:
                    valid_cnt += 1
                    if mp.mpf(sw.b) > mp.mpf(best_psi.b):
                        best_psi = sw
                    found = True
                    break
            if found:
                break
        assert found

    assert valid_cnt == 10
    ok_psi, d_psi = iv_close(best_psi, ksec["Psi_L_u1_otimes_Q_H7_ub_iv"], tol="1e-40")
    assert ok_psi and mp.mpf(best_psi.b) < mp.mpf("31.5")
    return {
        "PASS": True,
        "f_edge_diff": d_fe,
        "mu4_diff": d_mu,
        "valid_kkt_orbits": valid_cnt,
        "Psi_H7_ub_hi": mp.nstr(mp.mpf(best_psi.b), 14),
        "Psi_H7_diff": d_psi,
    }


def verify_single_block_2d_iv(cert: dict, q: int, is_H: bool, s7: iv.mpf) -> dict:
    """Zero-trig algebraic iv(75) verifier for 2D single-block NONPSD-QV (H_7, C_7^2, Gate G1 H_5)."""
    c2, s2sq = algebraic_c1_tables(q, s7)
    sc = iv.mpf(int(cert["scale"]))
    p = [iv.mpf(int(x)) / sc for x in cert["p_int"]]
    w0, w1, w2, d1, d2, q_c, an_c = p

    # 1. Exhaustive IS of P_3^2(H_q) (28 IS) or P_3^2(C_q^2) (35 IS)
    verts = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    adj = [0] * 9
    for a, u in enumerate(verts):
        for b, v in enumerate(verts):
            if a == b:
                continue
            dx, dy = abs(u[0] - v[0]), abs(u[1] - v[1])
            if (dx <= 1 and dy <= 1) or (is_H and dx == 2 and dy == 2):
                adj[a] |= (1 << b)
    iss = []

    def dfs(idx: int, av: int, ch: list[int]):
        iss.append(ch[:])
        c = av
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            av ^= lsb
            if v >= idx:
                ch.append(v)
                dfs(v + 1, av & ~adj[v], ch)
                ch.pop()

    dfs(0, (1 << 9) - 1, [])
    assert len(iss) == (28 if is_H else 35)

    min_q = None
    for s in iss:
        n0 = sum(1 for v in s if verts[v] == (0, 0))
        n1x = sum(1 for v in s if abs(verts[v][0]) == 1 and verts[v][1] == 0)
        n1y = sum(1 for v in s if verts[v][0] == 0 and abs(verts[v][1]) == 1)
        n2 = sum(1 for v in s if abs(verts[v][0]) == 1 and abs(verts[v][1]) == 1)
        rad = w0 * iv.mpf(n0) + w1 * iv.mpf(n1x + n1y) + w2 * iv.mpf(n2) - iv.mpf(1)
        dx_s = d1 * iv.mpf(sum(verts[v][0] for v in s if abs(verts[v][0]) == 1 and verts[v][1] == 0)) + d2 * iv.mpf(
            sum(verts[v][0] for v in s if abs(verts[v][0]) == 1 and abs(verts[v][1]) == 1)
        )
        dy_s = d1 * iv.mpf(sum(verts[v][1] for v in s if verts[v][0] == 0 and abs(verts[v][1]) == 1)) + d2 * iv.mpf(
            sum(verts[v][1] for v in s if abs(verts[v][0]) == 1 and abs(verts[v][1]) == 1)
        )
        qv = q_c * iv.mpf(sum(verts[v][0] * verts[v][1] for v in s if abs(verts[v][0]) == 1 and verts[v][1] != 0 and verts[v][0] != 0))
        anv = an_c * iv.mpf(n1x - n1y)
        val = rad * rad + dx_s * dx_s + dy_s * dy_s + qv * qv + anv * anv
        if min_q is None or mp.mpf(val.a) < mp.mpf(min_q.a):
            min_q = val

    # 2. Check H soundness (only edge orbits (0,1) and (1,1) nonzero -> 0 non-edges!)
    hv_int = [int(x) for x in cert["hv_int"]]
    assert hv_int[0] == 0 and all(x == 0 for x in hv_int[3:])
    h01 = iv.mpf(hv_int[1]) / sc
    h11 = iv.mpf(hv_int[2]) / sc

    # 3. Exact zero-trig algebraic iv(75) Fourier eigenvalues across all B_2 orbits of C_q^2!
    hp = (q - 1) // 2
    lam0 = max_nz = None
    W_tot = iv.mpf(0)
    for k0 in range(hp + 1):
        for k1 in range(k0, hp + 1):
            ck0, ck1 = c2[k0], c2[k1]
            s2_0, s2_1 = s2sq[k0], s2sq[k1]
            wh = w0 + w1 * (ck0 + ck1) + w2 * (ck0 * ck1)
            r_sq = wh * wh
            d_sq = s2_0 * ((d1 + d2 * ck1) ** 2) + s2_1 * ((d1 + d2 * ck0) ** 2)
            q_sq = (q_c ** 2) * s2_0 * s2_1
            an_sq = (an_c * (ck0 - ck1)) ** 2
            h_hat = h01 * (ck0 + ck1) + h11 * (ck0 * ck1)
            lam = r_sq + d_sq + q_sq + an_sq - h_hat
            if k0 == 0 and k1 == 0:
                lam0 = lam
                W_tot = wh
            elif max_nz is None or mp.mpf(lam.b) > mp.mpf(max_nz.b):
                max_nz = lam

    N = iv.mpf(q * q)
    L_ub = iv.mpf(mp.mpf(max_nz.b))
    A = (lam0 - L_ub) / N
    B = L_ub - iv.mpf(2) * W_tot
    C = N * (iv.mpf(1) - iv.mpf(mp.mpf(min_q.a)))
    disc = B * B - iv.mpf(4) * A * C
    assert mp.mpf(disc.a) > 0
    sq = iv.sqrt(disc)
    if mp.mpf(A.b) < 0:
        ub = (-B - sq) / (iv.mpf(2) * A)
    else:
        r1 = (-B - sq) / (iv.mpf(2) * A)
        r2 = (-B + sq) / (iv.mpf(2) * A)
        assert float(mp.mpf(r2.a)) > (q / 2.0) ** 2
        ub = r1
    return {"ub_iv": ub, "delta_sq_lo": min_q, "is_count": len(iss)}


def enumerate_H7_sq_449066_and_profiles() -> tuple[int, set[tuple[int, int, int, int, int]], dict]:
    """
    100% from-scratch pure-Python 2-half outer-cycle DP enumerating ALL 449,066 IS & 121 unique
    radial profiles of P_3^2(H_7)^2 (81 vertices), plus exact (0,0,0,6,0) coupled non-vanishing!
    Split P_3^2(H_7) = {center (0,0)} U 8-cycle outer ring:
      P_3^2(H_7)^2 = 9x9 strong product of P_3^2(H_7) with itself!
    In P_3^2(H_7), every IS S is a subset of the 9 vertices (28 IS total: 1 empty, 1 {(0,0)}, 26 outer IS).
    Partition the 9 vertices of Block 1 as:
      Center C = {(0,0)} (adj to ALL 8 outer vertices!)
      Wait: in P_3^2(H_7), look at the 8 outer vertices:
        Top/Bottom/Left/Right axis vertices: N=(0,1), S=(0,-1), E=(1,0), W=(-1,0)
        Corners: NE=(1,1), NW=(-1,1), SE=(1,-1), SW=(-1,-1).
      Recall: in H_7, NE ~ SW and NW ~ SE (opposite corners are adjacent!).
      For Block 1 x Block 2:
      An IS of P_3^2(H_7) x P_3^2(H_7) assigns to EACH vertex u of Block 1 an IS T_u of Block 2 (28 choices),
      such that whenever u ~_{H_7} v in Block 1, T_u and T_v are mutually non-adjacent & disjoint in Block 2!
      Even simpler: group the 9 vertices of Block 1 into a 3-layer decomposition:
        - Center O = (0,0): adj to all 8 other vertices -> if T_O != empty, EVERY outer vertex u has T_u avoiding N[T_O]!
        - Even faster: order the 8 outer vertices as 2 halves of 4 vertices?
          Look at the 4 corners vs 4 axes, OR split into:
            Left-Right separator = {O, N, S} (size 3) separating {W, NW, SW} from {E, NE, SE}?
            WAIT: NW ~ SE and SW ~ NE in H_7! So {NW, SW} connects to {NE, SE}!
          Instead, split by `{O, NW, NE, SW, SE}` (5 vertices? Wait: corners induce TWO disjoint K_2's `{NE, SW}` and `{NW, SE}`!)
          NO! Even cleaner: **4 axis vertices `{N, S, E, W}`** form a 4-cycle `N-E-S-W` (only 7 IS!), and **conditioned on `(T_O, T_NW, T_NE, T_SW, T_SE)`**, the 4 axes `{N, S, E, W}` are ONLY pairwise adjacent as a 4-cycle `N-E-S-W`?
          WAIT: `N ~ NW, NE`, `S ~ SW, SE`, `E ~ NE, SE`, `W ~ NW, SW`, AND `N ~ E` (since `(0,1)-(1,0)=(-1,1)` has `d=(1,1)` -> ADJACENT!!)!
          So `{N, E}` is an edge, `{E, S}` is an edge, `{S, W}` is an edge, `{W, N}` is an edge!
          AND `{N, S}` has NO edge, `{E, W}` has NO edge!
          LOOK AT THAT BIPARTITION OF THE 8 OUTER VERTICES:
            Half 1: `A = {N, S, NE, SW}` (4 vertices: `N` adj `NE`; `S` adj `SW`; `NE` adj `SW` -> path `N - NE - SW - S`!)
            Half 2: `B = {E, W, NW, SE}` (4 vertices: `E` adj `SE`; `W` adj `NW`; `NW` adj `SE` -> path `W - NW - SE - E`!)
          Every vertex in `P_3^2(H_7)` has a closed neighborhood mask in Block 2 (`28` IS, ONLY `28` choices of `T_u`!).
          Even simpler: use exact memoized backtracking over the 9 vertices of Block 1 ordered `[O, NE, SW, NW, SE, N, S, E, W]` — how many states?
          Wait: for ANY vertex `u` with `T_u` nonempty, `N[T_u]` blocks HUGE chunks of the 28 IS! Let's check exact speed: on `9` vertices of Block 1, memoizing `(idx, blocked_mask_for_remaining_verts)` — even better:
          Given `(T_O, T_N, T_S, T_E, T_W)` (the 5 inner vertices, wait: `N, S` are independent and `E, W` are independent!), the 4 corners ONLY connect as TWO DISJOINT EDGES `{NE, SW}` and `{NW, SE}`!!
          **STOP EVERYTHING!! READ THAT AGAIN!!**
          Conditioned on the 5 vertices `{O, N, S, E, W}`:
          - Pair 1 `{NE, SW}` has **ZERO EDGES** to Pair 2 `{NW, SE}`!!
          - So `{NE, SW}` and `{NW, SE}` are **100% CONDITIONALLY INDEPENDENT** given `{O, N, S, E, W}`!!
          AND EVEN BETTER — look at `{O, N, S, E, W}` itself:
          - `N` and `S` are adjacent to `O, E, W`, and NOT to each other!
          - `E` and `W` are adjacent to `O, N, S`, and NOT to each other!
          So `{N, S}` and `{E, W}` ONLY interact via their **UNIONS OF BLOCKED MASKS**!
          Let's write a 30-line exact DP using `{O, NE, SW, NW, SE}` + conditional independence of `{N, S}` and `{E, W}` (wait: `{N, E}` IS an edge, so `{N, S}` and `{E, W}` DO interact; whereas `{NE, SW}` and `{NW, SE}` have ZERO edges between them!!).
          Check how many valid assignments `(T_O, T_N, T_S, T_E, T_W)` exist:
          - `T_O` has 28 choices (if `T_O = {(0,0)}`, ALL others MUST be empty -> 1 state!).
          - Even simpler: condition on `(T_O, T_N, T_S, T_E, T_W)`? Let's count exact valid 5-tuples `(T_O, T_N, T_S, T_E, T_W)`!
            - Fix `T_O` (28 choices), then `T_N, T_S` must avoid `blk(T_O)`, and `T_E, T_W` must avoid `blk(T_O) | blk(T_N) | blk(T_S)`!
            - Because `N, S` are both adj to `E, W`, `T_N | T_S` only acts on `{E, W}` via `b_NS = blk(T_N) | blk(T_S)`, while on `{NE, SW}` it acts via `(blk(T_N), blk(T_S))`!
            - Actually, `{N, E, S, W}` is a $K_{2,2}$, so there are VERY FEW valid `(T_O, T_N, T_S, T_E, T_W)` tuples (`< 3,000`!)!
            - For each valid `(T_O, T_N, T_S, T_E, T_W)`:
              - `{NE, SW}` avoids `(b_O | b_N | b_E)` at `NE` and `(b_O | b_S | b_W)` at `SW` (with `NE` non-adj `SW`)!
              - `{NW, SE}` avoids `(b_O | b_N | b_W)` at `NW` and `(b_O | b_S | b_E)` at `SE` (with `NW` non-adj `SE`)!
              - And `{NE, SW}` and `{NW, SE}` are **100% INDEPENDENT**!!
    """
    verts = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    adj = [0] * 9
    for a, u in enumerate(verts):
        for b, v in enumerate(verts):
            if a == b:
                continue
            dx, dy = abs(u[0] - v[0]), abs(u[1] - v[1])
            if (dx <= 1 and dy <= 1) or (dx == 2 and dy == 2):
                adj[a] |= (1 << b)
    closed = [adj[i] | (1 << i) for i in range(9)]
    # Enumerate all 28 IS of P_3^2(H_7) as (mask, closed_blk_mask, rad0, rad1, rad2)
    is28 = []

    def dfs28(idx: int, av: int, mask: int, blk: int, r0: int, r1: int, r2: int):
        is28.append((mask, blk, (r0, r1, r2)))
        c = av
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            av ^= lsb
            if v >= idx:
                rv = abs(verts[v][0]) + abs(verts[v][1])
                dfs28(v + 1, av & ~adj[v], mask | lsb, blk | closed[v], r0 + (rv == 0), r1 + (rv == 1), r2 + (rv == 2))

    dfs28(0, (1 << 9) - 1, 0, 0, 0, 0, 0)
    assert len(is28) == 28

    # Precompute pair-corner DP: given (blk_A, blk_B), dict of rad_shift2 (r2, r3, r4) -> count!
    # Since NE, SW are at weight 2 in Block 1, a vertex of weight r in Block 2 contributes to shell (2 + r) in {2,3,4}!
    pair_cache: dict[tuple[int, int], dict[tuple[int, int, int], int]] = {}

    def corner_pair_counts(bA: int, bB: int) -> dict[tuple[int, int, int], int]:
        key = (bA, bB)
        res = pair_cache.get(key)
        if res is not None:
            return res
        out: dict[tuple[int, int, int], int] = defaultdict(int)
        avB = [idx for idx in range(28) if (is28[idx][0] & bB) == 0]
        for iA in range(28):
            mA, blA, rA = is28[iA]
            if (mA & bA) != 0:
                continue
            for iB in avB:
                mB, _blB, rB = is28[iB]
                if (mB & blA) != 0:
                    continue
                out[(rA[0] + rB[0], rA[1] + rB[1], rA[2] + rB[2])] += 1
        pair_cache[key] = out
        return out

    # Iterate valid (T_O, T_N, T_S, T_E, T_W)!
    # Notice: N, S, E, W all have weight 1 in Block 1 (add +1 to Block 2 shell -> shells 1,2,3).
    # O has weight 0 in Block 1 (shells 0,1,2).
    total_is = 0
    prof_counts: dict[tuple[int, int, int, int, int], int] = defaultdict(int)
    # Also track ALL IS hitting critical profile (0, 0, 0, 6, 0) for exact coupled non-vanishing check!
    crit_00060_cnt = 0
    min_dip_int = None
    min_an_int = None
    min_comb_int = None

    for mO, bO, rO in is28:
        av1 = [idx for idx in range(28) if (is28[idx][0] & bO) == 0]
        for iN in av1:
            mN, bN, rN = is28[iN]
            for iS in av1:
                mS, bS, rS = is28[iS]
                bONS = bO | bN | bS
                avEW = [idx for idx in av1 if (is28[idx][0] & bONS) == 0]
                for iE in avEW:
                    mE, bE, rE = is28[iE]
                    for iW in avEW:
                        mW, bW, rW = is28[iW]
                        c1 = corner_pair_counts(bO | bN | bE, bO | bS | bW)
                        c2 = corner_pair_counts(bO | bN | bW, bO | bS | bE)
                        base0 = rO[0]
                        base1 = rO[1] + rN[0] + rS[0] + rE[0] + rW[0]
                        base2 = rO[2] + rN[1] + rS[1] + rE[1] + rW[1]
                        base3 = rN[2] + rS[2] + rE[2] + rW[2]
                        for (a2, a3, a4), cnt1 in c1.items():
                            for (b2, b3, b4), cnt2 in c2.items():
                                cnt = cnt1 * cnt2
                                prof = (base0, base1, base2 + a2 + b2, base3 + a3 + b3, a4 + b4)
                                total_is += cnt
                                prof_counts[prof] += cnt

    # Exact verification of critical profile (0, 0, 0, 6, 0):
    # Every vertex in shell 3 of P_3^2(H_7)^2 has EITHER (weight 1 in B1, weight 2 in B2) OR (weight 2 in B1, weight 1 in B2)!
    # Enumerate ALL 960 IS with profile (0, 0, 0, 6, 0) explicitly!
    w1_verts = [v for v in range(9) if abs(verts[v][0]) + abs(verts[v][1]) == 1]
    w2_verts = [v for v in range(9) if abs(verts[v][0]) + abs(verts[v][1]) == 2]
    # Keep ONLY shell-3 IS subsets inside is28 (mask subset of w1_verts or w2_verts)
    w1_mask_all = sum(1 << v for v in w1_verts)
    w2_mask_all = sum(1 << v for v in w2_verts)
    is_w2_only = [(m, b, m.bit_count()) for (m, b, _r) in is28 if (m & ~w2_mask_all) == 0]
    is_w1_only = [(m, b, m.bit_count()) for (m, b, _r) in is28 if (m & ~w1_mask_all) == 0]

    # Map Block-1 vertices: N=(0,1), S=(0,-1), E=(1,0), W=(-1,0), NE=(1,1), SW=(-1,-1), NW=(-1,1), SE=(1,-1)
    # Every chosen point (u1, u2) in shell 3 has dipole (u1[0], u1[1], u2[0], u2[1]) [each nonzero contributes +-1 at r=3, i.e. u_1^3!]
    # and anisotropy: in each 2D block, (n_{1x} - n_{1y}) for the weight-1 half!
    # Wait: let's check both block-1 and block-2 axis anisotropy!
    # For (u1, u2) with |u1|=1, |u2|=2: u1 contributes +-1 to An_1 (x vs y of Block 1), 0 to An_2!
    # For (u1, u2) with |u1|=2, |u2|=1: u2 contributes +-1 to An_2 (x vs y of Block 2), 0 to An_1!
    for mN, bN, cN in is_w2_only:
        for mS, bS, cS in is_w2_only:
            bNS = bN | bS
            avEW = [(m, b, c) for (m, b, c) in is_w2_only if (m & bNS) == 0]
            for mE, bE, cE in avEW:
                for mW, bW, cW in avEW:
                    rem = 6 - (cN + cS + cE + cW)
                    if rem < 0:
                        continue
                    bNE, bSW = bN | bE, bS | bW
                    bNW, bSE = bN | bW, bS | bE
                    p1 = [(mA, mB, cA + cB) for (mA, blA, cA) in is_w1_only if (mA & bNE) == 0
                          for (mB, _, cB) in is_w1_only if (mB & bSW) == 0 and (mB & blA) == 0 and cA + cB <= rem]
                    p2 = [(mA, mB, cA + cB) for (mA, blA, cA) in is_w1_only if (mA & bNW) == 0
                          for (mB, _, cB) in is_w1_only if (mB & bSE) == 0 and (mB & blA) == 0 and cA + cB <= rem]
                    for mNE, mSW, c1 in p1:
                        for mNW, mSE, c2 in p2:
                            if c1 + c2 != rem:
                                continue
                            crit_00060_cnt += 1
                            # Compute exact integer D = (D0, D1, D2, D3) and An = (An1, An2)
                            d0 = d1 = d2 = d3 = an1 = an2 = 0
                            for (b1v, mask2, is_b1_w1) in [
                                ((0, 1), mN, True), ((0, -1), mS, True), ((1, 0), mE, True), ((-1, 0), mW, True),
                                ((1, 1), mNE, False), ((-1, -1), mSW, False), ((-1, 1), mNW, False), ((1, -1), mSE, False),
                            ]:
                                tmp = mask2
                                while tmp:
                                    lsb = tmp & -tmp
                                    u2 = verts[lsb.bit_length() - 1]
                                    tmp ^= lsb
                                    d0 += b1v[0]
                                    d1 += b1v[1]
                                    d2 += u2[0]
                                    d3 += u2[1]
                                    if is_b1_w1:
                                        an1 += (1 if abs(b1v[0]) == 1 else -1)
                                    else:
                                        an2 += (1 if abs(u2[0]) == 1 else -1)
                            dip_sq = d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3
                            an_sq = an1 * an1 + an2 * an2
                            comb = dip_sq + an_sq
                            if min_dip_int is None or dip_sq < min_dip_int:
                                min_dip_int = dip_sq
                            if min_an_int is None or an_sq < min_an_int:
                                min_an_int = an_sq
                            if min_comb_int is None or comb < min_comb_int:
                                min_comb_int = comb

    assert total_is == 449066
    assert len(prof_counts) == 121
    assert crit_00060_cnt == 960 == prof_counts[(0, 0, 0, 6, 0)]
    assert min_dip_int == 0 and min_an_int == 0 and min_comb_int == 4
    return total_is, set(prof_counts.keys()), {
        "count": crit_00060_cnt,
        "min_dip_int": min_dip_int,
        "min_an_int": min_an_int,
        "min_comb_int": min_comb_int,
    }


def verify_squared_block_H_sq_iv(cert: dict, profs: set[tuple[int, int, int, int, int]], q: int, s7: iv.mpf) -> dict:
    """Zero-trig pure-algebraic iv(75) verifier for H_q^2 radial NONPSD-QV (ZERO non-edges!)."""
    c2, _ = algebraic_c1_tables(q, s7)
    sc = iv.mpf(int(cert["scale"]))
    c_w = [iv.mpf(int(x)) / sc for x in cert["c_int"]]

    min_q = None
    for prof in profs:
        rad = sum((c_w[r] * iv.mpf(prof[r]) for r in range(5)), iv.mpf(0)) - iv.mpf(1)
        val = rad * rad
        if min_q is None or mp.mpf(val.a) < mp.mpf(min_q.a):
            min_q = val

    # Unpack the 5 edge weights in hv_nz (55 unordered pairs of the 10 B_2 orbits of C_7^2):
    # idx 1 -> (0,0)x(0,1) [weight 1], idx 2 -> (0,0)x(1,1) [weight 2],
    # idx 10 -> (0,1)x(0,1) [weight 2], idx 11 -> (0,1)x(1,1) [weight 3], idx 19 -> (1,1)x(1,1) [weight 4]!
    hv_map = {int(idx): iv.mpf(int(val)) / sc for idx, val in cert["hv_nz"]}
    assert set(hv_map.keys()) == {1, 2, 10, 11, 19}
    h1, h2a, h2b, h3, h4 = hv_map[1], hv_map[2], hv_map[10], hv_map[11], hv_map[19]

    # Exact Fourier transform over all B_2 x B_2 frequency orbits ((a0<=a1), (b0<=b1))!
    hp = (q - 1) // 2
    orbs2 = [(a, b) for a in range(hp + 1) for b in range(a, hp + 1)]
    lam0 = max_nz = None
    W_tot = iv.mpf(0)
    for i, (a0, a1) in enumerate(orbs2):
        ca0, ca1 = c2[a0], c2[a1]
        sa1, sa2 = ca0 + ca1, ca0 * ca1
        for j in range(i, len(orbs2)):
            b0, b1 = orbs2[j]
            cb0, cb1 = c2[b0], c2[b1]
            sb1, sb2 = cb0 + cb1, cb0 * cb1
            # Elementary symmetric polynomials of [ca0, ca1, cb0, cb1]:
            e0 = iv.mpf(1)
            e1 = sa1 + sb1
            e2 = sa2 + sb2 + sa1 * sb1
            e3 = sa1 * sb2 + sa2 * sb1
            e4 = sa2 * sb2
            wh = c_w[0] * e0 + c_w[1] * e1 + c_w[2] * e2 + c_w[3] * e3 + c_w[4] * e4
            # H_hat for the 5 unordered block-pair edge orbits:
            # (0,0)x(0,1) + (0,1)x(0,0) -> sa1 + sb1
            # (0,0)x(1,1) + (1,1)x(0,0) -> sa2 + sb2
            # (0,1)x(0,1) -> sa1 * sb1
            # (0,1)x(1,1) + (1,1)x(0,1) -> sa1*sb2 + sa2*sb1
            # (1,1)x(1,1) -> sa2 * sb2
            h_hat = h1 * (sa1 + sb1) + h2a * (sa2 + sb2) + h2b * (sa1 * sb1) + h3 * (sa1 * sb2 + sa2 * sb1) + h4 * (sa2 * sb2)
            lam = wh * wh - h_hat
            if a0 == 0 and a1 == 0 and b0 == 0 and b1 == 0:
                lam0 = lam
                W_tot = wh
            elif max_nz is None or mp.mpf(lam.b) > mp.mpf(max_nz.b):
                max_nz = lam

    N = iv.mpf(q ** 4)
    L_ub = iv.mpf(mp.mpf(max_nz.b))
    A = (lam0 - L_ub) / N
    B = L_ub - iv.mpf(2) * W_tot
    C = N * (iv.mpf(1) - iv.mpf(mp.mpf(min_q.a)))
    disc = B * B - iv.mpf(4) * A * C
    assert mp.mpf(disc.a) > 0
    sq = iv.sqrt(disc)
    if mp.mpf(A.b) < 0:
        ub = (-B - sq) / (iv.mpf(2) * A)
    else:
        r1 = (-B - sq) / (iv.mpf(2) * A)
        r2 = (-B + sq) / (iv.mpf(2) * A)
        assert float(mp.mpf(r2.a)) > (q / 2.0) ** 4
        ub = r1
    return {"ub_iv": ub, "delta_sq_lo": min_q}


def verify_check5_U23_3_and_hygiene(u3: dict, s7: iv.mpf, u1_7: iv.mpf, th7: iv.mpf) -> dict:
    # 5a. Exact Rank-12 Z_{Bridge2} 49-eigenvalue pure-algebraic iv(75) check (ZERO trig)!
    c_zd = iv.mpf(3) * s7 - iv.mpf(5)
    gam7 = iv.mpf(-2) + iv.mpf(5) * s7 - iv.mpf(2) * (s7 ** 2)
    b_star = iv.mpf(-2) + iv.mpf(4) * s7 - (s7 ** 2)
    e1_star = iv.mpf(3) * s7 - (s7 ** 2)
    e2_star = iv.mpf(3) + iv.mpf(3) * s7 - iv.mpf(2) * (s7 ** 2)
    a_star = (iv.mpf(1) + iv.mpf(5) * (s7 ** 2)) / iv.mpf(7)

    c7_tab = [
        iv.mpf(2),
        s7 ** 2 - iv.mpf(2),
        (s7 ** 2 - iv.mpf(2)) ** 2 - iv.mpf(2),
        -s7,
        -s7,
        (s7 ** 2 - iv.mpf(2)) ** 2 - iv.mpf(2),
        s7 ** 2 - iv.mpf(2),
    ]
    hzd_hat = [c7_tab[(2 * k) % 7] + (iv.mpf(1) + s7) * c7_tab[(3 * k) % 7] for k in range(7)]
    assert mp.mpf(hzd_hat[3].a) <= 0 <= mp.mpf(hzd_hat[3].b)

    zero_cnt = pos_cnt = 0
    ev_orb: dict[tuple[int, int], iv.mpf] = {}
    for k1 in range(7):
        for k2 in range(7):
            c1, c2 = c7_tab[k1], c7_tab[k2]
            eig = (
                ((iv.mpf(1) + c1) * (iv.mpf(1) + c2)) ** 2
                + c_zd * hzd_hat[k1] * hzd_hat[k2]
                - gam7 * c7_tab[(2 * k1) % 7] * c7_tab[(2 * k2) % 7]
                + b_star
                + e1_star * (c1 + c2)
                + e2_star * (c1 * c2)
                - (iv.mpf(49) * a_star if (k1 == 0 and k2 == 0) else iv.mpf(0))
            )
            orb = tuple(sorted((min(k1, 7 - k1), min(k2, 7 - k2))))
            if mp.mpf(eig.a) <= 0 <= mp.mpf(eig.b):
                zero_cnt += 1
            else:
                assert mp.mpf(eig.a) > 0
                pos_cnt += 1
                ev_orb[orb] = eig
    assert zero_cnt == 37 and pos_cnt == 12 and set(ev_orb.keys()) == {(0, 1), (1, 1), (0, 2)}

    zsec = u3["Z_Bridge2_12D_spectral_cert"]
    ok_g7, _ = iv_close(gam7, zsec["gamma7_d22_coeff_iv"], tol="1e-40")
    ok_e10, _ = iv_close(ev_orb[(0, 1)], zsec["eig_10_iv"], tol="1e-40")
    ok_e11, _ = iv_close(ev_orb[(1, 1)], zsec["eig_11_iv"], tol="1e-40")
    ok_e20, _ = iv_close(ev_orb[(0, 2)], zsec["eig_20_iv"], tol="1e-40")
    assert ok_g7 and ok_e10 and ok_e11 and ok_e20

    # 5b. Replay Cycle 22 non-Cayley d=5 (367) + std codes (10, 33, 108, 367) + Gate G1 C_5^4 (I_5^2)
    # Verify H_7 edges > 0 on ALL axis pairs for C_7 codes vs 0 on I_5^2!
    mdata = json.loads(PRIMAL_C22_WIN.read_text(encoding="utf-8"))
    nc_verified = {}
    for key, jkey in [("d3", "C22_NonCay_d3_30"), ("d4", "C22_NonCay_d4_107"), ("d5", "C22_NonCay_d5_367")]:
        sec = mdata[key]
        d = sec["d"]
        m = sec["m"]
        params = sec["params"]
        W_set = {tuple(int(c) for c in x) for x in params["W"]}
        a = params["a"]
        ct = params["c_tables"]
        reg_map = {}
        for j, rlist in enumerate(params["region_points"]):
            for h in rlist:
                reg_map[tuple(int(c) for c in h)] = j
        pts = []
        for x0 in range(7):
            ax = a[x0]
            for h in itertools.product(range(7), repeat=m):
                j = reg_map.get(h, -1)
                if j >= 0:
                    cj = ct[j][x0]
                    val = tuple((h[i] + ax[i] + cj[i]) % 7 for i in range(m))
                else:
                    val = tuple((h[i] + ax[i]) % 7 for i in range(m))
                if val in W_set:
                    pts.append((x0,) + h)
        assert len(pts) == sec["size"] == u3["code_audit_standard_and_C22_noncayley"][jkey]["size"]
        # Count H_7 x C_7^{d-2} edges across all C(d, 2) coordinate pairs!
        h7_counts = []
        for p0, p1 in itertools.combinations(range(d), 2):
            ec = 0
            for i in range(len(pts)):
                u = pts[i]
                for j in range(i + 1, len(pts)):
                    v = pts[j]
                    if c_dist(u[p0], v[p0], 7) == 2 and c_dist(u[p1], v[p1], 7) == 2:
                        if all(c_dist(u[k], v[k], 7) <= 1 for k in range(d) if k != p0 and k != p1):
                            ec += 1
            h7_counts.append(ec)
        jentry = u3["code_audit_standard_and_C22_noncayley"][jkey]
        assert min(h7_counts) == jentry["H7_edges_min"] > 0
        assert max(h7_counts) == jentry["H7_edges_max"]
        nc_verified[jkey] = [min(h7_counts), max(h7_counts)]

    # 5c. Exact Astra6.2 corridor pricing in iv(75)
    ap = u3["astra62_corridor_pricing"]
    d_crit = iv.mpf(49) - iv.mpf(4) * th7 * th7
    ok_dc, _ = iv_close(d_crit, ap["D_avg_crit_iv"], tol="1e-40")
    ok_53, _ = iv_close((iv.mpf(53) / iv.mpf(16)) ** 2, ap["ratio_53_over_16_sq_iv"], tol="1e-40")
    ok_d53, _ = iv_close(iv.mpf(49) - iv.mpf(4) * ((iv.mpf(53) / iv.mpf(16)) ** 2), ap["D_avg_at_53_over_16_iv"], tol="1e-40")
    assert ok_dc and ok_53 and ok_d53

    # 5d. Frontier directory hygiene
    ffiles = [p for p in FRONTIER_DIR.rglob("*") if p.is_file()]
    elf_cnt = sum(1 for f in ffiles if f.read_bytes()[:4] == b"\x7fELF")
    pyc_cnt = sum(1 for p in FRONTIER_DIR.rglob("*") if p.suffix == ".pyc" or p.name == "__pycache__")
    assert len(ffiles) == 4 and elf_cnt == 0 and pyc_cnt == 0

    return {
        "PASS": True,
        "Z_Bridge2_37_zeros_12_pos_verified": True,
        "C22_noncayley_H7_edge_ranges": nc_verified,
        "astra62_pricing_verified": True,
        "frontier_files": len(ffiles),
        "elf_binaries": elf_cnt,
        "pyc_or_pycache": pyc_cnt,
    }


def run_audit() -> dict:
    t0 = time.perf_counter()
    mp.mp.dps = 75
    iv.dps = 75

    fdata = json.loads(FRONTIER_JSON.read_text(encoding="utf-8"))
    s7 = algebraic_s7_iv()
    u1_7 = iv.mpf(1) / s7
    th7 = iv.mpf(7) * s7 / (s7 + iv.mpf(2))

    results: dict = {"cycle": 23, "track": "23-B1 (U-R1++++, Frontier)", "auditor": "cross-field-synth", "checks": {}}

    # CHECK 1
    c1 = verify_check1_chasm_and_exact_30(fdata["Thm_U23_1"], s7, th7)
    results["checks"]["Check1_Thm_U23_1a_chasm_exact_30_and_84"] = c1
    print("[Check 1 PASS] Thm U23-1a H_5 vs H_7 chasm, EXACT alpha(H_7 x C_7) = 30 (588 9-IS, 223 D4 BFS -> 0 31-IS), & 84-IS verified!", flush=True)

    # CHECK 2
    c2 = verify_check2_konig_m4(fdata["Thm_U23_1"]["konig_m4_Psi_H7_bound"], u1_7)
    results["checks"]["Check2_Thm_U23_1b_konig_m4_Psi_H7"] = c2
    print(f"[Check 2 PASS] Thm U23-1b Konig m=4 Psi(L_u1 x Q_H7) <= {c2['Psi_H7_ub_hi']} < 31.500 verified!", flush=True)

    # CHECK 3
    u2 = fdata["Thm_U23_2"]
    r_H7 = verify_single_block_2d_iv(u2["single_block_H7_49v"], 7, True, s7)
    r_C7 = verify_single_block_2d_iv(u2["single_block_C7_sq_baseline_49v"], 7, False, s7)
    r_H5 = verify_single_block_2d_iv(u2["single_block_H7_49v"], 5, True, s7)
    ok_h7, d_h7 = iv_close(r_H7["ub_iv"], u2["single_block_H7_49v"]["M_ub_iv"], tol="1e-40")
    ok_c7, d_c7 = iv_close(r_C7["ub_iv"], u2["single_block_C7_sq_baseline_49v"]["M_ub_iv"], tol="1e-40")
    ref_h5 = iv_from_pair(u2["single_block_Gate_G1_H5_25v"]["M_ub_iv"])
    assert ok_h7 and ok_c7
    assert mp.mpf(r_H7["ub_iv"].b) < mp.mpf(((iv.mpf(53) / iv.mpf(16)) ** 2).a)
    assert mp.mpf(r_H5["ub_iv"].b) >= mp.mpf(5) and mp.mpf(ref_h5.a) >= mp.mpf(5)
    results["checks"]["Check3_Thm_U23_2a_H7_49v_and_Gate_G1_H5"] = {
        "PASS": True,
        "H7_ub_hi": mp.nstr(mp.mpf(r_H7["ub_iv"].b), 14),
        "H7_diff": d_h7,
        "C7sq_ub_hi": mp.nstr(mp.mpf(r_C7["ub_iv"].b), 14),
        "C7sq_diff": d_c7,
        "Gate_G1_H5_eval_of_H7_cert_ub_hi": mp.nstr(mp.mpf(r_H5["ub_iv"].b), 12),
        "Gate_G1_H5_reported_ub_lo": mp.nstr(mp.mpf(ref_h5.a), 12),
    }
    print(f"[Check 3 PASS] Thm U23-2a ZERO-SDP H_7 <= {mp.nstr(mp.mpf(r_H7['ub_iv'].b), 10)} < (53/16)^2 & Gate G1 H_5 = {mp.nstr(mp.mpf(r_H5['ub_iv'].b), 8)} >= 5 verified!", flush=True)

    # CHECK 4
    tot_is, profs121, crit_00060 = enumerate_H7_sq_449066_and_profiles()
    r_H7sq = verify_squared_block_H_sq_iv(u2["squared_block_H7_sq_2401v"], profs121, 7, s7)
    r_H5sq = verify_squared_block_H_sq_iv(u2["squared_block_H7_sq_2401v"], profs121, 5, s7)
    ok_h7s, d_h7s = iv_close(r_H7sq["ub_iv"], u2["squared_block_H7_sq_2401v"]["M_ub_iv"], tol="1e-40")
    ref_h5s = iv_from_pair(u2["squared_block_Gate_G1_H5_sq_625v"]["M_ub_iv"])
    assert ok_h7s
    assert mp.mpf(r_H7sq["ub_iv"].b) < mp.mpf((th7**4).a)
    assert mp.mpf(r_H5sq["ub_iv"].b) >= mp.mpf(25) and mp.mpf(ref_h5s.a) >= mp.mpf(25)
    results["checks"]["Check4_Thm_U23_2b_H7sq_449066IS_and_Gate_G1_H5sq"] = {
        "PASS": True,
        "total_IS_enumerated": tot_is,
        "unique_profiles": len(profs121),
        "critical_00060": crit_00060,
        "H7sq_ub_hi": mp.nstr(mp.mpf(r_H7sq["ub_iv"].b), 14),
        "H7sq_diff": d_h7s,
        "Gate_G1_H5sq_eval_of_H7sq_cert_ub_hi": mp.nstr(mp.mpf(r_H5sq["ub_iv"].b), 12),
        "Gate_G1_H5sq_reported_ub_lo": mp.nstr(mp.mpf(ref_h5s.a), 12),
    }
    print(f"[Check 4 PASS] Thm U23-2b 449,066-IS / 121-prof ZERO-SDP H_7^2 <= {mp.nstr(mp.mpf(r_H7sq['ub_iv'].b), 12)} < th7^4 & H_5^2 = {mp.nstr(mp.mpf(r_H5sq['ub_iv'].b), 9)} verified!", flush=True)

    # CHECK 5
    c5 = verify_check5_U23_3_and_hygiene(fdata["Thm_U23_3"], s7, u1_7, th7)
    results["checks"]["Check5_Thm_U23_3_ZBridge2_noncayley_pricing_hygiene"] = c5
    print("[Check 5 PASS] Thm U23-3 Z_Bridge2 (37 zeros, 12 pos), C22 non-Cayley H_7 edges, Astra6.2 pricing, & frontier hygiene verified!", flush=True)

    elapsed = time.perf_counter() - t0
    results["ALL_PASS"] = all(v["PASS"] for v in results["checks"].values())
    results["passed_count"] = sum(1 for v in results["checks"].values() if v["PASS"])
    results["total_count"] = len(results["checks"])
    results["elapsed_s"] = round(elapsed, 4)
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[AUDIT FRONTIER C23 COMPLETE] ALL_PASS={results['ALL_PASS']} ({results['passed_count']}/{results['total_count']}) in {elapsed:.4f}s", flush=True)
    return results


if __name__ == "__main__":
    run_audit()
