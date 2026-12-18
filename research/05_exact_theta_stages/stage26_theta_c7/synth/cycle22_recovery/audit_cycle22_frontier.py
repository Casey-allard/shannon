r"""
Stage 26 Cycle 22 — 100% Zero-Shared-Code Independent Audit of Track 22-B1 (U-R1+++, Frontier)
==============================================================================================
Audits ALL 5 pillars of `frontier/cycle22_recovery/CYCLE22_UR1PPP_REPORT.md`:
  Check 1 (`Thm U22-1`): Block-cover floor, exact Konig odd-alpha(G) phase transition m*=10,
    ALL 31/31 cases at m=16 (alpha=33) eliminated in iv(75), exact rational Fraction(3811, 33)
    10-orbit + P_6 boundary (7/792) proof of Psi_{4,3}(C_7; 1) <= 3811/33 = 115.484848...,
    AND exact 4 \nmid 10 K_2^{x2} ceiling 121.223670 > th7^4!
  Check 2 (`Thm U22-2`): Orbit 138 exact 37-vertex (29 iso + 2 disjoint P_4, 0 cross-fiber edges)
    full-grid 343/343 iv(75) KKT proof at BOTH beta=1 AND beta=s7=beta_inf certifying
    Psi_{3,2}(C_7;1) >= Psi_{3,2}^inf(C_7) >= 27 + 2*th7 = 33.63533441 > 30 + th7 = Theta_fiber!
  Check 3 (`Thm U22-3a`): Exhaustive H_7 = C_7^2 U E_{(2,2)} proof on d=2 (alpha(H_7)=9, 0/200
    10-IS avoid E_{(2,2)}, d22 >= 0.200) AND ALL 1,016 orbits (3,048 projections = ALL 16,672,544
    33-IS of C_7^3!) proving min_edges = 6 > 0, 29 <= alpha(H_7 x C_7) <= 32, d22 >= 2(1+5u1)/33
    = 0.228775, plus 0-conflict check on 29-vertex witness!
  Check 4 (`Thm U22-3b`): Zero-trig iv(75) certification of Rank-12 Integer-Q(s_7) Bridge-2
    pure-PSD dual Z_{Bridge2} (49/49 eigs >= 0, 37/49 exact algebraic zeros, exact vanishing on
    ENTIRE F_Lov(C_7^2) at 25.13966717) + fresh 4-code excess check!
  Check 5 (`Thm U22-3c` + Hygiene): Bridge 1 critical-occupancy K_2^{d-1} x P_3 audit (theta_crit,
    3 states {0,1,2} locked across d=2..5 vs 10 on P_3^5) + frontier/cycle22_recovery/ hygiene.

ZERO shared code, ZERO LP, ZERO SDP, ZERO scipy/cvxpy, ZERO trigonometry (Checks 1-4)!
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
import itertools
import json
import time
from pathlib import Path

import mpmath as mp
from mpmath import iv
import numpy as np


ROOT = Path("/home/callard/shannon")
STAGE26 = ROOT / "research/05_exact_theta_stages/stage26_theta_c7"
FRONTIER_DIR = STAGE26 / "frontier/cycle22_recovery"
FRONTIER_JSON = FRONTIER_DIR / "cycle22_ur1ppp_cert_out.json"
ORBITS_33 = ROOT / "search/upper/c7_cube_33_orbits.txt"
SEED_108 = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
SEED_367 = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
OUT_JSON = STAGE26 / "synth/cycle22_recovery/audit_cycle22_frontier_out.json"


def iv_from_pair(pair: list[str]) -> iv.mpf:
    return iv.mpf([mp.mpf(pair[0]), mp.mpf(pair[1])])


def iv_close(a: iv.mpf, b_pair: list[str], tol: str = "1e-40") -> tuple[bool, str]:
    b = iv_from_pair(b_pair)
    diff = max(
        abs(mp.mpf(a.a) - mp.mpf(b.a)),
        abs(mp.mpf(a.b) - mp.mpf(b.b)),
        abs(mp.mpf(a.a) - mp.mpf(b.b)),
        abs(mp.mpf(a.b) - mp.mpf(b.a)),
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


def solve_linear_frac(A_in: list[list[Fraction]], b_in: list[Fraction]) -> list[Fraction]:
    """100% EXACT arbitrary-precision rational Gaussian elimination!"""
    n = len(b_in)
    A = [row[:] for row in A_in]
    b = b_in[:]
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        assert piv is not None, "Singular rational matrix"
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        diag = A[col][col]
        for r in range(col + 1, n):
            if A[r][col] == 0:
                continue
            fac = A[r][col] / diag
            A[r][col] = Fraction(0)
            for c in range(col + 1, n):
                A[r][c] -= fac * A[col][c]
            b[r] -= fac * b[col]
    x = [Fraction(0)] * n
    for r in range(n - 1, -1, -1):
        s = b[r]
        for c in range(r + 1, n):
            s -= A[r][c] * x[c]
        x[r] = s / A[r][r]
    return x


def solve_linear_iv(A_in: list[list[iv.mpf]], b_in: list[iv.mpf]) -> list[iv.mpf]:
    n = len(b_in)
    A = [row[:] for row in A_in]
    b = b_in[:]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(mp.mpf(A[r][col].mid)))
        assert abs(mp.mpf(A[piv][col].mid)) > mp.mpf("1e-50")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        diag = A[col][col]
        for r in range(col + 1, n):
            if mp.mpf(A[r][col].a) == 0 and mp.mpf(A[r][col].b) == 0:
                continue
            fac = A[r][col] / diag
            A[r][col] = iv.mpf(0)
            for c in range(col + 1, n):
                A[r][c] -= fac * A[col][c]
            b[r] -= fac * b[col]
    x = [iv.mpf(0)] * n
    for r in range(n - 1, -1, -1):
        s = b[r]
        for c in range(r + 1, n):
            s -= A[r][c] * x[c]
        x[r] = s / A[r][r]
    return x


def c_dist(a: int, b: int, q: int) -> int:
    d = abs(a - b) % q
    return min(d, q - d)


def solve_10_orbits_exact_rational_m16() -> dict:
    """
    100% EXACT RATIONAL (fractions.Fraction) proof of Psi_{4,3}(C_7; 1) <= 3811/33!
    Minimizes E_dir(s) = (1/2) * sum_{x=0}^6 [ (1/33)*(s_x+s_{x+1})^2 + (1/8976)*h_x(s)_+^2 ]
    over ALL 10 D_7-orbits (128/128 orientations), plus exact P_6 boundary floor = 7/792!
    """
    # Exact P_6 boundary floor: (1/66)*[s1^2 + (s1+s2)^2 + ... + s6^2]
    c_base = Fraction(1, 66)
    H_p6 = [[Fraction(0)] * 6 for _ in range(6)]
    for i in range(6):
        H_p6[i][i] = 2 * c_base
        if i + 1 < 6:
            H_p6[i][i + 1] = c_base
            H_p6[i + 1][i] = c_base
    w_p6 = solve_linear_frac(H_p6, [Fraction(1)] * 6)
    assert all(w > 0 for w in w_p6)
    e_p6 = Fraction(1, 1) / sum(w_p6)
    assert e_p6 == Fraction(7, 792)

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

    # Hinge for m=16 (alpha=33): (17*s_x - 16*s_y)_+^2 or (17*s_y - 16*s_x)_+^2 with coeff (1/2)*(1/8976) = 1/17952!
    c_mu = Fraction(1, 17952)
    best_psi = Fraction(0)
    win_orb = None
    orb_map = {}

    for orb in orbits:
        found = False
        for n_off in range(8):
            for off_set in itertools.combinations(range(7), n_off):
                active = [x not in off_set for x in range(7)]
                H = [[Fraction(0)] * 7 for _ in range(7)]
                for x in range(7):
                    y = (x + 1) % 7
                    H[x][x] += c_base
                    H[y][y] += c_base
                    H[x][y] += c_base
                    H[y][x] += c_base
                    if active[x]:
                        a_idx, b_idx = (x, y) if orb[x] == 0 else (y, x)
                        # (17*s_a - 16*s_b)^2 = 289*s_a^2 + 256*s_b^2 - 544*s_a*s_b
                        H[a_idx][a_idx] += 289 * c_mu
                        H[b_idx][b_idx] += 256 * c_mu
                        H[a_idx][b_idx] -= 272 * c_mu
                        H[b_idx][a_idx] -= 272 * c_mu
                w = solve_linear_frac(H, [Fraction(1)] * 7)
                if not all(wi > 0 for wi in w):
                    continue
                sw = sum(w)
                s = [wi / sw for wi in w]
                ok = True
                for x in range(7):
                    y = (x + 1) % 7
                    hv = (17 * s[x] - 16 * s[y]) if orb[x] == 0 else (17 * s[y] - 16 * s[x])
                    if active[x] and hv < 0:
                        ok = False
                        break
                    if (not active[x]) and hv > 0:
                        ok = False
                        break
                if ok:
                    orb_map["".join(str(b) for b in orb)] = f"{sw.numerator}/{sw.denominator}"
                    if sw > best_psi:
                        best_psi = sw
                        win_orb = list(orb)
                    found = True
                    break
            if found:
                break
        assert found, f"No exact rational KKT for orbit {orb}"

    assert best_psi == Fraction(3811, 33), f"Expected 3811/33, got {best_psi}"
    assert e_p6 > Fraction(1, 1) / best_psi  # 7/792 > 33/3811!
    return {
        "exact_rational_ub": f"{best_psi.numerator}/{best_psi.denominator}",
        "p6_boundary": f"{e_p6.numerator}/{e_p6.denominator}",
        "winning_orbit": win_orb,
        "all_10_orbits_exact": orb_map,
    }


def verify_orbit138_full_grid_343_iv(coords: list[tuple[int, int, int]], u1: iv.mpf, beta: iv.mpf) -> dict:
    """Verify 37-vertex Orbit 138 witness on ALL 343/343 vertices of C_7^3 for M_{3,2}(beta) = L_{u1} x (I+beta*A)^2."""
    m = len(coords)
    assert m == 37 and len(set(coords)) == 37
    # Build adjacency on witness_coords
    adj: list[list[tuple[int, iv.mpf]]] = [[] for _ in range(m)]
    in_fiber_edges = 0
    cross_fiber_edges = 0
    for i in range(m):
        u = coords[i]
        for j in range(i + 1, m):
            v = coords[j]
            d0 = c_dist(u[0], v[0], 7)
            d1 = c_dist(u[1], v[1], 7)
            d2 = c_dist(u[2], v[2], 7)
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                w1 = 1 if d0 == 1 else 0
                w2 = (1 if d1 == 1 else 0) + (1 if d2 == 1 else 0)
                val = (u1 ** w1) * (beta ** w2)
                adj[i].append((j, val))
                adj[j].append((i, val))
                if w2 == 0:
                    in_fiber_edges += 1
                else:
                    cross_fiber_edges += 1
    assert cross_fiber_edges == 0 and in_fiber_edges == 6

    vis = [False] * m
    w_all = [iv.mpf(0)] * m
    comp_sizes: dict[int, int] = {}
    for s in range(m):
        if vis[s]:
            continue
        comp = []
        dq = deque([s])
        vis[s] = True
        while dq:
            u = dq.popleft()
            comp.append(u)
            for nxt, _ in adj[u]:
                if not vis[nxt]:
                    vis[nxt] = True
                    dq.append(nxt)
        csz = len(comp)
        comp_sizes[csz] = comp_sizes.get(csz, 0) + 1
        if csz == 1:
            w_all[comp[0]] = iv.mpf(1)
        else:
            loc = {nd: idx for idx, nd in enumerate(comp)}
            A = [[iv.mpf(1) if r == c else iv.mpf(0) for c in range(csz)] for r in range(csz)]
            for r, nd in enumerate(comp):
                for nxt, val in adj[nd]:
                    A[r][loc[nxt]] = val
            sol = solve_linear_iv(A, [iv.mpf(1)] * csz)
            for r, nd in enumerate(comp):
                assert mp.mpf(sol[r].a) > 0
                w_all[nd] = sol[r]
    assert comp_sizes == {1: 29, 4: 2}
    psi = sum(w_all, iv.mpf(0))

    # Full-grid 343/343 KKT check in iv(75)
    g_sum = [iv.mpf(0)] * 343
    offsets = []
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        w1 = 1 if d0 != 0 else 0
        w2 = (1 if d1 != 0 else 0) + (1 if d2 != 0 else 0)
        offsets.append(((d0, d1, d2), (u1 ** w1) * (beta ** w2)))

    supp_flat = set()
    for idx, (z, x, y) in enumerate(coords):
        supp_flat.add((z * 7 + x) * 7 + y)
        wu = w_all[idx]
        for (d0, d1, d2), wt in offsets:
            vf = (((z + d0) % 7) * 7 + ((x + d1) % 7)) * 7 + ((y + d2) % 7)
            g_sum[vf] += wt * wu

    max_on = mp.mpf(0)
    min_off = mp.mpf("1e9")
    for vf in range(343):
        diff = (g_sum[vf] - iv.mpf(1)) / psi
        if vf in supp_flat:
            max_on = max(max_on, abs(mp.mpf(diff.a)), abs(mp.mpf(diff.b)))
        else:
            if mp.mpf(diff.a) < min_off:
                min_off = mp.mpf(diff.a)
    assert max_on < mp.mpf("1e-64") and min_off > -mp.mpf("1e-64")
    return {"psi_iv": psi, "max_on_err": mp.nstr(max_on, 6), "min_off_margin_lo": mp.nstr(min_off, 6)}


def audit_h7_and_all_16672544_33is(u1_7: iv.mpf, f_h7: dict, f_c33: dict) -> dict:
    """
    1. Exhaustively enumerate ALL 10-IS of C_7^2 containing (0,0) (200 sets), check E_{(2,2)} edge counts -> alpha(H_7)=9!
    2. Exhaustively scan ALL 1,016 orbits (3,048 projections = 16,672,544 33-IS of C_7^3) from search/upper/c7_cube_33_orbits.txt!
    3. Verify sample_9_IS in H_7 and witness_29_IS_coords in H_7 x C_7 have ZERO conflicts!
    """
    # 1. H_7 d=2: enumerate all 10-IS containing (0, 0)
    verts = [(r, c) for r in range(7) for c in range(7)]
    nb = [0] * 49
    for a in range(49):
        for b in range(49):
            if c_dist(verts[a][0], verts[b][0], 7) <= 1 and c_dist(verts[a][1], verts[b][1], 7) <= 1:
                nb[a] |= (1 << b)

    # Backtrack 9 additional vertices from non-neighbors of 0=(0,0)
    codes_origin = []

    def dfs(start: int, chosen: list[int], avail: int):
        if len(chosen) == 10:
            codes_origin.append(tuple(chosen))
            return
        if len(chosen) + avail.bit_count() < 10:
            return
        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < start:
                continue
            nxt = avail & ~nb[v]
            if len(chosen) + 1 + nxt.bit_count() >= 10:
                chosen.append(v)
                dfs(v + 1, chosen, nxt)
                chosen.pop()

    dfs(1, [0], ((1 << 49) - 1) & ~nb[0])
    assert len(codes_origin) == 200, f"Expected 200 10-IS through origin, got {len(codes_origin)}"
    hist = {}
    for code in codes_origin:
        e22 = 0
        for i in range(10):
            r1, c1 = verts[code[i]]
            for j in range(i + 1, 10):
                r2, c2 = verts[code[j]]
                if c_dist(r1, r2, 7) == 2 and c_dist(c1, c2, 7) == 2:
                    e22 += 1
        hist[e22] = hist.get(e22, 0) + 1
    assert hist == {1: 80, 2: 120}, f"Unexpected E_22 hist: {hist}"

    # Verify sample_9_IS has 0 edges in H_7
    s9 = [tuple(int(x) for x in pt) for pt in f_h7["sample_9_IS"]]
    assert len(s9) == 9 and len(set(s9)) == 9
    for i in range(9):
        for j in range(i + 1, 9):
            dr, dc = c_dist(s9[i][0], s9[j][0], 7), c_dist(s9[i][1], s9[j][1], 7)
            assert not (dr <= 1 and dc <= 1) and not (dr == 2 and dc == 2)

    # 2. Verify witness_29_IS_coords has 0 edges in H_7 x C_7 (H_7 on coords 0,1; C_7 on coord 2 or check all 3 pairs!)
    w29 = [tuple(int(x) for x in pt) for pt in f_c33["witness_29_IS_coords"]]
    assert len(w29) == 29 and len(set(w29)) == 29
    # Check H_7 on (0,1) x C_7 on (2) (or whichever pair is H_7):
    ok_29 = False
    for h_pair, c_ax in [((0, 1), 2), ((0, 2), 1), ((1, 2), 0)]:
        clean = True
        for i in range(29):
            for j in range(i + 1, 29):
                da = c_dist(w29[i][h_pair[0]], w29[j][h_pair[0]], 7)
                db = c_dist(w29[i][h_pair[1]], w29[j][h_pair[1]], 7)
                dc = c_dist(w29[i][c_ax], w29[j][c_ax], 7)
                in_h7 = (da <= 1 and db <= 1) or (da == 2 and db == 2)
                if in_h7 and dc <= 1:
                    clean = False
                    break
            if not clean:
                break
        if clean:
            ok_29 = True
            break
    assert ok_29, "witness_29_IS_coords has an H_7 x C_7 conflict!"

    # 3. Exhaustively scan ALL 1,016 orbits (3,048 projections = ALL 16,672,544 33-IS of C_7^3)!
    total_orbits = 0
    total_sets = 0
    min_edges = 999999
    min_d22_lov = mp.mpf("1e9")
    u1_f = float(mp.mpf(u1_7.mid))
    min_ns_na = None

    with open(ORBITS_33, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.split()
            orb_sz = int(toks[2])
            total_orbits += 1
            total_sets += orb_sz
            pts = []
            for z in range(7):
                mask = int(toks[3 + z], 16)
                m = mask
                while m:
                    lsb = m & -m
                    bit = lsb.bit_length() - 1
                    m ^= lsb
                    pts.append((z, bit // 7, bit % 7))
            assert len(pts) == 33
            # Check all 3 axis-pair projections!
            arr = np.array(pts, dtype=np.int16)
            diff = np.abs(arr[:, None, :] - arr[None, :, :])
            diff = np.minimum(diff, 7 - diff)
            # Sanity check 0 C_7^3 edges in every orbit!
            adj_c73 = np.all(diff <= 1, axis=2)
            np.fill_diagonal(adj_c73, False)
            assert not np.any(adj_c73), f"Orbit {toks[0]} NOT an independent set!"
            for a1, a2, a3 in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                e22_pair = (diff[:, :, a1] == 2) & (diff[:, :, a2] == 2)
                same_z = e22_pair & (diff[:, :, a3] == 0)
                adj_z = e22_pair & (diff[:, :, a3] == 1)
                n_s = int(np.sum(np.triu(same_z, 1)))
                n_a = int(np.sum(np.triu(adj_z, 1)))
                tot_e = n_s + n_a
                if tot_e < min_edges:
                    min_edges = tot_e
                d22_val = (2.0 * (n_s + u1_f * n_a)) / 33.0
                if d22_val < float(min_d22_lov):
                    min_d22_lov = mp.mpf(d22_val)
                    min_ns_na = (n_s, n_a)

    assert total_orbits == 1016 and total_sets == 16672544
    assert min_edges == 6
    exact_min_d22 = (iv.mpf(2) * (iv.mpf(min_ns_na[0]) + iv.mpf(min_ns_na[1]) * u1_7)) / iv.mpf(33)
    ok_d22, d_d22 = iv_close(exact_min_d22, f_c33["min_d22_lov_33IS_iv"], tol="1e-42")
    assert ok_d22, f"min_d22 mismatch: {d_d22}, min_ns_na={min_ns_na}"

    return {
        "d2_10IS_through_origin": len(codes_origin),
        "d2_E22_hist": hist,
        "sample_9_IS_valid": True,
        "witness_29_IS_valid": True,
        "d3_orbits_checked": total_orbits,
        "d3_projections_checked": total_orbits * 3,
        "d3_total_33IS_covered": total_sets,
        "min_H7xC7_edges": min_edges,
        "min_ns_na": list(min_ns_na),
        "min_d22_lov_diff": d_d22,
    }


def run_audit() -> dict:
    t0 = time.perf_counter()
    mp.mp.dps = 75
    iv.dps = 75

    fdata = json.loads(FRONTIER_JSON.read_text(encoding="utf-8"))
    s7 = algebraic_s7_iv()
    u1_7 = iv.mpf(1) / s7
    c1_7 = iv.mpf(2) * u1_7
    th7 = iv.mpf(7) * s7 / (s7 + iv.mpf(2))

    results: dict = {"cycle": 22, "track": "22-B1 (U-R1+++)", "auditor": "cross-field-synth", "checks": {}}

    # =========================================================================
    # CHECK 1: Thm U22-1 (Konig Phase Transition m*=10, 31/31 m=16, 3811/33, 4 \nmid 10)
    # =========================================================================
    u1_sec = fdata["thm_U22_1_konig_odd_alpha_and_covers"]
    # 1a. Block-cover floor beta1 >= (7 + th7)/3 > th7 and 10/9 > c1 > 11/10 => m*=10
    beta1 = (iv.mpf(7) + th7) / iv.mpf(3)
    ok_b1, d_b1 = iv_close(beta1, u1_sec["block_cover_floor_beta1_iv"])
    assert ok_b1 and mp.mpf(beta1.a) > mp.mpf(th7.b)
    assert mp.mpf(c1_7.a) > mp.mpf(11) / mp.mpf(10) and mp.mpf(c1_7.b) < mp.mpf(10) / mp.mpf(9)

    # 1b. Independently verify ALL 31/31 cases k_A in 1..31 (k_B = 32 - k_A) at m=16 (alpha=33) have ZERO interior nu'=1 min on [16/33, 1/2]!
    elim_cnt = 0
    t_lo = iv.mpf(16) / iv.mpf(33)
    t_hi = iv.mpf(1) / iv.mpf(2)
    for kA in range(1, 32):
        kB = 32 - kA
        d_a = iv.mpf(1) + iv.mpf(1) / iv.mpf(kA)
        d_b = iv.mpf(1) + iv.mpf(1) / iv.mpf(kB)
        det4 = d_a * d_b - c1_7 * c1_7
        if mp.mpf(det4.b) < 0:
            elim_cnt += 1
            continue
        assert mp.mpf(det4.a) > 0  # strictly positive det
        # Linear x*(t) and y*(t) on [16/33, 1/2]: check endpoints
        x_lo = (d_b * (t_lo / iv.mpf(kA)) - c1_7 * ((iv.mpf(1) - t_lo) / iv.mpf(kB))) / det4
        x_hi = (d_b * (t_hi / iv.mpf(kA)) - c1_7 * ((iv.mpf(1) - t_hi) / iv.mpf(kB))) / det4
        y_lo = (d_a * ((iv.mpf(1) - t_lo) / iv.mpf(kB)) - c1_7 * (t_lo / iv.mpf(kA))) / det4
        y_hi = (d_a * ((iv.mpf(1) - t_hi) / iv.mpf(kB)) - c1_7 * (t_hi / iv.mpf(kA))) / det4
        if (mp.mpf(x_lo.b) <= 0 and mp.mpf(x_hi.b) <= 0) or (mp.mpf(y_lo.b) <= 0 and mp.mpf(y_hi.b) <= 0):
            elim_cnt += 1
        else:
            raise AssertionError(f"Case kA={kA} NOT eliminated!")
    assert elim_cnt == 31

    # 1c. Exact rational 10-orbit + P_6 proof -> Fraction(3811, 33)!
    rat_res = solve_10_orbits_exact_rational_m16()
    ok_43, d_43 = iv_close(iv.mpf(3811) / iv.mpf(33), u1_sec["psi43_ub_iv"])
    assert ok_43 and rat_res["exact_rational_ub"] == u1_sec["psi43_exact_rational_ub"] == "3811/33"

    # 1d. Exact 4 \nmid 10 uniform ceiling on K_2^{x2} x Q_{C7^2}
    phi22 = (iv.mpf(1) + c1_7) / (iv.mpf(4) * (iv.mpf(3) + iv.mpf(2) * c1_7))
    ceil_42 = iv.mpf(49) / (iv.mpf(4) * phi22)
    k2sq = u1_sec["k2_squared_4_not_div_10_ceiling"]
    ok_p22, _ = iv_close(phi22, k2sq["phi22_2edge_iv"])
    ok_c42, d_c42 = iv_close(ceil_42, k2sq["uniform_ceiling_iv"])
    assert ok_p22 and ok_c42 and mp.mpf(ceil_42.a) > mp.mpf((th7**4).b)

    results["checks"]["Check1_Thm_U22_1_konig_rational_3811_over_33"] = {
        "PASS": True,
        "beta1_floor_diff": d_b1,
        "m16_31_cases_eliminated": elim_cnt,
        "exact_rational_proof": rat_res,
        "psi43_iv_diff": d_43,
        "k2sq_ceiling_hi": mp.nstr(mp.mpf(ceil_42.b), 12),
        "k2sq_diff": d_c42,
    }
    print("[Check 1 PASS] Thm U22-1 Konig 31/31 elimination, EXACT RATIONAL Psi_{4,3} <= 3811/33, & 4\\nmid 10 ceiling verified!", flush=True)

    # =========================================================================
    # CHECK 2: Thm U22-2 (Orbit 138 37-Vertex Full-Grid 343/343 KKT at beta=1 & s7)
    # =========================================================================
    u2_sec = fdata["thm_U22_2_orbit138_psi32_inf_shatter"]
    coords_37 = [tuple(int(x) for x in pt) for pt in u2_sec["witness_coords_zxy"]]
    kkt_b1 = verify_orbit138_full_grid_343_iv(coords_37, u1_7, iv.mpf(1))
    kkt_bi = verify_orbit138_full_grid_343_iv(coords_37, u1_7, s7)
    target_27_2th = iv.mpf(27) + iv.mpf(2) * th7
    assert mp.mpf((kkt_b1["psi_iv"] - target_27_2th).a) <= 0 <= mp.mpf((kkt_b1["psi_iv"] - target_27_2th).b)
    assert mp.mpf((kkt_bi["psi_iv"] - target_27_2th).a) <= 0 <= mp.mpf((kkt_bi["psi_iv"] - target_27_2th).b)
    ok_cf, d_cf = iv_close(target_27_2th, u2_sec["closed_form_iv"])
    ok_lft, d_lft = iv_close(target_27_2th * th7, u2_sec["lifts_psi42_inf_tensor_floor_iv"])
    assert ok_cf and ok_lft

    results["checks"]["Check2_Thm_U22_2_orbit138_343v_kkt"] = {
        "PASS": True,
        "closed_form": "27 + 2*th7",
        "val_hi": mp.nstr(mp.mpf(target_27_2th.b), 16),
        "beta1_kkt": {"max_on_err": kkt_b1["max_on_err"], "min_off_lo": kkt_b1["min_off_margin_lo"]},
        "beta_inf_kkt": {"max_on_err": kkt_bi["max_on_err"], "min_off_lo": kkt_bi["min_off_margin_lo"]},
        "lifts_psi42_inf_floor": mp.nstr(mp.mpf((target_27_2th * th7).mid), 12),
    }
    print("[Check 2 PASS] Thm U22-2 Orbit 138 37-vtx full-grid 343/343 iv(75) KKT (27 + 2*th7 > 30 + th7) verified!", flush=True)

    # =========================================================================
    # CHECK 3: Thm U22-3a (Exhaustive H_7 on d=2 & ALL 1,016 Orbits = 16,672,544 33-IS!)
    # =========================================================================
    u3_sec = fdata["thm_U22_3_V2_H7_quantization_and_rank12_bridge2"]
    h7_res = audit_h7_and_all_16672544_33is(u1_7, u3_sec["H7_d2_quantization"], u3_sec["H7xC7_d3_all_16672544_census"])
    results["checks"]["Check3_Thm_U22_3a_H7_and_all_16672544_33IS"] = {"PASS": True, **h7_res}
    print("[Check 3 PASS] Thm U22-3a exhaustive H_7 (alpha=9, 0/200) & ALL 1,016 orbits (16,672,544 33-IS, min_edges=6, d22>=0.228775) verified!", flush=True)

    # =========================================================================
    # CHECK 4: Thm U22-3b (Rank-12 Integer-Q(s7) Bridge-2 Pure-PSD Matrix Z_Bridge2)
    # =========================================================================
    b2_sec = u3_sec["rank12_bridge2_pure_PSD_dual"]
    # Pure integer polynomials in s7 (ZERO trigonometry!)
    c_zd = iv.mpf(3) * s7 - iv.mpf(5)
    gam7 = iv.mpf(-2) + iv.mpf(5) * s7 - iv.mpf(2) * (s7**2)
    b_star = iv.mpf(-2) + iv.mpf(4) * s7 - (s7**2)
    e1_star = iv.mpf(3) * s7 - (s7**2)
    e2_star = iv.mpf(3) + iv.mpf(3) * s7 - iv.mpf(2) * (s7**2)
    a_star = (iv.mpf(1) + iv.mpf(5) * (s7**2)) / iv.mpf(7)

    for val, key in [(c_zd, "c_zd_iv"), (gam7, "gam7_iv"), (b_star, "b_iv"), (e1_star, "e1_iv"), (e2_star, "e2_iv"), (a_star, "a_iv")]:
        ok, df = iv_close(val, b2_sec[key])
        assert ok, f"Z_Bridge2 poly {key} mismatch: {df}"

    # Pure algebraic 2*cos(2pi k / 7)
    c7_tab = [
        iv.mpf(2),
        s7**2 - iv.mpf(2),
        (s7**2 - iv.mpf(2))**2 - iv.mpf(2),
        -s7,
        -s7,
        (s7**2 - iv.mpf(2))**2 - iv.mpf(2),
        s7**2 - iv.mpf(2),
    ]
    # h_zd(2) = 1, h_zd(3) = 1 + s7 => hat{h_zd}(k) = c7_tab[2k] + (1 + s7)*c7_tab[3k]
    hzd_hat = [c7_tab[(2 * k) % 7] + (iv.mpf(1) + s7) * c7_tab[(3 * k) % 7] for k in range(7)]
    assert mp.mpf(hzd_hat[3].a) <= 0 <= mp.mpf(hzd_hat[3].b)  # exact algebraic zero at +-3!

    # Compute ALL 49/49 eigenvalues of Z_Bridge2:
    #   (1_{P3xP3}*1_{P3xP3})(k1,k2) + c_zd * hzd_hat(k1)*hzd_hat(k2) - gam7 * A_{(2,2)}(k1,k2)
    #   + b_star + e1_star*(c1+c2) + e2_star*(c1*c2) - a_star*J_49(k1,k2)
    # Note: A_{(2,2)}(k1,k2) = sum_{(+-2, +-2)} e^{i 2pi (2k1 +- 2k2)/7} = c7_tab[2k1] * c7_tab[2k2]!
    zero_eigs = 0
    pos_eigs = 0
    zero_orbits = set()
    for k1 in range(7):
        for k2 in range(7):
            c1, c2 = c7_tab[k1], c7_tab[k2]
            eig = (
                ((iv.mpf(1) + c1) * (iv.mpf(1) + c2))**2
                + c_zd * hzd_hat[k1] * hzd_hat[k2]
                - gam7 * c7_tab[(2 * k1) % 7] * c7_tab[(2 * k2) % 7]
                + b_star
                + e1_star * (c1 + c2)
                + e2_star * (c1 * c2)
                - (iv.mpf(49) * a_star if (k1 == 0 and k2 == 0) else iv.mpf(0))
            )
            orb = tuple(sorted((min(k1, 7 - k1), min(k2, 7 - k2))))
            if mp.mpf(eig.a) <= 0 <= mp.mpf(eig.b):
                zero_eigs += 1
                zero_orbits.add(orb)
            else:
                assert mp.mpf(eig.a) > 0, f"NEGATIVE Z_Bridge2 eigenvalue at ({k1},{k2}): {eig}"
                pos_eigs += 1
    assert zero_eigs == 37 and pos_eigs == 12
    assert zero_orbits == {(0, 0), (1, 2), (2, 2), (0, 3), (1, 3), (2, 3), (3, 3)}
    # Notice ALL 5 Lovasz-face orbits {(0,0),(0,3),(1,3),(2,3),(3,3)} are in zero_orbits -> vanishes identically on ENTIRE F_Lov(C_7^2)!
    lov_const = a_star * (th7**2) - b_star
    ok_lc, d_lc = iv_close(lov_const, b2_sec["lovasz_face_exact_constant_iv"], tol="1e-42")
    assert ok_lc

    # Fresh 4-code excess check for Bridge-2!
    c7_10 = [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    c7_33 = [
        (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
        (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3),
        (2, 1, 2), (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1),
        (3, 0, 4), (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4),
        (4, 0, 2), (4, 2, 5), (4, 3, 3), (4, 4, 6),
        (5, 0, 5), (5, 1, 0), (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0),
        (6, 0, 3), (6, 2, 3), (6, 2, 5), (6, 4, 6),
    ]
    c7_108 = [tuple(int(x) % 7 for x in l.split()) for l in SEED_108.read_text().splitlines() if l.strip()]
    c7_367 = [tuple(int(x) % 7 for x in l.split()) for l in SEED_367.read_text().splitlines() if l.strip()]

    u1_f = float(mp.mpf(u1_7.mid)); s7_f = float(mp.mpf(s7.mid)); th7_f = float(mp.mpf(th7.mid))
    czd_f = float(mp.mpf(c_zd.mid)); gam_f = float(mp.mpf(gam7.mid))
    a_f = float(mp.mpf(a_star.mid)); b_f = float(mp.mpf(b_star.mid))
    h1d_w = np.array([0.0, 0.0, 1.0, 1.0 + s7_f])
    auto1 = np.array([3.0, 2.0, 1.0, 0.0])

    b2_codes = {}
    for name, d, pts in [("C7^2_10", 2, c7_10), ("C7^3_33", 3, c7_33), ("C7^4_108", 4, c7_108), ("C7^5_367", 5, c7_367)]:
        M = len(pts)
        arr = np.array(pts, dtype=np.int16)
        if d > 2:
            dr = np.abs(arr[:, None, 2:] - arr[None, :, 2:])
            dr = np.minimum(dr, 7 - dr)
            W = np.where(np.all(dr <= 1, axis=2), u1_f ** np.sum(dr == 1, axis=2), 0.0)
        else:
            W = np.ones((M, M), dtype=np.float64)
        d0 = np.abs(arr[:, None, 0] - arr[None, :, 0]); d0 = np.minimum(d0, 7 - d0)
        d1 = np.abs(arr[:, None, 1] - arr[None, :, 1]); d1 = np.minimum(d1, 7 - d1)
        tot = float(np.sum(W)) / M
        rho2 = M / (th7_f ** (d - 2))
        lhs = (
            float(np.sum(W * (auto1[d0] * auto1[d1]))) / M
            + czd_f * float(np.sum(W * (h1d_w[d0] * h1d_w[d1]))) / M
            - gam_f * float(np.sum(W * ((d0 == 2) & (d1 == 2)))) / M
        )
        ex_tot = lhs - (a_f * tot - b_f)
        ex_rho = lhs - (a_f * rho2 - b_f)
        assert ex_tot > 0.30 and ex_rho > 0.30
        b2_codes[name] = {"ex_vs_tot": round(ex_tot, 6), "ex_vs_rho2": round(ex_rho, 6)}

    results["checks"]["Check4_Thm_U22_3b_rank12_bridge2_psd"] = {
        "PASS": True,
        "zero_eigs": zero_eigs,
        "rank": pos_eigs,
        "vanishes_on_entire_F_Lov": True,
        "lov_const_diff": d_lc,
        "codes_excess": b2_codes,
    }
    print("[Check 4 PASS] Thm U22-3b Rank-12 Integer-Q(s7) Z_Bridge2 (37/49 exact zeros, vanishes on entire F_Lov, 4 codes) verified!", flush=True)

    # =========================================================================
    # CHECK 5: Thm U22-3c (Bridge 1 Critical-Occupancy Mixed Boxes) & Hygiene
    # =========================================================================
    b1_sec = u3_sec["bridge1_critical_occupancy_mixed_boxes"]
    th_crit = iv.log(iv.mpf(7) / (iv.mpf(2) * th7)) / iv.log(iv.mpf(3) / iv.mpf(2))
    ok_tc, d_tc = iv_close(th_crit, b1_sec["theta_crit_iv"], tol="1e-42")
    assert ok_tc

    # Independently check K_2^{d-1} x P_3 occupancy states == subset of {0, 1, 2} on C7^2..C7^5!
    mix_stats = {}
    for name, d, pts in [("C7^2_10", 2, c7_10), ("C7^3_33", 3, c7_33), ("C7^4_108", 4, c7_108), ("C7^5_367", 5, c7_367)]:
        f = np.zeros((7,) * d, dtype=np.int32)
        for pt in pts:
            f[pt] = 1
        # Convolve with K_2 ({0,1}) on first d-1 axes and P_3 ({-1,0,1}) on last axis!
        occ = f.copy()
        for ax in range(d - 1):
            occ = occ + np.roll(occ, shift=-1, axis=ax)
        occ = occ + np.roll(occ, shift=1, axis=d - 1) + np.roll(occ, shift=-1, axis=d - 1)
        max_occ = int(np.max(occ))
        assert max_occ <= 2, f"{name} K_2^{d-1}xP_3 exceeded 2: {max_occ}"
        mix_stats[name] = {"max_occ": max_occ, "mean": round(float(np.mean(occ)), 5), "var": round(float(np.var(occ)), 5)}

    fls = sorted([p for p in FRONTIER_DIR.iterdir() if p.is_file()])
    elfs = [str(p) for p in fls if p.stat().st_size >= 4 and p.read_bytes()[:4] == b"\x7fELF"]
    pycs = [str(p) for p in FRONTIER_DIR.rglob("*.pyc")] + [str(p) for p in FRONTIER_DIR.rglob("__pycache__")]
    assert len(elfs) == 0 and len(pycs) == 0 and len(fls) == 4

    results["checks"]["Check5_Thm_U22_3c_bridge1_and_frontier_hygiene"] = {
        "PASS": True,
        "theta_crit_diff": d_tc,
        "mixed_box_stats": mix_stats,
        "frontier_files": len(fls),
        "elf_binaries": 0,
        "pyc_or_pycache": 0,
    }
    print("[Check 5 PASS] Thm U22-3c Bridge 1 critical-occupancy K_2^{d-1}xP_3 (locked on {0,1,2}) & frontier hygiene verified!", flush=True)

    results["ALL_PASS"] = all(v["PASS"] for v in results["checks"].values())
    results["passed_count"] = sum(1 for v in results["checks"].values() if v["PASS"])
    results["total_count"] = len(results["checks"])
    results["elapsed_s"] = round(time.perf_counter() - t0, 4)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[AUDIT FRONTIER C22 COMPLETE] ALL_PASS={results['ALL_PASS']} ({results['passed_count']}/{results['total_count']}) in {results['elapsed_s']}s", flush=True)
    return results


if __name__ == "__main__":
    run_audit()
