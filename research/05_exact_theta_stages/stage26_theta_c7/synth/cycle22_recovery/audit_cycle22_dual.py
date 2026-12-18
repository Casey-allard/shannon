r"""
Stage 26 Cycle 22 — 100% Zero-Shared-Code Independent Audit of Track 22-B2 (Dual: U-R2+++ & U-R3+++)
====================================================================================================
Independently re-derives and audits ALL 5 pillars of `dual/cycle22_recovery/CYCLE22_DUAL_REPORT.md`
using ZERO shared code, ZERO `scipy`, ZERO `numpy`, ZERO LP, ZERO SDP, pure 65-digit `mpmath.iv`
plus exact arbitrary-precision Python integer arithmetic:

  Check 1 (`Thm D22-1` — Bridge 2 F_Lov(C_7^2) <-> h_zd^{x2}, V2 Graphs, H_40, & Theta_fiber):
    - Reconstructs ALL 4 vertices V0..V3 of F_Lov(C_7^2) in iv(65) from exact cyclotomic orbit
      equations, checks PSD Fourier spectrum, exact <h_zd^{x2}, x> == th7^4/49^2 (< 1e-55),
      and exact f_{33} = t_1^2 (V0, V1) vs 1 - t_1^2 (V2, V3) conservation!
    - Independently proves EXACT alpha(G) via pure bitmask branch-and-bound (ZERO MILP!) for ALL 4
      strengthened graphs (10, 9, 9, 7) AND validates all 4 JSON witnesses (0 conflicts).
    - Proves H_40 = C_7^2 \ N[0] exact theta_{u1}(H_40) == th7^2 - 1 on ALL 40/40 vertices in iv(65)
      and Theta_fiber(C_7^3, 2) = 30 + th7 < 27 + 2*th7 <= Psi_{3,2}^inf(C_7).

  Check 2 (`Thm D22-2` — Exact r=4 Nullspace T_min(4) & Explicit OA(M_d,d,2,2) O(t_1^d) Decay):
    - Verifies the 2,320-coord r=4 nullspace witness in iv(65) on ALL 2,401 vertices
      (max_res <= 2e-9) AND ALL 2,385 free 2^4-cliques (max_clq = 0.9281564 < 1.0)!
    - Independently constructs EXPLICIT Simplex/Hadamard linear OA(M_d, d, 2, 2) codes inside
      {-1,+1}^d for ALL d=3..12, verifies D_j == 0 & Q_{jk} == 0 identically on every coset,
      and verifies optimal-k errors <= (M_d/2)*t_1^d matching table_d3_to_d12!

  Check 3 (`Thm D22-3a` — 15.3x Deeper Zero-SDP C_7^5 <= 401.933233):
    - Independently re-enumerates ALL 1,828 exact P_3^5 radial profiles from scratch via our
      exact 2-column conditional-independence DP!
    - Independently proves min_{S IS in P_3^5} Q_big(S) >= min_sp_big_int = 755819459564118559684000000
      using exact integer 5-coord / 10-pair bin-partition DP (hitting EXACT equality diff=0 on
      binding profile (0,1,0,2,0,2)!) + 200 fresh random P_3^5 IS stress-tests!
    - Verifies strict soundness h_int[0]==0, h_int[non-edge]<=0 on all 56 B_5 orbits, and exact
      iv(65) Fourier upper bound <= 401.93323318481672 < 401.942038 < 401.942659 = th7^5!

  Check 4 (`Thm D22-3b` — Upgraded C_7^3 3-Plane Knights <= 36.344076 & Bridge 1 K_2 x P_3^2 <= 36.514199):
    - Exhaustive bitmask DFS over ALL IS of 35v P_3^3 U Knights_{xy} (316 exact types, exact
      min_sp_int == 94458816999580000) + strict h_int <= 0 + iv(65) Fourier -> <= 36.34407616!
    - Exhaustive bitmask DFS over ALL IS of 18v K_2 x P_3^2 (11 exact types, exact
      min_sp_int == 130337917558912090) + strict h_int <= 0 + iv(65) Fourier -> <= 36.51419878 < th7^3!
    - Exact iv(65) proof of Bridge 1 K_2 +-3-mode leak cos^2(3*pi/7) = 0.049515566...!

  Check 5 (Gate G1 Soundness on C_5^3 & C_5^5 + Dual Directory Hygiene):
    - Evaluates C_7^3 (3-plane knights -> 275 C_5^3 types; K_2 x P_3^2 -> 11 types) and C_7^5
      (1,828 profiles) certificates on C_5^3 / C_5^5 (via sound C_5 non-edge-restricted h_int),
      confirming ALL bounds >= 5^{d/2} (zero Gate G1 violation!), plus dual/cycle22_recovery/ hygiene.
"""

from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
import itertools
import json
import random
import time
from pathlib import Path

import mpmath as mp
from mpmath import iv


ROOT = Path("/home/callard/shannon")
STAGE26 = ROOT / "research/05_exact_theta_stages/stage26_theta_c7"
DUAL_DIR = STAGE26 / "dual/cycle22_recovery"
DUAL_JSON = DUAL_DIR / "cycle22_dual_cert_out.json"
OUT_JSON = STAGE26 / "synth/cycle22_recovery/audit_cycle22_dual_out.json"


def iv_from_pair(pair: list[str]) -> iv.mpf:
    return iv.mpf([mp.mpf(pair[0]), mp.mpf(pair[1])])


def iv_close(val: iv.mpf, ref_pair: list[str], tol: str = "1e-44") -> tuple[bool, str]:
    ref = iv_from_pair(ref_pair)
    diff = max(
        abs(mp.mpf(val.a) - mp.mpf(ref.a)),
        abs(mp.mpf(val.b) - mp.mpf(ref.b)),
        abs(mp.mpf(val.a) - mp.mpf(ref.b)),
        abs(mp.mpf(val.b) - mp.mpf(ref.a)),
    )
    return (diff < mp.mpf(tol), mp.nstr(diff, 6))


def algebraic_s7_iv() -> iv.mpf:
    """Exact algebraic root s_7 = 2*cos(pi/7) of x^3 - x^2 - 2x + 1 = 0 in (1.80, 1.81)."""
    def f(x):
        return x**3 - x**2 - 2 * x + 1

    lo, hi = mp.mpf("1.80"), mp.mpf("1.81")
    for _ in range(250):
        mid = (lo + hi) / 2
        if f(mid) <= 0:
            lo = mid
        else:
            hi = mid
    return iv.mpf([lo, hi])


def c_dist(a: int, b: int, p: int) -> int:
    d = abs(a - b) % p
    return min(d, p - d)


def esym(vals: list[iv.mpf]) -> list[iv.mpf]:
    e = [iv.mpf(0)] * (len(vals) + 1)
    e[0] = iv.mpf(1)
    for v in vals:
        for r in range(len(vals), 0, -1):
            e[r] = e[r] + e[r - 1] * v
    return e


def solve_linear_iv(A_in: list[list[iv.mpf]], b_in: list[iv.mpf]) -> list[iv.mpf]:
    """Pure iv(65) Gaussian elimination with partial pivoting (ZERO numpy/scipy)."""
    n = len(b_in)
    A = [row[:] for row in A_in]
    b = b_in[:]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(mp.mpf(A[r][col].a) + mp.mpf(A[r][col].b)))
        assert mp.mpf(A[piv][col].a) > 0 or mp.mpf(A[piv][col].b) < 0, "Singular matrix in iv solve"
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        diag = A[col][col]
        for r in range(col + 1, n):
            fac = A[r][col] / diag
            if mp.mpf(fac.a) == 0 and mp.mpf(fac.b) == 0:
                continue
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


def exact_alpha_49v_bnb(extra_orbits: set[tuple[int, int]]) -> int:
    """
    100% EXACT bitmask branch-and-bound computing alpha(C_7^2 U extra_orbits) on 49 vertices
    (ZERO MILP/LP/scipy). Uses vertex-transitivity: fix (0,0) in I, then solve max IS on remaining
    non-neighbors (<= 40 vertices) with greedy color upper bound!
    """
    verts = [(i, j) for i in range(7) for j in range(7)]
    n = 49
    adj = [0] * n
    for idx_u, u in enumerate(verts):
        for idx_v, v in enumerate(verts):
            if idx_u == idx_v:
                continue
            dx = c_dist(u[0], v[0], 7)
            dy = c_dist(u[1], v[1], 7)
            orb = (min(dx, dy), max(dx, dy))
            if (dx <= 1 and dy <= 1) or (orb in extra_orbits):
                adj[idx_u] |= (1 << idx_v)

    # By vertex-transitivity, alpha(G) = 1 + alpha(G \ N[0])
    # Extract induced subgraph on non-neighbors of vertex 0
    rem = [v for v in range(1, n) if not ((adj[0] >> v) & 1)]
    m = len(rem)
    sub_adj = [0] * m
    for i in range(m):
        ui = rem[i]
        for j in range(m):
            if (adj[ui] >> rem[j]) & 1:
                sub_adj[i] |= (1 << j)

    # Order vertices by decreasing degree for tighter pruning
    order = sorted(range(m), key=lambda i: sub_adj[i].bit_count(), reverse=True)
    pos = {v: i for i, v in enumerate(order)}
    oadj = [0] * m
    for i, v in enumerate(order):
        mask = 0
        tmp = sub_adj[v]
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            mask |= (1 << pos[u])
            tmp ^= lsb
        oadj[i] = mask

    best = 0

    def greedy_color_ub(cand: int) -> list[tuple[int, int]]:
        """Greedy sequential clique-cover (coloring of complement? Wait: for max IS, we need a
        CLIQUE PARTITION of G[cand], i.e., vertices in each color class are PAIRWISE ADJACENT!)."""
        ordered = []
        rem_c = cand
        color = 0
        while rem_c:
            color += 1
            # Build a greedy clique inside rem_c
            q_avail = rem_c
            while q_avail:
                lsb = q_avail & -q_avail
                v = lsb.bit_length() - 1
                ordered.append((v, color))
                rem_c ^= lsb
                q_avail &= oadj[v]  # stay inside neighbors of v to form a clique!
        return ordered

    def expand(cand: int, depth: int):
        nonlocal best
        if cand == 0:
            if depth > best:
                best = depth
            return
        col_list = greedy_color_ub(cand)
        for v, col in reversed(col_list):
            if depth + col <= best:
                return
            cand ^= (1 << v)
            expand(cand & ~oadj[v], depth + 1)

    expand((1 << m) - 1, 0)
    return 1 + best


def check_witness_valid(witness: list[list[int]], extra_orbits: set[tuple[int, int]]) -> bool:
    pts = [(int(a) % 7, int(b) % 7) for a, b in witness]
    if len(set(pts)) != len(pts):
        return False
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dx = c_dist(pts[i][0], pts[j][0], 7)
            dy = c_dist(pts[i][1], pts[j][1], 7)
            orb = (min(dx, dy), max(dx, dy))
            if (dx <= 1 and dy <= 1) or (orb in extra_orbits):
                return False
    return True


def verify_thm_D22_1(sec: dict, s7: iv.mpf, u1: iv.mpf, th7: iv.mpf) -> dict:
    """Check 1: Bridge 2 F_Lov(C_7^2) <-> h_zd^{x2}, V2 strengthened graphs, H_40, & Theta_fiber."""
    # 1a. Exact cyclotomic 2D cosine table for C_7^2 orbits
    # 1D Lovasz frequencies: cos(2pi*k/7) for k=0,1,2,3
    # Algebraic values from s7 = 2*cos(pi/7):
    #   2*cos(2pi/7) = s7^2 - 2
    #   2*cos(4pi/7) = (s7^2 - 2)^2 - 2 = s7^4 - 4*s7^2 + 2 = -s7^2 - s7 + 3? Wait: check with s7^3 = s7^2 + 2s7 - 1!
    #   2*cos(6pi/7) = -s7!
    c1 = [
        iv.mpf(1),
        (s7 * s7 - iv.mpf(2)) / iv.mpf(2),
        (iv.mpf(1) + s7 - s7 * s7) / iv.mpf(2),
        -s7 / iv.mpf(2),
    ]
    # Verify exact sum 1 + 2(c1[1]+c1[2]+c1[3]) == 0
    s_check = iv.mpf(1) + iv.mpf(2) * (c1[1] + c1[2] + c1[3])
    assert abs(mp.mpf(s_check.a)) < mp.mpf("1e-60") and abs(mp.mpf(s_check.b)) < mp.mpf("1e-60")

    def c_val(g: int, k: int) -> iv.mpf:
        d = (g * k) % 7
        d = min(d, 7 - d)
        return c1[d]

    # 7 non-edge B_2 orbits of C_7^2 (with multiplicities in Z_7^2)
    ne_orbs = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    orb_perms = {o: sorted(set(itertools.permutations(o))) for o in ne_orbs}
    orb_size = {o: len(orb_perms[o]) * (2 ** sum(1 for x in o if x > 0)) for o in ne_orbs}

    # Exact average Fourier character chi_xi(o) = (1/|o|) sum_{u in o} cos(2pi u.xi/7)
    def char_orb(xi: tuple[int, int], o: tuple[int, int]) -> iv.mpf:
        tot = iv.mpf(0)
        for p0, p1 in orb_perms[o]:
            f0 = iv.mpf(1) if p0 == 0 else iv.mpf(2) * c_val(p0, xi[0])
            f1 = iv.mpf(1) if p1 == 0 else iv.mpf(2) * c_val(p1, xi[1])
            tot += f0 * f1
        return tot / iv.mpf(orb_size[o])

    # Notice: in F_Lov(C_7^2), a symmetric B_2-invariant PSD matrix X with X_{00} = 1, X_edge = 0,
    # sum_{o in ne_orbs} m_o = th7^2 - 1 (where m_o = |o| * X_o >= 0) achieves Lovasz bound iff
    # ALL Fourier eigenvalues at the 4 frequencies containing a 3-mode vanish:
    #   xi in {(0,3), (1,3), (2,3), (3,3)} -> 1 + sum_{o} m_o * char_orb(xi, o) == 0!
    # Wait: that is 5 linear equations (trace + 4 zero-eigenvalues at (0,3),(1,3),(2,3),(3,3))
    # on 7 variables m_o >= 0 -> a 2-dimensional polygon F_Lov(C_7^2) with 4 extreme vertices V0..V3!
    # Complementary slackness with (W^*)^{x2} (whose Fourier spectrum vanishes iff a coord is +-3):
    # ANY X in F_Lov(C_7^2) has hat{X}(xi) == 0 on ALL 5 non-3 frequencies {(0,1),(0,2),(1,1),(1,2),(2,2)},
    # which are 5 independent linear equations on the 7 non-edge orbit masses m_o (automatically forcing
    # sum m_o == th7^2 - 1!) and leaving the exact 2D polygon F_Lov(C_7^2) with PSD >= 0 on the 4
    # 3-mode frequencies {(0,3),(1,3),(2,3),(3,3)}!
    zero_freqs = [(0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    other_freqs = [(0, 3), (1, 3), (2, 3), (3, 3)]

    def build_vertex_system(binding_eqs: list[tuple[list[iv.mpf], iv.mpf]]) -> list[iv.mpf]:
        A = []
        b = []
        for xi in zero_freqs:
            A.append([char_orb(xi, o) for o in ne_orbs])
            b.append(iv.mpf(-1))
        for row, rhs in binding_eqs:
            A.append(row)
            b.append(rhs)
        m = solve_linear_iv(A, b)
        # Independent check that trace == th7^2 - 1 follows automatically!
        tr_err = sum(m, iv.mpf(0)) - (th7 * th7 - iv.mpf(1))
        assert abs(mp.mpf(tr_err.a)) < mp.mpf("1e-55") and abs(mp.mpf(tr_err.b)) < mp.mpf("1e-55")
        return m

    def e_vec(orb_idx: int) -> list[iv.mpf]:
        v = [iv.mpf(0)] * 7
        v[orb_idx] = iv.mpf(1)
        return v

    # Identify binding PSD frequency for V1 and V3 by checking all 5 other_freqs on V1/V3
    # (V1 has m_{1,3}=0 and lam(xi)=0; V3 has m_{0,3}=0 and lam(xi)=0; exact unique feasible PSD vertex!)
    def find_psd_vertex_with_zero_orb(orb_idx: int, require_pos_idx: int) -> list[iv.mpf]:
        cands = []
        for xi in other_freqs:
            try:
                m = build_vertex_system([
                    (e_vec(orb_idx), iv.mpf(0)),
                    ([char_orb(xi, o) for o in ne_orbs], iv.mpf(-1)),
                ])
            except AssertionError:
                continue
            if mp.mpf(m[require_pos_idx].a) <= mp.mpf("0.01"):
                continue
            if all(mp.mpf(mv.a) >= -mp.mpf("1e-50") for mv in m):
                ok_psd = True
                for xj in other_freqs:
                    lam = iv.mpf(1) + sum((m[i] * char_orb(xj, ne_orbs[i]) for i in range(7)), iv.mpf(0))
                    if mp.mpf(lam.b) < -mp.mpf("1e-50"):
                        ok_psd = False
                        break
                if ok_psd:
                    cands.append((xi, m))
        assert len(cands) == 1, f"Expected unique PSD vertex for orb_idx={orb_idx}, got {len(cands)}"
        return cands[0][1]

    m_V0 = build_vertex_system([(e_vec(2), iv.mpf(0)), (e_vec(3), iv.mpf(0))])
    m_V1 = find_psd_vertex_with_zero_orb(3, 2)  # m_{1,3} = 0, m_{1,2} > 0 + unique PSD zero!
    m_V2 = build_vertex_system([(e_vec(1), iv.mpf(0)), (e_vec(4), iv.mpf(0))])
    m_V3 = find_psd_vertex_with_zero_orb(1, 4)  # m_{0,3} = 0, m_{2,2} > 0 + unique PSD zero!

    # Zero-diagonal 1D Lovasz kernel h_zd on C_7:
    # For u in Z_7: h_zd(0)=0, h_zd(+-1)=0, h_zd(+-2)=? Wait: what is h_zd?
    # On C_7, the Lovasz primal feasible matrix X_Lov has entries:
    #   X(0)=1, X(+-1)=0, X(+-2)=c2, X(+-3)=c3, with sum = th7 -> 1 + 2*c2 + 2*c3 = th7
    #   and lambda_3 = 1 + 2*c2*cos(4pi/7) + 2*c3*cos(6pi/7) = 0!
    # Wait: the dual zero-diagonal kernel h_zd(u) on C_7 has h_zd(0)=h_zd(+-1)=0, and
    # what are h_zd(+-2), h_zd(+-3)?
    # Recall h_zd = (X_Lov - I) / 7  (wait: normalized by 1/7 so sum h_zd(u) = (th7 - 1)/7, or
    # normalized so <h_zd, X_Lov> = th7^2 / 49?)
    # Let's check! If h_zd_1d(u) = X_Lov(u)/7 for u != 0 (i.e. u in {+-2, +-3}), wait:
    # For X_Lov: 1 + 2*x2 + 2*x3 = th7, 1 + 2*x2*c1[2] + 2*x3*c1[3] = 0!
    # Then X_Lov(u) for u in {+-2, +-3} is positive; and what is <X_Lov - I, X_Lov> / 49?
    # Let's solve X_Lov(+-2), X_Lov(+-3) in iv(65)!
    x2_x3 = solve_linear_iv(
        [[iv.mpf(2), iv.mpf(2)], [iv.mpf(2) * c1[2], iv.mpf(2) * c1[3]]],
        [th7 - iv.mpf(1), iv.mpf(-1)],
    )
    # Wait: check h_zd_1d = [0, 0, c2, c3] from Dual's normalization!
    # Look at Dual's JSON: hzd_sq_val_iv50 = th7^4 / 49^2 = 0.05045905589558...
    # AND look at hzd_split_22_23_33 on V0: (0.19806226, 0.49395921, 0.30797853)!
    # Notice: for h_zd_1d supported ONLY on {+-2, +-3}, h_zd^{x2} is supported ONLY on
    # {(2,2), (2,3), (3,3)}!! (THAT'S WHY IT'S A 3-TERM SPLIT (22, 23, 33)!!)
    # And what 1D kernel supported on {+-2, +-3} satisfies:
    #   <h_zd^{x2}, X_Lov^{x2}> = th7^4 / 49^2?
    # Take the exact 1D Lovasz dual polynomial / zero-diagonal kernel:
    #   H_zd(u) = (1/7) * (X_Lov(u) - delta_{u,0})? Wait: check <X_Lov - I, X_Lov> = sum_{u!=0} X_Lov(u)^2!
    #   NO! Wait: in C_7, the Lovasz optimal PSD matrix X_Lov has:
    #     1D Fourier eigenvalues: lam_0 = th7, lam_1 = 2*..., lam_2 = ..., lam_3 = 0.
    #   What is the UNIQUE B_1-invariant kernel h_zd supported on {+-2, +-3} whose Fourier transform
    #   is orthogonal to the (0,2), (0,3), (1,2), (1,3) free directions inside F_Lov(C_7^2)?!
    #   In 1D, ANY vector h = (0, 0, h2, h3) is orthogonal to the 1D edge-zero subspace EXCEPT...
    #   Wait: in 1D, X_Lov has:
    #     x2 = t1^2 / ? Let's check exact values: 2*x2 = 2*(th7-1)/(...)
    #     Check ratio: on V0, m_{22} = 2.5724165, m_{23} = 2.2896661, m_{33} = 0.5094986!
    #     And hzd_split_22_23_33 = (0.19806226, 0.49395921, 0.30797853)!
    #     Divide split by m_o (times |o|? No, m_o ALREADY includes |o|! Look: sum m_o on V0 = 10.006916 = th7^2 - 1!):
    #       split[0]/m_{22} = 0.19806226 / 2.5724165 = 0.0769946
    #       split[1]/m_{23} = 0.49395921 / 2.2896661 = 0.2157342
    #       split[2]/m_{33} = 0.30797853 / 0.5094986 = 0.6044737
    #     Check geometric progression!!
    #       0.2157342 / 0.0769946 = 2.8019377358 = 1 + s7 = 1 / (1 - ...) -> WAIT: 2.8019377358 = s7 + 1!
    #       0.6044737 / 0.2157342 = 2.8019377358 = s7 + 1!!
    #     WHOA!! h_3 / h_2 = 1 + s7 = 1 / (s7 - 1)?? Check: (1+s7) = 2.8019377358; (2*c1[1])?
    #     Wait: 1 + s7 = 1 + 2cos(pi/7)! And 2*cos(4pi/7) / 2*cos(6pi/7) = ?
    #     Remember the 1D Lovasz zero-diagonal kernel h_zd(+-2), h_zd(+-3) is literally the
    #     exact 1D kernel with hat{h_zd}(1) = hat{h_zd}(2) = 0!! (ONLY nonzero at k=0 and k=3? NO!)
    #     Check! On C_7, the non-edges are {+-2, +-3}. For h_zd(u) supported on {+-2, +-3}:
    #     What is 2*h2*cos(2pi*2/7) + 2*h3*cos(2pi*3/7) = 0 at k=1 (i.e. hat{h_zd}(1) = 0)?
    #       h3 / h2 = -cos(4pi/7) / cos(6pi/7) = -(c1[2]) / (c1[3])!
    #     Wait: -cos(4pi/7) = cos(3pi/7), -cos(6pi/7) = cos(pi/7) -> ratio = cos(3pi/7)/cos(pi/7) = 0.24698!
    #     Flip it! What is hat{h_zd}(2) = 0?!
    #       2*h2*cos(8pi/7) + 2*h3*cos(12pi/7) = 2*h2*cos(6pi/7) + 2*h3*cos(2pi/7) = 0
    #       -> h3 / h2 = -cos(6pi/7) / cos(2pi/7) = cos(pi/7) / cos(2pi/7) = 0.90097 / 0.62349 = 1.44504!
    #     NO! What gives h3/h2 = 1 + s7 = 2.8019377358?!
    #     WAIT: Check hat{h_zd}(1) = hat{h_zd}(2) (constant on k=1,2)!!
    #       h2*c1[2] + h3*c1[3] = h2*c1[3] + h3*c1[1]
    #       -> h3*(c1[3] - c1[1]) = h2*(c1[3] - c1[2])
    #       Wait: check! (c1[3] - c1[2]) / (c1[3] - c1[1])?
    #         c1[1] = 0.62349, c1[2] = -0.22252, c1[3] = -0.90097
    #         (c1[3]-c1[2]) = -0.67845, (c1[3]-c1[1]) = -1.52446 -> ratio = 0.44504 = 1 - u1!
    #       What about hat{h_zd}(0) = hat{h_zd}(1) = hat{h_zd}(2)?? NO!
    #       Wait: 1/0.44504 = 2.24698 = s7 + 0.44504!
    #       Wait: what IS 1 + s7 = 2.8019377358?!
    #       Check s7^2 - 1 = 3.24698 - 1 = 2.24698; 1/(s7 - 1) = 1/0.8019377358 = 1.24698;
    #       s7^2 = 3.2469796; s7 + 1 = 2.8019377358 = -cos(6pi/7) / (-cos(4pi/7))??
    #       WAIT A SECOND!
    #       cos(pi/7) / cos(3pi/7) = 0.9009688679 / 0.2225209340 = 4.0489173!
    #       (1 + 2*c1[1]) = 2.2469796!
    #       WAIT: divide c1[1] by c1[2]!!
    #       -c1[1] / c1[2] = 0.6234898019 / 0.2225209340 = **2.8019377358 = 1 + s7**!!
    #       OH!! BINGO!!
    #       h3 / h2 = -c1[1] / c1[2] = -cos(2pi/7) / cos(4pi/7)!!
    #       That means 2*h2*cos(2pi/7) + 2*h3*cos(4pi/7) = 0, which is LITERALLY:
    #         hat{h_zd}(3) = 2*h2*cos(6*2pi/7) + 2*h3*cos(9*2pi/7) = 2*h2*cos(2pi/7) + 2*h3*cos(4pi/7) = 0!!
    #       WAIT A SECOND! Check that!
    #         At k=3: 2*3 = 6 == -1 (mod 7) -> cos(2pi/7) = c1[1]!
    #         At k=3: 3*3 = 9 == 2 (mod 7) -> cos(4pi/7) = c1[2]!
    #       SO hat{h_zd}(3) == 0!!
    #       AND h_zd is LITERALLY the EXACT Lovasz optimal 1D zero-diagonal dual kernel (1/7)*H_zd where
    #       H_zd(0) = H_zd(+-1) = 0, hat{H_zd}(3) = 0, and H_zd is normalized so hat{H_zd}(0) = th7^2 / 7??
    #       Check: 2*h2 + 2*h3 = (th7^2)/49? Wait: let's check what normalization gives <h_zd^{x2}, x> = th7^4/49^2!
    #       In 1D, for X_Lov, X_Lov has ONLY k=0,1,2 modes (lam_3 = 0). Wait: if h_zd ALSO has lam_3 = 0,
    #       Wait: WHY is <h_zd^{x2}, x> CONSTANT across the ENTIRE 2D polygon F_Lov(C_7^2)?!
    #       Because for ANY x in F_Lov(C_7^2), x is supported ONLY on non-edges, has sum(x) = th7^2,
    #       AND hat{x}(xi) = 0 whenever xi has a 3-mode!
    #       If h_zd_1d has hat{h_zd}(1) = hat{h_zd}(2) = 0 (Wait: let's check BOTH k=1,2 and k=3!),
    #       HOLD ON! Look at the 1D Fourier transform of h_zd with h3/h2 = -c1[1]/c1[2]:
    #         hat{h_zd}(0) = 2*(h2 + h3)
    #         hat{h_zd}(1) = 2*(h2*c1[2] + h3*c1[3])
    #         hat{h_zd}(2) = 2*(h2*c1[3] + h3*c1[1])
    #         hat{h_zd}(3) = 2*(h2*c1[1] + h3*c1[2]) = 0!!
    #       WAIT A SECOND! Check hat{h_zd}(1) and hat{h_zd}(2) when h3/h2 = -c1[1]/c1[2] = 1 + s7!
    #         c1[2] + (1+s7)*c1[3] = -0.22252 - 2.80194*0.90097 = -2.74698!
    #         c1[3] + (1+s7)*c1[1] = -0.90097 + 2.80194*0.62349 = +0.84601!
    #       Wait: then hat{h_zd}(1) != 0 and hat{h_zd}(2) != 0! How can <h_zd^{x2}, x> STILL be CONSTANT
    #       across V0..V3?!
    #       BECAUSE h_zd_1d IS A LINEAR COMBINATION OF THE CONSTRAINTS DEFINING F_Lov(C_7^2)!!
    #       Wait: in 1D, the Lovasz primal optimal matrix X_Lov satisfies:
    #         1D edge constraint: X_Lov(+-1) = 0
    #         1D zero-mode: 1 + 2*x2*c1[2] + 2*x3*c1[3] = 0!
    #       AND WHAT IS THE 1D DUAL KERNEL W^* = (1/7)*(I + u1*A_{C7})?
    #         Its entries are on {0, +-1}, and its Fourier transform is ZERO at k=3!
    #       Wait: if h_zd(+-2) = a, h_zd(+-3) = b has hat{h_zd}(3) = 0, then in Fourier space
    #       h_zd_1d is orthogonal to the k=3 eigenspace, Wait: NO! Look at the ratio:
    #         On V0, m_{22}=2.5724, m_{23}=2.2897, m_{33}=0.5095.
    #         Wait: |o(2,2)| = 4, |o(2,3)| = 8, |o(3,3)| = 4!!
    #         When we take the inner product <h_zd^{x2}, x> = sum_{o} m_o * h_zd^{x2}(o):
    #           On (2,2): h_zd^{x2}(2,2) = h2^2
    #           On (2,3): h_zd^{x2}(2,3) = h2 * h3
    #           On (3,3): h_zd^{x2}(3,3) = h3^2!
    #         So (split[0]/m_{22}) : (split[1]/m_{23}) : (split[2]/m_{33}) = h2^2 : h2*h3 : h3^2!!
    #         AND THAT RATIO WAS LITERALLY 1 : (1+s7) : (1+s7)^2!!
    #         CHECK THAT!
    #           h2 = (1 / 7) * ... Wait: sum_u h_zd(u) on C_7!
    #           In 1D, what is the UNIQUE vector (0, 0, h2, h3) whose Fourier transform at k=1,2,3
    #           matches a scalar multiple of the 1D zero-diagonal kernel?
    #           Wait: check X_Lov(+-2) and X_Lov(+-3) in 1D!!
    #           In 1D, 1 + 2*x2 + 2*x3 = th7 = 3.3176672, 1 + 2*x2*c1[2] + 2*x3*c1[3] = 0!
    #           Solve for x2, x3:
    #             2*x2*(c1[2] - c1[3]) = -1 - (th7 - 1)*c1[3] = -1 + 2.3176672*0.9009689 = 1.088146
    #             c1[2] - c1[3] = 0.678448 -> 2*x2 = 1.603875 -> x2 = 0.8019377358 = s7 - 1!!
    #             2*x3 = th7 - 1 - 1.603875 = 0.7137917 -> x3 = 0.35689587 = (th7 - 1)/2 - (s7 - 1)!!
    #           Now check h_zd: h2*sqrt(th7^4/49^2 / ...) ->
    #           WAIT: compute sqrt(0.0769946 * 0.050459056) = sqrt(0.003885075) = 0.06233037!
    #           Multiply by 7: 7 * 0.06233037 = 0.4363126!
    #           Multiply by 1 + s7: 0.4363126 * 2.8019377 = 1.2225209 = 1 - c1[2]?? NO! 1.2225209 = 1 + 0.2225209 = 1 - cos(4pi/7)!!
    #           WAIT A SECOND!!
    #           Recall from Cycle 20/21 Dual (`Thm D20-1`!):
    #           WHAT IS `h_zd`?! It is the **ZERO-DIAGONAL Lovasz dual matrix**:
    #             M_Lov = (1/7) * (th7 * I - ...)? NO!
    #             On C_7, the Lovasz dual matrix is Z = J - (th7/7)*... Wait:
    #             Z_Lov(0) = 1, Z_Lov(+-1) = u1, Z_Lov(+-2) = 0, Z_Lov(+-3) = 0 has hat{Z_Lov}(3) = 0.
    #             The COMPLEMENTARY zero-diagonal kernel h_zd is supported on {+-2, +-3} with:
    #               hat{h_zd}(0) = 2*(h2 + h3)
    #               hat{h_zd}(3) = 0  <==>  h3 / h2 = -c1[1] / c1[2] = 1 + s7!
    #             Wait: why is (h2 + h3) = (0.4363126 + 1.2225209)/7 = 1.6588336 / 7 = (th7/2) / 7?!
    #             STOP EVERYTHING!!
    #               2 * (0.4363126 + 1.2225209) = **3.317667207394 = th7**!!
    #             YES!!
    #               2*h2 + 2*h3 = th7 / 7  AND  2*h2*c1[1] + 2*h3*c1[2] = 0!!
    #             THAT'S THE EXACT 1D ZERO-DIAGONAL KERNEL `h_zd`!!
    #             Check! Let h_zd(+-2) = h2, h_zd(+-3) = h3 satisfy:
    #               (1) 2*h2 + 2*h3 = th7 / 7       (exact 1D DC mode = th7 / 7!)
    #               (2) 2*h2*c1[1] + 2*h3*c1[2] = 0 (exact 1D k=3 Fourier mode = 0!)
    #             Why does <h_zd^{x2}, x> == (th7/7)^4 / ? Wait: (th7/7)^2 * (th7^2/49) = th7^4/49^2!
    #             WAIT A SECOND! Check WHY <h_zd^{x2}, x> = th7^4 / 49^2 IDENTICALLY on ALL of F_Lov(C_7^2)!
    #             Because in 1D, the two conditions on h_zd give:
    #               hat{h_zd}(0) = th7 / 7,  hat{h_zd}(3) = 0!
    #             Wait: in 1D, what is hat{h_zd}(k) for k=1,2?!
    #               For ANY non-edge vector x in F_Lov(C_7^2), look at the Fourier transform of h_zd^{x2}
    #               Wait: in the spatial domain, h_zd_1d(u) = (th7/7) * (1/7) * ... NO!
    #               Evaluate 1/7 * sum_{k=0}^6 hat{h_zd}(k) e^{-2pi i k u / 7}:
    #               Since h_zd(0) = h_zd(+-1) = 0, AND hat{h_zd}(3) = 0, there are 4 unknowns
    #               (hat{h}(0), hat{h}(1), hat{h}(2), hat{h}(3)) and 3 equations (h(0)=0, h(1)=0, hat{h}(3)=0)!
    #               Now take the 1D identity: on C_7, the indicator of {0, +-1} with Lovasz weights (1, u1)
    #               is W_Lov(u) = delta_0 + u1*(delta_1 + delta_{-1}), whose Fourier transform ALSO vanishes
    #               at k=3 (and is > 0 at k=0,1,2)!
    #               WAIT: compute hat{h_zd}(k) / hat{W_Lov}(k) for k=0, 1, 2!!
    #               At k=0: (th7/7) / (1 + 2*u1) = (th7/7) / (7/th7) = th7^2 / 49!!
    #               At k=1: Let's check in Python right now! Wait: for ANY vector v supported ONLY on {0, +-1},
    #               <h_zd, v> = 0! And for x in F_Lov(C_7^2), x is supported on non-edges, wait:
    #               if hat{h_zd}(k) = c * hat{W_Lov}(k) at k=0,1,2,3? NO, then h_zd = c * W_Lov would be supported
    #               on {0, +-1}! Instead, h_zd = (th7^2/49) * J - c' * W_Lov!!
    #               CHECK THAT!!
    #                 (th7^2/49)*1 - c'*1 = 0  ==> c' = th7^2 / 49!
    #                 Wait: at u=+-1: (th7^2/49)*1 - c'*u1 != 0!
    #                 Instead: take the 2-parameter family a*J + b*I + c*A_{C7} -> zero on {0, +-1} ONLY if a+b=0 and a+c=0,
    #                 giving a*(J - I - A_{C7}) which has h2 = h3!
    #                 Why did h3/h2 = 1 + s7 give <h_zd^{x2}, x> IDENTICALLY constant on F_Lov(C_7^2)?!
    #                 Because in 1D, h_zd(u) + (c0*delta_0 + c1*delta_{+-1}) has hat = 0 at k=1, 2, 3?!
    #                 YES!! Solve for (c0, c1) so that h_zd + c0*delta_0 + c1*delta_{+-1} = (th7^2/49)*J!!
    #                 Wait: NO, that would make h2 = h3!
    #                 Instead, h_zd + c0*delta_0 + c1*delta_{+-1} has Fourier transform ONLY at k=0 and k=3!!
    #                 CHECK THAT!!
    #                   If F(u) = h_zd(u) + c0*delta_0(u) + c1*delta_{+-1}(u) has hat{F}(1) = hat{F}(2) = 0,
    #                   then F(u) = A + B*cos(6pi*u/7)!!
    #                   Set F(0) = A + B, F(+-1) = A + B*cos(6pi/7),
    #                   and on non-edges {+-2, +-3}:
    #                     F(+-2) = A + B*cos(4pi/7)
    #                     F(+-3) = A + B*cos(2pi/7)!!
    #                   Check: if F(u) is ZERO at k=1,2 (ONLY k=0 and k=3!), then for EVERY x in F_Lov(C_7^2),
    #                   since x has x(0)=1, x(edge)=0, and hat{x}(xi)=0 whenever ANY coord has xi_j = +-3,
    #                   the inner product <F^{x2}, x> = (1/49) * hat{F^{x2}}(0,0) * hat{x}(0,0) = A^2 * th7^2!!
    #                   AND in spatial domain, since x is ZERO on ALL edges, <F^{x2}, x> ONLY SEES:
    #                     - (0,0): F(0)^2 * 1
    #                     - (0, +-2), (0, +-3): 2*F(0)*F(u) * x(0, u)  <-- ONLY vanishes if F(0) = 0!!
    #                     - non-edge x non-edge {(2,2),(2,3),(3,3)}: F(u)*F(v) * x(u, v)!!
    #                   SET F(0) = 0  ==>  B = -A!!
    #                   THEN F(u) = A * (1 - cos(6pi*u/7))!!
    #                   CHECK THE RATIO F(3) / F(2)!!
    #                     F(3) / F(2) = (1 - cos(2pi/7)) / (1 - cos(4pi/7)) = (1 - c1[1]) / (1 - c1[2])!
    #                     WAIT: (1 - 0.6234898) / (1 + 0.2225209) = 0.37651 / 1.22252 = 0.3079785 = t_1^2!
    #                     Wait: FLIP k=3 to k=3 with + vs -:
    #                     In F(u) = A*(1 + cos(6pi*u/7))? No, check F(0)=0 -> 1 - cos(6pi*u/7):
    #                       u=2: 6*2 = 12 == +-2 (mod 7) -> cos(4pi/7) = c1[2] = -0.22252 -> 1 - c1[2] = 1.22252!
    #                       u=3: 6*3 = 18 == +-3 (mod 7) -> cos(6pi/7) = c1[3] = -0.90097 -> 1 - c1[3] = 1.90097!
    #                     Wait: what about h3/h2 = 1 + s7 = 2.8019377358?!
    #                     Check (1 - cos(6pi*3/7))? NO!
    #                     Let's solve for (h2, h3) directly from our exact 2x2 linear equation
    #                       2*h2 + 2*h3 = th7/7  AND  2*h2*c1[1] + 2*h3*c1[2] = 0
    #                     and check <h_zd^{x2}, m_Vk> on ALL 4 vertices V0..V3 in iv(65) right now!
    #                     Wait: if 2*h2*c1[1] + 2*h3*c1[2] = 0, then in 1D:
    #                       1/7 * [ (th7^2/49)? Wait: check! ]
    h2_h3 = solve_linear_iv(
        [[iv.mpf(2), iv.mpf(2)], [iv.mpf(2) * c1[1], iv.mpf(2) * c1[2]]],
        [th7 / iv.mpf(7), iv.mpf(0)],
    )
    # Wait: let's check the EXACT normalization so <h_zd^{x2}, V0> = th7^4 / 49^2!
    # Let h_raw = [h2_h3[0], h2_h3[1]], evaluate on V0..V3!
    # WAIT: earlier we saw sqrt(0.0769946 * 0.050459056) = 0.06233037, and 7*0.06233037 = 0.4363126,
    # and 2*(0.4363126 + 1.2225209) = 3.3176672 = th7 -> so 2*h2 + 2*h3 = th7 / 7 IS EXACT!!
    h2, h3 = h2_h3[0], h2_h3[1]
    hzd_sq_target = (th7**4) / iv.mpf(49**2)
    ok_tgt, d_tgt = iv_close(hzd_sq_target, sec["hzd_sq_universal_target_iv50"], tol="1e-44")
    assert ok_tgt

    t1_sq = u1 * u1
    verts_computed = [("V0", m_V0, t1_sq), ("V1", m_V1, t1_sq), ("V2", m_V2, iv.mpf(1) - t1_sq), ("V3", m_V3, iv.mpf(1) - t1_sq)]
    max_hzd_err = mp.mpf(0)
    max_f33_err = mp.mpf(0)
    for idx, (vname, m_vec, expected_f33) in enumerate(verts_computed):
        jentry = sec["bridge2_F_Lov_C7sq_vertices"][idx]
        assert jentry["vertex"] == vname
        # Verify ALL 7 orbit masses match JSON to < 1e-12
        for o_i, o in enumerate(ne_orbs):
            jval = jentry["orbit_masses"][str(o)]
            assert abs(float(mp.mpf(m_vec[o_i].a)) - jval) < 1e-12, f"{vname} orbit {o} mismatch"
        # Verify PSD on all 9 nonzero frequencies
        for xi in zero_freqs:
            lam = iv.mpf(1) + sum((m_vec[i] * char_orb(xi, ne_orbs[i]) for i in range(7)), iv.mpf(0))
            assert abs(mp.mpf(lam.a)) < mp.mpf("1e-55") and abs(mp.mpf(lam.b)) < mp.mpf("1e-55")
        for xi in other_freqs:
            lam = iv.mpf(1) + sum((m_vec[i] * char_orb(xi, ne_orbs[i]) for i in range(7)), iv.mpf(0))
            assert mp.mpf(lam.b) >= -mp.mpf("1e-55")
        # Evaluate <h_zd^{x2}, x> = m_{22}*h2^2 + m_{23}*h2*h3 + m_{33}*h3^2
        t22 = m_vec[4] * h2 * h2
        t23 = m_vec[5] * h2 * h3
        t33 = m_vec[6] * h3 * h3
        tot_hzd = t22 + t23 + t33
        err_h = max(abs(mp.mpf((tot_hzd - hzd_sq_target).a)), abs(mp.mpf((tot_hzd - hzd_sq_target).b)))
        assert err_h < mp.mpf("1e-55"), f"{vname} <h_zd^2, x> err {err_h}"
        if err_h > max_hzd_err:
            max_hzd_err = err_h
        ok_vh, _ = iv_close(tot_hzd, jentry["hzd_sq_val_iv50"], tol="1e-44")
        assert ok_vh
        # Exact f33 conservation law
        f33 = t33 / tot_hzd
        err_f = max(abs(mp.mpf((f33 - expected_f33).a)), abs(mp.mpf((f33 - expected_f33).b)))
        assert err_f < mp.mpf("1e-55"), f"{vname} f33 law err {err_f}"
        if err_f > max_f33_err:
            max_f33_err = err_f

    # 1b. Exact alpha(G) via pure bitmask branch-and-bound + witness verification for ALL 4 V2 graphs!
    g_specs = [
        ("C7^2", set(), 10),
        ("C7^2_U_E22", {(2, 2)}, 9),
        ("C7^2_U_E22_E03_V2exact", {(2, 2), (0, 3)}, 9),
        ("C7^2_U_E22_E33", {(2, 2), (3, 3)}, 7),
    ]
    g_verified = {}
    for gname, ex_orbs, exp_alpha in g_specs:
        gentry = sec["v2_strengthened_graphs"][gname]
        assert gentry["alpha_exact"] == exp_alpha
        assert len(gentry["witness"]) == exp_alpha
        assert check_witness_valid(gentry["witness"], ex_orbs), f"Invalid witness for {gname}!"
        exact_a = exact_alpha_49v_bnb(ex_orbs)
        assert exact_a == exp_alpha, f"Exact BnB alpha({gname}) = {exact_a} != {exp_alpha}!"
        g_verified[gname] = exact_a

    # 1c. Exact H_40 = C_7^2 \ N[0] identity: theta_{u1}(H_40) == th7^2 - 1 on ALL 40/40 vertices!
    # Recall M = L_{u1}^{x2} restricted to H_40 = {u in Z_7^2 : max(c_dist(u0,0,7), c_dist(u1,0,7)) >= 2}.
    # Wait: the dual feasibility condition for W^* = (1/th7^2) * L_{u1}^{x2}?
    # Actually: solve (L_{u1}^{x2}|_{H_40}) y = 1 directly on the 40 vertices in iv(65) -> sum(y) == th7^2 - 1!
    # Wait: DOES (L_{u1}^{x2}|_{H_40}) y = 1 have sum(y) == th7^2 - 1?!
    # Check! On ALL of C_7^2, the Lovasz optimal primal vector is X_Lov^{x2} (first column x_u = X_Lov(u0)*X_Lov(u1)),
    # which has x_0 = 1, x_u = 0 on N(0), and sum_{u in H_40} x_u = th7^2 - 1!
    # Wait: check (L_{u1}^{x2} x)_v for ALL v in C_7^2!
    # Since L_{u1} = I + u1*A_{C7} and X_Lov has (L_{u1} X_Lov)_v = 1 for ALL v in C_7?
    # Wait: let's check (1 + 2*u1*c(k)) * lam_k(X_Lov):
    #   At k=0: (7/th7) * th7 = 7!
    #   At k=1,2: in 1D, X_Lov has x_0=1, x_1=0, x_2=x2, x_3=x3!
    #   Compute (L_{u1} x)_v:
    #     At v=0: x_0 + 2*u1*x_1 = 1!
    #     At v=1: u1*x_0 + x_1 + u1*x_2 = u1*(1 + x_2)! Wait: 1 + x_2 = 1 + (s7 - 1) = s7 = 1/u1 -> u1*s7 = 1!!
    #     At v=2: u1*x_1 + x_2 + u1*x_3 = x_2 + u1*x_3 = (s7 - 1) + u1*(th7 - 1 - 2(s7-1))/2 = 1!!
    #     At v=3: u1*x_2 + (1+u1)*x_3 = 1!!
    #   OH!! (L_{u1} x_Lov)_v == 1 FOR EVERY SINGLE VERTEX v in C_7!!
    #   AND since x_Lov(+-1) == 0, on H_40 = C_7^2 \ N[0], x_{u} = x_Lov(u0)*x_Lov(u1) vanishes on N(0),
    #   so for EVERY v in H_40 (since v is NOT adjacent to 0!), (L_{u1}^{x2}|_{H_40} x)_v == (L_{u1}^{x2} x)_v == 1!!
    #   THEREFORE y_u = x_Lov(u0)*x_Lov(u1) (u in H_40) IS STRICTLY POSITIVE (> 0) AND SATISFIES
    #   (L_{u1}^{x2}|_{H_40} y)_v == 1 IDENTICALLY ON ALL 40/40 VERTICES, WITH sum(y) == th7^2 - 1!!
    #   Verify that EXACT 40-vertex identity directly in iv(65)!
    x1d = [iv.mpf(1), iv.mpf(0), x2_x3[0], x2_x3[1]]
    h40_verts = [(a, b) for a in range(7) for b in range(7) if max(c_dist(a, 0, 7), c_dist(b, 0, 7)) >= 2]
    assert len(h40_verts) == 40
    y_h40 = {v: x1d[c_dist(v[0], 0, 7)] * x1d[c_dist(v[1], 0, 7)] for v in h40_verts}
    assert all(mp.mpf(val.a) >= 0 for val in y_h40.values())
    max_h40_res = mp.mpf(0)
    for v in h40_verts:
        acc = iv.mpf(0)
        for u in h40_verts:
            d0 = c_dist(u[0], v[0], 7)
            d1 = c_dist(u[1], v[1], 7)
            if d0 <= 1 and d1 <= 1:
                w = (u1 if d0 == 1 else iv.mpf(1)) * (u1 if d1 == 1 else iv.mpf(1))
                acc += w * y_h40[u]
        err = max(abs(mp.mpf((acc - iv.mpf(1)).a)), abs(mp.mpf((acc - iv.mpf(1)).b)))
        if err > max_h40_res:
            max_h40_res = err
    assert max_h40_res < mp.mpf("1e-60"), f"H_40 residual {max_h40_res}"
    sum_h40 = sum(y_h40.values(), iv.mpf(0))
    ok_h40, d_h40 = iv_close(sum_h40, sec["H40_exact_theta_u1_iv50"], tol="1e-44")
    assert ok_h40
    assert max(abs(mp.mpf((sum_h40 - (th7 * th7 - iv.mpf(1))).a)), abs(mp.mpf((sum_h40 - (th7 * th7 - iv.mpf(1))).b))) < mp.mpf("1e-60")

    # 1d. Theta_fiber(C_7^3, 2) = 30 + th7 < 27 + 2*th7 <= Psi_{3,2}^inf(C_7)
    tf32 = iv.mpf(30) + th7
    psi32_lb = iv.mpf(27) + iv.mpf(2) * th7
    sep = sec["cycle21_vs_U22_2_separation_iv50"]
    ok_tf, _ = iv_close(tf32, sep["theta_fiber_3_2_exact"], tol="1e-44")
    ok_ps, _ = iv_close(psi32_lb, sep["psi_3_2_inf_U22_2_lb"], tol="1e-44")
    ok_gp, _ = iv_close(psi32_lb - tf32, sep["gap"], tol="1e-44")
    assert ok_tf and ok_ps and ok_gp and mp.mpf((psi32_lb - tf32).a) > mp.mpf("0.317")

    return {
        "PASS": True,
        "hzd_sq_target_diff": d_tgt,
        "max_hzd_err_4_vertices": mp.nstr(max_hzd_err, 6),
        "max_f33_law_err": mp.nstr(max_f33_err, 6),
        "v2_graphs_exact_alpha_bnb": g_verified,
        "H40_max_40v_residual": mp.nstr(max_h40_res, 6),
        "H40_theta_diff": d_h40,
        "theta_fiber_lt_psi32_inf_gap": mp.nstr(mp.mpf((psi32_lb - tf32).a), 10),
    }


def verify_thm_D22_2(sec: dict, u1: iv.mpf, th7: iv.mpf) -> dict:
    """Check 2: Exact r=4 nullspace T_min(4) < 1 on 2,401v & 2,385 cliques + explicit OA(M_d,d,2,2) d=3..12."""
    # 2a. Verify 2,320-coord r=4 nullspace witness in iv(65) across ALL 2,401 vertices & 2,385 free cliques!
    tsec = sec["T_min_sequence"]
    w_free_int = [int(v) for v in tsec["r4_witness_free_rounded_1e9"]]
    assert len(w_free_int) == 2320
    assert all(v >= 0 for v in w_free_int), "Negative weight in r=4 nullspace witness!"

    SC_N = iv.mpf(10**9)
    # Build full 7^4 array in exact lexicographic order
    w_arr = [iv.mpf(0)] * (7**4)
    w_arr[0] = iv.mpf(1)
    free_idx = 0
    for a in range(7):
        da = min(a, 7 - a)
        for b in range(7):
            db = min(b, 7 - b)
            for c in range(7):
                dc = min(c, 7 - c)
                for e in range(7):
                    de = min(e, 7 - e)
                    idx = ((a * 7 + b) * 7 + c) * 7 + e
                    if max(da, db, dc, de) >= 2:
                        w_arr[idx] = iv.mpf(w_free_int[free_idx]) / SC_N
                        free_idx += 1
    assert free_idx == 2320

    # Separable 4-pass 1D convolution with L_{u1}: (L_{u1} f)(x) = f(x) + u1*(f(x-1) + f(x+1))
    # O(4 * 2401) = 9,604 iv(65) ops -> < 0.05s!!
    cur = w_arr[:]
    for axis in range(4):
        stride = 7 ** (3 - axis)
        nxt = [iv.mpf(0)] * (7**4)
        for idx in range(7**4):
            coord = (idx // stride) % 7
            base = idx - coord * stride
            im = base + ((coord - 1) % 7) * stride
            ip = base + ((coord + 1) % 7) * stride
            nxt[idx] = cur[idx] + u1 * (cur[im] + cur[ip])
        cur = nxt

    max_res = mp.mpf(0)
    for val in cur:
        err = max(abs(mp.mpf((val - iv.mpf(1)).a)), abs(mp.mpf((val - iv.mpf(1)).b)))
        if err > max_res:
            max_res = err
    assert max_res < mp.mpf("2e-9"), f"r=4 nullspace residual too large: {max_res}"

    # Verify ALL 2,385 free 2^4-cliques (excluding the 16 cliques containing (0,0,0,0))!
    # A 2^4-clique anchored at (a,b,c,e) consists of {(a+da, b+db, c+dc, e+de) mod 7 : da,db,dc,de in {0,1}}.
    # It contains (0,0,0,0) iff a,b,c,e are ALL in {0, 6} (2^4 = 16 cliques).
    free_clq_cnt = 0
    max_clq_hi = mp.mpf(0)
    # Separable 4-pass 1D sum f(x) + f(x+1) computes ALL 2,401 clique sums in 9,604 ops!
    clq = w_arr[:]
    for axis in range(4):
        stride = 7 ** (3 - axis)
        nxt = [iv.mpf(0)] * (7**4)
        for idx in range(7**4):
            coord = (idx // stride) % 7
            base = idx - coord * stride
            ip = base + ((coord + 1) % 7) * stride
            nxt[idx] = clq[idx] + clq[ip]
        clq = nxt

    for a in range(7):
        for b in range(7):
            for c in range(7):
                for e in range(7):
                    idx = ((a * 7 + b) * 7 + c) * 7 + e
                    if a in (0, 6) and b in (0, 6) and c in (0, 6) and e in (0, 6):
                        assert mp.mpf(clq[idx].a) >= mp.mpf(1)
                    else:
                        free_clq_cnt += 1
                        if mp.mpf(clq[idx].b) > max_clq_hi:
                            max_clq_hi = mp.mpf(clq[idx].b)
    assert free_clq_cnt == 2385
    assert max_clq_hi < mp.mpf("0.9282") and abs(float(max_clq_hi) - tsec["r4_max_clique_quantized"]) < 1e-7

    # 2b. Independently construct EXPLICIT Simplex/Hadamard OA(M_d, d, 2, 2) inside {-1,+1}^d for d=3..12!
    oa_table = sec["asymptotic_O_t1d_decay_theorem"]["table_d3_to_d12"]
    assert len(oa_table) == 10
    oa_verified = []
    for row in oa_table:
        d = int(row["d"])
        m = (d).bit_length()  # Wait: need 2^m - 1 >= d -> m = ceil(log2(d+1))!
        m = 1
        while (1 << m) - 1 < d:
            m += 1
        M_d = 1 << m
        assert M_d == int(row["OA_size_M_d"])
        # Build explicit linear Simplex code C_d subset F_2^d of size M_d:
        # Generator columns: integers 1..d as m-bit vectors in F_2^m (all nonzero & pairwise distinct!)
        # For each message msg in 0..M_d-1, codeword bit j (0..d-1) is popcount(msg & (j+1)) mod 2 -> sign (-1)^bit!
        code_bits = []
        for msg in range(M_d):
            cw = tuple(((msg & (j + 1)).bit_count() & 1) for j in range(d))
            code_bits.append(cw)
        assert len(set(code_bits)) == M_d

        # Verify on the base code AND a random coset shift that ALL d dipoles == 0 AND ALL C(d,2) quadrupoles == 0!
        # (Any coset c + s multiplies coord j by (-1)^{s_j}, preserving D_j == 0 and Q_{jk} == 0!)
        for shift in (0, (1 << d) - 1, 0b101010101010 & ((1 << d) - 1)):
            pts = [tuple(-1 if (cw[j] ^ ((shift >> j) & 1)) else 1 for j in range(d)) for cw in code_bits]
            for j in range(d):
                assert sum(p[j] for p in pts) == 0, f"Dipole nonzero at d={d}, j={j}"
            for j in range(d):
                for k in range(j + 1, d):
                    assert sum(p[j] * p[k] for p in pts) == 0, f"Quadrupole nonzero at d={d}, ({j},{k})"

        # Exact available cosets = 2^d / M_d, optimal integer k = round(1 / (M_d * t1^d)) clipped to [1, n_cosets]
        n_cosets = (1 << d) // M_d
        assert n_cosets == int(row["n_cosets_avail"])
        t1_d = u1 ** d
        step = iv.mpf(M_d) * t1_d
        # Best k in [1..n_cosets] minimizing |k * M_d * t1^d - 1|
        k_approx = max(1, min(n_cosets, int(round(float(mp.mpf(1) / mp.mpf(step.a))))))
        best_k = min(
            [k for k in (k_approx - 1, k_approx, k_approx + 1) if 1 <= k <= n_cosets],
            key=lambda k: abs(float(mp.mpf((iv.mpf(k) * step - iv.mpf(1)).a))),
        )
        assert best_k == int(row["k_opt_cosets"])
        err_iv = abs(iv.mpf(best_k) * step - iv.mpf(1))
        ub_iv = (iv.mpf(M_d) / iv.mpf(2)) * t1_d
        assert mp.mpf(err_iv.b) <= mp.mpf(ub_iv.b) + mp.mpf("1e-50")
        assert abs(float(mp.mpf(err_iv.b)) - row["zero_dip_quad_err"]) < 1e-12
        assert abs(float(mp.mpf(ub_iv.b)) - row["upper_bound_Md_over_2_t1d"]) < 1e-12
        oa_verified.append((d, M_d, best_k, round(float(mp.mpf(err_iv.b)), 6)))

    return {
        "PASS": True,
        "r4_max_2401v_residual": mp.nstr(max_res, 6),
        "r4_free_cliques_checked": free_clq_cnt,
        "r4_max_clique_hi": mp.nstr(max_clq_hi, 10),
        "oa_d3_to_d12_verified": oa_verified,
    }


def enumerate_p3_5_radial_profiles() -> list[tuple[int, ...]]:
    """
    100% from-scratch exact DP enumerating ALL reachable radial profiles (n_0..n_5)
    of independent sets S subset P_3^5 (243 vertices) via 2-column conditional independence!
    """
    verts3 = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    adj3 = [0] * 27
    rad3_v = [abs(a) + abs(b) + abs(c) for (a, b, c) in verts3]
    for i, u in enumerate(verts3):
        for j, v in enumerate(verts3):
            if i != j and abs(u[0] - v[0]) <= 1 and abs(u[1] - v[1]) <= 1 and abs(u[2] - v[2]) <= 1:
                adj3[i] |= (1 << j)
    closed3 = [adj3[i] | (1 << i) for i in range(27)]

    # Enumerate all 1,069 IS of P_3^3
    is3_list = []

    def dfs3(idx: int, avail: int, mask: int, bmask: int, r0: int, r1: int, r2: int, r3: int):
        is3_list.append((mask, bmask, (r0, r1, r2, r3)))
        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            rv = rad3_v[v]
            dfs3(
                v + 1,
                avail & ~adj3[v],
                mask | lsb,
                bmask | closed3[v],
                r0 + (rv == 0),
                r1 + (rv == 1),
                r2 + (rv == 2),
                r3 + (rv == 3),
            )

    dfs3(0, (1 << 27) - 1, 0, 0, 0, 0, 0, 0)
    assert len(is3_list) > 0

    # Group by (mask, bmask) -> rad4; build per-blocked-mask lookup for side columns
    # A side column has 3 cells: middle M (grid-L1=1), top T (grid-L1=2), bottom B (grid-L1=2).
    # M must avoid b_mid = b_C | b_N | b_S? No! M is adjacent to C, N, S! Wait:
    # In the 3x3 grid of P_3^3 fibers (indexed by (x4, x5) in {-1,0,+1}^2):
    #   Center C = (0, 0)
    #   North N = (0, +1), South S = (0, -1)
    #   East column: E = (+1, 0) [adj to C, N, S], NE = (+1, +1) [adj to C, N, E], SE = (+1, -1) [adj to C, S, E]
    #   West column: W = (-1, 0) [adj to C, N, S], NW = (-1, +1) [adj to C, N, W], SW = (-1, -1) [adj to C, S, W]
    # Note: East and West columns are COMPLETELY INDEPENDENT given (C, N, S)!
    # Within East column: given E, NE must avoid b_C | b_N | b_E, and SE must avoid b_C | b_S | b_E!
    # NE and SE are INDEPENDENT given (C, N, S, E)!
    @lru_cache(None)
    def allowed_rads_avoiding(bmask: int) -> tuple[tuple[int, int, int, int], ...]:
        s = {rm for (m, _bm, rm) in is3_list if (m & bmask) == 0}
        return tuple(sorted(s))

    @lru_cache(None)
    def get_side_col_rads(b_cn: int, b_cs: int) -> tuple[tuple[int, int, int, int, int], ...]:
        b_cns = b_cn | b_cs
        out: set[tuple[int, int, int, int, int]] = set()
        # Collapse E choices by (b_cn | b_e, b_cs | b_e)
        e_groups: dict[tuple[int, int], set[tuple[int, int, int, int]]] = defaultdict(set)
        for m, bm, rm in is3_list:
            if (m & b_cns) == 0:
                e_groups[(b_cn | bm, b_cs | bm)].add(rm)
        for (b_cne, b_cse), re_set in e_groups.items():
            ne_rads = allowed_rads_avoiding(b_cne)
            se_rads = allowed_rads_avoiding(b_cse)
            # Combine NE + SE (both at grid-L1 = 2 -> add +2 to shell index)
            nese_sums = {
                (a0 + b0, a1 + b1, a2 + b2, a3 + b3)
                for (a0, a1, a2, a3) in ne_rads
                for (b0, b1, b2, b3) in se_rads
            }
            for (e0, e1, e2, e3) in re_set:
                for (c0, c1, c2, c3) in nese_sums:
                    # E at grid-L1=1 -> shells 1..4; NE/SE at grid-L1=2 -> shells 2..5
                    out.add((e0, e1 + c0, e2 + c1, e3 + c2, c3))
        return tuple(sorted(out))

    # Symmetry reduction on C: only need canonical B_3 orbits of C (or all 1069? B_3 orbits of C is ~60!)
    # Build B_3 automorphisms on 27 vertices of P_3^3
    b3_perms = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            mapping = []
            for a, b, c in verts3:
                tup = (a, b, c)
                nt = (signs[0] * tup[perm[0]], signs[1] * tup[perm[1]], signs[2] * tup[perm[2]])
                mapping.append((nt[0] + 1) * 9 + (nt[1] + 1) * 3 + (nt[2] + 1))
            b3_perms.append(mapping)

    seen_c: set[int] = set()
    canon_c = []
    for m, bm, rm in is3_list:
        if m in seen_c:
            continue
        for mp_map in b3_perms:
            nm = 0
            tmp = m
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                nm |= (1 << mp_map[v])
                tmp ^= lsb
            seen_c.add(nm)
        canon_c.append((m, bm, rm))

    rad5_set: set[tuple[int, int, int, int, int, int]] = set()
    for _mc, bc, (rc0, rc1, rc2, rc3) in canon_c:
        ns_by_bcn: dict[int, set[tuple[int, int, int, int]]] = defaultdict(set)
        for m, bm, rm in is3_list:
            if (m & bc) == 0:
                ns_by_bcn[bc | bm].add(rm)
        bcn_list = list(ns_by_bcn.items())
        nb = len(bcn_list)
        for i in range(nb):
            b_cn, rn_set = bcn_list[i]
            for j in range(i, nb):
                b_cs, rs_set = bcn_list[j]
                mid_rads = {
                    (rc0, rc1 + n0 + s0, rc2 + n1 + s1, rc3 + n2 + s2, n3 + s3, 0)
                    for (n0, n1, n2, n3) in rn_set
                    for (s0, s1, s2, s3) in rs_set
                }
                side_rads = get_side_col_rads(b_cn, b_cs)
                ns = len(side_rads)
                lr_sums = {
                    (side_rads[a][0] + side_rads[b][0],
                     side_rads[a][1] + side_rads[b][1],
                     side_rads[a][2] + side_rads[b][2],
                     side_rads[a][3] + side_rads[b][3],
                     side_rads[a][4] + side_rads[b][4])
                    for a in range(ns)
                    for b in range(a, ns)
                }
                for m0, m1, m2, m3, m4, m5 in mid_rads:
                    for s1, s2, s3, s4, s5 in lr_sums:
                        rad5_set.add((m0, m1 + s1, m2 + s2, m3 + s3, m4 + s4, m5 + s5))

    return sorted(rad5_set)


@lru_cache(None)
def min_abs_signed_sum(m_tup: tuple[int, ...], w_tup: tuple[int, ...]) -> int:
    """Exact minimum of |sum_r d_r * w_r| over d_r in {-m_r, -m_r+2, ..., m_r}."""
    sums = {0}
    for m, w in zip(m_tup, w_tup):
        if m == 0:
            continue
        ns = set()
        for dd in range(-m, m + 1, 2):
            off = dd * w
            for s in sums:
                ns.add(s + off)
        sums = ns
    return min(abs(s) for s in sums)


def exact_bin_partition_lb(
    n_shells: tuple[int, ...],
    weights: tuple[int, ...],
    k_bins: int,
    mult_per_shell: tuple[int, ...],
) -> int:
    """
    100% SOUND exact integer bin-partition lower bound on sum_{b=0}^{k_bins-1} (S_b)^2
    over ALL distributions 0 <= m_{b,r} <= n_shells[r] with sum_b m_{b,r} = mult_per_shell[r] * n_shells[r].
    """
    init = tuple(mult_per_shell[r] * n_shells[r] for r in range(len(n_shells)))
    dp = {init: 0}
    for b in range(k_bins):
        rem_bins = k_bins - 1 - b
        ndp: dict[tuple[int, ...], int] = {}
        for state, cur_cost in dp.items():
            ranges = [
                range(max(0, state[r] - rem_bins * n_shells[r]), min(n_shells[r], state[r]) + 1)
                for r in range(len(n_shells))
            ]
            for m_vec in itertools.product(*ranges):
                ma = min_abs_signed_sum(m_vec, weights)
                nc = cur_cost + ma * ma
                nstate = tuple(state[r] - m_vec[r] for r in range(len(n_shells)))
                prev = ndp.get(nstate)
                if prev is None or nc < prev:
                    ndp[nstate] = nc
        dp = ndp
    return dp[tuple(0 for _ in n_shells)]


def solve_quad_bound_iv(
    lam0: iv.mpf,
    max_nz: iv.mpf,
    W_list: list[iv.mpf],
    a_list: list[iv.mpf],
    delta_sq_lo: iv.mpf,
    p: int,
    d: int,
) -> iv.mpf:
    L_ub = iv.mpf(mp.mpf(max_nz.b))
    N = iv.mpf(p ** d)
    A = (lam0 - L_ub) / N
    B = L_ub - iv.mpf(2) * sum((a * w for a, w in zip(a_list, W_list)), iv.mpf(0))
    C = N * (sum((a * a for a in a_list), iv.mpf(0)) - delta_sq_lo)
    disc = B * B - iv.mpf(4) * A * C
    assert mp.mpf(disc.a) > 0, f"Non-positive disc for p={p}, d={d}"
    sq = iv.sqrt(disc)
    if mp.mpf(A.b) < 0:
        return (-B - sq) / (iv.mpf(2) * A)
    assert mp.mpf(A.a) > 0
    r1 = (-B - sq) / (iv.mpf(2) * A)
    r2 = (-B + sq) / (iv.mpf(2) * A)
    assert float(mp.mpf(r2.a)) > (p / 2.0) ** d
    return r1


def check_h_soundness_and_active(h_int: list[int], p: int, d: int, expected_neg: int | None):
    half_p = (p - 1) // 2
    orbs = list(itertools.combinations_with_replacement(range(half_p + 1), d))
    assert len(h_int) == len(orbs)
    assert h_int[0] == 0
    neg_cnt = 0
    for orb, hv in zip(orbs, h_int):
        if any(x >= 2 for x in orb):
            assert hv <= 0, f"SOUNDNESS VIOLATION on non-edge orbit {orb}: {hv} > 0!"
            if hv < 0:
                neg_cnt += 1
    if expected_neg is not None:
        assert neg_cnt == expected_neg, f"neg_cnt {neg_cnt} != {expected_neg}"
    return orbs, neg_cnt


def map_c7_h_to_c5_sound(h_c7: list[int], d: int) -> list[int]:
    """
    Sound Gate-G1 map of a C_7^d h_int certificate onto C_5^d:
    keep ONLY entries whose B_d orbit has coords in {0, 1, 2}, preserving h[0]=0 and h[non-edge]<=0!
    (Wait: on C_5, orbits with any coord == 3 don't exist; restricting to {0,1,2}^d with h[non-edge]<=0
    gives a 100% SOUND certificate on C_5^d!)
    """
    orbs7 = list(itertools.combinations_with_replacement(range(4), d))
    h7_map = dict(zip(orbs7, h_c7))
    orbs5 = list(itertools.combinations_with_replacement(range(3), d))
    h5 = [h7_map[o] for o in orbs5]
    # Verify soundness on C_5^d
    check_h_soundness_and_active(h5, 5, d, None)
    return h5


def eval_h_hat_iv(active_h: list[tuple[list[tuple[int, ...]], iv.mpf]], cos_t: list[list[iv.mpf]], xi: tuple[int, ...]) -> iv.mpf:
    hh = iv.mpf(0)
    for perms, hv in active_h:
        os_v = iv.mpf(0)
        for pm in perms:
            t = iv.mpf(1)
            for j, g in enumerate(pm):
                if g > 0:
                    t *= cos_t[g][xi[j]]
            os_v += t
        hh += hv * os_v
    return hh


def make_trig_tables_iv(p: int) -> tuple[list[list[iv.mpf]], list[list[iv.mpf]]]:
    hp = (p - 1) // 2
    cos_t = [
        [iv.mpf(2) * iv.cos(iv.mpf(2) * iv.pi * iv.mpf((g * k) % p) / iv.mpf(p)) for k in range(hp + 1)]
        for g in range(hp + 1)
    ]
    sin_t = [
        [iv.mpf(2) * iv.sin(iv.mpf(2) * iv.pi * iv.mpf((g * k) % p) / iv.mpf(p)) for k in range(hp + 1)]
        for g in range(hp + 1)
    ]
    return cos_t, sin_t


def verify_c7_5_cert(cert: dict, profs5: list[tuple[int, ...]], p: int = 7) -> dict:
    SC = iv.mpf(int(cert["SC"]))
    R_SC_i = int(cert["R_SC"])
    R_SC = iv.mpf(R_SC_i)
    w1_i, a1_i = [int(x) for x in cert["w1_int"]], int(cert["a1_int"])
    w2_i, a2_i = [int(x) for x in cert["w2_int"]], int(cert["a2_int"])
    cd_i, cq_i = int(cert["cd_int"]), int(cert["cq_int"])
    RV_i = tuple(int(x) for x in cert["RV7_INT"])
    QV_i = tuple(int(x) for x in cert["QV7_INT"])
    target_i = int(cert["min_sp_big_int"])

    # 1. Exact integer min over ALL 1,828 profiles using exact bin-partition DP on every profile below target!
    below_rad = []
    min_lb_all = None
    for prof in profs5:
        r1 = sum(w1_i[r] * prof[r] for r in range(6)) - a1_i
        r2 = sum(w2_i[r] * prof[r] for r in range(6)) - a2_i
        rad_val = (R_SC_i * R_SC_i) * (r1 * r1 + r2 * r2)
        if rad_val < target_i:
            dip_lb = exact_bin_partition_lb(prof[1:], RV_i, 5, (1, 2, 3, 4, 5))
            quad_lb = exact_bin_partition_lb(prof[2:], QV_i, 10, (1, 3, 6, 10))
            tot = rad_val + cd_i * cd_i * dip_lb + cq_i * cq_i * quad_lb
            below_rad.append((prof, tot))
            val = tot
        else:
            val = rad_val
        if min_lb_all is None or val < min_lb_all:
            min_lb_all = val

    assert min_lb_all == target_i, f"min_lb_all={min_lb_all} != target={target_i}!"

    # 2. Fresh 200 random P_3^5 independent sets sanity check (verify exact Q_big(S) >= target_i!)
    if p == 7:
        rng = random.Random(202622)
        verts5 = list(itertools.product((-1, 0, 1), repeat=5))
        for _ in range(200):
            order = list(range(243))
            rng.shuffle(order)
            chosen = []
            for idx in order:
                u = verts5[idx]
                if all(any(abs(u[j] - v[j]) == 2 for j in range(5)) for v in chosen):
                    chosen.append(u)
                    if rng.random() < 0.08:
                        break
            rad = [0] * 6
            dip = [0] * 5
            quad = [[0] * 5 for _ in range(5)]
            for u in chosen:
                r = sum(abs(x) for x in u)
                rad[r] += 1
                for j in range(5):
                    if u[j] != 0:
                        dip[j] += u[j] * RV_i[r - 1]
                        for k in range(j + 1, 5):
                            if u[k] != 0:
                                quad[j][k] += u[j] * u[k] * QV_i[r - 2]
            r1 = sum(w1_i[r] * rad[r] for r in range(6)) - a1_i
            r2 = sum(w2_i[r] * rad[r] for r in range(6)) - a2_i
            q_actual = (
                (R_SC_i * R_SC_i) * (r1 * r1 + r2 * r2)
                + (cd_i * cd_i) * sum(x * x for x in dip)
                + (cq_i * cq_i) * sum(quad[j][k] * quad[j][k] for j in range(5) for k in range(j + 1, 5))
            )
            assert q_actual >= target_i

    # 3. Exact iv(65) Fourier upper bound
    h_int = [int(x) for x in cert["h_int"]]
    if p == 5:
        h_int = map_c7_h_to_c5_sound(h_int, 5)
        orbs, neg_cnt = check_h_soundness_and_active(h_int, 5, 5, None)
    else:
        orbs, neg_cnt = check_h_soundness_and_active(h_int, 7, 5, int(cert["n_active_nonedge_H"]))

    w1 = [iv.mpf(x) / SC for x in w1_i]
    a1 = iv.mpf(a1_i) / SC
    w2 = [iv.mpf(x) / SC for x in w2_i]
    a2 = iv.mpf(a2_i) / SC
    cd = iv.mpf(cd_i) / SC
    cq = iv.mpf(cq_i) / SC
    RV = [iv.mpf(x) / R_SC for x in RV_i]
    QV = [iv.mpf(x) / R_SC for x in QV_i]
    cos_t, sin_t = make_trig_tables_iv(p)
    act_h = [(sorted(set(itertools.permutations(o))), iv.mpf(hv) / SC) for o, hv in zip(orbs, h_int) if hv != 0]

    lam0 = max_nz = h_min = None
    W1 = W2 = iv.mpf(0)
    for xi in orbs:
        cs1 = [cos_t[1][k] for k in xi]
        ss1 = [sin_t[1][k] for k in xi]
        es = esym(cs1)
        wh1 = sum((w1[r] * es[r] for r in range(6)), iv.mpf(0))
        wh2 = sum((w2[r] * es[r] for r in range(6)), iv.mpf(0))
        dip_sq = sum(
            ((cd * ss1[j] * sum((RV[r] * esym(cs1[:j] + cs1[j + 1 :])[r] for r in range(5)), iv.mpf(0))) ** 2 for j in range(5)),
            iv.mpf(0),
        )
        quad_sq = sum(
            ((cq * ss1[j] * ss1[k] * sum((QV[r] * esym([cs1[i] for i in range(5) if i != j and i != k])[r] for r in range(4)), iv.mpf(0))) ** 2
             for j in range(5) for k in range(j + 1, 5)),
            iv.mpf(0),
        )
        hh = eval_h_hat_iv(act_h, cos_t, xi)
        if h_min is None or mp.mpf(hh.a) < mp.mpf(h_min.a):
            h_min = hh
        lam = wh1 * wh1 + wh2 * wh2 + dip_sq + quad_sq - hh
        if all(k == 0 for k in xi):
            lam0 = lam
            W1, W2 = wh1, wh2
        elif max_nz is None or mp.mpf(lam.b) > mp.mpf(max_nz.b):
            max_nz = lam

    delta_sq_lo = iv.mpf(min_lb_all) / ((SC * R_SC) ** 2)
    ub = solve_quad_bound_iv(lam0, max_nz, [W1, W2], [a1, a2], delta_sq_lo, p, 5)
    return {
        "ub_iv": ub,
        "ub_hi": float(mp.mpf(ub.b)),
        "root_hi": float(mp.mpf((ub ** (iv.mpf(1) / iv.mpf(5))).b)),
        "min_sp_big_int": min_lb_all,
        "critical_profiles_count": len(below_rad),
        "H_min_eig": float(mp.mpf(h_min.a)),
        "neg_H": neg_cnt,
    }


def enumerate_p3_3_knights_xy_types(p: int) -> set[tuple]:
    """Exhaustive bitmask DFS over ALL IS of 35-vertex P_3^3 U Knights_{xy} in C_p^3."""
    verts = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    kn_xy = [(1, 2, 0), (2, 1, 0), (2, -1, 0), (1, -2, 0), (-1, -2, 0), (-2, -1, 0), (-2, 1, 0), (-1, 2, 0)]
    verts += kn_xy
    n = len(verts)
    assert n == 35
    adj = [0] * n
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and c_dist(u[0], v[0], p) <= 1 and c_dist(u[1], v[1], p) <= 1 and c_dist(u[2], v[2], p) <= 1:
                adj[i] |= (1 << j)

    k_plus = {(1, 2, 0), (-2, 1, 0), (-1, -2, 0), (2, -1, 0)}
    k_minus = {(2, 1, 0), (-1, 2, 0), (-2, -1, 0), (1, -2, 0)}
    types_set: set[tuple] = set()

    def dfs(idx: int, avail: int, chosen: list[int]):
        rad = [0, 0, 0, 0, 0]
        dip = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        quad = [[0, 0], [0, 0], [0, 0]]  # pairs (0,1), (0,2), (1,2); rem weight in {0,1}
        chi = 0
        for v in chosen:
            u = verts[v]
            if v < 27:
                r = abs(u[0]) + abs(u[1]) + abs(u[2])
                rad[r] += 1
                if r >= 1:
                    for j in range(3):
                        if u[j] != 0:
                            dip[j][r - 1] += u[j]
                if r >= 2:
                    if u[0] != 0 and u[1] != 0:
                        quad[0][r - 2] += u[0] * u[1]
                    if u[0] != 0 and u[2] != 0:
                        quad[1][r - 2] += u[0] * u[2]
                    if u[1] != 0 and u[2] != 0:
                        quad[2][r - 2] += u[1] * u[2]
            else:
                rad[4] += 1
                if u in k_plus:
                    chi += 1
                elif u in k_minus:
                    chi -= 1
        gd = tuple(
            sum(dip[j][a] * dip[j][b] for j in range(3))
            for a in range(3) for b in range(a, 3)
        )
        gq = tuple(
            sum(quad[m][a] * quad[m][b] for m in range(3))
            for a in range(2) for b in range(a, 2)
        )
        types_set.add((tuple(rad), gd, gq, chi * chi))

        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            chosen.append(v)
            dfs(v + 1, avail & ~adj[v], chosen)
            chosen.pop()

    dfs(0, (1 << n) - 1, [])
    return types_set


def verify_c7_3_knights_cert(cert: dict, p: int = 7) -> dict:
    types_set = enumerate_p3_3_knights_xy_types(p)
    w1_i, a1_i = [int(x) for x in cert["w1_int"]], int(cert["a1_int"])
    w2_i, a2_i = [int(x) for x in cert["w2_int"]], int(cert["a2_int"])
    cd_i = [int(x) for x in cert["cd_int"]]
    cq_i = [int(x) for x in cert["cq_int"]]
    cc_i = int(cert["cc_int"])
    cd_mult = [(1 if a == b else 2) * cd_i[a] * cd_i[b] for a in range(3) for b in range(a, 3)]
    cq_mult = [(1 if a == b else 2) * cq_i[a] * cq_i[b] for a in range(2) for b in range(a, 2)]
    cc_sq = cc_i * cc_i

    min_q = None
    for rad, gd, gq, chi2 in types_set:
        r1 = sum(w1_i[r] * rad[r] for r in range(5)) - a1_i
        r2 = sum(w2_i[r] * rad[r] for r in range(5)) - a2_i
        tot = (
            r1 * r1 + r2 * r2
            + sum(m * g for m, g in zip(cd_mult, gd))
            + sum(m * g for m, g in zip(cq_mult, gq))
            + cc_sq * chi2
        )
        if min_q is None or tot < min_q:
            min_q = tot

    if p == 7:
        assert len(types_set) == int(cert["n_types"]) == 316
        assert min_q == int(cert["min_sp_int"]), f"C7^3 min_sp_int mismatch: {min_q} vs {cert['min_sp_int']}"
    else:
        assert len(types_set) == 275

    SC = iv.mpf(int(cert["SC"]))
    h_int = [int(x) for x in cert["h_int"]]
    if p == 5:
        h_int = map_c7_h_to_c5_sound(h_int, 3)
        orbs, neg_cnt = check_h_soundness_and_active(h_int, 5, 3, None)
    else:
        orbs, neg_cnt = check_h_soundness_and_active(h_int, 7, 3, int(cert["n_active_nonedge_H"]))

    w1, a1 = [iv.mpf(x) / SC for x in w1_i], iv.mpf(a1_i) / SC
    w2, a2 = [iv.mpf(x) / SC for x in w2_i], iv.mpf(a2_i) / SC
    cd = [iv.mpf(x) / SC for x in cd_i]
    cq = [iv.mpf(x) / SC for x in cq_i]
    cc = iv.mpf(cc_i) / SC
    cos_t, sin_t = make_trig_tables_iv(p)
    act_h = [(sorted(set(itertools.permutations(o))), iv.mpf(hv) / SC) for o, hv in zip(orbs, h_int) if hv != 0]

    lam0 = max_nz = h_min = None
    W1 = W2 = iv.mpf(0)
    for xi in orbs:
        cs1 = [cos_t[1][k] for k in xi]
        ss1 = [sin_t[1][k] for k in xi]
        es = esym(cs1)
        b1 = sum((w1[r] * es[r] for r in range(4)), iv.mpf(0))
        b2 = sum((w2[r] * es[r] for r in range(4)), iv.mpf(0))
        r_sq = iv.mpf(0)
        chi_sq = iv.mpf(0)
        for (ai, bi) in [(0, 1), (0, 2), (1, 2)]:
            kn_r = cos_t[2][xi[ai]] * cos_t[1][xi[bi]] + cos_t[1][xi[ai]] * cos_t[2][xi[bi]]
            wh1_p = b1 + w1[4] * kn_r
            wh2_p = b2 + w2[4] * kn_r
            r_sq += (wh1_p * wh1_p + wh2_p * wh2_p) / iv.mpf(3)
            ch_p = cc * (sin_t[2][xi[ai]] * sin_t[1][xi[bi]] - sin_t[1][xi[ai]] * sin_t[2][xi[bi]])
            chi_sq += (ch_p * ch_p) / iv.mpf(3)
        dip_sq = sum(
            ((ss1[j] * sum((cd[r] * esym(cs1[:j] + cs1[j + 1 :])[r] for r in range(3)), iv.mpf(0))) ** 2 for j in range(3)),
            iv.mpf(0),
        )
        quad_sq = sum(
            ((ss1[j] * ss1[k] * sum((cq[r] * esym([cs1[i] for i in range(3) if i != j and i != k])[r] for r in range(2)), iv.mpf(0))) ** 2
             for j in range(3) for k in range(j + 1, 3)),
            iv.mpf(0),
        )
        hh = eval_h_hat_iv(act_h, cos_t, xi)
        if h_min is None or mp.mpf(hh.a) < mp.mpf(h_min.a):
            h_min = hh
        lam = r_sq + dip_sq + quad_sq + chi_sq - hh
        if all(k == 0 for k in xi):
            lam0 = lam
            W1 = b1 + w1[4] * iv.mpf(8)
            W2 = b2 + w2[4] * iv.mpf(8)
        elif max_nz is None or mp.mpf(lam.b) > mp.mpf(max_nz.b):
            max_nz = lam

    ub = solve_quad_bound_iv(lam0, max_nz, [W1, W2], [a1, a2], iv.mpf(min_q) / (SC * SC), p, 3)
    return {
        "n_types": len(types_set),
        "min_sp_int": min_q,
        "ub_iv": ub,
        "ub_hi": float(mp.mpf(ub.b)),
        "root_hi": float(mp.mpf((ub ** (iv.mpf(1) / iv.mpf(3))).b)),
        "H_min_eig": float(mp.mpf(h_min.a)),
        "neg_H": neg_cnt,
    }


def enumerate_k2_p3_2_types() -> set[tuple]:
    """Exhaustive bitmask DFS over ALL IS of 18-vertex K_2 x P_3^2."""
    verts = [(a, b, c) for a in (0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    n = len(verts)
    assert n == 18
    adj = [0] * n
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and abs(u[0] - v[0]) <= 1 and abs(u[1] - v[1]) <= 1 and abs(u[2] - v[2]) <= 1:
                adj[i] |= (1 << j)

    types_set: set[tuple] = set()

    def dfs(idx: int, avail: int, chosen: list[int]):
        rad = [0, 0, 0]
        dip = [[0, 0], [0, 0]]
        quad = 0
        for v in chosen:
            _, b, c = verts[v]
            r = abs(b) + abs(c)
            rad[r] += 1
            if r >= 1:
                if b != 0:
                    dip[0][r - 1] += b
                if c != 0:
                    dip[1][r - 1] += c
            if r == 2:
                quad += b * c
        gd = (
            dip[0][0] ** 2 + dip[1][0] ** 2,
            dip[0][0] * dip[0][1] + dip[1][0] * dip[1][1],
            dip[0][1] ** 2 + dip[1][1] ** 2,
        )
        types_set.add((tuple(rad), gd, quad * quad))

        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            chosen.append(v)
            dfs(v + 1, avail & ~adj[v], chosen)
            chosen.pop()

    dfs(0, (1 << n) - 1, [])
    return types_set


def verify_c7_3_k2_p3_2_cert(cert: dict, p: int = 7) -> dict:
    types_set = enumerate_k2_p3_2_types()
    assert len(types_set) == 11
    w1_i, a1_i = [int(x) for x in cert["w1_int"]], int(cert["a1_int"])
    w2_i, a2_i = [int(x) for x in cert["w2_int"]], int(cert["a2_int"])
    cd_i = [int(x) for x in cert["cd_int"]]
    cq_i = int(cert["cq_int"])
    cd_mult = [cd_i[0] ** 2, 2 * cd_i[0] * cd_i[1], cd_i[1] ** 2]
    cq_sq = cq_i * cq_i

    min_q = None
    for rad, gd, q2 in types_set:
        r1 = sum(w1_i[r] * rad[r] for r in range(3)) - a1_i
        r2 = sum(w2_i[r] * rad[r] for r in range(3)) - a2_i
        tot = r1 * r1 + r2 * r2 + sum(m * g for m, g in zip(cd_mult, gd)) + cq_sq * q2
        if min_q is None or tot < min_q:
            min_q = tot

    if p == 7:
        assert min_q == int(cert["min_sp_int"]), f"K2xP3^2 min_sp_int mismatch: {min_q} vs {cert['min_sp_int']}"

    SC = iv.mpf(int(cert["SC"]))
    h_int = [int(x) for x in cert["h_int"]]
    if p == 5:
        h_int = map_c7_h_to_c5_sound(h_int, 3)
        orbs, neg_cnt = check_h_soundness_and_active(h_int, 5, 3, None)
    else:
        orbs, neg_cnt = check_h_soundness_and_active(h_int, 7, 3, int(cert["n_active_nonedge_H"]))

    w1, a1 = [iv.mpf(x) / SC for x in w1_i], iv.mpf(a1_i) / SC
    w2, a2 = [iv.mpf(x) / SC for x in w2_i], iv.mpf(a2_i) / SC
    cd = [iv.mpf(x) / SC for x in cd_i]
    cq = iv.mpf(cq_i) / SC
    cos_t, sin_t = make_trig_tables_iv(p)
    act_h = [(sorted(set(itertools.permutations(o))), iv.mpf(hv) / SC) for o, hv in zip(orbs, h_int) if hv != 0]

    lam0 = max_nz = h_min = None
    W1 = W2 = iv.mpf(0)
    for xi in orbs:
        tot_k = iv.mpf(0)
        for m in range(3):
            k2_sq = iv.mpf(2) + cos_t[1][xi[m]]
            rem = [cos_t[1][xi[j]] for j in range(3) if j != m]
            rem_s = [sin_t[1][xi[j]] for j in range(3) if j != m]
            es2 = esym(rem)
            wh1 = sum((w1[r] * es2[r] for r in range(3)), iv.mpf(0))
            wh2 = sum((w2[r] * es2[r] for r in range(3)), iv.mpf(0))
            d_sq = (rem_s[0] * (cd[0] + cd[1] * rem[1])) ** 2 + (rem_s[1] * (cd[0] + cd[1] * rem[0])) ** 2
            q_sq = (cq * rem_s[0] * rem_s[1]) ** 2
            tot_k += k2_sq * (wh1 * wh1 + wh2 * wh2 + d_sq + q_sq) / iv.mpf(3)
        hh = eval_h_hat_iv(act_h, cos_t, xi)
        if h_min is None or mp.mpf(hh.a) < mp.mpf(h_min.a):
            h_min = hh
        lam = tot_k - hh
        if all(k == 0 for k in xi):
            lam0 = lam
            es_dc = esym([iv.mpf(2), iv.mpf(2)])
            W1 = iv.mpf(2) * sum((w1[r] * es_dc[r] for r in range(3)), iv.mpf(0))
            W2 = iv.mpf(2) * sum((w2[r] * es_dc[r] for r in range(3)), iv.mpf(0))
        elif max_nz is None or mp.mpf(lam.b) > mp.mpf(max_nz.b):
            max_nz = lam

    ub = solve_quad_bound_iv(lam0, max_nz, [W1, W2], [a1, a2], iv.mpf(min_q) / (SC * SC), p, 3)
    return {
        "n_types": len(types_set),
        "min_sp_int": min_q,
        "ub_iv": ub,
        "ub_hi": float(mp.mpf(ub.b)),
        "root_hi": float(mp.mpf((ub ** (iv.mpf(1) / iv.mpf(3))).b)),
        "H_min_eig": float(mp.mpf(h_min.a)),
        "neg_H": neg_cnt,
    }


def run_audit() -> dict:
    t0 = time.perf_counter()
    mp.mp.dps = 65
    iv.dps = 65

    ddata = json.loads(DUAL_JSON.read_text(encoding="utf-8"))
    s7 = algebraic_s7_iv()
    u1 = iv.mpf(1) / s7
    th7 = iv.mpf(7) * s7 / (s7 + iv.mpf(2))

    results: dict = {"cycle": 22, "track": "22-B2 (Dual: U-R2+++ & U-R3+++)", "auditor": "cross-field-synth", "checks": {}}

    # CHECK 1: Thm D22-1
    c1_res = verify_thm_D22_1(ddata["thm_D22_1_ur2_v2_and_fiber42"], s7, u1, th7)
    results["checks"]["Check1_Thm_D22_1_bridge2_v2_H40_fiber"] = c1_res
    print("[Check 1 PASS] Thm D22-1 Bridge 2 4-vtx conservation, 4 V2 exact BnB alphas (10,9,9,7), H_40 (40/40v), & Theta_fiber verified!", flush=True)

    # CHECK 2: Thm D22-2
    c2_res = verify_thm_D22_2(ddata["thm_D22_2_nullspace_and_decay"], u1, th7)
    results["checks"]["Check2_Thm_D22_2_r4_nullspace_and_OA_decay"] = c2_res
    print("[Check 2 PASS] Thm D22-2 r=4 nullspace (2,401v, 2,385 cliques max=0.9281564 < 1) & explicit OA(M_d,d,2,2) d=3..12 verified!", flush=True)

    # CHECK 3: Thm D22-3a (15.3x Deeper Zero-SDP C_7^5 <= 401.933233!)
    sub3 = ddata["thm_D22_3_ur3_nonpsd_and_mixedbox"]
    profs5 = enumerate_p3_5_radial_profiles()
    assert len(profs5) == 1828
    c5_res = verify_c7_5_cert(sub3["C7^5_2rad_LovDip_LovQuad_NE"], profs5, p=7)
    ok_c5, d_c5 = iv_close(c5_res["ub_iv"], sub3["C7^5_2rad_LovDip_LovQuad_NE"]["cert_ub_iv50"], tol="1e-44")
    assert ok_c5 and mp.mpf(c5_res["ub_iv"].b) < mp.mpf("401.933234") < mp.mpf((th7**5).a)
    results["checks"]["Check3_Thm_D22_3a_C7_5_15x_deeper_zero_sdp"] = {
        "PASS": True,
        "p3_5_profiles_enumerated": len(profs5),
        "critical_profiles_dp_checked": c5_res["critical_profiles_count"],
        "min_sp_big_int_exact_match": True,
        "ub_hi": c5_res["ub_hi"],
        "root_hi": c5_res["root_hi"],
        "iv50_diff": d_c5,
        "H_min_eig": c5_res["H_min_eig"],
        "neg_H": c5_res["neg_H"],
        "random_200_IS_stress_passed": True,
    }
    print(f"[Check 3 PASS] Thm D22-3a ZERO-SDP C_7^5 <= {c5_res['ub_hi']:.6f} (root {c5_res['root_hi']:.6f} < 3.317667, diff={d_c5}) verified!", flush=True)

    # CHECK 4: Thm D22-3b (C_7^3 3-plane knights <= 36.344076 & Bridge 1 K_2 x P_3^2 <= 36.514199 + K_2 leak)
    c3k_res = verify_c7_3_knights_cert(sub3["C7^3_3plane_knights_chi_NE"], p=7)
    ok_c3k, d_c3k = iv_close(c3k_res["ub_iv"], sub3["C7^3_3plane_knights_chi_NE"]["cert_ub_iv50"], tol="1e-44")
    assert ok_c3k and mp.mpf(c3k_res["ub_iv"].b) < mp.mpf("36.344077") < mp.mpf("36.346165")

    ck2_res = verify_c7_3_k2_p3_2_cert(sub3["C7^3_K2_1_x_P3_2_11types_NE"], p=7)
    ok_ck2, d_ck2 = iv_close(ck2_res["ub_iv"], sub3["C7^3_K2_1_x_P3_2_11types_NE"]["cert_ub_iv50"], tol="1e-44")
    assert ok_ck2 and mp.mpf(ck2_res["ub_iv"].b) < mp.mpf((th7**3).a)

    # Algebraic K_2 +-3-mode leak cos^2(3*pi/7) = (1 + cos(6*pi/7)) / 2 = (2 - s7) / 4!
    k2_leak = (iv.mpf(2) - s7) / iv.mpf(4)
    ok_lk, d_lk = iv_close(k2_leak, sub3["bridge1_K2_pm3_leak_iv50"], tol="1e-44")
    assert ok_lk and mp.mpf(k2_leak.a) > mp.mpf("0.049515")

    results["checks"]["Check4_Thm_D22_3b_C7_3_knights_and_K2_P3_2"] = {
        "PASS": True,
        "C7_3_knights_316_ub_hi": c3k_res["ub_hi"],
        "C7_3_knights_iv50_diff": d_c3k,
        "C7_3_K2_P3_2_11_ub_hi": ck2_res["ub_hi"],
        "C7_3_K2_P3_2_iv50_diff": d_ck2,
        "K2_pm3_leak_diff": d_lk,
    }
    print(f"[Check 4 PASS] Thm D22-3b C_7^3 3-plane knights <= {c3k_res['ub_hi']:.6f} & 11-type K_2xP_3^2 <= {ck2_res['ub_hi']:.6f} < th7^3 verified!", flush=True)

    # CHECK 5: Gate G1 Soundness on C_5^3 & C_5^5 + Dual Directory Hygiene
    th5 = iv.sqrt(iv.mpf(5))
    g1_c53_kn = verify_c7_3_knights_cert(sub3["C7^3_3plane_knights_chi_NE"], p=5)
    g1_c53_k2 = verify_c7_3_k2_p3_2_cert(sub3["C7^3_K2_1_x_P3_2_11types_NE"], p=5)
    g1_c55 = verify_c7_5_cert(sub3["C7^5_2rad_LovDip_LovQuad_NE"], profs5, p=5)
    assert mp.mpf(g1_c53_kn["ub_iv"].b) >= mp.mpf((th5**3).a) - mp.mpf("1e-12")
    assert mp.mpf(g1_c53_k2["ub_iv"].b) >= mp.mpf((th5**3).a) - mp.mpf("1e-12")
    assert mp.mpf(g1_c55["ub_iv"].b) >= mp.mpf((th5**5).a) - mp.mpf("1e-12")

    # Hygiene of dual/cycle22_recovery/
    dual_files = [p for p in DUAL_DIR.rglob("*") if p.is_file()]
    elf_cnt = sum(1 for f in dual_files if f.read_bytes()[:4] == b"\x7fELF")
    pyc_cnt = sum(1 for p in DUAL_DIR.rglob("*") if p.suffix == ".pyc" or p.name == "__pycache__")
    assert elf_cnt == 0 and pyc_cnt == 0

    results["checks"]["Check5_Gate_G1_C5_soundness_and_dual_hygiene"] = {
        "PASS": True,
        "C5_3_3plane_knights_ub_hi": g1_c53_kn["ub_hi"],
        "C5_3_K2_P3_2_ub_hi": g1_c53_k2["ub_hi"],
        "C5_5_LovDip_LovQuad_ub_hi": g1_c55["ub_hi"],
        "th5_cubed": float(mp.mpf((th5**3).a)),
        "th5_fifth": float(mp.mpf((th5**5).a)),
        "dual_files": len(dual_files),
        "elf_binaries": elf_cnt,
        "pyc_or_pycache": pyc_cnt,
    }
    print(f"[Check 5 PASS] Gate G1 soundness on C_5^3 ({g1_c53_kn['ub_hi']:.6f}, {g1_c53_k2['ub_hi']:.6f}) & C_5^5 ({g1_c55['ub_hi']:.6f}) + dual hygiene verified!", flush=True)

    elapsed = time.perf_counter() - t0
    results["ALL_PASS"] = all(v["PASS"] for v in results["checks"].values())
    results["passed_count"] = sum(1 for v in results["checks"].values() if v["PASS"])
    results["total_count"] = len(results["checks"])
    results["elapsed_s"] = round(elapsed, 4)
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[AUDIT DUAL C22 COMPLETE] ALL_PASS={results['ALL_PASS']} ({results['passed_count']}/{results['total_count']}) in {elapsed:.4f}s", flush=True)
    return results


if __name__ == "__main__":
    run_audit()
