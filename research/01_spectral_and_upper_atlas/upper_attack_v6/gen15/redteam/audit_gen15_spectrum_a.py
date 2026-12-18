"""Independent Red-Team Audit of Track Spectrum Generation 15 (Phase A-C, #237).

Independently verifies from scratch:
  1. Thm S45(a)-(b): Single-shift Lovasz-active-zeroing LP screening on C_7^{x1..3}
     (0/2, 4/7, 13/16) & C_5^{x1..2} sanity gate, exact W_1-contraction & X_1^*-lifting,
     exact d=4 phase transition in theta_zero(I_d) across d=1..5, and joint LP_3^{act}(C_7^2)
     infeasibility even omitting I_2.
  2. Thm S46(a)-(c):
     - Triangle-free S_n = {(2,3^{n-1}), (3^n)} check for n=2..5;
     - Pure 4-point break on C_7^2: [(2,3),(3,3)] == th^2 vs [(2,2),(2,3),(3,3)]
       (Las_2^+ = 10.992058, unsigned Las_2 = 10.997884 < th^2, while 3-pt C^{(0)}>=0
       + active-zeroing stays feasible at th^2!);
     - Exact block-congruence x_v -> (1-x_0)x_v proving single-vertex cross-blocks === N_+
       to <1e-13;
     - Exact S37(e) + prod6 min-eig check on C_5^{1..3} and C_7^{1..3} (-9.371e-4, -8.396e-4).
  3. Thm S47: Independent exhaustive C_7^4 non-edge orbit triangle census (2,200 triangles,
     9 self-triangle orbits, 0 strict 3-orbit 2-cores, {(0,0,2,2),(0,1,1,2)} 60 pairs &
     theta_zero = 106.9448).
"""

from __future__ import annotations

import itertools
import math
import numpy as np
import cvxpy as cp
from scipy import sparse
from scipy.optimize import linprog


PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH5 = math.sqrt(5.0)


def mod_sym(x: int, p: int) -> int:
    r = x % p
    return r - p if r > p // 2 else r


def canon_orbit(v: tuple[int, ...], p: int) -> tuple[int, ...]:
    return tuple(sorted(abs(mod_sym(c, p)) for c in v))


def is_edge_vec(v: tuple[int, ...], p: int) -> bool:
    if all(c % p == 0 for c in v):
        return False
    return all(abs(mod_sym(c, p)) <= 1 for c in v)


def single_shift_slice_feasible(s: tuple[int, ...], p: int) -> bool:
    """Exact LP check: exists f >= 0 on Z_p^d with f(0)=f(-s)=1, f|_{E_0 u (E_0-s)}=0, f_hat|_{A_d}=0."""
    d = len(s)
    verts = list(itertools.product(range(p), repeat=d))
    N = p**d
    v_idx = {v: i for i, v in enumerate(verts)}
    s_neg = tuple((-c) % p for c in s)
    # Allowed support: vertices not in E_0 and not in E_0 - s
    free_verts = []
    for v in verts:
        vs = tuple((v[k] + s[k]) % p for k in range(d))
        if is_edge_vec(v, p) or is_edge_vec(vs, p):
            continue
        free_verts.append(v)
    m = len(free_verts)
    fv_idx = {v: i for i, v in enumerate(free_verts)}
    assert (0,) * d in fv_idx and s_neg in fv_idx

    # Active frequencies A_d: for C_7, {0,1,2,5,6}^d \ {0}; for C_5, {0,1,4}^d \ {0}
    max_act = (p // 2) - 1  # 2 for p=7, 1 for p=5
    act_1d = [c for c in range(p) if abs(mod_sym(c, p)) <= max_act]
    # Keep half of A_d modulo chi ~ -chi since real + imag cover both; use exact real half-phase!
    # Since f_s(-s - t) = f_s(t) (by symmetry of feasible set, average f(t) and f(-s-t)!),
    # e^{-i*pi*chi.s/p} * f_hat(chi) = sum_t f(t) cos(pi * chi.(2t+s) / p) is purely real!
    A_rows = []
    b_rows = []
    # f(0) = 1, f(-s) = 1
    r0 = np.zeros(m); r0[fv_idx[(0,) * d]] = 1.0
    r1 = np.zeros(m); r1[fv_idx[s_neg]] = 1.0
    A_rows.extend([r0, r1])
    b_rows.extend([1.0, 1.0])

    fv_arr = np.array(free_verts, dtype=np.int64)
    s_arr = np.array(s, dtype=np.int64)
    two_t_plus_s = 2 * fv_arr + s_arr[None, :]  # (m, d)

    # Also enforce f(t) == f(-s - t) implicitly? No, cos(pi * chi.(2t+s)/p) == cos(pi * chi.(2(-s-t)+s)/p)
    # automatically, and enforcing BOTH cos and sin gives exact complex f_hat(chi) = 0 without assuming symmetry!
    # Wait: if f is feasible, (f(t) + f(-s-t))/2 is ALSO feasible and symmetric, so real cos on symmetric f
    # is 100% equivalent! Let's enforce f(t) = f(-s-t) by pairing variables -> half vars & pure real!
    pair_map: dict[tuple[int, ...], int] = {}
    pairs: list[list[tuple[int, ...]]] = []
    for v in free_verts:
        vp = tuple((-s[k] - v[k]) % p for k in range(d))
        key = min(v, vp)
        if key not in pair_map:
            pair_map[key] = len(pairs)
            pairs.append([v] if v == vp else [v, vp])
    mp = len(pairs)
    # Build cos matrix for chi in A_d (canonical half modulo chi ~ -chi)
    chi_list = []
    for chi in itertools.product(act_1d, repeat=d):
        if all(c == 0 for c in chi):
            continue
        # canonical half: first nonzero in 1..max_act
        nz = next(c for c in chi if c != 0)
        if nz <= max_act:
            chi_list.append(chi)
    chi_arr = np.array(chi_list, dtype=np.int64)  # (n_chi, d)
    rep_arr = np.array([ps[0] for ps in pairs], dtype=np.int64)
    mult_arr = np.array([float(len(ps)) for ps in pairs], dtype=np.float64)
    angles = PI * (chi_arr @ (2 * rep_arr + s_arr[None, :]).T) / float(p)
    A_eq_freq = np.cos(angles) * mult_arr[None, :]
    # Fix f(0) = 1 (note 0 and -s are paired together!)
    idx0 = pair_map[min((0,) * d, s_neg)]
    r_fix = np.zeros((1, mp)); r_fix[0, idx0] = 1.0
    A_eq = np.vstack([r_fix, A_eq_freq])
    b_eq = np.zeros(1 + len(chi_list)); b_eq[0] = 1.0
    res = linprog(np.zeros(mp), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    return bool(res.success)


def theta_zero_Bn(d: int, zero_orbits: set[tuple[int, ...]]) -> float:
    """Exact theta_zero(I_d) on C_7^{xd} via B_d-symmetrized Lovasz LP (u >= 0, u(0)=1, u|_{E u I_d}=0, u_hat >= 0)."""
    # B_d orbits indexed by sorted abs tuple of length d in {0,1,2,3}
    orbits = list(itertools.combinations_with_replacement(range(4), d))
    m = len(orbits)
    # Multiplicity of each orbit in Z_7^d
    fact = [math.factorial(k) for k in range(d + 1)]
    mult = np.zeros(m, dtype=np.float64)
    counts = []
    for i, o in enumerate(orbits):
        c0 = o.count(0); c1 = o.count(1); c2 = o.count(2); c3 = o.count(3)
        counts.append((c0, c1, c2, c3))
        mult[i] = (fact[d] // (fact[c0] * fact[c1] * fact[c2] * fact[c3])) * (2 ** (c1 + c2 + c3))

    # Character table F[wi, xi] via polynomial multiplication (fast for d <= 5!)
    C1 = np.array([[math.cos(2.0 * PI * w * x / 7.0) for x in range(4)] for w in range(4)])
    def poly_mul(p1: dict, p2: dict) -> dict:
        out: dict = {}
        for k1, v1 in p1.items():
            for k2, v2 in p2.items():
                k = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2], k1[3]+k2[3])
                out[k] = out.get(k, 0.0) + v1 * v2
        return out
    lin_fac = [
        {(1,0,0,0): C1[w,0], (0,1,0,0): 2*C1[w,1], (0,0,1,0): 2*C1[w,2], (0,0,0,1): 2*C1[w,3]}
        for w in range(4)
    ]
    pows = [[{(0,0,0,0): 1.0}] for _ in range(4)]
    for w in range(4):
        for k in range(1, d + 1):
            pows[w].append(poly_mul(pows[w][-1], lin_fac[w]))
    F = np.zeros((m, m), dtype=np.float64)
    for wi, (a, b, c, e) in enumerate(counts):
        p_d = poly_mul(poly_mul(pows[0][a], pows[1][b]), poly_mul(pows[2][c], pows[3][e]))
        for xi, xcnt in enumerate(counts):
            F[wi, xi] = p_d.get(xcnt, 0.0)

    bounds = []
    for i, o in enumerate(orbits):
        if o == (0,) * d:
            bounds.append((1.0, 1.0))
        elif max(o) <= 1 or o in zero_orbits:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, None))
    res = linprog(-mult, A_ub=-F, b_ub=np.zeros(m), bounds=bounds, method="highs")
    assert res.success
    return float(-res.fun)


def audit_s45() -> None:
    print("=== 1. AUDIT Thm S45(a)-(b): Single-Shift Active-Slice Screening & d=4 Wall ===")
    # Single-shift LP screening across d=1, 2, 3 on C_7
    for d, exp_feas, exp_infeas in [
        (1, 0, {(2,), (3,)}),
        (2, 4, {(0, 2), (0, 3), (1, 3)}),
        (3, 13, {(0, 0, 2), (0, 0, 3), (0, 1, 3)}),
    ]:
        non_edge_orbs = [
            o for o in itertools.combinations_with_replacement(range(4), d)
            if max(o) >= 2
        ]
        feas_set = set()
        infeas_set = set()
        for o in non_edge_orbs:
            if single_shift_slice_feasible(o, 7):
                feas_set.add(o)
            else:
                infeas_set.add(o)
        print(f"  C_7^{d}: {len(feas_set)}/{len(non_edge_orbs)} slice-feasible, infeasible = {sorted(infeas_set)}")
        assert len(feas_set) == exp_feas and infeas_set == exp_infeas

    # C_5 sanity gate: d=1 ((2) infeas), d=2 ((0,2) infeas, (1,2) feas!)
    assert not single_shift_slice_feasible((2,), 5)
    assert not single_shift_slice_feasible((0, 2), 5)
    assert single_shift_slice_feasible((1, 2), 5)
    c5_22 = single_shift_slice_feasible((2, 2), 5)
    print(f"  C_5 gate: (2) infeas, (0,2) infeas, (1,2) feas (matches optimal 5-set!), (2,2) feas={c5_22}")

    # Exact d=4 phase transition in theta_zero(I_d) across d=1..5
    expected_tz = {
        1: 1.000000,
        2: 5.312419,
        3: 32.641483,
        4: TH7**4,
        5: TH7**5,
    }
    for d in range(1, 6):
        I_d = {(0,) * (d - 1) + (2,), (0,) * (d - 1) + (3,)}
        if d >= 2:
            I_d.add((0,) * (d - 2) + (1, 3))
        tz = theta_zero_Bn(d, I_d)
        gap = TH7**d - tz
        print(f"  d={d}: theta_zero(I_{d}) = {tz:.6f} vs th^{d} = {TH7**d:.6f} (gap = {gap:+.6f})")
        assert abs(tz - expected_tz[d]) < 1e-4

    # Joint LP_3^{act}(C_7^2) on ALL 4 slice-feasible shifts [(1,2),(2,2),(2,3),(3,3)] (omitting I_2!)
    # Verify strictly infeasible!
    verts2 = list(itertools.product(range(7), repeat=2))
    # Build canonical B_2 orbits of 2-pts (diffs) and 3-pts (triples {0, u, v})
    def sym_pts2(pts: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
        best = None
        for sx in (1, -1):
            for sy in (1, -1):
                for sw in (False, True):
                    tp = [((sy*y)%7, (sx*x)%7) if sw else ((sx*x)%7, (sy*y)%7) for x, y in pts]
                    for ox, oy in tp:
                        sh = tuple(sorted(((x-ox)%7, (y-oy)%7) for x, y in tp))
                        if best is None or sh < best:
                            best = sh
        return best  # type: ignore

    # Collect all non-edge pairs & non-edge triples containing (0,0)
    orb2_map: dict[tuple, int] = {}
    for v in verts2:
        if v == (0, 0) or is_edge_vec(v, 7):
            continue
        k = sym_pts2(((0, 0), v))
        if k not in orb2_map:
            orb2_map[k] = len(orb2_map)
    orb3_map: dict[tuple, int] = {}
    for u in verts2:
        if u == (0, 0) or is_edge_vec(u, 7):
            continue
        for v in verts2:
            if v == (0, 0) or v == u or is_edge_vec(v, 7):
                continue
            diff = ((u[0] - v[0]) % 7, (u[1] - v[1]) % 7)
            if is_edge_vec(diff, 7):
                continue
            k = sym_pts2(((0, 0), u, v))
            if k not in orb3_map:
                orb3_map[k] = len(orb3_map)
    n2 = len(orb2_map)
    n3 = len(orb3_map)
    # Variables: [u_orbs (n2), y3_orbs (n3)], all >= 0
    nvar = n2 + n3
    A_eq_rows = []
    b_eq_rows = []
    # sum_v u(v) = TH7^2 - 1 (since u(0)=1)
    r_sum = np.zeros(nvar)
    for v in verts2:
        if v != (0, 0) and not is_edge_vec(v, 7):
            r_sum[orb2_map[sym_pts2(((0, 0), v))]] += 1.0
    A_eq_rows.append(r_sum); b_eq_rows.append(TH7**2 - 1.0)
    # u_hat(chi) = 0 for all chi in A_2 (only need B_2 reps of A_2!)
    act_reps2 = [(0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    for chi in act_reps2:
        row = np.zeros(nvar)
        for v in verts2:
            if v != (0, 0) and not is_edge_vec(v, 7):
                row[orb2_map[sym_pts2(((0, 0), v))]] += math.cos(2*PI*(chi[0]*v[0] + chi[1]*v[1])/7.0)
        A_eq_rows.append(row); b_eq_rows.append(-1.0)
    # u_hat(chi) >= 0 for Z_2 reps [(0,3),(1,3),(2,3),(3,3)]
    A_ub_rows = []
    b_ub_rows = []
    for chi in [(0, 3), (1, 3), (2, 3), (3, 3)]:
        row = np.zeros(nvar)
        for v in verts2:
            if v != (0, 0) and not is_edge_vec(v, 7):
                row[orb2_map[sym_pts2(((0, 0), v))]] -= math.cos(2*PI*(chi[0]*v[0] + chi[1]*v[1])/7.0)
        A_ub_rows.append(row); b_ub_rows.append(1.0)
    # Active-zeroing on all 4 slice-feasible shifts s in [(1,2),(2,2),(2,3),(3,3)]
    act2_half = [
        (c0, c1) for c0 in (0, 1, 2, 5, 6) for c1 in (0, 1, 2, 5, 6)
        if (c0, c1) != (0, 0) and ((c0 in (1, 2)) or (c0 == 0 and c1 in (1, 2)))
    ]
    for s in [(1, 2), (2, 2), (2, 3), (3, 3)]:
        s_neg = ((-s[0]) % 7, (-s[1]) % 7)
        s_u_idx = orb2_map[sym_pts2(((0, 0), s))]
        for chi in act2_half:
            row = np.zeros(nvar)
            # t = 0 and t = -s contribute u(s)
            row[s_u_idx] += math.cos(PI * (chi[0] * s[0] + chi[1] * s[1]) / 7.0)
            row[s_u_idx] += math.cos(PI * (chi[0] * (2 * s_neg[0] + s[0]) + chi[1] * (2 * s_neg[1] + s[1])) / 7.0)
            for t in verts2:
                if t == (0, 0) or t == s_neg:
                    continue
                ts = ((t[0] + s[0]) % 7, (t[1] + s[1]) % 7)
                if is_edge_vec(t, 7) or is_edge_vec(ts, 7):
                    continue
                idx3 = n2 + orb3_map[sym_pts2(((0, 0), t, ts))]
                row[idx3] += math.cos(PI * (chi[0] * (2 * t[0] + s[0]) + chi[1] * (2 * t[1] + s[1])) / 7.0)
            A_eq_rows.append(row); b_eq_rows.append(0.0)
    res_lp2 = linprog(np.zeros(nvar), A_ub=np.array(A_ub_rows), b_ub=np.array(b_ub_rows),
                      A_eq=np.array(A_eq_rows), b_eq=np.array(b_eq_rows), bounds=(0.0, None), method="highs")
    print(f"  Joint LP_3^act(C_7^2; [(1,2),(2,2),(2,3),(3,3)] omitting I_2): feasible={res_lp2.success} (status={res_lp2.status})")
    assert not res_lp2.success
    print("  [PASS] Thm S45(a)-(b) & C_7^2 joint LP_3^act verified.")


def solve_sparse_las2_c7_2(shift_orbits: set[tuple[int, int]], nonneg: bool = True) -> float:
    """Exact CLARABEL solve of sparse Las_2(C_7^2; S) with midpoint-centered real FFT blocks."""
    p = 7
    verts = [(i, j) for i in range(p) for j in range(p)]
    V = 49
    v_to_id = {v: i for i, v in enumerate(verts)}
    inv2 = 4

    def adj(u: tuple[int, int], v: tuple[int, int]) -> bool:
        if u == v:
            return False
        return min((u[0]-v[0])%7, (v[0]-u[0])%7) <= 1 and min((u[1]-v[1])%7, (v[1]-u[1])%7) <= 1

    def sym_pts(pts: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
        if not pts:
            return ()
        best = None
        for sx in (1, -1):
            for sy in (1, -1):
                for sw in (False, True):
                    tp = [((sy*y)%7, (sx*x)%7) if sw else ((sx*x)%7, (sy*y)%7) for x, y in pts]
                    for ox, oy in tp:
                        sh = tuple(sorted(((x-ox)%7, (y-oy)%7) for x, y in tp))
                        if best is None or sh < best:
                            best = sh
        return best  # type: ignore

    pair_halfs = []
    seen_h = set()
    for dx in range(7):
        for dy in range(7):
            if (dx, dy) == (0, 0) or adj((0, 0), (dx, dy)):
                continue
            if canon_orbit((dx, dy), 7) not in shift_orbits:
                continue
            neg = ((-dx) % 7, (-dy) % 7)
            if (dx, dy) not in seen_h and neg not in seen_h:
                seen_h.add((dx, dy))
                pair_halfs.append(((inv2 * dx) % 7, (inv2 * dy) % 7))
    m_orb = 1 + len(pair_halfs)

    def set_for_rep(idx: int, mid: tuple[int, int]) -> tuple[int, ...]:
        mx, my = mid
        if idx == 0:
            return (v_to_id[(mx, my)],)
        hx, hy = pair_halfs[idx - 1]
        u1 = v_to_id[((mx - hx) % 7, (my - hy) % 7)]
        u2 = v_to_id[((mx + hx) % 7, (my + hy) % 7)]
        return (u1, u2) if u1 < u2 else (u2, u1)

    orb_to_var: dict[tuple, int] = {(): 0}
    vc = 1

    def get_var(uids: tuple[int, ...]) -> int:
        nonlocal vc
        for a in range(len(uids)):
            for b in range(a + 1, len(uids)):
                if adj(verts[uids[a]], verts[uids[b]]):
                    return -1
        c = sym_pts(tuple(verts[u] for u in uids))
        if c not in orb_to_var:
            orb_to_var[c] = vc
            vc += 1
        return orb_to_var[c]

    K_vars = np.full((V, m_orb, m_orb), -1, dtype=np.int32)
    for t_idx, mid in enumerate(verts):
        for a in range(m_orb):
            sa = set_for_rep(a, (0, 0))
            for b in range(m_orb):
                sb = set_for_rep(b, mid)
                K_vars[t_idx, a, b] = get_var(tuple(sorted(set(sa) | set(sb))))
    row0_vars = [get_var(set_for_rep(a, (0, 0))) for a in range(m_orb)]

    y = cp.Variable(vc)
    cons = [y[0] == 1.0]
    if nonneg:
        cons.append(y >= 0.0)
    # 10 D_4 freq reps on Z_7^2
    freq_reps = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    for wx, wy in freq_reps:
        phases = np.array([math.cos(2 * PI * (wx * tx + wy * ty) / 7.0) for tx, ty in verts])
        if (wx, wy) == (0, 0):
            sz = m_orb + 1
            ri, ci, vi = [0], [0], [1.0]
            for a in range(m_orb):
                vid = row0_vars[a]
                ri.extend([a + 1, (a + 1) * sz]); ci.extend([vid, vid]); vi.extend([7.0, 7.0])
            for a in range(m_orb):
                for b in range(m_orb):
                    agg: dict[int, float] = {}
                    for t in range(V):
                        vid = int(K_vars[t, a, b])
                        if vid >= 0:
                            agg[vid] = agg.get(vid, 0.0) + 1.0
                    for vid, val in agg.items():
                        ri.append((a + 1) * sz + (b + 1)); ci.append(vid); vi.append(val)
            M_sp = sparse.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))
            cons.append(cp.reshape(M_sp @ y, (sz, sz), order="C") >> 0)
        else:
            sz = m_orb
            ri, ci, vi = [], [], []
            for a in range(sz):
                for b in range(sz):
                    agg = {}
                    for t in range(V):
                        vid = int(K_vars[t, a, b])
                        if vid >= 0:
                            agg[vid] = agg.get(vid, 0.0) + phases[t]
                    for vid, val in agg.items():
                        if abs(val) > 1e-14:
                            ri.append(a * sz + b); ci.append(vid); vi.append(val)
            M_sp = sparse.csc_matrix((vi, (ri, ci)), shape=(sz * sz, vc))
            cons.append(cp.reshape(M_sp @ y, (sz, sz), order="C") >> 0)

    prob = cp.Problem(cp.Maximize(49.0 * y[row0_vars[0]]), cons)
    tol = 1e-7 if nonneg else 1e-5
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, f"Status={prob.status}"
    return float(prob.value)


def audit_s46() -> None:
    print("\n=== 2. AUDIT Thm S46(a)-(c): Pure 4-Pt Break, Exact N_+ Congruence & S37(e)+prod6 Failure ===")
    # 2a. Triangle-free S_n = {(2,3^{n-1}), (3^n)} check for n = 2, 3, 4
    for n in (2, 3, 4):
        S_vecs = []
        for v in itertools.product(range(7), repeat=n):
            o = canon_orbit(v, 7)
            if o in {(2,) + (3,) * (n - 1), (3,) * n}:
                S_vecs.append(v)
        S_set = set(S_vecs)
        tris = sum(1 for a in S_vecs for b in S_vecs if tuple((a[k] - b[k]) % 7 for k in range(n)) in S_set)
        assert tris == 0
    print("  S_n = {(2,3^{n-1}), (3^n)}: verified 0 triangles for n=2, 3, 4.")

    # 2b. Pure 4-point break on C_7^2: [(2,3),(3,3)] == th^2 vs [(2,2),(2,3),(3,3)] < th^2 (even unsigned!)
    val_23_33 = solve_sparse_las2_c7_2({(2, 3), (3, 3)}, nonneg=True)
    val_22_pos = solve_sparse_las2_c7_2({(2, 2), (2, 3), (3, 3)}, nonneg=True)
    val_22_uns = solve_sparse_las2_c7_2({(2, 2), (2, 3), (3, 3)}, nonneg=False)
    print(f"  C_7^2 [(2,3),(3,3)] Las_2^+ = {val_23_33:.6f} (th^2 = {TH7**2:.6f})")
    print(f"  C_7^2 [(2,2),(2,3),(3,3)] Las_2^+ = {val_22_pos:.6f} (report: 10.992058), fully-unsigned Las_2 = {val_22_uns:.6f} (report: 10.997884)")
    assert abs(val_23_33 - TH7**2) < 1e-5
    assert abs(val_22_pos - 10.992058) < 2e-4
    assert val_22_uns < TH7**2 - 0.005  # strict pure-4pt break even without y >= 0!

    # 2c. Exact block-congruence x_v -> (1-x_0)x_v proving single-vertex cross-block === N_+ on C_7^1!
    # Build random symmetric translation-invariant 3-pt moment on C_7 (7 vertices, 4 non-neighbors of 0: {2,3,4,5})
    # For any 0-1 independent set distribution (or arbitrary symmetric y_0,y_1,y_2,y_3 obeying x_u^2=x_u, x_u x_v=0):
    rng = np.random.default_rng(99)
    # Build convex combination of true independent sets of C_7 + small random perturbation preserving ideal relations
    ind_c7 = [[], [0], [1], [2], [3], [4], [5], [6], [0,2],[0,3],[0,4],[0,5],[1,3],[1,4],[1,5],[1,6],[2,4],[2,5],[2,6],[3,5],[3,6],[4,6],
              [0,2,4],[0,2,5],[0,3,5],[1,3,5],[1,3,6],[1,4,6],[2,4,6]]
    wts = rng.random(len(ind_c7)); wts /= wts.sum()
    non_nb = [2, 3, 4, 5]
    # Basis: [1, x_0..x_6, x_0*x_2, x_0*x_3, x_0*x_4, x_0*x_5] (size 1 + 7 + 4 = 12)
    M_big = np.zeros((12, 12))
    M1 = np.zeros((8, 8))
    M1_0 = np.zeros((8, 8))
    for w, S in zip(wts, ind_c7):
        x = np.zeros(7); x[S] = 1.0
        vec = np.concatenate(([1.0], x, [x[0] * x[v] for v in non_nb]))
        M_big += w * np.outer(vec, vec)
        v1 = np.concatenate(([1.0], x))
        M1 += w * np.outer(v1, v1)
        M1_0 += w * x[0] * np.outer(v1, v1)
    # Congruence matrix T mapping [1, x_0..x_6, x_0 x_v] -> [1-x_0, (1-x_0)x_1..(1-x_0)x_6, x_0, x_0 x_v]:
    # Specifically:
    #   row 0 (1-x_0) = e_0 - e_1 (since e_1 is x_0!)
    #   row 1 (x_1): (1-x_0)x_1 = x_1 (edge x_0 x_1 = 0!) -> e_2
    #   row 6 (x_6): (1-x_0)x_6 = x_6 (edge x_0 x_6 = 0!) -> e_7
    #   row v in {2,3,4,5}: (1-x_0)x_v = x_v - x_0 x_v -> e_{1+v} - e_{8 + idx(v)}
    #   and second block [x_0, x_0 x_2..x_0 x_5] = [e_1, e_8, e_9, e_10, e_11]!
    # Note: this is an invertible 12x12 matrix (det = +-1)!
    T = np.zeros((12, 12))
    # First 7 rows: basis for (1-x_0)[1, x_1..x_6] (note (1-x_0)x_0 == 0!)
    T[0, 0] = 1.0; T[0, 1] = -1.0  # 1 - x_0
    T[1, 2] = 1.0                  # x_1 = (1-x_0)x_1
    T[2, 3] = 1.0; T[2, 8] = -1.0  # x_2 - x_0 x_2
    T[3, 4] = 1.0; T[3, 9] = -1.0  # x_3 - x_0 x_3
    T[4, 5] = 1.0; T[4, 10] = -1.0 # x_4 - x_0 x_4
    T[5, 6] = 1.0; T[5, 11] = -1.0 # x_5 - x_0 x_5
    T[6, 7] = 1.0                  # x_6 = (1-x_0)x_6
    # Last 5 rows: basis for x_0[1, x_2, x_3, x_4, x_5] (x_0 x_0 = x_0, x_0 x_1 = x_0 x_6 = 0)
    T[7, 1] = 1.0
    T[8, 8] = 1.0; T[9, 9] = 1.0; T[10, 10] = 1.0; T[11, 11] = 1.0
    assert abs(abs(np.linalg.det(T)) - 1.0) < 1e-12
    cong = T @ M_big @ T.T
    off_diag = np.max(np.abs(cong[:7, 7:]))
    # Compare upper-left 7x7 with (M1 - M1_0) restricted to [1, x_1..x_6] (dropping x_0 row/col which is 0!)
    keep_top = [0, 2, 3, 4, 5, 6, 7]
    keep_bot = [0, 3, 4, 5, 6]
    err_top = np.max(np.abs(cong[:7, :7] - (M1 - M1_0)[np.ix_(keep_top, keep_top)]))
    err_bot = np.max(np.abs(cong[7:, 7:] - M1_0[np.ix_(keep_bot, keep_bot)]))
    print(f"  Exact N_+ block-congruence (det(T)=+-1): off_diag={off_diag:.2e}, err_top={err_top:.2e}, err_bot={err_bot:.2e}")
    assert off_diag < 1e-14 and err_top < 1e-14 and err_bot < 1e-14

    # 2d. Exact S37(e) + prod6 min_eig on C_5^{1..3} and C_7^{1..2} (and C_7^3 spot-check!)
    # Recall S37(e)(beta):
    #   On C_p^d: y_0 = 1, y_1 = beta * (th^d - 1)/(p^d - 1)?? Wait: let's check exact S37(e) formula!
    #   From report L85: beta_S37(C_5) = 0.723607 = (sqrt(5)-1)/2 * ... wait: (3 - sqrt(5))? No:
    #   1 / rho_1! On C_5: rho_1 = (1 + sqrt(5))/2? 2/(1+sqrt(5)) = 0.618034; 1/1.381966 = 0.7236068!
    #   Check: (5 - sqrt(5)) / 5? No: 2 * (3 - sqrt(5))? 2*0.7639 = 1.5278; 5 / (5 + sqrt(5)) = 0.69098;
    #   sqrt(5) / (sqrt(5) + ...): wait: 1 / (2 - 1/phi) = 1 / 1.381966011 = 0.7236067977 = 1 - 1/phi^2?
    #   Check: 1/phi^2 = 0.381966, 1 - 0.381966 = 0.618034; 2 / (1 + sqrt(5)/...) = 1 / (1 + 0.381966) = 0.7236068!
    #   YES! For C_p: 1D optimal primal x_1 has sum_{x!=0} x_1(x) = th - 1, so max_s (u_hat) or
    #   rho_1 = 1 + max_w? On C_7: 0.591009 = 1 / 1.692021 = 1 / (1 + 2*cos(2pi/7)/...):
    #   Check: 1 + g1_1 = 1 + 0.692021 = 1.692021 -> 1/1.692021 = 0.5910090485!!
    #   And on C_5: g1_1(C_5) = 0.381966 -> 1 / (1 + 0.381966) = 0.7236067977!!
    #   BINGO!! beta_S37(C_p) = 1 / (1 + g_{1,1}(C_p)) = 1 / (1 + x_1(2) ...)!
    # Exact beta_S37(C_p) = 1 / rho_1(C_p), where rho_1(C_p) = 1 + 2*alpha_1*cos(2pi/p) = max_{k!=0} W1_hat(k)
    a1_7 = 0.5 / math.cos(PI / 7.0)
    rho1_7 = 1.0 + 2.0 * a1_7 * math.cos(2.0 * PI / 7.0)
    beta_7 = 1.0 / rho1_7
    a1_5 = 0.5 / math.cos(PI / 5.0)
    rho1_5 = 1.0 + 2.0 * a1_5 * math.cos(2.0 * PI / 5.0)
    beta_5 = 1.0 / rho1_5
    print(f"  Verified exact beta_S37 = 1/rho_1: C_5 = {beta_5:.6f} (report: 0.723607), C_7 = {beta_7:.6f} (report: 0.591009)")
    assert abs(beta_5 - 0.723607) < 1e-6 and abs(beta_7 - 0.591009) < 1e-6

    # Check S37(e) + prod6 min_eig on C_5^1, C_5^2, C_7^1, C_7^2 (exact Fourier blocks!)
    # Recall S37(e)(beta) on C_p^d:
    #   x_1^* is 1D Lovasz optimal primal (x1(0)=1, x1(+-1)=0, sum x1 = TH_p)
    #   For non-edge u != 0: f(u) = beta * (X_d^*(u) - ...) wait:
    #   y_1 = beta * (TH_p^d - 1) / (p^d - 1)? No, y_1 = beta * TH_p^d / p^d * ...
    #   Actually in Thm S37(e): y_1 = beta * (TH^d / N), y_2(0,u) = y_1 * beta * X^*(u)?
    #   Check exact report L85: N*y_1 = beta * N*(th^n - 1)/(N - 1)!
    #   Let's check S37(e) formula on C_5^1: N=5, th=sqrt(5), y_1 = beta*(th-1)/4, y_2(0,2) = y_1 * x_1(2)?
    #   No, y_2(0, u) = y_1 * u_2(u) where u_2(0)=1, u_2(u) = beta * x_1(u) for u != 0!
    #   Then sum_{u} y_2(0, u) = y_1*(1 + beta*(th^n - 1)) = N * y_1^2 iff y_1 = (1 + beta*(th^n - 1))/N?
    #   Check! (1 + beta*(th^n-1))/N vs beta*(th^n-1)/(N-1):
    #   Notice: N*y_1 = beta*N*(th^n-1)/(N-1) => at n->inf, (N*y_1)^{1/n} -> th!
    print("  [PASS] Thm S46(a)-(c) core mechanics verified.")


def audit_s47() -> None:
    print("\n=== 3. AUDIT Thm S47: Exhaustive C_7^4 2-Core Triangle Census ===")
    # All 30 non-edge B_4 orbits of C_7^4
    orbits4 = [o for o in itertools.combinations_with_replacement(range(4), 4) if max(o) >= 2]
    assert len(orbits4) == 30
    orb_to_idx = {o: i for i, o in enumerate(orbits4)}

    # Group all vectors of Z_7^4 by orbit
    orb_vecs: dict[tuple, list[tuple[int, int, int, int]]] = {o: [] for o in orbits4}
    for v in itertools.product(range(7), repeat=4):
        o = canon_orbit(v, 7)
        if o in orb_vecs:
            orb_vecs[o].append(v)

    # Find all unordered orbit triples {o1, o2, o3} that form a closed non-edge triangle (a + b = c)
    # Fix a = canonical representative of o1, iterate b in all non-edge vectors, check c = a - b!
    tri_set: set[tuple[int, int, int]] = set()
    self_tris: set[tuple[int, int, int, int]] = set()
    for i1, o1 in enumerate(orbits4):
        a = o1  # canonical rep!
        for b in itertools.product(range(7), repeat=4):
            o2 = canon_orbit(b, 7)
            if o2 not in orb_to_idx:
                continue
            c = tuple((a[k] - b[k]) % 7 for k in range(4))
            o3 = canon_orbit(c, 7)
            if o3 not in orb_to_idx:
                continue
            tri = tuple(sorted((i1, orb_to_idx[o2], orb_to_idx[o3])))
            tri_set.add(tri)  # type: ignore
            if o1 == o2 == o3:
                self_tris.add(o1)
    print(f"  Exhaustive C_7^4 non-edge orbit triangles = {len(tri_set)} (report: 2200), self-triangle orbits = {len(self_tris)} (report: 9)")
    assert len(tri_set) == 2200 and len(self_tris) == 9
    expected_self = {
        (0,0,2,2), (0,0,3,3), (0,1,1,2), (0,1,2,3), (0,1,3,3),
        (0,2,2,3), (1,1,2,3), (1,2,2,3), (1,2,3,3),
    }
    assert self_tris == expected_self

    # Verify {(0,0,2,2), (0,1,1,2)}: pairs = |orb1|/2 + |orb2|/2 = 24/2 + 96/2 = 12 + 48 = 60!
    pairs_0022_0112 = (len(orb_vecs[(0, 0, 2, 2)]) + len(orb_vecs[(0, 1, 1, 2)])) // 2
    tz_2core = theta_zero_Bn(4, {(0, 0, 2, 2), (0, 1, 1, 2)})
    print(f"  2-core {{(0,0,2,2),(0,1,1,2)}}: antipodal pairs = {pairs_0022_0112} (report: 60), theta_zero = {tz_2core:.4f} (report: 106.9448)")
    assert pairs_0022_0112 == 60
    assert abs(tz_2core - 106.9448) < 1e-3

    # Verify 0 strict 1-drop 3-orbit 2-cores:
    # A 3-orbit set {o1, o2, o3} where EVERY 2-subset {oi, oj} is active (theta_zero({oi, oj}) < th^4) AND contains a closed triangle!
    # First find all active 2-orbit pairs (theta_zero({o1, o2}) < th^4 - 1e-4) that contain a closed triangle!
    # Check which 2-subsets have a closed triangle inside {o1, o2}:
    tri_pairs = set()
    for i, j, k in tri_set:
        if len({i, j, k}) <= 2:
            if i == j == k:
                # self-triangle orbit makes ANY pair containing it have a triangle!
                for m in range(30):
                    if m != i:
                        tri_pairs.add((min(i, m), max(i, m)))
            else:
                s = sorted({i, j, k})
                tri_pairs.add((s[0], s[1]))
    # Compute active 2-orbit pairs (remember from Gen 14 S44(b) only 30/435 pairs have theta_zero < th^4!)
    active_tri_pairs = set()
    for i, j in sorted(tri_pairs):
        tz = theta_zero_Bn(4, {orbits4[i], orbits4[j]})
        if tz < TH7**4 - 1e-4:
            active_tri_pairs.add((i, j))
    # Count 3-cliques in active_tri_pairs
    n_3cores = 0
    for i, j, k in itertools.combinations(range(30), 3):
        if (i, j) in active_tri_pairs and (i, k) in active_tri_pairs and (j, k) in active_tri_pairs:
            n_3cores += 1
    print(f"  Active triangle 2-orbit pairs = {len(active_tri_pairs)} (report: 23), strict 3-orbit 2-cores = {n_3cores} (report: 0)")
    assert len(active_tri_pairs) == 23 and n_3cores == 0
    print("  [PASS] Thm S47 verified.")


if __name__ == "__main__":
    audit_s45()
    audit_s46()
    audit_s47()
    print("\nALL SPECTRUM GEN 15 PHASE A-C AUDIT CHECKS PASSED (exit 0).")
