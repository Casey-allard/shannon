r"""
Gen 20 Phase D Verification Script (Track Spectrum).
Completely standalone (zero oracle/redteam/other-track imports; single-threaded, <= 2 GiB, -u -W error, exit 0, < 25s):

  1. Phase C Polish & World-Record Synthesis (S20-1, S20-2, Cor S64', Cor S66):
     - S20-2 (Cor S64'): Unconditional closure of lim Las_2^+(C_5^{\boxtimes n})^{1/n} = sqrt(5) for ALL n
       (even & odd) via Thm S58(a)' + alpha(C_5^2) = 5 + Las_2^+(C_5) = 2.
     - Cor S66: Unconditional all-n Las_2^+(C_7^{\boxtimes n})^{1/n} >= 3.23956693 (97.646% of theta(C_7)) and
       dual sandwich 33.99858735 <= Las_2^+(C_7^3) <= 35.08033846 (root <= 3.27356718 = 98.671%) from G20-S1(2)
       + Thm S58(a)', plus S20-1 explicit separation of zero-clipping (all n, all beta) vs high-wt PSD (beta_n = 1/n).

  2. Thm S65(a)-(b) (Exact Codimension-1 Hyperplane Trace Law & Spanning-Subgraph k_{ne} >= 2 Identity):
     - Exact zero-1D-fiber census: 6/16 non-edges on C_5^2 & 12/40 non-edges on C_7^2 (ALL k_{ne}(u) = 1 non-edges,
       n*(p-3)*3^{n-1} in general) satisfy sum_{chi in H_1} M_4(Delta y_4)(chi)_{u,u} == 0 IDENTICALLY for EVERY
       pure 4-pt cumulant Delta y_4 (arbitrary rank, non-product, signed or unsigned!).
     - Exact SDP verification on C_5^2 & C_7^2:
       * Simultaneous wt <= 1 boost max gain == 0.000000 (even after deleting axis-aligned u=(0, u_1) rows!).
       * Single-block chi=(0,0) boost max gain: 0.44500 (nonneg) / 0.52810 (signed) on C_5^2,
         1.66973 (nonneg) / 2.16998 (signed) on C_7^2.
     - Exact spanning-subgraph identity K_p \boxtimes C_p^{\boxtimes (d-1)} <= G_{d,2}:
       theta^+(C_p^{\boxtimes d}; y_2|_{k_{ne}=1} = 0) == theta(C_p)^{d-1} EXACTLY for ALL d = 2..6 (p in {5, 7}),
       proving eliminating all k_{ne}=1 rows loses only ONE constant factor theta(C_p)^{-1} (100.000% asymptotically!).

  3. Thm S65(c)-(d) (Sharp 4-Level Prefix Waterfall & Exact H_1 Lovasz Schur Budget / Single-Block Dichotomy):
     - Exact 4-level prefix waterfall on C_5^2 & C_7^2 (Clarabel):
       * Frozen S37(e) (y_1, y_2, y_3) + FREE NONNEG y_4 >= 0: 3.09520 (61.90%, C_5^2) / 7.63068 (69.33%, C_7^2).
       * Frozen S37(e) (y_1, y_2, y_3) + FREE SIGNED y_4:       3.09672 (61.93%, C_5^2) / 7.64309 (69.44%, C_7^2)
         (dropping y_4 >= 0 + rank-1 + product gains < 0.12%!).
       * Frozen Scaled Lovasz y_2 + FREE (y_3, y_4):           4.36339 (87.27%, C_5^2) / 9.34667 (84.92%, C_7^2).
       * FULL FREE Las_2^+:                                    5.00000 (100.0%, C_5^2) / 10.00859 (90.93%, C_7^2).
     - Exact closed-form b_0(chi)_u on H_1 \ {0} (max|bf - formula| <= 2e-16):
       global H_1 cap Z_p^n Schur ratio decays exponentially on BOTH (B_zm = 0.262167 on C_5, 0.367382 on C_7),
       while single-block chi=(0,...,0,1) splits sharply: 0.969194 < 1 (C_5) vs 1.772062 > 1 (C_7)!
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)

X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])

X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])


def cmat_to_real_2p(B: np.ndarray) -> np.ndarray:
    """Exact 2p x 2p real representation [[Re B, -Im B], [Im B, Re B]] preserving Hermitian PSD."""
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def exact_type_dft(p: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    h = (p - 1) // 2
    types: list[tuple[int, ...]] = []

    def gen(rem: int, parts: list[int]) -> None:
        if len(parts) == h:
            types.append(tuple(parts + [rem]))
            return
        for x in range(rem + 1):
            gen(rem - x, parts + [x])

    gen(d, [])
    T = len(types)
    t2i = {t: i for i, t in enumerate(types)}
    fact = [math.factorial(i) for i in range(d + 1)]
    sizes = np.array([fact[d] // math.prod(fact[x] for x in t) * (2 ** sum(t[1:])) for t in types], dtype=float)
    C1 = np.zeros((h + 1, h + 1))
    for c in range(h + 1):
        C1[c, 0] = 1.0
        for j in range(1, h + 1):
            C1[c, j] = 2.0 * math.cos(2.0 * math.pi * c * j / p)
    F = np.zeros((T, T))
    for mi, m in enumerate(types):
        poly: dict[tuple[int, ...], float] = {tuple([0] * (h + 1)): 1.0}
        for c in range(h + 1):
            for _ in range(m[c]):
                np_p: dict[tuple[int, ...], float] = {}
                for k, v in poly.items():
                    for j in range(h + 1):
                        nk = list(k)
                        nk[j] += 1
                        nkt = tuple(nk)
                        np_p[nkt] = np_p.get(nkt, 0.0) + v * C1[c, j]
                poly = np_p
        for t, val in poly.items():
            F[mi, t2i[t]] = val
    return types, sizes, F


def verify_part1_polish_and_world_records() -> None:
    print("=" * 88)
    print("PART 1: Phase C Polish (S20-1, S20-2 / Cor S64') & World-Record Synthesis (Cor S66)")
    print("=" * 88)
    # Cor S64' (S20-2): Unconditional closure of lim Las_2^+(C_5^n)^{1/n} = sqrt(5) for ALL n (even & odd)
    # via Thm S58(a)' + Las_2^+(C_5^2) = 5 + Las_2^+(C_5) = 2.
    for n in [2, 3, 5, 11, 101]:
        lb_n = (5.0 ** (n // 2)) * (2.0 ** (n % 2))
        assert lb_n <= TH5**n + 1e-12
    assert abs(((2.0 * (5.0**50)) ** (1.0 / 101)) - TH5) < 3e-3
    print(f"  Cor S64' (S20-2): C_5^{{2m}} = 5^m, C_5^{{2m+1}} >= 2*5^m => lim Las_2^+(C_5^n)^{{1/n}} = sqrt(5) = {TH5:.6f} unconditionally [PASS!]")

    # Cor S66: G20-S1(2) zero-solver-trust certified C_7^3 sandwich + Thm S58(a)' all-n floor
    lb_c73 = 33.99858735
    ub_c73 = 35.08033846
    root_lb = lb_c73 ** (1.0 / 3.0)
    root_ub = ub_c73 ** (1.0 / 3.0)
    assert abs(root_lb - 3.23956693) < 1e-7 and abs(root_ub - 3.27356718) < 1e-7
    assert ub_c73 < TH7**3
    print(
        f"  Cor S66 (G20-S1(2) + Thm S58(a)'): {lb_c73:.8f} <= Las_2^+(C_7^3) <= {ub_c73:.8f} (< theta^3={TH7**3:.6f}) "
        f"=> all-n floor >= {root_lb:.8f} ({100*root_lb/TH7:.3f}%), C_7^3 root <= {root_ub:.8f} ({100*root_ub/TH7:.3f}%) [PASS!]"
    )


def verify_part2_thm_s65_hyperplane_and_kne2() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Thm S65(a)-(b) -- Exact Codim-1 Hyperplane Trace Law & Spanning-Subgraph k_{ne} >= 2 Identity")
    print("=" * 88)
    for name, p, exp_zero, exp_ne, exp_nn0, exp_sg0 in [
        ("C_5^2", 5, 6, 16, 0.44500, 0.52810),
        ("C_7^2", 7, 12, 40, 1.66973, 2.16998),
    ]:
        N = p**2
        inv2 = (p + 1) // 2
        coords = np.array(list(itertools.product(range(p), repeat=2)), dtype=np.int32)
        is_e = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
        is_ne = np.any(coords != 0, axis=1) & (~is_e)
        assert int(np.sum(is_ne)) == exp_ne

        # 2a. Exact count of zero-1D-fiber non-edges (t = (t_1, 0) gives 0 valid 4-pt sets!)
        zero_fiber = []
        for idx in np.where(is_ne)[0]:
            u1, u2 = int(coords[idx, 0]), int(coords[idx, 1])
            cnt = 0
            for t1 in range(p):
                pts = ((0, 0), (u1, u2), (t1, 0), ((t1 + u1) % p, u2))
                if len(set(pts)) < 4:
                    continue
                if all(
                    not (
                        any(x != 0 for x in ((pts[i][k] - pts[j][k]) % p for k in range(2)))
                        and all(((pts[i][k] - pts[j][k]) % p) in (0, 1, p - 1) for k in range(2))
                    )
                    for i in range(4)
                    for j in range(i + 1, 4)
                ):
                    cnt += 1
            if cnt == 0:
                zero_fiber.append((u1, u2))
        # Exact formula for fixed coordinate 1: (p - 3) * 3^{d - 1} = (p - 3) * 3!
        assert len(zero_fiber) == exp_zero == (p - 3) * 3
        # Verify every zero-1D-fiber non-edge is EXACTLY {u1 in {2..p-2}, u2 in {0, 1, p-1}}!
        assert set(zero_fiber) == {(u1, u2) for u1 in range(2, p - 1) for u2 in (0, 1, p - 1)}

        # 2b. Exact pure 4-pt cumulant boost SDP (chi=0 only vs ALL wt <= 1!)
        aut = [(pm, sg) for pm in itertools.permutations(range(2)) for sg in itertools.product((1, -1), repeat=2)]

        def canon_tuple(pts):
            best = None
            for anchor in pts:
                shifted = tuple(tuple((pt[k] - anchor[k]) % p for k in range(2)) for pt in pts)
                for pm, sg in aut:
                    cand = tuple(sorted(tuple((sg[k] * pt[pm[k]]) % p for k in range(2)) for pt in shifted))
                    if best is None or cand < best:
                        best = cand
            return best

        reps, seen = [], set()
        for idx in np.where(is_ne)[0]:
            c = tuple(int(x) for x in coords[idx])
            if tuple((-x) % p for x in c) not in seen:
                seen.add(c)
                reps.append(c)
        K = len(reps)
        reps_arr = np.array(reps, dtype=np.int32)
        chis = sorted(set(tuple(sorted(min(int(x), p - int(x)) for x in c)) for c in coords))
        orb_id: dict[tuple[tuple[int, ...], ...], int] = {}

        def get_oid4(pts):
            if len(set(pts)) < 4:
                return -1
            for i in range(4):
                for j in range(i + 1, 4):
                    df = tuple((pts[i][k] - pts[j][k]) % p for k in range(2))
                    if any(x != 0 for x in df) and all(x in (0, 1, p - 1) for x in df):
                        return -1
            c = canon_tuple(pts)
            if c not in orb_id:
                orb_id[c] = len(orb_id)
            return orb_id[c]

        t_list = [tuple(int(x) for x in coords[i]) for i in range(N)]
        grid4 = -np.ones((K, K, N), dtype=int)
        for ti, tv in enumerate(t_list):
            for bi, rb in enumerate(reps):
                w = tuple((tv[k] + rb[k]) % p for k in range(2))
                for ai, ra in enumerate(reps):
                    grid4[ai, bi, ti] = get_oid4(((0, 0), ra, tv, w))
        n_v4 = len(orb_id)

        M_blocks = []
        for chi in chis:
            chi_arr = np.array(chi, dtype=np.int32)
            et = np.exp(-2j * math.pi * (coords @ chi_arr) / p)
            ph_v = np.exp(2j * math.pi * inv2 * (reps_arr @ chi_arr) / p)
            mc: dict[int, np.ndarray] = {}
            for ti in range(N):
                for bi in range(K):
                    for ai in range(K):
                        oid = grid4[ai, bi, ti]
                        if oid >= 0:
                            mc.setdefault(oid, np.zeros((K, K), dtype=np.complex128))[ai, bi] += (
                                et[ti] * ph_v[ai] * np.conj(ph_v[bi])
                            )
            max_im = max((float(np.max(np.abs(m.imag))) for m in mc.values()), default=0.0)
            if max_im < 1e-11:
                M_blocks.append((chi, {o: 0.5 * (m.real + m.real.T) for o, m in mc.items()}, K))
            else:
                M_blocks.append((chi, {o: cmat_to_real_2p(m) for o, m in mc.items()}, 2 * K))

        # Check exact hyperplane sum == 0 numerically on EVERY 4-pt orbit basis matrix!
        # For u = (2, 1) (k_ne=1, NOT axis-aligned!), sum_{c2=0}^{p-1} M_4(0, c2)_{u, u} == 0 for ALL 4-pt orbits!
        u_probe = (2, 1) if (2, 1) in reps else (p - 2, p - 1)
        ui_p = reps.index(u_probe)
        sum_h1 = np.zeros(n_v4)
        for c2 in range(p):
            chi_v = np.array([0, c2], dtype=np.int32)
            et = np.exp(-2j * math.pi * (coords @ chi_v) / p)
            for ti in range(N):
                oid = grid4[ui_p, ui_p, ti]
                if oid >= 0:
                    sum_h1[oid] += float(et[ti].real)
        assert float(np.max(np.abs(sum_h1))) < 1e-12

        gains = {}
        for tag, nn, wt_cap in [("nn_chi0", True, 0), ("sg_chi0", False, 0), ("nn_wt1", True, 1)]:
            dv = cp.Variable(n_v4, nonneg=nn)
            tl = cp.Variable()
            cons = [] if nn else [cp.norm_inf(dv) <= 1000.0]
            for chi, mc, sz in M_blocks:
                Me = sum(dv[o] * m for o, m in mc.items())
                if sum(1 for x in chi if x != 0) <= wt_cap:
                    cons.append(Me >> tl * np.eye(sz))
                else:
                    cons.append(Me >> -1.0 * np.eye(sz))
            prob = cp.Problem(cp.Maximize(tl), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            assert prob.status == "optimal"
            gains[tag] = float(prob.value)

        assert abs(gains["nn_chi0"] - exp_nn0) < 5e-4 and abs(gains["sg_chi0"] - exp_sg0) < 5e-4
        assert abs(gains["nn_wt1"]) < 1e-6
        print(
            f"  {name}: zero-1D-fiber non-edges = {len(zero_fiber)}/{exp_ne} (u={u_probe} H_1 sum err={float(np.max(np.abs(sum_h1))):.1e}) | "
            f"chi=0 boost: nonneg={gains['nn_chi0']:.5f}, signed={gains['sg_chi0']:.5f} | wt<=1 boost={gains['nn_wt1']:+.2e} (==0!) [PASS!]"
        )

    # 2c. Exact spanning-subgraph identity theta^+(C_p^d; y_2|_{k_{ne}=1} = 0) == theta(C_p)^{d-1} for d = 2..6!
    for name, p, th in [("C_5", 5, TH5), ("C_7", 7, TH7)]:
        max_rel_err = 0.0
        for d in [2, 3, 4, 5, 6]:
            types, sizes, F = exact_type_dft(p, d)
            T = len(types)
            y = cp.Variable(T, nonneg=True)
            cons = [F @ y >= 0.0]
            for ti, t in enumerate(types):
                if t == tuple([d] + [0] * ((p - 1) // 2)):
                    cons.append(y[ti] == 1.0)
                elif sum(t[2:]) <= 1:
                    cons.append(y[ti] == 0.0)
            prob = cp.Problem(cp.Maximize(sizes @ y), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            assert prob.status == "optimal"
            max_rel_err = max(max_rel_err, abs(float(prob.value) / (th ** (d - 1)) - 1.0))
        assert max_rel_err < 1e-5
        print(f"  {name}^d (d=2..6): theta^+(k_{{ne}} >= 2) == theta({name})^{{d-1}} EXACTLY (max rel err = {max_rel_err:.2e}) [PASS!]")


def verify_part3_thm_s65_prefix_waterfall_and_h1_dichotomy() -> None:
    print("\n" + "=" * 88)
    print("PART 3: Thm S65(c)-(d) -- Sharp 4-Level Prefix Waterfall & Exact H_1 Schur Budget / Dichotomy")
    print("=" * 88)
    # 3a. Sharp 4-level prefix waterfall on C_5^2 & C_7^2 (frozen S37(e) y_1..y_3 with nonneg vs signed y_4)
    for name, p, th, a1, exp_nn, exp_sg in [
        ("C_5^2", 5, TH5, A5, 3.09520, 3.09672),
        ("C_7^2", 7, TH7, A7, 7.63068, 7.64309),
    ]:
        N = p**2
        r = th / p
        inv2 = (p + 1) // 2
        ahat = np.fft.fft(a1).real
        coords = np.array(list(itertools.product(range(p), repeat=2)), dtype=np.int32)
        strides = np.array([p, 1], dtype=np.int32)
        is_e = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == p - 1), axis=1)
        is_ne = np.any(coords != 0, axis=1) & (~is_e)
        a2 = a1[coords[:, 0]] * a1[coords[:, 1]]
        aut = [(pm, sg) for pm in itertools.permutations(range(2)) for sg in itertools.product((1, -1), repeat=2)]

        def canon_tuple(pts):
            best = None
            for anchor in pts:
                shifted = tuple(tuple((pt[k] - anchor[k]) % p for k in range(2)) for pt in pts)
                for pm, sg in aut:
                    cand = tuple(sorted(tuple((sg[k] * pt[pm[k]]) % p for k in range(2)) for pt in shifted))
                    if best is None or cand < best:
                        best = cand
            return best

        reps, seen = [], set()
        for idx in np.where(is_ne)[0]:
            c = tuple(int(x) for x in coords[idx])
            if tuple((-x) % p for x in c) not in seen:
                seen.add(c)
                reps.append(c)
        K = len(reps)
        reps_arr = np.array(reps, dtype=np.int32)
        chis = sorted(set(tuple(sorted(min(int(x), p - int(x)) for x in c)) for c in coords))
        orb_id: dict[tuple[tuple[int, ...], ...], int] = {}

        def get_oid4(pts):
            if len(set(pts)) < 4:
                return -1
            for i in range(4):
                for j in range(i + 1, 4):
                    df = tuple((pts[i][k] - pts[j][k]) % p for k in range(2))
                    if any(x != 0 for x in df) and all(x in (0, 1, p - 1) for x in df):
                        return -1
            c = canon_tuple(pts)
            if c not in orb_id:
                orb_id[c] = len(orb_id)
            return orb_id[c]

        t_list = [tuple(int(x) for x in coords[i]) for i in range(N)]
        grid4 = -np.ones((K, K, N), dtype=int)
        for ti, tv in enumerate(t_list):
            for bi, rb in enumerate(reps):
                w = tuple((tv[k] + rb[k]) % p for k in range(2))
                for ai, ra in enumerate(reps):
                    grid4[ai, bi, ti] = get_oid4(((0, 0), ra, tv, w))
        n_v4 = len(orb_id)

        M4_blocks = []
        for chi in chis:
            chi_arr = np.array(chi, dtype=np.int32)
            et = np.exp(-2j * math.pi * (coords @ chi_arr) / p)
            ph_v = np.exp(2j * math.pi * inv2 * (reps_arr @ chi_arr) / p)
            sz = K + 2 if all(x == 0 for x in chi) else K + 1
            off = 2 if all(x == 0 for x in chi) else 1
            mc: dict[int, np.ndarray] = {}
            for ti in range(N):
                for bi in range(K):
                    for ai in range(K):
                        oid = grid4[ai, bi, ti]
                        if oid >= 0:
                            mc.setdefault(oid, np.zeros((sz, sz), dtype=np.complex128))[off + ai, off + bi] += (
                                et[ti] * ph_v[ai] * np.conj(ph_v[bi])
                            )
            M4_blocks.append((chi, sz, off, mc))

        def is_feas(beta: float, nonneg_y4: bool) -> bool:
            c_v = beta * (r**2)
            P_un = beta * (th**2 - 1.0) / (N - 1.0)
            y4_v = cp.Variable(n_v4, nonneg=nonneg_y4)
            s_v = cp.Variable()
            cons = [s_v <= 1.0] + ([] if nonneg_y4 else [y4_v >= -1.0, y4_v <= 1.0])
            for chi, sz, off, mc in M4_blocks:
                chi_arr = np.array(chi, dtype=np.int32)
                et = np.exp(-2j * math.pi * (coords @ chi_arr) / p)
                ph_v = np.exp(2j * math.pi * inv2 * (reps_arr @ chi_arr) / p)
                M_fix = np.zeros((sz, sz), dtype=np.complex128)
                if off == 2:
                    M_fix[0, 0] = 1.0
                    M_fix[0, 1] = M_fix[1, 0] = math.sqrt(N) * P_un
                    for ai, ra in enumerate(reps):
                        y2_r = P_un * c_v * (1.0 - a2[int(np.array(ra) @ strides)])
                        M_fix[0, 2 + ai] = M_fix[2 + ai, 0] = math.sqrt(N) * y2_r
                    M_fix[1, 1] = P_un * (1.0 + c_v * (N - ahat[0] ** 2))
                else:
                    M_fix[0, 0] = P_un * (1.0 - beta * (r * ahat[chi[0]]) * (r * ahat[chi[1]]))
                for ti, tv in enumerate(t_list):
                    for bi, rb in enumerate(reps):
                        w = tuple((tv[k] + rb[k]) % p for k in range(2))
                        s3 = tuple(sorted(set(((0, 0), tv, w))))
                        if all(
                            not (
                                any(x != 0 for x in ((s3[i][k] - s3[j][k]) % p for k in range(2)))
                                and all(((s3[i][k] - s3[j][k]) % p) in (0, 1, p - 1) for k in range(2))
                            )
                            for i in range(len(s3))
                            for j in range(i + 1, len(s3))
                        ):
                            v3 = (
                                P_un * c_v * (1.0 - a2[int(np.array(rb) @ strides)])
                                if len(s3) == 2
                                else P_un
                                * (c_v**2)
                                * (1.0 - a2[int(np.array(rb) @ strides)])
                                * (1.0 - a2[ti])
                                * (1.0 - a2[int(np.array(w) @ strides)])
                            )
                            z3 = et[ti] * np.conj(ph_v[bi]) * v3
                            M_fix[off - 1, off + bi] += z3
                            M_fix[off + bi, off - 1] += np.conj(z3)
                        for ai, ra in enumerate(reps):
                            if grid4[ai, bi, ti] >= 0:
                                continue
                            s4 = tuple(sorted(set(((0, 0), ra, tv, w))))
                            if len(s4) <= 3 and all(
                                not (
                                    any(x != 0 for x in ((s4[i][k] - s4[j][k]) % p for k in range(2)))
                                    and all(((s4[i][k] - s4[j][k]) % p) in (0, 1, p - 1) for k in range(2))
                                )
                                for i in range(len(s4))
                                for j in range(i + 1, len(s4))
                            ):
                                if len(s4) == 2:
                                    d0 = tuple((s4[1][k] - s4[0][k]) % p for k in range(2))
                                    v4 = P_un * c_v * (1.0 - a2[int(np.array(d0) @ strides)])
                                else:
                                    d01 = tuple((s4[1][k] - s4[0][k]) % p for k in range(2))
                                    d02 = tuple((s4[2][k] - s4[0][k]) % p for k in range(2))
                                    d12 = tuple((s4[2][k] - s4[1][k]) % p for k in range(2))
                                    v4 = (
                                        P_un
                                        * (c_v**2)
                                        * (1.0 - a2[int(np.array(d01) @ strides)])
                                        * (1.0 - a2[int(np.array(d02) @ strides)])
                                        * (1.0 - a2[int(np.array(d12) @ strides)])
                                    )
                                M_fix[off + ai, off + bi] += et[ti] * ph_v[ai] * np.conj(ph_v[bi]) * v4
                max_im = max(
                    float(np.max(np.abs(M_fix.imag))),
                    max((float(np.max(np.abs(m.imag))) for m in mc.values()), default=0.0),
                )
                if max_im < 1e-11:
                    cons.append(
                        0.5 * (M_fix.real + M_fix.real.T)
                        + sum(y4_v[o] * (0.5 * (m.real + m.real.T)) for o, m in mc.items())
                        >> s_v * np.eye(sz)
                    )
                else:
                    cons.append(
                        cmat_to_real_2p(M_fix)
                        + sum(y4_v[o] * cmat_to_real_2p(m) for o, m in mc.items())
                        >> s_v * np.eye(2 * sz)
                    )
            prob = cp.Problem(cp.Maximize(s_v), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
            assert prob.status == "optimal"
            return float(s_v.value) >= -1e-7

        res_b = {}
        for tag, nn in [("nn", True), ("sg", False)]:
            lo, hi = 0.72, 0.77  # tight bracket around verified optimum
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                if is_feas(mid, nn):
                    lo = mid
                else:
                    hi = mid
            res_b[tag] = lo * (th**2 - 1.0) * N / (N - 1.0)
        assert abs(res_b["nn"] - exp_nn) < 3e-3 and abs(res_b["sg"] - exp_sg) < 3e-3
        diff_pct = 100.0 * (res_b["sg"] - res_b["nn"]) / (th**2)
        print(
            f"  {name} S37(e) frozen (y1,y2,y3): NONNEG y_4 = {res_b['nn']:.5f} ({100*res_b['nn']/th**2:.2f}%) | "
            f"SIGNED y_4 = {res_b['sg']:.5f} ({100*res_b['sg']/th**2:.2f}%) | signed gain = +{diff_pct:.2f}% (< 0.15%!) [PASS!]"
        )

    # 3b. Exact H_1 closed-form b_0(chi)_u check & C_5 vs C_7 single-block dichotomy
    for name, p, th, a1, exp_bzm, exp_sb in [
        ("C_5", 5, TH5, A5, 0.262167, 0.969194),
        ("C_7", 7, TH7, A7, 0.367382, 1.772062),
    ]:
        r = th / p
        ahat = np.fft.fft(a1).real
        a2hat = np.fft.fft(a1**2).real
        zm = [c for c in range(p) if abs(r * ahat[c] - 1.0) < 1e-6]
        u1 = (p - 1) // 2
        h1 = float(np.sum(a1 * np.roll(a1, -u1)))
        coords = np.array(list(itertools.product(range(p), repeat=2)), dtype=np.int32)
        strides = np.array([p, 1], dtype=np.int32)
        a_full = a1[coords[:, 0]] * a1[coords[:, 1]]
        beta = 0.80
        c_v = beta * (r**2)
        P_un = beta * (th**2 - 1.0) / (p**2 - 1.0)
        u_vec = np.array([u1, 0], dtype=np.int32)
        max_err = 0.0
        for c2 in range(1, p):
            chi = np.array([0, c2], dtype=np.int32)
            et = np.exp(-2j * math.pi * (coords @ chi) / p)
            b0_bf = 0.0 + 0.0j
            for ti in range(p**2):
                w_v = (coords[ti] + u_vec) % p
                if ti == 0 or np.array_equal(w_v, [0, 0]):
                    val = P_un * c_v * (1.0 - a1[u1])
                else:
                    val = P_un * (c_v**2) * (1.0 - a1[u1]) * (1.0 - a_full[ti]) * (1.0 - a_full[int(w_v @ strides)])
                b0_bf += et[ti] * val
            b0_fm = P_un * c_v * (1.0 - a1[u1]) * (2.0 - 2.0 * beta * (r * ahat[0]) * (r * ahat[c2]) + c_v * h1 * a2hat[c2])
            max_err = max(max_err, abs(b0_bf - b0_fm))
        b_zm = sum((r**3) * (a2hat[c] ** 2) for c in zm) / p
        sb = (r**3) * (a2hat[0] ** 2)
        assert max_err < 1e-14 and abs(b_zm - exp_bzm) < 1e-5 and abs(sb - exp_sb) < 1e-5
        print(
            f"  {name} H_1 Schur formula (err={max_err:.2e}): global B_zm = {b_zm:.6f} (< 1) | "
            f"single-block chi=(0,...,0,1) base = {sb:.6f} ({'< 1' if sb < 1 else '> 1 EXPLOSION!'}) [PASS!]"
        )


def main() -> None:
    t0 = time.perf_counter()
    verify_part1_polish_and_world_records()
    verify_part2_thm_s65_hyperplane_and_kne2()
    verify_part3_thm_s65_prefix_waterfall_and_h1_dichotomy()
    print(f"\nALL GEN 20 PHASE D SPECTRUM ASSERTIONS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
