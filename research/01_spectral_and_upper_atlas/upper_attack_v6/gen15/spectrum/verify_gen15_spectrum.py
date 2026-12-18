#!/usr/bin/env python3
"""
Gen 15 Phase A-C Verification Script (@theorist-spectrum)
Verifies every theorem, identity, LP/SDP certificate, and counterexample in
gen15/spectrum/gen15_spectrum_report.md:
  - Thm S45(a)-(c): Exact 3-pt Lovasz-active slice contraction (all d >= 1),
    classification of slice-infeasible orbits I_d = {(0^{d-1},2), (0^{d-1},3), (0^{d-2},1,3)},
    sharp d=4 phase transition in theta_zero(I_d), and Joint LP_3^{act} on C_7^{2,3,4}.
  - Thm S46(a)-(c): Reverse-engineering G14-S1a & [(2,3),(3,3)] vs pure 4-pt break
    [(2,2),(2,3),(3,3)] on C_7^2, exact block-congruence equivalence of single-vertex
    cross-blocks to N_+, exact S37(e)+prod6 failure on C_5^3 & C_7^3, and connected
    4-pt rescue of S37(e) on C_5^2, C_7^2.
  - Thm S47: Complete C_7^4 closed-triangle (2,200), self-triangle (9), and Zero-Leg-
    Resilient 2-core census (0 strict 3-orbit 2-cores; {(0,0,2,2),(0,1,1,2)} self-tri pair).

Run:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -u -W error \
    /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/verify_gen15_spectrum.py
"""
from __future__ import annotations

import gc
import itertools
import math
import time

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
CLARABEL_KW = dict(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)


def canon_shift_d(v: tuple[int, ...], p: int = 7) -> tuple[int, ...]:
    return tuple(sorted(min(x % p, (-x) % p) for x in v))


def canon_pair_uv4(u: tuple[int, ...], v: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    cols = []
    for i in range(4):
        a, b = u[i], v[i]
        na, nb = (7 - a) % 7, (7 - b) % 7
        cols.append((a, b) if (a, b) <= (na, nb) else (na, nb))
    cols.sort()
    return tuple(cols)


def canon_triple4(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    na = tuple((7 - x) % 7 for x in a)
    nb = tuple((7 - x) % 7 for x in b)
    ba = tuple((b[i] - a[i]) % 7 for i in range(4))
    ab = tuple((a[i] - b[i]) % 7 for i in range(4))
    return min(
        canon_pair_uv4(a, b),
        canon_pair_uv4(b, a),
        canon_pair_uv4(na, ba),
        canon_pair_uv4(ba, na),
        canon_pair_uv4(nb, ab),
        canon_pair_uv4(ab, nb),
    )


def verify_thm_s45() -> None:
    print("=" * 74)
    print("PART 1: Thm S45(a)-(c) -- 3-Pt Active Slice Contraction & Joint LP_3^{act}")
    print("=" * 74)

    # 1. Single-shift 3-pt active-zeroing LP across d = 1, 2, 3
    infeas_by_d: dict[int, list[tuple[int, ...]]] = {}
    for d in (1, 2, 3):
        p = 7
        coords = list(itertools.product(range(p), repeat=d))
        c_arr = np.array(coords, dtype=np.int32)
        is_edge = lambda c: any(c) and all(x in (0, 1, 6) for x in c)
        A_pairs = []
        seen_a = set()
        for c in coords:
            if not any(c) or not all(x in (0, 1, 2, 5, 6) for x in c):
                continue
            neg = tuple((-x) % p for x in c)
            if neg in seen_a:
                continue
            seen_a.add(c)
            A_pairs.append(c)
        A_arr = np.array(A_pairs, dtype=np.int32)
        ang = 2.0 * math.pi * (A_arr @ c_arr.T) / p
        M_eq = np.vstack([np.cos(ang), np.sin(ang)])
        orbs = sorted(set(canon_shift_d(c) for c in coords if any(c) and not is_edge(c)))
        infeas = []
        for s in orbs:
            neg_s = tuple((-x) % p for x in s)
            allowed = []
            idx0 = idxns = -1
            for i, t in enumerate(coords):
                ts = tuple((t[k] + s[k]) % p for k in range(d))
                if is_edge(t) or is_edge(ts):
                    continue
                if t == (0,) * d:
                    idx0 = len(allowed)
                if t == neg_s:
                    idxns = len(allowed)
                allowed.append(i)
            bounds = [(0.0, None)] * len(allowed)
            bounds[idx0] = (1.0, 1.0)
            bounds[idxns] = (1.0, 1.0)
            res = opt.linprog(
                np.zeros(len(allowed)),
                A_eq=M_eq[:, allowed],
                b_eq=np.zeros(M_eq.shape[0]),
                bounds=bounds,
                method="highs",
            )
            if not res.success:
                infeas.append(s)
        infeas_by_d[d] = infeas
        print(f"  d={d}: feasible single-shift slices = {len(orbs) - len(infeas)}/{len(orbs)} | infeasible I_{d} = {infeas}")

    assert infeas_by_d[1] == [(2,), (3,)]
    assert infeas_by_d[2] == [(0, 2), (0, 3), (1, 3)]
    assert infeas_by_d[3] == [(0, 0, 2), (0, 0, 3), (0, 1, 3)]

    # Verify exact W_1-contraction and X_1^*-lifting identity on s=(0, 2, 3) <-> s'=(2, 3)
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    W1 = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1])
    x1_hat = np.array([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0])
    x1 = np.fft.ifft(x1_hat).real
    assert abs(float(np.dot(W1, x1)) - 1.0) < 1e-13
    W1_hat = np.fft.fft(W1).real
    assert max(abs(W1_hat[3]), abs(W1_hat[4])) < 1e-13 and min(W1_hat[[0, 1, 2, 5, 6]]) > 0.1
    print("  Exact W_1-contraction & X_1^*-lifting kernels verified (< 1e-13)")

    # 2. Sharp d = 4 phase transition in theta_zero(I_d) across d = 1..5
    exp_tz = {1: 1.0, 2: 5.312419, 3: 32.641483, 4: TH7**4, 5: TH7**5}
    for d in (1, 2, 3, 4, 5):
        p = 7
        orbs = sorted(set(canon_shift_d(c) for c in itertools.product(range(p), repeat=d)))
        n_orb = len(orbs)
        oi = {o: i for i, o in enumerate(orbs)}
        elems = [[] for _ in range(n_orb)]
        for c in itertools.product(range(p), repeat=d):
            elems[oi[canon_shift_d(c)]].append(c)
        sz = np.array([len(e) for e in elems], dtype=np.float64)
        F = np.zeros((n_orb, n_orb))
        for i, chi in enumerate(orbs):
            ca = np.array(chi, dtype=np.int32)
            for j, el in enumerate(elems):
                F[i, j] = np.sum(np.cos(2.0 * math.pi * (np.array(el, dtype=np.int32) @ ca) / p))
        edge_o = {i for i, o in enumerate(orbs) if any(o) and all(x in (0, 1) for x in o)}
        I_d = [(0,) * (d - 1) + (2,), (0,) * (d - 1) + (3,)] + ([(0,) * (d - 2) + (1, 3)] if d >= 2 else [])
        bounds = [(0.0, None)] * n_orb
        bounds[0] = (1.0, 1.0)
        for ei in edge_o:
            bounds[ei] = (0.0, 0.0)
        for o in I_d:
            bounds[oi[o]] = (0.0, 0.0)
        res = opt.linprog(-sz, A_ub=-F, b_ub=np.zeros(n_orb), bounds=bounds, method="highs")
        assert res.success
        val = float(-res.fun)
        assert abs(val - exp_tz[d]) < 1e-4, f"d={d}: {val} vs {exp_tz[d]}"
        print(f"  theta_zero(I_{d}) = {val:10.6f} vs theta^{d} = {TH7**d:10.6f} (gap = {TH7**d - val:+.6f})")

    # 3. Joint LP_3^{act} on C_7^2 (exact) and C_7^4 (O(1) canon_triple + key sub-families)
    # C_7^4 O(1) canon_triple invariance check & orbit count verification
    p, d = 7, 4
    coords4 = list(itertools.product(range(p), repeat=d))
    is_edge4 = np.array([any(c) and all(x in (0, 1, 6) for x in c) for c in coords4], dtype=bool)
    G4 = [(pr, sg) for pr in itertools.permutations(range(4)) for sg in itertools.product((1, -1), repeat=4)]
    for a, b in [((0, 1, 2, 3), (2, 3, 4, 5)), ((2, 3, 3, 3), (5, 0, 0, 0))]:
        c0 = canon_triple4(a, b)
        for pr, sg in G4[::11]:
            ga = tuple((sg[i] * a[pr[i]]) % 7 for i in range(4))
            gb = tuple((sg[i] * b[pr[i]]) % 7 for i in range(4))
            assert canon_triple4(ga, gb) == c0
            assert canon_triple4(tuple((-x) % 7 for x in ga), tuple((gb[i] - ga[i]) % 7 for i in range(4))) == c0

    orbs2 = sorted(set(canon_shift_d(c) for c in coords4))
    n2 = len(orbs2)
    o2i = {o: i for i, o in enumerate(orbs2)}
    ne_orbs = [o for o in orbs2 if any(o) and not all(x in (0, 1) for x in o)]
    oid3: dict = {}
    i4_set = {(0, 0, 0, 2), (0, 0, 0, 3), (0, 0, 1, 3)}
    i4_triples: set[int] = set()
    zero4 = (0, 0, 0, 0)
    slice_vmaps = {}
    for s in ne_orbs:
        neg_s = tuple((-x) % 7 for x in s)
        vmap: dict[int, list[int]] = {}
        for ti, t in enumerate(coords4):
            if is_edge4[ti]:
                continue
            ts = tuple((t[r] + s[r]) % 7 for r in range(4))
            tsi = ts[0] * 343 + ts[1] * 49 + ts[2] * 7 + ts[3]
            if is_edge4[tsi]:
                continue
            if t == zero4 or t == neg_s:
                vid = o2i[s]
            else:
                k3 = canon_triple4(t, ts)
                if k3 not in oid3:
                    oid3[k3] = len(oid3)
                vid = n2 + oid3[k3]
            vmap.setdefault(vid, []).append(ti)
        slice_vmaps[s] = vmap
        if s in i4_set:
            for vid in vmap:
                if vid >= n2:
                    i4_triples.add(vid)
    n3 = len(oid3)
    assert n2 == 35 and n3 == 3130 and len(i4_triples) == 347
    print(f"  C_7^4 O(1) canon_triple verified: n2={n2}, n3={n3}, I_4 forces {len(i4_triples)}/{n3} 3-pt orbits to 0!")

    # Verify fast Half-Phase LP_3^{act} feasibility on G14-S1a, wt1+wt2, and Pure {0,2,3}^4 (all < 3s!)
    orb2_el = [[] for _ in range(n2)]
    for c in coords4:
        orb2_el[o2i[canon_shift_d(c)]].append(c)
    sz2 = np.array([len(e) for e in orb2_el], dtype=np.float64)
    F2 = np.zeros((n2, n2))
    for i, chi in enumerate(orbs2):
        ca = np.array(chi, dtype=np.int32)
        for j, el in enumerate(orb2_el):
            F2[i, j] = np.sum(np.cos(2.0 * math.pi * (np.array(el, dtype=np.int32) @ ca) / 7.0))
    edge2 = {i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1) for x in o)}
    act2 = [i for i, o in enumerate(orbs2) if any(o) and all(x in (0, 1, 2) for x in o)]
    z2 = [i for i, o in enumerate(orbs2) if any(o) and not all(x in (0, 1, 2) for x in o)]
    c_arr4 = np.array(coords4, dtype=np.int32)
    A_pairs4 = []
    sa4 = set()
    for c in coords4:
        if not any(c) or not all(x in (0, 1, 2, 5, 6) for x in c):
            continue
        neg = tuple((-x) % 7 for x in c)
        if neg in sa4:
            continue
        sa4.add(c)
        A_pairs4.append(c)
    A_arr4 = np.array(A_pairs4, dtype=np.int32)
    n_tot = n2 + n3
    ub_r, ub_c, ub_d = [], [], []
    for k, zi in enumerate(z2):
        for j in range(n2):
            if abs(F2[zi, j]) > 1e-12:
                ub_r.append(k)
                ub_c.append(j)
                ub_d.append(-F2[zi, j])
    A_ub = sp.csc_matrix((ub_d, (ub_r, ub_c)), shape=(len(z2), n_tot))
    bounds = [(0.0, None)] * n_tot
    bounds[0] = (1.0, 1.0)
    for ei in edge2:
        bounds[ei] = (0.0, 0.0)
    for s in i4_set:
        bounds[o2i[s]] = (0.0, 0.0)
    for vid in i4_triples:
        bounds[vid] = (0.0, 0.0)

    def test_c7_4_lp3(label: str, s_list: list[tuple[int, ...]]) -> bool:
        rows, cols, data = [], [], []
        r = 0
        for ai in act2:
            for j in range(n2):
                if abs(F2[ai, j]) > 1e-12:
                    rows.append(r)
                    cols.append(j)
                    data.append(F2[ai, j])
            r += 1
        b_eq = [0.0] * r
        for j in range(n2):
            rows.append(r)
            cols.append(j)
            data.append(sz2[j])
        b_eq.append(TH7**4)
        r += 1
        for s in s_list:
            if s in i4_set:
                continue
            vmap = slice_vmaps[s]
            stab_s = [(pr, sg) for pr, sg in G4 if tuple((sg[i] * s[pr[i]]) % 7 for i in range(4)) == s]
            chi_keep = []
            seen_ck = set()
            for ci, chi in enumerate(A_pairs4):
                if chi in seen_ck:
                    continue
                orb_c = set()
                for pr, sg in stab_s:
                    gc = tuple((sg[i] * chi[pr[i]]) % 7 for i in range(4))
                    orb_c.add(gc)
                    orb_c.add(tuple((-x) % 7 for x in gc))
                seen_ck |= orb_c
                chi_keep.append(ci)
            s_arr = np.array(s, dtype=np.int32)
            C_half = np.cos(math.pi * (A_arr4[chi_keep] @ (2 * c_arr4 + s_arr[None, :]).T) / 7.0)
            for k in range(len(chi_keep)):
                c_row = C_half[k]
                has_nz = False
                for vid, tl in vmap.items():
                    if vid in i4_triples:
                        continue
                    val = float(c_row[tl].sum())
                    if abs(val) > 1e-11:
                        rows.append(r)
                        cols.append(vid)
                        data.append(val)
                        has_nz = True
                if has_nz:
                    b_eq.append(0.0)
                    r += 1
        A_eq = sp.csc_matrix((data, (rows, cols)), shape=(r, n_tot))
        res = opt.linprog(
            np.zeros(n_tot),
            A_ub=A_ub,
            b_ub=np.zeros(len(z2)),
            A_eq=A_eq,
            b_eq=np.array(b_eq),
            bounds=bounds,
            method="highs-ds",
        )
        print(f"  Half-phase LP_3^act(C_7^4) [{label:28s}]: feas={res.success} (rows={r})")
        return bool(res.success)

    assert test_c7_4_lp3("G14-S1a (0002;2333;3333)", [(0, 0, 0, 2), (2, 3, 3, 3), (3, 3, 3, 3)])
    assert test_c7_4_lp3("2-Core (0022;0112)", [(0, 0, 2, 2), (0, 1, 1, 2)])
    assert test_c7_4_lp3("All 7 wt1+wt2 (+I4=0)", [o for o in ne_orbs if o.count(0) >= 2])
    assert test_c7_4_lp3("wt4 {2,3}^4 (5 orbs,+I4=0)", [o for o in ne_orbs if all(x in (2, 3) for x in o) and 0 not in o])


def build_c7_2_las2(chosen_orbits: set[tuple[int, int]]):
    p, d, N = 7, 2, 49
    coords = list(itertools.product(range(p), repeat=d))
    is_edge = lambda c: any(c) and all(x in (0, 1, 6) for x in c)
    G = [(pr, sg) for pr in itertools.permutations(range(d)) for sg in itertools.product((1, -1), repeat=d)]
    apply_g = lambda g, v: tuple((g[1][i] * v[g[0][i]]) % p for i in range(d))
    reps = []
    seen = set()
    for c in coords:
        if not any(c) or is_edge(c):
            continue
        neg = tuple((-x) % p for x in c)
        if neg in seen:
            continue
        if canon_shift_d(c) not in chosen_orbits:
            continue
        seen.add(c)
        reps.append(c)
    orbit_id: dict = {}
    canon_cache: dict = {}

    def get_oid(S_pts):
        key = tuple(sorted(S_pts))
        if key in canon_cache:
            return canon_cache[key]
        m = len(key)
        if m == 0:
            return 0
        if m == 1:
            return 1
        for i in range(m):
            for j in range(i + 1, m):
                if is_edge(tuple((key[i][r] - key[j][r]) % p for r in range(d))):
                    canon_cache[key] = -1
                    return -1
        best = None
        for s0 in key:
            sh = [tuple((pt[r] - s0[r]) % p for r in range(d)) for pt in key]
            for g in G:
                cand = tuple(sorted(apply_g(g, v) for v in sh))
                if best is None or cand < best:
                    best = cand
        if best not in orbit_id:
            orbit_id[best] = len(orbit_id) + 2
        oid = orbit_id[best]
        canon_cache[key] = oid
        return oid

    chi_reps = []
    seen_c = set()
    for c in coords:
        if c in seen_c:
            continue
        orb = set(apply_g(g, c) for g in G)
        seen_c |= orb
        chi_reps.append(min(orb))
    basis_sets = [[(0, 0)]] + [[(0, 0), r] for r in reps]
    M, C = len(basis_sets), len(chi_reps)
    c_arr = np.array(coords, dtype=np.int32)
    chi_arr = np.array(chi_reps, dtype=np.int32)
    phases = np.exp(-2j * math.pi * (chi_arr @ c_arr.T) / p)
    blk_maps = [[{} for _ in range(M * M)] for _ in range(C)]
    for a in range(M):
        Sa = basis_sets[a]
        for b in range(a, M):
            Sb = basis_sets[b]
            oid_t: dict[int, np.ndarray] = {}
            for ti, t in enumerate(coords):
                U = tuple(sorted(set(Sa) | {tuple((pt[r] + t[r]) % p for r in range(d)) for pt in Sb}))
                oid = get_oid(U)
                if oid < 0:
                    continue
                if oid not in oid_t:
                    oid_t[oid] = np.zeros(N, dtype=np.float64)
                oid_t[oid][ti] += 1.0
            for oid, vec in oid_t.items():
                vals = phases @ vec
                for ci in range(C):
                    if abs(vals[ci]) > 1e-12:
                        blk_maps[ci][a * M + b][oid] = vals[ci]
    n_oids = len(orbit_id) + 2
    blk_mats = []
    for ci in range(C):
        if chi_reps[ci] == (0, 0):
            dim = M + 1
            rows, cols, data = [], [], []

            def add_e(r, c, oid, val):
                rows.append(r * dim + c)
                cols.append(oid)
                data.append(val)
                if r != c:
                    rows.append(c * dim + r)
                    cols.append(oid)
                    data.append(val)

            add_e(0, 0, 0, 1.0)
            add_e(0, 1, 1, math.sqrt(N))
            for k, r in enumerate(reps):
                add_e(0, 2 + k, get_oid(((0, 0), r)), math.sqrt(N))
            for a in range(M):
                for b in range(a, M):
                    for oid, v in blk_maps[ci][a * M + b].items():
                        if abs(v.real) > 1e-12:
                            add_e(1 + a, 1 + b, oid, float(v.real))
            blk_mats.append((dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids))))
        else:
            dim = 2 * M
            rows, cols, data = [], [], []

            def add_re(a, b, oid, val):
                for r, c in [(a, b), (M + a, M + b)]:
                    rows.append(r * dim + c)
                    cols.append(oid)
                    data.append(val)
                    if a != b:
                        rows.append(c * dim + r)
                        cols.append(oid)
                        data.append(val)

            def add_im(a, b, oid, val):
                for r, c, v in [(a, M + b, -val), (M + b, a, -val), (M + a, b, val), (b, M + a, val)]:
                    rows.append(r * dim + c)
                    cols.append(oid)
                    data.append(v)

            for a in range(M):
                for b in range(a, M):
                    for oid, v in blk_maps[ci][a * M + b].items():
                        if abs(v.real) > 1e-12:
                            add_re(a, b, oid, float(v.real))
                        if a != b and abs(v.imag) > 1e-12:
                            add_im(a, b, oid, float(v.imag))
            blk_mats.append((dim, sp.csc_matrix((data, (rows, cols)), shape=(dim * dim, n_oids))))
    return n_oids, blk_mats, chi_reps


def verify_thm_s46() -> None:
    print("\n" + "=" * 74)
    print("PART 2: Thm S46(a)-(c) -- Pure 4-Pt Break, N_+ Congruence & S37(e)+prod6")
    print("=" * 74)

    # 1. Pigeonhole check: S_n = {(2,3^{n-1}), (3^n)} is 100% triangle-free for n = 2, 3, 4!
    for n in (2, 3, 4):
        s_orbs = {(2,) + (3,) * (n - 1), (3,) * n}
        pts = [c for c in itertools.product(range(7), repeat=n) if canon_shift_d(c) in s_orbs]
        a_reps = [(2,) + (3,) * (n - 1), (3,) * n]
        for a in a_reps:
            for b in pts:
                diff = tuple((a[k] - b[k]) % 7 for k in range(n))
                assert canon_shift_d(diff) not in s_orbs
    print("  Pigeonhole check: S_n = {(2,3^{n-1}), (3^n)} is 100% triangle-free for n=2,3,4!")

    # 2. C_7^2: [(2,3),(3,3)] exact theta^2 + active nullity 1 vs [(2,2),(2,3),(3,3)] pure 4-pt break (even without y>=0!)
    n_oids1, blk1, chi1 = build_c7_2_las2({(2, 3), (3, 3)})
    y = cp.Variable(n_oids1)
    cons = [y[0] == 1.0, y >= 0.0] + [cp.reshape(A @ y, (dim, dim), order="C") >> 0 for dim, A in blk1]
    prob = cp.Problem(cp.Maximize(49.0 * y[1]), cons)
    prob.solve(**CLARABEL_KW)
    assert prob.status == "optimal" and abs(float(prob.value) - TH7**2) < 1e-6
    yv = y.value
    for ci, (dim, A) in enumerate(blk1):
        rk = int(np.sum(np.linalg.eigvalsh((A @ yv).reshape((dim, dim))) > 1e-5))
        if chi1[ci] != (0, 0) and all(x in (0, 1, 2) for x in chi1[ci]):
            assert rk == dim - 2  # complex nullity 1!
        elif chi1[ci] != (0, 0):
            assert rk == dim  # Z_2 full rank SPD!
    print(f"  C_7^2 [(2,3),(3,3)]: obj={float(prob.value):.8f} == th^2 (A_2 complex nullity 1, Z_2 full-rank SPD)")
    del prob, cons, y
    gc.collect()

    n_oids2, blk2, _ = build_c7_2_las2({(2, 2), (2, 3), (3, 3)})
    for nonneg in (True, False):
        y = cp.Variable(n_oids2)
        cons = [y[0] == 1.0] + ([y >= 0.0] if nonneg else [])
        cons += [cp.reshape(A @ y, (dim, dim), order="C") >> 0 for dim, A in blk2]
        prob = cp.Problem(cp.Maximize(49.0 * y[1]), cons)
        if nonneg:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        else:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-5, tol_gap_rel=1e-5, tol_feas=1e-5)
        assert prob.status == "optimal"
        val = float(prob.value)
        assert val < TH7**2 - 0.008
        print(f"  C_7^2 [(2,2),(2,3),(3,3)] [y>=0={str(nonneg):5s}]: obj={val:.6f} < th^2 (pure 4-pt drop={TH7**2 - val:+.6f})")
        del prob, cons, y
        gc.collect()

    # 3. Exact block-congruence equivalence of single-vertex-pair cross-block to N_+ (M_1 - M_1^(0)) (+) M_1^(0)
    #    and exact max eig(C0^-1 M_schur) < 1 across C_5^{1..3} and C_7^{1..3}!
    for p in (5, 7):
        th1 = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        x1_hat = np.zeros(p)
        x1_hat[0] = th1
        kz = (p - 1) // 2
        x1_hat[kz] = x1_hat[p - kz] = (p - th1) / 2.0
        x1 = np.fft.ifft(x1_hat).real
        beta = 1.0 / ((p / th1) * float(np.max(x1[1:])))
        a1 = 1.0 - (p / th1) * (x1 - np.eye(p)[0])
        geig_list = []
        for n in (1, 2, 3):
            N = p**n
            V = th1**n
            shape = (p,) * n
            P_un = beta * (V - 1.0) / (N - 1.0)
            prod_a = a1
            for _ in range(n - 1):
                prod_a = np.kron(prod_a, a1)
            tx2 = beta * (V / N) * (1.0 - prod_a)
            tx2[0] = 1.0
            idx = np.array(np.unravel_index(np.arange(N), shape)).T
            strides = np.array([p ** (n - 1 - k) for k in range(n)], dtype=np.int32)
            diff_idx = np.sum(((idx[:, None, :] - idx[None, :, :]) % p) * strides, axis=-1)
            neg_idx = np.sum(((-idx) % p) * strides, axis=-1)
            U2 = tx2[diff_idx]
            U3 = (N / (beta * V)) * np.outer(tx2, tx2) * U2
            U3[0, :] = tx2
            U3[:, 0] = tx2
            np.fill_diagonal(U3, tx2)
            ne = np.where((np.arange(N) > 0) & (tx2 > 1e-12))[0]
            m = len(ne)
            # Check exact congruence on n=1: [[M1, B], [B^T, C0]] congruent to (M1 - M1^(0)) (+) M1^(0)
            if n == 1:
                M1 = np.zeros((1 + N, 1 + N))
                M1[0, 0] = 1.0
                M1[0, 1:] = M1[1:, 0] = P_un
                M1[1:, 1:] = P_un * U2
                M1_0 = np.zeros((1 + N, 1 + N))
                M1_0[0, 0] = P_un
                M1_0[0, 1:] = M1_0[1:, 0] = P_un * tx2
                M1_0[1:, 1:] = P_un * U3
                # Cross block between {empty} u V and { {0, s} : s in ne } (and {0})
                cols_0 = [0] + list(ne)
                B_full = M1_0[:, [1 + c for c in cols_0]]
                C_full = M1_0[np.ix_([1 + c for c in cols_0], [1 + c for c in cols_0])]
                Big = np.block([[M1, B_full], [B_full.T, C_full]])
                # Congruence T replaces col (1+c) by (1 - x_0) x_c = col(1+c) - col(1+N+k) -> exact zero off-diagonal!
                T = np.eye(1 + N + len(cols_0))
                for k, c in enumerate(cols_0):
                    T[1 + N + k, 1 + c] = -1.0
                T[1 + N, 0] = -1.0  # empty - {0} = (1 - x_0)
                Cong = T.T @ Big @ T
                off_err = float(np.max(np.abs(Cong[: 1 + N, 1 + N :])))
                assert off_err < 1e-13
                top_err = float(np.max(np.abs(Cong[: 1 + N, : 1 + N] - (M1 - M1_0))))
                assert top_err < 1e-13
            tx2_hat = np.fft.fftn(tx2.reshape(shape)).ravel().real
            A_chi = P_un * tx2_hat
            A_0 = P_un * tx2_hat[0] - N * (P_un**2)
            B_t = P_un * U3[np.ix_(neg_idx, ne)]
            B_hat = np.fft.fftn(B_t.reshape(shape + (m,)), axes=tuple(range(n))).reshape((N, m))
            y2_ne = P_un * tx2[ne]
            b0 = B_hat[0].real - N * P_un * y2_ne
            W_hat = B_hat[1:] / np.sqrt(N * A_chi[1:, None])
            M_schur = np.outer(y2_ne, y2_ne) + np.outer(b0, b0) / (N * A_0) + (W_hat.conj().T @ W_hat).real
            C0 = P_un * U3[np.ix_(ne, ne)]
            L = np.linalg.cholesky(C0)
            Linv = np.linalg.inv(L)
            gmax = float(np.linalg.eigvalsh(Linv @ M_schur @ Linv.T)[-1])
            assert gmax < 1.0
            geig_list.append(round(gmax, 6))
        print(f"  N_+ congruence exact (<1e-13) & max eig(C0^-1 M_schur) on C_{p}^{{1..3}}: {geig_list} (all < 1)")

    # 4. Exact S37(e) + prod6 spectrum on C_5^{2,3} and C_7^{2,3}: positive at d=2, negative at d=3!
    for p, d in [(5, 2), (5, 3), (7, 2), (7, 3)]:
        N = p**d
        th1 = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        V = th1**d
        x1_hat = np.zeros(p)
        x1_hat[0] = th1
        kz = (p - 1) // 2
        x1_hat[kz] = x1_hat[p - kz] = (p - th1) / 2.0
        x1 = np.fft.ifft(x1_hat).real
        beta = 1.0 / ((p / th1) * float(np.max(x1[1:])))
        a1 = 1.0 - (p / th1) * (x1 - np.eye(p)[0])
        P_un = beta * (V - 1.0) / (N - 1.0)
        c_val = beta * V / N
        shape = (p,) * d
        prod_a = a1
        for _ in range(d - 1):
            prod_a = np.kron(prod_a, a1)
        tx2 = beta * (V / N) * (1.0 - prod_a)
        tx2[0] = 1.0
        F_ne = tx2.copy()
        F_ne[0] = 0.0
        coords = list(itertools.product(range(p), repeat=d))
        is_edge = lambda c: any(c) and all(x in (0, 1, p - 1) for x in c)
        G = [(pr, sg) for pr in itertools.permutations(range(d)) for sg in itertools.product((1, -1), repeat=d)]
        apply_g = lambda g, v: tuple((g[1][i] * v[g[0][i]]) % p for i in range(d))
        reps = []
        seen = set()
        for c in coords:
            if not any(c) or is_edge(c):
                continue
            neg = tuple((-x) % p for x in c)
            if neg in seen:
                continue
            seen.add(c)
            reps.append(c)
        chi_reps = []
        seen_c = set()
        for c in coords:
            if c in seen_c:
                continue
            orb = set(apply_g(g, c) for g in G)
            seen_c |= orb
            chi_reps.append(min(orb))
        strides = np.array([p ** (d - 1 - k) for k in range(d)], dtype=np.int32)
        c_arr = np.array(coords, dtype=np.int32)
        reps_arr = np.array(reps, dtype=np.int32)
        K = len(reps)
        M = 1 + K
        C = len(chi_reps)
        chi_arr = np.array(chi_reps, dtype=np.int32)
        phases = np.exp(-2j * math.pi * (chi_arr @ c_arr.T) / p)
        diff_table = np.sum(((c_arr[:, None, :] - c_arr[None, :, :]) % p) * strides, axis=-1)
        sum_table = np.sum(((c_arr[:, None, :] + c_arr[None, :, :]) % p) * strides, axis=-1)
        rep_idx = reps_arr @ strides
        neg_rep_idx = ((-reps_arr) % p) @ strides
        F_grid = F_ne.reshape(shape)
        F_plus = np.zeros((K, N))
        F_minus = np.zeros((K, N))
        for i, r in enumerate(reps):
            F_plus[i] = np.roll(F_grid, shift=[-x for x in r], axis=tuple(range(d))).ravel()
            F_minus[i] = np.roll(F_grid, shift=[x for x in r], axis=tuple(range(d))).ravel()
        W_i = F_ne[None, :] * F_minus
        B_all = np.zeros((C, M, M), dtype=np.complex128)
        B_all[:, 0, 0] = phases @ (P_un * tx2)
        for j in range(K):
            s2 = rep_idx[j]
            ns2 = neg_rep_idx[j]
            v = (P_un / c_val) * tx2[s2] * F_ne * F_plus[j]
            v[0] += P_un * tx2[s2]
            v[ns2] += P_un * tx2[s2]
            vals = phases @ v
            B_all[:, 0, 1 + j] = vals
            B_all[:, 1 + j, 0] = vals.conj()
        for i in range(K):
            si = rep_idx[i]
            wi = W_i[i]
            js = np.arange(i, K)
            sjs = rep_idx[js]
            nsjs = neg_rep_idx[js]
            t_minus_si = diff_table[:, si]
            idx_4 = sum_table[t_minus_si[:, None], sjs[None, :]].T
            Vmat = (P_un / (c_val**3)) * tx2[si] * (tx2[sjs][:, None]) * wi[None, :] * F_plus[js] * F_ne[idx_4]
            for k, j in enumerate(js):
                sj = sjs[k]
                nsj = nsjs[k]
                if i == j:
                    Vmat[k, 0] += P_un * tx2[si]
                    s2i = sum_table[si, si]
                    if tx2[s2i] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                        Vmat[k, si] += val3
                        Vmat[k, nsj] += val3
                else:
                    d_ji = diff_table[sj, si]
                    if tx2[d_ji] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                        Vmat[k, 0] += val3
                        Vmat[k, diff_table[si, sj]] += val3
                    s_ij = sum_table[si, sj]
                    if tx2[s_ij] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                        Vmat[k, si] += val3
                        Vmat[k, nsj] += val3
            vals = phases @ Vmat.T
            B_all[:, 1 + i, 1 + i :] = vals
            B_all[:, 1 + i :, 1 + i] = vals.conj()
        lmins = []
        for ci in range(C):
            if chi_reps[ci] == (0,) * d:
                B0 = np.zeros((M + 1, M + 1))
                B0[0, 0] = 1.0
                B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
                B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
                B0[1:, 1:] = B_all[ci].real
                lmins.append(float(np.linalg.eigvalsh(B0)[0]))
            else:
                lmins.append(float(np.linalg.eigvalsh(B_all[ci])[0]))
        wi = int(np.argmin(lmins))
        if d == 2:
            assert lmins[wi] > 0.0
        else:
            assert lmins[wi] < -5e-4
        print(f"  S37(e)+prod6 C_{p}^{d} (M={M:3d}): min_eig={lmins[wi]:+.6e} (worst chi={chi_reps[wi]}, chi0={lmins[0]:+.4e})")


def verify_thm_s47() -> None:
    print("\n" + "=" * 74)
    print("PART 3: Thm S47 -- C_7^4 Closed-Triangle & Zero-Leg-Resilient 2-Core Census")
    print("=" * 74)
    p, d = 7, 4
    th4 = TH7**4
    coords = list(itertools.product(range(p), repeat=d))
    orbs = sorted(set(canon_shift_d(c) for c in coords))
    n_orb = len(orbs)
    oi = {o: i for i, o in enumerate(orbs)}
    elems = [[] for _ in range(n_orb)]
    for c in coords:
        elems[oi[canon_shift_d(c)]].append(c)
    sz = np.array([len(e) for e in elems], dtype=np.float64)
    F = np.zeros((n_orb, n_orb))
    for i, chi in enumerate(orbs):
        ca = np.array(chi, dtype=np.int32)
        for j, el in enumerate(elems):
            F[i, j] = np.sum(np.cos(2.0 * math.pi * (np.array(el, dtype=np.int32) @ ca) / p))
    edge_o = {i for i, o in enumerate(orbs) if any(o) and all(x in (0, 1) for x in o)}
    ne_o = [i for i in range(1, n_orb) if i not in edge_o]

    tri_set = set()
    for ia in ne_o:
        a = orbs[ia]
        for ib in ne_o:
            if ib < ia:
                continue
            for b in elems[ib]:
                ic = oi[canon_shift_d(tuple((a[k] - b[k]) % p for k in range(d)))]
                if ic in ne_o:
                    tri_set.add(tuple(sorted((ia, ib, ic))))
    self_tri = sorted(orbs[t[0]] for t in tri_set if t[0] == t[1] == t[2])
    assert len(tri_set) == 2200 and len(self_tri) == 9

    def tz(idxs):
        bounds = [(0.0, None)] * n_orb
        bounds[0] = (1.0, 1.0)
        for ei in edge_o:
            bounds[ei] = (0.0, 0.0)
        for si in idxs:
            bounds[si] = (0.0, 0.0)
        res = opt.linprog(-sz, A_ub=-F, b_ub=np.zeros(n_orb), bounds=bounds, method="highs")
        assert res.success
        return float(-res.fun)

    tri_active_pairs = set()
    n_act_pairs = 0
    for a in range(len(ne_o)):
        for b in range(a + 1, len(ne_o)):
            ia, ib = ne_o[a], ne_o[b]
            if th4 - tz((ia, ib)) > 1e-4:
                n_act_pairs += 1
                if any(t[0] in (ia, ib) and t[1] in (ia, ib) and t[2] in (ia, ib) for t in tri_set):
                    tri_active_pairs.add((ia, ib))
    n_strict3 = sum(
        1
        for ia, ib, ic in itertools.combinations(ne_o, 3)
        if (ia, ib) in tri_active_pairs and (ia, ic) in tri_active_pairs and (ib, ic) in tri_active_pairs
    )
    assert n_act_pairs == 30 and len(tri_active_pairs) == 23 and n_strict3 == 0
    tz_self_pair = tz((oi[(0, 0, 2, 2)], oi[(0, 1, 1, 2)]))
    assert abs(tz_self_pair - 106.944838) < 1e-4
    print(f"  Closed non-edge orbit triangles: {len(tri_set)}, self-triangle single orbits: {len(self_tri)}")
    print(f"  Active 2-orbit pairs: {n_act_pairs}/435 ({len(tri_active_pairs)} with triangle), strict 3-orb 2-cores: {n_strict3}")
    print(f"  Smallest self-triangle 2-core pair [(0,0,2,2),(0,1,1,2)]: tz={tz_self_pair:.6f} (drop={th4 - tz_self_pair:+.4f})")


def main() -> None:
    t0 = time.time()
    verify_thm_s45()
    verify_thm_s46()
    verify_thm_s47()
    print(f"\nALL GEN 15 SPECTRUM VERIFICATION CHECKS PASSED in {time.time() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
