#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Convocation 3 Chair A1 tiny (< 5 s) kill probes for T1-C3-U, T1-C3-L, T2-C3-1, T2-C3-2."""
from __future__ import annotations

import itertools
import math
import time
from pathlib import Path
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
ORBITS_PATH = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"


def torus_dist_inf(pts_a: np.ndarray, pts_b: np.ndarray, L: float) -> np.ndarray:
    """Pairwise L_inf distance on (R / L Z)^n."""
    diff = np.abs(pts_a[:, None, :] - pts_b[None, :, :])
    diff = np.minimum(diff, L - diff)
    return diff.max(axis=2)


def c5_keyed_flat_4d() -> list[tuple[int, int, int, int]]:
    # Exact replica of scripts/calibration_suite.py c5_nonlinear_keyed_flat_4d
    pts = []
    for t in range(5):
        a = (t, (2 * t) % 5)
        shift = (t * t) % 5  # nonlinear key!
        for s in range(5):
            b = ((s + shift) % 5, (2 * s) % 5)
            pts.append((a[0], a[1], b[0], b[1]))
    # Verify exact C_5^4 independence
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            assert not all((pts[i][k] - pts[j][k]) % 5 in (0, 1, 4) for k in range(4)), (pts[i], pts[j])
    assert len(pts) == 25
    return pts


def load_all_i33() -> list[tuple[int, list[int]]]:
    orbits = []
    with open(ORBITS_PATH) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33, f"bad I33 orbit {oid}"
            orbits.append((oid, vs))
    assert len(orbits) == 1016
    return orbits


def build_c7_pow(n: int) -> tuple[list[tuple[int, ...]], np.ndarray]:
    verts = list(itertools.product(range(7), repeat=n))
    V = np.array(verts, dtype=int)
    d = np.abs(V[:, None, :] - V[None, :, :])
    d = np.minimum(d, 7 - d)
    adj = (d.max(axis=2) <= 1)
    np.fill_diagonal(adj, False)
    return verts, adj


def get_i10(adj2: np.ndarray) -> list[int]:
    best: list[int] = []
    def bt(cur: list[int], start: int) -> None:
        nonlocal best
        if len(cur) > len(best):
            best = list(cur)
        if len(best) == 10:
            return
        for j in range(start, 49):
            if all(not adj2[j, c] for c in cur):
                bt(cur + [j], j + 1)
                if len(best) == 10:
                    return
    bt([0], 1)
    assert len(best) == 10
    return best


def main() -> None:
    t0 = time.monotonic()
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # Build base graphs
    _, adj1 = build_c7_pow(1)
    verts2, adj2 = build_c7_pow(2)
    verts3, adj3 = build_c7_pow(3)
    V1 = np.array([[i] for i in range(7)], dtype=int)
    V2 = np.array(verts2, dtype=int)
    V3 = np.array(verts3, dtype=int)
    I3 = [0, 2, 4]
    I10 = get_i10(adj2)
    orbits = load_all_i33()
    print(f"Loaded {len(orbits)} I_33 orbits from {ORBITS_PATH.name}")

    # Quick check of orbit file format if 0 loaded
    if len(orbits) != 1016:
        with open(ORBITS_PATH) as f:
            for _ in range(3):
                print("  sample:", f.readline().strip()[:120])

    # === PROBE 1: T1-C3-U (Z[u_1] non-saturation & S_{<=2} decay & Liouville identity) ===
    print("\n=== PROBE 1: T1-C3-U (Z[u_1] non-saturation, S_{<=2} decay, Liouville) ===")
    # Check exact recurrence & Liouville series (1-u1)(1-u1^2) = u1^2
    lhs = (1.0 - u1) * (1.0 - u1**2)
    print(f"  Liouville check: (1-u1)(1-u1^2) - u1^2 = {lhs - u1**2:+.3e}")
    M = 12
    h_geo = u1 + u1**2 + sum(u1**(2 * m) for m in range(2, M + 1))
    print(f"  Geometric series M={M} (c_k in {{0,1}}): |h - 1| = {abs(h_geo - 1.0):.6e} (pred = {((1+u1)*u1**(2*(M+1))):.6e})")
    def s_le2_stats(V: np.ndarray, I_idx: list[int], n: int) -> tuple[int, int, float, float]:
        N = len(V)
        I_set = set(I_idx)
        VI = V[I_idx]
        # Coordinatewise distance in C_7 <= 1 -> Hamming distance in P_3^n
        d = np.abs(V[:, None, :] - VI[None, :, :])
        d = np.minimum(d, 7 - d)
        in_adj = (d.max(axis=2) <= 1)
        # h_I(x) = sum_{y in I} prod_k (1 if d_k==0 else u1 if d_k==1 else 0)
        w = np.where(d == 0, 1.0, np.where(d == 1, u1, 0.0)).prod(axis=2)
        h = w.sum(axis=1)
        # k(x, y) = number of coords with d_k == 1 (only when in_adj)
        k_mat = (d == 1).sum(axis=2)
        n_le2 = 0
        min_gap = 10.0
        for x in range(N):
            if x in I_set:
                continue
            ks = k_mat[x, in_adj[x]]
            if len(ks) == 0 or int(ks.max()) <= 2:
                n_le2 += 1
            min_gap = min(min_gap, abs(float(h[x]) - 1.0))
        return n_le2, N - len(I_idx), n_le2 / (N - len(I_idx)), min_gap

    for label, V, I_idx, n in [("C7^1 I_3", V1, I3, 1), ("C7^2 I_10", V2, I10, 2), ("C7^3 I_33[0]", V3, orbits[0][1], 3)]:
        nl2, nc, frac, mg = s_le2_stats(V, I_idx, n)
        print(f"  {label:12s}: |S_<=2|/|I^c| = {nl2:3d}/{nc:3d} = {frac:.4f}, min|h_I-1| = {mg:.6f}")

    # Check across ALL 1,016 I_33 orbits: min |h_I - 1| and min/max |S_<=2|!
    if len(orbits) == 1016:
        # Vectorized fast check for I_33!
        W1 = np.eye(7)
        for i in range(7):
            W1[i, (i + 1) % 7] = u1
            W1[i, (i - 1) % 7] = u1
        W3 = np.kron(np.kron(W1, W1), W1)
        # Precompute adj_k3 mask
        d3 = np.abs(V3[:, None, :] - V3[None, :, :])
        d3 = np.minimum(d3, 7 - d3)
        is_k3 = ((d3.max(axis=2) <= 1) & ((d3 == 1).sum(axis=2) == 3))
        min_gap_all = 10.0
        min_gap_oid = -1
        deg1_zeros = []
        deg1_all = []
        s_le2_fracs = []
        for oid, vs in orbits:
            ind = np.zeros(343)
            ind[vs] = 1.0
            h = W3 @ ind
            ext = np.ones(343, dtype=bool)
            ext[vs] = False
            mg = float(np.min(np.abs(h[ext] - 1.0)))
            if mg < min_gap_all:
                min_gap_all = mg
                min_gap_oid = oid
            # Count deg1 (exterior vertices with exactly 1 neighbor in vs)
            cnt_nbr = adj3[:, vs].sum(axis=1)
            d1 = int((cnt_nbr[ext] == 1).sum())
            deg1_all.append(d1)
            if d1 == 0:
                deg1_zeros.append((oid, vs, int((cnt_nbr[ext] == 2).sum())))
            # Count S_<=2 (exterior with 0 k=3 neighbors)
            cnt_k3 = is_k3[:, vs].sum(axis=1)
            s_le2_fracs.append(float((cnt_k3[ext] == 0).sum()) / 310.0)
        print(f"  All 1,016 I_33: |S_<=2|/|I^c| min/med/max = {min(s_le2_fracs):.4f}/{np.median(s_le2_fracs):.4f}/{max(s_le2_fracs):.4f}")
        print(f"  All 1,016 I_33: global min|h_I-1| = {min_gap_all:.6f} (orb {min_gap_oid})")
        print(f"  deg1=0 orbits in I_33: count={len(deg1_zeros)} -> {[(o, d2) for o, _, d2 in deg1_zeros]}")
        print(f"  deg1 distribution: min={min(deg1_all)}, med={np.median(deg1_all):.1f}, max={max(deg1_all)}")
        # Check exact h_I(x) on C_5^2 I_5 and C_5^4 keyed-flat!
        u5 = (math.sqrt(5) - 1.0) / 2.0
        W5_1 = np.eye(5)
        for i in range(5):
            W5_1[i, (i + 1) % 5] = u5
            W5_1[i, (i - 1) % 5] = u5
        I5 = [(t, (2 * t) % 5) for t in range(5)]
        I5_idx = [5 * a + b for a, b in I5]
        ind5 = np.zeros(25); ind5[I5_idx] = 1.0
        h5 = np.kron(W5_1, W5_1) @ ind5
        ext5 = np.ones(25, dtype=bool); ext5[I5_idx] = False
        print(f"  C_5^2 I_5 control: max|h_I - 1| on I^c = {np.max(np.abs(h5[ext5] - 1.0)):.3e}, deg1 = {int(((np.kron(W5_1, W5_1) > 0)[:, I5_idx].sum(axis=1)[ext5] == 2).sum())} (1 nbr + self? check pure adj)")
        # Pure adj deg1 on C_5^2 I_5:
        A5_1 = np.zeros((5, 5), dtype=int)
        for i in range(5):
            A5_1[i, i] = 1; A5_1[i, (i+1)%5] = 1; A5_1[i, (i-1)%5] = 1
        A5_2 = np.kron(A5_1, A5_1) - np.eye(25, dtype=int)
        print(f"  C_5^2 I_5 pure adj: deg1={int((A5_2[:, I5_idx].sum(axis=1)[ext5] == 1).sum())}, deg2={int((A5_2[:, I5_idx].sum(axis=1)[ext5] == 2).sum())}")

        # Pure adj deg1 on C_5^4 keyed-flat!
        kf = c5_keyed_flat_4d()
        kf_arr = np.array(kf, dtype=int)
        all_c5_4 = np.array(list(itertools.product(range(5), repeat=4)), dtype=int)
        dkf = np.abs(all_c5_4[:, None, :] - kf_arr[None, :, :])
        dkf = np.minimum(dkf, 5 - dkf)
        adj_kf = (dkf.max(axis=2) <= 1)
        is_in_kf = (dkf.max(axis=2) == 0).any(axis=1)
        cnt_kf = adj_kf.sum(axis=1)[~is_in_kf]
        print(f"  C_5^4 keyed-flat (M=25): deg_hist = { {int(k): int(v) for k, v in zip(*np.unique(cnt_kf, return_counts=True))} }")

    # === PROBE 2: T1-C3-L continuous-torus twisted-shear doubling (n=2 -> 4, I_10 & I_5) ===
    print("\n=== PROBE 2: T1-C3-L (twisted-shear doubling on I_5 & I_10) ===")
    # Check gap-1.0 x gap-1.0 conflicts for period-3 shifts {0, +-1/6} on I_10 x I_10!
    I10_pts = V2[I10].astype(float) * 0.5  # in (R / 3.5 Z)^2
    d_I10 = np.abs(I10_pts[:, None, :] - I10_pts[None, :, :])
    d_I10 = np.minimum(d_I10, 3.5 - d_I10)
    max_d_I10 = d_I10.max(axis=2)
    # Two distinct points in I_10 have max_d in {1.0, 1.5}. Count how many have max_d == 1.0!
    n_gap1 = int(((max_d_I10 == 1.0) & (~np.eye(10, dtype=bool))).sum()) // 2
    n_gap15 = int((max_d_I10 == 1.5).sum()) // 2
    print(f"  I_10 pairwise max_d counts: gap=1.0: {n_gap1}/45, gap=1.5: {n_gap15}/45")
    # If we shift EVERY coordinate by independent period-3 in {0, +-1/6}:
    # Any pair (u1, v1) vs (u2, v2) with gap(u1,u2)=1.0 AND gap(v1,v2)=1.0 conflicts whenever the shift moves the gap-1.0 coord closer!
    # Quick random trial of 200 valid period-3 twists on I_10 x I_10 (core 100 pts) — how many even stay 0-conflict?
    rng = np.random.default_rng(7)
    n_valid_p3 = 0
    for _ in range(200):
        s2 = rng.choice([-1/6, 0.0, 1/6], size=(10, 2))
        ph2 = rng.choice([-1/6, 0.0, 1/6], size=(10, 2))
        core = np.zeros((100, 4))
        for iu in range(10):
            for iv in range(10):
                core[10 * iu + iv, :2] = (I10_pts[iu] + s2[iv]) % 3.5
                core[10 * iu + iv, 2:] = (I10_pts[iv] + ph2[iu]) % 3.5
        dm = torus_dist_inf(core, core, 3.5)
        np.fill_diagonal(dm, 9.0)
        if dm.min() >= 1.0 - 1e-12:
            n_valid_p3 += 1
    print(f"  Random period-3 {{0, +-1/6}} twists on I_10 x I_10 staying 0-conflict: {n_valid_p3}/200")
    # Also test period-3 shift preserving ALL gap-1.0 coords via coordinate-wise sign check (simple single-coord shift by 1/6 on v=0..4):
    s_test = np.zeros((10, 2))
    s_test[0] = [1/6, 0.0]
    core_1 = np.zeros((100, 4))
    for iu in range(10):
        for iv in range(10):
            core_1[10 * iu + iv, :2] = (I10_pts[iu] + s_test[iv]) % 3.5
            core_1[10 * iu + iv, 2:] = I10_pts[iv] % 3.5
    dm1 = torus_dist_inf(core_1, core_1, 3.5); np.fill_diagonal(dm1, 9.0)
    print(f"  Single-fiber shift s[0]=(1/6,0): min_dist={dm1.min():.4f} (CONFLICT if < 1.0!)")
    # Check exact cavity harvest on UNTWISTED I_10 x I_10 (4D half-grid 7^4 = 2401 pts):
    g4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=float) * 0.5
    core0 = np.zeros((100, 4))
    for iu in range(10):
        for iv in range(10):
            core0[10 * iu + iv, :2] = I10_pts[iu]
            core0[10 * iu + iv, 2:] = I10_pts[iv]
    d_cav = torus_dist_inf(g4, core0, 3.5).min(axis=1)
    n_cav0 = int((d_cav >= 1.0 - 1e-12).sum())
    print(f"  Untwisted I_10 x I_10 half-grid cavities (before shift): {n_cav0}")
    # Check single-fiber shift s[0]=(+0.5, 0) (half-grid!) vs s[0]=(1/6, 0)
    s_hg = np.zeros((10, 2)); s_hg[0] = [0.5, 0.0]
    core_hg = np.zeros((100, 4))
    for iu in range(10):
        for iv in range(10):
            core_hg[10 * iu + iv, :2] = (I10_pts[iu] + s_hg[iv]) % 3.5
            core_hg[10 * iu + iv, 2:] = I10_pts[iv]
    dm_hg = torus_dist_inf(core_hg, core_hg, 3.5); np.fill_diagonal(dm_hg, 9.0)
    print(f"  Single-fiber half-grid shift s[0]=(0.5,0): min_dist={dm_hg.min():.4f}")

    # === PROBE 3: T2-C3-1 Voronoi cell-volume imbalance I_V(C) & E_p(C) ===
    print("\n=== PROBE 3: T2-C3-1 (Voronoi imbalance I_V & E_p + C_5^4 keyed-flat KILL CHECK!) ===")
    def voronoi_stats(pts: np.ndarray, L: float, grid_res: int, seed_mc: int = 0) -> dict:
        M, n = pts.shape
        if seed_mc == 0:
            # Exact uniform voxel grid (offset by 0.5/res to avoid ties on faces)
            axes = [(np.arange(grid_res) + 0.5) * (L / grid_res) for _ in range(n)]
            grid = np.array(list(itertools.product(*axes)), dtype=float)
        else:
            r = np.random.default_rng(seed_mc)
            grid = r.uniform(0.0, L, size=(grid_res, n))
        # Compute Voronoi assignment & L_inf distance (chunked for tiny RAM!)
        counts = np.zeros(M, dtype=np.int64)
        e8 = 0.0; e16 = 0.0; e32 = 0.0
        for start in range(0, len(grid), 2000):
            chunk = grid[start:start + 2000]
            dm = torus_dist_inf(chunk, pts, L)
            dmin = dm.min(axis=1)
            owner = dm.argmin(axis=1)
            np.add.at(counts, owner, 1)
            e8 += float(np.sum(dmin**8))
            e16 += float(np.sum(dmin**16))
            e32 += float(np.sum(dmin**32))
        ng = len(grid)
        vols = counts * (L**n / ng)
        v_mean = L**n / M
        I_V = float(np.mean((vols / v_mean - 1.0)**2))
        def zador(p: int) -> float:
            return (n / (p + n)) * ((v_mean**(1.0 / n) / 2.0)**p)
        return dict(
            M=M, n=n, v_mean=v_mean, I_V=I_V,
            E8=(e8 / ng) / zador(8), E16=(e16 / ng) / zador(16), E32=(e32 / ng) / zador(32),
            min_v=float(vols.min()), max_v=float(vols.max()),
        )

    # C_5^2 I_5 (exact tiling control: grid_res=20 -> 400 voxels)
    I5_pts = np.array([(t, (2*t)%5) for t in range(5)], dtype=float) * 0.5
    r_c5_2 = voronoi_stats(I5_pts, 2.5, 25)
    print(f"  C_5^2 I_5   (grid 25^2): I_V={r_c5_2['I_V']:.6f}, E8={r_c5_2['E8']:.2f}, E32={r_c5_2['E32']:.2f}, v=[{r_c5_2['min_v']:.3f},{r_c5_2['max_v']:.3f}]")

    # C_5^4 keyed-flat (M=25, L=2.5, MC 60k pts — CRITICAL calibration check!)
    kf_pts = np.array(c5_keyed_flat_4d(), dtype=float) * 0.5
    r_kf = voronoi_stats(kf_pts, 2.5, 60000, seed_mc=42)
    print(f"  C_5^4 kf    (MC  60k  ): I_V={r_kf['I_V']:.6f}, E8={r_kf['E8']:.2f}, E32={r_kf['E32']:.2f}, v=[{r_kf['min_v']:.3f},{r_kf['max_v']:.3f}]")

    # C_5^4 product I_5 x I_5 (should match I_V = 0!)
    I5_prod = np.array([(a[0], a[1], b[0], b[1]) for a in I5_pts for b in I5_pts], dtype=float)
    r_c5_4p = voronoi_stats(I5_prod, 2.5, 60000, seed_mc=42)
    print(f"  C_5^4 I5xI5 (MC  60k  ): I_V={r_c5_4p['I_V']:.6f}, E8={r_c5_4p['E8']:.2f}, E32={r_c5_4p['E32']:.2f}")

    # C_7^2 I_10 (exact grid 35^2 = 1225 voxels)
    r_c7_2 = voronoi_stats(I10_pts, 3.5, 35)
    print(f"  C_7^2 I_10  (grid 35^2): I_V={r_c7_2['I_V']:.6f}, E8={r_c7_2['E8']:.2f}, E32={r_c7_2['E32']:.2f}, v=[{r_c7_2['min_v']:.3f},{r_c7_2['max_v']:.3f}]")

    # C_7^4 I_10 x I_10 (product check: 1 + I_V should be (1 + 0.2041)^2 = 1.45 -> I_V ~ 0.45!)
    r_c7_4p = voronoi_stats(core0, 3.5, 60000, seed_mc=42)
    print(f"  C_7^4 I10^2 (MC  60k  ): I_V={r_c7_4p['I_V']:.6f} (pred (1+I_V)^2-1={(1+r_c7_2['I_V'])**2-1:.4f}), E8={r_c7_4p['E8']:.2f}, E32={r_c7_4p['E32']:.2f}")

    # C_7^3 I_33: orb 0, orb 103, deg1=0 jammed orb(s)!
    if len(orbits) == 1016:
        sample_o = [("orb_0", orbits[0][1]), ("orb_103", orbits[103][1])]
        for oid, vs, d2 in deg1_zeros:
            sample_o.append((f"deg1=0_o{oid}(d2={d2})", vs))
        # Also pick max deg1 orbit
        max_d1_idx = int(np.argmax(deg1_all))
        sample_o.append((f"max_d1={deg1_all[max_d1_idx]}_o{orbits[max_d1_idx][0]}", orbits[max_d1_idx][1]))
        print("\n=== PROBE 4: T2-C3-2 (deg1=0 jammed I_33 orbits vs fluid orbits) ===")
        for label, vs in sample_o:
            pts3 = V3[vs].astype(float) * 0.5
            rv = voronoi_stats(pts3, 3.5, 30000, seed_mc=42)
            # Compute h_I(x) variance & min_off on I^c at s = u1, 0.60!
            ind = np.zeros(343); ind[vs] = 1.0
            ext = np.ones(343, dtype=bool); ext[vs] = False
            W1u = np.eye(7)
            for i in range(7): W1u[i, (i+1)%7] = u1; W1u[i, (i-1)%7] = u1
            hu = np.kron(np.kron(W1u, W1u), W1u) @ ind
            W1s = np.eye(7)
            for i in range(7): W1s[i, (i+1)%7] = 0.60; W1s[i, (i-1)%7] = 0.60
            h6 = np.kron(np.kron(W1s, W1s), W1s) @ ind
            print(f"  {label:24s}: I_V={rv['I_V']:.4f}, E8={rv['E8']:.2f}, E32={rv['E32']:.1f}, std_h(u1)={np.std(hu[ext]):.4f}, min_h(0.6)={np.min(h6[ext]):.4f}, n<1(0.6)={int((h6[ext]<1).sum())}")

    # Linear crossing check from T2 memo
    print("\n=== PROBE 4b: T2 s_c(n) linear crossing arithmetic ===")
    slope = 0.255 / u1
    theta7 = 7.0 / (1.0 + 2.0 * u1)
    for lbl, r in [("n=2 (sqrt10)", math.sqrt(10)), ("n=3 (33^1/3)", 33**(1/3)), ("C23 (d=700)", 3.2588407547461085)]:
        delta = math.log(theta7 / r)
        print(f"  {lbl:14s}: delta={delta:.6f}, u1 + delta/slope = {u1 + delta/slope:.4f}")

    print(f"\nTotal runtime: {time.monotonic() - t0:.2f}s")


if __name__ == "__main__":
    main()
