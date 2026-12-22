#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast diagnostic exploration for Team Alpha-3D-Integral-A1 (Chunk 4)."""
from __future__ import annotations

import importlib.util
import itertools
import json
import math
import random
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
SCRIPTS_DIR = REPO_ROOT / "scripts"
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
CHUNK1_AUDIT = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py"
)
CHUNK3_A1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk3/alpha_a1_2d3d/script.py"
)
SEEDS1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)
SEEDS2 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
)
SEED_M33 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
)

for _p in (str(SCRIPTS_DIR), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


aa_audit = _load_mod("aa_audit_c4", CHUNK1_AUDIT)
c3 = _load_mod("c3_a1_c4", CHUNK3_A1)
import calibration_suite as cs  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402

TH7 = aa_audit.THETA7.to_float()


def get_b3_orbit(a: int, b: int, c: int, q: int) -> list[tuple[int, int, int]]:
    pts = set()
    for p in itertools.permutations((a, b, c)):
        for s0 in (1, -1):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    pts.add(((s0 * p[0]) % q, (s1 * p[1]) % q, (s2 * p[2]) % q))
    return sorted(pts)


def make_orb3_meta(q: int):
    half = (q - 1) // 2
    coords = []
    for a in range(half + 1):
        for b in range(a, half + 1):
            for c in range(b, half + 1):
                if c <= 1 and (a, b, c) != (0, 0, 0):
                    continue
                coords.append((a, b, c))
    images = [get_b3_orbit(a, b, c, q) for a, b, c in coords]
    mult = np.array([len(im) for im in images], dtype=np.float64)
    names = [f"{a}{b}{c}" for a, b, c in coords]
    cmap: dict[tuple[int, int, int], int] = {}
    for i, im in enumerate(images):
        for pt in im:
            cmap[pt] = i
    return names, coords, images, mult, cmap


ORB7_3_NAMES, ORB7_3_COORDS, ORB7_3_IMAGES, ORB7_3_MULT, ORB7_3_MAP = make_orb3_meta(7)
ORB5_3_NAMES, ORB5_3_COORDS, ORB5_3_IMAGES, ORB5_3_MULT, ORB5_3_MAP = make_orb3_meta(5)
assert len(ORB7_3_COORDS) == 17 and int(ORB7_3_MULT.sum()) == 343 - 26
assert len(ORB5_3_COORDS) == 7 and int(ORB5_3_MULT.sum()) == 125 - 26


def compute_code_e3d_sym(pts: list[tuple[int, ...]], q: int) -> np.ndarray:
    orb_images = ORB7_3_IMAGES if q == 7 else ORB5_3_IMAGES
    arr = np.asarray(pts, dtype=np.int32)
    M, d = arr.shape
    c = M / float(q ** d)
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(arr.T)] = 1.0
    p_phys = np.fft.ifftn(np.abs(np.fft.fftn(x)) ** 2).real / M
    e_avg = np.zeros(len(orb_images), dtype=np.float64)
    n_trip = 0
    for trip in itertools.combinations(range(d), 3):
        n_trip += 1
        A = p_phys
        for ax in range(d):
            if ax not in trip:
                A = np.roll(A, 1, axis=ax) + 2.0 * A + np.roll(A, -1, axis=ax)
        sl: list[Any] = [0] * d
        for ax in trip:
            sl[ax] = slice(None)
        mat = A[tuple(sl)] * c
        for oi, imgs in enumerate(orb_images):
            e_avg[oi] += sum(mat[a, b, cc] for a, b, cc in imgs) / len(imgs)
    e_avg /= n_trip
    return e_avg


def compute_code_b_shells(pts: list[tuple[int, ...]], q: int = 7) -> dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int32)
    M, d = arr.shape
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(arr.T)] = 1.0
    ph = (np.abs(np.fft.fftn(x)) ** 2) / M
    half = (q - 1) // 2
    idx_1d = np.array([min(k, q - k) for k in range(q)], dtype=np.int32)
    b_cnt = np.zeros((q,) * d, dtype=np.int32)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        b_cnt += (idx_1d.reshape(sh) == half)
    tot_nz = float(ph.sum() - ph[(0,) * d])
    shells = {}
    for b in range(d + 1):
        mask = b_cnt == b
        if b == 0:
            mask[(0,) * d] = False
        shells[f"b{b}"] = float(ph[mask].sum() / tot_nz)
    # Also compute exact Lovasz Q value ratio
    k_eigs_1d = ts.lovasz_eigs_1d(q)
    K_hat = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = q
        K_hat *= k_eigs_1d.reshape(sh)
    ph_nz = ph.copy()
    ph_nz[(0,) * d] = 0.0
    lov_lhs = float((K_hat * ph_nz).sum())
    lov_rhs = (q ** d) * (1.0 - M / (TH7 ** d))
    return {"b0": shells["b0"], "shells": shells, "lov_lhs": lov_lhs, "lov_rhs": lov_rhs, "lov_ratio": lov_lhs / max(lov_rhs, 1e-30)}


def build_pure_2pt_lp(d: int, rho: float, q: int = 7):
    r"""Build exact pure-2pt B_d-orbit LP:
       p_0=1, sum size*p = rho^d, p_edge=0, 0<=p<=1, p_hat>=0, clique-RLT (both sides).
       Also returns K_f, b0_row (sum_{xi in B0\{0}} mult_xi p_hat(xi) / (N - sigma)),
       E2d_rows (8 x no), E3d_rows (17 x no).
    """
    orbs, orb_idx, sizes = aa_audit.orbits_info(q, d)
    no = len(orbs)
    sizes_f = np.array(sizes, dtype=np.float64)
    i0 = orb_idx[(d, 0, 0, 0)]
    N = float(q ** d)
    sigma = rho ** d
    cval = sigma / N

    # Build exact float K matrix (p_hat[i] = K_f[i] @ p)
    # For small d (<=8), orbits_info(7, d) has size C(d+3, 3): d=4:35, 5:56, 6:84, 7:120, 8:165!
    # We compute K_f[i, j] = sum_{v in orb_j} cos(2pi * xi_i . v / q) via exact 1D-generating polynomial!
    # Fast and works for any d including d=8!
    half = (q - 1) // 2
    # For each xi_val in {0..half} and v_val in {0..half}, cos_sum:
    # if v_val == 0: 1; else 2 * cos(2pi * xi_val * v_val / q)
    # Generating function coefficient of (n0, n1, n2, n3) in prod_{a=0}^{half} (sum_{b=0}^{half} w_{a,b} t_b)^{c_a}
    w_ab = np.zeros((half + 1, half + 1), dtype=np.float64)
    for a in range(half + 1):
        for b in range(half + 1):
            if b == 0:
                w_ab[a, b] = 1.0
            else:
                w_ab[a, b] = 2.0 * math.cos(2.0 * math.pi * a * b / q)

    K_f = np.zeros((no, no), dtype=np.float64)
    for i, ci in enumerate(orbs):
        poly: dict[tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
        for a, cnt in enumerate(ci):
            for _ in range(cnt):
                new_poly: dict[tuple[int, int, int, int], float] = {}
                for key, val in poly.items():
                    for b in range(half + 1):
                        nk = list(key)
                        nk[b] += 1
                        nt = tuple(nk)
                        new_poly[nt] = new_poly.get(nt, 0.0) + val * w_ab[a, b]
                poly = new_poly
        for key, val in poly.items():
            K_f[i, orb_idx[key]] = val

    edge_idx = {i for i, o in enumerate(orbs) if i != i0 and sum(o[2:]) == 0}
    A_eq = [np.eye(no)[i0], sizes_f]
    b_eq = [1.0, sigma]
    for i in sorted(edge_idx):
        A_eq.append(np.eye(no)[i])
        b_eq.append(0.0)

    A_ub = []
    b_ub = []
    # p_hat >= 0
    for i in range(no):
        if i != i0:
            A_ub.append(-K_f[i])
            b_ub.append(0.0)
    # Signed clique RLT (both sides: b_w <= 1 and b_w >= (2^d+1) - 1/c)
    rows_comp = aa_audit.build_signed_clique_rows_int(q, d, orbs, orb_idx)
    b_lo_rlt = (2.0 ** d + 1.0) - (1.0 / cval)
    for r in np.array(rows_comp, dtype=np.float64):
        A_ub.append(r)
        b_ub.append(1.0)
        A_ub.append(-r)
        b_ub.append(-b_lo_rlt)

    # b0 fraction row: sum_{i in B0\{0}} sizes[i] * K_f[i] / (N - sigma)
    b0_idx = [i for i, o in enumerate(orbs) if i != i0 and o[3] == 0]
    b0_row = np.zeros(no, dtype=np.float64)
    for i in b0_idx:
        b0_row += sizes_f[i] * K_f[i]
    b0_row /= (N - sigma)

    # 2D slice rows (8 x no)
    E2d = c3.build_e2d_rows_orbs(d, orb_idx, rho)

    # 3D slice rows (17 x no)
    E3d = np.zeros((len(ORB7_3_COORDS), no), dtype=np.float64)
    for oi, (a, b, cc) in enumerate(ORB7_3_COORDS):
        for n1 in range(d - 2):
            n0 = (d - 3) - n1
            wt = math.comb(d - 3, n1) * (2 ** (d - 3)) * cval
            cnt = [n0, n1, 0, 0]
            cnt[a] += 1
            cnt[b] += 1
            cnt[cc] += 1
            E3d[oi, orb_idx[tuple(cnt)]] += wt

    # 1D Delta_5 rows
    def ef_row(t: int) -> np.ndarray:
        row = np.zeros(no, dtype=float)
        for n1 in range(d):
            n0 = (d - 1) - n1
            wt = math.comb(d - 1, n1) * (2 ** (d - 1)) * cval
            cvec = [n0, n1, 0, 0]
            cvec[t] += 1
            row[orb_idx[tuple(cvec)]] += wt
        return row
    r1, r2, r3 = ef_row(0), ef_row(2), ef_row(3)
    A1_ub = np.array([
        -(r1 - 2.0 * r2 + r3),
        -(2.0 * r1 - r2 - 4.0 * r3),
        (2.0 * r1 - r2 - r3),
        (r1 - r2 - r3),
    ], dtype=np.float64)
    b1_ub = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=np.float64)

    return {
        "orbs": orbs, "orb_idx": orb_idx, "sizes": sizes_f, "K_f": K_f,
        "A_eq": np.array(A_eq), "b_eq": np.array(b_eq),
        "A_ub": np.array(A_ub), "b_ub": np.array(b_ub),
        "A1_ub": A1_ub, "b1_ub": b1_ub,
        "b0_row": b0_row, "E2d": E2d, "E3d": E3d,
        "N": N, "sigma": sigma,
    }


def solve_pure_2pt(d: int, rho: float, V7: np.ndarray, use_1d: bool = False, use_2d: bool = True, obj_mode: str = "feas"):
    sysd = build_pure_2pt_lp(d, rho)
    no = len(sysd["orbs"])
    A_ub = sysd["A_ub"]
    b_ub = sysd["b_ub"]
    if use_1d:
        A_ub = np.vstack([A_ub, sysd["A1_ub"]])
        b_ub = np.concatenate([b_ub, sysd["b1_ub"]])
    if use_2d:
        K = V7.shape[0]
        A_eq = np.vstack([
            np.hstack([sysd["A_eq"], np.zeros((sysd["A_eq"].shape[0], K))]),
            np.hstack([sysd["E2d"], -V7.T]),
            np.hstack([np.zeros((1, no)), np.ones((1, K))]),
        ])
        b_eq = np.concatenate([sysd["b_eq"], np.zeros(8), [1.0]])
        A_ub_e = np.hstack([A_ub, np.zeros((A_ub.shape[0], K))])
        bounds = [(0.0, 1.0)] * no + [(0.0, None)] * K
        c_obj = np.zeros(no + K)
    else:
        A_eq, b_eq, A_ub_e = sysd["A_eq"], sysd["b_eq"], A_ub
        bounds = [(0.0, 1.0)] * no
        c_obj = np.zeros(no)

    if obj_mode == "min_b0":
        c_obj[:no] = sysd["b0_row"]
    elif obj_mode == "max_b0":
        c_obj[:no] = -sysd["b0_row"]
    elif isinstance(obj_mode, np.ndarray):
        c_obj[:no] = sysd["E3d"].T @ (343.0 * ORB7_3_MULT * obj_mode)

    res = linprog(c_obj, A_ub=A_ub_e, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if not res.success:
        return False, None, sysd
    p = res.x[:no]
    return True, {"val": float(res.fun), "p": p, "b0": float(sysd["b0_row"] @ p), "n3d": 343.0 * ORB7_3_MULT * (sysd["E3d"] @ p), "n2d": 49.0 * c3.ORB7_MULT * (sysd["E2d"] @ p)}, sysd


def sample_c7_3_is(n_random: int = 8000, seed: int = 42) -> tuple[np.ndarray, dict[int, int]]:
    """Fast diverse sampling of C_7^3 independent sets (exact 0-conflict)."""
    rng = random.Random(seed)
    N = 343
    pts = list(itertools.product(range(7), repeat=3))
    p_idx = {v: i for i, v in enumerate(pts)}
    # Closed neighborhood bitmask (Python int of 343 bits!)
    nb_mask = [0] * N
    for i, v in enumerate(pts):
        m = 0
        for s in itertools.product((-1, 0, 1), repeat=3):
            u = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7, (v[2] + s[2]) % 7)
            m |= 1 << p_idx[u]
        nb_mask[i] = m
    # Precompute orbit index matrix for pair (i, j)
    pair_orb = np.full((N, N), -1, dtype=np.int8)
    for i, u in enumerate(pts):
        for j, v in enumerate(pts):
            dvec = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7, (v[2] - u[2]) % 7)
            oi = ORB7_3_MAP.get(dvec)
            if oi is not None:
                pair_orb[i, j] = oi

    all_mask = (1 << N) - 1
    seen: set[tuple[int, ...]] = set()
    by_sz: dict[int, int] = {}

    def add_is(sel: list[int]):
        vec = [0] * 17
        for a in sel:
            row = pair_orb[a]
            for b in sel:
                oi = int(row[b])
                vec[oi] += 1
        t = tuple(vec)
        if t not in seen:
            seen.add(t)
            by_sz[len(sel)] = by_sz.get(len(sel), 0) + 1

    # 1. Include M=33 seed + random deletions down to 0
    seed_pts = c3.load_code_pts(SEED_M33)
    c3.verify_code_zero_conflict(seed_pts, 7)
    seed_idx = [p_idx[tuple(p)] for p in seed_pts]
    add_is(seed_idx)
    for _ in range(300):
        s = seed_idx[:]
        rng.shuffle(s)
        for k in range(len(s)):
            add_is(s[:k])

    # 2. Include product sets C_7^1 x C_7^2 (sizes up to 3*10 = 30!)
    # Load all max-10 shapes? Just construct known size-10 C_7^2 sets by greedy
    for i1 in [(0, 2, 4), (0, 2, 5), (0, 2), (0,)]:
        for _ in range(50):
            # Greedy C_7^2
            rem = list(range(49))
            rng.shuffle(rem)
            sel2 = []
            used = set()
            for x in rem:
                r, c = x // 7, x % 7
                if (r, c) in used:
                    continue
                sel2.append((r, c))
                for dr in (-1, 0, 1):
                    for dc in (-1, 0, 1):
                        used.add(((r + dr) % 7, (c + dc) % 7))
            sel3 = [p_idx[(a, b, c)] for a in i1 for (b, c) in sel2]
            add_is(sel3)

    # 3. Random maximal independent sets + 1-for-1/1-for-2 local swaps
    for trial in range(n_random):
        avail = all_mask
        sel = []
        while avail:
            # Pick random bit in avail
            bits = []
            tmp = avail
            while tmp:
                lsb = tmp & -tmp
                bits.append(lsb.bit_length() - 1)
                tmp ^= lsb
            v = rng.choice(bits)
            sel.append(v)
            avail &= ~nb_mask[v]
        # Occasionally do greedy expansion via 1-remove / 2-add!
        if trial % 4 == 0:
            for _ in range(8):
                # Find any vertex blocked by exactly 1 element of sel
                blk = [0] * len(sel)
                sel_mask = 0
                for a in sel:
                    sel_mask |= 1 << a
                improved = False
                for idx_a, a in enumerate(sel):
                    rest = sel_mask ^ (1 << a)
                    # Build forbidden mask of rest
                    forb = 0
                    for b in sel:
                        if b != a:
                            forb |= nb_mask[b]
                    cand_m = all_mask & ~forb & ~sel_mask
                    cands = []
                    tmp = cand_m
                    while tmp:
                        lsb = tmp & -tmp
                        cands.append(lsb.bit_length() - 1)
                        tmp ^= lsb
                    # Look for non-adjacent pair in cands
                    found = None
                    for ci in range(len(cands)):
                        u = cands[ci]
                        pair_m = cand_m & ~nb_mask[u]
                        if pair_m:
                            v = (pair_m & -pair_m).bit_length() - 1
                            found = (u, v)
                            break
                    if found is not None:
                        sel.pop(idx_a)
                        sel.extend(found)
                        improved = True
                        break
                if not improved:
                    break
        add_is(sel)

    # 4. Also SA starting from seed_M33 with random swaps (staying at size 32, 33, 31, 30)
    for _ in range(400):
        sel = seed_idx[:]
        if rng.random() < 0.7:
            sel.pop(rng.randrange(len(sel)))
        if rng.random() < 0.4:
            sel.pop(rng.randrange(len(sel)))
        for _step in range(30):
            forb = 0
            for a in sel:
                forb |= nb_mask[a]
            # 1-for-1 swap
            idx_a = rng.randrange(len(sel))
            a = sel[idx_a]
            forb_wo = 0
            for j, b in enumerate(sel):
                if j != idx_a:
                    forb_wo |= nb_mask[b]
            cand_m = all_mask & ~forb_wo
            bits = []
            tmp = cand_m
            while tmp:
                lsb = tmp & -tmp
                bits.append(lsb.bit_length() - 1)
                tmp ^= lsb
            v = rng.choice(bits)
            sel[idx_a] = v
            if _step % 5 == 0:
                add_is(sel)

    # Include empty set
    seen.add((0,) * 17)
    arr = np.array(sorted(seen), dtype=np.int64)
    return arr, by_sz


def main():
    t0 = time.perf_counter()
    pts7_int, V7, _ = c3.enum_p2_c7sq()
    print(f"Loaded P_2(C_7^2): {len(V7)} vecs", flush=True)

    # 1. Verify C_5^4 keyed-flat and C_7^d witnesses in 3D + Goal B b0 check!
    print("\n=== REAL CODES: 3D DENSITY + b0 SHELLS ===", flush=True)
    c5kf = cs.c5_nonlinear_keyed_flat_4d()
    e5_3 = compute_code_e3d_sym(c5kf, 5)
    print(f"C5_4_keyed_flat (M=25): 125*e1_3d={125*e5_3[0]:.4f}/10, n3d={(125*ORB5_3_MULT*e5_3).round(2).tolist()}", flush=True)

    real_codes = [
        ("C7_d3_M33", SEED_M33),
        ("d4_M108", SEEDS1 / "d4_M108.txt"),
        ("d5_M367", SEEDS1 / "d5_M367.txt"),
        ("d6_M1118", SEEDS1 / "d6_M1118.txt"),
        ("d6_M1120", SEEDS2 / "d6_M1120.json"),
        ("d7_M3686", SEEDS1 / "d7_M3686.txt"),
        ("d8_M12143", SEEDS1 / "d8_M12143.txt"),
    ]
    real_n3d = {}
    for nm, path in real_codes:
        pts = c3.load_code_pts(path)
        c3.verify_code_zero_conflict(pts, 7)
        d = len(pts[0]); M = len(pts); rho = M ** (1.0 / d)
        e3 = compute_code_e3d_sym(pts, 7)
        n3 = 343.0 * ORB7_3_MULT * e3
        real_n3d[nm] = n3
        if d <= 7:
            bs = compute_code_b_shells(pts, 7)
            print(f"  {nm:10s} (d={d}, rho={rho:.5f}): 343*e1={n3[0]:.3f}/33  b0={bs['b0']:.5f}  b1={bs['shells']['b1']:.4f}  lov_ratio={bs['lov_ratio']:.4f}", flush=True)
        else:
            print(f"  {nm:10s} (d={d}, rho={rho:.5f}): 343*e1={n3[0]:.3f}/33", flush=True)

    # 2. Goal B: min b0 floor in pure-2pt LP at d=4..8 across base, +1D, +2D_P2!
    print("\n=== GOAL B: b0 FLOOR IN PURE-2PT LP (d=4..8) ===", flush=True)
    for d in (4, 5, 6, 7, 8):
        for label, r_val in [("3.250", 3.25), ("3.280", 3.28), ("3.300", 3.30), ("3.305", 3.305), ("3.310", 3.31), ("th", TH7)]:
            ok_b, rb, _ = solve_pure_2pt(d, r_val, V7, use_1d=False, use_2d=False, obj_mode="min_b0")
            ok_p, rp, _ = solve_pure_2pt(d, r_val, V7, use_1d=False, use_2d=True, obj_mode="min_b0")
            ok_m, rm, _ = solve_pure_2pt(d, r_val, V7, use_1d=False, use_2d=True, obj_mode="max_b0")
            b_s = f"{rb['b0']:.5f}" if ok_b else "INFEAS "
            p_s = f"{rp['b0']:.5f}" if ok_p else "INFEAS "
            m_s = f"{rm['b0']:.5f}" if ok_m else "INFEAS "
            print(f"  d={d} rho={label:5s}: min_b0(base)={b_s}  min_b0(+P2)={p_s}  max_b0(+P2)={m_s}", flush=True)

    # 3. Sample C_7^3 IS and test LP separation of d=5,6,7,8 pure-2pt+P2 pseudo-moments!
    print("\n=== SAMPLING C_7^3 IS & TESTING 3D SEPARATION ===", flush=True)
    sample_int, by_sz = sample_c7_3_is(n_random=6000, seed=42)
    print(f"  Sampled {len(sample_int)} unique 3D 2pt vectors; max |I|={int(sample_int[:,0].max())}; sizes >= 28: { {k: by_sz[k] for k in sorted(by_sz) if k >= 28} }", flush=True)
    V3_samp = sample_int / (343.0 * ORB7_3_MULT[None, :])

    # Verify real codes are inside conv(V3_samp) or check gap
    for nm, n3 in real_n3d.items():
        dist, _, _ = c3.separate_conv(n3 / (343.0 * ORB7_3_MULT), V3_samp)
        print(f"  Real code {nm:10s} L1_dist to sample conv: {dist:.3e}", flush=True)

    # Check pseudo-moments at d=6, 7, 8 rho=vartheta!
    for d in (6, 7, 8):
        ok, rp, sysd = solve_pure_2pt(d, TH7, V7, use_1d=True, use_2d=True, obj_mode="feas")
        print(f"\n  d={d} rho=th feas={ok}  343*e1_3d={rp['n3d'][0]:.4f}/33", flush=True)
        # Minimize L1 distance of E3d @ p to conv(V3_samp) OVER ALL feasible pseudo-moments p!
        no = len(sysd["orbs"])
        K2 = len(V7)
        K3 = len(V3_samp)
        m3 = 17
        A_ub = np.vstack([sysd["A_ub"], sysd["A1_ub"]])
        b_ub = np.concatenate([sysd["b_ub"], sysd["b1_ub"]])
        A_eq = np.vstack([
            np.hstack([sysd["A_eq"], np.zeros((sysd["A_eq"].shape[0], K2 + K3 + 2 * m3))]),
            np.hstack([sysd["E2d"], -V7.T, np.zeros((8, K3 + 2 * m3))]),
            np.hstack([np.zeros((1, no)), np.ones((1, K2)), np.zeros((1, K3 + 2 * m3))]),
            np.hstack([sysd["E3d"], np.zeros((m3, K2)), -V3_samp.T, np.eye(m3), -np.eye(m3)]),
            np.hstack([np.zeros((1, no + K2)), np.ones((1, K3)), np.zeros((1, 2 * m3))]),
        ])
        b_eq = np.concatenate([sysd["b_eq"], np.zeros(8), [1.0], np.zeros(m3), [1.0]])
        A_ub_e = np.hstack([A_ub, np.zeros((A_ub.shape[0], K2 + K3 + 2 * m3))])
        c_obj = np.concatenate([np.zeros(no + K2 + K3), np.ones(2 * m3)])
        bounds = [(0.0, 1.0)] * no + [(0.0, None)] * (K2 + K3 + 2 * m3)
        r = linprog(c_obj, A_ub=A_ub_e, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        assert r.success
        print(f"    MIN L1_dist(E3d @ p, conv(sample)) over ALL feasible d={d}@th: {r.fun:.6e}", flush=True)
        if r.fun > 1e-9:
            eq_st = sysd["A_eq"].shape[0] + 8 + 1
            a_e = -np.asarray(r.eqlin.marginals[eq_st : eq_st + m3], dtype=float)
            a_n = a_e / (343.0 * ORB7_3_MULT)
            a_n /= np.max(np.abs(a_n))
            b_n = float(np.max(sample_int @ a_n))
            n_opt = 343.0 * ORB7_3_MULT * (sysd["E3d"] @ r.x[:no])
            print(f"    Separating direction a_n (orbits {ORB7_3_NAMES}):")
            print(f"      {np.round(a_n, 4).tolist()}")
            print(f"      sample_max={b_n:.5f}, pseudo_val={float(n_opt @ a_n):.5f}, viol={float(n_opt @ a_n - b_n):+.5f}")
            print(f"      n_opt={np.round(n_opt, 3).tolist()}")
            vals = sample_int @ a_n
            top = np.argsort(-vals)[:3]
            for ti in top:
                print(f"      tight sample |I|={sample_int[ti,0]:2d} val={vals[ti]:.5f} n={sample_int[ti].tolist()}")
    print(f"\nElapsed: {time.perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
