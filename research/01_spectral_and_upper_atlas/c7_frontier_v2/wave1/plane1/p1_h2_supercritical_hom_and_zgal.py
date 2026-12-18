#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Hypothesis P1-H2.v1:
1. Super-Critical (m, n) = (5, 3) Nonlinear Homomorphism & Induced-Subgraph Fiber Aliasing:
   - Exact Lovasz fractional-cover ceiling |U| <= floor(theta_7^8) = 14,678 (87.33%) for ANY
     homomorphism C_7^{box 5}[U] -> complement(C_7^{box 3}).
   - Linear near-homomorphism classification (min |B(pi)| = 2 -> |U_lin| = 7,203 = 42.86%) +
     nonlinear local recoloring escape check.
   - Induced-subgraph fiber aliasing under 5 classes of linear surjections pi: Z_7^5 -> Z_7^3
     across witness_k5_367.json (367), U5_lin (343), I2xI3 (330), Adv_ShiftOrbit_5D, and
     random maximal 5D independent sets, testing the exact Lovasz fiber-aliasing identity and
     exact non-convex box-aliasing upper bound alpha(C_7^5) <= theta_7^3 * Lambda_alias(pi).
2. Strictly Non-Convex Binary-Indicator (f in {0,1}) & L^1-Weighted n_2-Compensated Z_Gal
   Spectral-Spill Constraints Past k=3:
   - Exact all-k Galois-modulus proof of max_IS_in_Z_Gal(C_7^k) = 0 vs C_5^{2m}.
   - Full calibration & Rule #1 scaling census on C5_sq, C5^4_lin25, C5^4_nonlin25,
     C5^6_lin125, C5^6_nonlin125, I2..I7, C7^4_shift(105), C7_sq^2(100), C7_sq^3(1000).
   - Exact binary-indicator MILPs at k=3 (all 62 active pairs) AND k=4 shift-reduced
     (s=(1,2,3,1) anchored on C7^4_shift(105)) for n_2-compensated L^1 active spill.
   (Strictly avoiding retired 2-pt W28.3, 1-copy Galois W28.4, S17.2-S17.3, standalone B17.1.)

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_h2_supercritical_hom_and_zgal.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from ortools.sat.python import cp_model
from scipy.fft import fftn, ifftn
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
D6_WITNESS_PATH = Path(
    "/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json"
)

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7  # 7 / TH7
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0
GAMMA1_7 = float(TILDE_G7[1])  # 0.8019377358...
GAMMA2_7 = float(TILDE_G7[2])  # 0.3568958679...

C0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))  # 1 / phi = (sqrt(5)-1)/2
Z1_5 = 1.0 + 2.0 * C0_5  # sqrt(5)
COS5 = np.cos(2.0 * math.pi * np.arange(5) / 5.0)
TILDE_G5 = np.array([1.0 + 2.0 * C0_5 * COS5[k] for k in range(5)], dtype=np.float64) / Z1_5
TILDE_G5[2] = 0.0
TILDE_G5[3] = 0.0


def process_mem_mib() -> tuple[float, float]:
    hwm_kib = 0.0
    peak_kib = 0.0
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm_kib = float(line.split()[1])
            elif line.startswith("VmPeak:"):
                peak_kib = float(line.split()[1])
    return hwm_kib / 1024.0, peak_kib / 1024.0


# ---------------------------------------------------------------------------
# Zero-Edge Exact Witness Verifiers & Builders
# ---------------------------------------------------------------------------

def verify_indep_cycle_power(words: np.ndarray, m: int) -> None:
    """Zero-float exact verification that `words` is an independent set of C_m^{box k}."""
    arr = np.asarray(words, dtype=np.int64)
    assert arr.ndim == 2 and len(arr) > 0
    k = arr.shape[1]
    assert np.all((arr >= 0) & (arr < m))
    pows = (m ** np.arange(k - 1, -1, -1, dtype=np.int64))
    codes = arr @ pows
    assert len(np.unique(codes)) == len(arr), "Duplicate vertices in witness!"
    N = m ** k
    if N <= 1_000_000:
        present = np.zeros(N, dtype=bool)
        present[codes] = True
        shifts = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
        shifts = shifts[np.any(shifts != 0, axis=1)]
        bs = max(1, min(len(arr), 256))
        for i0 in range(0, len(arr), bs):
            blk = arr[i0 : i0 + bs]
            nbr_codes = np.zeros((len(blk), len(shifts)), dtype=np.int64)
            for c in range(k):
                nbr_codes += ((blk[:, None, c] + shifts[None, :, c]) % m) * pows[c]
            assert not np.any(present[nbr_codes.ravel()]), f"Edge conflict in C_{m}^{k}!"
    else:
        for i in range(len(arr)):
            diff = np.abs(arr[i + 1 :] - arr[i])
            diff = np.minimum(diff, m - diff)
            assert not np.any(np.all(diff <= 1, axis=1)), f"Edge conflict at row {i}"


def build_c5_linear_code(k_blocks: int) -> np.ndarray:
    pts = []
    for coeffs in itertools.product(range(5), repeat=k_blocks):
        w = []
        for c in coeffs:
            w.extend([c % 5, (2 * c) % 5])
        pts.append(w)
    arr = np.array(pts, dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_c5_nonlin_25() -> np.ndarray:
    c2 = [(c, (2 * c) % 5) for c in range(5)]
    shifts = [(0, 0), (1, 0), (0, 2), (2, 3), (4, 1)]
    pts = [[a[0], a[1], (b[0] + shifts[idx][0]) % 5, (b[1] + shifts[idx][1]) % 5]
           for idx, a in enumerate(c2) for b in c2]
    arr = np.array(pts, dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_c5_nonlin_125() -> np.ndarray:
    c2 = [(c, (2 * c) % 5) for c in range(5)]
    rng = np.random.default_rng(23)
    sh_b = [tuple(int(x) for x in rng.integers(0, 5, size=2)) for _ in range(5)]
    sh_c = [tuple(int(x) for x in rng.integers(0, 5, size=2)) for _ in range(25)]
    pts = []
    for ia, a in enumerate(c2):
        sb = sh_b[ia]
        for ib, b in enumerate(c2):
            b2 = ((b[0] + sb[0]) % 5, (b[1] + sb[1]) % 5)
            sc = sh_c[5 * ia + ib]
            for c in c2:
                pts.append([a[0], a[1], b2[0], b2[1], (c[0] + sc[0]) % 5, (c[1] + sc[1]) % 5])
    arr = np.array(pts, dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_shift_symmetric_c7_p4(shift_vec: tuple[int, int, int, int] = (1, 2, 3, 1)) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build exact C7^4_shift(105) via 343-coset CP-SAT; also return (reps, bad_adj)."""
    m = 7
    s = np.array(shift_vec, dtype=np.int64)
    reps = np.array([(0, b, c, d) for b in range(m) for c in range(m) for d in range(m)], dtype=np.int64)
    t_vals = np.arange(m, dtype=np.int64)[:, None] * s[None, :]
    d = (reps[:, None, :] - reps[None, :, :]) % m
    bad = np.zeros((len(reps), len(reps)), dtype=bool)
    for t in range(m):
        dt = (d - t_vals[t][None, None, :]) % m
        lee = np.minimum(dt, m - dt)
        bad |= np.all(lee <= 1, axis=2)
    np.fill_diagonal(bad, False)
    cp = cp_model.CpModel()
    x = [cp.NewBoolVar(f"x{i}") for i in range(len(reps))]
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if bad[i, j]:
                cp.Add(x[i] + x[j] <= 1)
    cp.Add(x[0] == 1)
    cp.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 2304
    solver.parameters.max_time_in_seconds = 5.0
    st = solver.Solve(cp)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    chosen = [i for i in range(len(reps)) if solver.Value(x[i]) == 1]
    assert len(chosen) == 15, f"Expected 15 cosets (105 pts), got {len(chosen)}"
    words = np.array([((reps[i] + t * s) % m).tolist() for i in chosen for t in range(m)], dtype=np.int64)
    verify_indep_cycle_power(words, 7)
    return words, reps, bad


def f7_rank(M: np.ndarray) -> int:
    A = (M.copy() % 7).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), None)
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, 7)) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def f7_nullspace(H: np.ndarray) -> np.ndarray:
    m, n = H.shape
    A = (H.copy() % 7).astype(np.int64)
    pivs = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), None)
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, 7)) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivs.append(c)
        r += 1
    free = [c for c in range(n) if c not in pivs]
    B = np.zeros((len(free), n), dtype=np.int64)
    for idx, fc in enumerate(free):
        B[idx, fc] = 1
        for ri, pc in enumerate(pivs):
            B[idx, pc] = (-A[ri, fc]) % 7
    assert np.all((H @ B.T) % 7 == 0)
    return B


def build_u5_linear_343() -> np.ndarray:
    """Exact 3D edge-free linear subspace U_5 <= F_7^5 of size 7^3 = 343 (rate 3.2141)."""
    # Known exact 3D edge-free code in F_7^5: dual H of size (2, 5) with no vector in {0,1,6}^5 \ {0}
    e5 = np.array([v for v in itertools.product((0, 1, 6), repeat=5) if any(v)], dtype=np.int64)
    rng = np.random.default_rng(505)
    for _ in range(10000):
        H = rng.integers(0, 7, size=(2, 5), dtype=np.int64)
        if f7_rank(H) != 2:
            continue
        if not np.any(np.all((e5 @ H.T) % 7 == 0, axis=1)):
            B = f7_nullspace(H)
            coeffs = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
            pts = (coeffs @ B) % 7
            verify_indep_cycle_power(pts, 7)
            return pts
    raise RuntimeError("Failed to construct U5_lin_343")


def build_adv_shift_5d(shift_vec: tuple[int, int, int, int, int] = (1, 2, 3, 1, 2), seed: int = 510) -> np.ndarray:
    """Adversarial shift-invariant 5D independent set along Z_7 * shift_vec (2401 cosets -> greedy + 2-opt)."""
    s = np.array(shift_vec, dtype=np.int64)
    reps = np.array([(0, b, c, d, e) for b in range(7) for c in range(7) for d in range(7) for e in range(7)], dtype=np.int64)
    N = len(reps)  # 2401
    pows = np.array([343, 49, 7, 1], dtype=np.int64)
    # Build conflict shift offsets in 4D rep coords (b,c,d,e):
    # (0, r) ~ (t*s0, r' + t*s[1:]) iff t*s0 in {0,1,6} and |(r - r' - t*s[1:])|_7 <= 1
    bad_offs = set()
    for t in range(7):
        d0 = (t * int(s[0])) % 7
        if min(d0, 7 - d0) <= 1:
            for d_rest in itertools.product((-1, 0, 1), repeat=4):
                off = tuple(((int(t * s[j + 1]) + d_rest[j]) % 7) for j in range(4))
                if off != (0, 0, 0, 0):
                    bad_offs.add(off)
    offs_arr = np.array(sorted(bad_offs), dtype=np.int64)
    rng = np.random.default_rng(seed)
    best_chosen: list[int] = []
    for trial in range(40):
        order = rng.permutation(N)
        blocked = np.zeros(N, dtype=bool)
        chosen = []
        for idx in order.tolist():
            if blocked[idx]:
                continue
            chosen.append(idx)
            r = reps[idx, 1:]
            nbrs = ((r[None, :] + offs_arr) % 7) @ pows
            blocked[nbrs] = True
            blocked[idx] = True
        if len(chosen) > len(best_chosen):
            best_chosen = chosen
    words = np.array([((reps[i] + t * s) % 7).tolist() for i in best_chosen for t in range(7)], dtype=np.int64)
    verify_indep_cycle_power(words, 7)
    return words


def build_random_max_is_5d(seed: int) -> np.ndarray:
    """Deterministic randomized greedy maximal independent set in C_7^{box 5}."""
    N = 7 ** 5
    pows = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    pts = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    box = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    rng = np.random.default_rng(seed)
    order = rng.permutation(N)
    blocked = np.zeros(N, dtype=bool)
    chosen = []
    for idx in order.tolist():
        if blocked[idx]:
            continue
        chosen.append(idx)
        nbrs = ((pts[idx][None, :] + box) % 7) @ pows
        blocked[nbrs] = True
    words = pts[chosen]
    verify_indep_cycle_power(words, 7)
    return words


# ---------------------------------------------------------------------------
# PART A: Super-Critical (5, 3) Homomorphism & Induced-Subgraph Fiber Aliasing
# ---------------------------------------------------------------------------

def part_a_supercritical_5_3() -> dict[str, Any]:
    print("=== Part A: Super-Critical (m, n) = (5, 3) Nonlinear Homomorphism & Fiber Aliasing ===")
    t0 = time.perf_counter()
    slope_crit = math.log(TH7) / math.log(7.0 / TH7)
    vbar_5 = (7.0 / TH7) ** 5
    th7_3 = TH7 ** 3
    th7_5 = TH7 ** 5
    max_U_spectral_ub = int(math.floor((7 ** 5) * th7_3 / vbar_5))  # floor(TH7^8) = 14,678
    assert abs((7 ** 5) * th7_3 / vbar_5 - (TH7 ** 8)) < 1e-8

    # 1. Search linear surjections pi: F_7^5 -> F_7^3 minimizing |B(pi)| = |{e in E_5: pi(e) in {-1,0,1}^3}|
    e5 = np.array([v for v in itertools.product((0, 1, 6), repeat=5) if any(v)], dtype=np.int64)  # (242, 5)
    # Candidate pool of strong rows (each row hits {-1,0,1} on as few e5 as possible)
    rng = np.random.default_rng(5301)
    # All weight-5 & weight-4 canonical rows (first entry 1) or targeted sample of 1200 rows:
    row_pool = []
    # Include all rows of form (1, a, b, c, d) with entries in {1,2,3,4,5,6} sampled + structured
    for _ in range(1500):
        row_pool.append(rng.integers(0, 7, size=5, dtype=np.int64))
    # Also include Cycle 35's (3,2) building-block rows padded & shifted
    row_pool.extend([
        np.array([1, 1, 3, 0, 0]), np.array([2, 4, 1, 0, 0]), np.array([0, 0, 1, 1, 3]),
        np.array([0, 0, 2, 4, 1]), np.array([1, 2, 3, 1, 2]), np.array([1, 3, 2, 4, 5]),
        np.array([1, 1, 2, 3, 5]), np.array([1, 2, 4, 1, 3]), np.array([1, 3, 5, 2, 6]),
    ])
    R_mat = np.unique(np.array(row_pool, dtype=np.int64), axis=0)
    R_mat = R_mat[np.any(R_mat != 0, axis=1)]
    vals_r = (R_mat @ e5.T) % 7
    small_r = ((vals_r == 0) | (vals_r == 1) | (vals_r == 6))  # (M, 242)
    # Sort rows by fewest small_r entries (smallest weight rows first)
    r_cnt = np.sum(small_r, axis=1)
    top_idx = np.argsort(r_cnt)[:140]
    R_top = R_mat[top_idx]
    S_top = small_r[top_idx]  # (140, 242) bool

    # Fast bitmask search over triples (r1, r2, r3) using 4 x uint64 bitsets for 242 edges!
    n_t = len(R_top)
    bits = np.zeros((n_t, 4), dtype=np.uint64)
    for e_i in range(242):
        w_i = e_i // 64
        b_i = np.uint64(1 << (e_i % 64))
        bits[S_top[:, e_i], w_i] |= b_i

    min_B = 242
    best_M_hom = None
    best_B_edges = None
    # Check all pairs (i, j) with small pairwise overlap <= 30, then best k
    pair_and = np.bitwise_and(bits[:, None, :], bits[None, :, :])  # (140, 140, 4)
    # Precompute popcount LUT for 16-bit chunks
    pop16 = np.array([bin(x).count("1") for x in range(65536)], dtype=np.int32)

    def popcount_arr(u64_arr: np.ndarray) -> np.ndarray:
        a = u64_arr
        c = pop16[a & np.uint64(0xFFFF)]
        c += pop16[(a >> np.uint64(16)) & np.uint64(0xFFFF)]
        c += pop16[(a >> np.uint64(32)) & np.uint64(0xFFFF)]
        c += pop16[(a >> np.uint64(48)) & np.uint64(0xFFFF)]
        return np.sum(c, axis=-1)

    pair_cnt = popcount_arr(pair_and)
    for i in range(n_t):
        js = np.where((np.arange(n_t) > i) & (pair_cnt[i] <= 34))[0]
        for j in js.tolist():
            p_ij = pair_and[i, j]
            tri_and = np.bitwise_and(bits[j + 1 :], p_ij[None, :])
            t_cnts = popcount_arr(tri_and)
            if len(t_cnts) == 0:
                continue
            k_rel = int(np.argmin(t_cnts))
            c_min = int(t_cnts[k_rel])
            if c_min < min_B:
                k = j + 1 + k_rel
                M_cand = np.vstack([R_top[i], R_top[j], R_top[k]])
                if f7_rank(M_cand) == 3:
                    min_B = c_min
                    best_M_hom = M_cand
                    img = (e5 @ M_cand.T) % 7
                    b_mask = np.all((img == 0) | (img == 1) | (img == 6), axis=1)
                    best_B_edges = e5[b_mask]
                    if min_B == 2:
                        break
        if min_B == 2:
            break

    assert best_M_hom is not None and best_B_edges is not None and min_B == len(best_B_edges)
    # Linear coverage for |B(pi)| = 2: Cayley graph with generators {+-e*} is 7^4 disjoint C_7's -> max U_lin = 3 * 7^4 = 7203
    lin_hom_U_size = 3 * (7 ** 4) if min_B == 2 else None

    # 2. Nonlinear local-recoloring escape test around best_M_hom (if min_B == 2):
    # Can ANY single vertex x in Z_7^5 be recolored to c' in Z_7^3 avoiding {-1,0,1}^3 + pi(x + e) for all e in E_5?
    # Note: by translation symmetry of linear pi, the forbidden colors around x=0 are:
    #   Forb = union_{e in E_5} (pi(e) + {-1,0,1}^3) mod 7 (when all neighbors keep linear color pi)!
    #   Wait: if we keep U of size k out of 7 along each e*-cycle (e.g., 4 of 7, dropping 3 vertices per cycle),
    #   can a 4th vertex on the cycle be nonlinearly recolored to avoid its retained neighbors?
    recolor_info: dict[str, Any] = {}
    if min_B == 2:
        e_star = best_B_edges[0]
        # Compute image pi(E_5 \ {+-e*}) in Z_7^3:
        other_e = np.array([e for e in e5 if not (np.array_equal(e, e_star) or np.array_equal(e, (-e_star) % 7))], dtype=np.int64)
        img_other = (other_e @ best_M_hom.T) % 7  # (240, 3)
        # Check which colors c' in Z_7^3 have L_inf(c' - img_other) >= 2 for ALL 240 non-cycle neighbors!
        pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
        valid_c = []
        for c_pt in pts3:
            diff = np.abs(img_other - c_pt[None, :])
            diff = np.minimum(diff, 7 - diff)
            if np.all(np.any(diff >= 2, axis=1)):
                valid_c.append(c_pt.tolist())
        # Also test recoloring when ONLY a subset S_keep of the 7 cycle phases {0,1,2,3,4,5,6} is kept on ALL cycles
        # (Wait: if we drop 2 vertices per cycle -> 5/7 = 71.4% of Z_7^5, how many neighbors of x=0 survive?)
        # Specifically: keep phases {0, 2, 4} (size 3, linear-safe!) + try adding phase 5 with nonlinear color!
        # Wait: every e in E_5 shifts the e*-cycle phase? Depends on a functional psi(e) with psi(e*)=1.
        # Pick any linear functional psi in F_7^5 with psi . e_star == 1 mod 7!
        nz_j = int(np.where(e_star != 0)[0][0])
        psi = np.zeros(5, dtype=np.int64)
        psi[nz_j] = pow(int(e_star[nz_j]), -1, 7)
        phase_e = (e5 @ psi) % 7  # phase shift of each edge e in E_5!
        # Test keeping phases P_keep = {0, 2, 4} (linear) + phase 5 (recolored to c_new), verifying exact 0-violation!
        # For a vertex x at phase 5, its neighbor x + e is kept iff (5 + phase_e) % 7 in {0, 2, 4, 5}!
        # For (5 + phase_e) in {0, 2, 4}, neighbor has linear color pi(x) + pi(e); we need c_new - pi(e) not in {-1,0,1}^3!
        # For (5 + phase_e) == 5 (i.e. phase_e == 0), neighbor ALSO has phase 5 so color pi(x)+pi(e)+(c_new-0) -> diff is pi(e) (already safe since e != +-e*!).
        best_nonlin_phases = 3
        best_nonlin_detail = "none"
        for keep_lin in [(0, 2, 4), (0, 2, 5)]:
            for extra_p in range(7):
                if extra_p in keep_lin:
                    continue
                lin_nbr_mask = np.isin((extra_p + phase_e) % 7, keep_lin)
                lin_nbr_img = (e5[lin_nbr_mask] @ best_M_hom.T) % 7
                # Check if any constant shift delta_c in Z_7^3 avoids {-1,0,1}^3 + lin_nbr_img!
                for dc_pt in pts3:
                    diff = np.abs(lin_nbr_img - dc_pt[None, :])
                    diff = np.minimum(diff, 7 - diff)
                    if np.all(np.any(diff >= 2, axis=1)):
                        best_nonlin_phases = 4
                        best_nonlin_detail = f"lin_phases={list(keep_lin)} + extra_phase={extra_p} shifted by {dc_pt.tolist()}"
                        break
                if best_nonlin_phases == 4:
                    break
            if best_nonlin_phases == 4:
                break

        recolor_info = {
            "e_star": e_star.tolist(),
            "pi_e_star": ((e_star @ best_M_hom.T) % 7).tolist(),
            "n_valid_recolors_vs_all_240_nbrs": len(valid_c),
            "valid_recolors_all_240": valid_c,
            "best_covariant_nonlin_phases_of_7": best_nonlin_phases,
            "best_covariant_nonlin_U_size": int(best_nonlin_phases * (7 ** 4)),
            "best_covariant_nonlin_coverage": float(best_nonlin_phases / 7.0),
            "detail": best_nonlin_detail,
        }

    print(
        f"  [(5,3) Hom Ceiling] slope=5/3={5/3:.4f} > crit={slope_crit:.6f} | "
        f"spectral max |U| <= {max_U_spectral_ub}/16807 ({max_U_spectral_ub/16807:.4%}) | "
        f"min |B(pi_lin)|={min_B}/242 (U_lin={lin_hom_U_size}, nonlin_phases={recolor_info.get('best_covariant_nonlin_phases_of_7')}/7)"
    )

    # 3. Build 5D Independent-Set Test Suite (all independently zero-edge verified!)
    I5_367 = np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=np.int64)
    verify_indep_cycle_power(I5_367, 7)
    I2_10 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    I3_33 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    I2_x_I3 = np.array([a.tolist() + b.tolist() for a in I2_10 for b in I3_33], dtype=np.int64)
    verify_indep_cycle_power(I2_x_I3, 7)
    U5_lin = build_u5_linear_343()
    Adv_shift = build_adv_shift_5d((1, 2, 3, 1, 2), seed=510)
    Rand_1 = build_random_max_is_5d(seed=521)
    Rand_2 = build_random_max_is_5d(seed=522)

    is_suite = [
        ("I5_367", I5_367),
        ("U5_lin_343", U5_lin),
        ("I2_x_I3_330", I2_x_I3),
        ("Adv_Shift5D", Adv_shift),
        ("Rand_MaxIS_1", Rand_1),
        ("Rand_MaxIS_2", Rand_2),
    ]

    # 4. Build 5 Classes of Linear Surjections pi: F_7^5 -> F_7^3
    M_coord = np.array([[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0]], dtype=np.int64)
    # Dense-kernel surjection: kernel K = span((1,1,0,0,0), (0,1,1,1,0)) -> nullspace of K gives 3x5 M
    K_dense = np.array([[1, 1, 0, 0, 0], [0, 1, 1, 1, 0]], dtype=np.int64)
    M_dense_ker = f7_nullspace(K_dense)
    assert M_dense_ker.shape == (3, 5) and f7_rank(M_dense_ker) == 3

    # Min-c(W) dual rowspace surjection (Cor G13b forces c(row(M)) > 0 since 3*3=9 > 5!)
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)[1:]
    best_cw_M = None
    best_cw_val = 1e9
    rng_s = np.random.default_rng(5302)
    for _ in range(400):
        Mc = rng_s.integers(0, 7, size=(3, 5), dtype=np.int64)
        if f7_rank(Mc) != 3:
            continue
        dw = (c3 @ Mc) % 7
        has34 = np.any((dw == 3) | (dw == 4), axis=1)
        assert not bool(np.all(has34))  # Cor G13b sanity check!
        cw = float(np.sum(np.prod(TILDE_G7[dw[~has34]], axis=1)))
        if cw < best_cw_val:
            best_cw_val = cw
            best_cw_M = Mc

    # Adversarial shift-collapsing surjection for Adv_Shift5D: pi((1,2,3,1,2)) == 0!
    K_adv = np.array([[1, 2, 3, 1, 2], [0, 1, 0, 1, 1]], dtype=np.int64)
    M_adv_shift = f7_nullspace(K_adv)
    assert M_adv_shift.shape == (3, 5)

    named_surj = [
        ("coord_proj", M_coord),
        ("min_conflict_hom", best_M_hom),
        ("min_cW_dual", best_cw_M),
        ("dense_kernel", M_dense_ker),
        ("shift_collapsing", M_adv_shift),
    ]
    # Also 20 random full-rank surjections across Gr(3, 5; F_7)
    rand_surjs = []
    while len(rand_surjs) < 20:
        Mr = rng_s.integers(0, 7, size=(3, 5), dtype=np.int64)
        if f7_rank(Mr) == 3:
            rand_surjs.append(Mr)

    # Precompute 3D Lovasz dual kernel D3 on Z_7^3: d_1^{\otimes 3}(y)
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    d1_7 = np.array([1.0, C0_7, 0.0, 0.0, 0.0, 0.0, C0_7], dtype=np.float64)
    d3_grid = np.einsum("i,j,k->ijk", d1_7, d1_7, d1_7)  # (7,7,7)
    tg3_grid = np.einsum("i,j,k->ijk", TILDE_G7, TILDE_G7, TILDE_G7)
    tg3_grid[0, 0, 0] = 0.0  # exclude DC

    # Precompute 5D FFTs of all ISs in is_suite for exact spectral verification
    is_fhat_sq: dict[str, np.ndarray] = {}
    for name_is, pts_is in is_suite:
        f5 = np.zeros((7,) * 5, dtype=np.float64)
        f5[tuple(pts_is[:, j] for j in range(5))] = 1.0
        is_fhat_sq[name_is] = np.abs(fftn(f5, workers=1)) ** 2

    def analyze_surjection_on_is(M: np.ndarray, pts_is: np.ndarray, fhat5_sq: np.ndarray) -> dict[str, Any]:
        proj = (pts_is @ M.T) % 7  # (|I|, 3)
        w = np.zeros((7, 7, 7), dtype=np.float64)
        np.add.at(w, (proj[:, 0], proj[:, 1], proj[:, 2]), 1.0)
        sz = len(pts_is)
        # Exact quadratic aliasing form Q_alias = sum_{y1,y2} w(y1) w(y2) d_1^{\otimes 3}(y1 - y2)
        w_hat = fftn(w, workers=1)
        d3_hat = fftn(d3_grid, workers=1)
        Q_alias = float(np.real(np.sum(np.abs(w_hat) ** 2 * d3_hat)) / 343.0)
        # Verify against exact dual-subspace spectral formula:
        # Q_alias == |I|^2 / TH7^3 + (1/TH7^3) * sum_{w in A_3 \ {0}} tg3(w) |f_hat_5(M^T w)|^2
        pull_w = (pts3 @ M) % 7  # (343, 5)
        pull_p2 = fhat5_sq[tuple(pull_w[:, j] for j in range(5))].reshape((7, 7, 7))
        Q_spec = (sz ** 2 + float(np.sum(tg3_grid * pull_p2))) / th7_3
        assert abs(Q_alias - Q_spec) < 1e-8 * max(1.0, Q_alias), f"Aliasing identity mismatch: {Q_alias} vs {Q_spec}"

        # Per-point local aliasing load: conv(w, d3)[y] for each x in I
        loc_field = np.real(ifftn(w_hat * d3_hat, workers=1))
        loc_vals = loc_field[proj[:, 0], proj[:, 1], proj[:, 2]]
        # Exact intra-fiber collisions
        w_int = w.ravel().astype(np.int64)
        same_pairs = int(np.sum(w_int * (w_int - 1) // 2))
        return {
            "size_I": int(sz),
            "nonempty_fibers": int(np.sum(w_int > 0)),
            "collision_fibers_ge2": int(np.sum(w_int >= 2)),
            "max_fiber": int(np.max(w_int)),
            "same_fiber_coll_density": float(same_pairs / sz),
            "Q_alias": float(Q_alias),
            "R_alias_ratio": float(Q_alias / (sz * sz / th7_3)),
            "mean_local_alias": float(np.mean(loc_vals)),
            "max_local_alias": float(np.max(loc_vals)),
            "implied_bound_if_max_held": float(th7_3 * float(np.max(loc_vals))),
        }

    # Exact kernel alpha(C_7^5[K]) and exact box-aliasing upper bound Lambda_alias(pi) via CP-SAT / LP!
    def compute_surjection_structural_bounds(label_s: str, M: np.ndarray) -> dict[str, Any]:
        img_e = (e5 @ M.T) % 7
        n_B = int(np.sum(np.all((img_e == 0) | (img_e == 1) | (img_e == 6), axis=1)))
        K_basis = f7_nullspace(M)  # (2, 5)
        c2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
        K_pts = (c2 @ K_basis) % 7  # (49, 5)
        # Exact alpha(C_7^5[K]) via small 49-var CP-SAT
        diffK = np.abs(K_pts[:, None, :] - K_pts[None, :, :])
        diffK = np.minimum(diffK, 7 - diffK)
        adjK = np.all(diffK <= 1, axis=2)
        np.fill_diagonal(adjK, False)
        n_edges_K = int(np.sum(adjK)) // 2
        if n_edges_K == 0:
            alpha_K = 49
        else:
            cp = cp_model.CpModel()
            xv = [cp.NewBoolVar(f"k{i}") for i in range(49)]
            for i in range(49):
                for j in range(i + 1, 49):
                    if adjK[i, j]:
                        cp.Add(xv[i] + xv[j] <= 1)
            cp.Maximize(sum(xv))
            sol = cp_model.CpSolver()
            sol.parameters.num_search_workers = 1
            sol.parameters.max_time_in_seconds = 3.0
            st = sol.Solve(cp)
            assert st == cp_model.OPTIMAL
            alpha_K = int(round(sol.ObjectiveValue()))

        # Construct induced box subgraph G_box = C_7^5[pi^{-1}({-1,0,1}^3) \ N(0)] (with 0 forced IN)
        # Find right inverse R of M (M @ R == I_3 mod 7) so pi^{-1}(y) = y @ R.T + K_pts!
        A_m = M.copy() % 7
        pivs = []
        r = 0
        for c in range(5):
            piv = next((i for i in range(r, 3) if A_m[i, c] != 0), None)
            if piv is None:
                continue
            A_m[[r, piv]] = A_m[[piv, r]]
            A_m[r] = (A_m[r] * pow(int(A_m[r, c]), -1, 7)) % 7
            for i in range(3):
                if i != r and A_m[i, c] != 0:
                    A_m[i] = (A_m[i] - A_m[i, c] * A_m[r]) % 7
            pivs.append(c)
            r += 1
        M_piv = M[:, pivs] % 7
        # Invert 3x3 M_piv mod 7
        aug = np.hstack([M_piv, np.eye(3, dtype=np.int64)])
        for i in range(3):
            piv = next(rr for rr in range(i, 3) if aug[rr, i] != 0)
            aug[[i, piv]] = aug[[piv, i]]
            aug[i] = (aug[i] * pow(int(aug[i, i]), -1, 7)) % 7
            for rr in range(3):
                if rr != i and aug[rr, i] != 0:
                    aug[rr] = (aug[rr] - aug[rr, i] * aug[i]) % 7
        R_inv = np.zeros((5, 3), dtype=np.int64)
        R_inv[pivs, :] = aug[:, 3:] % 7
        assert np.array_equal((M @ R_inv) % 7, np.eye(3, dtype=np.int64))

        # Enumerate all 27 * 49 = 1323 points in pi^{-1}({-1,0,1}^3), keep only non-neighbors of 0!
        box3 = np.array(list(itertools.product((0, 1, 6), repeat=3)), dtype=np.int64)  # (27, 3)
        cand_pts = []
        cand_wts = []
        for y in box3:
            wt_y = float(d3_grid[y[0], y[1], y[2]])
            base_x = (y @ R_inv.T) % 7
            fib = (base_x[None, :] + K_pts) % 7
            # Exclude 0 and all neighbors of 0 (L_inf <= 1)
            lee0 = np.minimum(fib, 7 - fib)
            ok = np.any(lee0 >= 2, axis=1)
            for p_row in fib[ok]:
                cand_pts.append(p_row)
                cand_wts.append(wt_y)
        cand_arr = np.array(cand_pts, dtype=np.int64)
        wts_arr = np.array(cand_wts, dtype=np.float64)
        n_box_verts = len(cand_arr)
        # Compute a valid LOWER BOUND on Lambda_alias(pi) via greedy weighted IS on G_box (plus 1.0 for origin 0):
        # Remember: if Lambda_alias_LB > TH7^2 = 11.006916, then TH7^3 * Lambda_alias(pi) > TH7^5 PROVES
        # local box-aliasing CANNOT force a sub-TH7^5 drop for this surjection pi!
        order_w = np.argsort(-wts_arr)
        sel_idx = []
        for idx in order_w.tolist():
            p = cand_arr[idx]
            conflict = False
            for s_i in sel_idx:
                df = np.abs(p - cand_arr[s_i])
                if np.all(np.minimum(df, 7 - df) <= 1):
                    conflict = True
                    break
            if not conflict:
                sel_idx.append(idx)
        lambda_greedy_lb = 1.0 + float(np.sum(wts_arr[sel_idx]))

        # Also construct explicit 8-corner / non-zero weight-ordered greedy + randomized 30-trial LB!
        best_lb = lambda_greedy_lb
        r_loc = np.random.default_rng(5399 + n_B)
        for _ in range(25):
            scores = wts_arr * r_loc.uniform(0.65, 1.35, size=n_box_verts)
            ord_r = np.argsort(-scores)
            s_cur = []
            for idx in ord_r.tolist():
                p = cand_arr[idx]
                conflict = False
                for s_i in s_cur:
                    df = np.abs(p - cand_arr[s_i])
                    if np.all(np.minimum(df, 7 - df) <= 1):
                        conflict = True
                        break
                if not conflict:
                    s_cur.append(idx)
            val_cur = 1.0 + float(np.sum(wts_arr[s_cur]))
            if val_cur > best_lb:
                best_lb = val_cur

        # Also test explicit 8-corner + origin construction for coord_proj (proven 0-edge IS in G_box!):
        # Put 0 at origin (wt=1), and at each of the 8 mutually non-adjacent corners {-1, +1}^3 put
        # the 9 nonzero points of witness_k2_10 shifted to avoid N[0] in Z_7^2 (1 + 8*9*c0^3 = 13.3064 > TH7^2!).
        if label_s == "coord_proj":
            I2_loc = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
            # Shift I2 so (0, 0) in I2_loc -> the other 9 points avoid N[(0,0)] in C_7^2!
            I2_s0 = (I2_loc - I2_loc[0][None, :]) % 7
            I2_nz = I2_s0[np.any(I2_s0 != 0, axis=1)]
            assert len(I2_nz) == 9
            corner_pts = [[0, 0, 0, 0, 0]]
            for c0, c1, c2 in itertools.product((1, 6), repeat=3):
                for q2 in I2_nz:
                    corner_pts.append([c0, c1, c2, int(q2[0]), int(q2[1])])
            corner_arr = np.array(corner_pts, dtype=np.int64)
            verify_indep_cycle_power(corner_arr, 7)
            corner_wt = 1.0 + 8.0 * 9.0 * (C0_7 ** 3)
            if corner_wt > best_lb:
                best_lb = corner_wt

        return {
            "surj_label": label_s,
            "M": M.tolist(),
            "n_B_conflicts": n_B,
            "kernel_edges": n_edges_K,
            "alpha_kernel": alpha_K,
            "box_non_nbr_verts": n_box_verts,
            "lambda_alias_lb": float(best_lb),
            "theta3_times_lambda_lb": float(th7_3 * best_lb),
            "exceeds_th7_5_provably": bool(th7_3 * best_lb > th7_5 + 1e-6),
        }

    surj_reports = []
    for s_lbl, M_s in named_surj:
        st_b = compute_surjection_structural_bounds(s_lbl, M_s)
        per_is = {}
        for name_is, pts_is in is_suite:
            per_is[name_is] = analyze_surjection_on_is(M_s, pts_is, is_fhat_sq[name_is])
        st_b["per_is"] = per_is
        surj_reports.append(st_b)
        i5_m = per_is["I5_367"]
        print(
            f"  [Surj {s_lbl:16s}] |B|={st_b['n_B_conflicts']:3d} a(K)={st_b['alpha_kernel']:2d} | "
            f"I5: coll={i5_m['same_fiber_coll_density']:.3f} R_alias={i5_m['R_alias_ratio']:.4f} "
            f"max_loc={i5_m['max_local_alias']:.3f} | Lambda_LB={st_b['lambda_alias_lb']:.3f} "
            f"(th3*LB={st_b['theta3_times_lambda_lb']:.1f} > th5={th7_5:.1f}: {st_b['exceeds_th7_5_provably']})"
        )

    # Random surjection Grassmannian summary on I5_367 and U5_lin_343
    rand_i5_R = []
    rand_i5_coll = []
    rand_u5_R = []
    rand_max_loc_i5 = []
    for Mr in rand_surjs:
        r_i5 = analyze_surjection_on_is(Mr, I5_367, is_fhat_sq["I5_367"])
        r_u5 = analyze_surjection_on_is(Mr, U5_lin, is_fhat_sq["U5_lin_343"])
        rand_i5_R.append(r_i5["R_alias_ratio"])
        rand_i5_coll.append(r_i5["same_fiber_coll_density"])
        rand_u5_R.append(r_u5["R_alias_ratio"])
        rand_max_loc_i5.append(r_i5["max_local_alias"])

    # G1 Calibration on C5^4_lin25 & C5^4_nonlin25 under (4, 2) coordinate projection:
    c5_lin25 = build_c5_linear_code(2)
    c5_nl25 = build_c5_nonlin_25()
    d1_5 = np.array([1.0, C0_5, 0.0, 0.0, C0_5], dtype=np.float64)
    d2_5 = np.outer(d1_5, d1_5)
    d2_5_hat = fftn(d2_5, workers=1)
    c5_calib = {}
    for lbl5, pts5 in [("C5^4_lin25", c5_lin25), ("C5^4_nonlin25", c5_nl25)]:
        w5 = np.zeros((5, 5), dtype=np.float64)
        np.add.at(w5, (pts5[:, 0], pts5[:, 1]), 1.0)
        Q5 = float(np.real(np.sum(np.abs(fftn(w5, workers=1)) ** 2 * d2_5_hat)) / 25.0)
        R5 = Q5 / (len(pts5) ** 2 / (TH5 ** 2))
        assert abs(R5 - 1.0) < 1e-10, f"C5 G1 aliasing calibration failed on {lbl5}: R5={R5}"
        c5_calib[lbl5] = {"Q_alias": Q5, "R_alias_ratio": R5, "max_fiber": int(np.max(w5))}
    print(f"  [C5 (4,2) G1 Calib] C5^4_lin25 R_alias={c5_calib['C5^4_lin25']['R_alias_ratio']:.8f}, C5^4_nonlin25 R_alias={c5_calib['C5^4_nonlin25']['R_alias_ratio']:.8f}")

    return {
        "critical_slope": slope_crit,
        "slope_5_3": 5.0 / 3.0,
        "vbar_C7_5": vbar_5,
        "theta_C7_3": th7_3,
        "theta_C7_5": th7_5,
        "proved_spectral_max_U_ub": max_U_spectral_ub,
        "proved_spectral_max_U_frac": max_U_spectral_ub / float(7 ** 5),
        "min_linear_conflicts_B": min_B,
        "best_linear_hom_M": best_M_hom.tolist(),
        "lin_hom_U_size": lin_hom_U_size,
        "nonlinear_local_recolor": recolor_info,
        "named_surjections": surj_reports,
        "random_20_surj_summary": {
            "I5_R_alias_min_med_max": [float(np.min(rand_i5_R)), float(np.median(rand_i5_R)), float(np.max(rand_i5_R))],
            "I5_coll_density_min_med_max": [float(np.min(rand_i5_coll)), float(np.median(rand_i5_coll)), float(np.max(rand_i5_coll))],
            "I5_max_local_alias_min_med_max": [float(np.min(rand_max_loc_i5)), float(np.median(rand_max_loc_i5)), float(np.max(rand_max_loc_i5))],
            "U5_R_alias_min_med_max": [float(np.min(rand_u5_R)), float(np.median(rand_u5_R)), float(np.max(rand_u5_R))],
        },
        "c5_4_2_g1_calib": c5_calib,
        "elapsed_s": float(time.perf_counter() - t0),
    }


# ---------------------------------------------------------------------------
# PART B: Non-Convex Binary-Indicator & L^1 n_2-Compensated Z_Gal Spill Past k=3
# ---------------------------------------------------------------------------

def verify_all_k_galois_modulus_theorem() -> dict[str, Any]:
    """Verify exact minimal polynomial & Galois conjugates of TH7 proving TH7^k not in Q for ALL k >= 1,
    hence max_IS_in_Z(C_7^k) == max_IS_in_Z_Gal(C_7^k) == 0 unconditionally for EVERY k >= 1!
    """
    # Exact conjugates of TH7 = 7*cos(pi/7)/(1 + cos(pi/7)) under Gal(Q(cos(pi/7))/Q):
    conjs = [7.0 * math.cos(j * math.pi / 7.0) / (1.0 + math.cos(j * math.pi / 7.0)) for j in (1, 3, 5)]
    # Minimal polynomial of TH7: x^3 + 7 x^2 - 49 x + 49? Let's compute elementary symmetric polys!
    e1 = sum(conjs)
    e2 = conjs[0] * conjs[1] + conjs[1] * conjs[2] + conjs[0] * conjs[2]
    e3 = conjs[0] * conjs[1] * conjs[2]
    # Check exact integers!
    c2_int = int(round(-e1))
    c1_int = int(round(e2))
    c0_int = int(round(-e3))
    for r in conjs:
        val = r ** 3 + c2_int * (r ** 2) + c1_int * r + c0_int
        assert abs(val) < 1e-10, f"Minpoly eval error: {val}"
    abs_conjs = sorted([abs(r) for r in conjs])
    assert abs_conjs[1] - abs_conjs[0] > 1.0 and abs_conjs[2] - abs_conjs[1] > 1.0
    return {
        "conjugates_TH7": conjs,
        "abs_conjugates_sorted": abs_conjs,
        "minpoly_coeffs_x3_x2_x1_x0": [1, c2_int, c1_int, c0_int],
        "distinct_moduli_proved": True,
        "all_k_max_IS_in_Z_Gal_zero": True,
    }


def analyze_binary_zgal_witness(name: str, m: int, k: int, pts: np.ndarray) -> dict[str, Any]:
    """Compute strictly non-convex binary-indicator physical defects and L^1-weighted n_2-compensated
    Z_Gal spectral-spill statistics on an independent set I subset C_m^{box k} (m in {5, 7}).
    """
    verify_indep_cycle_power(pts, m)
    sz = len(pts)
    N = m ** k
    shape = (m,) * k
    f = np.zeros(shape, dtype=np.float64)
    f[tuple(pts[:, j] for j in range(k))] = 1.0
    f_hat = fftn(f, workers=1)
    p2 = np.abs(f_hat) ** 2
    assert abs(float(np.sum(p2)) - N * sz) < 1e-5

    grid = np.indices(shape, dtype=np.int8)
    c_cls = np.minimum(grid, m - grid)
    if m == 7:
        n1 = np.sum(c_cls == 1, axis=0)
        n2 = np.sum(c_cls == 2, axis=0)
        n3 = np.sum(c_cls == 3, axis=0)
        z_mask = n3 >= 1
        z_gal = (n1 >= 1) & (n2 >= 1) & (n3 >= 1)
        a_mask = (n3 == 0) & ((n1 + n2) > 0)
        th_m = TH7
        tg_1d = TILDE_G7
        g1, g2 = GAMMA1_7, GAMMA2_7
    else:
        assert m == 5
        n1 = np.sum(c_cls == 1, axis=0)
        n2 = np.sum(c_cls == 2, axis=0)
        n3 = np.zeros(shape, dtype=np.int8)
        z_mask = n2 >= 1
        z_gal = (n1 >= 1) & (n2 >= 1)
        a_mask = (n2 == 0) & (n1 > 0)
        th_m = TH5
        tg_1d = TILDE_G5
        g1, g2 = float(TILDE_G5[1]), 1.0  # no intermediate class on C_5

    # Exact Lovasz active conservation identity check
    tg_prod = np.ones(shape, dtype=np.float64)
    for ax in range(k):
        sl = [None] * k
        sl[ax] = slice(None)
        tg_prod *= tg_1d[tuple(sl)]
    gap_rhs = (float(np.sum(tg_prod[a_mask] * p2[a_mask]))) / (sz * sz)
    gap_lhs = (th_m ** k) / sz - 1.0
    assert abs(gap_rhs - gap_lhs) < 1e-7, f"Lovasz gap identity error on {name}: {gap_rhs} vs {gap_lhs}"

    E_norm = p2 / (N * sz)
    E_Z = float(np.sum(E_norm[z_mask]))
    E_Z_Gal = float(np.sum(E_norm[z_gal]))
    E_A = float(np.sum(E_norm[a_mask]))
    mean_n2_A = float(np.sum(n2[a_mask] * E_norm[a_mask]) / E_A) if (m == 7 and E_A > 1e-14) else 0.0

    # Strictly non-convex physical-space binary-indicator projections: g_Z = f_0 + P_Z(f), f_A = P_A(f)
    fZ_hat = np.where(z_mask, f_hat, 0.0j)
    fZ_phys = np.real(ifftn(fZ_hat, workers=1))
    gZ_phys = (sz / float(N)) + fZ_phys
    fA_phys = f - gZ_phys

    # Physical-space strictly non-quadratic binary defects (normalized by |I|):
    # (1) dist(gZ(x), {0, 1}) = min(|gZ(x)|, |1 - gZ(x)|)
    dist_bin = np.minimum(np.abs(gZ_phys), np.abs(1.0 - gZ_phys))
    D1_bin = float(np.sum(dist_bin)) / sz
    # (2) exact idempotence defect |gZ(x)*(1 - gZ(x))|
    D_quad = float(np.sum(np.abs(gZ_phys * (1.0 - gZ_phys)))) / sz
    # (3) L^1 norm of active physical residual ||f_A||_1 / |I| (strictly upper-bounds D1_bin!)
    L1_fA_phys = float(np.sum(np.abs(fA_phys))) / sz
    assert D1_bin <= L1_fA_phys + 1e-10

    # Bilinear spill P_A(f_Z^2) in Fourier space
    fZ_sq_hat = fftn(fZ_phys * fZ_phys, workers=1)
    # Note: FFT convention has f_hat(w) = sum_x f(x) e^{-2pi i w.x / m}, so ||h||_2^2 = (1/N) sum |h_hat|^2
    abs_fA_hat = np.abs(f_hat[a_mask])
    abs_spill_hat = np.abs(fZ_sq_hat[a_mask])
    n1_a = n1[a_mask].astype(np.float64)
    n2_a = n2[a_mask].astype(np.float64)

    comp_metrics = {}
    for beta in (0.0, 0.5, 1.0):
        w_beta = (g1 ** n1_a) * ((g2 ** (1.0 - beta)) ** n2_a) if m == 7 else (g1 ** n1_a)
        # L^2 compensated spill: sum w_beta |hat(f_Z^2)|^2 / (N * |I|)
        S2_b = float(np.sum(w_beta * (abs_spill_hat ** 2))) / (N * sz)
        # L^1 compensated spill (Wiener-normalized by |I| and N*|I|) [strictly non-2-point!]
        S1_wiener = float(np.sum(w_beta * abs_spill_hat)) / sz
        S1_b = S1_wiener / N
        # L^1 compensated active amplitude (per-|I| spectral L1 and Wiener-scaled)
        L1_per_I = float(np.sum(w_beta * abs_fA_hat)) / sz
        L1_b = L1_per_I / N
        comp_metrics[f"beta_{beta:.1f}"] = {
            "S2_spill": S2_b,
            "S1_spill_L1_over_NI": S1_b,
            "S1_spill_L1_over_I": S1_wiener,
            "L1_active_amp_over_NI": L1_b,
            "L1_active_amp_over_I": L1_per_I,
        }

    return {
        "name": name,
        "m": m,
        "k": k,
        "size": sz,
        "rate": float(sz ** (1.0 / k)),
        "lovasz_gap": float(gap_lhs),
        "E_Z": E_Z,
        "E_Z_Gal": E_Z_Gal,
        "E_A": E_A,
        "mean_n2_on_A": mean_n2_A,
        "D1_bin_over_I": D1_bin,
        "D_quad_over_I": D_quad,
        "L1_fA_phys_over_I": L1_fA_phys,
        "n2_compensated": comp_metrics,
    }


def run_k3_and_k4_binary_milps(shift105_pts: np.ndarray, shift_reps: np.ndarray, shift_bad: np.ndarray) -> dict[str, Any]:
    """Exact non-convex binary-indicator MILPs for full n_2-compensated L^1 active spill:
    1. k=3 full C_7^3 (343 binary vars, ALL 62 conjugate active pairs in Z^c \\ {0}), beta in {0.0, 1.0}, s in {28, 30, 32, 33}.
    2. k=4 shift-invariant C_7^4 modulo s=(1,2,3,1) (343 binary coset vars, ALL active pairs in s^perp cap (Z^c \\ {0})),
       anchored on C7^4_shift(105) (m_cosets in {13, 14, 15} -> |I| in {91, 98, 105}).
    """
    out: dict[str, Any] = {"k3_full_62modes": [], "k4_shift_s1231": []}

    # --- 1. k=3 Full 62-mode MILP ---
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    p3_idx = {tuple(p.tolist()): i for i, p in enumerate(pts3)}
    # 343 2x2x2 cube cliques characterize ALL independent sets of C_7^3 exactly!
    A_cube = np.zeros((343, 343), dtype=np.float64)
    for r_i, (a, b, c) in enumerate(itertools.product(range(7), repeat=3)):
        for da, db, dc in itertools.product((0, 1), repeat=3):
            A_cube[r_i, p3_idx[((a + da) % 7, (b + db) % 7, (c + dc) % 7)]] = 1.0

    # All 62 conjugate active pairs in Z^c \ {0} = {0,1,2,5,6}^3 \ {0}
    act3 = []
    seen3 = set()
    for w in itertools.product((0, 1, 2, 5, 6), repeat=3):
        if w == (0, 0, 0) or w in seen3:
            continue
        wn = tuple((-x) % 7 for x in w)
        seen3.add(w)
        seen3.add(wn)
        act3.append(w)
    assert len(act3) == 62

    def solve_binary_l1_milp(
        pts_mat: np.ndarray,
        clq_rows: np.ndarray,
        modes: list[tuple[int, ...]],
        beta: float,
        s_target: int,
        time_lim: float,
        mult_scale: float = 1.0,
    ) -> dict[str, Any]:
        n_v = len(pts_mat)
        n_m = len(modes)
        tot_v = n_v + 2 * n_m
        weights = []
        for w in modes:
            c_c = [min(x, 7 - x) for x in w]
            n1_w = sum(1 for x in c_c if x == 1)
            n2_w = sum(1 for x in c_c if x == 2)
            weights.append((GAMMA1_7 ** n1_w) * ((GAMMA2_7 ** (1.0 - beta)) ** n2_w))
        c_obj = np.zeros(tot_v, dtype=np.float64)
        for mi, wt in enumerate(weights):
            c_obj[n_v + 2 * mi] = wt
            c_obj[n_v + 2 * mi + 1] = wt

        n_clq = len(clq_rows)
        n_ineq = n_clq + 4 * n_m
        # Build sparse constraint matrix for speed & low memory
        from scipy.sparse import lil_matrix
        A_sp = lil_matrix((n_ineq + 1, tot_v), dtype=np.float64)
        for ri in range(n_clq):
            cols = np.where(clq_rows[ri] > 0.5)[0]
            A_sp[ri, cols] = 1.0
        row_cur = n_clq
        for mi, w in enumerate(modes):
            ang = 2.0 * math.pi * (pts_mat @ np.array(w, dtype=np.int64)) / 7.0
            cv = np.cos(ang) * mult_scale
            sv = np.sin(ang) * mult_scale
            A_sp[row_cur, :n_v] = cv
            A_sp[row_cur, n_v + 2 * mi] = -1.0
            row_cur += 1
            A_sp[row_cur, :n_v] = -cv
            A_sp[row_cur, n_v + 2 * mi] = -1.0
            row_cur += 1
            A_sp[row_cur, :n_v] = sv
            A_sp[row_cur, n_v + 2 * mi + 1] = -1.0
            row_cur += 1
            A_sp[row_cur, :n_v] = -sv
            A_sp[row_cur, n_v + 2 * mi + 1] = -1.0
            row_cur += 1
        # Equality sum(x) == s_target
        A_sp[n_ineq, :n_v] = 1.0
        A_csc = A_sp.tocsc()

        lb_c = np.concatenate([np.full(n_ineq, -np.inf), [float(s_target)]])
        ub_c = np.concatenate([np.ones(n_clq), np.zeros(4 * n_m), [float(s_target)]])
        lb_v = np.zeros(tot_v, dtype=np.float64)
        ub_v = np.full(tot_v, np.inf, dtype=np.float64)
        ub_v[:n_v] = 1.0
        # First verify convex LP relaxation (WITHOUT x[0]==1): constant x = s/n_v gives EXACT 0.0!
        res_lp = linprog(c_obj, A_ub=A_csc[:n_ineq], b_ub=ub_c[:n_ineq], A_eq=A_csc[n_ineq:], b_eq=[float(s_target)], bounds=list(zip(lb_v, ub_v)), method="highs")
        lp_relax = float(res_lp.fun) if res_lp.success else -1.0

        # Binary MILP with WLOG x[0] == 1 (exact by translation invariance of C_7^k / coset graph!)
        lb_v[0] = 1.0
        integrality = np.zeros(tot_v, dtype=np.int64)
        integrality[:n_v] = 1
        res_m = milp(
            c=c_obj,
            integrality=integrality,
            bounds=Bounds(lb_v, ub_v),
            constraints=LinearConstraint(A_csc, lb_c, ub_c),
            options={"time_limit": time_lim},
        )
        dual_bd = float(getattr(res_m, "mip_dual_bound", 0.0) or 0.0)
        if res_m.x is not None:
            inc_val = float(res_m.fun)
            n_sel = int(np.sum(np.round(res_m.x[:n_v]).astype(np.int64)))
        else:
            inc_val = None
            n_sel = None
        return {
            "s_target": int(s_target),
            "beta": float(beta),
            "n_modes": int(n_m),
            "convex_lp_relax": float(lp_relax),
            "milp_status": int(res_m.status),
            "optimal": bool(res_m.success),
            "milp_incumbent_L1": inc_val,
            "milp_dual_lb": float(dual_bd),
            "incumbent_per_I": float(inc_val / (s_target * mult_scale)) if inc_val is not None else None,
            "dual_lb_per_I": float(dual_bd / (s_target * mult_scale)),
            "n_selected": n_sel,
        }

    # Pre-evaluate exact I3_33 benchmark on act3 for reference
    I3_ref = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    for beta in (0.0, 1.0):
        tot_i3 = 0.0
        for w in act3:
            c_c = [min(x, 7 - x) for x in w]
            wt = (GAMMA1_7 ** sum(1 for x in c_c if x == 1)) * ((GAMMA2_7 ** (1.0 - beta)) ** sum(1 for x in c_c if x == 2))
            ang = 2.0 * math.pi * (I3_ref @ np.array(w, dtype=np.int64)) / 7.0
            tot_i3 += wt * (abs(float(np.sum(np.cos(ang)))) + abs(float(np.sum(np.sin(ang)))))
        out[f"I3_33_exact_L1_per_I_beta_{beta:.1f}"] = float(tot_i3 / 33.0)

    for beta in (0.0, 1.0):
        for s_val in (25, 28, 30, 32, 33):
            r3 = solve_binary_l1_milp(pts3, A_cube, act3, beta=beta, s_target=s_val, time_lim=6.0, mult_scale=1.0)
            out["k3_full_62modes"].append(r3)
            inc_s = f"{r3['incumbent_per_I']:.4f}" if r3["incumbent_per_I"] is not None else "None  "
            print(
                f"  [k=3 62-mode MILP beta={beta:.1f} s={s_val:2d}] LP_rel={r3['convex_lp_relax']:.2e} | "
                f"inc/I={inc_s} dual_lb/I={r3['dual_lb_per_I']:.4f} (opt={r3['optimal']})"
            )

    # --- 2. k=4 Shift-Symmetric MILP (s=(1,2,3,1), anchored on C7^4_shift(105)) ---
    # Active modes orthogonal to s = (1,2,3,1): w in {0,1,2,5,6}^4 \ {0} with (w . s) % 7 == 0
    s_vec = np.array([1, 2, 3, 1], dtype=np.int64)
    act4_s = []
    seen4 = set()
    for w in itertools.product((0, 1, 2, 5, 6), repeat=4):
        if w == (0, 0, 0, 0) or w in seen4:
            continue
        if (w[0] + 2 * w[1] + 3 * w[2] + w[3]) % 7 != 0:
            continue
        wn = tuple((-x) % 7 for x in w)
        seen4.add(w)
        seen4.add(wn)
        act4_s.append(w)
    # Build clique cover for shift_bad (343 cosets): every 2x2x2 cube in (b,c,d) is a clique in bad!
    # Plus add any remaining pairwise edges in bad not covered by 2x2x2 cubes in (b,c,d):
    rep_idx = {tuple(r.tolist()): i for i, r in enumerate(shift_reps)}
    clq4_list = []
    covered_e = np.zeros((343, 343), dtype=bool)
    for b0, c0, d0 in itertools.product(range(7), repeat=3):
        verts = [rep_idx[(0, (b0 + db) % 7, (c0 + dc) % 7, (d0 + dd) % 7)]
                 for db, dc, dd in itertools.product((0, 1), repeat=3)]
        row = np.zeros(343, dtype=np.float64)
        row[verts] = 1.0
        clq4_list.append(row)
        for u in verts:
            for v in verts:
                if u != v:
                    covered_e[u, v] = True
    # Add greedy maximal cliques covering all remaining edges in shift_bad (edges from t=1,6 shifts!)
    rem_edges = np.argwhere(shift_bad & (~covered_e))
    rem_edges = rem_edges[rem_edges[:, 0] < rem_edges[:, 1]]
    for u, v in rem_edges:
        if covered_e[u, v]:
            continue
        # Grow a clique containing (u, v)
        clq = [int(u), int(v)]
        cand_n = np.where(shift_bad[u] & shift_bad[v])[0]
        for w_v in cand_n.tolist():
            if all(shift_bad[w_v, c_v] for c_v in clq):
                clq.append(w_v)
        row = np.zeros(343, dtype=np.float64)
        row[clq] = 1.0
        clq4_list.append(row)
        for a_v in clq:
            for b_v in clq:
                if a_v != b_v:
                    covered_e[a_v, b_v] = True
    assert np.all(covered_e[shift_bad]), "Clique cover missed a shift-conflict edge!"
    A_clq4 = np.array(clq4_list, dtype=np.float64)

    # Verify exact Z_Gal infeasibility at k=4 shift-symmetric (even for size >= 1):
    # Every active mode w in act4_s forced to Re=Im=0 with sum(x) >= 1 -> INFEASIBLE!
    for beta in (0.0, 1.0):
        for m_cos in (12, 13, 14, 15):
            r4 = solve_binary_l1_milp(shift_reps, A_clq4, act4_s, beta=beta, s_target=m_cos, time_lim=6.0, mult_scale=7.0)
            r4["size_I"] = 7 * m_cos
            out["k4_shift_s1231"].append(r4)
            inc_s = f"{r4['incumbent_per_I']:.4f}" if r4["incumbent_per_I"] is not None else "None  "
            print(
                f"  [k=4 shift(1,2,3,1) {len(act4_s)}-mode MILP beta={beta:.1f} |I|={7*m_cos:3d}] "
                f"LP_rel={r4['convex_lp_relax']:.2e} | inc/I={inc_s} "
                f"dual_lb/I={r4['dual_lb_per_I']:.4f} (opt={r4['optimal']})"
            )

    # Also compute exact L1_beta directly on C7^4_shift(105) for comparison
    for beta in (0.0, 1.0):
        tot_l1 = 0.0
        for w in act4_s:
            c_c = [min(x, 7 - x) for x in w]
            wt = (GAMMA1_7 ** sum(1 for x in c_c if x == 1)) * ((GAMMA2_7 ** (1.0 - beta)) ** sum(1 for x in c_c if x == 2))
            ang = 2.0 * math.pi * (shift105_pts @ np.array(w, dtype=np.int64)) / 7.0
            tot_l1 += wt * (abs(float(np.sum(np.cos(ang)))) + abs(float(np.sum(np.sin(ang)))))
        out[f"C7_4_shift105_exact_L1_per_I_beta_{beta:.1f}"] = float(tot_l1 / 105.0)
    return out


def part_b_binary_zgal() -> dict[str, Any]:
    print("\n=== Part B: Strictly Non-Convex Binary-Indicator & L^1 n_2-Compensated Z_Gal Spill ===")
    t0 = time.perf_counter()
    gal_thm = verify_all_k_galois_modulus_theorem()
    print(
        f"  [All-k Galois-Modulus Proof] TH7 minpoly={gal_thm['minpoly_coeffs_x3_x2_x1_x0']} | "
        f"|conjs|={[round(x, 4) for x in gal_thm['abs_conjugates_sorted']]} -> max_IS_in_Z_Gal(C_7^k) == 0 for ALL k>=1"
    )

    # Build full calibration & Rule #1 suite
    c5_sq = build_c5_linear_code(1)
    c5_4_lin = build_c5_linear_code(2)
    c5_4_nl = build_c5_nonlin_25()
    c5_6_lin = build_c5_linear_code(3)
    c5_6_nl = build_c5_nonlin_125()

    I2 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    I3 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    I4 = np.array(json.loads((CERT_DIR / "witness_k4_108.json").read_text())["words"], dtype=np.int64)
    I5 = np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=np.int64)
    I7 = np.array(json.loads((CERT_DIR / "witness_k7_3686.json").read_text())["words"], dtype=np.int64)
    I6_raw = json.loads(D6_WITNESS_PATH.read_text())
    I6 = np.array(I6_raw["witness"] if "witness" in I6_raw else I6_raw["words"], dtype=np.int64)

    shift105, shift_reps, shift_bad = build_shift_symmetric_c7_p4((1, 2, 3, 1))
    I2_sq = np.array([a.tolist() + b.tolist() for a in I2 for b in I2], dtype=np.int64)
    I2_cb = np.array([a.tolist() + b.tolist() + c.tolist() for a in I2 for b in I2 for c in I2], dtype=np.int64)
    I2_x_I3 = np.array([a.tolist() + b.tolist() for a in I2 for b in I3], dtype=np.int64)

    witness_list = [
        ("C5_sq", 5, 2, c5_sq),
        ("C5^4_lin25", 5, 4, c5_4_lin),
        ("C5^4_nonlin25", 5, 4, c5_4_nl),
        ("C5^6_lin125", 5, 6, c5_6_lin),
        ("C5^6_nonlin125", 5, 6, c5_6_nl),
        ("I2_10", 7, 2, I2),
        ("I3_33", 7, 3, I3),
        ("C7_sq^2_100", 7, 4, I2_sq),
        ("C7^4_shift105", 7, 4, shift105),
        ("I4_108", 7, 4, I4),
        ("I2_x_I3_330", 7, 5, I2_x_I3),
        ("I5_367", 7, 5, I5),
        ("C7_sq^3_1000", 7, 6, I2_cb),
        ("I6_1109", 7, 6, I6),
        ("I7_3686", 7, 7, I7),
    ]

    census = []
    for name, m_c, k_c, pts in witness_list:
        row = analyze_binary_zgal_witness(name, m_c, k_c, pts)
        census.append(row)
        # Strict Gate G1 zero-defect check on all optimal C_5 codes!
        if m_c == 5:
            assert row["E_A"] < 1e-12 and row["D1_bin_over_I"] < 1e-10 and row["D_quad_over_I"] < 1e-10
        b0 = row["n2_compensated"]["beta_0.0"]
        b1 = row["n2_compensated"]["beta_1.0"]
        print(
            f"  [{name:14s}] k={k_c} |I|={row['size']:4d} E_ZGal={row['E_Z_Gal']:.4f} E_A={row['E_A']:.5f} <n2>={row['mean_n2_on_A']:.2f} | "
            f"D1_bin={row['D1_bin_over_I']:.4f} D_quad={row['D_quad_over_I']:.4f} | "
            f"b=0(S1/I={b0['S1_spill_L1_over_I']:.2f},L1/I={b0['L1_active_amp_over_I']:.2f}) "
            f"b=1(S1/I={b1['S1_spill_L1_over_I']:.2f},L1/I={b1['L1_active_amp_over_I']:.2f})"
        )

    # Rule #1 scaling audit: I2_10 -> C7_sq^2_100 -> C7_sq^3_1000
    by_name = {r["name"]: r for r in census}
    r1_audit = {
        "I2_to_I2sq_to_I2cb_D1_bin": [by_name[n]["D1_bin_over_I"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "I2_to_I2sq_to_I2cb_D_quad": [by_name[n]["D_quad_over_I"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "I2_to_I2sq_to_I2cb_S1_over_I_beta0": [by_name[n]["n2_compensated"]["beta_0.0"]["S1_spill_L1_over_I"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "I2_to_I2sq_to_I2cb_S1_over_I_beta1": [by_name[n]["n2_compensated"]["beta_1.0"]["S1_spill_L1_over_I"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "I2_to_I2sq_to_I2cb_L1_over_I_beta1": [by_name[n]["n2_compensated"]["beta_1.0"]["L1_active_amp_over_I"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "I2_to_I2sq_to_I2cb_E_A": [by_name[n]["E_A"] for n in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
    }

    print("\n  --- Exact Binary-Indicator MILPs at k=3 (62 active pairs) & k=4 shift(1,2,3,1) ---")
    milp_res = run_k3_and_k4_binary_milps(shift105, shift_reps, shift_bad)

    return {
        "all_k_galois_modulus_theorem": gal_thm,
        "witness_census": census,
        "rule1_product_scaling_audit": r1_audit,
        "binary_milps_k3_k4": milp_res,
        "elapsed_s": float(time.perf_counter() - t0),
    }


def main() -> None:
    t0 = time.perf_counter()
    pa = part_a_supercritical_5_3()
    pb = part_b_binary_zgal()
    rss_mib, vmp_mib = process_mem_mib()
    assert rss_mib < 1024.0, f"Peak RSS exceeded 1 GiB: {rss_mib:.1f} MiB"

    out = {
        "hypothesis": "P1-H2.v1",
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(rss_mib),
        "peak_vm_mib": float(vmp_mib),
        "th7": TH7,
        "th5": TH5,
        "part_a_supercritical_5_3": pa,
        "part_b_binary_zgal": pb,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_h2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | Peak RSS={rss_mib:.1f} MiB, VmPeak={vmp_mib:.1f} MiB")


if __name__ == "__main__":
    main()
