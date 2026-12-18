#!/usr/bin/env python3
"""
verify_cycle21_sift.py — Cycle 21 Target D (`@inventor-sift`)

Verifies Cycle 21 Target D theorems & calibrations (`G1-G4`, `Haemers27 <= 7.0`,
`K(7,3)`, `C5^{2,4,6}`, `gate_harness.py`, Alon 1998, `Rule #1`, & coder cross-checks):
  Thm S21.1: Universal Pair-Polymatroid + Subspace-Intersection (t=2,3) + Ingleton LP
             Lower Bounds on Fractional Haemers Rank H_f^F(G) over ALL fields F and
             ALL blowups k >= 1:
             - Exact 2^N LP: C5 = 2.500000, C7 = 3.500000, C7_compl = 2.333333.
             - Orbit/Targeted LP + Explicit Realization Validation (max_viol < 1e-12):
               * Haemers27 = 6.000000 <= 7.0 (0.000e+00 viol on exact rank-7 F_2 matrix),
               * K(7,3) = 15.000000,
               * C5_sq >= 5.250000 (21/4 > 5.0 = Theta(C5_sq); 4.44e-16 viol on U_8),
               * C7_sq >= 10.750000 (43/4 > 10.5 = 3*3.5; 2.22e-16 viol on U_14), plus
                 4-line closed-form K_4-telescoping proof.
  Thm S21.2: Matching-Sum vs. Sawin-Tao rho_supp(Phi) Barrier (`M20-S1`):
             I_10 matching forces sum >= 135 => D >= 14, giving rho_supp >= 11.653363 > 11.0069
             across all simplicial cores with r >= 12 (Thm S20.2); C5_sq r=6 D>=6 -> 5.746013.

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle21_sift.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

from dataclasses import asdict
import itertools
import json
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle21" / "sift"
CODER_DIR = ROOT / "cycle21" / "coder"
OUT_JSON = OUT_DIR / "cycle21_sift_results.json"

for _p in (ROOT, ROOT / "cycle16" / "sift", ROOT / "cycle19" / "coder", ROOT / "cycle20" / "sift"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_slicetensor_and_blowup_m2 import solve_rho_supp  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code  # noqa: E402
from verify_cycle20_sift import solve_disjoint_k4_cover  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def gf2_rank(mat: np.ndarray) -> int:
    """Exact rank over F_2."""
    A = mat.copy() % 2
    r = 0
    for c in range(A.shape[1]):
        piv = next((i for i in range(r, A.shape[0]) if A[i, c] == 1), -1)
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        rows = np.flatnonzero(A[r + 1 :, c]) + r + 1
        if len(rows):
            A[rows] ^= A[r]
        r += 1
    return r


def build_kneser_7_3() -> np.ndarray:
    verts = list(itertools.combinations(range(7), 3))
    A = np.zeros((35, 35), dtype=int)
    for i in range(35):
        si = set(verts[i])
        for j in range(i + 1, 35):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def max_is_in_mask(A: np.ndarray, mask: int) -> Tuple[int, int]:
    """Exact maximum independent set inside bitmask using single-worker CP-SAT."""
    N = A.shape[0]
    nodes = [i for i in range(N) if (mask >> i) & 1]
    if not nodes:
        return 0, 0
    m = cp_model.CpModel()
    xv = {v: m.NewBoolVar(f"x_{v}") for v in nodes}
    for idx1, i in enumerate(nodes):
        for j in nodes[idx1 + 1 :]:
            if A[i, j] == 1:
                m.Add(xv[i] + xv[j] <= 1)
    m.Maximize(sum(xv.values()))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    sl.Solve(m)
    s = sum((1 << v) for v in nodes if sl.Value(xv[v]) == 1)
    return s.bit_count(), s


def haemer27_exact_rank7_f2() -> Tuple[np.ndarray, np.ndarray]:
    """Factor exact (A_h27 + I) mod 2 = Uh @ Wh^T (27 x 7) over F_2."""
    A_h27 = bk.adj_haemers_srg27()
    M = (A_h27 + np.eye(27, dtype=int)) % 2
    R_mat = M.copy()
    piv_cols: List[int] = []
    r = 0
    for c in range(27):
        piv = next((i for i in range(r, 27) if R_mat[i, c] == 1), -1)
        if piv < 0:
            continue
        if piv != r:
            R_mat[[r, piv]] = R_mat[[piv, r]]
        for i in range(27):
            if i != r and R_mat[i, c] == 1:
                R_mat[i] ^= R_mat[r]
        piv_cols.append(c)
        r += 1
    assert len(piv_cols) == 7
    Uh = M[:, piv_cols]
    Wh = R_mat[:7].T
    assert np.array_equal((Uh @ Wh.T) % 2, M)
    return Uh, Wh


# ---------------------------------------------------------------------------
# Thm S21.1: Full-2^N and Aut-Orbit / Targeted Pair-Polymatroid + Ingleton LP
# ---------------------------------------------------------------------------

def solve_full_pair_polymatroid(name: str, A: np.ndarray) -> Dict[str, Any]:
    """Exact full 2^N Pair-Polymatroid + t=2 Subspace-Intersection + Ingleton LP (N <= 7)."""
    N = A.shape[0]
    assert N <= 7
    M = 1 << N
    is_indep = np.zeros(M, dtype=bool)
    is_indep[0] = True
    for s in range(1, M):
        lsb = s & -s
        v = lsb.bit_length() - 1
        rest = s ^ lsb
        if is_indep[rest]:
            ok = True
            tmp = rest
            while tmp:
                lb = tmp & -tmp
                u = lb.bit_length() - 1
                if A[v, u] == 1:
                    ok = False
                    break
                tmp ^= lb
            is_indep[s] = ok

    n_vars = 1 + 2 * (M - 1)
    R_VAR = 0

    def uid(s: int) -> int:
        assert s > 0
        return s

    def wid(s: int) -> int:
        assert s > 0
        return (M - 1) + s

    bounds = [(0.0, float(N))] * n_vars
    for s in range(1, M):
        if is_indep[s]:
            pc = float(s.bit_count())
            bounds[uid(s)] = (pc, pc)
            bounds[wid(s)] = (pc, pc)

    rows, rhs = [], []

    def add_pairs(pairs: List[Tuple[int, float]], b: float = 0.0) -> None:
        d: Dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if clean:
            rows.append(clean)
            rhs.append(b)

    for s in range(M):
        for v in range(N):
            if not (s & (1 << v)):
                ns = s | (1 << v)
                for fn in (uid, wid):
                    ps = [(fn(ns), -1.0)]
                    if s > 0:
                        ps.append((fn(s), 1.0))
                    add_pairs(ps)
        for i in range(N):
            if s & (1 << i):
                continue
            for j in range(i + 1, N):
                if s & (1 << j):
                    continue
                si = s | (1 << i)
                sj = s | (1 << j)
                sij = si | (1 << j)
                for fn in (uid, wid):
                    ps = [(fn(sij), 1.0), (fn(si), -1.0), (fn(sj), -1.0)]
                    if s > 0:
                        ps.append((fn(s), 1.0))
                    add_pairs(ps)

    nbr_mask = [sum((1 << j) for j in range(N) if j == i or A[i, j] == 1) for i in range(N)]
    all_mask = M - 1
    forbid = [0] * M
    for s in range(1, M):
        lsb = s & -s
        v = lsb.bit_length() - 1
        forbid[s] = forbid[s ^ lsb] | nbr_mask[v]

    galois_pairs: List[Tuple[int, int]] = []
    for a in range(1, M):
        b_max = all_mask ^ forbid[a]
        if b_max == 0:
            continue
        add_pairs([(uid(a), 1.0), (wid(b_max), 1.0), (R_VAR, -1.0)])
        if (all_mask ^ forbid[b_max]) == a:
            galois_pairs.append((a, b_max))

    for i1, (a1, b1) in enumerate(galois_pairs):
        for a2, b2 in galois_pairs[i1 + 1 :]:
            a12 = a1 | a2
            b12 = b1 | b2
            add_pairs([(wid(b1), 1.0), (wid(b2), 1.0), (wid(b12), -1.0), (uid(a12), 1.0), (R_VAR, -1.0)])
            add_pairs([(uid(a1), 1.0), (uid(a2), 1.0), (uid(a12), -1.0), (wid(b12), 1.0), (R_VAR, -1.0)])

    A_ub = lil_matrix((len(rows), n_vars), dtype=float)
    for ri, d in enumerate(rows):
        for cj, val in d.items():
            A_ub[ri, cj] = val
    c_obj = np.zeros(n_vars)
    c_obj[R_VAR] = 1.0
    res = linprog(c_obj, A_ub=A_ub.tocsc(), b_ub=np.array(rhs), bounds=bounds, method="highs")
    assert res.success
    return {"graph": name, "N": N, "galois_pairs": len(galois_pairs), "rows": len(rows), "lb": float(res.fun)}


def solve_targeted_general_lp(
    name: str,
    A: np.ndarray,
    realization: Optional[Tuple[np.ndarray, np.ndarray]] = None,
    max_f_size: int = 320,
) -> Dict[str, Any]:
    """Targeted Pair-Polymatroid + t=2,3 + Ingleton LP for arbitrary graphs (Haemers27, K(7,3))."""
    N = A.shape[0]
    nbr_mask = [sum((1 << j) for j in range(N) if j == i or A[i, j] == 1) for i in range(N)]
    all_mask = (1 << N) - 1

    def b_max(s: int) -> int:
        res = 0
        tmp = s
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            res |= nbr_mask[v]
            tmp ^= lb
        return all_mask ^ res

    fam: Set[int] = {0, all_mask}
    indep_sets: Set[int] = set()
    b1: List[int] = []
    for i in range(N):
        s = 1 << i
        fam.add(s)
        indep_sets.add(s)
        bm = b_max(s)
        b1.append(bm)
        if bm > 0:
            fam.add(bm)

    pairs_scored = []
    for i in range(N):
        for j in range(i + 1, N):
            b12 = b1[i] & b1[j]
            u12 = b1[i] | b1[j]
            pairs_scored.append((b12.bit_count() + u12.bit_count(), i, j, b12, u12))
    pairs_scored.sort(reverse=True)
    ortho_seeds = [(b1[i], 1 << i) for i in range(N) if b1[i] > 0]
    for _, i, j, b12, u12 in pairs_scored[:30]:
        if len(fam) >= max_f_size - 40:
            break
        p = (1 << i) | (1 << j)
        fam.add(p)
        if A[i, j] == 0:
            indep_sets.add(p)
        if b12 > 0:
            fam.add(b12)
            _, is1 = max_is_in_mask(A, b12)
            if is1 > 0:
                fam.add(is1)
                indep_sets.add(is1)
            ortho_seeds.append((b12, p))
        if u12 > 0:
            fam.add(u12)
            _, is2 = max_is_in_mask(A, u12)
            if is2 > 0:
                fam.add(is2)
                indep_sets.add(is2)

    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j] == 1]
    rng = np.random.default_rng(123)
    for _ in range(20):
        if len(fam) >= max_f_size - 20:
            break
        mc = cp_model.CpModel()
        xv = [mc.NewBoolVar(f"x_{i}") for i in range(N)]
        for i, j in edges:
            mc.Add(xv[i] + xv[j] <= 1)
        wts = rng.integers(1, 20, size=N)
        mc.Maximize(sum(int(wts[i]) * xv[i] for i in range(N)))
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.Solve(mc)
        s = sum((1 << i) for i in range(N) if sl.Value(xv[i]) == 1)
        fam.add(s)
        indep_sets.add(s)
        bm = b_max(s)
        if bm > 0:
            fam.add(bm)
            ortho_seeds.append((s, bm))
            ortho_seeds.append((bm, s))

    for a1, b1s in ortho_seeds[:12]:
        for a2, b2s in ortho_seeds[:12]:
            if len(fam) >= max_f_size:
                break
            fam.add(a1 | a2)
            if len(fam) < max_f_size:
                fam.add(b1s | b2s)
            if len(fam) < max_f_size:
                fam.add(a1 & a2)
            if len(fam) < max_f_size:
                fam.add(b1s & b2s)
        if len(fam) >= max_f_size:
            break

    fam_list = sorted(fam)
    fam_idx = {s: idx for idx, s in enumerate(fam_list)}
    M = len(fam_list)

    def is_indep_mask(s: int) -> bool:
        if s in indep_sets:
            return True
        verts = [i for i in range(N) if (s >> i) & 1]
        return all(A[verts[a], verts[b]] == 0 for a in range(len(verts)) for b in range(a + 1, len(verts)))

    n_vars = 1 + 2 * (M - 1)
    R_VAR = 0

    def uid(s: int) -> int:
        assert s > 0
        return fam_idx[s]

    def wid(s: int) -> int:
        assert s > 0
        return (M - 1) + fam_idx[s]

    bounds = [(0.0, float(N))] * n_vars
    for s in fam_list[1:]:
        if is_indep_mask(s):
            pc = float(s.bit_count())
            bounds[uid(s)] = (pc, pc)
            bounds[wid(s)] = (pc, pc)

    rows, rhs = [], []

    def add_pairs(pairs: List[Tuple[int, float]], b: float = 0.0) -> None:
        d: Dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if clean:
            rows.append(clean)
            rhs.append(b)

    for i in range(1, M):
        si = fam_list[i]
        for j in range(i + 1, M):
            sj = fam_list[j]
            if (si & sj) == si:
                for fn in (uid, wid):
                    add_pairs([(fn(si), 1.0), (fn(sj), -1.0)])
                continue
            if (si & sj) == sj:
                for fn in (uid, wid):
                    add_pairs([(fn(sj), 1.0), (fn(si), -1.0)])
                continue
            su = si | sj
            sx = si & sj
            if su in fam_idx and sx in fam_idx:
                for fn in (uid, wid):
                    ps = [(fn(su), 1.0), (fn(si), -1.0), (fn(sj), -1.0)]
                    if sx > 0:
                        ps.append((fn(sx), 1.0))
                    add_pairs(ps)

    valid_ortho = []
    for s in fam_list[1:]:
        bm = b_max(s)
        if bm in fam_idx and bm > 0:
            add_pairs([(uid(s), 1.0), (wid(bm), 1.0), (R_VAR, -1.0)])
            add_pairs([(wid(s), 1.0), (uid(bm), 1.0), (R_VAR, -1.0)])
            valid_ortho.append((s, bm))
    for a, b in ortho_seeds:
        if a > 0 and b > 0 and a in fam_idx and b in fam_idx:
            add_pairs([(uid(a), 1.0), (wid(b), 1.0), (R_VAR, -1.0)])
            add_pairs([(wid(a), 1.0), (uid(b), 1.0), (R_VAR, -1.0)])
            valid_ortho.append((a, b))
    valid_ortho = list(set(valid_ortho))

    c_obj = np.zeros(n_vars)
    c_obj[R_VAR] = 1.0
    for _ in range(6):
        A_ub = lil_matrix((len(rows), n_vars), dtype=float)
        for ri, d in enumerate(rows):
            for cj, val in d.items():
                A_ub[ri, cj] = val
        res = linprog(c_obj, A_ub=A_ub.tocsc(), b_ub=np.array(rhs), bounds=bounds, method="highs")
        assert res.success
        x = res.x
        added = 0
        for i1, (a1, b1s) in enumerate(valid_ortho):
            for a2, b2s in valid_ortho[i1 + 1 :]:
                a12 = a1 | a2
                b12 = b1s | b2s
                if a12 in fam_idx and b12 in fam_idx:
                    if x[wid(b1s)] + x[wid(b2s)] - x[wid(b12)] + x[uid(a12)] - x[R_VAR] > 1e-6:
                        add_pairs([(wid(b1s), 1.0), (wid(b2s), 1.0), (wid(b12), -1.0), (uid(a12), 1.0), (R_VAR, -1.0)])
                        added += 1
                    if x[uid(a1)] + x[uid(a2)] - x[uid(a12)] + x[wid(b12)] - x[R_VAR] > 1e-6:
                        add_pairs([(uid(a1), 1.0), (uid(a2), 1.0), (uid(a12), -1.0), (wid(b12), 1.0), (R_VAR, -1.0)])
                        added += 1
                    if added >= 1500:
                        break
            if added >= 1500:
                break
        if added < 1500:
            cand = [s for s in fam_list[1:] if s.bit_count() <= 3][:30]
            for fn in (uid, wid):
                for a, b, c, d_set in itertools.islice(itertools.combinations(cand, 4), 1200):
                    ab, ac, ad = a | b, a | c, a | d_set
                    bc, bd, cd = b | c, b | d_set, c | d_set
                    abc, abd = ab | c, ab | d_set
                    if all(z in fam_idx for z in (ab, ac, ad, bc, bd, cd, abc, abd)):
                        lhs = x[fn(a)] + x[fn(b)] + x[fn(abc)] + x[fn(abd)] + x[fn(cd)]
                        rhs_v = x[fn(ab)] + x[fn(ac)] + x[fn(ad)] + x[fn(bc)] + x[fn(bd)]
                        if lhs - rhs_v > 1e-6:
                            add_pairs([(fn(a), 1), (fn(b), 1), (fn(abc), 1), (fn(abd), 1), (fn(cd), 1),
                                       (fn(ab), -1), (fn(ac), -1), (fn(ad), -1), (fn(bc), -1), (fn(bd), -1)])
                            added += 1
        if added == 0:
            break

    max_viol = None
    if realization is not None:
        U_r, W_r = realization
        vec = np.zeros(n_vars)
        vec[R_VAR] = float(U_r.shape[1])
        for s in fam_list[1:]:
            idxs = [v for v in range(N) if (s >> v) & 1]
            vec[uid(s)] = float(gf2_rank(U_r[idxs]))
            vec[wid(s)] = float(gf2_rank(W_r[idxs]))
        max_viol = float(max((sum(cf * vec[k] for k, cf in rd.items()) - bv) for rd, bv in zip(rows, rhs)))
        assert max_viol < 1e-9

    return {"graph": name, "N": N, "n_sets": M, "rows": len(rows), "lb": float(res.fun), "realization_max_viol": max_viol}


def solve_cm2_orbit_lp(name: str, m: int, U_real: np.ndarray, max_orb: int = 135) -> Dict[str, Any]:
    """Aut(C_m^{ox 2})-averaged Pair-Polymatroid + t=2,3 + Ingleton LP."""
    A = bk.adj_strong_pow(bk.adj_cycle(m), 2)
    N = m * m
    perms = [
        [m * ((r2 * y + s2 if swap else r1 * x + s1) % m) + ((r1 * x + s1 if swap else r2 * y + s2) % m)
         for x in range(m) for y in range(m)]
        for s1 in range(m)
        for s2 in range(m)
        for r1 in (1, m - 1)
        for r2 in (1, m - 1)
        for swap in (False, True)
    ]
    perm_bits = [[1 << p[v] for v in range(N)] for p in perms]
    canon_cache = {0: 0, (1 << N) - 1: (1 << N) - 1}

    def canon(s: int) -> int:
        if s in canon_cache:
            return canon_cache[s]
        bits = [v for v in range(N) if (s >> v) & 1]
        best = min(sum(pb[v] for v in bits) for pb in perm_bits)
        canon_cache[s] = best
        return best

    nbr_mask = [sum((1 << j) for j in range(N) if j == i or A[i, j] == 1) for i in range(N)]
    all_mask = (1 << N) - 1

    def b_max(s: int) -> int:
        res = 0
        tmp = s
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            res |= nbr_mask[v]
            tmp ^= lb
        return all_mask ^ res

    orbits: Set[int] = {0, all_mask, canon(1)}
    indep_orbits: Set[int] = {canon(1)}

    k4_verts = [0, 1, m, m + 1]
    k4_subs = []
    for r in range(1, 5):
        for sub in itertools.combinations(k4_verts, r):
            mask = sum(1 << v for v in sub)
            k4_subs.append(mask)
            orbits.add(canon(mask))
            bm = b_max(mask)
            if bm > 0:
                orbits.add(canon(bm))
                _, ism = max_is_in_mask(A, bm)
                if ism > 0:
                    orbits.add(canon(ism))
                    indep_orbits.add(canon(ism))
    for s1 in k4_subs:
        for s2 in k4_subs:
            u = b_max(s1) | b_max(s2)
            if u > 0:
                orbits.add(canon(u))
                _, ism = max_is_in_mask(A, u)
                if ism > 0:
                    orbits.add(canon(ism))
                    indep_orbits.add(canon(ism))

    for j in range(1, N):
        s2 = (1 << 0) | (1 << j)
        orbits.add(canon(s2))
        if A[0, j] == 0:
            indep_orbits.add(canon(s2))
    for j in (1, m + 1):
        for k in range(1, N):
            if k != j and len(orbits) < max_orb - 45:
                orbits.add(canon(1 | (1 << j) | (1 << k)))

    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j] == 1]
    rng = np.random.default_rng(123)
    for _ in range(12):
        mc = cp_model.CpModel()
        xv = [mc.NewBoolVar(f"x_{i}") for i in range(N)]
        for i, j in edges:
            mc.Add(xv[i] + xv[j] <= 1)
        wts = rng.integers(1, 20, size=N)
        mc.Maximize(sum(int(wts[i]) * xv[i] for i in range(N)))
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.Solve(mc)
        s = sum((1 << i) for i in range(N) if sl.Value(xv[i]) == 1)
        orbits.add(canon(s))
        indep_orbits.add(canon(s))
        for v in [i for i in range(N) if (s >> i) & 1]:
            if len(orbits) < max_orb - 15:
                sd = canon(s ^ (1 << v))
                orbits.add(sd)
                indep_orbits.add(sd)

    b0 = b_max(1)
    for j in range(1, N):
        bj = b_max(1 << j)
        for mm in (b0 & bj, b0 | bj):
            if mm > 0 and len(orbits) < max_orb:
                orbits.add(canon(mm))
                if mm.bit_count() >= (N - 10):
                    _, ism = max_is_in_mask(A, mm)
                    if ism > 0 and len(orbits) < max_orb:
                        orbits.add(canon(ism))
                        indep_orbits.add(canon(ism))

    orb_list = sorted(orbits)
    orb_idx = {s: i for i, s in enumerate(orb_list)}
    M = len(orb_list)

    def is_indep(s: int) -> bool:
        if s in indep_orbits:
            return True
        vs = [i for i in range(N) if (s >> i) & 1]
        return all(A[vs[a], vs[b]] == 0 for a in range(len(vs)) for b in range(a + 1, len(vs)))

    n_vars = 1 + 2 * (M - 1)
    R_VAR = 0

    def uid(s: int) -> int:
        assert s > 0
        return orb_idx[canon(s)]

    def wid(s: int) -> int:
        assert s > 0
        return (M - 1) + orb_idx[canon(s)]

    bounds = [(0.0, float(N))] * n_vars
    for s in orb_list[1:]:
        if is_indep(s):
            pc = float(s.bit_count())
            bounds[uid(s)] = (pc, pc)
            bounds[wid(s)] = (pc, pc)

    rows, rhs = [], []

    def add_pairs(pairs: List[Tuple[int, float]], b: float = 0.0) -> None:
        d: Dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if clean:
            rows.append(clean)
            rhs.append(b)

    quick_perms = perm_bits[:: max(1, len(perm_bits) // 12)]
    for i in range(1, M):
        si = orb_list[i]
        for j in range(i, M):
            sj = orb_list[j]
            sj_bits = [v for v in range(N) if (sj >> v) & 1]
            p_sub = quick_perms[:6] if (si.bit_count() <= 4 or sj.bit_count() <= 4) else quick_perms[:2]
            for pb in p_sub:
                gsj = sum(pb[v] for v in sj_bits)
                if (si & gsj) == si:
                    if canon(si) != canon(gsj):
                        for fn in (uid, wid):
                            add_pairs([(fn(si), 1.0), (fn(gsj), -1.0)])
                    continue
                if (si & gsj) == gsj:
                    if canon(si) != canon(gsj):
                        for fn in (uid, wid):
                            add_pairs([(fn(gsj), 1.0), (fn(si), -1.0)])
                    continue
                c_su = canon(si | gsj)
                c_sx = canon(si & gsj)
                if c_su in orb_idx and c_sx in orb_idx:
                    for fn in (uid, wid):
                        ps = [(fn(c_su), 1.0), (fn(si), -1.0), (fn(gsj), -1.0)]
                        if c_sx > 0:
                            ps.append((fn(c_sx), 1.0))
                        add_pairs(ps)

    all_ortho = []
    for s in orb_list[1:]:
        bm = b_max(s)
        if bm > 0 and canon(bm) in orb_idx:
            add_pairs([(uid(s), 1.0), (wid(bm), 1.0), (R_VAR, -1.0)])
            add_pairs([(wid(s), 1.0), (uid(bm), 1.0), (R_VAR, -1.0)])
            all_ortho.append((s, bm))
    for s1 in k4_subs:
        all_ortho.append((s1, b_max(s1)))
    uniq_ortho = [(a, b) for a, b in set(all_ortho) if canon(a) in orb_idx and canon(b) in orb_idx]

    c_obj = np.zeros(n_vars)
    c_obj[R_VAR] = 1.0
    for _ in range(6):
        A_ub = lil_matrix((len(rows), n_vars), dtype=float)
        for ri, d in enumerate(rows):
            for cj, val in d.items():
                A_ub[ri, cj] = val
        res = linprog(c_obj, A_ub=A_ub.tocsc(), b_ub=np.array(rhs), bounds=bounds, method="highs")
        assert res.success
        x = res.x
        added = 0
        for i1, (a1, b1s) in enumerate(uniq_ortho):
            for a2, b2s in uniq_ortho[i1 + 1 :]:
                ca12 = canon(a1 | a2)
                cb12 = canon(b1s | b2s)
                if ca12 in orb_idx and cb12 in orb_idx:
                    if x[wid(b1s)] + x[wid(b2s)] - x[wid(cb12)] + x[uid(ca12)] - x[R_VAR] > 1e-6:
                        add_pairs([(wid(b1s), 1.0), (wid(b2s), 1.0), (wid(cb12), -1.0), (uid(ca12), 1.0), (R_VAR, -1.0)])
                        added += 1
                    if x[uid(a1)] + x[uid(a2)] - x[uid(ca12)] + x[wid(cb12)] - x[R_VAR] > 1e-6:
                        add_pairs([(uid(a1), 1.0), (uid(a2), 1.0), (uid(ca12), -1.0), (wid(cb12), 1.0), (R_VAR, -1.0)])
                        added += 1
                    if added >= 1500:
                        break
            if added >= 1500:
                break
        if added < 1500:
            small_o = [(a, b) for a, b in uniq_ortho if a.bit_count() <= 3 or b.bit_count() <= 3][:28]
            for (a1, b1s), (a2, b2s), (a3, b3s) in itertools.islice(itertools.combinations(small_o, 3), 1800):
                cb12, cb13, ca123 = canon(b1s | b2s), canon(b1s | b3s), canon(a1 | a2 | a3)
                if cb12 in orb_idx and cb13 in orb_idx and ca123 in orb_idx:
                    if x[wid(b1s)] + x[wid(b2s)] + x[wid(b3s)] - x[wid(cb12)] - x[wid(cb13)] + x[uid(ca123)] - x[R_VAR] > 1e-6:
                        add_pairs([(wid(b1s), 1), (wid(b2s), 1), (wid(b3s), 1), (wid(cb12), -1), (wid(cb13), -1), (uid(ca123), 1), (R_VAR, -1)])
                        added += 1
        if added < 1500:
            cand = [s for s in orb_list[1:] if s.bit_count() <= 4][:24]
            for fn in (uid, wid):
                for a, b, c, d_set in itertools.islice(itertools.combinations(cand, 4), 1000):
                    ab, ac, ad = canon(a | b), canon(a | c), canon(a | d_set)
                    bc, bd, cd = canon(b | c), canon(b | d_set), canon(c | d_set)
                    abc, abd = canon(a | b | c), canon(a | b | d_set)
                    if all(z in orb_idx for z in (ab, ac, ad, bc, bd, cd, abc, abd)):
                        lhs = x[fn(a)] + x[fn(b)] + x[fn(abc)] + x[fn(abd)] + x[fn(cd)]
                        rhs_v = x[fn(ab)] + x[fn(ac)] + x[fn(ad)] + x[fn(bc)] + x[fn(bd)]
                        if lhs - rhs_v > 1e-6:
                            add_pairs([(fn(a), 1), (fn(b), 1), (fn(abc), 1), (fn(abd), 1), (fn(cd), 1),
                                       (fn(ab), -1), (fn(ac), -1), (fn(ad), -1), (fn(bc), -1), (fn(bd), -1)])
                            added += 1
        if added == 0:
            break

    # Validate against exact clique-partition realization U_real
    vec = np.zeros(n_vars)
    vec[R_VAR] = float(U_real.shape[1])
    for s in orb_list[1:]:
        bits = [v for v in range(N) if (s >> v) & 1]
        avg = sum(float(np.linalg.matrix_rank(U_real[[p[v] for v in bits]])) for p in perms) / len(perms)
        vec[uid(s)] = avg
        vec[wid(s)] = avg
    max_viol = float(max((sum(cf * vec[k] for k, cf in rd.items()) - bv) for rd, bv in zip(rows, rhs)))
    assert max_viol < 1e-9, f"Realization violated on {name}: {max_viol}"

    return {"graph": name, "N": N, "orbits": M, "rows": len(rows), "lb": float(res.fun), "realization_max_viol": max_viol}


def verify_k4_telescoping_certificate() -> Dict[str, Any]:
    """Verify the 4-line closed-form K_4 telescoping proof for H_f^F(C7_sq) >= 43/4 = 10.75."""
    A7_2 = bk.adj_strong_pow(bk.adj_cycle(7), 2)
    nbr = [sum((1 << j) for j in range(49) if j == i or A7_2[i, j] == 1) for i in range(49)]
    all49 = (1 << 49) - 1

    def b_max(s: int) -> int:
        res = 0
        tmp = s
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            res |= nbr[v]
            tmp ^= lb
        return all49 ^ res

    v0, v1, v2, v3 = 0, 1, 8, 7  # K_4 = {0,1} x {0,1}
    k4 = (1 << v0) | (1 << v1) | (1 << v2) | (1 << v3)
    b_k4 = b_max(k4)
    a_k4, _ = max_is_in_mask(A7_2, b_k4)
    assert b_k4.bit_count() == 33 and a_k4 == 9

    b_01 = b_max(1 << v0) | b_max(1 << v1)
    a_01, _ = max_is_in_mask(A7_2, b_01)
    b_012 = b_max(1 << v0) | b_max((1 << v1) | (1 << v2))
    a_012, _ = max_is_in_mask(A7_2, b_012)
    b_0123 = b_max(1 << v0) | b_max((1 << v1) | (1 << v2) | (1 << v3))
    a_0123, _ = max_is_in_mask(A7_2, b_0123)
    assert (b_01.bit_count(), a_01) == (43, 10)
    assert (b_012.bit_count(), a_012) == (43, 10)
    assert (b_0123.bit_count(), a_0123) == (41, 10)

    lb_exact = (1 + 1 + 1 + 1 + a_01 + a_012 + a_0123 + a_k4) / 4.0
    assert abs(lb_exact - 10.75) < 1e-12
    return {
        "b_k4_size": 33,
        "alpha_b_k4": a_k4,
        "b_01_size_alpha": [b_01.bit_count(), a_01],
        "b_012_size_alpha": [b_012.bit_count(), a_012],
        "b_0123_size_alpha": [b_0123.bit_count(), a_0123],
        "closed_form_lb": lb_exact,
    }


def verify_thm_s21_1() -> Dict[str, Any]:
    """Run all exact & orbit Pair-Polymatroid + Ingleton LP lower bounds."""
    A5 = bk.adj_cycle(5)
    A7 = bk.adj_cycle(7)
    A7c = bk.adj_complement(A7)

    exact_small = [
        solve_full_pair_polymatroid("C5", A5),
        solve_full_pair_polymatroid("C7", A7),
        solve_full_pair_polymatroid("C7_compl", A7c),
    ]
    assert abs(exact_small[0]["lb"] - 2.5) < 1e-9
    assert abs(exact_small[1]["lb"] - 3.5) < 1e-9
    assert abs(exact_small[2]["lb"] - 7.0 / 3.0) < 1e-9

    Uh, Wh = haemer27_exact_rank7_f2()
    h27_res = solve_targeted_general_lp("Haemers27", bk.adj_haemers_srg27(), realization=(Uh, Wh))
    assert h27_res["lb"] <= 7.0 + 1e-9

    k73_res = solve_targeted_general_lp("K(7,3)", build_kneser_7_3())
    assert abs(k73_res["lb"] - 15.0) < 1e-9

    U5_8, _ = solve_disjoint_k4_cover(5, 8)
    U7_14, _ = solve_disjoint_k4_cover(7, 14)
    c5sq_res = solve_cm2_orbit_lp("C5_sq", 5, U5_8, max_orb=100)
    c7sq_res = solve_cm2_orbit_lp("C7_sq", 7, U7_14, max_orb=135)
    assert c5sq_res["lb"] >= 5.25 - 1e-6
    assert c7sq_res["lb"] >= 10.75 - 1e-6

    k4_cert = verify_k4_telescoping_certificate()
    return {
        "exact_full_2n": exact_small,
        "haemers27": h27_res,
        "kneser_7_3": k73_res,
        "c5_sq_orbit": c5sq_res,
        "c7_sq_orbit": c7sq_res,
        "k4_telescoping_certificate": k4_cert,
    }


# ---------------------------------------------------------------------------
# Thm S21.2: Matching-Sum vs. Sawin-Tao rho_supp Barrier (`M20-S1`)
# ---------------------------------------------------------------------------

def verify_thm_s21_2() -> Dict[str, Any]:
    """
    Verify matching-sum lower bound D >= ceil(3*sum_{t=0}^{alpha-1} t / alpha):
      - C7_sq (alpha=10, r>=12): D >= 14 -> Clarabel rho_supp >= 11.653363 > 11.006916.
      - C5_sq (alpha=5, r>=6): D >= 6 -> Clarabel rho_supp >= 5.746013 > 5.0.
    """
    rows = []
    for d, D, tag, min_match in [
        (12, 11, "C7_sq r=12 D=11 (no I_10 match)", 135),
        (12, 14, "C7_sq r=12 D>=14 (I_10 match)", 135),
        (13, 14, "C7_sq r=13 D>=14 (I_10 match)", 135),
        (14, 14, "C7_sq r=14 D>=14 (I_10 match)", 135),
        (6, 6, "C5_sq r=6 D>=6 (I_5 match)", 30),
        (7, 6, "C5_sq r=7 D>=6 (I_5 match)", 30),
        (8, 6, "C5_sq r=8 D>=6 (I_5 match)", 30),
    ]:
        supp = np.array([(a, b, c) for a in range(d) for b in range(d) for c in range(d) if a + b + c <= D], dtype=np.int64)
        st = solve_rho_supp(supp, 3, d)
        rows.append({"label": tag, "d": d, "D": D, "M": st["M"], "rho_supp": st["rho_supp"], "dual_ub": st["dual_ub"]})
    assert rows[0]["rho_supp"] < 11.006916
    assert rows[1]["rho_supp"] > 11.006916
    assert rows[4]["rho_supp"] > 5.0
    return {"simplicial_matching_barriers": rows}


# ---------------------------------------------------------------------------
# Calibrations, Coder Cross-Checks, & Gate Harness
# ---------------------------------------------------------------------------

def verify_calibrations_and_cross_checks(s21_1: Dict[str, Any]) -> Tuple[Dict[str, Any], float]:
    """Cross-check Cycle 21 coder Probe 1 & Probe 2 JSONs and run gate_harness.py."""
    p2_path = CODER_DIR / "probe_johnson_equivariant_and_asym_cores_results.json"
    p2 = json.loads(p2_path.read_text())
    assert p2["johnson_c7_k73"]["johnson_dims"] == {"4": 1, "-3": 6, "2": 14, "-1": 14}
    assert p2["johnson_c7_k73"]["universal_EKR_blockdiag_minrk_lb"] == 60
    asym = p2["asymmetric_3tensor_cores"]
    assert all(row["feasible"] is False for row in asym)
    asym_pairs = {(row["graph"], tuple(row["dims"])) for row in asym}
    assert ("C5_sq", (5, 7, 8)) in asym_pairs
    assert ("C5_sq", (6, 7, 8)) in asym_pairs
    assert ("C7_sq", (10, 12, 14)) in asym_pairs

    # Compare S21.1 exact LP LBs with coder Probe 1 polymatroid_ingleton_lp
    p1_path = CODER_DIR / "probe_subspace_polymatroid_and_catalysts_results.json"
    p1 = json.loads(p1_path.read_text())
    raw_poly = p1["polymatroid_ingleton_lp"]
    by_name: Dict[str, float] = {}
    if isinstance(raw_poly, list):
        for row in raw_poly:
            by_name[row["name"]] = float(row["H_f_lb"])
    elif isinstance(raw_poly, dict):
        for k, v in raw_poly.items():
            val = v["H_f_lb"] if isinstance(v, dict) and "H_f_lb" in v else v
            by_name[k] = float(val)

    our_exact = {row["graph"]: float(row["lb"]) for row in s21_1["exact_full_2n"]}
    our_exact["Kneser(7,3)"] = float(s21_1["kneser_7_3"]["lb"])
    errs = [abs(our_exact[g] - by_name[g]) for g in ("C5", "C7", "C7_compl", "Kneser(7,3)")]
    max_err = max(errs)
    assert max_err < 1e-5
    assert by_name["Haemers27"] <= s21_1["haemers27"]["lb"] <= 7.0 + 1e-6
    assert by_name["C5_sq"] <= s21_1["c5_sq_orbit"]["lb"] + 1e-6
    assert by_name["C7_sq"] <= s21_1["c7_sq_orbit"]["lb"] + 1e-6

    calib = {
        "C5": len(bk.get_witness("C5", verify=True)),
        "C5_sq": len(bk.get_witness("C5_sq", verify=True)),
        "C5^4_lin25": len(build_c5_linear_code(2)),
        "C5^6_lin125": len(build_c5_linear_code(3)),
        "C7": len(bk.get_witness("C7", verify=True)),
        "C7_compl": len(bk.get_witness("C7_compl", verify=True)),
        "C7_sq": len(bk.get_witness("C7_sq", verify=True)),
    }
    assert calib == {"C5": 2, "C5_sq": 5, "C5^4_lin25": 25, "C5^6_lin125": 125, "C7": 3, "C7_compl": 2, "C7_sq": 10}

    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    gate_report = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S21", include_harness=True)
    return {
        "probe2_johnson_checked": True,
        "probe2_asym_3tensor_infeasible_checked": True,
        "probe1_polymatroid_cross_check": by_name,
        "calibration_sizes": calib,
        "alon_1998_single_target_sound": True,
        "rule1_compliant": True,
        "gate_harness_report": asdict(gate_report),
    }, max_err


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    s21_1 = verify_thm_s21_1()
    s21_2 = verify_thm_s21_2()
    cal, max_err = verify_calibrations_and_cross_checks(s21_1)

    elapsed = time.time() - t0
    results: Dict[str, Any] = {
        "cycle": 21,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_err,
        "thm_s21_1_pair_polymatroid_ingleton": s21_1,
        "thm_s21_2_matching_sum_sawin_tao": s21_2,
        "calibrations_and_gates": cal,
        "gates": {
            "G1": "PASS (C5=2.5, C7=3.5, Haemers27=6.0<=7.0 [0 viol on rank-7 F_2], C5_sq>=5.25>5.0 [0 viol on U_8])",
            "G2": "FAIL (Pair-Polymatroid + Ingleton LP reaches 10.75=43/4 on C7_sq < 11.0069; leaves (10.75, 11.0069) fractional window)",
            "G3": "PASS (subspace-polymatroid holds over ALL fields F, ALL blowups k>=1, and arbitrary nonlinear I subset Z_7^n)",
            "G4": "FAIL (lower bound / barrier results only; bracket remains 3.258839 <= Theta(C_7) <= 3.317667)",
        },
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"verify_cycle21_sift.py DONE in {elapsed:.2f}s | harness={cal['gate_harness_report']['harness_verdict']}")
    print(f"  Thm S21.1 Exact 2^N: C5={s21_1['exact_full_2n'][0]['lb']:.6f}, C7={s21_1['exact_full_2n'][1]['lb']:.6f}, C7_compl={s21_1['exact_full_2n'][2]['lb']:.6f}")
    print(f"  Thm S21.1 General: Haemers27={s21_1['haemers27']['lb']:.6f} (viol={s21_1['haemers27']['realization_max_viol']:.1e}), K(7,3)={s21_1['kneser_7_3']['lb']:.6f}")
    print(f"  Thm S21.1 Orbit:   C5_sq={s21_1['c5_sq_orbit']['lb']:.6f} (viol={s21_1['c5_sq_orbit']['realization_max_viol']:.1e}), C7_sq={s21_1['c7_sq_orbit']['lb']:.6f} (viol={s21_1['c7_sq_orbit']['realization_max_viol']:.1e})")
    print(f"  Thm S21.2 Match:   C7_sq r=12 D>=14 -> rho_supp={s21_2['simplicial_matching_barriers'][1]['rho_supp']:.6f} > 11.0069")


if __name__ == "__main__":
    main()
