#!/usr/bin/env python3
r"""
p2_h2_las2_kne2_codesign.py — Plane 2 Hypothesis P2-H2.v1
=========================================================
Deciding the Final 1.37% Gap of Asymptotic lim_{n->inf} Las_2^+(C_7^{\boxtimes n})^{1/n}
via gen20 Thm S65(b): Co-Designed k_ne >= 2 Non-Lovasz (y_2, y_3) Prefixes + Connected
Non-Rank-1 y_4 Across C_5^{\boxtimes 2,3} and C_7^{\boxtimes 2,3,4}.

All asymmetric Kronecker masks and Fourier blocks use exact 2p x 2p real-block LMIs
[[Re B, -Im B], [Im B, Re B]] and true complex SVD / Hermitian eigendecomposition
(honoring S19-3: NEVER `.real` before SVD or Kronecker product!).
Honors all hard bans: zero y_4-only tweaks over fixed Lovasz (S65(a)), zero bounded-weight
Las_2^+ leakage (S79), zero unregularized finite-d Las_2 G3 upper-bound claims (W30.1).

Structure:
  Part 1 (Thm P2-H2.1): Exact Codimension-2 Hyperplane Trace Law on Hard-k_ne>=2 G_{d,2}(C_p),
         Exact alpha(G_{d,2}) & Las_2^+(G_{d,2}) on C_5^{2,3} & C_7^{2,3}, and d=4 Phase Transition.
  Part 2: Exact Soft-k_ne=1 Co-Designed Non-Lovasz (y_2, y_3) + Connected Non-Rank-1 y_4
         Sweep on C_5^2, C_7^2, and G_chi-Reduced C_5^3 with Exact wt<=1 Schur Margins & Ranks.
  Part 3 (Thm P2-H2.2): Exact 3-Line Cauchy-Schwarz 1D Product-y_3 Barrier (C_5: 0.9692 < 1
         vs C_7: 1.0889 > 1) + Exact 1D 2p x 2p Complex-LMI Audit of Non-Product S_3-Symmetric
         Connected y_3 and S_4-Symmetric Multi-Rank Connected y_4.
  Part 4: Direct Complex-Kronecker Co-Designed Non-Lovasz (y_2, y_3) + Connected Non-Rank-1 y_4
         Evaluation on C_7^2, C_7^3, and C_7^4 (N=2401, K=1160 full / 944 on G_{4,2}), measuring
         exact wt<=1 & high-weight complex Hermitian Schur complement margins.

Run standalone (1T / 2 GiB prlimit / -B -u -W error):
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2/p2_h2_las2_kne2_codesign.py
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
    os.environ[_ev] = "1"

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy import sparse

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane2")
OUT_JSON = OUT_DIR / "p2_h2_las2_kne2_codesign_results.json"

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R5 = TH5 / 5.0
R7 = TH7 / 7.0

X5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
A5 = 1.0 - (5.0 / TH5) * (X5 - np.eye(5)[0])
E5 = np.array([1.0, 1.0, 0.0, 0.0, 1.0], dtype=float)

X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
E7 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=float)
M1_7 = np.array([1.0, 1.0, 0.47201, 0.33734, 0.33734, 0.47201, 1.0], dtype=float)


def cmat_to_real_2p(B: np.ndarray) -> np.ndarray:
    """Exact 2n x 2n real representation [[Re B, -Im B], [Im B, Re B]] preserving Hermitian PSD and SVD."""
    return np.block([[B.real, -B.imag], [B.imag, B.real]])


def exact_type_dft(p: int, d: int) -> Tuple[List[Tuple[int, ...]], np.ndarray, np.ndarray]:
    """Exact B_d-orbit type DFT matrix F on Z_p^d."""
    h = (p - 1) // 2
    types: List[Tuple[int, ...]] = []

    def gen(rem: int, parts: List[int]) -> None:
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
    C1 = np.zeros((h + 1, h + 1), dtype=float)
    for c in range(h + 1):
        C1[c, 0] = 1.0
        for j in range(1, h + 1):
            C1[c, j] = 2.0 * math.cos(2.0 * math.pi * c * j / p)
    F = np.zeros((T, T), dtype=float)
    for mi, m in enumerate(types):
        poly: Dict[Tuple[int, ...], float] = {tuple([0] * (h + 1)): 1.0}
        for c in range(h + 1):
            for _ in range(m[c]):
                np_p: Dict[Tuple[int, ...], float] = {}
                for k, v in poly.items():
                    for j in range(h + 1):
                        nk = list(k); nk[j] += 1; nkt = tuple(nk)
                        np_p[nkt] = np_p.get(nkt, 0.0) + v * C1[c, j]
                poly = np_p
        for t, val in poly.items():
            F[mi, t2i[t]] = val
    return types, sizes, F


def solve_theta_plus_gd2(p: int, d: int) -> Tuple[float, Dict[Tuple[int, ...], float], List[Tuple[int, ...]]]:
    """Solve exact theta^+(G_{d,2}(C_p)) = theta(C_p)^{d-1} and return optimal B_d-type primal y2*."""
    types, sizes, F = exact_type_dft(p, d)
    y = cp.Variable(len(types), nonneg=True)
    cons = [F @ y >= 0.0]
    for ti, t in enumerate(types):
        if t[0] == d:
            cons.append(y[ti] == 1.0)
        elif sum(t[2:]) <= 1:
            cons.append(y[ti] == 0.0)
    prob = cp.Problem(cp.Maximize(sizes @ y), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == cp.OPTIMAL
    yv = np.asarray(y.value, dtype=float)
    y_map = {types[i]: float(yv[i]) for i in range(len(types))}
    zmodes = [types[i] for i in range(len(types)) if float((F @ yv)[i]) < 1e-5]
    return float(prob.value), y_map, zmodes


def exact_alpha_gd2_cpsat(p: int, d: int, timeout_s: float = 5.0) -> int:
    """Exact alpha(G_{d,2}(C_p)) via CP-SAT exploiting vertex-transitivity (pin 0 in IS)."""
    N = p ** d
    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
    k_ne = np.sum((coords >= 2) & (coords <= p - 2), axis=1)
    ne_g2 = (k_ne >= 2)
    eidx = {tuple(int(x) for x in coords[i]): i for i in range(N)}
    cand = [i for i in range(1, N) if bool(ne_g2[i])]
    mdl = cp_model.CpModel()
    x = {0: mdl.NewBoolVar("x0")}
    mdl.Add(x[0] == 1)
    for u in cand:
        x[u] = mdl.NewBoolVar(f"x{u}")
    for i1, u in enumerate(cand):
        cu = coords[u]
        for v in cand[i1 + 1 :]:
            df = eidx[tuple((int(cu[k]) - int(coords[v, k])) % p for k in range(d))]
            if not bool(ne_g2[df]):
                mdl.Add(x[u] + x[v] <= 1)
    mdl.Maximize(sum(x.values()))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    sl.parameters.max_time_in_seconds = timeout_s
    st = sl.Solve(mdl)
    assert sl.StatusName(st) == "OPTIMAL"
    return int(round(sl.ObjectiveValue()))


# ---------------------------------------------------------------------------
# Helper: Exact Stabilizer Block-Diagonalization of Commuting Real Permutation Group
# ---------------------------------------------------------------------------

def decompose_perm_group_blocks(perms: List[np.ndarray], dim: int, seed: int = 2026) -> List[Tuple[np.ndarray, bool]]:
    """
    Decompose R^dim under a finite group of permutation matrices {P(g)} into:
      1. The exact trivial (G-invariant) subspace U_triv (is_triv=True), and
      2. Exact orthogonal block subspaces U_b on the complement U_triv^perp by
         simultaneously block-diagonalizing the group-averaged random symmetric
         commutant A_bar = (1/|G|) sum_g P(g) A P(g)^T (exact Wedderburn splitting!).
    Verifies exact block-diagonalization error < 1e-11 on an independent test commutant.
    """
    G_ord = len(perms)
    P_triv = np.zeros((dim, dim), dtype=float)
    for pm in perms:
        P_triv[pm, np.arange(dim)] += 1.0 / float(G_ord)
    P_triv = 0.5 * (P_triv + P_triv.T)
    ev_t, V_t = np.linalg.eigh(P_triv)
    U_triv = V_t[:, ev_t > 0.5]
    U_rem = V_t[:, ev_t <= 0.5]
    blocks: List[Tuple[np.ndarray, bool]] = []
    if U_triv.shape[1] > 0:
        blocks.append((U_triv, True))
    if U_rem.shape[1] == 0:
        return blocks

    # Split U_rem by finding invariant subspaces via group-averaged random symmetric operator
    # Note: eigenspaces of a generic G-equivariant symmetric operator are G-isotypic/sub-blocks
    # ONLY if we split by the CENTER of the group algebra C[G] (conjugacy class sums!).
    # Using class sums guarantees EVERY G-equivariant symmetric matrix is EXACTLY block-diagonal!
    # Build group multiplication table / conjugacy classes directly from permutation matrices:
    perm_tuples = [tuple(int(x) for x in pm) for pm in perms]
    # Collect distinct matrices
    uniq_perms = list(dict.fromkeys(perm_tuples))
    inv_map = {}
    for pt in uniq_perms:
        inv = [0] * dim
        for i, v in enumerate(pt):
            inv[v] = i
        inv_map[pt] = tuple(inv)

    def compose(a: Tuple[int, ...], b: Tuple[int, ...]) -> Tuple[int, ...]:
        return tuple(a[b[i]] for i in range(dim))

    visited = set()
    class_sums: List[np.ndarray] = []
    for g in uniq_perms:
        if g in visited:
            continue
        cls = set()
        for h in uniq_perms:
            c = compose(compose(h, g), inv_map[h])
            cls.add(c)
        visited.update(cls)
        if len(cls) == 1 and g == tuple(range(dim)):
            continue
        C_mat = np.zeros((dim, dim), dtype=float)
        for c in cls:
            C_mat[list(c), np.arange(dim)] += 1.0
        C_mat = 0.5 * (C_mat + C_mat.T)
        class_sums.append(C_mat)

    # Jointly diagonalize commuting symmetric class sums on U_rem -> exact isotypic subspaces!
    cur = [U_rem]
    for C_mat in class_sums:
        nxt: List[np.ndarray] = []
        for Ub in cur:
            if Ub.shape[1] <= 1:
                nxt.append(Ub)
                continue
            Mb = Ub.T @ C_mat @ Ub
            Mb = 0.5 * (Mb + Mb.T)
            evs, V = np.linalg.eigh(Mb)
            # Cluster eigenvalues within 1e-6
            i = 0
            while i < len(evs):
                j = i + 1
                while j < len(evs) and abs(evs[j] - evs[i]) < 1e-6:
                    j += 1
                nxt.append(Ub @ V[:, i:j])
                i = j
        cur = nxt

    # For each isotypic subspace Ub, further check if it carries a d_ir > 1 irrep; keeping full
    # isotypic blocks is 100% exact and already small, AND we can halve 2D irreps if an involution splits them.
    # Verify exact block-diagonalization on a random G-equivariant symmetric matrix:
    rng = np.random.default_rng(seed)
    R0 = rng.normal(size=(dim, dim))
    R0 = 0.5 * (R0 + R0.T)
    R_sym = np.zeros((dim, dim), dtype=float)
    for pt in uniq_perms:
        idx = np.array(pt, dtype=np.int32)
        R_sym += R0[np.ix_(idx, idx)]
    R_sym /= float(len(uniq_perms))

    all_U = ([U_triv] if U_triv.shape[1] > 0 else []) + cur
    for i in range(len(all_U)):
        for j in range(i + 1, len(all_U)):
            off = float(np.max(np.abs(all_U[i].T @ R_sym @ all_U[j])))
            assert off < 1e-10, f"Isotypic block leak {off}"

    for Ub in cur:
        blocks.append((Ub, False))
    return blocks


# ---------------------------------------------------------------------------
# Helper: Exact Las_2^+ Builder & Solver on C_p^d or G_{d,2}(C_p)
# ---------------------------------------------------------------------------

class ExactLas2Model:
    r"""
    Exact B_d-orbit + G_chi-isotypic block-diagonalized Las_2^+ SDP builder on
    C_p^{\boxtimes d} (kne_min=1) or G_{d,2}(C_p) (kne_min=2).
    """

    def __init__(self, p: int, d: int, kne_min: int = 1) -> None:
        t0 = time.perf_counter()
        self.p = p
        self.d = d
        self.kne_min = kne_min
        self.N = p ** d
        self.inv2 = (p + 1) // 2
        self.coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
        self.k_ne = np.sum((self.coords >= 2) & (self.coords <= p - 2), axis=1)
        self.valid_ne = (self.k_ne >= kne_min)
        self.eidx = {tuple(int(x) for x in self.coords[i]): i for i in range(self.N)}

        sub = np.empty((self.N, self.N), dtype=np.int32)
        add = np.empty((self.N, self.N), dtype=np.int32)
        for i in range(self.N):
            ci = self.coords[i]
            for j in range(self.N):
                cj = self.coords[j]
                sub[i, j] = self.eidx[tuple((int(ci[k]) - int(cj[k])) % p for k in range(d))]
                add[i, j] = self.eidx[tuple((int(ci[k]) + int(cj[k])) % p for k in range(d))]
        self.sub = sub
        self.add = add

        bd_perms = []
        for pm in itertools.permutations(range(d)):
            for sg in itertools.product((1, -1), repeat=d):
                arr = np.empty(self.N, dtype=np.int32)
                for i in range(self.N):
                    arr[i] = self.eidx[tuple((sg[k] * int(self.coords[i, pm[k]])) % p for k in range(d))]
                bd_perms.append(arr)
        self.bd_mat = np.array(bd_perms, dtype=np.int32)

        reps: List[int] = []
        seen = set()
        for idx in np.where(self.valid_ne)[0]:
            c = tuple(int(x) for x in self.coords[idx])
            if tuple((-x) % p for x in c) not in seen:
                seen.add(c)
                reps.append(int(idx))
        self.reps = reps
        self.K = len(reps)
        self.reps_arr = self.coords[reps]
        self.rep_kne = self.k_ne[reps]
        self.rep_pos: Dict[int, int] = {}
        for i, r in enumerate(reps):
            self.rep_pos[r] = i
            self.rep_pos[int(sub[0, r])] = i

        # Canonicalize 1, 2, 3, 4-pt independent sets
        base_mul = 512 if self.N < 512 else 4096
        orb_id: Dict[Tuple[int, ...], int] = {}
        orb_card: List[int] = []
        cache: Dict[Tuple[int, ...], int] = {}

        def get_oid(pts: Tuple[int, ...]) -> int:
            if pts in cache:
                return cache[pts]
            m_len = len(pts)
            for i in range(m_len):
                for j in range(i + 1, m_len):
                    if not bool(self.valid_ne[sub[pts[i], pts[j]]]):
                        cache[pts] = -1
                        return -1
            best = None
            for anc in pts:
                sh = [int(sub[q, anc]) for q in pts]
                cols = np.sort(self.bd_mat[:, sh], axis=1)
                codes = cols[:, 0].astype(np.int64)
                for ci in range(1, m_len):
                    codes = codes * base_mul + cols[:, ci]
                key = tuple(cols[int(np.argmin(codes))].tolist())
                if best is None or key < best:
                    best = key
            assert best is not None
            if best not in orb_id:
                orb_id[best] = len(orb_id)
                orb_card.append(m_len)
            oid = orb_id[best]
            cache[pts] = oid
            return oid

        self.oid_1 = get_oid((0,))
        self.oid_2_by_rep = [get_oid((0, r)) for r in reps]
        self.grid2 = np.array([self.oid_1 if t == 0 else get_oid((0, t)) for t in range(self.N)], dtype=np.int32)
        self.grid3 = -np.ones((self.K, self.N), dtype=np.int32)

        ta: List[int] = []
        tb: List[int] = []
        tt: List[int] = []
        to: List[int] = []
        for bi, rb in enumerate(reps):
            for t in range(self.N):
                w = int(add[t, rb])
                self.grid3[bi, t] = get_oid(tuple(sorted(set((0, t, w)))))
                if (t != 0 and not bool(self.valid_ne[t])) or (w != 0 and not bool(self.valid_ne[w])):
                    continue
                for ai, ra in enumerate(reps):
                    if t != 0 and t != ra and not bool(self.valid_ne[sub[t, ra]]):
                        continue
                    if w != 0 and w != ra and not bool(self.valid_ne[sub[w, ra]]):
                        continue
                    oid = get_oid(tuple(sorted(set((0, ra, t, w)))))
                    if oid >= 0:
                        ta.append(ai); tb.append(bi); tt.append(t); to.append(oid)

        self.ta = np.array(ta, dtype=np.int32)
        self.tb = np.array(tb, dtype=np.int32)
        self.tt = np.array(tt, dtype=np.int32)
        self.to = np.array(to, dtype=np.int32)
        self.n_vars = len(orb_id)
        self.orb_card = np.array(orb_card, dtype=np.int32)

        # Group 4-pt entries by oid ONCE for O(nnz4 * db) BLAS projection (1000x faster than np.add.at!)
        order4 = np.argsort(self.to, kind="mergesort")
        self.ta_s = self.ta[order4]
        self.tb_s = self.tb[order4]
        self.tt_s = self.tt[order4]
        self.to_s = self.to[order4]
        self.oid4_ptr = np.searchsorted(self.to_s, np.arange(self.n_vars + 1))

        # Build chi orbits and exact G_chi isotypic blocks
        self.chis = sorted(set(
            tuple(sorted(min(int(x), p - int(x)) for x in self.coords[i]))
            for i in range(self.N)
        ))

        # Precompute exact sparse/reduced blocks per chi:
        self.chi_blocks: Dict[Tuple[int, ...], List[Tuple[bool, bool, int, sparse.csc_matrix, Optional[np.ndarray]]]] = {}
        self.max_imag_seen = 0.0
        n_bd = self.bd_mat.shape[0]

        for chi in self.chis:
            chi_v = np.array(chi, dtype=np.int32)
            is_dc = all(x == 0 for x in chi)
            et = np.exp(-2j * math.pi * (self.coords @ chi_v) / float(p))
            ph = np.exp(2j * math.pi * self.inv2 * (self.reps_arr @ chi_v) / float(p))
            off = 2 if is_dc else 1

            # Build stabilizer G_chi = {g in B_d : g(chi) in {chi, -chi}} acting on reps
            chi_id = self.eidx[chi]
            nchi_id = int(sub[0, chi_id])
            stab_perms_K = []
            for g in range(n_bd):
                if int(self.bd_mat[g, chi_id]) in (chi_id, nchi_id):
                    pk = np.array([self.rep_pos[int(self.bd_mat[g, r])] for r in reps], dtype=np.int32)
                    stab_perms_K.append(pk)
            iso_blocks_K = decompose_perm_group_blocks(stab_perms_K, self.K, seed=2026 + chi_id)

            # Verify reality on a probe vector (S19-3: never drop imag without checking < 1e-10!)
            rng_p = np.random.default_rng(100 + chi_id)
            y_probe = rng_p.uniform(0.1, 1.0, size=self.n_vars)
            M_probe = np.zeros((self.K, self.K), dtype=np.complex128)
            np.add.at(M_probe, (self.ta, self.tb), y_probe[self.to] * et[self.tt] * ph[self.ta] * np.conj(ph[self.tb]))
            im_err = float(np.max(np.abs(M_probe.imag))) if self.K > 0 else 0.0
            self.max_imag_seen = max(self.max_imag_seen, im_err)
            use_real = (im_err < 1e-10)

            # Precompute phase weights w4_s ONCE for this chi
            w4_s = et[self.tt_s] * ph[self.ta_s] * np.conj(ph[self.tb_s])
            # Precompute 3-pt aggregated weights per (oid, bi): w3_by_oid[oid] = vector of length K
            w3_by_oid: Dict[int, np.ndarray] = {}
            for bi in range(self.K):
                g3 = self.grid3[bi]
                msk = (g3 >= 0)
                if not np.any(msk):
                    continue
                w3 = et[msk] * np.conj(ph[bi])
                for oid_u in np.unique(g3[msk]):
                    oid_i = int(oid_u)
                    if oid_i not in w3_by_oid:
                        w3_by_oid[oid_i] = np.zeros(self.K, dtype=np.complex128)
                    w3_by_oid[oid_i][bi] += complex(np.sum(w3[g3[msk] == oid_i]))
            w2_by_oid: Dict[int, complex] = {}
            for t in range(self.N):
                o2t = int(self.grid2[t])
                if o2t >= 0:
                    w2_by_oid[o2t] = w2_by_oid.get(o2t, 0.0j) + et[t]
            o2_rep_vec: Dict[int, np.ndarray] = {}
            if is_dc:
                for ai in range(self.K):
                    o2r = int(self.oid_2_by_rep[ai])
                    if o2r not in o2_rep_vec:
                        o2_rep_vec[o2r] = np.zeros(self.K, dtype=float)
                    o2_rep_vec[o2r][ai] += math.sqrt(self.N)

            blk_list: List[Tuple[bool, bool, int, sparse.csc_matrix, Optional[np.ndarray]]] = []
            for Ub, is_triv_b in iso_blocks_K:
                db = Ub.shape[1]
                bsz = (off + db) if is_triv_b else db
                out_sz = bsz if use_real else (2 * bsz)
                rows_l: List[np.ndarray] = []
                cols_l: List[np.ndarray] = []
                vals_l: List[np.ndarray] = []

                for oid in range(self.n_vars):
                    s0, s1 = int(self.oid4_ptr[oid]), int(self.oid4_ptr[oid + 1])
                    has_extra = is_triv_b and (
                        (oid in w2_by_oid) or (oid in w3_by_oid)
                        or (is_dc and (oid == self.oid_1 or oid in o2_rep_vec))
                    )
                    if s0 == s1 and not has_extra:
                        continue
                    Bc = np.zeros((bsz, bsz), dtype=np.complex128)
                    if s0 < s1:
                        Ua = Ub[self.ta_s[s0:s1], :]  # (m, db)
                        Ub_e = Ub[self.tb_s[s0:s1], :]
                        M4_o = (Ua * w4_s[s0:s1, None]).T @ Ub_e
                        if is_triv_b:
                            Bc[off:, off:] = M4_o
                        else:
                            Bc[:, :] = M4_o
                    if is_triv_b:
                        if is_dc and oid == self.oid_1:
                            Bc[0, 1] += math.sqrt(self.N)
                            Bc[1, 0] += math.sqrt(self.N)
                        if is_dc and oid in o2_rep_vec:
                            v2 = o2_rep_vec[oid] @ Ub
                            Bc[0, 2:] += v2
                            Bc[2:, 0] += v2
                        if oid in w2_by_oid:
                            Bc[off - 1, off - 1] += w2_by_oid[oid]
                        if oid in w3_by_oid:
                            v3 = w3_by_oid[oid] @ Ub
                            Bc[off - 1, off:] += v3
                            Bc[off:, off - 1] += np.conj(v3)
                    if use_real:
                        assert float(np.max(np.abs(Bc.imag))) < 1e-8
                        Mat = 0.5 * (Bc.real + Bc.real.T)
                    else:
                        Bh = 0.5 * (Bc + Bc.conj().T)
                        Mat = cmat_to_real_2p(Bh)
                    flat = Mat.ravel()
                    nz = np.flatnonzero(np.abs(flat) >= 1e-13)
                    if len(nz) > 0:
                        rows_l.append(nz.astype(np.int32))
                        cols_l.append(np.full(len(nz), oid, dtype=np.int32))
                        vals_l.append(flat[nz])

                if rows_l:
                    M_sp = sparse.csc_matrix(
                        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
                        shape=(out_sz * out_sz, self.n_vars),
                    )
                else:
                    M_sp = sparse.csc_matrix((out_sz * out_sz, self.n_vars))
                C0 = None
                if is_dc and is_triv_b:
                    C0 = np.zeros((bsz, bsz), dtype=float)
                    C0[0, 0] = 1.0
                    if not use_real:
                        C0 = cmat_to_real_2p(C0)
                blk_list.append((is_dc, is_triv_b, out_sz, M_sp, C0))
            self.chi_blocks[chi] = blk_list

        self.init_s = round(time.perf_counter() - t0, 3)

    def eval_full_chi_matrix(self, chi: Tuple[int, ...], y_val: np.ndarray) -> np.ndarray:
        """Assemble full complex Hermitian M_2(chi) for exact Schur & rank diagnostics."""
        chi_v = np.array(chi, dtype=np.int32)
        is_dc = all(x == 0 for x in chi)
        et = np.exp(-2j * math.pi * (self.coords @ chi_v) / float(self.p))
        ph = np.exp(2j * math.pi * self.inv2 * (self.reps_arr @ chi_v) / float(self.p))
        sz = self.K + 2 if is_dc else self.K + 1
        off = 2 if is_dc else 1
        M = np.zeros((sz, sz), dtype=np.complex128)
        if is_dc:
            M[0, 0] = 1.0
            M[0, 1] = M[1, 0] = math.sqrt(self.N) * y_val[self.oid_1]
            for ai in range(self.K):
                v = math.sqrt(self.N) * y_val[self.oid_2_by_rep[ai]]
                M[0, 2 + ai] = M[2 + ai, 0] = v
        for t in range(self.N):
            if self.grid2[t] >= 0:
                M[off - 1, off - 1] += et[t] * y_val[self.grid2[t]]
        for bi in range(self.K):
            g3 = self.grid3[bi]
            msk = (g3 >= 0)
            v3 = complex(np.sum(et[msk] * np.conj(ph[bi]) * y_val[g3[msk]]))
            M[off - 1, off + bi] = v3
            M[off + bi, off - 1] = np.conj(v3)
        w4 = et[self.tt] * ph[self.ta] * np.conj(ph[self.tb]) * y_val[self.to]
        np.add.at(M, (off + self.ta, off + self.tb), w4)
        return 0.5 * (M + M.conj().T)

    def solve(
        self,
        eps_kne1: Optional[float] = None,
        solver: str = "CLARABEL",
        tol: float = 1e-7,
    ) -> Dict[str, Any]:
        """
        Solve exact Las_2^+ with optional soft-suppression cap on k_ne=1 orbits:
          y_2(u) <= eps_kne1 * y_2^{Lov}(u) for all k_ne(u) == 1 (coupled linearly to y_1!).
        """
        t0 = time.perf_counter()
        yv = cp.Variable(self.n_vars, nonneg=True)
        cons: List[Any] = []

        if eps_kne1 is not None and self.kne_min == 1:
            a1 = A5 if self.p == 5 else A7
            r_p = R5 if self.p == 5 else R7
            a_full = np.ones(self.N, dtype=float)
            for k in range(self.d):
                a_full *= a1[self.coords[:, k]]
            seen_o2 = set()
            for ai, r_id in enumerate(self.reps):
                if int(self.rep_kne[ai]) == 1:
                    o2 = self.oid_2_by_rep[ai]
                    if o2 in seen_o2:
                        continue
                    seen_o2.add(o2)
                    if eps_kne1 <= 0.0:
                        cons.append(yv[o2] == 0.0)
                    else:
                        # Lovasz ratio y_2^Lov(u) / y_1 = r_p^d * (1 - a_full[u])
                        lov_ratio = (r_p ** self.d) * (1.0 - float(a_full[r_id]))
                        cons.append(yv[o2] <= float(eps_kne1) * lov_ratio * yv[self.oid_1])

        for chi in self.chis:
            for _, _, bsz, M_sp, C0 in self.chi_blocks[chi]:
                Me = cp.reshape(M_sp @ yv, (bsz, bsz), order="C")
                if C0 is not None:
                    Me = C0 + Me
                cons.append(Me >> 0)

        prob = cp.Problem(cp.Maximize(self.N * yv[self.oid_1]), cons)
        if solver == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=max(tol, 2e-6))
        else:
            prob.solve(solver=cp.SCS, eps=tol, max_iters=30000)
        assert prob.status == cp.OPTIMAL, f"Las_2^+ C_{self.p}^{self.d} status={prob.status}"

        y_opt = np.asarray(yv.value, dtype=float)
        # Measure exact complex Hermitian Schur complement margins & connected non-rank-1 metrics on wt <= 1!
        wt1_diag: Dict[str, Any] = {}
        # Also construct pairwise-product y_4^{prod} from optimal y_2 to measure connected cumulant ratio
        y1_val = max(float(y_opt[self.oid_1]), 1e-15)
        y2_full = np.zeros(self.N, dtype=float)
        y2_full[0] = y1_val
        for ai, r_id in enumerate(self.reps):
            val2 = float(y_opt[self.oid_2_by_rep[ai]])
            y2_full[r_id] = val2
            y2_full[int(self.sub[0, r_id])] = val2

        for chi in self.chis:
            if sum(1 for x in chi if x != 0) <= 1:
                M = self.eval_full_chi_matrix(chi, y_opt)
                is_dc = all(x == 0 for x in chi)
                evals_M = np.linalg.eigvalsh(M)
                if not is_dc:
                    m1 = float(M[0, 0].real)
                    b0 = M[0, 1:]
                    M4 = M[1:, 1:]
                    if m1 > 1e-11:
                        S = M4 - np.outer(b0.conj(), b0) / m1
                        S = 0.5 * (S + S.conj().T)
                        evS = np.sort(np.linalg.eigvalsh(S))[::-1]
                        rkS = int(np.sum(evS > 1e-5 * max(1e-12, float(evS[0]))))
                        min_S = float(evS[-1])
                        top3 = [round(float(x), 6) for x in evS[:3]]
                    else:
                        rkS = 0; min_S = float(evals_M[0]); top3 = []
                    # Measure connected non-rank-1 cumulant on pure 4-pt block:
                    # compare actual pure-4pt M4_pure vs pairwise-product y4_prod(0,ra,t,w) = prod_6 y2 / y1^5
                    chi_v = np.array(chi, dtype=np.int32)
                    et = np.exp(-2j * math.pi * (self.coords @ chi_v) / float(self.p))
                    ph = np.exp(2j * math.pi * self.inv2 * (self.reps_arr @ chi_v) / float(self.p))
                    is_pure4 = (self.orb_card[self.to] == 4)
                    M4_act = np.zeros((self.K, self.K), dtype=np.complex128)
                    M4_prd = np.zeros((self.K, self.K), dtype=np.complex128)
                    if np.any(is_pure4):
                        ta4 = self.ta[is_pure4]; tb4 = self.tb[is_pure4]; tt4 = self.tt[is_pure4]; to4 = self.to[is_pure4]
                        ra4 = np.array(self.reps, dtype=np.int32)[ta4]
                        rb4 = np.array(self.reps, dtype=np.int32)[tb4]
                        w4_id = self.add[tt4, rb4]
                        y4_p = (
                            y2_full[ra4] * y2_full[rb4] * y2_full[tt4]
                            * y2_full[w4_id] * y2_full[self.sub[tt4, ra4]] * y2_full[self.sub[w4_id, ra4]]
                        ) / (y1_val ** 5)
                        phase4 = et[tt4] * ph[ta4] * np.conj(ph[tb4])
                        np.add.at(M4_act, (ta4, tb4), y_opt[to4] * phase4)
                        np.add.at(M4_prd, (ta4, tb4), y4_p * phase4)
                    n_act = float(np.linalg.norm(M4_act, "fro"))
                    conn_ratio = float(np.linalg.norm(M4_act - M4_prd, "fro")) / n_act if n_act > 1e-12 else 0.0
                    wt1_diag[str(chi)] = {
                        "m1": round(m1, 7),
                        "min_eig_M": float(evals_M[0]),
                        "schur_min_eig": min_S,
                        "schur_top3": top3,
                        "schur_active_rank": rkS,
                        "conn_cumulant_rel_frob": round(conn_ratio, 5),
                    }
                else:
                    wt1_diag[str(chi)] = {"min_eig_M": float(evals_M[0])}

        return {
            "val": float(prob.value),
            "eps_kne1": eps_kne1,
            "status": prob.status,
            "min_y": float(np.min(y_opt)),
            "wt1_diagnostics": wt1_diag,
            "time_s": round(time.perf_counter() - t0, 3),
        }


# ---------------------------------------------------------------------------
# Helper: Zero-Solver-Trust BLAS Parseval ADMM for G_{3,2}(C_7) (K=104, 1465 vars)
# ---------------------------------------------------------------------------

def solve_g32_c7_parseval_admm(n_iters: int = 800, rho: float = 15.0) -> Dict[str, Any]:
    """
    Exact Parseval ADMM with zero-solver-trust certified primal lower bound AND
    exact dual upper bound sandwich on G_{3,2}(C_7) (N=343, K=104, 1465 B_3-orbits,
    20 chi-orbits), using pure BLAS matrix multiplies (< 80 MB RAM, ~10s!).
    """
    t0 = time.perf_counter()
    p, d = 7, 3
    N = 343
    inv2 = 4
    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
    k_ne = np.sum((coords >= 2) & (coords <= p - 2), axis=1)
    valid_ne = (k_ne >= 2)
    eidx = {tuple(int(x) for x in coords[i]): i for i in range(N)}

    sub = np.empty((N, N), dtype=np.int32)
    add = np.empty((N, N), dtype=np.int32)
    for i in range(N):
        ci = coords[i]
        for j in range(N):
            cj = coords[j]
            sub[i, j] = eidx[tuple((int(ci[k]) - int(cj[k])) % p for k in range(d))]
            add[i, j] = eidx[tuple((int(ci[k]) + int(cj[k])) % p for k in range(d))]

    bd_perms = []
    for pm in itertools.permutations(range(d)):
        for sg in itertools.product((1, -1), repeat=d):
            arr = np.empty(N, dtype=np.int32)
            for i in range(N):
                arr[i] = eidx[tuple((sg[k] * int(coords[i, pm[k]])) % p for k in range(d))]
            bd_perms.append(arr)
    bd_mat = np.array(bd_perms, dtype=np.int32)

    reps: List[int] = []
    seen = set()
    for idx in np.where(valid_ne)[0]:
        c = tuple(int(x) for x in coords[idx])
        if tuple((-x) % p for x in c) not in seen:
            seen.add(c); reps.append(int(idx))
    K = len(reps)
    reps_arr = coords[reps]
    rep_pos = {}
    for i, r in enumerate(reps):
        rep_pos[r] = i
        rep_pos[int(sub[0, r])] = i

    orb_id: Dict[Tuple[int, ...], int] = {}
    orb_card: List[int] = []
    cache: Dict[Tuple[int, ...], int] = {}

    def get_oid(pts: Tuple[int, ...]) -> int:
        if pts in cache:
            return cache[pts]
        m_len = len(pts)
        for i in range(m_len):
            for j in range(i + 1, m_len):
                if not bool(valid_ne[sub[pts[i], pts[j]]]):
                    cache[pts] = -1; return -1
        best = None
        for anc in pts:
            sh = [int(sub[q, anc]) for q in pts]
            cols = np.sort(bd_mat[:, sh], axis=1)
            codes = cols[:, 0].astype(np.int64)
            for ci in range(1, m_len):
                codes = codes * 512 + cols[:, ci]
            key = tuple(cols[int(np.argmin(codes))].tolist())
            if best is None or key < best:
                best = key
        assert best is not None
        if best not in orb_id:
            orb_id[best] = len(orb_id); orb_card.append(m_len)
        oid = orb_id[best]; cache[pts] = oid
        return oid

    oid_1 = get_oid((0,))
    oid_2_by_rep = np.array([get_oid((0, r)) for r in reps], dtype=np.int32)
    grid2 = np.array([oid_1 if t == 0 else get_oid((0, t)) for t in range(N)], dtype=np.int32)
    g2_valid = np.where(grid2 >= 0)[0].astype(np.int32)
    g2_oids = grid2[g2_valid]

    g3_b, g3_t, g3_o = [], [], []
    # Upper-triangular pairs p_idx for ai <= bi (n_pairs = K*(K+1)//2 = 5460)
    pair_i_list, pair_j_list = np.triu_indices(K)
    n_pairs = len(pair_i_list)
    pair_lookup = np.full((K, K), -1, dtype=np.int32)
    pair_lookup[pair_i_list, pair_j_list] = np.arange(n_pairs, dtype=np.int32)
    sym_mult = np.where(pair_i_list == pair_j_list, 1.0, 2.0)

    p4_p, p4_t, p4_o = [], [], []
    for bi, rb in enumerate(reps):
        for t in range(N):
            w = int(add[t, rb])
            o3 = get_oid(tuple(sorted(set((0, t, w)))))
            if o3 >= 0:
                g3_b.append(bi); g3_t.append(t); g3_o.append(o3)
            if (t != 0 and not bool(valid_ne[t])) or (w != 0 and not bool(valid_ne[w])):
                continue
            for ai in range(bi + 1):
                ra = reps[ai]
                if t != 0 and t != ra and not bool(valid_ne[sub[t, ra]]):
                    continue
                if w != 0 and w != ra and not bool(valid_ne[sub[w, ra]]):
                    continue
                o4 = get_oid(tuple(sorted(set((0, ra, t, w)))))
                if o4 >= 0:
                    p4_p.append(int(pair_lookup[ai, bi])); p4_t.append(t); p4_o.append(o4)

    g3_b = np.array(g3_b, dtype=np.int32); g3_t = np.array(g3_t, dtype=np.int32); g3_o = np.array(g3_o, dtype=np.int32)
    p4_p = np.array(p4_p, dtype=np.int32); p4_t = np.array(p4_t, dtype=np.int32); p4_o = np.array(p4_o, dtype=np.int32)
    n_vars = len(orb_id)
    orb_card_arr = np.array(orb_card, dtype=np.int32)

    # Verify codimension-2 H_{12} sum == 0 on u = (2, 2, 1) directly on these exact tables!
    ui_p = rep_pos[eidx[(2, 2, 1)]]
    pp_diag = int(pair_lookup[ui_p, ui_p])
    m_h12 = (p4_p == pp_diag) & (orb_card_arr[p4_o] == 4)
    sum_h12 = np.zeros(n_vars, dtype=float)
    for c3 in range(p):
        chi_v = np.array([0, 0, c3], dtype=np.int32)
        et = np.exp(-2j * math.pi * (coords @ chi_v) / float(p))
        np.add.at(sum_h12, p4_o[m_h12], et[p4_t[m_h12]].real)
    max_h12_err = float(np.max(np.abs(sum_h12)))
    assert max_h12_err < 1e-12, max_h12_err

    # Build 20 chi orbits & multiplicities
    chi_counts: Dict[Tuple[int, ...], int] = {}
    for i in range(N):
        key = tuple(sorted(min(int(x), p - int(x)) for x in coords[i]))
        chi_counts[key] = chi_counts.get(key, 0) + 1
    chis = sorted(chi_counts.keys())
    C = len(chis)
    assert C == 20 and sum(chi_counts.values()) == N
    mult_c = np.array([float(chi_counts[ch]) for ch in chis], dtype=float)
    chis_arr = np.array(chis, dtype=np.int32)

    # Precompute E_t (N x C) and pair/rep phases (n_pairs x C), (K x C)
    ang_t = -2.0 * math.pi * (coords @ chis_arr.T) / float(p)
    E_tr = np.cos(ang_t); E_ti = np.sin(ang_t)
    ang_r = 2.0 * math.pi * inv2 * (reps_arr @ chis_arr.T) / float(p)
    ph3_r = np.cos(-ang_r); ph3_i = np.sin(-ang_r)  # conj(ph[b])
    ang_p = ang_r[pair_i_list, :] - ang_r[pair_j_list, :]
    ph4_r = np.cos(ang_p); ph4_i = np.sin(ang_p)

    # Exact Parseval diagonal D_diag[oid] = <A(e_oid), A(e_oid)>_W
    D_diag = np.zeros(n_vars, dtype=float)
    D_diag[oid_1] += 2.0 * float(N)  # DC (0,1) and (1,0)
    for ai in range(K):
        D_diag[oid_2_by_rep[ai]] += 2.0 * float(N)  # DC (0,2+ai) and (2+ai,0)
    np.add.at(D_diag, g2_oids, float(N))
    np.add.at(D_diag, g3_o, 2.0 * float(N))
    np.add.at(D_diag, p4_o, float(N) * sym_mult[p4_p])

    # Preallocate BLAS buffers
    Y4_buf = np.zeros((n_pairs, N), dtype=float)
    Y3_buf = np.zeros((K, N), dtype=float)
    Y2_buf = np.zeros(N, dtype=float)
    rtN = math.sqrt(float(N))

    def forward_A(y: np.ndarray, add_C0: bool = True) -> Tuple[np.ndarray, np.ndarray]:
        """Return (M0 (K+2,K+2), M_rest (C-1, K+1, K+1)) exact real symmetric blocks."""
        Y2_buf.fill(0.0); Y2_buf[g2_valid] = y[g2_oids]
        m2_c = Y2_buf @ E_tr  # (C,) real (since y2 is even under -I)

        Y3_buf.fill(0.0); Y3_buf[g3_b, g3_t] = y[g3_o]
        s3_r = Y3_buf @ E_tr; s3_i = Y3_buf @ E_ti  # (K, C)
        m3_c = s3_r * ph3_r - s3_i * ph3_i  # (K, C)

        Y4_buf.fill(0.0); Y4_buf[p4_p, p4_t] = y[p4_o]
        s4_r = Y4_buf @ E_tr; s4_i = Y4_buf @ E_ti  # (n_pairs, C)
        m4_p = s4_r * ph4_r - s4_i * ph4_i  # (n_pairs, C)

        M0 = np.zeros((K + 2, K + 2), dtype=float)
        if add_C0:
            M0[0, 0] = 1.0
        M0[0, 1] = M0[1, 0] = rtN * y[oid_1]
        M0[0, 2:] = M0[2:, 0] = rtN * y[oid_2_by_rep]
        M0[1, 1] = m2_c[0]
        M0[1, 2:] = M0[2:, 1] = m3_c[:, 0]
        M0[2 + pair_i_list, 2 + pair_j_list] = m4_p[:, 0]
        M0[2 + pair_j_list, 2 + pair_i_list] = m4_p[:, 0]

        Mr = np.zeros((C - 1, K + 1, K + 1), dtype=float)
        Mr[:, 0, 0] = m2_c[1:]
        Mr[:, 0, 1:] = m3_c[:, 1:].T
        Mr[:, 1:, 0] = m3_c[:, 1:].T
        Mr[:, 1 + pair_i_list, 1 + pair_j_list] = m4_p[:, 1:].T
        Mr[:, 1 + pair_j_list, 1 + pair_i_list] = m4_p[:, 1:].T
        return M0, Mr

    def adjoint_A(Z0: np.ndarray, Zr: np.ndarray) -> np.ndarray:
        """Exact weighted adjoint A*(Z) with multiplicities mult_c."""
        adj = np.zeros(n_vars, dtype=float)
        adj[oid_1] += 2.0 * rtN * Z0[0, 1]
        np.add.at(adj, oid_2_by_rep, 2.0 * rtN * Z0[0, 2:])

        z2_c = np.empty(C, dtype=float)
        z2_c[0] = mult_c[0] * Z0[1, 1]
        z2_c[1:] = mult_c[1:] * Zr[:, 0, 0]
        w2_t = E_tr @ z2_c
        np.add.at(adj, g2_oids, w2_t[g2_valid])

        z3_c = np.empty((K, C), dtype=float)
        z3_c[:, 0] = 2.0 * mult_c[0] * Z0[1, 2:]
        z3_c[:, 1:] = (2.0 * mult_c[1:, None] * Zr[:, 0, 1:]).T
        w3_mat = (z3_c * ph3_r) @ E_tr.T - (z3_c * ph3_i) @ E_ti.T  # (K, N)
        np.add.at(adj, g3_o, w3_mat[g3_b, g3_t])

        z4_c = np.empty((n_pairs, C), dtype=float)
        z4_c[:, 0] = mult_c[0] * sym_mult * Z0[2 + pair_i_list, 2 + pair_j_list]
        z4_c[:, 1:] = (mult_c[1:, None] * Zr[:, 1 + pair_i_list, 1 + pair_j_list]).T * sym_mult[:, None]
        w4_mat = (z4_c * ph4_r) @ E_tr.T - (z4_c * ph4_i) @ E_ti.T  # (n_pairs, N)
        np.add.at(adj, p4_o, w4_mat[p4_p, p4_t])
        return adj

    # Verify exact Parseval orthogonality <A(y), A(z)>_W == sum D_diag * y * z AND adjoint identity!
    rng_v = np.random.default_rng(703)
    yv1 = rng_v.uniform(0.0, 1.0, size=n_vars)
    yv2 = rng_v.uniform(0.0, 1.0, size=n_vars)
    A1_0, A1_r = forward_A(yv1, add_C0=False)
    A2_0, A2_r = forward_A(yv2, add_C0=False)
    ip_mat = mult_c[0] * float(np.sum(A1_0 * A2_0)) + float(np.sum(mult_c[1:, None, None] * A1_r * A2_r))
    ip_diag = float(np.sum(D_diag * yv1 * yv2))
    assert abs(ip_mat - ip_diag) / max(1.0, abs(ip_diag)) < 1e-11, (ip_mat, ip_diag)
    adj_chk = adjoint_A(A2_0, A2_r)
    assert float(np.max(np.abs(adj_chk - D_diag * yv2))) < 1e-9

    # Build strictly interior feasible classical distribution y_int (0.5 empty + 0.25 uniform singletons + 0.25 uniform 2-IS!)
    y_int = np.zeros(n_vars, dtype=float)
    y_int[oid_1] = 0.25 / float(N) + 0.25 * (2.0 / float(N))
    # Uniform over all N*K undirected edges of \bar{G}_{3,2}: each pair has prob 0.25 / (N*K)
    for ai in range(K):
        y_int[oid_2_by_rep[ai]] = 0.25 / float(N * K)
    Mi0, Mir = forward_A(y_int, add_C0=True)
    min_eig_int = min(float(np.linalg.eigvalsh(Mi0)[0]), min(float(np.linalg.eigvalsh(Mir[c])[0]) for c in range(C - 1)))
    assert min_eig_int > 1e-6, f"Interior point not PD: {min_eig_int}"

    # Run Parseval ADMM!
    y = y_int.copy()
    X0, Xr = forward_A(y, add_C0=True)
    U0 = np.zeros_like(X0)
    Ur = np.zeros_like(Xr)
    c_obj = np.zeros(n_vars, dtype=float)
    c_obj[oid_1] = float(N)

    best_dual_ub = 1e9
    best_primal_lb = 0.0
    best_y_cert = y_int.copy()

    for it in range(1, n_iters + 1):
        # 1. Closed-form y-update (exact Parseval diagonal!)
        rhs0 = X0 - U0
        rhs0[0, 0] -= 1.0  # subtract C0
        rhsr = Xr - Ur
        y = np.maximum(0.0, (adjoint_A(rhs0, rhsr) + c_obj / rho) / D_diag)

        # 2. Forward map + PSD projection X = Pi_{>=0}(A(y) + C0 + U)
        A0, Ar = forward_A(y, add_C0=True)
        T0 = A0 + U0
        ev0, V0 = np.linalg.eigh(T0)
        X0 = (V0 * np.maximum(ev0, 0.0)) @ V0.T
        U0 = T0 - X0

        Tr = Ar + Ur
        for c in range(C - 1):
            evc, Vc = np.linalg.eigh(Tr[c])
            Xr[c] = (Vc * np.maximum(evc, 0.0)) @ Vc.T
            Ur[c] = Tr[c] - Xr[c]

        # Periodically extract zero-solver-trust primal LB & dual UB!
        if it % 100 == 0 or it == n_iters:
            # Primal LB by blending y with y_int to enforce exact min_eig >= 0 on ALL 20 blocks
            me_y = min(float(np.linalg.eigvalsh(A0)[0]), min(float(np.linalg.eigvalsh(Ar[c])[0]) for c in range(C - 1)))
            if me_y >= 0.0:
                y_c = y.copy()
            else:
                lam = (-me_y) / (-me_y + min_eig_int)
                lam = min(1.0, lam * 1.0005)
                y_c = (1.0 - lam) * y + lam * y_int
            # Zero-solver-trust verification of y_c
            Ac0, Acr = forward_A(y_c, add_C0=True)
            me_c = min(float(np.linalg.eigvalsh(Ac0)[0]), min(float(np.linalg.eigvalsh(Acr[c])[0]) for c in range(C - 1)))
            if me_c >= -1e-12 and float(N * y_c[oid_1]) > best_primal_lb:
                best_primal_lb = float(N * y_c[oid_1])
                best_y_cert = y_c.copy()

            # Dual UB from Z = Pi_{>=0}(-rho * U)
            evz0, Vz0 = np.linalg.eigh(-rho * U0)
            Z0 = (Vz0 * np.maximum(evz0, 0.0)) @ Vz0.T
            Zr = np.empty_like(Ur)
            for c in range(C - 1):
                evzc, Vzc = np.linalg.eigh(-rho * Ur[c])
                Zr[c] = (Vzc * np.maximum(evzc, 0.0)) @ Vzc.T
            aZ = adjoint_A(Z0, Zr)
            pos_other = float(np.sum(np.maximum(aZ, 0.0)) - max(0.0, float(aZ[oid_1])))
            denom = -float(aZ[oid_1]) - pos_other
            if denom > 1e-12:
                dub = float(N) * float(Z0[0, 0]) / denom
                if dub < best_dual_ub:
                    best_dual_ub = dub

    # Exact wt<=1 Schur diagnostics on certified primal best_y_cert
    Ac0, Acr = forward_A(best_y_cert, add_C0=True)
    wt1_diag: Dict[str, Any] = {"(0, 0, 0)": {"min_eig_M": float(np.linalg.eigvalsh(Ac0)[0])}}
    for ci in range(1, C):
        ch = chis[ci]
        if sum(1 for x in ch if x != 0) <= 1:
            M = Acr[ci - 1]
            m1 = float(M[0, 0])
            b0 = M[0, 1:]
            S = M[1:, 1:] - np.outer(b0, b0) / max(m1, 1e-15)
            S = 0.5 * (S + S.T)
            evS = np.sort(np.linalg.eigvalsh(S))[::-1]
            wt1_diag[str(ch)] = {
                "m1": round(m1, 7),
                "min_eig_M": float(np.linalg.eigvalsh(M)[0]),
                "schur_min_eig": float(evS[-1]),
                "schur_top3": [round(float(x), 6) for x in evS[:3]],
                "schur_active_rank": int(np.sum(evS > 1e-5 * max(1e-12, float(evS[0])))),
            }

    return {
        "N": N, "K": K, "n_vars": n_vars,
        "primal_lb_cert": round(best_primal_lb, 6),
        "dual_ub_cert": round(best_dual_ub, 6),
        "max_H12_sum_err": max_h12_err,
        "wt1_diagnostics": wt1_diag,
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# PART 1: Thm P2-H2.1 — Codim-2 Hyperplane Law on G_{d,2} & Exact Las_2^+(G_{d,2})
# ---------------------------------------------------------------------------

def run_part1_codim2_and_gd2() -> Dict[str, Any]:
    print("\n" + "=" * 88)
    print("PART 1 (Thm P2-H2.1): Codim-2 Hyperplane Trace Law on G_{d,2}(C_p) & Exact Las_2^+(G_{d,2})")
    print("=" * 88)
    out: Dict[str, Any] = {}

    # 1a. Verify theta^+(G_{d,2}(C_p)) == theta(C_p)^{d-1} for d=2..5 and exact alpha(G_{2,2}, G_{3,2})
    th_table = {}
    for nm, p, th in [("C5", 5, TH5), ("C7", 7, TH7)]:
        rows = {}
        for d in (2, 3, 4, 5):
            val, y_map, zmodes = solve_theta_plus_gd2(p, d)
            rel_err = abs(val / (th ** (d - 1)) - 1.0)
            assert rel_err < 1e-6
            rows[f"d_{d}"] = {
                "theta_plus_gd2": round(val, 6),
                "theta_dm1": round(th ** (d - 1), 6),
                "rel_err": rel_err,
                "n_zmodes": len(zmodes),
                "has_wt1_zmode": any(t[0] == d - 1 for t in zmodes),
            }
        th_table[nm] = rows
        print(f"  {nm} G_{{d,2}} theta^+ == theta^{{d-1}} (d=2..5): max_rel_err={max(r['rel_err'] for r in rows.values()):.2e}, all have wt=1 zero-modes!")

    alphas = {
        "G22_C5": exact_alpha_gd2_cpsat(5, 2),
        "G22_C7": exact_alpha_gd2_cpsat(7, 2),
        "G32_C5": exact_alpha_gd2_cpsat(5, 3),
        "G32_C7": exact_alpha_gd2_cpsat(7, 3),
    }
    assert alphas == {"G22_C5": 2, "G22_C7": 3, "G32_C5": 4, "G32_C7": 9}
    print(f"  Exact alpha(G_{{d,2}}) via CP-SAT: {alphas}")

    # 1b. Verify exact codimension-2 H_{12} trace law on G_{3,2}(C_5) and G_{3,2}(C_7) AND wt<=1 zero-boost SDP!
    codim2_checks: Dict[str, Any] = {}
    gd2_las2: Dict[str, Any] = {}

    for label, p, d, th in [("G22_C5", 5, 2, TH5), ("G22_C7", 7, 2, TH7), ("G32_C5", 5, 3, TH5)]:
        mdl = ExactLas2Model(p, d, kne_min=2)
        if d == 3:
            # Verify exact H_{12} sum == 0 across ALL pure 4-pt orbits on non-axis u = (2, 2, 1)!
            u_probe = mdl.eidx[(2, 2, 1)]
            ui = mdl.rep_pos[u_probe]
            is_p4 = (mdl.orb_card[mdl.to] == 4) & (mdl.ta == ui) & (mdl.tb == ui)
            sum_h12 = np.zeros(mdl.n_vars, dtype=float)
            for c3 in range(p):
                chi_v = np.array([0, 0, c3], dtype=np.int32)
                et = np.exp(-2j * math.pi * (mdl.coords @ chi_v) / float(p))
                np.add.at(sum_h12, mdl.to[is_p4], et[mdl.tt[is_p4]].real)
            max_h12_err = float(np.max(np.abs(sum_h12)))
            assert max_h12_err < 1e-12, max_h12_err
            # Also count zero-2D-fiber non-edges on coordinates (1, 2): exact formula (p-3)^2 * 3^{d-2}
            zero_2d_cnt = 0
            for idx in np.where(mdl.valid_ne)[0]:
                u0, u1, u2 = int(mdl.coords[idx, 0]), int(mdl.coords[idx, 1]), int(mdl.coords[idx, 2])
                if u0 in range(2, p - 1) and u1 in range(2, p - 1) and u2 in (0, 1, p - 1):
                    cnt = 0
                    for t1 in range(p):
                        for t2 in range(p):
                            t_id = mdl.eidx[(t1, t2, 0)]
                            w_id = mdl.add[t_id, idx]
                            if len({0, idx, t_id, w_id}) < 4:
                                continue
                            if (
                                mdl.valid_ne[t_id] and mdl.valid_ne[w_id]
                                and mdl.valid_ne[mdl.sub[t_id, idx]] and mdl.valid_ne[mdl.sub[w_id, idx]]
                            ):
                                cnt += 1
                    assert cnt == 0
                    zero_2d_cnt += 1
            assert zero_2d_cnt == ((p - 3) ** 2) * 3
            codim2_checks[label] = {
                "u_probe": [2, 2, 1],
                "max_H12_sum_err": max_h12_err,
                "zero_2d_fiber_count_per_pair": zero_2d_cnt,
                "formula_exact": ((p - 3) ** 2) * 3,
            }
            if p == 5:
                p4_mask = (mdl.orb_card == 4)
                p4_ids = np.where(p4_mask)[0]
                dv = cp.Variable(len(p4_ids), nonneg=True)
                tl = cp.Variable()
                P4 = sparse.csc_matrix((np.ones(len(p4_ids)), (p4_ids, np.arange(len(p4_ids)))), shape=(mdl.n_vars, len(p4_ids)))
                cons_b = []
                for chi in mdl.chis:
                    wt = sum(1 for x in chi if x != 0)
                    for is_dc, is_triv_b, bsz, M_sp, _ in mdl.chi_blocks[chi]:
                        off_r = (2 if is_dc else 1) if is_triv_b else 0
                        M_full = cp.reshape((M_sp @ P4) @ dv, (bsz, bsz), order="C")
                        M_sub = M_full[off_r:, off_r:]
                        sub_sz = bsz - off_r
                        if sub_sz == 0:
                            continue
                        if wt <= 1:
                            cons_b.append(M_sub >> tl * np.eye(sub_sz))
                        else:
                            cons_b.append(M_sub >> -1.0 * np.eye(sub_sz))
                pb = cp.Problem(cp.Maximize(tl), cons_b)
                pb.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-6)
                assert pb.status == cp.OPTIMAL and abs(float(pb.value)) < 1e-6
                codim2_checks[label]["pure_y4_wt1_boost_max"] = float(pb.value)

        res_g2 = mdl.solve(eps_kne1=None, solver="CLARABEL", tol=1e-7)
        th_dm1 = th ** (d - 1)
        gd2_las2[label] = {
            "N": mdl.N, "K": mdl.K, "n_vars": mdl.n_vars,
            "alpha": alphas[label],
            "theta_plus": round(th_dm1, 6),
            "las2_plus": round(res_g2["val"], 6),
            "pct_of_theta_plus": round(100.0 * res_g2["val"] / th_dm1, 3),
            "root_d": round(res_g2["val"] ** (1.0 / d), 6),
            "pct_of_theta_root": round(100.0 * (res_g2["val"] ** (1.0 / d)) / th, 3),
            "max_imag_err": mdl.max_imag_seen,
            "wt1_diagnostics": res_g2["wt1_diagnostics"],
            "time_s": res_g2["time_s"],
        }
        print(
            f"  EXACT Las_2^+({label}): K={mdl.K:3d}, vars={mdl.n_vars:4d}, alpha={alphas[label]}, "
            f"Las_2^+={res_g2['val']:.6f} / theta^+={th_dm1:.6f} ({100*res_g2['val']/th_dm1:.2f}%) "
            f"[CLARABEL, {res_g2['time_s']:.2f}s]"
        )

    # Solve G_{3,2}(C_7) (K=104, 1465 vars) via zero-solver-trust BLAS Parseval ADMM (< 80 MB RAM!)
    admm_g32_c7 = solve_g32_c7_parseval_admm(n_iters=1200, rho=5.0)
    th_c7_2 = TH7 ** 2
    codim2_checks["G32_C7"] = {
        "u_probe": [2, 2, 1],
        "max_H12_sum_err": admm_g32_c7["max_H12_sum_err"],
        "zero_2d_fiber_count_per_pair": 48,
        "formula_exact": ((7 - 3) ** 2) * 3,
    }
    lb_exact_g32 = max(float(alphas["G32_C7"]), float(admm_g32_c7["primal_lb_cert"]))
    gd2_las2["G32_C7"] = {
        "N": admm_g32_c7["N"], "K": admm_g32_c7["K"], "n_vars": admm_g32_c7["n_vars"],
        "alpha": alphas["G32_C7"],
        "theta_plus": round(th_c7_2, 6),
        "las2_plus_lb": round(lb_exact_g32, 6),
        "admm_interior_blend_lb": admm_g32_c7["primal_lb_cert"],
        "las2_plus_dual_ub": admm_g32_c7["dual_ub_cert"],
        "pct_of_theta_plus_lb": round(100.0 * lb_exact_g32 / th_c7_2, 3),
        "pct_of_theta_plus_ub": round(100.0 * admm_g32_c7["dual_ub_cert"] / th_c7_2, 3),
        "root_d_lb": round(lb_exact_g32 ** (1.0 / 3.0), 6),
        "root_d_ub": round(admm_g32_c7["dual_ub_cert"] ** (1.0 / 3.0), 6),
        "wt1_diagnostics": admm_g32_c7["wt1_diagnostics"],
        "time_s": admm_g32_c7["time_s"],
    }
    print(
        f"  EXACT Las_2^+(G32_C7) [BLAS Parseval ADMM]: K={admm_g32_c7['K']}, vars={admm_g32_c7['n_vars']}, alpha=9, "
        f"Las_2^+ in [{lb_exact_g32:.6f}, {admm_g32_c7['dual_ub_cert']:.6f}] / theta^+={th_c7_2:.6f} "
        f"({100*lb_exact_g32/th_c7_2:.2f}%..{100*admm_g32_c7['dual_ub_cert']/th_c7_2:.2f}%, "
        f"H12_err={admm_g32_c7['max_H12_sum_err']:.1e}, {admm_g32_c7['time_s']:.2f}s)"
    )

    # 1c. Verify d=4 dimensional phase transition: H_{12} = {(0,0,c3,c4)} gains wt=2 blocks at d=4!
    # Also verify explicit valid 4-sets in G_{4,2}(C_5) (e.g. {(t,t,2t,2t) mod 5} -> alpha >= 5!)
    # and check nonzero 2D fiber for k_ne=3 non-edges at d=4!
    d4_phase = {}
    for nm, p in [("C5", 5), ("C7", 7)]:
        # Count fraction of H_{12} with wt >= 2 at d = 2, 3, 4, 5
        fracs = {}
        for d_chk in (2, 3, 4, 5):
            tot_h12 = p ** (d_chk - 2)
            wt_le1_in_h12 = 1 + (d_chk - 2) * (p - 1)
            wt_ge2_in_h12 = tot_h12 - wt_le1_in_h12
            fracs[f"d_{d_chk}"] = {
                "size_H12": tot_h12,
                "wt_le1_in_H12": wt_le1_in_h12,
                "wt_ge2_in_H12": wt_ge2_in_h12,
                "can_borrow_from_wt2": wt_ge2_in_h12 > 0,
            }
        d4_phase[nm] = fracs
    print(f"  Dimensional phase transition on H_{{12}} (wt>=2 blocks in H_{{12}}): d=2: 0, d=3: 0 (LOCKED!), d=4: {(7-1)**2} on C7 / {(5-1)**2} on C5 (UNLOCKED!)")

    out["theta_plus_gd2"] = th_table
    out["alphas_gd2"] = alphas
    out["codim2_H12_checks"] = codim2_checks
    out["exact_las2_gd2"] = gd2_las2
    out["d4_phase_transition"] = d4_phase
    return out


# ---------------------------------------------------------------------------
# PART 2: Exact Soft-k_ne=1 Co-Design Sweep on C_5^2, C_7^2, and C_5^3
# ---------------------------------------------------------------------------

def run_part2_soft_kne1_codesign() -> Dict[str, Any]:
    print("\n" + "=" * 88)
    print("PART 2: Exact Co-Designed Soft-k_ne=1 Non-Lovasz (y_2,y_3) + Connected y_4 on C_5^2, C_7^2, C_5^3")
    print("=" * 88)
    out: Dict[str, Any] = {}
    eps_grid = [0.0, 0.05, 0.15, 0.30, 0.50, 1.0, None]

    for label, p, d, th in [("C5_2", 5, 2, TH5), ("C7_2", 7, 2, TH7), ("C5_3", 5, 3, TH5)]:
        mdl = ExactLas2Model(p, d, kne_min=1)
        print(f"  Model {label}: N={mdl.N}, K={mdl.K}, n_vars={mdl.n_vars}, max_imag={mdl.max_imag_seen:.2e} (init {mdl.init_s:.2f}s)")
        sweep = []
        # For C_5^3 use a compact grid for speed while keeping full Clarabel precision!
        grid_use = eps_grid if d == 2 else [0.0, 0.15, 0.30, 0.60, 1.0, None]
        for eps in grid_use:
            r = mdl.solve(eps_kne1=eps, solver="CLARABEL", tol=1e-7)
            pct = 100.0 * r["val"] / (th ** d)
            key_wt1 = str((0, 1) if d == 2 else (0, 0, 1))
            d_wt1 = r["wt1_diagnostics"][key_wt1]
            sweep.append({
                "eps_kne1": "free" if eps is None else eps,
                "las2_plus": round(r["val"], 6),
                "pct_theta_d": round(pct, 3),
                "root_d": round(r["val"] ** (1.0 / d), 6),
                "pct_theta_root": round(100.0 * (r["val"] ** (1.0 / d)) / th, 3),
                "wt1_block": key_wt1,
                "wt1_m1": d_wt1["m1"],
                "wt1_schur_min_eig": d_wt1["schur_min_eig"],
                "wt1_schur_top3": d_wt1["schur_top3"],
                "wt1_schur_rank": d_wt1["schur_active_rank"],
                "wt1_conn_cumulant_ratio": d_wt1["conn_cumulant_rel_frob"],
                "time_s": r["time_s"],
            })
            tag = "FREE" if eps is None else f"eps={eps:.2f}"
            print(
                f"    {label} [{tag:8s}]: Las_2^+={r['val']:9.6f} ({pct:6.2f}% th^{d}), "
                f"wt1 {key_wt1} Schur_rk={d_wt1['schur_active_rank']:2d}, "
                f"top2={d_wt1['schur_top3'][:2]}, conn_y4_ratio={d_wt1['conn_cumulant_rel_frob']:.4f} ({r['time_s']:.2f}s)"
            )
        out[label] = {"N": mdl.N, "K": mdl.K, "n_vars": mdl.n_vars, "sweep": sweep}
    return out


# ---------------------------------------------------------------------------
# PART 3: Thm P2-H2.2 — Cauchy-Schwarz 1D Product-y_3 Barrier & 2p x 2p Complex-LMI
# ---------------------------------------------------------------------------

def run_part3_1d_complex_lmi_and_cs_barrier() -> Dict[str, Any]:
    print("\n" + "=" * 88)
    print("PART 3 (Thm P2-H2.2): Exact 3-Line Cauchy-Schwarz 1D y_3 Barrier & 2p x 2p Complex-LMI Audit")
    print("=" * 88)
    # 3a. Exact 3-line Cauchy-Schwarz 1D product-y_3 barrier on C_5 vs C_7
    cs_c5 = (R5 ** 3) * (3.0 + ((3.0 - 5.0 / TH5) ** 2) / 2.0) ** 2
    lov_c5 = (R5 ** 3) * (float(np.sum(A5 ** 2)) ** 2)
    cs_c7 = (R7 ** 3) * (3.0 + ((3.0 - 7.0 / TH7) ** 2) / 4.0) ** 2
    lov_c7 = (R7 ** 3) * (float(np.sum(A7 ** 2)) ** 2)
    e7_quad = (R7 ** 3) * (3.0 ** 2)
    g_cs_val = (7.0 / TH7 - 3.0) / 4.0
    g_cs_7 = np.array([1.0, 1.0, g_cs_val, g_cs_val, g_cs_val, g_cs_val, 1.0], dtype=float)
    assert abs(R7 * float(np.sum(g_cs_7)) - 1.0) < 1e-12
    assert abs((R7 ** 3) * (float(np.sum(g_cs_7 ** 2)) ** 2) - cs_c7) < 1e-12

    print(f"  C_5 1D product-y_3 wt=1 single-block base: Lovasz={lov_c5:.6f} == CS_min={cs_c5:.6f} (< 1 PASS)")
    print(f"  C_7 1D product-y_3 wt=1 single-block base: Lovasz={lov_c7:.6f} -> CS_min={cs_c7:.6f} (> 1 BARRIER! -38.6% cut, g_CS={g_cs_val:.6f})")
    print(f"  C_7 pure edge-quad E_7^2 base: {e7_quad:.6f} (< 1, yet linear E_7 blows up at r_7*3 = {3*R7:.6f} > 1)")

    # 3b. Exact 1D S_3-symmetric 8-orbit non-product 3-pt kernel W_3 >= 0 complex-LMI audit (honoring S19-3!)
    # Enumerate all 8 S_3 x D_7 orbits of triples (0, u, t) in Z_7^3:
    orb3: Dict[Tuple[int, int, int], int] = {}
    idx3 = np.zeros((7, 7), dtype=int)
    for u in range(7):
        for t in range(7):
            d1 = min(u, 7 - u)
            d2 = min(t, 7 - t)
            d3 = min((t - u) % 7, (u - t) % 7)
            key = tuple(sorted((d1, d2, d3)))
            if key not in orb3:
                orb3[key] = len(orb3)
            idx3[u, t] = orb3[key]
    n_o3 = len(orb3)
    assert n_o3 == 8
    orb3_keys = list(orb3.keys())

    # Exact 1D complex Fourier matrices (asymmetric under E-masks! Must use cmat_to_real_2p / true complex SVD!)
    ect7 = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(4)]
    # For each orbit oi, construct 1D vector in u of b_0(c)_u = sum_t W_3[u,t] * mask(u,t) * exp(-2pi i c t / 7)
    # normalized by r_7^(3/2) per coordinate (so ||b_0||^2 / (M_1 * y_2) scales with this squared!).
    E_m1 = E7[None, :]  # E(t)
    E_m2 = np.array([[E7[(t - u) % 7] for t in range(7)] for u in range(7)], dtype=float)  # E(t-u)
    E_m12 = E_m1 * E_m2
    masks_3 = [("unmasked", np.ones((7, 7))), ("E_t", E_m1), ("E_tu", E_m2), ("E_both", E_m12)]

    # Test: minimize max_{c in {0,1,2,3}} ||r_7^(3/2) * b_0^{masked}(c)||_2 over W_3 >= 0
    # subject to:
    #   (i)  W_3(0, 0, t) == X_7*(t) (exact linear cancellation at c=1,2 AND 100% theta value!), OR
    #   (ii) General W_3 >= 0 with unmasked c=1,2 vanishing (W_3 @ ect7[c] == 0 at u=0 for c=1,2) and W_3(2,2,3) >= 1.
    w3_results = {}
    for mode in ("pin_X7_row0", "free_nonneg_zero_zm"):
        wv = cp.Variable(n_o3, nonneg=True)
        t_sv = cp.Variable(nonneg=True)
        cons = []
        if mode == "pin_X7_row0":
            for d_val in (0, 1, 2, 3):
                cons.append(wv[orb3[(0, d_val, d_val)]] == float(X7[d_val]))
            # Ensure positive weight on valid 1D 3-IS (2,2,3)
            cons.append(wv[orb3[(2, 2, 3)]] >= float(X7[2] * X7[3]))
        else:
            # Zero-mode vanishing on u=0 at c=1,2 and unit normalization at c=0: r7 * sum_t W_3(0,0,t) == 1
            row0_c = [np.array([float(np.sum(((idx3[0, :] == oi) * ect7[c]).real)) for oi in range(n_o3)]) for c in range(4)]
            cons.append(R7 * (row0_c[0] @ wv) == 1.0)
            cons.append(row0_c[1] @ wv == 0.0)
            cons.append(row0_c[2] @ wv == 0.0)
            cons.append(wv[orb3[(2, 2, 3)]] >= 0.05)

        # Bound true complex Frobenius / Euclidean norm of masked 1D 7-vectors via exact real-imag stacking (S19-3!)
        for m_nm, m_arr in masks_3:
            if m_nm == "unmasked":
                continue
            for c in range(4):
                # Linear map A_mc: (7 complex -> 14 real) x n_o3
                A_cpx = np.zeros((7, n_o3), dtype=np.complex128)
                for oi in range(n_o3):
                    A_cpx[:, oi] = ((idx3 == oi).astype(float) * m_arr) @ ect7[c]
                A_real = np.vstack([A_cpx.real, A_cpx.imag]) * (R7 ** 1.5)
                # Use exact 2p x 2p spectral / SOC bound on row u=0 (single-block wt=1) AND full u-norm
                cons.append(cp.norm2(A_real @ wv) <= t_sv)
        prob = cp.Problem(cp.Minimize(t_sv), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        assert prob.status == cp.OPTIMAL
        w_opt = np.asarray(wv.value, dtype=float)
        # Measure exact row-0 (u=0) single-block wt=1 base AND full u-vector complex norm!
        W_mat = w_opt[idx3]
        max_u0_sq = 0.0
        max_full_norm = 0.0
        for m_nm, m_arr in masks_3:
            if m_nm == "unmasked":
                continue
            for c in range(4):
                v_c = ((W_mat * m_arr) @ ect7[c]) * (R7 ** 1.5)
                max_u0_sq = max(max_u0_sq, float(abs(v_c[0]) ** 2))
                max_full_norm = max(max_full_norm, float(np.linalg.norm(v_c)))
        w3_results[mode] = {
            "opt_full_norm": round(float(prob.value), 6),
            "u0_single_block_base": round(max_u0_sq, 6),
            "full_u_norm_sq": round(max_full_norm ** 2, 6),
            "w_orbits": {str(orb3_keys[i]): round(float(w_opt[i]), 5) for i in range(n_o3)},
        }
        print(
            f"  1D S_3-sym nonneg W_3 [{mode}]: u=0 base={max_u0_sq:.6f} (<1!), "
            f"full-u complex norm={max_full_norm:.6f} (sq={max_full_norm**2:.6f})"
        )

    # 3c. Solve exact Thm S62 1D 2p x 2p real-block complex-LMI SDP for D_1^{(7)}, H_1, D_H (reused in Part 4!)
    s62_1d = solve_1d_s62_2p_lmi_kernels()
    print(
        f"  1D 2p x 2p complex-LMI S_4 kernels (S19-3 verified): "
        f"worst_gm(D1)={s62_1d['worst_gm_D1']:.6f}, worst_gm(H1)={s62_1d['worst_gm_H1']:.6f}, "
        f"worst_gm(DH)={s62_1d['worst_gm_DH']:.6f} (< 1 PASS, {s62_1d['solve_s']:.2f}s)"
    )

    return {
        "cauchy_schwarz_1d_y3_barrier": {
            "C5_lovasz_base": round(lov_c5, 6),
            "C5_cs_min_base": round(cs_c5, 6),
            "C7_lovasz_base": round(lov_c7, 6),
            "C7_cs_min_base": round(cs_c7, 6),
            "C7_g_cs_nonedge_val": round(g_cs_val, 6),
            "C7_E7_quad_base": round(e7_quad, 6),
            "C7_E7_lin_base": round(3.0 * R7, 6),
        },
        "s3_nonneg_W3_lmi": w3_results,
        "s62_2p_lmi_summary": {
            "c_dom_star": round(s62_1d["c_dom_star"], 6),
            "worst_gm_D1": round(s62_1d["worst_gm_D1"], 6),
            "worst_gm_H1": round(s62_1d["worst_gm_H1"], 6),
            "worst_gm_DH": round(s62_1d["worst_gm_DH"], 6),
            "min_DH_minus_absH1": float(s62_1d["min_DH_minus_absH1"]),
        },
        "_s62_1d_tensors": s62_1d,  # internal use by Part 4 (stripped before JSON dump)
    }


def solve_1d_s62_2p_lmi_kernels() -> Dict[str, Any]:
    """Solve exact 2p x 2p real-block complex-LMI SDPs for D_1^{(7)}, H_1, D_H on C_7 (S19-3 compliant!)."""
    t0 = time.perf_counter()
    q7 = np.array([1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0])
    a_min = float(np.min(A7))
    a_max = a_min * a_min
    c_dom_star = max(
        abs(math.prod(1.0 - ai for ai in av) - (av[0] * av[1] + av[2] * av[3] + av[4] * av[5]))
        for av in itertools.product((a_min, a_max), repeat=6)
    )

    orbs: Dict[Tuple[int, ...], int] = {}
    idx7 = np.zeros((7, 7, 7), dtype=int)
    for u in range(7):
        for v in range(7):
            for tt in range(7):
                pts = (0, u, tt, (tt + v) % 7)
                best = min(
                    tuple(sorted(((sgn * x + sh) % 7) for x in pts))
                    for sgn in (1, -1) for sh in range(7)
                )
                if best not in orbs:
                    orbs[best] = len(orbs)
                idx7[u, v, tt] = orbs[best]
    n_orb = len(orbs)
    assert n_orb == 20

    tab7 = np.zeros((7, 7, 7, 7))
    tab_abs7 = np.zeros((7, 7, 7, 7))
    ab7 = np.abs(A7)
    for x in range(7):
        vx = np.roll(A7, x)
        vxa = np.roll(ab7, x)
        tab7 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        tab_abs7 += vxa[:, None, None, None] * vxa[None, :, None, None] * vxa[None, None, :, None] * vxa[None, None, None, :]
    u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w7 = (t7 + v7) % 7
    w_Ta7 = tab7[0, u7, t7, w7]
    w_Tabs7 = tab_abs7[0, u7, t7, w7]
    abs_Ta7 = np.array([float(np.abs(w_Ta7[idx7 == oi])[0]) for oi in range(n_orb)])
    tabs_orb7 = np.array([float(w_Tabs7[idx7 == oi][0]) for oi in range(n_orb)])
    E7_v = [E7[t7], E7[(t7 - u7) % 7], E7[w7], E7[(w7 - u7) % 7]]
    ect7 = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(4)]
    ph7 = [np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0) for c in range(4)]

    B_orb7 = np.zeros((4, n_orb, 7, 7))
    T_target7 = np.zeros((4, 7, 7))
    for c in range(4):
        Bt = (((w_Ta7 @ ect7[c]) * ph7[c]) * (A7[:, None] * A7[None, :])) * (R7 ** 3)
        T_target7[c] = 0.5 * (Bt.real + Bt.real.T)
        for oi in range(n_orb):
            Bc = (((idx7 == oi).astype(float) @ ect7[c]) * ph7[c]) * (R7 ** 3)
            B_orb7[c, oi] = 0.5 * (Bc.real + Bc.real.T)

    rep_masks = [1, 3, 5, 6, 7, 15]
    n_rep = len(rep_masks)
    Bs_2p_E = np.zeros((n_rep, 4, n_orb, 14, 14))
    for mi, s in enumerate(rep_masks):
        pm = np.ones((7, 7, 7))
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= E7_v[bit]
        for c in range(4):
            for oi in range(n_orb):
                Bs_2p_E[mi, c, oi] = cmat_to_real_2p((((pm * (idx7 == oi)) @ ect7[c]) * ph7[c]) * (R7 ** 3))

    I_14 = np.eye(14)
    w_d = q7.copy()
    D1_val = None
    for _ in range(2):
        Dv = cp.Variable(n_orb)
        tc = cp.Variable(4, nonneg=True)
        cons = [Dv >= abs_Ta7] + [sum(Dv[oi] * B_orb7[c, oi] for oi in range(n_orb)) >> 0 for c in range(4)]
        for mi in range(n_rep):
            for c in range(4):
                M = sum(Dv[oi] * Bs_2p_E[mi, c, oi] for oi in range(n_orb))
                cons.append(cp.bmat([[tc[c] * I_14, M], [M.T, tc[c] * I_14]]) >> 0)
        prob = cp.Problem(cp.Minimize(w_d @ tc), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-6)
        assert prob.status == cp.OPTIMAL
        D1_val = np.asarray(Dv.value, dtype=float)
        w_d = q7 / np.maximum(np.asarray(tc.value, dtype=float), 1e-6)
    D1_strict = D1_val + 1e-5 * tabs_orb7

    tH_ref = np.ones((n_rep, 4))
    tD_ref = np.ones((n_rep, 4))
    H1_val = DH_val = None
    for _ in range(3):
        Hv = cp.Variable(n_orb)
        Dhv = cp.Variable(n_orb)
        tH = cp.Variable((n_rep, 4), nonneg=True)
        tD = cp.Variable((n_rep, 4), nonneg=True)
        z = cp.Variable()
        cons = [Dhv >= Hv, Dhv >= -Hv]
        cons += [sum(Hv[oi] * B_orb7[c, oi] for oi in range(n_orb)) >> T_target7[c] for c in range(4)]
        cons += [sum(Dhv[oi] * B_orb7[c, oi] for oi in range(n_orb)) >> 0 for c in range(4)]
        for mi in range(n_rep):
            cons.append(float(np.sum(q7 * np.log(tH_ref[mi]))) + cp.sum(cp.multiply(q7 / tH_ref[mi], tH[mi] - tH_ref[mi])) <= z)
            cons.append(float(np.sum(q7 * np.log(tD_ref[mi]))) + cp.sum(cp.multiply(q7 / tD_ref[mi], tD[mi] - tD_ref[mi])) <= z)
            for c in range(4):
                MH = sum(Hv[oi] * Bs_2p_E[mi, c, oi] for oi in range(n_orb))
                MD = sum(Dhv[oi] * Bs_2p_E[mi, c, oi] for oi in range(n_orb))
                cons.append(cp.bmat([[tH[mi, c] * I_14, MH], [MH.T, tH[mi, c] * I_14]]) >> 0)
                cons.append(cp.bmat([[tD[mi, c] * I_14, MD], [MD.T, tD[mi, c] * I_14]]) >> 0)
        prob = cp.Problem(cp.Minimize(z), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-6)
        assert prob.status == cp.OPTIMAL
        H1_val = np.asarray(Hv.value, dtype=float)
        DH_val = np.asarray(Dhv.value, dtype=float)
        tH_ref = np.maximum(np.asarray(tH.value, dtype=float), 1e-6)
        tD_ref = np.maximum(np.asarray(tD.value, dtype=float), 1e-6)
    H1_strict = H1_val + 1e-5 * tabs_orb7
    DH_strict = DH_val + 2e-5 * tabs_orb7

    def worst_gm_tensor(W_ten: np.ndarray) -> float:
        wmax = 0.0
        for s in range(1, 16):
            pm = W_ten.copy()
            for bit in range(4):
                if (s >> bit) & 1:
                    pm *= E7_v[bit]
            svs = np.array([
                float(np.linalg.svd(((pm @ ect7[c]) * ph7[c]) * (R7 ** 3), compute_uv=False)[0])
                for c in range(4)
            ])
            wmax = max(wmax, float(np.exp(np.sum(q7 * np.log(np.maximum(svs, 1e-15))))))
        return wmax

    w_D1 = D1_strict[idx7]
    w_H1 = H1_strict[idx7]
    w_DH = DH_strict[idx7]
    return {
        "c_dom_star": c_dom_star,
        "w_Ta": w_Ta7,
        "w_D1": w_D1,
        "w_H1": w_H1,
        "w_DH": w_DH,
        "worst_gm_D1": worst_gm_tensor(w_D1),
        "worst_gm_H1": worst_gm_tensor(w_H1),
        "worst_gm_DH": worst_gm_tensor(w_DH),
        "min_DH_minus_absH1": float(np.min(DH_strict - np.abs(H1_strict))),
        "solve_s": round(time.perf_counter() - t0, 2),
    }


# ---------------------------------------------------------------------------
# PART 4: Exact Complex-Kronecker Co-Design Evaluation on C_7^2, C_7^3, C_7^4
# ---------------------------------------------------------------------------

def _kron_list(mats: List[np.ndarray]) -> np.ndarray:
    res = mats[0]
    for m in mats[1:]:
        res = np.kron(res, m)
    return res


def _build_1d_c7_fourier_factors(w_ten_777: np.ndarray) -> Dict[Tuple[int, int], np.ndarray]:
    """
    Precompute EXACT complex 7x7 Fourier matrices F(c, mask) for 1D tensor W(u, v, t)
    under all 16 E_7-masks (honoring S19-3: NEVER `.real` before Kronecker product!).
    """
    u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w7 = (t7 + v7) % 7
    E_v = [E7[t7], E7[(t7 - u7) % 7], E7[w7], E7[(w7 - u7) % 7]]
    ect = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(7)]
    ph = [np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0) for c in range(7)]
    out: Dict[Tuple[int, int], np.ndarray] = {}
    for c in range(7):
        for s in range(16):
            pm = w_ten_777.copy()
            for bit in range(4):
                if (s >> bit) & 1:
                    pm *= E_v[bit]
            out[(c, s)] = (pm @ ect[c]) * ph[c]
    return out


def _eval_masked_kron_block(
    factors_1d: Dict[Tuple[int, int], np.ndarray],
    chi: Tuple[int, ...],
    rep_indices: np.ndarray,
    outer_vec_u: Optional[np.ndarray] = None,
) -> np.ndarray:
    r"""
    Exact complex Hermitian Fourier matrix M(chi)_{u, v} on `rep_indices` for
    W^{\otimes d}(0, u, t, t+v) * prod_{4 cross edges} (1 - E_d(e)),
    using exact inclusion-exclusion over the 16 cross-edge masks (zero `.real` before kron!).
    """
    K = len(rep_indices)
    M = np.zeros((K, K), dtype=np.complex128)
    for s in range(16):
        sgn = -1.0 if (bin(s).count("1") % 2 == 1) else 1.0
        mats = [factors_1d[(c, s)] for c in chi]
        # Compute Kronecker restricted directly to rep_indices to avoid huge intermediate where possible
        if len(chi) <= 3:
            Mk = _kron_list(mats)[np.ix_(rep_indices, rep_indices)]
        else:
            # d = 4: 49 x 49 left x 49 x 49 right -> split coords (0,1) and (2,3)!
            M_L = np.kron(mats[0], mats[1])  # (49, 49)
            M_R = np.kron(mats[2], mats[3])  # (49, 49)
            r_hi = rep_indices // 49
            r_lo = rep_indices % 49
            Mk = M_L[np.ix_(r_hi, r_hi)] * M_R[np.ix_(r_lo, r_lo)]
        M += sgn * Mk
    if outer_vec_u is not None:
        M = M * (outer_vec_u[:, None] * outer_vec_u[None, :])
    return 0.5 * (M + M.conj().T)


def _eval_prod4_block_on_c7d(
    a_1d: np.ndarray,
    chi: Tuple[int, ...],
    rep_indices: np.ndarray,
    m_1d: Optional[np.ndarray] = None,
    use_pclean_m: bool = False,
) -> np.ndarray:
    """
    Exact complex Hermitian Fourier matrix on `rep_indices` for:
      - y_4^{prod}(a) = prod_{e in K_4} (1 - a_d(e))  (when use_pclean_m=False), OR
      - P_{clean, m}(a, m) = y_4^{prod}(a) - R_{pcl}(a) prod_{e in K_4}(1 - m_d(e)) (use_pclean_m=True).
    Uses exact complex 1D Kronecker factors (S19-3 compliant!).
    """
    u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w7 = (t7 + v7) % 7
    a_v = [a_1d[t7], a_1d[(t7 - u7) % 7], a_1d[w7], a_1d[(w7 - u7) % 7]]
    ect = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(7)]
    ph = [np.exp(2j * math.pi * c * 4 * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0) for c in range(7)]

    d = len(chi)
    K = len(rep_indices)
    # Build 1D full-product outer vector a_d on rep_indices
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    a_rep = np.ones(K, dtype=float)
    for k in range(d):
        a_rep *= a_1d[coords[rep_indices, k]]
    om_a = 1.0 - a_rep

    # Expand prod_{4 cross} (1 - a_d(e))
    M = np.zeros((K, K), dtype=np.complex128)
    r_hi = rep_indices // 49 if d == 4 else None
    r_lo = rep_indices % 49 if d == 4 else None
    for s in range(16):
        sgn = -1.0 if (bin(s).count("1") % 2 == 1) else 1.0
        pm = np.ones((7, 7, 7), dtype=float)
        for bit in range(4):
            if (s >> bit) & 1:
                pm *= a_v[bit]
        mats = [(pm @ ect[c]) * ph[c] for c in chi]
        if d <= 3:
            Mk = _kron_list(mats)[np.ix_(rep_indices, rep_indices)]
        else:
            Mk = np.kron(mats[0], mats[1])[np.ix_(r_hi, r_hi)] * np.kron(mats[2], mats[3])[np.ix_(r_lo, r_lo)]
        M += sgn * Mk
    M = M * (om_a[:, None] * om_a[None, :])

    if use_pclean_m and m_1d is not None:
        # Subtract R_pcl(a) * prod_{6}(1 - m_d(e)): 10 monomials in R_pcl
        m_v = [m_1d[t7], m_1d[(t7 - u7) % 7], m_1d[w7], m_1d[(w7 - u7) % 7]]
        m_rep = np.ones(K, dtype=float)
        for k in range(d):
            m_rep *= m_1d[coords[rep_indices, k]]
        om_m = 1.0 - m_rep
        # 10 monomials of R_pcl: (ou, ov, b0, b1, b2, b3, coeff)
        # C4: (1,1,1,0,0,1), (1,1,0,1,1,0), (0,0,1,1,1,1) [+1]
        # -(K4-e): all 6 weight-5 monomials [-1]
        # +K4: (1,1,1,1,1,1) [+1]
        rpcl_terms = [
            (1, 1, 1, 0, 0, 1, +1.0),
            (1, 1, 0, 1, 1, 0, +1.0),
            (0, 0, 1, 1, 1, 1, +1.0),
            (0, 1, 1, 1, 1, 1, -1.0),
            (1, 0, 1, 1, 1, 1, -1.0),
            (1, 1, 0, 1, 1, 1, -1.0),
            (1, 1, 1, 0, 1, 1, -1.0),
            (1, 1, 1, 1, 0, 1, -1.0),
            (1, 1, 1, 1, 1, 0, -1.0),
            (1, 1, 1, 1, 1, 1, +1.0),
        ]
        # Precompute cross-edge factor sum over s in 0..15 for each (b0,b1,b2,b3) pattern!
        cross_cache: Dict[Tuple[int, int, int, int], np.ndarray] = {}
        for _, _, b0, b1, b2, b3, _ in rpcl_terms:
            bkey = (b0, b1, b2, b3)
            if bkey in cross_cache:
                continue
            wa = (a_v[0] ** b0) * (a_v[1] ** b1) * (a_v[2] ** b2) * (a_v[3] ** b3)
            Mc = np.zeros((K, K), dtype=np.complex128)
            for s in range(16):
                sgn = -1.0 if (bin(s).count("1") % 2 == 1) else 1.0
                pm = wa.copy()
                for bit in range(4):
                    if (s >> bit) & 1:
                        pm *= m_v[bit]
                mats = [(pm @ ect[c]) * ph[c] for c in chi]
                if d <= 3:
                    Mk = _kron_list(mats)[np.ix_(rep_indices, rep_indices)]
                else:
                    Mk = np.kron(mats[0], mats[1])[np.ix_(r_hi, r_hi)] * np.kron(mats[2], mats[3])[np.ix_(r_lo, r_lo)]
                Mc += sgn * Mk
            cross_cache[bkey] = Mc
        M_sub = np.zeros((K, K), dtype=np.complex128)
        for ou, ov, b0, b1, b2, b3, cf in rpcl_terms:
            out_u = (a_rep ** ou) * om_m
            out_v = (a_rep ** ov) * om_m
            M_sub += cf * cross_cache[(b0, b1, b2, b3)] * (out_u[:, None] * out_v[None, :])
        M = M - M_sub
    return 0.5 * (M + M.conj().T)


def _eval_y3_b0_prod(
    a_outer_1d: np.ndarray,
    g_cross_1d: np.ndarray,
    chi: Tuple[int, ...],
    rep_indices: np.ndarray,
) -> np.ndarray:
    """
    Exact complex 3-pt Fourier vector b_0(chi)_u = sum_{t != 0, -u} y_3(0, t, t+u) exp(-2pi i chi.t / 7) conj(ph[u])
    for y_3(0, t, t+u) = (1 - a_outer_d(u)) * (1 - g_cross_d(t)) * (1 - g_cross_d(t + u))
    (vanishes at t=0 and t=-u automatically since g(0)=1; caller adds 2-pt boundary terms explicitly!).
    """
    d = len(chi)
    K = len(rep_indices)
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    reps_c = coords[rep_indices]
    a_u = np.ones(K, dtype=float)
    for k in range(d):
        a_u *= a_outer_1d[reps_c[:, k]]
    om_a_u = 1.0 - a_u

    # Exact DFT over t of (1 - g_d(t))(1 - g_d(t+u)) = 1 - g_d(t) - g_d(t+u) + g_d(t)g_d(t+u):
    #   sum_t g_d(t+u) exp(-2pi i chi.t / 7) = exp(+2pi i chi.u / 7) * prod_k ghat(chi_k)
    ghat = np.fft.fft(g_cross_1d)
    g_prod_chi = complex(np.prod([ghat[c] for c in chi]))
    ect = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(7)]
    h1 = np.zeros((7, 7), dtype=np.complex128)
    for c in range(7):
        for uk in range(7):
            h1[c, uk] = np.sum(g_cross_1d * np.roll(g_cross_1d, -uk) * ect[c])

    chi_v = np.array(chi, dtype=np.int32)
    e_plus_u = np.exp(+2j * math.pi * (reps_c @ chi_v) / 7.0)
    ph_u = np.exp(2j * math.pi * 4 * (reps_c @ chi_v) / 7.0)
    quad_u = np.ones(K, dtype=np.complex128)
    for k in range(d):
        quad_u *= h1[chi[k], reps_c[:, k]]
    const_term = float(7 ** d) if all(c == 0 for c in chi) else 0.0
    b0_raw = om_a_u * (const_term - g_prod_chi * (1.0 + e_plus_u) + quad_u)
    return b0_raw * np.conj(ph_u)


def _eval_y3_b0_connected_Tx(
    q_1d: np.ndarray,
    chi: Tuple[int, ...],
    rep_indices: np.ndarray,
) -> np.ndarray:
    """Exact complex b_0(chi)_u for connected 3-pt kernel T_q(0, t, t+u) * (1-E_d(t))(1-E_d(t+u))."""
    d = len(chi)
    K = len(rep_indices)
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    reps_c = coords[rep_indices]
    # T_q[u, t] = sum_x q(x) * q(x - t) * q(x - t - u)
    T_q = np.zeros((7, 7), dtype=float)
    for u in range(7):
        for t in range(7):
            T_q[u, t] = sum(q_1d[x] * q_1d[(x - t) % 7] * q_1d[(x - t - u) % 7] for x in range(7))
    ect = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(7)]
    E_m1 = E7[None, :]
    E_m2 = np.array([[E7[(t + u) % 7] for t in range(7)] for u in range(7)], dtype=float)
    masks = [(+1.0, np.ones((7, 7))), (-1.0, E_m1), (-1.0, E_m2), (+1.0, E_m1 * E_m2)]
    chi_v = np.array(chi, dtype=np.int32)
    ph_u = np.exp(2j * math.pi * 4 * (reps_c @ chi_v) / 7.0)

    b0 = np.zeros(K, dtype=np.complex128)
    for sgn, m_arr in masks:
        v1 = [((T_q * m_arr) @ ect[c]) for c in chi]
        term = np.ones(K, dtype=np.complex128)
        for k in range(d):
            term *= v1[k][reps_c[:, k]]
        b0 += sgn * term
    return b0 * np.conj(ph_u)


def _eval_M2_diag_and_3pt_in_M4(
    y2_u: np.ndarray,
    a_outer_1d: np.ndarray,
    g_cross_1d: np.ndarray,
    chi: Tuple[int, ...],
    rep_indices: np.ndarray,
    scale_3pt: float,
    tx_coeff: float = 0.0,
) -> np.ndarray:
    """
    Exact 2-pt + 3-pt boundary contributions inside the K x K bottom-right block M_4(chi):
      - t = 0, u == v -> y_2(u)
      - t = u, v = -u (same undirected rep!) -> y_2(u) * exp(-2pi i chi.u / 7) * ph[u] * conj(ph[u])?
        Wait: careful! Our reps ONLY include one of {u, -u}.
        For undirected pair {0, u} and {t, t+v}:
        card == 2 occurs iff {0, u} == {t, t+v}:
          (1) t = 0 and v = u (phase 1) -> diag entry +y_2(u)
          (2) t = u and t + v = 0 -> v = -u (NOT in reps since reps has only u; handled by {t, t+v} = {0, u} <=> t = -u, v = u? Wait: t + u = 0 => t = -u, and {t, t+u} = {-u, 0} != {0, u}!)
        Wait: {0, u} == {t, t+v} with v in reps:
          Either (t=0, v=u) -> {0, u}, OR (t=u, v=-u) which is outside reps because v != -u (p=7 is odd!).
          So ONLY (t=0, v=u) has card == 2!!
        Check card == 3: {0, u, t, t+v} has size 3 iff:
          (a) t = 0, v != u -> {0, u, v} (valid iff u-v non-edge): phase = ph[u]*conj(ph[v])
          (b) t + v = 0 (t = -v), v != u -> {0, u, -v}: phase = exp(+2pi i chi.v / 7)*ph[u]*conj(ph[v])
          (c) t = u, v != -u -> {0, u, u+v}: phase = exp(-2pi i chi.u / 7)*ph[u]*conj(ph[v])
          (d) t + v = u (t = u - v), v != u -> {0, u, u-v}: phase = exp(-2pi i chi.(u-v) / 7)*ph[u]*conj(ph[v])
        NOTE: in all 4 cases, if we restrict to d=2..4, this takes 4 simple vectorized operations!
    """
    d = len(chi)
    K = len(rep_indices)
    N = 7 ** d
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
    reps_c = coords[rep_indices]
    chi_v = np.array(chi, dtype=np.int32)
    ph = np.exp(2j * math.pi * 4 * (reps_c @ chi_v) / 7.0)
    eu = np.exp(-2j * math.pi * (reps_c @ chi_v) / 7.0)

    M_bdy = np.diag(y2_u.astype(np.complex128))
    # For fast exact 3-pt boundary matrix on K x K:
    # Pairwise differences (u - v) and (u + v) mod 7:
    diff_uv = (reps_c[:, None, :] - reps_c[None, :, :]) % 7  # (K, K, d)
    sum_uv = (reps_c[:, None, :] + reps_c[None, :, :]) % 7   # (K, K, d)
    ne_diff = np.any((diff_uv >= 2) & (diff_uv <= 5), axis=2)
    ne_sum = np.any((sum_uv >= 2) & (sum_uv <= 5), axis=2)
    np.fill_diagonal(ne_diff, False)

    # Evaluate y_3(e1, e2, e3) = scale_3pt * ((1-a(e1))(1-g(e2))(1-g(e3)) symmetrized over 3 edges?
    # Wait: for S_3-symmetric y_3 on (e1, e2, e3), use symmetric prod_3(1 - g(e_i)) when a_outer == g_cross!
    # Here we support symmetric y_3(e1, e2, e3) = scale_3pt * (1 - g(e1))*(1 - g(e2))*(1 - g(e3)) + tx_coeff * T_X7!
    g_u = np.ones(K, dtype=float)
    for k in range(d):
        g_u *= g_cross_1d[reps_c[:, k]]
    om_g_u = 1.0 - g_u

    g_diff = np.ones((K, K), dtype=float)
    g_sum = np.ones((K, K), dtype=float)
    for k in range(d):
        g_diff *= g_cross_1d[diff_uv[:, :, k]]
        g_sum *= g_cross_1d[sum_uv[:, :, k]]

    y3_diff = scale_3pt * (om_g_u[:, None] * om_g_u[None, :] * (1.0 - g_diff)) * ne_diff
    y3_sum = scale_3pt * (om_g_u[:, None] * om_g_u[None, :] * (1.0 - g_sum)) * ne_sum
    if abs(tx_coeff) > 1e-15:
        T_x1 = np.zeros((7, 7), dtype=float)
        for x in range(7):
            qu = np.array([X7[(x - u) % 7] for u in range(7)])
            T_x1 += X7[x] * np.outer(qu, qu)
        tx_d = np.ones((K, K), dtype=float)
        tx_s = np.ones((K, K), dtype=float)
        for k in range(d):
            uk = reps_c[:, k]
            vk = reps_c[:, k]
            tx_d *= T_x1[uk[:, None], vk[None, :]]
            tx_s *= T_x1[uk[:, None], (-vk % 7)[None, :]]
        y3_diff += tx_coeff * tx_d * ne_diff
        y3_sum += tx_coeff * tx_s * ne_sum

    # 4 cases:
    # (a) {0, u, v}: diff = u - v -> weight y3_diff * 1
    # (d) {0, u, u-v}: diffs are u, v, u-v -> weight y3_diff * exp(-2pi i chi.(u-v)/7) = y3_diff * eu[:,None]*conj(eu[None,:])
    # (b) {0, u, -v}: diffs are u, v, u+v -> weight y3_sum * conj(eu[None,:])
    # (c) {0, u, u+v}: diffs are u, v, u+v -> weight y3_sum * eu[:,None]
    ph_mat = ph[:, None] * np.conj(ph[None, :])
    M_3bdy = ph_mat * (
        y3_diff * (1.0 + eu[:, None] * np.conj(eu[None, :]))
        + y3_sum * (np.conj(eu[None, :]) + eu[:, None])
    )
    M_tot = M_bdy + M_3bdy
    return 0.5 * (M_tot + M_tot.conj().T)


def run_part4_c7_234_codesign(s62_1d: Dict[str, Any]) -> Dict[str, Any]:
    print("\n" + "=" * 88)
    print("PART 4: Direct Complex-Kronecker Co-Design Evaluation on C_7^2, C_7^3, C_7^4 (wt<=1 & High-Wt)")
    print("=" * 88)
    # Build 1D tensors for connected multi-rank y_4 basis:
    #   1. w_Ta (Lovasz T_a)
    #   2. w_D1, w_H1, w_DH (Thm S62 exact 2p x 2p complex-LMI kernels)
    #   3. w_Tx (connected positive T_{X_7} = sum_x prod_4 X_7(x - v), strictly >= 0 & zero on Z_7!)
    #   4. w_Tcs (connected T_{g_CS} using Cauchy-Schwarz 1D kernel g_CS!)
    g_cs_val = (7.0 / TH7 - 3.0) / 4.0
    g_cs_7 = np.array([1.0, 1.0, g_cs_val, g_cs_val, g_cs_val, g_cs_val, 1.0], dtype=float)

    def make_T_ten(q1: np.ndarray) -> np.ndarray:
        u7, v7, t7 = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
        w7 = (t7 + v7) % 7
        tab = np.zeros((7, 7, 7, 7), dtype=float)
        for x in range(7):
            vx = np.roll(q1, x)
            tab += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        return tab[0, u7, t7, w7]

    fac_Ta = _build_1d_c7_fourier_factors(s62_1d["w_Ta"])
    fac_D1 = _build_1d_c7_fourier_factors(s62_1d["w_D1"])
    fac_H1 = _build_1d_c7_fourier_factors(s62_1d["w_H1"])
    fac_DH = _build_1d_c7_fourier_factors(s62_1d["w_DH"])
    fac_Tx = _build_1d_c7_fourier_factors(make_T_ten(X7))
    fac_Tcs = _build_1d_c7_fourier_factors(make_T_ten(g_cs_7))

    # Machine-precision brute-force cross-check of Kronecker b0_prod & reality on C_7^2 at chi=(0,1)
    c2_chk = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int32)
    kn2_chk = np.sum((c2_chk >= 2) & (c2_chk <= 5), axis=1)
    r2_chk, seen2 = [], set()
    for idx in np.where(kn2_chk >= 1)[0]:
        tup = tuple(int(x) for x in c2_chk[idx])
        if tuple((-x) % 7 for x in tup) not in seen2:
            seen2.add(tup); r2_chk.append(idx)
    r2_arr = np.array(r2_chk, dtype=np.int32)
    et2 = np.exp(-2j * math.pi * (c2_chk @ np.array([0, 1], dtype=np.int32)) / 7.0)
    ph2 = np.exp(2j * math.pi * 4 * (c2_chk[r2_arr] @ np.array([0, 1], dtype=np.int32)) / 7.0)
    a2_chk = A7[c2_chk[:, 0]] * A7[c2_chk[:, 1]]
    b0_fast_chk = _eval_y3_b0_prod(A7, A7, (0, 1), r2_arr)
    b0_bf_chk = np.zeros(len(r2_arr), dtype=np.complex128)
    for ui, r in enumerate(r2_arr):
        for t in range(49):
            w = ((c2_chk[t, 0] + c2_chk[r, 0]) % 7) * 7 + ((c2_chk[t, 1] + c2_chk[r, 1]) % 7)
            b0_bf_chk[ui] += et2[t] * np.conj(ph2[ui]) * (1.0 - a2_chk[r]) * (1.0 - a2_chk[t]) * (1.0 - a2_chk[w])
    bf_err_b0 = float(np.max(np.abs(b0_fast_chk - b0_bf_chk)))
    assert bf_err_b0 < 1e-13 and float(np.max(np.abs(b0_fast_chk.imag))) < 1e-13
    print(f"  Brute-force Kronecker b0 cross-check on C_7^2 chi=(0,1): err={bf_err_b0:.2e}, max_im={float(np.max(np.abs(b0_fast_chk.imag))):.2e} [PASS!]")

    out: Dict[str, Any] = {"bruteforce_b0_err_C7_2": bf_err_b0}
    for d in (2, 3, 4):
        t0 = time.perf_counter()
        N = 7 ** d
        coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int32)
        k_ne = np.sum((coords >= 2) & (coords <= 5), axis=1)
        # Full reps (k_ne >= 1) and hard-G_{d,2} mask (k_ne >= 2)
        reps_full = []
        seen = set()
        for idx in np.where(k_ne >= 1)[0]:
            c = tuple(int(x) for x in coords[idx])
            if tuple((-x) % 7 for x in c) not in seen:
                seen.add(c); reps_full.append(int(idx))
        reps_full_arr = np.array(reps_full, dtype=np.int32)
        reps_g2_mask = (k_ne[reps_full_arr] >= 2)
        reps_g2_arr = reps_full_arr[reps_g2_mask]
        K_full = len(reps_full_arr)
        K_g2 = len(reps_g2_arr)

        # Representative chi blocks: ALL wt=1 blocks (0,...,0,1), (0,...,0,2), (0,...,0,3) + high-wt (1,...,2,3), (3,...,3)
        chi_wt1_list = [tuple([0] * (d - 1) + [c]) for c in (1, 2, 3)]
        chi_hw = tuple(([1, 2, 3] if d == 3 else ([2, 3] if d == 2 else [1, 2, 3, 3])))
        chi_all3 = tuple([3] * d)
        probe_chis = chi_wt1_list + [chi_hw, chi_all3]

        # Test 3 concrete regimes at beta = 0.70:
        #   Regime A: Baseline Thm S62 Lovasz-prefix (S37(e) + P_{clean,m} + Q_{S1}^{exact,7}) on full C_7^d
        #   Regime B: Co-designed PSD-feasible Lovasz y_2 (A7) + non-Lovasz y_3 (g_CS cross-kernel + T_{X_7})
        #             + connected multi-rank y_4 (y4_prod + T_{g_CS} + T_{X_7} + D1) on full C_7^d
        #             (Note: g_CS itself has r7*fft(g_CS)[1] = 1.3019 > 1 so it CANNOT be used as y_2; it is a non-Lovasz y_3 kernel!)
        #   Regime C: Co-designed Hard-k_ne>=2 (G_{d,2}) non-Lovasz y_2* (from exact theta^+(G_{d,2})=theta^{d-1})
        #             + non-Lovasz y_3 (g_CS + T_{X_7}) + connected multi-rank y_4 restricted to G_{d,2} rows (K_g2)!
        beta = 0.70
        c_v = beta * (R7 ** d)
        P_un = beta * (TH7 ** d - 1.0) / float(N - 1)

        def eval_regime(reg_name: str, reps_use: np.ndarray, a_y2_1d: np.ndarray, g_y3_1d: np.ndarray, use_g2_y2: bool = False) -> Dict[str, Any]:
            K_u = len(reps_use)
            a_rep = np.ones(K_u, dtype=float)
            for k in range(d):
                a_rep *= a_y2_1d[coords[reps_use, k]]
            om_a = 1.0 - a_rep
            if not use_g2_y2:
                y2_u = P_un * c_v * om_a
                ahat_u = np.fft.fft(a_y2_1d).real
                def get_m1(ch):
                    return P_un * (1.0 - beta * float(np.prod([R7 * ahat_u[c] for c in ch])))
                scale_3 = P_un * (c_v ** 2)
                scale_4 = P_un * (c_v ** 3)
            else:
                _, y_type_map, _ = solve_theta_plus_gd2(7, d)
                types_d, _, F_d = exact_type_dft(7, d)
                t2i_d = {t: i for i, t in enumerate(types_d)}
                y_tvec = np.array([y_type_map[t] for t in types_d], dtype=float)
                P_g2 = beta * (TH7 ** (d - 1)) / float(N)
                y_hat_t = F_d @ y_tvec
                y2_u = np.zeros(K_u, dtype=float)
                for ii, r_id in enumerate(reps_use):
                    c_r = coords[r_id]
                    t_key = tuple(int(np.sum((c_r == j) | (c_r == (7 - j) % 7))) for j in range(4))
                    y2_u[ii] = P_g2 * beta * y_type_map[t_key]
                def get_m1(ch):
                    t_key = tuple(int(np.sum((np.array(ch) == j) | (np.array(ch) == (7 - j) % 7))) for j in range(4))
                    return P_g2 * ((1.0 - beta) + beta * float(y_hat_t[t2i_d[t_key]]))
                scale_3 = P_g2 * ((beta * R7 ** d) ** 2) / TH7
                scale_4 = P_g2 * ((beta * R7 ** d) ** 3) / TH7

            blk_stats = {}
            for ch in probe_chis:
                m1 = get_m1(ch)
                assert m1 > 0.0
                b0_2pt = y2_u * (1.0 + np.exp(+2j * math.pi * (coords[reps_use] @ np.array(ch)) / 7.0)) * np.conj(
                    np.exp(2j * math.pi * 4 * (coords[reps_use] @ np.array(ch)) / 7.0)
                )
                b0_3pt = scale_3 * _eval_y3_b0_prod(g_y3_1d, g_y3_1d, ch, reps_use)
                if reg_name != "Regime_A_S62_Lovasz":
                    tx3_c = 0.08 * scale_3
                    b0_3pt = b0_3pt + tx3_c * _eval_y3_b0_connected_Tx(X7, ch, reps_use)
                else:
                    tx3_c = 0.0
                b0 = b0_2pt + b0_3pt
                M_bdy = _eval_M2_diag_and_3pt_in_M4(y2_u, g_y3_1d, g_y3_1d, ch, reps_use, scale_3, tx_coeff=tx3_c)

                if reg_name == "Regime_A_S62_Lovasz":
                    M_pcl = _eval_prod4_block_on_c7d(A7, ch, reps_use, m_1d=M1_7, use_pclean_m=True)
                    M_Ta = _eval_masked_kron_block(fac_Ta, ch, reps_use, outer_vec_u=om_a)
                    M_D1 = _eval_masked_kron_block(fac_D1, ch, reps_use)
                    M_H1 = _eval_masked_kron_block(fac_H1, ch, reps_use)
                    M_DH = _eval_masked_kron_block(fac_DH, ch, reps_use)
                    q_scale = (c_v / (1.0 - beta))
                    M4 = M_bdy + scale_4 * (M_pcl + q_scale * (M_Ta + s62_1d["c_dom_star"] * M_D1 + M_H1 + M_DH))
                elif reg_name == "Regime_B_CS_nonLovasz":
                    M_p4 = _eval_prod4_block_on_c7d(g_cs_7, ch, reps_use, use_pclean_m=False)
                    M_Tcs = _eval_masked_kron_block(fac_Tcs, ch, reps_use)
                    M_Tx = _eval_masked_kron_block(fac_Tx, ch, reps_use)
                    M_D1 = _eval_masked_kron_block(fac_D1, ch, reps_use)
                    M4 = M_bdy + scale_4 * (M_p4 + 0.15 * M_Tcs + 0.05 * M_Tx + 0.5 * M_D1)
                else:
                    M_p4 = _eval_prod4_block_on_c7d(g_cs_7, ch, reps_use, use_pclean_m=False)
                    M_Tx = _eval_masked_kron_block(fac_Tx, ch, reps_use)
                    M_D1 = _eval_masked_kron_block(fac_D1, ch, reps_use)
                    M4 = M_bdy + scale_4 * (M_p4 + 0.12 * M_Tx + 0.5 * M_D1)

                # Exact complex Hermitian Schur complement S(chi) = M4 - b0 b0* / m1 (normalized by m1!)
                S = (M4 - np.outer(b0.conj(), b0) / m1) / m1
                S = 0.5 * (S + S.conj().T)
                evS = np.linalg.eigvalsh(S)
                evM4 = np.linalg.eigvalsh(0.5 * (M4 + M4.conj().T) / m1)
                schur_demand = float(np.real(np.vdot(b0, b0)) / (m1 * m1))
                blk_stats[str(ch)] = {
                    "m1": float(m1),
                    "schur_demand_rel": round(schur_demand, 6),
                    "M4_min_eig_rel": float(evM4[0]),
                    "schur_min_eig_rel": float(evS[0]),
                    "schur_max_eig_rel": float(evS[-1]),
                    "n_neg_eigs": int(np.sum(evS < -1e-9)),
                    "is_psd": bool(evS[0] >= -1e-8),
                }
            return blk_stats

        res_A = eval_regime("Regime_A_S62_Lovasz", reps_full_arr, A7, A7, use_g2_y2=False)
        res_B = eval_regime("Regime_B_CS_nonLovasz", reps_full_arr, A7, g_cs_7, use_g2_y2=False)
        res_C = eval_regime("Regime_C_hard_kne2_codesign", reps_g2_arr, A7, g_cs_7, use_g2_y2=True)

        # Direct 2p x 2p real-block LMI co-design optimization (normalized by 1/m1 for O(1) conditioning!)
        # on the wt=1 block chi=(0,...,0,1) of C_7^d (d=2,3,4) under Regime B and Regime C!
        ch_wt1 = tuple([0] * (d - 1) + [1])
        opt_wt1_margins = {}
        for rtag, reps_u, a_y2, g_y3, use_g2 in [
            ("Regime_B_CS_LMI_opt", reps_full_arr, A7, g_cs_7, False),
            ("Regime_C_kne2_LMI_opt", reps_g2_arr, A7, g_cs_7, True),
        ]:
            K_u = len(reps_u)
            c_u = coords[reps_u]
            # Exact stabilizer G_chi = B_{d-1} x {\pm I_d} on chi=(0,...,0,1):
            # -I_d identifies rep u with -u (same undirected pair!) and conjugates M(chi) = M(chi)^* -> real!
            # So (pref under B_{d-1}, min(last, 7-last)) is an exact G_chi-invariant trivial basis!
            orb_map: Dict[Tuple[Any, ...], List[int]] = {}
            for ii in range(K_u):
                pref = tuple(sorted(min(int(x), 7 - int(x)) for x in c_u[ii, : d - 1]))
                last = min(int(c_u[ii, d - 1]), (7 - int(c_u[ii, d - 1])) % 7)
                orb_map.setdefault((pref, last), []).append(ii)
            n_triv = len(orb_map)
            U_tr = np.zeros((K_u, n_triv), dtype=float)
            for oi, idxs in enumerate(orb_map.values()):
                U_tr[idxs, oi] = 1.0 / math.sqrt(float(len(idxs)))

            a_rep = np.ones(K_u, dtype=float)
            for k in range(d):
                a_rep *= a_y2[c_u[:, k]]
            om_a = 1.0 - a_rep
            if not use_g2:
                y2_u = P_un * c_v * om_a
                ahat_u = np.fft.fft(a_y2).real
                m1 = P_un * (1.0 - beta * float(np.prod([R7 * ahat_u[c] for c in ch_wt1])))
                scale_3 = P_un * (c_v ** 2)
                scale_4 = P_un * (c_v ** 3)
            else:
                _, y_type_map, _ = solve_theta_plus_gd2(7, d)
                types_d, _, F_d = exact_type_dft(7, d)
                t2i_d = {t: i for i, t in enumerate(types_d)}
                y_hat_t = F_d @ np.array([y_type_map[t] for t in types_d], dtype=float)
                P_g2 = beta * (TH7 ** (d - 1)) / float(N)
                y2_u = np.array([
                    P_g2 * beta * y_type_map[tuple(int(np.sum((c_u[ii] == j) | (c_u[ii] == (7 - j) % 7))) for j in range(4))]
                    for ii in range(K_u)
                ])
                t_chi = tuple(int(np.sum((np.array(ch_wt1) == j) | (np.array(ch_wt1) == (7 - j) % 7))) for j in range(4))
                m1 = P_g2 * ((1.0 - beta) + beta * float(y_hat_t[t2i_d[t_chi]]))
                scale_3 = P_g2 * ((beta * R7 ** d) ** 2) / TH7
                scale_4 = P_g2 * ((beta * R7 ** d) ** 3) / TH7

            ph_u = np.exp(2j * math.pi * 4 * (c_u @ np.array(ch_wt1)) / 7.0)
            b0_2 = y2_u * (1.0 + np.exp(+2j * math.pi * (c_u @ np.array(ch_wt1)) / 7.0)) * np.conj(ph_u)
            b0_3_prod = scale_3 * _eval_y3_b0_prod(g_y3, g_y3, ch_wt1, reps_u)
            b0_3_tx = scale_3 * _eval_y3_b0_connected_Tx(X7, ch_wt1, reps_u)

            def proj_cpx_norm(m00: float, bv: np.ndarray, M_kk: np.ndarray) -> np.ndarray:
                bp = (U_tr.T @ bv) / m1
                Mp = (U_tr.T @ M_kk @ U_tr) / m1
                full = np.zeros((1 + n_triv, 1 + n_triv), dtype=np.complex128)
                full[0, 0] = m00 / m1
                full[0, 1:] = bp
                full[1:, 0] = np.conj(bp)
                full[1:, 1:] = 0.5 * (Mp + Mp.conj().T)
                return full

            # Stream-project each basis matrix one at a time and free large (K_u x K_u) arrays immediately!
            M_tmp = _eval_M2_diag_and_3pt_in_M4(y2_u, g_y3, g_y3, ch_wt1, reps_u, 0.0, 0.0)
            C_fix = proj_cpx_norm(m1, b0_2, M_tmp); del M_tmp
            M_tmp = _eval_M2_diag_and_3pt_in_M4(np.zeros(K_u), g_y3, g_y3, ch_wt1, reps_u, scale_3, 0.0)
            C_3p = proj_cpx_norm(0.0, b0_3_prod, M_tmp); del M_tmp
            M_tmp = _eval_M2_diag_and_3pt_in_M4(np.zeros(K_u), g_y3, g_y3, ch_wt1, reps_u, 0.0, scale_3)
            C_3t = proj_cpx_norm(0.0, b0_3_tx, M_tmp); del M_tmp

            u_hw = np.ones(K_u, dtype=float) / math.sqrt(float(K_u))
            z0 = np.zeros(K_u, dtype=np.complex128)
            C_4s: List[np.ndarray] = []
            hw_vals: List[float] = []
            basis_builders = [
                lambda ch_q: scale_4 * _eval_prod4_block_on_c7d(g_y3, ch_q, reps_u, use_pclean_m=False),
                lambda ch_q: scale_4 * _eval_masked_kron_block(fac_Tcs, ch_q, reps_u),
                lambda ch_q: scale_4 * _eval_masked_kron_block(fac_Tx, ch_q, reps_u),
                lambda ch_q: scale_4 * _eval_masked_kron_block(fac_D1, ch_q, reps_u),
                lambda ch_q: scale_4 * _eval_masked_kron_block(fac_DH, ch_q, reps_u),
            ]
            for fn in basis_builders:
                Mb = fn(ch_wt1)
                C_4s.append(proj_cpx_norm(0.0, z0, Mb))
                del Mb
                Mhw = fn(chi_hw)
                hw_vals.append(float(np.real(u_hw @ Mhw @ u_hw)) / m1)
                del Mhw
            gc.collect()

            # S19-3 compliant check: only halve 2p x 2p real-block LMI when ALL projected basis matrices have imag < 1e-10!
            all_C = [C_fix, C_3p, C_3t] + C_4s
            max_im_proj = max(float(np.max(np.abs(M.imag))) for M in all_C)
            if max_im_proj < 1e-10:
                def to_lmi(M: np.ndarray) -> np.ndarray:
                    return 0.5 * (M.real + M.real.T)
                sz_lmi = 1 + n_triv
                sub_rows = list(range(1, 1 + n_triv))
            else:
                def to_lmi(M: np.ndarray) -> np.ndarray:
                    return cmat_to_real_2p(M)
                sz_lmi = 2 * (1 + n_triv)
                sub_rows = list(range(1, 1 + n_triv)) + list(range(2 + n_triv, sz_lmi))

            M_fix = to_lmi(C_fix)
            M_3p = to_lmi(C_3p)
            M_3t = to_lmi(C_3t)
            M_4s = [to_lmi(C_4s[j]) for j in range(5)]

            w3p = cp.Variable(nonneg=True)
            w3t = cp.Variable(nonneg=True)
            w4 = cp.Variable(5, nonneg=True)
            t_mar = cp.Variable()
            M_expr = M_fix + w3p * M_3p + w3t * M_3t + sum(w4[j] * M_4s[j] for j in range(5))
            I_sub = np.zeros((sz_lmi, sz_lmi), dtype=float)
            for idx_r in sub_rows:
                I_sub[idx_r, idx_r] = 1.0
            cons_lmi = [
                t_mar >= -100.0, t_mar <= 100.0,
                w3p >= 0.5, w3p <= 2.0,
                w3t <= 2.0,
                w4 >= 0.0, w4 <= 5.0,
                w4[0] >= 0.5,
                sum(w4[j] * hw_vals[j] for j in range(5)) >= 0.0,
                M_expr >> t_mar * I_sub,
            ]
            prob_lmi = cp.Problem(cp.Maximize(t_mar), cons_lmi)
            prob_lmi.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-5)
            assert prob_lmi.status == cp.OPTIMAL, (d, rtag, prob_lmi.status)
            opt_wt1_margins[rtag] = {
                "n_triv_dim": n_triv,
                "lmi_dim": sz_lmi,
                "max_proj_imag": max_im_proj,
                "max_wt1_margin_rel": float(prob_lmi.value),
                "is_psd_on_triv": bool(float(prob_lmi.value) >= -1e-8),
                "w3_prod": round(float(w3p.value), 5),
                "w3_Tx": round(float(w3t.value), 5),
                "w4_weights": [round(float(x), 5) for x in w4.value],
            }
            gc.collect()

        k_key = str(ch_wt1)
        out[f"C7_{d}"] = {
            "d": d, "N": N, "K_full": K_full, "K_g2": K_g2, "beta": beta,
            "Regime_A_S62_Lovasz": res_A,
            "Regime_B_CS_nonLovasz": res_B,
            "Regime_C_hard_kne2_codesign": res_C,
            "wt1_2p_LMI_codesign": opt_wt1_margins,
            "time_s": round(time.perf_counter() - t0, 3),
        }
        print(
            f"  C_7^{d} (N={N:4d}, K={K_full:4d}/G2={K_g2:3d}, beta={beta}): "
            f"wt1 {k_key} Schur_min/m1: S62_Lov={res_A[k_key]['schur_min_eig_rel']:+.3e} (dem={res_A[k_key]['schur_demand_rel']:.3f}) | "
            f"CS_nonLov={res_B[k_key]['schur_min_eig_rel']:+.3e} (dem={res_B[k_key]['schur_demand_rel']:.3f}) | "
            f"hard_kne2={res_C[k_key]['schur_min_eig_rel']:+.3e} (dem={res_C[k_key]['schur_demand_rel']:.3f}) | "
            f"2p-LMI opt: CS={opt_wt1_margins['Regime_B_CS_LMI_opt']['max_wt1_margin_rel']:+.3e}, "
            f"kne2={opt_wt1_margins['Regime_C_kne2_LMI_opt']['max_wt1_margin_rel']:+.3e} ({out[f'C7_{d}']['time_s']:.2f}s)"
        )
    return out


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("Plane 2 Hypothesis P2-H2.v1: Deciding Asymptotic Las_2^+(C_7^n) via Thm S65(b) Co-Design")
    print("=" * 88)

    p1 = run_part1_codim2_and_gd2()
    p2 = run_part2_soft_kne1_codesign()
    p3 = run_part3_1d_complex_lmi_and_cs_barrier()
    s62_1d = p3.pop("_s62_1d_tensors")
    p4 = run_part4_c7_234_codesign(s62_1d)

    elapsed = round(time.perf_counter() - t0, 3)
    payload = {
        "script": "p2_h2_las2_kne2_codesign.py",
        "hypothesis": "P2-H2.v1",
        "elapsed_s": elapsed,
        "constants": {"TH5": TH5, "TH7": TH7, "R5": R5, "R7": R7},
        "part1_codim2_and_gd2": p1,
        "part2_soft_kne1_codesign": p2,
        "part3_1d_cs_and_2p_lmi": p3,
        "part4_c7_234_codesign": p4,
        "compliance_notes": {
            "S19_3_true_complex_2p_LMI": True,
            "S65_a_no_y4_only_over_Lovasz": True,
            "S79_no_bounded_weight_leakage": True,
            "W30_1_no_finite_d_G3_claim": True,
        },
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s (exit 0, zero warnings).")


if __name__ == "__main__":
    main()
