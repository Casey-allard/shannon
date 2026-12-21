#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact H_0-reduced 3-point Terwilliger algebra for C_q^{boxtimes d}.

Group: Aut(C_q^{boxtimes d}) = Z_q^d rtimes H_0, H_0 = C_2^d rtimes S_d.
Supports q=5 (calibration) and q=7 (target), d=1..4.

Uses exact branching-chain (Gelfand-Tsetlin) central idempotents of S_n
to build single-copy orthonormal basis matrices Q_{+,n,lam} and Q_{-,k,mu}
for the Wedderburn decomposition of End_{H_0}((R^q)^{otimes d}).
"""
from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict
from typing import Dict, List, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# S_n irreducible characters via Murnaghan-Nakayama rule (exact integers)
# ---------------------------------------------------------------------------
def partitions(n: int) -> List[Tuple[int, ...]]:
    out: List[Tuple[int, ...]] = []
    if n == 0:
        return [()]

    def gen(rem: int, max_p: int, cur: List[int]) -> None:
        if rem == 0:
            out.append(tuple(cur))
            return
        for p in range(min(rem, max_p), 0, -1):
            cur.append(p)
            gen(rem - p, p, cur)
            cur.pop()

    gen(n, n, [])
    return out


def sym_dim(lam: Tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])]
    den = 1
    for i, r in enumerate(lam):
        for j in range(r):
            den *= (r - j) + (conj[j] - i) - 1
    return math.factorial(n) // den


def gl_dim(lam: Tuple[int, ...], r: int) -> int:
    if len(lam) > r:
        return 0
    if not lam:
        return 1
    conj = [sum(1 for row in lam if row > j) for j in range(lam[0])]
    num = 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            num *= (r + j - i)
            den *= (row - j) + (conj[j] - i) - 1
    return num // den


def cycle_type(perm: Tuple[int, ...]) -> Tuple[int, ...]:
    n = len(perm)
    seen = [False] * n
    cyc = []
    for i in range(n):
        if not seen[i]:
            j = i
            L = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                L += 1
            cyc.append(L)
    return tuple(sorted(cyc, reverse=True))


def _murnaghan_nakayama(lam: Tuple[int, ...], mu: Tuple[int, ...]) -> int:
    """Exact character chi^lam(mu) via rim-hook removal on beta-numbers."""
    if not mu:
        return 1 if not lam else 0
    r = mu[0]
    rest = mu[1:]
    # Pad lam to length >= sum(lam) so beta numbers stay nonnegative
    m = max(len(lam), 1)
    # beta_i = lam_i + (m - 1 - i)
    betas = [lam[i] + (m - 1 - i) if i < len(lam) else (m - 1 - i) for i in range(m)]
    bset = set(betas)
    total = 0
    for idx, b in enumerate(betas):
        nb = b - r
        if nb < 0 or nb in bset:
            continue
        # Count elements strictly between nb and b (determines rim-hook height)
        ht = sum(1 for x in betas if nb < x < b)
        new_betas = sorted([nb if i == idx else x for i, x in enumerate(betas)], reverse=True)
        # Convert back to partition
        new_lam = tuple(x for x in (new_betas[i] - (m - 1 - i) for i in range(m)) if x > 0)
        total += (-1 if ht % 2 else 1) * _murnaghan_nakayama(new_lam, rest)
    return total


def sn_char_table(n: int) -> Dict[Tuple[int, ...], Dict[Tuple[int, ...], int]]:
    parts = partitions(n)
    return {lam: {mu: _murnaghan_nakayama(lam, mu) for mu in parts} for lam in parts}


def build_gt_isotypic_bases(dim_v: int, n: int) -> Dict[Tuple[int, ...], np.ndarray]:
    """Build orthonormal basis Q_{lam} (shape dim_v^n x gl_dim(lam, dim_v))
    for ONE copy of S_n irrep lam inside (R^{dim_v})^{otimes n}."""
    if n == 0:
        return {(): np.ones((1, 1), dtype=float)}
    dim_tot = dim_v ** n
    # Build permutation matrices for S_n acting on tensor factors
    # (pi maps factor i -> factor pi[i])
    perms = list(itertools.permutations(range(n)))
    perm_idx = {}
    grid = np.arange(dim_tot, dtype=np.int64).reshape((dim_v,) * n)
    for p in perms:
        # transpose axes: output[i_0,...,i_{n-1}] = input[i_{p[0]},...,i_{p[n-1]}]
        perm_idx[p] = np.transpose(grid, p).reshape(-1)

    # Precompute central idempotents e_{m, lam} for m = 1..n embedded in S_n (acting on first m factors)
    def central_idem(m: int, lam: Tuple[int, ...]) -> np.ndarray:
        ct = sn_char_table(m)[lam]
        f = sym_dim(lam)
        scale = f / math.factorial(m)
        P = np.zeros((dim_tot, dim_tot), dtype=float)
        for p_sub in itertools.permutations(range(m)):
            full_p = p_sub + tuple(range(m, n))
            c = ct[cycle_type(p_sub)]
            if c != 0:
                idx = perm_idx[full_p]
                P[np.arange(dim_tot), idx] += c
        P *= scale
        return P

    # For each partition lam of n with gl_dim(lam, dim_v) > 0, pick ONE standard chain
    # lam_1 subset lam_2 subset ... subset lam_n = lam (greedy: peel largest removable corner).
    def peel_chain(lam: Tuple[int, ...]) -> List[Tuple[int, ...]]:
        chain = [lam]
        cur = lam
        while sum(cur) > 1:
            # Remove one from the last row (always a removable corner!)
            nxt = list(cur)
            nxt[-1] -= 1
            if nxt[-1] == 0:
                nxt.pop()
            cur = tuple(nxt)
            chain.append(cur)
        chain.reverse()
        return chain

    out: Dict[Tuple[int, ...], np.ndarray] = {}
    for lam in partitions(n):
        m_dim = gl_dim(lam, dim_v)
        if m_dim == 0:
            continue
        chain = peel_chain(lam)
        # Product of commuting orthogonal projectors along the Gelfand-Tsetlin chain
        P = np.eye(dim_tot, dtype=float)
        for k_step, mu_step in enumerate(chain, start=1):
            if k_step == 1:
                continue  # e_{1,(1)} = I
            P = P @ central_idem(k_step, mu_step)
        P = 0.5 * (P + P.T)
        eigvals, eigvecs = np.linalg.eigh(P)
        order = np.argsort(eigvals)[::-1]
        Q = eigvecs[:, order[:m_dim]]
        # Verify exact projector rank
        assert abs(float(eigvals[order[:m_dim]].min()) - 1.0) < 1e-10, (dim_v, n, lam, eigvals[order[:m_dim]].min())
        if m_dim < dim_tot:
            assert abs(float(eigvals[order[m_dim]])) < 1e-10, (dim_v, n, lam, eigvals[order[m_dim]])
        out[lam] = Q
    return out


# ---------------------------------------------------------------------------
# 1D parity basis and pair/triple orbit geometry for C_q^{boxtimes d}
# ---------------------------------------------------------------------------
def build_u1(q: int) -> Tuple[np.ndarray, int, int]:
    """Orthogonal matrix U1 of shape (q, q) splitting R^q = V_+ oplus V_-.
    q must be odd; d_plus = (q+1)//2, d_minus = (q-1)//2."""
    assert q % 2 == 1
    r = (q - 1) // 2
    d_plus = r + 1
    d_minus = r
    U = np.zeros((q, q), dtype=float)
    U[0, 0] = 1.0
    for j in range(1, r + 1):
        U[j, j] = 1.0 / math.sqrt(2.0)
        U[q - j, j] = 1.0 / math.sqrt(2.0)
        U[j, d_plus + j - 1] = 1.0 / math.sqrt(2.0)
        U[q - j, d_plus + j - 1] = -1.0 / math.sqrt(2.0)
    assert np.allclose(U.T @ U, np.eye(q), atol=1e-14)
    return U, d_plus, d_minus


def _norm_q(x: int, q: int) -> int:
    return min(x % q, (-x) % q)


def _canon_1d_c2(v: int, w: int, q: int) -> Tuple[int, int]:
    return min((v % q, w % q), ((-v) % q, (-w) % q))


def _canon_1d_sym(v: int, w: int, q: int) -> Tuple[int, int]:
    return min(
        _canon_1d_c2(v, w, q),
        _canon_1d_c2(w, v, q),
    )


def _canon_1d_s3(a: int, b: int, c: int, q: int) -> Tuple[int, int]:
    best = None
    for p in itertools.permutations((a, b, c)):
        cand = _canon_1d_c2((p[1] - p[0]) % q, (p[2] - p[0]) % q, q)
        if best is None or cand < best:
            best = cand
    return best


class TerwilligerAlgebra:
    """Exact H_0-reduced 3-point Terwilliger algebra for C_q^{boxtimes d}."""

    def __init__(self, q: int, d: int):
        self.q = q
        self.d = d
        self.N = q ** d
        self.U1, self.d_plus, self.d_minus = build_u1(q)

        # 1D C2 orbits on pairs (v, w) -> A_alpha^+ (d_plus x d_plus), A_alpha^- (d_minus x d_minus)
        c2_orbits = sorted({_canon_1d_c2(v, w, q) for v in range(q) for w in range(q)})
        self.c2_orbits = c2_orbits
        self.c2_idx = {o: i for i, o in enumerate(c2_orbits)}
        self.n_c2 = len(c2_orbits)

        self.A1_plus: List[np.ndarray] = []
        self.A1_minus: List[np.ndarray] = []
        self.A1_full: List[np.ndarray] = []
        for (v0, w0) in c2_orbits:
            A = np.zeros((q, q), dtype=float)
            A[v0, w0] = 1.0
            A[(-v0) % q, (-w0) % q] = 1.0
            # Note: if v0 == w0 == 0, A[0,0] = 1.0 (not 2.0!)
            self.A1_full.append(A)
            B = self.U1.T @ A @ self.U1
            # Verify exact parity block-diagonality
            assert np.max(np.abs(B[:self.d_plus, self.d_plus:])) < 1e-13
            assert np.max(np.abs(B[self.d_plus:, :self.d_plus])) < 1e-13
            self.A1_plus.append(B[:self.d_plus, :self.d_plus].copy())
            self.A1_minus.append(B[self.d_plus:, self.d_plus:].copy())

        # Precompute S_n actions of C_2 orbits for 1D pair-orbits (for X_{vw} = a_{orb(w-v)})
        self.v_orbits = sorted({tuple(sorted(_norm_q(v, q) for v in vec))
                                for vec in itertools.combinations_with_replacement(range((q - 1) // 2 + 1), d)})
        self.v_idx = {o: i for i, o in enumerate(self.v_orbits)}
        self.n_v = len(self.v_orbits)

        # Orbit sizes on V = Z_q^d
        self.v_sizes = np.zeros(self.n_v, dtype=np.int64)
        for vec in itertools.product(range(q), repeat=d):
            self.v_sizes[self.v_idx[tuple(sorted(_norm_q(x, q) for x in vec))]] += 1
        assert int(self.v_sizes.sum()) == self.N

        # Map each 1D difference r in 0..(q-1)//2 to its 1D matrix E1_r (E1_r[v,w] = 1 iff d(v,w)=r)
        self.E1_plus: List[np.ndarray] = []
        self.E1_minus: List[np.ndarray] = []
        for r in range(self.d_plus):
            E = np.zeros((q, q), dtype=float)
            for v in range(q):
                for w in range(q):
                    if _norm_q(w - v, q) == r:
                        E[v, w] = 1.0
            B = self.U1.T @ E @ self.U1
            assert np.max(np.abs(B[:self.d_plus, self.d_plus:])) < 1e-13
            assert np.max(np.abs(B[self.d_plus:, :self.d_plus])) < 1e-13
            self.E1_plus.append(B[:self.d_plus, :self.d_plus].copy())
            self.E1_minus.append(B[self.d_plus:, self.d_plus:].copy())

        # Canonical S_3-symmetric triple orbits on (0, v, w) in (Z_q^d)^3
        # Represent each triple orbit by the sorted tuple of d C2-orbits minimal under S_3!
        S3_perms = list(itertools.permutations((0, 1, 2)))
        self.c2_s3_map: List[List[int]] = []
        for sigma in S3_perms:
            mp = []
            for (v, w) in c2_orbits:
                pts = (0, v, w)
                nv = (pts[sigma[1]] - pts[sigma[0]]) % q
                nw = (pts[sigma[2]] - pts[sigma[0]]) % q
                mp.append(self.c2_idx[_canon_1d_c2(nv, nw, q)])
            self.c2_s3_map.append(mp)

        # Enumerate multisets of size d from range(n_c2), group under S_3
        self.triple_orbits: List[Tuple[int, ...]] = []
        self.triple_idx: Dict[Tuple[int, ...], int] = {}
        # Also store the set of DISTINCT sorted multisets belonging to each S_3 orbit
        self.orbit_multisets: List[List[Tuple[int, ...]]] = []
        # Also store the vertex-orbit sizes (sum of |{(v,w)}| for each triple orbit tau)
        for ms in itertools.combinations_with_replacement(range(self.n_c2), d):
            # Canonical representative under S_3
            cands = [tuple(sorted(mp[a] for a in ms)) for mp in self.c2_s3_map]
            rep = min(cands)
            if rep == ms:
                tid = len(self.triple_orbits)
                self.triple_orbits.append(rep)
                self.triple_idx[rep] = tid
                self.orbit_multisets.append(sorted(set(cands)))
        self.n_triples = len(self.triple_orbits)

        # Map each sorted multiset ms -> triple_id
        self.ms_to_triple: Dict[Tuple[int, ...], int] = {}
        for tid, ms_list in enumerate(self.orbit_multisets):
            for ms in ms_list:
                self.ms_to_triple[ms] = tid

        # Build GT isotypic bases for V_+^{otimes n} and V_-^{otimes k}
        self.Q_plus: List[Dict[Tuple[int, ...], np.ndarray]] = [
            build_gt_isotypic_bases(self.d_plus, n) for n in range(d + 1)
        ]
        self.Q_minus: List[Dict[Tuple[int, ...], np.ndarray]] = [
            build_gt_isotypic_bases(self.d_minus, k) for k in range(d + 1)
        ]

        # List all blocks (k, lam, mu, size)
        self.blocks: List[Tuple[int, Tuple[int, ...], Tuple[int, ...], int]] = []
        for k in range(d + 1):
            n = d - k
            for lam, Qp in self.Q_plus[n].items():
                for mu, Qm in self.Q_minus[k].items():
                    self.blocks.append((k, lam, mu, Qp.shape[1] * Qm.shape[1]))

        # Precompute mapping from 1D C2-orbit alpha to exact number of (v,w) pairs in it
        self.c2_sizes = np.array([int(round(np.sum(A))) for A in self.A1_full], dtype=np.int64)
        assert int(self.c2_sizes.sum()) == q * q

        # Precompute pair-orbit counts per triple orbit tau:
        # for each tau, # of (v,w) in V x V with (0,v,w) in tau
        # A sorted multiset ms of length d with frequencies f_a represents
        # (d! / prod f_a!) * prod c2_sizes[a] ordered pairs (v,w).
        self.triple_sizes = np.zeros(self.n_triples, dtype=np.int64)
        d_fact = math.factorial(d)
        for tid, ms_list in enumerate(self.orbit_multisets):
            tot = 0
            for ms in ms_list:
                cnt = Counter(ms)
                mult = d_fact
                for c in cnt.values():
                    mult //= math.factorial(c)
                prod_sz = 1
                for a in ms:
                    prod_sz *= int(self.c2_sizes[a])
                tot += mult * prod_sz
            self.triple_sizes[tid] = tot
        assert int(self.triple_sizes.sum()) == self.N * self.N

    def _ms_proj_dict(
        self,
        A_list: List[np.ndarray],
        Q_dict: Dict[Tuple[int, ...], np.ndarray],
        n: int,
        ms: Tuple[int, ...],
    ) -> Dict[Tuple[int, ...], np.ndarray]:
        """Compute Q_lam^T (avg_{distinct perms of ms} kron(A_i)) Q_lam for all lam."""
        if n == 0:
            return {(): np.ones((1, 1), dtype=float)}
        # Average over DISTINCT permutations of ms (gives exact S_n-symmetrized operator)
        # Wait: because Q_lam is in a single irrep copy, averaging over distinct perms
        # vs picking a single perm differs? NO! Wait: if Q_lam is a single GT vector in V_lam,
        # Q_lam^T (S_n-inv op) Q_lam is exact; a single perm is NOT S_n-invariant.
        # So we compute the average over ALL distinct permutations of ms!
        # Optimization: use multiset permutation symmetry + fast kron.
        distinct = sorted(set(itertools.permutations(ms)))
        dim_v = A_list[0].shape[0]
        # Accumulate Q_lam^T T Q_lam without forming huge matrix if possible:
        # for n<=4, dim_v^n <= 256, forming T directly takes microseconds!
        T = np.zeros((dim_v ** n, dim_v ** n), dtype=float)
        for p in distinct:
            M = A_list[p[0]]
            for j in range(1, n):
                M = np.kron(M, A_list[p[j]])
            T += M
        T /= len(distinct)
        return {lam: (Q.T @ T @ Q) for lam, Q in Q_dict.items()}

    def precompute_ms_sums(
        self,
        A_list: List[np.ndarray],
        Q_dict: Dict[Tuple[int, ...], np.ndarray],
        n: int,
        n_alpha: int,
    ) -> Dict[Tuple[int, ...], Dict[Tuple[int, ...], np.ndarray]]:
        """Precompute SUM over distinct permutations of ms of kron(A_i), projected to Q_lam."""
        out: Dict[Tuple[int, ...], Dict[Tuple[int, ...], np.ndarray]] = {}
        if n == 0:
            out[()] = {(): np.ones((1, 1), dtype=float)}
            return out
        dim_v = A_list[0].shape[0]
        dim_tot = dim_v ** n
        # Precompute S_n orbit-average of each multiset
        # Note: sum over ALL pi in S_n = (prod f_a!) * sum over distinct perms.
        # Here we return the SUM over DISTINCT permutations of ms!
        for ms in itertools.combinations_with_replacement(range(n_alpha), n):
            distinct = set(itertools.permutations(ms))
            T = np.zeros((dim_tot, dim_tot), dtype=float)
            for p in distinct:
                M = A_list[p[0]]
                for j in range(1, n):
                    M = np.kron(M, A_list[p[j]])
                T += M
            out[ms] = {lam: (Q.T @ T @ Q) for lam, Q in Q_dict.items()}
        return out

    def build_block_maps(self, verbose: bool = False):
        """Return sparse COO-like representation mapping:
        - t (length n_triples) -> 19 symmetric matrices B_b(t) of shape (m_b, m_b)
        - a (length n_v)       -> 19 symmetric matrices B_b(a) of shape (m_b, m_b)

        Notice: for a triple orbit tau, the matrix E_tau has entries in {0,1}
        summing over ALL distinct multisets ms in orbit_multisets[tau], and for
        each ms summing over ALL distinct permutations (alpha_1,...,alpha_d) of ms.
        In the canonical sector (+^{d-k}, -^k), each distinct permutation splits into
        a length-(d-k) tuple P (for +) and a length-k tuple M (for -).
        Grouping by (sorted(P), sorted(M)): every pair of distinct permutations of
        sorted(P) and sorted(M) appears EXACTLY once!
        So:
            E_tau|_{eps_k} = sum_{ms in orbit(tau)} sum_{(P, M) split of ms}
                             sum_{p in dist_perms(P)} kron(A_p^+) otimes
                             sum_{m in dist_perms(M)} kron(A_m^-).
        WAIT: double-check the multiplicity!
        Suppose ms = (0, 0, 1, 2). Partitioning coordinates into {0,1} (+) and {2,3} (-):
        P = (0, 0), M = (1, 2): dist_perms(P) has 1 item, dist_perms(M) has 2 items -> 2 perms.
        P = (0, 1), M = (0, 2): 2 * 2 = 4 perms.
        P = (0, 2), M = (0, 1): 2 * 2 = 4 perms.
        P = (1, 2), M = (0, 0): 2 * 1 = 2 perms.
        Total = 2 + 4 + 4 + 2 = 12 = 4! / (2!1!1!). EXACT!!
        """
        d = self.d
        # Precompute factor maps for n = 0..d (only distinct multisets of A1 and E1)
        # Note for d=4, n=4, n_c2=25: C(25+4-1, 4) = C(28, 4) = 20,475 multisets!
        # WAIT: we should be smart and avoid looping 20,475 times inside a naive Python loop
        # without symmetrizing! For M^{(0)} with E_tau: compute in two ways:
        # Actually for k=0 (n=4), there are 20,475 multisets and 4^4=256x256 matrices ->
        # let's vectorize with numpy! For k=0, Q_+ is shape (256, m_lam), sum of m_lam^2 is small.
        # Better yet: project A1_plus[alpha] onto each Q_+ using fast contraction? No,
        # for d=4, n=4, only ~20475 multisets, total distinct perms = 25^4 = 390,625!
        # We can compute ALL k=0..4 block representations FAST by looping over
        # sorted P (size d-k) and M (size k) using precomputed dense arrays!
        pass


if __name__ == "__main__":
    import time
    for q, d in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3), (7, 4)]:
        t0 = time.perf_counter()
        ta = TerwilligerAlgebra(q, d)
        dt = time.perf_counter() - t0
        sizes = sorted([b[3] for b in ta.blocks], reverse=True)
        print(
            f"q={q}, d={d}: N={ta.N}, n_v={ta.n_v}, n_c2={ta.n_c2}, n_triples={ta.n_triples}, "
            f"#blocks={len(ta.blocks)}, max_b={max(sizes)}, sum_b={sum(sizes)}, time={dt:.2f}s"
        )
        print(f"   blocks={sizes}")
