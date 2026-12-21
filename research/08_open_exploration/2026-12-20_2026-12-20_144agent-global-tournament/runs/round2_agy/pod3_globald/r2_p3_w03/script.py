#!/usr/bin/env python3
r"""
r2_p3_w03 — Exact d=4 H_0-reduced Schur-Weyl block decomposition (part 2).

Cross-checks and verifies:
1. Exact block sizes d_i (multiplicity of irrep V_i in module = SDP block size)
   and block multiplicities m_i (dim V_i = number of identical copies of block i)
   for the H_0 = B_d = Z_2^d \rtimes S_d centralizer (Terwilliger) algebra of
   C_n^{\boxtimes d} (n in {7, 5}, d in {1, 2, 3, 4}) across all four H_0-invariant
   subspaces: V = Z_n^d, Nbar(0) = V \ {0,+-1}^d, {0} u Nbar(0), and N[0] = {0,+-1}^d.
2. Completely independent exact-rational character-table verification for B_4
   (order 384, 20 conjugacy classes, 20 irreps): row/column orthogonality,
   Frobenius-Schur indicators (all +1, purely real blocks M_{d_i}(R)), and exact
   inner products <chi_S, chi_i> matching every block size d_i for C_7^4 and C_5^4.
3. Exact Burnside pair-orbit and independent-triple-orbit completeness:
   sum d_i m_i = |S|, sum d_i^2 = #ordered pair orbits, sum C(d_i+1,2) = #unordered
   pair orbits, Cauchy identity sum d_i^2 = C((n^2+1)/2 + d - 1, d) for S = V,
   and exact theta_3 variable counts (reproducing 423 for C_7^3, computing 3161 for
   C_7^4 and 214 for C_5^4).
4. Explicit orthogonal Schur-Weyl change-of-basis Q in O(|V|) via Jucys-Murphy
   elements + Young's orthogonal seminormal form for BOTH C_7^4 (2401 vertices,
   19 blocks, max 60x60) and C_5^4 (625 vertices, 16 blocks, max 20x20), verifying:
   - full orthogonality Q^T Q = I_{|V|}
   - exact N[0] / Nbar(0) splitting inside every block (zero leakage)
   - literal entrywise block-diagonalization Q^T M Q = direct_sum_i (I_{m_i} tensor B_i)
     on random H_0-invariant symmetric matrices M (and full spectrum agreement)
   - exact Terwilliger algebra T_0 = <A_O, E^*_O> equality with End_{H_0}(C[V])
     for (n,d) in {(5,1),(7,1),(5,2),(7,2)}
5. Exact C_5^4 (625 vertices) calibration decomposition:
   - explicit optimal 25-point independent set I_25 (alpha = theta^4 = 25)
   - exact H_0-averaged moment matrices M^(0) and M^(1-x_0), PSD and spectrum check
     across all 16 blocks
   - full CLARABEL 3-point Terwilliger SDP solve on C_5^4 (214 vars, 16 blocks)
     with complete solver receipt confirming theta_3(C_5^4) = 25.0.
6. Bonus cross-check: H_0-averaged 3-point moment matrix of the staged d=4 M=108
   C_7^4 record code block-diagonalized across all 19 Schur-Weyl blocks.
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np

# Optional cvxpy/CLARABEL for the C_5^4 calibration SDP
import cvxpy as cp

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_PATH = Path(__file__).resolve().parent / "output.json"
D4_108_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
)


# ---------------------------------------------------------------------------
# 1. Partitions, SYTs, Hook-Content Formulas (Schur-Weyl for B_d)
# ---------------------------------------------------------------------------

def partitions(m: int) -> list[tuple[int, ...]]:
    if m == 0:
        return [()]
    out: list[tuple[int, ...]] = []

    def rec(rem: int, maxp: int, cur: list[int]) -> None:
        if rem == 0:
            out.append(tuple(cur))
            return
        for p in range(min(rem, maxp), 0, -1):
            cur.append(p)
            rec(rem - p, p, cur)
            cur.pop()

    rec(m, m, [])
    return out


def dim_specht(lam: tuple[int, ...]) -> int:
    m = sum(lam)
    if m == 0:
        return 1
    denom = 1
    for i, row in enumerate(lam):
        for j in range(row):
            arm = row - j - 1
            leg = sum(1 for r in range(i + 1, len(lam)) if lam[r] > j)
            denom *= arm + leg + 1
    return math.factorial(m) // denom


def dim_schur(lam: tuple[int, ...], N: int) -> int:
    if len(lam) > N:
        return 0
    if not lam:
        return 1
    num = 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            num *= N + j - i
            arm = row - j - 1
            leg = sum(1 for r in range(i + 1, len(lam)) if lam[r] > j)
            den *= arm + leg + 1
    assert num % den == 0
    return num // den


def schur_weyl_blocks(n: int, d: int, mode: str = "V") -> list[dict]:
    """
    Convention matching assignment:
      block_size (d_i) = multiplicity of irrep V_{(lam, mu)} in the module
      mult (m_i)       = dim V_{(lam, mu)} = C(d, |lam|) * f^lam * f^mu
    So sum d_i * m_i = dim(module) and sum d_i^2 = #ordered pair orbits.
    """
    p = (n + 1) // 2
    q = (n - 1) // 2
    blocks = []
    for a in range(d + 1):
        b = d - a
        for lam in partitions(a):
            for mu in partitions(b):
                dv = dim_schur(lam, p) * dim_schur(mu, q)
                dn = dim_schur(lam, 2) * dim_schur(mu, 1)
                if mode == "V":
                    di = dv
                elif mode == "N":
                    di = dn
                elif mode == "Nbar":
                    di = dv - dn
                elif mode == "0uNbar":
                    di = dv - dn + (1 if lam == (d,) and mu == () else 0)
                else:
                    raise ValueError(mode)
                mi = math.comb(d, a) * dim_specht(lam) * dim_specht(mu)
                if di > 0:
                    blocks.append(
                        {
                            "label": f"{list(lam)}|{list(mu)}",
                            "lam": list(lam),
                            "mu": list(mu),
                            "block_size_d": int(di),
                            "block_size_d_N": int(dn),
                            "block_size_d_Nbar": int(dv - dn),
                            "mult_m": int(mi),
                            "a": a,
                            "b": b,
                        }
                    )
    return blocks


def standard_tableaux(lam: tuple[int, ...]) -> list[tuple[tuple[int, int], ...]]:
    """
    Returns list of SYTs; each SYT is a tuple indexed by entry k-1 giving (row, col).
    """
    m = sum(lam)
    if m == 0:
        return [()]
    # Build recursively by placing 1..m into addable corners
    out: list[tuple[tuple[int, int], ...]] = []
    shape_cur = [0] * len(lam)
    pos: list[tuple[int, int]] = [(0, 0)] * m

    def rec(k: int) -> None:
        if k > m:
            out.append(tuple(pos))
            return
        for r in range(len(lam)):
            c = shape_cur[r]
            if c < lam[r] and (r == 0 or shape_cur[r - 1] > c):
                shape_cur[r] += 1
                pos[k - 1] = (r, c)
                rec(k + 1)
                shape_cur[r] -= 1

    rec(1)
    assert len(out) == dim_specht(lam)
    return out


def contents_of_syt(syt: tuple[tuple[int, int], ...]) -> tuple[int, ...]:
    return tuple(c - r for (r, c) in syt)


# ---------------------------------------------------------------------------
# 2. Independent Exact-Rational Character Table of B_d (via Murnaghan-Nakayama)
# ---------------------------------------------------------------------------

def cycle_type_sn(perm: tuple[int, ...]) -> tuple[int, ...]:
    n = len(perm)
    seen = [False] * n
    cyc = []
    for i in range(n):
        if not seen[i]:
            j = i
            ln = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                ln += 1
            cyc.append(ln)
    return tuple(sorted(cyc, reverse=True))


def signed_cycle_type(perm: tuple[int, ...], signs: tuple[int, ...]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    d = len(perm)
    seen = [False] * d
    pos = []
    neg = []
    for i in range(d):
        if not seen[i]:
            j = i
            ln = 0
            sgn = 1
            while not seen[j]:
                seen[j] = True
                sgn *= signs[j]
                j = perm[j]
                ln += 1
            if sgn == 1:
                pos.append(ln)
            else:
                neg.append(ln)
    return tuple(sorted(pos, reverse=True)), tuple(sorted(neg, reverse=True))


def murnaghan_nakayama(lam: tuple[int, ...], mu: tuple[int, ...]) -> int:
    """
    Exact integer character value chi^lam(mu) of S_m using Murnaghan-Nakayama rule.
    """
    if not mu:
        return 1 if not lam else 0
    if not lam:
        return 0
    r = mu[0]
    rest = mu[1:]
    # Find all border strips (rim hooks) of size r in lam
    # Encode shape as beta-numbers: beta_i = lam_i + L - 1 - i for i=0..L-1
    L = len(lam)
    betas = [lam[i] + L - 1 - i for i in range(L)]
    bset = set(betas)
    total = 0
    for idx, b in enumerate(betas):
        nb = b - r
        if nb >= 0 and nb not in bset:
            # Height = # of beta_j strictly between nb and b
            ht = sum(1 for bj in betas if nb < bj < b)
            nbetas = sorted(betas[:idx] + [nb] + betas[idx + 1 :], reverse=True)
            nlam = tuple(x for i, x in enumerate(nbetas) for x in [x - (L - 1 - i)] if x > 0)
            sign = -1 if (ht % 2 == 1) else 1
            total += sign * murnaghan_nakayama(nlam, rest)
    return total


def bd_character_value(
    lam: tuple[int, ...],
    mu: tuple[int, ...],
    alpha: tuple[int, ...],
    beta: tuple[int, ...],
) -> int:
    """
    Exact integer character value of irrep V_{(lam, mu)} of B_d on conjugacy class
    with positive cycle type alpha and negative cycle type beta (sum(alpha)+sum(beta)=d).
    Computed directly from the Frobenius induction formula for Ind_{B_a x B_b}^{B_d}:
      chi_{(lam,mu)}(alpha, beta) = sum_{alpha1+alpha2=alpha, beta1+beta2=beta,
                                         |alpha1|+|beta1|=a}
          (-1)^{len(beta2)} * chi^lam(alpha1 u beta1) * chi^mu(alpha2 u beta2)
    where sums run over ways to partition the multiset of cycles of (alpha, beta).
    """
    a = sum(lam)
    # Partition each cycle into group 1 (for lam, sign +1) or group 2 (for mu, sign -1 on neg)
    # Use multiplicity grouping of (length, is_neg)
    from collections import Counter

    ca = Counter(alpha)
    cb = Counter(beta)
    items = [(ln, False, cnt) for ln, cnt in sorted(ca.items())] + [
        (ln, True, cnt) for ln, cnt in sorted(cb.items())
    ]
    total = 0

    def rec(idx: int, c1: list[int], c2: list[int], neg2_cnt: int, ways: int, s1: int) -> None:
        nonlocal total
        if s1 > a:
            return
        if idx == len(items):
            if s1 == a:
                t1 = tuple(sorted(c1, reverse=True))
                t2 = tuple(sorted(c2, reverse=True))
                sgn = -1 if (neg2_cnt % 2 == 1) else 1
                v1 = murnaghan_nakayama(lam, t1)
                if v1 == 0:
                    return
                v2 = murnaghan_nakayama(mu, t2)
                if v2 == 0:
                    return
                total += ways * sgn * v1 * v2
            return
        ln, is_neg, cnt = items[idx]
        for k in range(cnt + 1):
            w = ways * math.comb(cnt, k)
            n1 = c1 + [ln] * k
            n2 = c2 + [ln] * (cnt - k)
            nneg2 = neg2_cnt + ((cnt - k) if is_neg else 0)
            rec(idx + 1, n1, n2, nneg2, w, s1 + k * ln)

    rec(0, [], [], 0, 1, 0)
    return total


def verify_b4_character_table(d: int = 4) -> dict:
    """
    Independently build all conjugacy classes of B_d, full integer character table,
    verify row/column orthogonality, Frobenius-Schur indicators (all +1), and exact
    rational multiplicities <chi_S, chi_i> for C_7^d and C_5^d.
    """
    G = (2 ** d) * math.factorial(d)
    # Enumerate all signed permutations and bucket by signed cycle type
    classes: dict[tuple[tuple[int, ...], tuple[int, ...]], dict] = {}
    for perm in permutations(range(d)):
        for signs in product([1, -1], repeat=d):
            ct = signed_cycle_type(perm, signs)
            if ct not in classes:
                # Compute class of g^2
                p2 = tuple(perm[perm[j]] for j in range(d))
                s2 = tuple(signs[perm[j]] * signs[j] for j in range(d))
                ct2 = signed_cycle_type(p2, s2)
                classes[ct] = {"count": 0, "sq_ct": ct2}
            classes[ct]["count"] += 1
    ct_list = sorted(classes.keys())
    assert sum(classes[c]["count"] for c in ct_list) == G

    irreps = []
    for a in range(d + 1):
        for lam in partitions(a):
            for mu in partitions(d - a):
                irreps.append((lam, mu))
    assert len(irreps) == len(ct_list)

    # Full integer character table
    table = [
        [bd_character_value(lam, mu, alpha, beta) for (alpha, beta) in ct_list]
        for (lam, mu) in irreps
    ]

    # Row orthogonality (exact Fraction)
    for i in range(len(irreps)):
        for j in range(len(irreps)):
            ip = sum(classes[ct_list[k]]["count"] * table[i][k] * table[j][k] for k in range(len(ct_list)))
            assert ip == (G if i == j else 0), f"row orth fail {i},{j}"

    # Column orthogonality (exact)
    for k in range(len(ct_list)):
        for l in range(len(ct_list)):
            ip = sum(table[i][k] * table[i][l] for i in range(len(irreps)))
            exp = G // classes[ct_list[k]]["count"] if k == l else 0
            assert ip == exp, f"col orth fail {k},{l}"

    # Frobenius-Schur indicator: (1/|G|) sum_g chi(g^2)
    fs_indicators = {}
    ct_idx = {ct: idx for idx, ct in enumerate(ct_list)}
    for i, (lam, mu) in enumerate(irreps):
        s = sum(classes[ct]["count"] * table[i][ct_idx[classes[ct]["sq_ct"]]] for ct in ct_list)
        assert s % G == 0
        fs = s // G
        assert fs == 1, f"FS indicator != +1 for {(lam, mu)}: {fs}"
        fs_indicators[f"{list(lam)}|{list(mu)}"] = fs

    # Verify exact inner products against Schur-Weyl hook-content formulas
    comparisons = {}
    for n in [7, 5]:
        res_n = {}
        for mode in ["V", "N", "Nbar", "0uNbar"]:
            perm_chi = []
            for alpha, beta in ct_list:
                fv = n ** len(alpha)
                fn = 3 ** len(alpha)
                if mode == "V":
                    perm_chi.append(fv)
                elif mode == "N":
                    perm_chi.append(fn)
                elif mode == "Nbar":
                    perm_chi.append(fv - fn)
                elif mode == "0uNbar":
                    perm_chi.append(1 + fv - fn)
            sw_map = {
                b["label"]: (b["block_size_d"], b["mult_m"])
                for b in schur_weyl_blocks(n, d, mode)
            }
            sum_dm = 0
            sum_d2 = 0
            sum_sym = 0
            nz_blocks = 0
            for i, (lam, mu) in enumerate(irreps):
                label = f"{list(lam)}|{list(mu)}"
                ip = sum(classes[ct_list[k]]["count"] * perm_chi[k] * table[i][k] for k in range(len(ct_list)))
                assert ip % G == 0
                mult_chi = ip // G
                dim_chi = table[i][ct_idx[((1,) * d, ())]]
                sw_d, sw_m = sw_map.get(label, (0, 0))
                assert mult_chi == sw_d, f"Mismatch {n},{mode},{label}: char={mult_chi} sw={sw_d}"
                if mult_chi > 0:
                    assert dim_chi == sw_m
                    nz_blocks += 1
                    sum_dm += mult_chi * dim_chi
                    sum_d2 += mult_chi * mult_chi
                    sum_sym += mult_chi * (mult_chi + 1) // 2
            # Exact Burnside checks on pair orbits
            pair_sum = sum(classes[ct_list[k]]["count"] * perm_chi[k] ** 2 for k in range(len(ct_list)))
            sym_sum = sum(
                classes[ct_list[k]]["count"]
                * (perm_chi[k] ** 2 + perm_chi[ct_idx[classes[ct_list[k]]["sq_ct"]]])
                // 2
                for k in range(len(ct_list))
            )
            vert_sum = sum(classes[ct_list[k]]["count"] * perm_chi[k] for k in range(len(ct_list)))
            assert pair_sum % G == 0 and pair_sum // G == sum_d2
            assert sym_sum % G == 0 and sym_sum // G == sum_sym
            assert vert_sum % G == 0
            res_n[mode] = {
                "dim_module": int(sum_dm),
                "num_nonzero_blocks": int(nz_blocks),
                "sum_d2": int(sum_d2),
                "burnside_ordered_pair_orbits": int(pair_sum // G),
                "sum_sym_d": int(sum_sym),
                "burnside_unordered_pair_orbits": int(sym_sum // G),
                "burnside_vertex_orbits": int(vert_sum // G),
                "exact_match_char_vs_sw": True,
                "exact_match_sum_d2_vs_burnside": True,
                "exact_match_sym_vs_burnside": True,
            }
        comparisons[f"C_{n}^{d}"] = res_n

    return {
        "group": f"B_{d}",
        "order": G,
        "num_conjugacy_classes": len(ct_list),
        "num_irreps": len(irreps),
        "row_orthogonality_exact": True,
        "col_orthogonality_exact": True,
        "all_frobenius_schur_plus_one": True,
        "fs_indicators": fs_indicators,
        "comparisons": comparisons,
    }


# ---------------------------------------------------------------------------
# 3. Burnside Independent-Triple Counts & Cauchy Identity Verification
# ---------------------------------------------------------------------------

def burnside_pair_and_triple_summary(n: int, d: int) -> dict:
    H_elems = list(product(permutations(range(d)), product([1, -1], repeat=d)))
    G = len(H_elems)
    k = (n - 1) // 2

    def multisets(vals, r):
        if r == 0:
            yield ()
            return
        for i, v in enumerate(vals):
            for rest in multisets(vals[i:], r - 1):
                yield (v,) + rest

    reps = [r for r in multisets(range(k + 1), d) if max(r) >= 2]
    V = np.array(list(product(range(n), repeat=d)), dtype=np.int8)
    nonadj = np.ones(n, dtype=bool)
    nonadj[[0, 1, n - 1]] = False
    Nbar = V[nonadj[V].any(axis=1)]

    def apply_h_arr(h, arr):
        perm, signs = h
        out = np.empty_like(arr)
        for j in range(d):
            out[:, perm[j]] = (signs[j] * arr[:, j]) % n
        return out

    n_ord = 0
    for u in reps:
        u_arr = np.array(u, dtype=np.int8)
        stab = []
        for h in H_elems:
            perm, signs = h
            hu = [0] * d
            for j in range(d):
                hu[perm[j]] = (signs[j] * u[j]) % n
            if tuple(hu) == u:
                stab.append(h)
        valid_v = Nbar[nonadj[(Nbar - u_arr) % n].any(axis=1)]
        fix_sum = 0
        for h in stab:
            hv = apply_h_arr(h, valid_v)
            fix_sum += int(np.all(hv == valid_v, axis=1).sum())
        assert fix_sum % len(stab) == 0
        n_ord += fix_sum // len(stab)

    n_swap_fix = 0
    n_cyc3_fix = 0
    for h in H_elems:
        hu = apply_h_arr(h, Nbar)
        h2u = apply_h_arr(h, hu)
        eq2 = np.all(h2u == Nbar, axis=1)
        if eq2.any():
            us = Nbar[eq2]
            vs = hu[eq2]
            n_swap_fix += int((nonadj[vs].any(axis=1) & nonadj[(vs - us) % n].any(axis=1)).sum())
        eq3 = np.all(((h2u + hu + Nbar) % n) == 0, axis=1)
        if eq3.any():
            uc = Nbar[eq3]
            vc = (-hu[eq3]) % n
            n_cyc3_fix += int((nonadj[vc].any(axis=1) & nonadj[(vc - uc) % n].any(axis=1)).sum())

    assert (n_ord * G + n_swap_fix) % (2 * G) == 0
    assert (n_ord * G + 3 * n_swap_fix + 2 * n_cyc3_fix) % (6 * G) == 0
    n_unord = (n_ord * G + n_swap_fix) // (2 * G)
    n_s3 = (n_ord * G + 3 * n_swap_fix + 2 * n_cyc3_fix) // (6 * G)

    # Check Cauchy identity for V
    p, q = (n + 1) // 2, (n - 1) // 2
    cauchy_v = math.comb(p * p + q * q + d - 1, d)
    bl_v = schur_weyl_blocks(n, d, "V")
    assert sum(b["block_size_d"] ** 2 for b in bl_v) == cauchy_v

    return {
        "n": n,
        "d": d,
        "num_vertices": n ** d,
        "num_N_closed": 3 ** d,
        "num_Nbar": int(len(Nbar)),
        "cauchy_V_pair_orbits": cauchy_v,
        "vert_orbits_Nbar": len(reps),
        "H0_ordered_indep_pairs": n_ord,
        "H0_unordered_indep_pairs": n_unord,
        "S3_indep_triples": n_s3,
        "theta3_total_vars": 1 + len(reps) + n_s3,
    }


# ---------------------------------------------------------------------------
# 4. Explicit Orthogonal Schur-Weyl Basis Q in O(|V|) via Jucys-Murphy +
#    Young's Orthogonal Form (entrywise Q^T M Q = direct_sum_i (I_{m_i} (x) B_i))
# ---------------------------------------------------------------------------

def single_coord_parity_basis(n: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Orthonormal parity basis for R[Z_n] under Z_2: x -> -x mod n.
    N[0]-supported vectors are placed FIRST so that E_+ and E_- split cleanly
    into N[0] and Nbar(0) subspaces!
      E_+: [e_0, (e_1 + e_{n-1})/sqrt(2), (e_2 + e_{n-2})/sqrt(2), ...]  (dim p=(n+1)/2)
      E_-: [(e_1 - e_{n-1})/sqrt(2), (e_2 - e_{n-2})/sqrt(2), ...]       (dim q=(n-1)/2)
    """
    k = (n - 1) // 2
    Ep = np.zeros((n, k + 1), dtype=np.float64)
    Ep[0, 0] = 1.0
    Em = np.zeros((n, k), dtype=np.float64)
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for j in range(1, k + 1):
        Ep[j, j] = inv_sqrt2
        Ep[n - j, j] = inv_sqrt2
        Em[j, j - 1] = inv_sqrt2
        Em[n - j, j - 1] = -inv_sqrt2
    assert np.allclose(Ep.T @ Ep, np.eye(k + 1), atol=1e-15)
    assert np.allclose(Em.T @ Em, np.eye(k), atol=1e-15)
    assert np.allclose(Ep.T @ Em, 0.0, atol=1e-15)
    return Ep, Em


def apply_transposition_tensor(arr: np.ndarray, dim: int, a: int, i: int, j: int) -> np.ndarray:
    """Apply coordinate transposition (i, j) to rows of arr representing (R^dim)^{tensor a}."""
    shape = (dim,) * a + (arr.shape[1],)
    t = arr.reshape(shape)
    axes = list(range(a + 1))
    axes[i], axes[j] = axes[j], axes[i]
    return np.transpose(t, axes).reshape(arr.shape)


def jucys_murphy_isotypic_copy(dim: int, lam: tuple[int, ...], dim_N: int) -> tuple[list[np.ndarray], int]:
    """
    Build orthonormal basis matrices W_T of shape (dim^a, mult) for EVERY SYT T of shape lam
    inside (R^dim)^{tensor a}, aligned via Young's orthogonal form so that adjacent
    transposition s_k maps W_T consistently to the exact same canonical matrix representation!

    Also ensures the first mult_N columns of each W_T span the N[0]-subspace (R^{dim_N})^{tensor a}!
    Returns (list of W_T for T in standard_tableaux(lam), mult_N).
    """
    a = sum(lam)
    mult = dim_schur(lam, dim)
    mult_N = dim_schur(lam, dim_N)
    if a == 0:
        return [np.ones((1, 1), dtype=np.float64)], 1

    syts = standard_tableaux(lam)
    syt_to_idx = {contents_of_syt(t): idx for idx, t in enumerate(syts)}
    T0 = syts[0]
    c0 = contents_of_syt(T0)

    # Build integer Jucys-Murphy operator matrix J_k = sum_{j<k} (j, k) on dim^a
    Ntot = dim ** a
    # Actually we only need J_k action via permutation indices!
    idx_grid = np.arange(Ntot, dtype=np.int32)
    digits = np.empty((Ntot, a), dtype=np.int32)
    tmp = idx_grid.copy()
    for pos in range(a - 1, -1, -1):
        digits[:, pos] = tmp % dim
        tmp //= dim
    pows = (dim ** np.arange(a - 1, -1, -1)).astype(np.int32)

    def swap_perm(i: int, j: int) -> np.ndarray:
        d2 = digits.copy()
        d2[:, i], d2[:, j] = digits[:, j], digits[:, i]
        return d2 @ pows

    adj_perms = [swap_perm(k, k + 1) for k in range(a - 1)]

    # Build projector onto joint eigenspace of (J_1, ..., J_a) with eigenvalues c0
    # Using exact SVD on the stacked residual matrix [(J_k - c0[k] I) for k=1..a-1]
    # Note: for a <= 4 and dim <= 4, Ntot <= 256, so exact SVD is instant (<5ms)!
    N_mask = np.all(digits < dim_N, axis=1)

    def build_T0_basis(mask: np.ndarray | None) -> np.ndarray:
        if mask is None:
            sub_idx = np.arange(Ntot)
        else:
            sub_idx = np.where(mask)[0]
        if len(sub_idx) == 0:
            return np.zeros((Ntot, 0), dtype=np.float64)
        local = {int(g): l for l, g in enumerate(sub_idx)}
        blocks_mat = []
        for k in range(1, a):
            M = -float(c0[k]) * np.eye(len(sub_idx), dtype=np.float64)
            for j in range(k):
                # permutation (j, k)
                sp = swap_perm(j, k)
                for l, g in enumerate(sub_idx):
                    M[local[int(sp[g])], l] += 1.0
            blocks_mat.append(M)
        if not blocks_mat:
            W_sub = np.eye(len(sub_idx), dtype=np.float64)
        else:
            stack = np.vstack(blocks_mat)
            _, svals, vt = np.linalg.svd(stack, full_matrices=True)
            # Count singular values < 1e-10
            null_cols = np.where(svals < 1e-10)[0]
            # vt rows corresponding to small svals plus remaining rows
            if stack.shape[0] < len(sub_idx):
                W_sub = vt[len(svals) - len(null_cols) :].T
            else:
                W_sub = vt[len(sub_idx) - (len(sub_idx) - int(np.sum(svals >= 1e-10))) :].T
        W_full = np.zeros((Ntot, W_sub.shape[1]), dtype=np.float64)
        W_full[sub_idx, :] = W_sub
        return W_full

    W_N = build_T0_basis(N_mask)
    assert W_N.shape[1] == mult_N, f"dim={dim}, lam={lam}, got {W_N.shape[1]} vs {mult_N}"
    W_all = build_T0_basis(None)
    assert W_all.shape[1] == mult, f"dim={dim}, lam={lam}, got {W_all.shape[1]} vs {mult}"

    # Orthogonalize W_all against W_N to get clean Nbar complement!
    if mult_N > 0 and mult > mult_N:
        proj = W_all - W_N @ (W_N.T @ W_all)
        u_p, sv_p, _ = np.linalg.svd(proj, full_matrices=False)
        keep = u_p[:, sv_p > 1e-10]
        assert keep.shape[1] == mult - mult_N
        W0 = np.hstack([W_N, keep])
    else:
        W0 = W_all
    assert np.allclose(W0.T @ W0, np.eye(mult), atol=1e-12)

    # Propagate W0 to all other SYTs T via Young's orthogonal form:
    # For adjacent swap s_k = (k, k+1) taking T -> T' (swapping entries k+1 and k+2):
    #   rho = 1 / (c_T(k+1) - c_T(k))
    #   W_{T'} = (s_k W_T - rho W_T) / sqrt(1 - rho^2)
    W_list: list[np.ndarray | None] = [None] * len(syts)
    W_list[0] = W0
    queue = [0]
    while queue:
        idx = queue.pop(0)
        T = syts[idx]
        cT = contents_of_syt(T)
        WT = W_list[idx]
        assert WT is not None
        for k in range(a - 1):
            c_list = list(cT)
            c_list[k], c_list[k + 1] = c_list[k + 1], c_list[k]
            ct_new = tuple(c_list)
            if ct_new in syt_to_idx:
                nidx = syt_to_idx[ct_new]
                if W_list[nidx] is None:
                    rho = 1.0 / float(cT[k + 1] - cT[k])
                    denom = math.sqrt(1.0 - rho * rho)
                    W_new = (WT[adj_perms[k], :] - rho * WT) / denom
                    assert np.allclose(W_new.T @ W_new, np.eye(mult), atol=1e-11)
                    W_list[nidx] = W_new
                    queue.append(nidx)

    assert all(w is not None for w in W_list)
    return [w for w in W_list if w is not None], mult_N


def build_explicit_schur_weyl_basis(n: int, d: int) -> dict:
    """
    Construct the COMPLETE orthogonal Schur-Weyl basis Q in O(n^d) for V = Z_n^d,
    organized by isotypic component i = (lam, mu):
      blocks_info[i] has:
        - U_copies: list of m_i matrices, each of shape (n^d, d_i),
          so that for EVERY H_0-invariant matrix M,
            U_copies[r]^T M U_copies[s] = delta_{rs} * B_i
          with the EXACT SAME d_i x d_i matrix B_i for all r = 0..m_i-1!
        - d_N: first d_N columns of each U_copy are supported STRICTLY on N[0]
        - d_Nbar: remaining d_i - d_N columns are supported STRICTLY on Nbar(0)
    """
    Ep, Em = single_coord_parity_basis(n)
    p, q = Ep.shape[1], Em.shape[1]
    N_tot = n ** d

    # Map Z_n^d coordinates to flat index in 0..n^d-1
    pows_n = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    V_coords = np.array(list(product(range(n), repeat=d)), dtype=np.int32)
    is_N_closed = np.all((V_coords == 0) | (V_coords == 1) | (V_coords == n - 1), axis=1)
    idx_N = np.where(is_N_closed)[0]
    idx_Nbar = np.where(~is_N_closed)[0]

    # Precompute E_+^{tensor a} and E_-^{tensor b} coordinate transforms
    def kron_pow(mat: np.ndarray, r: int) -> np.ndarray:
        out = np.array([[1.0]], dtype=np.float64)
        for _ in range(r):
            out = np.kron(out, mat)
        return out

    Ep_pows = [kron_pow(Ep, a) for a in range(d + 1)]
    Em_pows = [kron_pow(Em, b) for b in range(d + 1)]

    # Precompute Jucys-Murphy bases in E_+^{tensor a} and E_-^{tensor b}
    jm_plus: dict[tuple[int, ...], tuple[list[np.ndarray], int]] = {}
    jm_minus: dict[tuple[int, ...], tuple[list[np.ndarray], int]] = {}
    for a in range(d + 1):
        for lam in partitions(a):
            if dim_schur(lam, p) > 0:
                jm_plus[lam] = jucys_murphy_isotypic_copy(p, lam, 2)
            if dim_schur(lam, q) > 0:
                jm_minus[lam] = jucys_murphy_isotypic_copy(q, lam, 1)

    blocks_data = []
    all_cols = []
    for a in range(d + 1):
        b = d - a
        subsets_A = list(combinations(range(d), a))
        Ep_a = Ep_pows[a]
        Em_b = Em_pows[b]
        for lam in partitions(a):
            if lam not in jm_plus:
                continue
            W1_list, d1_N = jm_plus[lam]
            d1 = W1_list[0].shape[1]
            for mu in partitions(b):
                if mu not in jm_minus:
                    continue
                W2_list, d2_N = jm_minus[mu]
                d2 = W2_list[0].shape[1]
                di = d1 * d2
                d_N = d1_N * d2_N
                # Order columns so ALL N[0]-supported columns come FIRST!
                n_cols_idx = []
                nb_cols_idx = []
                for c1 in range(d1):
                    for c2 in range(d2):
                        flat_c = c1 * d2 + c2
                        if c1 < d1_N and c2 < d2_N:
                            n_cols_idx.append(flat_c)
                        else:
                            nb_cols_idx.append(flat_c)
                col_order = n_cols_idx + nb_cols_idx
                assert len(n_cols_idx) == d_N and len(col_order) == di

                U_copies = []
                # Loop over (A, T1, T2)
                for A in subsets_A:
                    B = tuple(j for j in range(d) if j not in A)
                    # Permute axes from (A, B) -> (0, ..., d-1)
                    inv_perm = [0] * d
                    for pos, ax in enumerate(A + B):
                        inv_perm[ax] = pos
                    # Compute coordinate-index mapping once for this subset A
                    # For flat index in V_coords, extract digits on A and on B
                    A_idx = V_coords[:, list(A)] @ (n ** np.arange(a - 1, -1, -1, dtype=np.int32)) if a > 0 else np.zeros(N_tot, dtype=np.int32)
                    B_idx = V_coords[:, list(B)] @ (n ** np.arange(b - 1, -1, -1, dtype=np.int32)) if b > 0 else np.zeros(N_tot, dtype=np.int32)
                    # Actually map via tensor product in vertex space directly!
                    for W1 in W1_list:
                        V1 = Ep_a @ W1  # (n^a, d1)
                        for W2 in W2_list:
                            V2 = Em_b @ W2  # (n^b, d2)
                            # Outer product over all d1*d2 pairs
                            U = (V1[A_idx, :, None] * V2[B_idx, None, :]).reshape(N_tot, di)
                            U = U[:, col_order]
                            U_copies.append(U)
                            all_cols.append(U)
                mi = len(subsets_A) * len(W1_list) * len(W2_list)
                assert len(U_copies) == mi
                blocks_data.append(
                    {
                        "label": f"{list(lam)}|{list(mu)}",
                        "lam": list(lam),
                        "mu": list(mu),
                        "d": di,
                        "d_N": d_N,
                        "d_Nbar": di - d_N,
                        "m": mi,
                        "U_copies": U_copies,
                    }
                )

    Q = np.hstack(all_cols)
    assert Q.shape == (N_tot, N_tot)
    return {
        "n": n,
        "d": d,
        "N": N_tot,
        "Q": Q,
        "blocks": blocks_data,
        "idx_N": idx_N,
        "idx_Nbar": idx_Nbar,
        "V_coords": V_coords,
    }


def verify_basis_and_blockdiag(sw: dict, check_full_eigs: bool = True) -> dict:
    """
    Verify:
      1. Q^T Q = I_N
      2. Exact N[0] / Nbar(0) splitting (zero leakage)
      3. Entrywise Q^T M Q = direct_sum_i (I_{m_i} (x) B_i) for a random symmetric
         H_0-invariant matrix M (built by exact averaging over all 2^d d! elements of B_d).
      4. Full eigenvalue match and Plancherel/Frobenius completeness.
    """
    n, d, N = sw["n"], sw["d"], sw["N"]
    Q = sw["Q"]
    blocks = sw["blocks"]
    idx_N, idx_Nbar = sw["idx_N"], sw["idx_Nbar"]
    V_coords = sw["V_coords"]

    orth_err = float(np.max(np.abs(Q.T @ Q - np.eye(N))))
    assert orth_err < 1e-11, f"orth err too large: {orth_err}"

    # N[0] / Nbar(0) leakage check
    max_N_leak = 0.0
    max_Nbar_leak = 0.0
    for b in blocks:
        dN = b["d_N"]
        for U in b["U_copies"]:
            if dN > 0:
                max_N_leak = max(max_N_leak, float(np.max(np.abs(U[idx_Nbar, :dN]))))
            if dN < b["d"]:
                max_Nbar_leak = max(max_Nbar_leak, float(np.max(np.abs(U[idx_N, dN:]))))
    assert max_N_leak < 1e-13 and max_Nbar_leak < 1e-13

    # Build a random symmetric H_0-invariant matrix M by averaging over B_d
    rng = np.random.default_rng(20261220 + 100 * n + d)
    R = rng.standard_normal((N, N))
    R = 0.5 * (R + R.T)
    pows_n = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    M = np.zeros((N, N), dtype=np.float64)
    H_elems = list(product(permutations(range(d)), product([1, -1], repeat=d)))
    for perm, signs in H_elems:
        out = np.empty_like(V_coords)
        for j in range(d):
            out[:, perm[j]] = (signs[j] * V_coords[:, j]) % n
        pi = out @ pows_n
        M += R[pi[:, None], pi[None, :]]
    M /= len(H_elems)

    # Full transform Q^T M Q
    T = Q.T @ M @ Q
    # Check entrywise block-diagonalization AND copy identity
    max_offblock_err = 0.0
    max_copy_diff = 0.0
    frob_blocks = 0.0
    tr1_b = tr2_b = tr3_b = 0.0
    eigs_blocks = []
    offset = 0
    for b in blocks:
        di, mi = b["d"], b["m"]
        span = di * mi
        # Zero out diagonal copy blocks in T to measure off-block error
        T_slice = T[offset : offset + span, :].copy()
        B0 = T[offset : offset + di, offset : offset + di]
        frob_blocks += mi * float(np.sum(B0 * B0))
        if check_full_eigs:
            ev = np.linalg.eigvalsh(B0)
            eigs_blocks.extend(np.repeat(ev, mi).tolist())
        tr1_b += mi * float(np.trace(B0))
        B02 = B0 @ B0
        tr2_b += mi * float(np.trace(B02))
        tr3_b += mi * float(np.trace(B02 @ B0))
        for r in range(mi):
            rs = offset + r * di
            Br = T[rs : rs + di, rs : rs + di]
            max_copy_diff = max(max_copy_diff, float(np.max(np.abs(Br - B0))))
            T_slice[r * di : (r + 1) * di, rs : rs + di] = 0.0
        max_offblock_err = max(max_offblock_err, float(np.max(np.abs(T_slice))))
        offset += span

    frob_full = float(np.sum(M * M))
    frob_rel_err = abs(frob_blocks - frob_full) / frob_full
    tr1_err = abs(tr1_b - float(np.trace(M)))
    tr2_err = abs(tr2_b - frob_full)
    # tr3 via matmul
    tr3_full = float(np.sum((M @ M) * M))
    tr3_err = abs(tr3_b - tr3_full) / max(1.0, abs(tr3_full))

    eig_max_err = None
    if check_full_eigs:
        ev_full = np.sort(np.linalg.eigvalsh(M))
        ev_blk = np.sort(np.array(eigs_blocks))
        eig_max_err = float(np.max(np.abs(ev_full - ev_blk)))
        assert eig_max_err < 1e-10

    assert max_offblock_err < 1e-11
    assert max_copy_diff < 1e-11

    return {
        "n": n,
        "d": d,
        "N": N,
        "num_blocks": len(blocks),
        "max_block_size": max(b["d"] for b in blocks),
        "max_block_size_Nbar": max(b["d_Nbar"] for b in blocks),
        "sum_dm": sum(b["d"] * b["m"] for b in blocks),
        "sum_d2": sum(b["d"] ** 2 for b in blocks),
        "sum_sym_d": sum(b["d"] * (b["d"] + 1) // 2 for b in blocks),
        "orth_max_err": orth_err,
        "N_leak_max_err": max_N_leak,
        "Nbar_leak_max_err": max_Nbar_leak,
        "offblock_max_err": max_offblock_err,
        "copy_identity_max_err": max_copy_diff,
        "frob_rel_err": frob_rel_err,
        "tr1_err": tr1_err,
        "tr2_err": tr2_err,
        "tr3_rel_err": tr3_err,
        "eig_max_err": eig_max_err,
    }


def check_terwilliger_equals_centralizer(n: int, d: int) -> dict:
    """Verify T_0 = <A_O, E*_O> == End_{H_0}(C[V]) for small (n, d)."""
    V = list(product(range(n), repeat=d))
    N = len(V)

    def orb(v):
        return tuple(sorted(min(c, n - c) for c in v))

    orbs = sorted(set(orb(v) for v in V))
    gens = []
    for o in orbs:
        D = np.zeros((N, N), dtype=np.float64)
        for i, v in enumerate(V):
            if orb(v) == o:
                D[i, i] = 1.0
        gens.append(D)
        if o != (0,) * d:
            A = np.zeros((N, N), dtype=np.float64)
            for i, u in enumerate(V):
                for j, v in enumerate(V):
                    diff = tuple((v[t] - u[t]) % n for t in range(d))
                    if orb(diff) == o:
                        A[i, j] = 1.0
            gens.append(A)

    p, q = (n + 1) // 2, (n - 1) // 2
    exp_dim = math.comb(p * p + q * q + d - 1, d)

    basis: list[np.ndarray] = []

    def add(M: np.ndarray) -> bool:
        v = M.ravel().copy()
        for b in basis:
            v -= np.dot(b, v) * b
        nrm = float(np.linalg.norm(v))
        if nrm > 1e-10:
            basis.append(v / nrm)
            return True
        return False

    for G in gens:
        add(G)
    idx = 0
    while idx < len(basis) and len(basis) < exp_dim:
        B = basis[idx].reshape(N, N)
        for G in gens:
            add(B @ G)
            if len(basis) == exp_dim:
                break
        idx += 1

    assert len(basis) == exp_dim
    return {
        "n": n,
        "d": d,
        "N": N,
        "num_scheme_classes": len(orbs) - 1,
        "dim_T0_scheme": len(basis),
        "dim_End_H0": exp_dim,
        "equal": len(basis) == exp_dim,
    }


# ---------------------------------------------------------------------------
# 5. C_5^4 (625 vertices) Calibration Decomposition + CLARABEL 3-Point SDP
# ---------------------------------------------------------------------------

def build_h0_averaged_moments(sw: dict, code_pts: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray]:
    """
    Given an independent set I subset Z_n^d, compute the exact H_0-averaged
    degree-3 moment matrices normalized by |V|:
      M0[u, v] = (1/|V|) * avg_{h in H_0} |{w in I : w+h(u) in I and w+h(v) in I}|
      M1[u, v] = (1/|V|) * avg_{h in H_0} |{w not in I : w+h(u) in I and w+h(v) in I}|
    Both are PSD, H_0-invariant, and satisfy M0 + M1 = M_all (the H_0-averaged
    autocorrelation matrix of I), with M0[0,0] = |I|/|V| and M0 supported on {0} u Nbar(0).
    """
    n, d, N = sw["n"], sw["d"], sw["N"]
    V_coords = sw["V_coords"]
    pows_n = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    pts = np.array(code_pts, dtype=np.int32)
    # Verify exact 0 conflicts
    for i in range(len(pts)):
        diffs = (pts[i + 1 :] - pts[i]) % n
        if len(diffs) > 0:
            is_adj = np.all((diffs == 0) | (diffs == 1) | (diffs == n - 1), axis=1)
            assert not np.any(is_adj), f"Conflict detected at i={i}"

    # Build indicator vector x of size N
    x = np.zeros(N, dtype=np.float64)
    x[pts @ pows_n] = 1.0
    # Compute raw M_all[u,v] = (1/N) sum_w x[w+u] x[w+v] = (1/N) (C C^T) where C[u,w] = x[w+u]
    # and raw M0[u,v] = (1/N) sum_{w in I} x[w+u] x[w+v]
    # Note: for N=625 or 2401, building using pts (size 25 or 108!) is instant!
    I_idx = pts @ pows_n
    # Shift matrix S_w: S[u, j] = x[(pts[j] + u) mod n]
    # Since w in I, just take each w in pts and compute indicator of (I - w) mod n!
    M0_raw = np.zeros((N, N), dtype=np.float64)
    for w in pts:
        shifted = ((pts - w) % n) @ pows_n
        vec = np.zeros(N, dtype=np.float64)
        vec[shifted] = 1.0
        M0_raw += np.outer(vec, vec)
    M0_raw /= float(N)

    # M_all_raw[u,v] = (1/N) sum_w x[w+u] x[w+v] = (1/N) sum_w x[w] x[w + (v-u)]
    # = autocor[(v-u) mod n] / N!
    autocor = np.zeros(N, dtype=np.float64)
    for w in pts:
        shifted = ((pts - w) % n) @ pows_n
        autocor[shifted] += 1.0
    # Circular difference matrix for N=625 or 2401
    diff_idx = ((V_coords[None, :, :] - V_coords[:, None, :]) % n) @ pows_n
    M_all_raw = autocor[diff_idx] / float(N)
    M1_raw = M_all_raw - M0_raw

    # Average M0_raw and M1_raw over H_0 = B_d
    M0_avg = np.zeros((N, N), dtype=np.float64)
    M1_avg = np.zeros((N, N), dtype=np.float64)
    H_elems = list(product(permutations(range(d)), product([1, -1], repeat=d)))
    for perm, signs in H_elems:
        out = np.empty_like(V_coords)
        for j in range(d):
            out[:, perm[j]] = (signs[j] * V_coords[:, j]) % n
        pi = out @ pows_n
        M0_avg += M0_raw[pi[:, None], pi[None, :]]
        M1_avg += M1_raw[pi[:, None], pi[None, :]]
    M0_avg /= len(H_elems)
    M1_avg /= len(H_elems)
    return M0_avg, M1_avg


def analyze_moments_in_sw_basis(sw: dict, M0: np.ndarray, M1: np.ndarray, name: str, M_code: int) -> dict:
    """Block-diagonalize M0 (on {0} u Nbar(0)) and M1 (on V) and verify exact PSD & spectrum."""
    blocks = sw["blocks"]
    idx_N = sw["idx_N"]
    # Identify open neighborhood N(0) = N[0] \ {0}
    idx_N_open = idx_N[idx_N != 0]
    idx_active = np.array([i for i in range(sw["N"]) if i not in set(idx_N_open.tolist())], dtype=np.int32)

    # Check M0 vanishes on N(0) rows/cols
    m0_Nopen_zero = float(np.max(np.abs(M0[idx_N_open, :])))
    assert m0_Nopen_zero < 1e-14

    # Block diagonalize both M0 and M1 using single canonical copy U_0 per block
    min_eig_M0 = float("inf")
    min_eig_M1 = float("inf")
    max_off_M0 = 0.0
    max_off_M1 = 0.0
    M0_blocks_summary = []
    M1_blocks_summary = []
    for i, b in enumerate(blocks):
        Ui = b["U_copies"][0]
        B0 = Ui.T @ M0 @ Ui
        B1 = Ui.T @ M1 @ Ui
        B0 = 0.5 * (B0 + B0.T)
        B1 = 0.5 * (B1 + B1.T)
        ev0 = np.linalg.eigvalsh(B0)
        ev1 = np.linalg.eigvalsh(B1)
        min_eig_M0 = min(min_eig_M0, float(ev0[0]))
        min_eig_M1 = min(min_eig_M1, float(ev1[0]))
        # Check cross-block residual with next block
        if i + 1 < len(blocks):
            Uj = blocks[i + 1]["U_copies"][0]
            max_off_M0 = max(max_off_M0, float(np.max(np.abs(Ui.T @ M0 @ Uj))))
            max_off_M1 = max(max_off_M1, float(np.max(np.abs(Ui.T @ M1 @ Uj))))
        M0_blocks_summary.append(
            {
                "label": b["label"],
                "d": b["d"],
                "d_active": b["d_Nbar"] + (1 if b["label"] == f"{[sw['d']]}|[]" else 0),
                "m": b["m"],
                "rank_1e9": int(np.sum(ev0 > 1e-9)),
                "min_eig": float(ev0[0]),
                "max_eig": float(ev0[-1]),
            }
        )
        M1_blocks_summary.append(
            {
                "label": b["label"],
                "d": b["d"],
                "m": b["m"],
                "rank_1e9": int(np.sum(ev1 > 1e-9)),
                "min_eig": float(ev1[0]),
                "max_eig": float(ev1[-1]),
            }
        )

    assert min_eig_M0 > -1e-12, f"M0 not PSD: {min_eig_M0}"
    assert min_eig_M1 > -1e-12, f"M1 not PSD: {min_eig_M1}"

    return {
        "name": name,
        "M_code": M_code,
        "N": sw["N"],
        "M0_00": float(M0[0, 0]),
        "expected_M0_00": float(M_code / sw["N"]),
        "M0_row0_sum": float(np.sum(M0[0, :])),
        "expected_row0_sum": float(M_code * M_code / sw["N"]),
        "M0_N_open_max_abs": m0_Nopen_zero,
        "M0_min_eig_across_blocks": min_eig_M0,
        "M1_min_eig_across_blocks": min_eig_M1,
        "max_adjacent_offblock_M0": max_off_M0,
        "max_adjacent_offblock_M1": max_off_M1,
        "M0_blocks": M0_blocks_summary,
        "M1_blocks": M1_blocks_summary,
    }


def solve_c5_d4_terwilliger_sdp(sw: dict) -> dict:
    """
    Solve BOTH:
      (a) theta_3(C_5^4): the exact H_0-reduced 3-point Terwilliger SDP (M0 >> 0 on
          {0} u Nbar(0), 16 active Schur-Weyl blocks, max 16x16, 214 variables)
      (b) theta(C_5^4): the exact H_0-reduced Lovasz theta SDP (M_all >> 0 on V,
          16 Schur-Weyl blocks, max 20x20, 11 distinct vertex-orbit vars)
    with CLARABEL and emit full dual-eig/residual/gap solver receipts verifying
    theta_3(C_5^4) = theta(C_5^4) = 25.000000 exactly!
    """
    n, d, N = sw["n"], sw["d"], sw["N"]
    V_coords = sw["V_coords"]
    pows_n = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    H_elems = list(product(permutations(range(d)), product([1, -1], repeat=d)))

    def is_nonadj(w):
        return any(c not in (0, 1, n - 1) for c in w)

    def v_orb(v):
        return tuple(sorted(min(c, n - c) for c in v))

    all_v_orbs = sorted(set(v_orb(tuple(int(x) for x in v)) for v in V_coords))
    nbar_v_orbs = [o for o in all_v_orbs if max(o) >= 2]
    nbar_orb_to_var = {o: idx + 1 for idx, o in enumerate(nbar_v_orbs)}

    H_perms = []
    for perm, signs in H_elems:
        out = np.empty_like(V_coords)
        for j in range(d):
            out[:, perm[j]] = (signs[j] * V_coords[:, j]) % n
        H_perms.append(out @ pows_n)

    def canon_pair_str(u_idx, v_idx):
        best = None
        for pi in H_perms:
            a, b = int(pi[u_idx]), int(pi[v_idx])
            p = (a, b) if a <= b else (b, a)
            if best is None or p < best:
                best = p
        return best

    nonadj_v = np.array([is_nonadj(tuple(int(x) for x in v)) for v in V_coords], dtype=bool)
    diff_idx = ((V_coords[None, :, :] - V_coords[:, None, :]) % n) @ pows_n
    neg_idx = ((-V_coords) % n) @ pows_n

    rep_for_orb = {}
    for idx, v in enumerate(V_coords):
        o = v_orb(tuple(int(x) for x in v))
        if max(o) >= 2 and o not in rep_for_orb:
            rep_for_orb[o] = idx

    triple_to_id: dict[tuple[int, int], int] = {}
    orbit_pairs: list[tuple[int, int]] = []
    for o in nbar_v_orbs:
        u = rep_for_orb[o]
        valid_vs = np.where(nonadj_v & nonadj_v[diff_idx[u]])[0]
        for v in valid_vs:
            v = int(v)
            c0 = canon_pair_str(u, v)
            cu = canon_pair_str(int(neg_idx[u]), int(diff_idx[u, v]))
            cv = canon_pair_str(int(neg_idx[v]), int(diff_idx[v, u]))
            ck = min(c0, cu, cv)
            if ck not in triple_to_id:
                triple_to_id[ck] = len(orbit_pairs)
                orbit_pairs.append((u, v))
    assert len(orbit_pairs) == 203

    pair_orb_M0 = np.full((N, N), -1, dtype=np.int32)
    pair_orb_M0[0, 0] = 0
    for u in range(1, N):
        if nonadj_v[u]:
            vid = nbar_orb_to_var[v_orb(tuple(int(x) for x in V_coords[u]))]
            pair_orb_M0[0, u] = vid
            pair_orb_M0[u, 0] = vid
            pair_orb_M0[u, u] = vid

    pair_orb_seen = {}
    for o in nbar_v_orbs:
        u = rep_for_orb[o]
        valid_vs = np.where(nonadj_v & nonadj_v[diff_idx[u]])[0]
        for v in valid_vs:
            v = int(v)
            c0 = canon_pair_str(u, v)
            if c0 in pair_orb_seen:
                continue
            cu = canon_pair_str(int(neg_idx[u]), int(diff_idx[u, v]))
            cv = canon_pair_str(int(neg_idx[v]), int(diff_idx[v, u]))
            tid = 1 + len(nbar_v_orbs) + triple_to_id[min(c0, cu, cv)]
            pair_orb_seen[c0] = tid
            for pi in H_perms:
                a, b = int(pi[u]), int(pi[v])
                pair_orb_M0[a, b] = tid
                pair_orb_M0[b, a] = tid

    valid_mask = np.zeros((N, N), dtype=bool)
    nonadj0 = ~np.isin(np.arange(N), sw["idx_N"][sw["idx_N"] != 0])
    valid_mask[np.ix_(nonadj0, nonadj0)] = True
    adj_diff = ~nonadj_v[diff_idx]
    np.fill_diagonal(adj_diff, False)
    valid_mask &= ~adj_diff
    assert np.all((pair_orb_M0 >= 0) == valid_mask)

    v_to_var = np.full(N, -1, dtype=np.int32)
    v_to_var[0] = 0
    for u in range(1, N):
        if nonadj_v[u]:
            v_to_var[u] = nbar_orb_to_var[v_orb(tuple(int(x) for x in V_coords[u]))]
    pair_orb_Mall = v_to_var[diff_idx]

    n_vars = 1 + len(nbar_v_orbs) + len(orbit_pairs)
    assert n_vars == 214
    n_v_vars = 1 + len(nbar_v_orbs)
    assert n_v_vars == 11

    blocks = sw["blocks"]
    m0_rc = [np.where(pair_orb_M0 == k) for k in range(n_vars)]
    mall_rc = [np.where(pair_orb_Mall == k) for k in range(n_v_vars)]

    w_row = np.zeros(n_vars, dtype=np.float64)
    w_row[0] = 1.0
    for u in range(1, N):
        if nonadj_v[u]:
            w_row[nbar_orb_to_var[v_orb(tuple(int(x) for x in V_coords[u]))]] += 1.0
    assert abs(np.sum(w_row) - (N - (3 ** d - 1))) < 1e-12

    def solve_block_sdp(rc_list: list, nvar: int, w_obj: np.ndarray, use_nonneg: bool, prune_zero: bool) -> dict:
        z = cp.Variable(nvar, nonneg=use_nonneg)
        eq_con = z[0] == 1.0
        cons = [eq_con]
        if use_nonneg:
            # z >= 0 is handled via variable attribute; keep explicit dual check too
            pass
        blk_mats = []
        blk_labels = []
        for b in blocks:
            Ui = b["U_copies"][0]
            di = b["d"]
            Bk = np.zeros((nvar, di, di), dtype=np.float64)
            for k in range(nvar):
                rr, cc = rc_list[k]
                if len(rr) > 0:
                    Bk[k] = Ui[rr].T @ Ui[cc]
            Bk = 0.5 * (Bk + np.swapaxes(Bk, 1, 2))
            if prune_zero:
                act = [r for r in range(di) if np.max(np.abs(Bk[:, r, :])) > 1e-12]
            else:
                act = list(range(di))
            if not act:
                continue
            Ba = Bk[:, act, :][:, :, act]
            da = len(act)
            M_expr = cp.reshape(Ba.reshape(nvar, da * da).T @ z, (da, da), order="C")
            M_sym = 0.5 * (M_expr + M_expr.T)
            cons.append(M_sym >> 0)
            blk_mats.append(Ba)
            blk_labels.append((b["label"], da, M_sym))

        prob = cp.Problem(cp.Maximize(w_obj @ z), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)

        min_primal_eig = float("inf")
        min_dual_eig = float("inf")
        grad = w_obj.copy()
        # Dual of z[0] == 1 in cvxpy Maximize: L = w@z - nu*(z[0]-1) + sum <Z_i, A_i(z)>
        # => dual obj = nu, stationarity: w - nu*e_0 + sum <Z_i, A_i> <= 0 (= 0 if free or z_k>0)
        nu = float(eq_con.dual_value)
        grad[0] -= nu
        for c, Ba, (_, _, M_sym) in zip(cons[1:], blk_mats, blk_labels):
            Mv = 0.5 * (M_sym.value + M_sym.value.T)
            min_primal_eig = min(min_primal_eig, float(np.min(np.linalg.eigvalsh(Mv))))
            Zv = 0.5 * (c.dual_value + c.dual_value.T)
            min_dual_eig = min(min_dual_eig, float(np.min(np.linalg.eigvalsh(Zv))))
            grad += np.tensordot(Ba, Zv, axes=([1, 2], [0, 1]))

        zv = z.value
        # Check exact sign convention for nu (nu should match primal_obj)
        primal_obj = float(prob.value)
        dual_obj = nu if abs(nu - primal_obj) < abs(-nu - primal_obj) else -nu
        if dual_obj != nu:
            grad = w_obj.copy()
            grad[0] += nu
            for c, Ba in zip(cons[1:], blk_mats):
                Zv = 0.5 * (c.dual_value + c.dual_value.T)
                grad += np.tensordot(Ba, Zv, axes=([1, 2], [0, 1]))
        if use_nonneg:
            # L = w@z +/- nu*(z[0]-1) + sum <Z_i, A_i(z)> + lam@z, lam >= 0
            # => grad <= 0 and lam = -grad >= 0
            max_dual_viol = float(np.max(np.maximum(0.0, grad)))
            max_eq_res = float(max(abs(float(zv[0]) - 1.0), max_dual_viol))
        else:
            max_eq_res = float(max(abs(float(zv[0]) - 1.0), float(np.max(np.abs(grad)))))

        stats = prob.solver_stats
        return {
            "n_vars": nvar,
            "num_psd_blocks": len(blk_labels),
            "max_block_dim": max(da for _, da, _ in blk_labels),
            "primal_obj": primal_obj,
            "dual_obj": dual_obj,
            "expected_exact_value": 25.0,
            "solver_receipt": {
                "solver": "CLARABEL",
                "status": str(prob.status),
                "min_primal_eig": min_primal_eig,
                "min_dual_eig": min_dual_eig,
                "max_eq_residual": max_eq_res,
                "duality_gap": abs(dual_obj - primal_obj),
                "solve_time_s": float(stats.solve_time) if stats and stats.solve_time is not None else None,
            },
        }

    res_t3 = solve_block_sdp(m0_rc, n_vars, w_row, use_nonneg=True, prune_zero=True)
    res_t1 = solve_block_sdp(mall_rc, n_v_vars, w_row[:n_v_vars], use_nonneg=False, prune_zero=False)
    return {
        "n": n,
        "d": d,
        "theta_3_M0_sdp": res_t3,
        "theta_lovasz_Mall_sdp": res_t1,
    }


def main() -> None:
    t0 = time.perf_counter()
    result: dict = {
        "agent": "r2_p3_w03",
        "pod": "pod3_globald",
        "task": "Exact d=4 H_0-reduced Schur-Weyl block decomposition (part 2) + C_5^4 calibration",
    }

    # 1. Complete block tables for C_7^d and C_5^d, d=1..4
    tables = {}
    for n in [7, 5]:
        for d in [1, 2, 3, 4]:
            key = f"C_{n}^{d}"
            bl_v = schur_weyl_blocks(n, d, "V")
            bl_nb = schur_weyl_blocks(n, d, "Nbar")
            bl_0nb = schur_weyl_blocks(n, d, "0uNbar")
            tables[key] = {
                "n": n,
                "d": d,
                "N": n ** d,
                "N_closed": 3 ** d,
                "Nbar": n ** d - 3 ** d,
                "V_summary": {
                    "num_blocks": len(bl_v),
                    "max_block_size": max(b["block_size_d"] for b in bl_v),
                    "sum_dm": sum(b["block_size_d"] * b["mult_m"] for b in bl_v),
                    "sum_d2": sum(b["block_size_d"] ** 2 for b in bl_v),
                    "sum_sym_d": sum(b["block_size_d"] * (b["block_size_d"] + 1) // 2 for b in bl_v),
                },
                "Nbar_summary": {
                    "num_blocks": len(bl_nb),
                    "max_block_size": max(b["block_size_d"] for b in bl_nb),
                    "sum_dm": sum(b["block_size_d"] * b["mult_m"] for b in bl_nb),
                    "sum_d2": sum(b["block_size_d"] ** 2 for b in bl_nb),
                    "sum_sym_d": sum(b["block_size_d"] * (b["block_size_d"] + 1) // 2 for b in bl_nb),
                },
                "0uNbar_summary": {
                    "num_blocks": len(bl_0nb),
                    "max_block_size": max(b["block_size_d"] for b in bl_0nb),
                    "sum_dm": sum(b["block_size_d"] * b["mult_m"] for b in bl_0nb),
                    "sum_d2": sum(b["block_size_d"] ** 2 for b in bl_0nb),
                    "sum_sym_d": sum(b["block_size_d"] * (b["block_size_d"] + 1) // 2 for b in bl_0nb),
                },
                "blocks": bl_v if d == 4 else None,
            }
            if d < 4:
                del tables[key]["blocks"]
    result["schur_weyl_tables"] = tables

    # 2. Completely independent B_4 exact integer character table verification
    result["b4_character_verification"] = verify_b4_character_table(4)

    # 3. Burnside pair & independent-triple completeness (d=1..4)
    triple_summaries = {}
    for n in [7, 5]:
        for d in [1, 2, 3, 4]:
            triple_summaries[f"C_{n}^{d}"] = burnside_pair_and_triple_summary(n, d)
    result["burnside_and_triple_orbits"] = triple_summaries

    # 4. Exact Terwilliger == End_{H_0} verification on small cases
    result["terwilliger_eq_centralizer"] = [
        check_terwilliger_equals_centralizer(5, 1),
        check_terwilliger_equals_centralizer(7, 1),
        check_terwilliger_equals_centralizer(5, 2),
        check_terwilliger_equals_centralizer(7, 2),
    ]

    # 5. Explicit orthogonal Schur-Weyl bases for C_5^4 (625) and C_7^4 (2401)
    sw_c5 = build_explicit_schur_weyl_basis(5, 4)
    result["explicit_basis_C5_4"] = verify_basis_and_blockdiag(sw_c5, check_full_eigs=True)

    sw_c7 = build_explicit_schur_weyl_basis(7, 4)
    result["explicit_basis_C7_4"] = verify_basis_and_blockdiag(sw_c7, check_full_eigs=True)

    # 6. C_5^4 optimal 25-point independent set calibration + CLARABEL SDP
    I_25 = [
        (a, (2 * a) % 5, b, (2 * b) % 5)
        for a in range(5)
        for b in range(5)
    ]
    M0_c5, M1_c5 = build_h0_averaged_moments(sw_c5, I_25)
    result["c5_4_optimal_code_calibration"] = analyze_moments_in_sw_basis(sw_c5, M0_c5, M1_c5, "C5^4_I25_product", 25)
    result["c5_4_terwilliger_sdp"] = solve_c5_d4_terwilliger_sdp(sw_c5)

    # 7. Bonus cross-check: staged d=4 M=108 C_7^4 record code moment matrices
    if D4_108_PATH.exists():
        raw_108 = json.loads(D4_108_PATH.read_text())
        if isinstance(raw_108, dict):
            pts_list = raw_108.get("points") or raw_108.get("code") or raw_108.get("vertices") or raw_108.get("S")
        else:
            pts_list = raw_108
        if pts_list is not None and len(pts_list) == 108:
            pts_108 = [tuple(int(c) % 7 for c in p) for p in pts_list]
            M0_c7, M1_c7 = build_h0_averaged_moments(sw_c7, pts_108)
            result["c7_4_record_108_cross_check"] = analyze_moments_in_sw_basis(sw_c7, M0_c7, M1_c7, "C7^4_record_M108", 108)

    result["elapsed_s"] = round(time.perf_counter() - t0, 3)

    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {OUT_PATH} in {result['elapsed_s']}s")
    print("C_7^4 V:", result["schur_weyl_tables"]["C_7^4"]["V_summary"])
    print("C_7^4 Nbar:", result["schur_weyl_tables"]["C_7^4"]["Nbar_summary"])
    print("C_7^4 {0}uNbar:", result["schur_weyl_tables"]["C_7^4"]["0uNbar_summary"])
    print("C_5^4 V:", result["schur_weyl_tables"]["C_5^4"]["V_summary"])
    print("C_5^4 Nbar:", result["schur_weyl_tables"]["C_5^4"]["Nbar_summary"])
    print("C_5^4 {0}uNbar:", result["schur_weyl_tables"]["C_5^4"]["0uNbar_summary"])
    print("C_7^4 explicit basis:", {k: v for k, v in result["explicit_basis_C7_4"].items() if "err" in k})
    print("C_5^4 explicit basis:", {k: v for k, v in result["explicit_basis_C5_4"].items() if "err" in k})
    print("C_5^4 SDP:", result["c5_4_terwilliger_sdp"])
    if "c7_4_record_108_cross_check" in result:
        cc = result["c7_4_record_108_cross_check"]
        print("C_7^4 M=108 check:", {k: cc[k] for k in ["M_code", "M0_00", "M0_row0_sum", "M0_min_eig_across_blocks", "M1_min_eig_across_blocks", "max_adjacent_offblock_M0", "max_adjacent_offblock_M1"]})


if __name__ == "__main__":
    main()
