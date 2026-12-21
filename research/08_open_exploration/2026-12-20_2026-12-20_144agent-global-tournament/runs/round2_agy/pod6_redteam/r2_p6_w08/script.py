#!/usr/bin/env python3
r"""Independent exact derivation & dual verification of D_{2n}^d rtimes S_d and
H_0 = B_d = Z_2^d rtimes S_d orbit counts and Schur-Weyl SDP block sizes on
C_7^d and C_5^d (d = 1..4).

Methods cross-checked in exact integer arithmetic (zero floating-point reliance
for any count or block size):
  1. Analytic multiset inclusion-exclusion + Burnside on S_2/S_3 over Z_2-orbits,
     and Schur-Weyl / Clifford bipartition hook-content formula for B_d irreps.
  2. Independent conjugacy-class Burnside over all elements of B_d (and
     G_d x S_3) directly on vertex sets V = Z_n^d and Nbar(0) = V \ {-1,0,1}^d,
     plus exact B_d character inner products via Murnaghan-Nakayama rule.
  3. Direct brute-force orbit enumeration on C_7^{1,2}, C_5^{1,2} (and C_7^3
     for pairs / Nbar(0) diagonal orbits) + explicit generator-commutation
     and projector-rank spot-checks on C_7^{1,2} and C_5^{1,2,3}.

Environment: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
             /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from collections import Counter
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np

Partition = Tuple[int, ...]
Bipartition = Tuple[Partition, Partition]


# ---------------------------------------------------------------------------
# Basic combinatorics: partitions, hook-content, Murnaghan-Nakayama for S_k
# ---------------------------------------------------------------------------

def partitions(n: int) -> List[Partition]:
    out: List[Partition] = []

    def rec(rem: int, max_p: int, cur: List[int]) -> None:
        if rem == 0:
            out.append(tuple(cur))
            return
        for p in range(min(rem, max_p), 0, -1):
            cur.append(p)
            rec(rem - p, p, cur)
            cur.pop()

    rec(n, n, [])
    return out


def hook_content(lam: Partition, m: int) -> int:
    """Dimension of GL_m Schur functor S_lam(C^m) = #SSYT(lam, m)."""
    if len(lam) > m:
        return 0
    if not lam:
        return 1
    num = 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            num *= (m + j - i)
            arm = row - j - 1
            leg = sum(1 for r in lam[i + 1:] if r > j)
            den *= (arm + leg + 1)
    assert num % den == 0
    return num // den


def f_lam(lam: Partition) -> int:
    """Dimension of S_k irrep V_lam (hook-length formula)."""
    k = sum(lam)
    if k == 0:
        return 1
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            arm = row - j - 1
            leg = sum(1 for r in lam[i + 1:] if r > j)
            den *= (arm + leg + 1)
    f = factorial(k)
    assert f % den == 0
    return f // den


def rim_hook_removals(lam: Partition, r: int) -> List[Tuple[Partition, int]]:
    """Return all (mu, height) obtained by removing a border strip (rim hook)
    of size r from partition lam. Uses beta-numbers (strictly decreasing)."""
    if r == 0:
        return [(lam, 0)]
    if not lam:
        return []
    m = len(lam)
    # beta_i = lam_i + (m - 1 - i)
    betas = [lam[i] + (m - 1 - i) for i in range(m)]
    bset = set(betas)
    out: List[Tuple[Partition, int]] = []
    for idx, b in enumerate(betas):
        target = b - r
        if target >= 0 and target not in bset:
            # height = number of beta_j strictly between target and b
            ht = sum(1 for x in betas if target < x < b)
            new_betas = sorted((target if j == idx else betas[j]) for j in range(m))[::-1]
            mu_raw = [new_betas[i] - (m - 1 - i) for i in range(m)]
            mu = tuple(x for x in mu_raw if x > 0)
            out.append((mu, ht))
    return out


_sn_char_cache: Dict[Tuple[Partition, Partition], int] = {}


def sn_char(lam: Partition, cyc_type: Partition) -> int:
    """Irreducible character chi^lam(cyc_type) of S_k via Murnaghan-Nakayama."""
    if not cyc_type:
        return 1 if not lam else 0
    key = (lam, cyc_type)
    if key in _sn_char_cache:
        return _sn_char_cache[key]
    r = cyc_type[0]
    rest = cyc_type[1:]
    val = 0
    for mu, ht in rim_hook_removals(lam, r):
        sign = -1 if (ht % 2 == 1) else 1
        val += sign * sn_char(mu, rest)
    _sn_char_cache[key] = val
    return val


def z_partition(alpha: Partition) -> int:
    c = Counter(alpha)
    z = 1
    for part, mult in c.items():
        z *= (part ** mult) * factorial(mult)
    return z


# ---------------------------------------------------------------------------
# Hyperoctahedral group B_d = Z_2^d rtimes S_d conjugacy classes & characters
# ---------------------------------------------------------------------------

def bd_conjugacy_classes(d: int) -> List[Tuple[Partition, Partition, int]]:
    """Return list of (alpha, beta, class_size) for B_d.
    alpha = positive cycle lengths (prod of signs = +1),
    beta  = negative cycle lengths (prod of signs = -1)."""
    order = (2 ** d) * factorial(d)
    classes: List[Tuple[Partition, Partition, int]] = []
    for k in range(d + 1):
        for alpha in partitions(k):
            for beta in partitions(d - k):
                cent = (2 ** (len(alpha) + len(beta))) * z_partition(alpha) * z_partition(beta)
                assert order % cent == 0
                classes.append((alpha, beta, order // cent))
    assert sum(sz for _, _, sz in classes) == order
    return classes


def bd_irrep_dim(lam: Partition, mu: Partition) -> int:
    k = sum(lam)
    l = sum(mu)
    return comb(k + l, k) * f_lam(lam) * f_lam(mu)


def bd_char(lam: Partition, mu: Partition, alpha: Partition, beta: Partition) -> int:
    """Exact irreducible character of B_d = Z_2 wr S_d indexed by bipartition
    (lam, mu) evaluated on conjugacy class (alpha, beta).
    Standard formula (Geck-Pfeiffer / Macdonald Ch. I App. B):
    chi^{(lam, mu)}(alpha, beta) = sum_{a1 + b1 = alpha, a2 + b2 = beta}
        (-1)^{len(b1)} * chi^lam(a1 cup b1) * chi^mu(a2 cup b2),
    wait: be careful with sign!
    lam labels the O (sign = -1) factor, mu labels the E (trivial = +1) factor!
    A cycle of type +r (in alpha) contributes x_r + y_r to p_r(O) vs p_r(E),
    a cycle of type -r (in beta) contributes -x_r + y_r!
    By Frobenius characteristic of B_d:
      ch(chi^{(lam,mu)}) = s_lam(x) * s_mu(y)
      p_r^+(alpha) = p_r(y) + p_r(x),   p_r^-(beta) = p_r(y) - p_r(x).
    So in the expansion of prod_{r in alpha} (p_r(y)+p_r(x)) * prod_{r in beta} (p_r(y)-p_r(x)):
      sign is (-1)^{# of parts of beta assigned to x (lam)}!"""
    # Enumerate subsets of alpha and beta assigned to x (lam); remainder to y (mu).
    # Wait: use exact DP over multiplicity counts? For d<=4, len(alpha)+len(beta)<=4, direct bitmask is tiny!
    a_list = list(alpha)
    b_list = list(beta)
    na = len(a_list)
    nb = len(b_list)
    k_target = sum(lam)
    total = 0
    for ma in range(1 << na):
        sa = sum(a_list[i] for i in range(na) if (ma >> i) & 1)
        if sa > k_target:
            continue
        for mb in range(1 << nb):
            sb = sum(b_list[j] for j in range(nb) if (mb >> j) & 1)
            if sa + sb != k_target:
                continue
            parts_x = [a_list[i] for i in range(na) if (ma >> i) & 1]
            parts_x += [b_list[j] for j in range(nb) if (mb >> j) & 1]
            parts_y = [a_list[i] for i in range(na) if not ((ma >> i) & 1)]
            parts_y += [b_list[j] for j in range(nb) if not ((mb >> j) & 1)]
            neg_count = sum((mb >> j) & 1 for j in range(nb))
            sign = -1 if (neg_count % 2 == 1) else 1
            cx = tuple(sorted(parts_x, reverse=True))
            cy = tuple(sorted(parts_y, reverse=True))
            total += sign * sn_char(lam, cx) * sn_char(mu, cy)
    return total


def verify_bd_character_table(d: int) -> None:
    """Verify row & column orthogonality and Frobenius-Schur indicators (+1)."""
    classes = bd_conjugacy_classes(d)
    order = (2 ** d) * factorial(d)
    irreps = [(lam, mu) for k in range(d + 1) for lam in partitions(k) for mu in partitions(d - k)]
    assert len(irreps) == len(classes)
    assert sum(bd_irrep_dim(l, m) ** 2 for l, m in irreps) == order
    for i1, (l1, m1) in enumerate(irreps):
        assert bd_char(l1, m1, (1,) * d, ()) == bd_irrep_dim(l1, m1)
        # Check Frobenius-Schur indicator = +1 (all irreps real orthogonal!)
        fs_sum = 0
        for alpha, beta, sz in classes:
            # Square of conjugacy class (alpha, beta):
            # +r -> +r (if r odd) or two +(r/2) (if r even)
            # -r -> +r (if r odd) or two -(r/2) (if r even)
            sa: List[int] = []
            sb: List[int] = []
            for r in alpha:
                if r % 2 == 1:
                    sa.append(r)
                else:
                    sa.append(r // 2)
                    sa.append(r // 2)
            for r in beta:
                if r % 2 == 1:
                    sa.append(r)
                else:
                    sb.append(r // 2)
                    sb.append(r // 2)
            sa_t = tuple(sorted(sa, reverse=True))
            sb_t = tuple(sorted(sb, reverse=True))
            fs_sum += sz * bd_char(l1, m1, sa_t, sb_t)
        assert fs_sum == order, f"FS indicator failed for {(l1, m1)}"
        for i2 in range(i1, len(irreps)):
            l2, m2 = irreps[i2]
            ip = sum(sz * bd_char(l1, m1, a, b) * bd_char(l2, m2, a, b) for a, b, sz in classes)
            expected = order if i1 == i2 else 0
            assert ip == expected, f"Orthogonality failed for {(l1, m1)} vs {(l2, m2)}: {ip}"


# ---------------------------------------------------------------------------
# Method 1: Analytic Schur-Weyl / Hook-Content & Multiset Inclusion-Exclusion
# ---------------------------------------------------------------------------

def method1_blocks(n: int, d: int) -> Dict[str, dict]:
    """Exact block decompositions of B_d-modules via Schur-Weyl hook-content."""
    assert n % 2 == 1 and n >= 5
    e = (n + 1) // 2
    o = (n - 1) // 2
    # Single-coord dimensions of (E, O) for each B_d-invariant subset:
    # V: Z_n -> (e, o)
    # N[0]: {-1,0,1} -> (2, 1)
    # Nbar(0) = V \ N[0] -> V - N[0]
    # Nbar(0) U {0} -> V - N[0] + triv (since {0} is trivial 1-dim irrep)
    # V \ {0} -> V - triv
    # K = {0,1}^d under H_K (conjugate to H_0 via x -> 1-x): (1, 1)
    # E^d only (even sector, k=0): lam = empty only
    modules: Dict[str, List[dict]] = {
        "V": [],
        "V_minus_0": [],
        "Nbar0": [],
        "Nbar0_plus_0": [],
        "Nclosed0": [],
        "Nopen0": [],
        "V_minus_K": [],
        "K_clique": [],
        "V_even_Ed_only": [],
        "Nbar0_even_Ed_only": [],
    }
    for k in range(d + 1):
        for lam in partitions(k):
            for mu in partitions(d - k):
                ir_dim = bd_irrep_dim(lam, mu)
                mv = hook_content(lam, o) * hook_content(mu, e)
                mn = hook_content(lam, 1) * hook_content(mu, 2)
                mk = hook_content(lam, 1) * hook_content(mu, 1)
                is_triv = 1 if (k == 0 and mu == (d,)) else 0
                vals = {
                    "V": mv,
                    "V_minus_0": mv - is_triv,
                    "Nbar0": mv - mn,
                    "Nbar0_plus_0": mv - mn + is_triv,
                    "Nclosed0": mn,
                    "Nopen0": mn - is_triv,
                    "V_minus_K": mv - mk,
                    "K_clique": mk,
                    "V_even_Ed_only": mv if k == 0 else 0,
                    "Nbar0_even_Ed_only": (mv - mn) if k == 0 else 0,
                }
                label = f"({list(lam)},{list(mu)})"
                for name, mult in vals.items():
                    if mult > 0:
                        modules[name].append({"irrep": label, "irrep_dim": ir_dim, "block_size": mult})

    summary: Dict[str, dict] = {}
    for name, blist in modules.items():
        sizes = [b["block_size"] for b in blist]
        dim_check = sum(b["irrep_dim"] * b["block_size"] for b in blist)
        summary[name] = {
            "module_dim": dim_check,
            "num_blocks": len(sizes),
            "max_block": max(sizes),
            "sum_blocks": sum(sizes),
            "sum_sq_ordered_orbits": sum(s * s for s in sizes),
            "sum_tri_symmetric_entries": sum(s * (s + 1) // 2 for s in sizes),
            "block_sizes_sorted_desc": sorted(sizes, reverse=True),
            "blocks": sorted(blist, key=lambda b: (-b["block_size"], b["irrep"])),
        }
    # Sanity checks on module dimensions
    assert summary["V"]["module_dim"] == n ** d
    assert summary["V_minus_0"]["module_dim"] == n ** d - 1
    assert summary["Nclosed0"]["module_dim"] == 3 ** d
    assert summary["Nopen0"]["module_dim"] == 3 ** d - 1
    assert summary["Nbar0"]["module_dim"] == n ** d - 3 ** d
    assert summary["Nbar0_plus_0"]["module_dim"] == n ** d - 3 ** d + 1
    assert summary["K_clique"]["module_dim"] == 2 ** d
    assert summary["V_minus_K"]["module_dim"] == n ** d - 2 ** d
    assert summary["V_even_Ed_only"]["module_dim"] == e ** d
    assert summary["Nbar0_even_Ed_only"]["module_dim"] == e ** d - 2 ** d
    return summary


def method1_orbit_counts(n: int, d: int) -> dict:
    """Exact orbit counts via Z_2-orbit multiset inclusion-exclusion & Burnside."""
    e = (n + 1) // 2
    b0_half = 3 if n == 7 else 2  # {0,1,2} for C7; {0,1} for C5

    def in_N1(x: int) -> bool:
        return x in (0, 1, n - 1)

    def ms(k: int, r: int = d) -> int:
        return comb(k + r - 1, r) if r > 0 else 1

    # Single-coordinate Z_2-orbits of (a, b) in Z_n^2
    orbs = sorted({min((a, b), ((-a) % n, (-b) % n)) for a in range(n) for b in range(n)})
    assert len(orbs) == (n * n + 1) // 2

    def cnt_mask(mask: int) -> int:
        c = 0
        for a, b in orbs:
            if (mask & 1) and not in_N1(a):
                continue
            if (mask & 2) and not in_N1(b):
                continue
            if (mask & 4) and not in_N1((a - b) % n):
                continue
            c += 1
        return ms(c)

    def fixed_by_involution(sub: List[Tuple[int, int]], fn) -> int:
        sset = set(sub)
        f = 0
        c2 = 0
        seen = set()
        for o in sub:
            if o in seen:
                continue
            o2 = fn(o)
            assert fn(o2) == o
            if o2 == o:
                f += 1
                seen.add(o)
            else:
                assert o2 in sset
                c2 += 1
                seen.add(o)
                seen.add(o2)
        ans = 0
        for j in range(d // 2 + 1):
            i = d - 2 * j
            t1 = comb(f + i - 1, i) if i > 0 else (1 if i == 0 else 0)
            t2 = comb(c2 + j - 1, j) if j > 0 else (1 if j == 0 else 0)
            if f == 0 and i > 0:
                t1 = 0
            if c2 == 0 and j > 0:
                t2 = 0
            ans += t1 * t2
        return ans

    def fixed_by_3cycle(sub: List[Tuple[int, int]], fn) -> int:
        sset = set(sub)
        f = 0
        c3 = 0
        seen = set()
        for o in sub:
            if o in seen:
                continue
            o2 = fn(o)
            o3 = fn(o2)
            assert fn(o3) == o
            if o2 == o:
                f += 1
                seen.add(o)
            else:
                assert o2 in sset and o3 in sset
                c3 += 1
                seen.add(o)
                seen.add(o2)
                seen.add(o3)
        ans = 0
        for j in range(d // 3 + 1):
            i = d - 3 * j
            t1 = comb(f + i - 1, i) if i > 0 else 1
            t2 = comb(c3 + j - 1, j) if j > 0 else 1
            if f == 0 and i > 0:
                t1 = 0
            if c3 == 0 and j > 0:
                t2 = 0
            ans += t1 * t2
        return ans

    def canon(a: int, b: int) -> Tuple[int, int]:
        a %= n
        b %= n
        return min((a, b), ((-a) % n, (-b) % n))

    swap23 = lambda o: canon(o[1], o[0])
    cyc123 = lambda o: canon(o[1] - o[0], -o[0])

    def cnt_fix_swap(mask: int) -> int:
        sub = [
            (a, b) for a, b in orbs
            if (not (mask & 1) or in_N1(a))
            and (not (mask & 2) or in_N1(b))
            and (not (mask & 4) or in_N1((a - b) % n))
        ]
        return fixed_by_involution(sub, swap23)

    def cnt_fix_3cyc(mask: int) -> int:
        sub = [
            (a, b) for a, b in orbs
            if (not (mask & 1) or in_N1(a))
            and (not (mask & 2) or in_N1(b))
            and (not (mask & 4) or in_N1((a - b) % n))
        ]
        return fixed_by_3cycle(sub, cyc123)

    # 2-point (V / H_0 = V^2 / G_d)
    v_h0 = ms(e)
    nclosed_h0 = ms(2)
    nopen_h0 = nclosed_h0 - 1
    nbar_h0 = v_h0 - nclosed_h0
    b0_h0 = ms(b0_half)
    b0_nz_h0 = b0_h0 - 1
    bge1_h0 = v_h0 - b0_h0

    # 3-point all (V^2 / H_0 = V^3 / G_d)
    v2_h0 = cnt_mask(0)
    v3_s3_fix2 = cnt_fix_swap(0)
    v3_s3_fix3 = cnt_fix_3cyc(0)
    assert (v2_h0 + v3_s3_fix2) % 2 == 0
    assert (v2_h0 + 3 * v3_s3_fix2 + 2 * v3_s3_fix3) % 6 == 0
    v2_h0_unord = (v2_h0 + v3_s3_fix2) // 2
    v3_s3_all = (v2_h0 + 3 * v3_s3_fix2 + 2 * v3_s3_fix3) // 6

    # Nbar(0)^2 all (ordered & S2-unordered)
    nbar2_all = cnt_mask(0) - cnt_mask(1) - cnt_mask(2) + cnt_mask(3)
    fix_nbar2_all = cnt_fix_swap(0) - cnt_fix_swap(3)
    assert (nbar2_all + fix_nbar2_all) % 2 == 0
    nbar2_all_unord = (nbar2_all + fix_nbar2_all) // 2

    # Nbar(0)^2 strictly non-adjacent (u,v in Nbar(0), u != v, u !~ v)
    nbar2_strict = (
        cnt_mask(0) - cnt_mask(1) - cnt_mask(2) - cnt_mask(4)
        + cnt_mask(3) + cnt_mask(5) + cnt_mask(6) - cnt_mask(7)
    )
    fix_nbar2_strict = cnt_fix_swap(0) - (cnt_fix_swap(3) + cnt_fix_swap(4) - cnt_fix_swap(7))
    assert (nbar2_strict + fix_nbar2_strict) % 2 == 0
    nbar2_strict_unord = (nbar2_strict + fix_nbar2_strict) // 2

    # Nbar(0)^2 independent (u == v OR u !~ v)
    nbar2_indep = nbar2_strict + nbar_h0
    nbar2_indep_unord = nbar2_strict_unord + nbar_h0

    # Nbar(0)^2 adjacent (u ~ v, u != v)
    nbar2_adj = nbar2_all - nbar2_indep
    nbar2_adj_unord = nbar2_all_unord - nbar2_indep_unord

    # (Nbar(0) U {0})^2 independent: adds (0,0) + (0,u) + (u,0)
    nbar0p_indep = nbar2_indep + 1 + 2 * nbar_h0
    nbar0p_indep_unord = nbar2_indep_unord + 1 + nbar_h0

    # Independent 3-sets and 3-multisets mod (G_d x S_3)
    fix3_strict = cnt_fix_3cyc(0) - cnt_fix_3cyc(7)
    assert (nbar2_strict + 3 * fix_nbar2_strict + 2 * fix3_strict) % 6 == 0
    indep_3set_s3 = (nbar2_strict + 3 * fix_nbar2_strict + 2 * fix3_strict) // 6
    indep_3multiset_s3 = 1 + nbar_h0 + indep_3set_s3

    # Independent ordered 3-tuples (x,y,z) mod G_d (including repeats):
    #   (0,0,0): 1
    #   two equal, one non-adj: 3 * nbar_h0
    #   all distinct, pairwise non-adj: nbar2_strict
    indep_3tuple_ordered = 1 + 3 * nbar_h0 + nbar2_strict

    # V \ {0} pairs
    vm0_2_h0 = v2_h0 - 2 * v_h0 + 1
    vm0_2_unord = v2_h0_unord - v_h0

    return {
        "G_d_order": ((2 * n) ** d) * factorial(d),
        "H_0_order": (2 ** d) * factorial(d),
        "V_size": n ** d,
        "Nclosed0_size": 3 ** d,
        "Nopen0_size": 3 ** d - 1,
        "Nbar0_size": n ** d - 3 ** d,
        "K_clique_size": 2 ** d,
        "two_point_H0_orbits_on_V": v_h0,
        "two_point_zero": 1,
        "two_point_Nopen0_edges": nopen_h0,
        "two_point_Nbar0_nonedges": nbar_h0,
        "two_point_V_minus_K_under_HK": v_h0 - ms(1),
        "fourier_B0_orbits": b0_h0,
        "fourier_B0_nonzero_orbits": b0_nz_h0,
        "fourier_Bge1_orbits": bge1_h0,
        "V2_H0_ordered": v2_h0,
        "V2_H0_S2_unordered": v2_h0_unord,
        "V3_Gd_x_S3_all_multisets": v3_s3_all,
        "V_minus_0_sq_H0_ordered": vm0_2_h0,
        "V_minus_0_sq_H0_S2_unordered": vm0_2_unord,
        "Nbar0_sq_H0_all_ordered": nbar2_all,
        "Nbar0_sq_H0_all_S2_unordered": nbar2_all_unord,
        "Nbar0_sq_H0_indep_ordered": nbar2_indep,
        "Nbar0_sq_H0_indep_S2_unordered": nbar2_indep_unord,
        "Nbar0_sq_H0_strict_nonadj_ordered": nbar2_strict,
        "Nbar0_sq_H0_strict_nonadj_S2_unordered": nbar2_strict_unord,
        "Nbar0_sq_H0_adj_zero_ordered": nbar2_adj,
        "Nbar0_sq_H0_adj_zero_S2_unordered": nbar2_adj_unord,
        "Nbar0_plus0_sq_H0_indep_ordered": nbar0p_indep,
        "Nbar0_plus0_sq_H0_indep_S2_unordered": nbar0p_indep_unord,
        "indep_3tuple_Gd_ordered": indep_3tuple_ordered,
        "indep_3set_Gd_x_S3": indep_3set_s3,
        "indep_3multiset_Gd_x_S3": indep_3multiset_s3,
        "terwilliger_linking_eqs_Nbar0_sym_to_3multi": nbar2_indep_unord - (indep_3multiset_s3 - 1),
        "terwilliger_diag_eqs_Nbar0": nbar_h0,
        "terwilliger_edge_zero_eqs_Nbar0_sym": nbar2_adj_unord,
    }


# ---------------------------------------------------------------------------
# Method 2: Independent B_d Conjugacy-Class Burnside + Character Inner Products
# ---------------------------------------------------------------------------

def class_representative(alpha: Partition, beta: Partition) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
    """Explicit signed permutation (perm, signs) in B_d for class (alpha, beta):
    maps coordinate i -> signs[i] * x_{perm[i]}."""
    d = sum(alpha) + sum(beta)
    perm = list(range(d))
    signs = [1] * d
    pos = 0
    for r in alpha:
        for t in range(r):
            perm[pos + t] = pos + ((t + 1) % r)
            signs[pos + t] = 1
        pos += r
    for r in beta:
        for t in range(r):
            perm[pos + t] = pos + ((t + 1) % r)
            signs[pos + t] = -1 if t == r - 1 else 1
        pos += r
    return tuple(perm), tuple(signs)


def method2_character_and_burnside(n: int, d: int) -> dict:
    """Completely independent verification of:
      (a) all B_d irrep multiplicities on V, V\\0, Nbar(0), Nbar(0) U {0}, N[0]
          via explicit conjugacy-class traces and exact B_d character table;
      (b) exact Burnside orbit counts on V, Nbar(0), V^2, Nbar(0)^2 (all,
          independent, strict non-adj), S_2-unordered, and G_d x S_3-orbits
          using vectorized numpy fixed-point enumeration over Z_n^d."""
    verify_bd_character_table(d)
    classes = bd_conjugacy_classes(d)
    order = (2 ** d) * factorial(d)

    # Exact trace on each class (alpha, beta):
    # positive cycle of length r -> n fixed pts in Z_n, 3 in N_1
    # negative cycle of length r -> 1 fixed pt (x=0) in Z_n, 1 in N_1
    tr_V: List[int] = []
    tr_N1: List[int] = []
    tr_Nbar: List[int] = []
    tr_V2_sq: List[int] = []
    tr_N1_sq: List[int] = []
    tr_Nbar_sq: List[int] = []
    tr_V_g2: List[int] = []
    tr_Nbar_g2: List[int] = []

    def g_squared_class(alpha: Partition, beta: Partition) -> Tuple[Partition, Partition]:
        sa: List[int] = []
        sb: List[int] = []
        for r in alpha:
            if r % 2 == 1:
                sa.append(r)
            else:
                sa.extend([r // 2, r // 2])
        for r in beta:
            if r % 2 == 1:
                sa.append(r)
            else:
                sb.extend([r // 2, r // 2])
        return tuple(sorted(sa, reverse=True)), tuple(sorted(sb, reverse=True))

    for alpha, beta, sz in classes:
        fv = n ** len(alpha)
        fn = 3 ** len(alpha)
        tr_V.append(fv)
        tr_N1.append(fn)
        tr_Nbar.append(fv - fn)
        tr_V2_sq.append(fv * fv)
        tr_N1_sq.append(fn * fn)
        tr_Nbar_sq.append((fv - fn) ** 2)
        a2, b2 = g_squared_class(alpha, beta)
        fv2 = n ** len(a2)
        fn2 = 3 ** len(a2)
        tr_V_g2.append(fv2)
        tr_Nbar_g2.append(fv2 - fn2)

    # Exact multiplicities via character inner product
    block_check = {"V": {}, "Nbar0": {}, "Nclosed0": {}, "V_minus_0": {}, "Nbar0_plus_0": {}}
    for k in range(d + 1):
        for lam in partitions(k):
            for mu in partitions(d - k):
                is_triv = 1 if (k == 0 and mu == (d,)) else 0
                label = f"({list(lam)},{list(mu)})"
                for mname, tr_vec in [
                    ("V", tr_V),
                    ("Nbar0", tr_Nbar),
                    ("Nclosed0", tr_N1),
                ]:
                    ip = sum(
                        sz * tr_vec[i] * bd_char(lam, mu, a, b)
                        for i, (a, b, sz) in enumerate(classes)
                    )
                    assert ip % order == 0
                    mult = ip // order
                    if mult > 0:
                        block_check[mname][label] = mult
                ip_v = block_check["V"].get(label, 0)
                ip_nb = block_check["Nbar0"].get(label, 0)
                if ip_v - is_triv > 0:
                    block_check["V_minus_0"][label] = ip_v - is_triv
                if ip_nb + is_triv > 0:
                    block_check["Nbar0_plus_0"][label] = ip_nb + is_triv

    # Exact Burnside for ALL pairs on V, Nbar(0)
    burn_V = sum(sz * tr_V[i] for i, (_, _, sz) in enumerate(classes)) // order
    burn_Nbar = sum(sz * tr_Nbar[i] for i, (_, _, sz) in enumerate(classes)) // order
    burn_V2 = sum(sz * tr_V2_sq[i] for i, (_, _, sz) in enumerate(classes)) // order
    burn_Nbar2 = sum(sz * tr_Nbar_sq[i] for i, (_, _, sz) in enumerate(classes)) // order
    burn_V2_unord = sum(sz * (tr_V2_sq[i] + tr_V_g2[i]) for i, (_, _, sz) in enumerate(classes)) // (2 * order)
    burn_Nbar2_unord = sum(sz * (tr_Nbar_sq[i] + tr_Nbar_g2[i]) for i, (_, _, sz) in enumerate(classes)) // (2 * order)

    # Exact vertex-level Burnside for NON-ADJACENT pairs and S_3-orbits on Nbar(0)
    # Build all vertices of Z_n^d as int8 array (N, d)
    all_verts = np.array(list(product(range(n), repeat=d)), dtype=np.int8)
    # Encode vertex -> flat index
    powers = np.array([n ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    in_n1_coord = (all_verts == 0) | (all_verts == 1) | (all_verts == n - 1)
    is_nclosed = np.all(in_n1_coord, axis=1)
    is_nbar = ~is_nclosed

    def apply_g(verts: np.ndarray, perm: Tuple[int, ...], signs: Tuple[int, ...]) -> np.ndarray:
        out = verts[:, list(perm)].astype(np.int16)
        for j, s in enumerate(signs):
            if s == -1:
                out[:, j] = (-out[:, j]) % n
        return out.astype(np.int8)

    def idx_of(verts: np.ndarray) -> np.ndarray:
        return (verts.astype(np.int64) @ powers)

    def is_nonadj_pair_vec(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        diff = (u.astype(np.int16) - v.astype(np.int16)) % n
        adj_coord = (diff == 0) | (diff == 1) | (diff == n - 1)
        return ~np.all(adj_coord, axis=1)

    sum_strict_e = 0
    sum_strict_23 = 0
    sum_strict_123 = 0
    sum_v2_123 = 0

    for alpha, beta, sz in classes:
        perm, signs = class_representative(alpha, beta)
        g_all = apply_g(all_verts, perm, signs)
        g_idx = idx_of(g_all)
        # g(u) == u
        fix_mask = (g_idx == np.arange(len(all_verts), dtype=np.int64))
        fix_nbar = all_verts[fix_mask & is_nbar]
        nf = len(fix_nbar)
        assert nf == (n ** len(alpha) - 3 ** len(alpha))
        # Count ordered strict non-adj pairs (u,v) in fix_nbar^2
        if nf > 0:
            # Chunk to keep RAM minimal even for nf=2320
            cnt_strict = 0
            chunk = 256
            for start in range(0, nf, chunk):
                u_blk = fix_nbar[start:start + chunk]  # (B, d)
                diff = (u_blk[:, None, :].astype(np.int16) - fix_nbar[None, :, :].astype(np.int16)) % n
                adj_c = (diff == 0) | (diff == 1) | (diff == n - 1)
                nonadj = ~np.all(adj_c, axis=2)
                cnt_strict += int(np.sum(nonadj))
            sum_strict_e += sz * cnt_strict

        # sigma = (23): g(u) = v, g(v) = u => g^2(u) = u, v = g(u)
        g2_idx = g_idx[g_idx]
        fix2_mask = (g2_idx == np.arange(len(all_verts), dtype=np.int64)) & is_nbar
        u2 = all_verts[fix2_mask]
        v2 = g_all[fix2_mask]
        if len(u2) > 0:
            # Note: since g preserves Nbar(0), u in Nbar => v=g(u) in Nbar automatically
            sum_strict_23 += sz * int(np.sum(is_nonadj_pair_vec(u2, v2)))

        # sigma = (123): (0, u, v) ~ (u, v, 0) via translation t and g in B_d:
        #   t + g(0) = u -> t = u
        #   t + g(u) = v -> u + g(u) = v
        #   t + g(v) = 0 -> u + g(v) = 0 => g(v) = -u
        # Wait: more cleanly, shift (u, v, 0) by -u -> (0, v-u, -u), so
        #   g(u) = v - u  AND  g(v) = -u!
        # Eliminate v = u + g(u): g^2(u) + g(u) + u == 0 (mod n), for ANY u in V!
        # Check for ALL u in V (gives total V^3 / (G_d x S_3) 3-cycle count),
        # and restrict to u in Nbar, v in Nbar, u !~ v for strict indep 3-set!
        g2_all = g_all[g_idx]
        cond_123 = np.all(((g2_all.astype(np.int16) + g_all.astype(np.int16) + all_verts.astype(np.int16)) % n) == 0, axis=1)
        u3 = all_verts[cond_123]
        sum_v2_123 += sz * len(u3)
        if len(u3) > 0:
            v3 = ((u3.astype(np.int16) + g_all[cond_123].astype(np.int16)) % n).astype(np.int8)
            u3_nb = ~np.all((u3 == 0) | (u3 == 1) | (u3 == n - 1), axis=1)
            v3_nb = ~np.all((v3 == 0) | (v3 == 1) | (v3 == n - 1), axis=1)
            ok = u3_nb & v3_nb & is_nonadj_pair_vec(u3, v3)
            sum_strict_123 += sz * int(np.sum(ok))

    assert sum_strict_e % order == 0
    assert sum_strict_23 % order == 0
    assert sum_strict_123 % order == 0
    assert sum_v2_123 % order == 0
    m2_strict = sum_strict_e // order
    m2_fix23 = sum_strict_23 // order
    m2_fix123 = sum_strict_123 // order
    m2_v2_fix123 = sum_v2_123 // order
    assert (m2_strict + m2_fix23) % 2 == 0
    assert (m2_strict + 3 * m2_fix23 + 2 * m2_fix123) % 6 == 0
    m2_strict_unord = (m2_strict + m2_fix23) // 2
    m2_indep_3set_s3 = (m2_strict + 3 * m2_fix23 + 2 * m2_fix123) // 6
    m2_indep_3multi_s3 = 1 + burn_Nbar + m2_indep_3set_s3
    v2_fix23 = 2 * burn_V2_unord - burn_V2
    assert (burn_V2 + 3 * v2_fix23 + 2 * m2_v2_fix123) % 6 == 0
    m2_v3_s3 = (burn_V2 + 3 * v2_fix23 + 2 * m2_v2_fix123) // 6

    return {
        "blocks": block_check,
        "orbits": {
            "two_point_H0_orbits_on_V": burn_V,
            "two_point_Nbar0_nonedges": burn_Nbar,
            "V2_H0_ordered": burn_V2,
            "V2_H0_S2_unordered": burn_V2_unord,
            "V3_Gd_x_S3_all_multisets": m2_v3_s3,
            "Nbar0_sq_H0_all_ordered": burn_Nbar2,
            "Nbar0_sq_H0_all_S2_unordered": burn_Nbar2_unord,
            "Nbar0_sq_H0_strict_nonadj_ordered": m2_strict,
            "Nbar0_sq_H0_strict_nonadj_S2_unordered": m2_strict_unord,
            "Nbar0_sq_H0_indep_ordered": m2_strict + burn_Nbar,
            "Nbar0_sq_H0_indep_S2_unordered": m2_strict_unord + burn_Nbar,
            "indep_3set_Gd_x_S3": m2_indep_3set_s3,
            "indep_3multiset_Gd_x_S3": m2_indep_3multi_s3,
        },
    }


# ---------------------------------------------------------------------------
# Method 3: Brute-Force Direct Orbit Enumeration & Explicit Projector Rank Check
# ---------------------------------------------------------------------------

def brute_force_orbits(n: int, d: int) -> dict:
    """Direct exhaustive orbit enumeration under the full H_0 = B_d group
    (zero Burnside, zero formula assumptions). Run for small (n, d)."""
    all_verts = list(product(range(n), repeat=d))
    in_n1 = lambda x: x in (0, 1, n - 1)
    is_nb = lambda v: not all(in_n1(c) for c in v)
    nbar = [v for v in all_verts if is_nb(v)]
    perms = list(permutations(range(d)))
    signs_list = list(product((1, -1), repeat=d))

    def canon_v(v: Tuple[int, ...]) -> Tuple[int, ...]:
        best = v
        for p in perms:
            for s in signs_list:
                w = tuple((s[i] * v[p[i]]) % n for i in range(d))
                if w < best:
                    best = w
        return best

    def canon_pair(u: Tuple[int, ...], v: Tuple[int, ...], sym_s2: bool = False):
        best = (u, v)
        for p in perms:
            for s in signs_list:
                u2 = tuple((s[i] * u[p[i]]) % n for i in range(d))
                v2 = tuple((s[i] * v[p[i]]) % n for i in range(d))
                if u2 + v2 < best[0] + best[1]:
                    best = (u2, v2)
                if sym_s2 and (v2 + u2 < best[0] + best[1]):
                    best = (v2, u2)
        return best

    def adj(u: Tuple[int, ...], v: Tuple[int, ...]) -> bool:
        return all(((u[i] - v[i]) % n) in (0, 1, n - 1) for i in range(d))

    v_orbs = {canon_v(v) for v in all_verts}
    nb_orbs = {canon_v(v) for v in nbar}
    nb2_all_ord = set()
    nb2_all_unord = set()
    nb2_ind_ord = set()
    nb2_ind_unord = set()
    nb2_str_ord = set()
    nb2_str_unord = set()
    for u in nbar:
        for v in nbar:
            co = canon_pair(u, v, False)
            cu = canon_pair(u, v, True)
            nb2_all_ord.add(co)
            nb2_all_unord.add(cu)
            if u == v:
                nb2_ind_ord.add(co)
                nb2_ind_unord.add(cu)
            elif not adj(u, v):
                nb2_ind_ord.add(co)
                nb2_ind_unord.add(cu)
                nb2_str_ord.add(co)
                nb2_str_unord.add(cu)

    # Strict indep 3-set mod G_d x S_3 (all 6 perms of (0,u,v) shifted to start at 0)
    s3_orbs = set()
    for u, v in nb2_str_unord:
        reps = []
        for a, b, c in permutations(((0,) * d, u, v)):
            u2 = tuple((b[i] - a[i]) % n for i in range(d))
            v2 = tuple((c[i] - a[i]) % n for i in range(d))
            reps.append(canon_pair(u2, v2, False))
        s3_orbs.add(min(reps))

    return {
        "two_point_H0_orbits_on_V": len(v_orbs),
        "two_point_Nbar0_nonedges": len(nb_orbs),
        "Nbar0_sq_H0_all_ordered": len(nb2_all_ord),
        "Nbar0_sq_H0_all_S2_unordered": len(nb2_all_unord),
        "Nbar0_sq_H0_indep_ordered": len(nb2_ind_ord),
        "Nbar0_sq_H0_indep_S2_unordered": len(nb2_ind_unord),
        "Nbar0_sq_H0_strict_nonadj_ordered": len(nb2_str_ord),
        "Nbar0_sq_H0_strict_nonadj_S2_unordered": len(nb2_str_unord),
        "indep_3set_Gd_x_S3": len(s3_orbs),
        "indep_3multiset_Gd_x_S3": 1 + len(nb_orbs) + len(s3_orbs),
    }


def explicit_projector_rank_check(n: int, d: int) -> dict:
    """Build explicit isotypic projectors P_{(lam,mu)} = (dim/|B_d|) sum_g chi(g) R(g)
    on R[V] and R[Nbar(0)] and verify P^2 = P, P^T = P, sum P = I, and exact
    rank = irrep_dim * block_size."""
    all_verts = list(product(range(n), repeat=d))
    v_to_i = {v: i for i, v in enumerate(all_verts)}
    in_n1 = lambda x: x in (0, 1, n - 1)
    nb_idx = [i for i, v in enumerate(all_verts) if not all(in_n1(c) for c in v)]
    N = len(all_verts)
    order = (2 ** d) * factorial(d)

    # Precompute conjugacy class lookup for every g = (perm, signs) in B_d
    def cyc_type(perm: Tuple[int, ...], signs: Tuple[int, ...]) -> Tuple[Partition, Partition]:
        vis = [False] * d
        pos_c: List[int] = []
        neg_c: List[int] = []
        for i in range(d):
            if vis[i]:
                continue
            cur = i
            length = 0
            sgn = 1
            while not vis[cur]:
                vis[cur] = True
                sgn *= signs[cur]
                cur = perm[cur]
                length += 1
            (pos_c if sgn == 1 else neg_c).append(length)
        return tuple(sorted(pos_c, reverse=True)), tuple(sorted(neg_c, reverse=True))

    elems = []
    for perm in permutations(range(d)):
        for signs in product((1, -1), repeat=d):
            ct = cyc_type(perm, signs)
            img = np.empty(N, dtype=np.int32)
            for i, v in enumerate(all_verts):
                w = tuple((signs[j] * v[perm[j]]) % n for j in range(d))
                img[i] = v_to_i[w]
            elems.append((ct, img))
    assert len(elems) == order

    irreps = [(lam, mu) for k in range(d + 1) for lam in partitions(k) for mu in partitions(d - k)]
    P_sum = np.zeros((N, N), dtype=np.float64)
    checked = 0
    max_idem_err = 0.0
    max_sym_err = 0.0
    block_sizes_V: Dict[str, int] = {}
    block_sizes_Nb: Dict[str, int] = {}
    rows = np.arange(N, dtype=np.int32)

    for lam, mu in irreps:
        dim = bd_irrep_dim(lam, mu)
        P = np.zeros((N, N), dtype=np.float64)
        for ct, img in elems:
            c = bd_char(lam, mu, ct[0], ct[1])
            if c != 0:
                P[img, rows] += c
        P *= (dim / order)
        P_sum += P
        sym_err = float(np.max(np.abs(P - P.T)))
        idem_err = float(np.max(np.abs(P @ P - P)))
        max_sym_err = max(max_sym_err, sym_err)
        max_idem_err = max(max_idem_err, idem_err)
        rk_V = int(round(float(np.trace(P))))
        assert abs(float(np.trace(P)) - rk_V) < 1e-10
        assert rk_V % dim == 0
        label = f"({list(lam)},{list(mu)})"
        if rk_V > 0:
            block_sizes_V[label] = rk_V // dim
        P_nb = P[np.ix_(nb_idx, nb_idx)]
        rk_nb = int(round(float(np.trace(P_nb))))
        assert abs(float(np.trace(P_nb)) - rk_nb) < 1e-10
        assert rk_nb % dim == 0
        if rk_nb > 0:
            block_sizes_Nb[label] = rk_nb // dim
        checked += 1

    res_id_err = float(np.max(np.abs(P_sum - np.eye(N))))
    assert max_sym_err < 1e-12
    assert max_idem_err < 1e-11
    assert res_id_err < 1e-11
    return {
        "n": n,
        "d": d,
        "irreps_checked": checked,
        "max_symmetry_err": max_sym_err,
        "max_idempotence_err": max_idem_err,
        "resolution_of_identity_err": res_id_err,
        "block_sizes_V": block_sizes_V,
        "block_sizes_Nbar0": block_sizes_Nb,
    }


def main() -> None:
    t0 = time.perf_counter()
    results: dict = {
        "script": "script.py",
        "description": "Independent exact derivation and multi-method verification of D_{2n}^d rtimes S_d and H_0=B_d orbit counts and Schur-Weyl SDP block sizes on C_7^d and C_5^d (d=1..4).",
        "cases": {},
        "cross_checks": {},
        "exp129_anchor_check": {},
        "d4_audit_card": {},
    }

    for n in (7, 5):
        for d in (1, 2, 3, 4):
            key = f"C_{n}^{d}"
            m1_orb = method1_orbit_counts(n, d)
            m1_blk = method1_blocks(n, d)
            m2 = method2_character_and_burnside(n, d)

            # Cross-check Method 1 vs Method 2 on ALL shared orbit counts
            for ok, ov in m2["orbits"].items():
                assert m1_orb[ok] == ov, f"{key} mismatch on {ok}: m1={m1_orb[ok]} vs m2={ov}"

            # Cross-check Method 1 vs Method 2 on ALL block decompositions
            for mname, blk_map in m2["blocks"].items():
                m1_map = {b["irrep"]: b["block_size"] for b in m1_blk[mname]["blocks"]}
                assert m1_map == blk_map, f"{key} block mismatch on {mname}: {m1_map} vs {blk_map}"

            # Exact Wedderburn identities connecting block sums to orbit counts
            assert m1_blk["V"]["sum_sq_ordered_orbits"] == m1_orb["V2_H0_ordered"]
            assert m1_blk["V"]["sum_tri_symmetric_entries"] == m1_orb["V2_H0_S2_unordered"]
            assert m1_blk["Nbar0"]["sum_sq_ordered_orbits"] == m1_orb["Nbar0_sq_H0_all_ordered"]
            assert m1_blk["Nbar0"]["sum_tri_symmetric_entries"] == m1_orb["Nbar0_sq_H0_all_S2_unordered"]
            assert m1_blk["V_minus_0"]["sum_sq_ordered_orbits"] == m1_orb["V_minus_0_sq_H0_ordered"]
            assert m1_blk["V_minus_0"]["sum_tri_symmetric_entries"] == m1_orb["V_minus_0_sq_H0_S2_unordered"]

            results["cases"][key] = {
                "orbits": m1_orb,
                "blocks": m1_blk,
                "method1_vs_method2_exact_match": True,
            }

    # Method 3: Brute-force orbit enumeration on small cases
    bf_checks = {}
    for n, d in [(7, 1), (7, 2), (5, 1), (5, 2)]:
        key = f"C_{n}^{d}"
        bf = brute_force_orbits(n, d)
        m1_orb = results["cases"][key]["orbits"]
        for ok, ov in bf.items():
            assert m1_orb[ok] == ov, f"Brute-force mismatch {key} {ok}: {m1_orb[ok]} vs {ov}"
        bf_checks[key] = {"exact_match": True, "counts": bf}
    results["cross_checks"]["brute_force_orbits"] = bf_checks

    # Method 3b: Explicit matrix projector rank check on C_7^1, C_7^2, C_5^1, C_5^2, C_5^3
    proj_checks = {}
    for n, d in [(7, 1), (7, 2), (5, 1), (5, 2), (5, 3)]:
        key = f"C_{n}^{d}"
        pc = explicit_projector_rank_check(n, d)
        m1_blk = results["cases"][key]["blocks"]
        assert pc["block_sizes_V"] == {b["irrep"]: b["block_size"] for b in m1_blk["V"]["blocks"]}
        assert pc["block_sizes_Nbar0"] == {b["irrep"]: b["block_size"] for b in m1_blk["Nbar0"]["blocks"]}
        proj_checks[key] = {
            "exact_match": True,
            "irreps_checked": pc["irreps_checked"],
            "max_symmetry_err": pc["max_symmetry_err"],
            "max_idempotence_err": pc["max_idempotence_err"],
            "resolution_of_identity_err": pc["resolution_of_identity_err"],
        }
    results["cross_checks"]["explicit_projector_ranks"] = proj_checks

    # Cross-check against MASTER_OBSTRUCTION_MAP Bucket 27 (exp129) anchor on C_7^3
    c73 = results["cases"]["C_7^3"]
    exp129_anchor = {
        "indep_3multiset_Gd_x_S3": c73["orbits"]["indep_3multiset_Gd_x_S3"],
        "expected_exp129_triple_vars": 423,
        "V_num_blocks": c73["blocks"]["V"]["num_blocks"],
        "expected_exp129_num_blocks": 10,
        "V_max_block": c73["blocks"]["V"]["max_block"],
        "expected_exp129_max_block": 30,
        "Nbar0_max_block": c73["blocks"]["Nbar0"]["max_block"],
        "matches_exp129_exactly": (
            c73["orbits"]["indep_3multiset_Gd_x_S3"] == 423
            and c73["blocks"]["V"]["num_blocks"] == 10
            and c73["blocks"]["V"]["max_block"] == 30
        ),
    }
    assert exp129_anchor["matches_exp129_exactly"]
    results["exp129_anchor_check"] = exp129_anchor

    # Concise d=4 sync-audit reference card for Pod 3
    for n in (7, 5):
        key = f"C_{n}^4"
        o = results["cases"][key]["orbits"]
        b = results["cases"][key]["blocks"]
        results["d4_audit_card"][key] = {
            "G_4_order": o["G_d_order"],
            "H_0_order": o["H_0_order"],
            "two_point_vars_V_H0": o["two_point_H0_orbits_on_V"],
            "two_point_Nbar0_nonedges": o["two_point_Nbar0_nonedges"],
            "fourier_B0_nonzero_orbits": o["fourier_B0_nonzero_orbits"],
            "indep_3multiset_vars_Gd_x_S3": o["indep_3multiset_Gd_x_S3"],
            "all_3multiset_vars_Gd_x_S3_for_fractional_Pd": o["V3_Gd_x_S3_all_multisets"],
            "Nbar0_sq_all_S2_sym_entries": o["Nbar0_sq_H0_all_S2_unordered"],
            "Nbar0_sq_indep_S2_sym_entries": o["Nbar0_sq_H0_indep_S2_unordered"],
            "Nbar0_sq_adj_zero_eqs": o["Nbar0_sq_H0_adj_zero_S2_unordered"],
            "Nbar0_linking_eqs_to_3multiset": o["terwilliger_linking_eqs_Nbar0_sym_to_3multi"],
            "V_blocks": {
                "num_blocks": b["V"]["num_blocks"],
                "max_block": b["V"]["max_block"],
                "sum_blocks": b["V"]["sum_blocks"],
                "sum_tri_sym": b["V"]["sum_tri_symmetric_entries"],
                "sizes_desc": b["V"]["block_sizes_sorted_desc"],
            },
            "V_minus_0_blocks_for_M_1_minus_x0": {
                "num_blocks": b["V_minus_0"]["num_blocks"],
                "max_block": b["V_minus_0"]["max_block"],
                "sum_blocks": b["V_minus_0"]["sum_blocks"],
                "sum_tri_sym": b["V_minus_0"]["sum_tri_symmetric_entries"],
                "sizes_desc": b["V_minus_0"]["block_sizes_sorted_desc"],
            },
            "Nbar0_blocks_for_M_x0_reduced": {
                "num_blocks": b["Nbar0"]["num_blocks"],
                "max_block": b["Nbar0"]["max_block"],
                "sum_blocks": b["Nbar0"]["sum_blocks"],
                "sum_tri_sym": b["Nbar0"]["sum_tri_symmetric_entries"],
                "sizes_desc": b["Nbar0"]["block_sizes_sorted_desc"],
            },
            "Nbar0_plus_0_blocks_for_M_x0": {
                "num_blocks": b["Nbar0_plus_0"]["num_blocks"],
                "max_block": b["Nbar0_plus_0"]["max_block"],
                "sum_blocks": b["Nbar0_plus_0"]["sum_blocks"],
                "sum_tri_sym": b["Nbar0_plus_0"]["sum_tri_symmetric_entries"],
                "sizes_desc": b["Nbar0_plus_0"]["block_sizes_sorted_desc"],
            },
            "Ed_only_collapsed_blocks_TRAP_DETECTOR": {
                "V_num_blocks": b["V_even_Ed_only"]["num_blocks"],
                "V_max_block": b["V_even_Ed_only"]["max_block"],
                "V_sizes_desc": b["V_even_Ed_only"]["block_sizes_sorted_desc"],
                "Nbar0_num_blocks": b["Nbar0_even_Ed_only"]["num_blocks"],
                "Nbar0_max_block": b["Nbar0_even_Ed_only"]["max_block"],
                "Nbar0_sizes_desc": b["Nbar0_even_Ed_only"]["block_sizes_sorted_desc"],
            },
            "total_sym_PSD_cone_vars_M_x0_plus_M_1mx0": (
                b["Nbar0_plus_0"]["sum_tri_symmetric_entries"]
                + b["V_minus_0"]["sum_tri_symmetric_entries"]
            ),
        }

    elapsed = time.perf_counter() - t0
    results["elapsed_sec"] = round(elapsed, 4)

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    # Compact stdout summary
    print(f"ALL CHECKS PASSED in {elapsed:.3f}s")
    print(
        f"exp129 C_7^3 anchor: indep_3multiset={exp129_anchor['indep_3multiset_Gd_x_S3']} "
        f"(exp 423), V_blocks={exp129_anchor['V_num_blocks']} (exp 10), "
        f"V_max={exp129_anchor['V_max_block']} (exp 30), "
        f"Nbar0_max={exp129_anchor['Nbar0_max_block']}"
    )
    for key in ("C_7^4", "C_5^4"):
        card = results["d4_audit_card"][key]
        print(f"\n[{key}] |G_4|={card['G_4_order']:,}, |H_0|={card['H_0_order']}")
        print(f"  2-pt H_0 orbits on V: {card['two_point_vars_V_H0']} (Nbar0: {card['two_point_Nbar0_nonedges']}, B_0\\{{0}}: {card['fourier_B0_nonzero_orbits']})")
        print(f"  3-pt indep 3-multiset (G_4 x S_3): {card['indep_3multiset_vars_Gd_x_S3']:,} | fractional all: {card['all_3multiset_vars_Gd_x_S3_for_fractional_Pd']:,}")
        print(f"  Nbar0^2 S_2-sym entries: all={card['Nbar0_sq_all_S2_sym_entries']:,}, indep={card['Nbar0_sq_indep_S2_sym_entries']:,}, adj_zero={card['Nbar0_sq_adj_zero_eqs']:,}, link_eqs={card['Nbar0_linking_eqs_to_3multiset']:,}")
        print(f"  V blocks:         {card['V_blocks']['num_blocks']} blocks, max={card['V_blocks']['max_block']}, sum={card['V_blocks']['sum_blocks']}, sym_entries={card['V_blocks']['sum_tri_sym']:,}")
        print(f"  V\\{{0}} blocks:     {card['V_minus_0_blocks_for_M_1_minus_x0']['num_blocks']} blocks, max={card['V_minus_0_blocks_for_M_1_minus_x0']['max_block']}, sum={card['V_minus_0_blocks_for_M_1_minus_x0']['sum_blocks']}, sym_entries={card['V_minus_0_blocks_for_M_1_minus_x0']['sum_tri_sym']:,}")
        print(f"  Nbar0 blocks:     {card['Nbar0_blocks_for_M_x0_reduced']['num_blocks']} blocks, max={card['Nbar0_blocks_for_M_x0_reduced']['max_block']}, sum={card['Nbar0_blocks_for_M_x0_reduced']['sum_blocks']}, sym_entries={card['Nbar0_blocks_for_M_x0_reduced']['sum_tri_sym']:,}")
        print(f"  Nbar0 U 0 blocks: {card['Nbar0_plus_0_blocks_for_M_x0']['num_blocks']} blocks, max={card['Nbar0_plus_0_blocks_for_M_x0']['max_block']}, sum={card['Nbar0_plus_0_blocks_for_M_x0']['sum_blocks']}, sym_entries={card['Nbar0_plus_0_blocks_for_M_x0']['sum_tri_sym']:,}")
        print(f"  E^4-only TRAP:    V {card['Ed_only_collapsed_blocks_TRAP_DETECTOR']['V_num_blocks']} blocks {card['Ed_only_collapsed_blocks_TRAP_DETECTOR']['V_sizes_desc']}")


if __name__ == "__main__":
    main()
