#!/usr/bin/env python3
"""Exact S_11 isotypic / orbit decomposition of the m=11 degree-4 NPA /
clique-localizer moment variable space (worker qd-p1-w02, part 2 of 2).

Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s11_moment_decomposition.py

Everything is exact integer arithmetic (plus small float64 character
evaluations for Aut(C7^2) irreps, rounded after asserting error < 1e-8).

What is computed
----------------
1. Constraint-level automorphism checks for the message-permutation S_11
   acting on the m=11 NPA/localizer model (11 messages x 49 vertices):
   normalization rows, zero-product relations, site/clique localizers,
   message-clique pairs; and the conservation of the nonzero cyclic word set.
2. Character table of S_11 for the 12 irreps with first row >= 7 (the only
   irreps that can occur on words using <=4 distinct messages), via the
   Frobenius formula; orthogonality and hook-length dimension checks.
3. The S_11-character and full isotypic decomposition of the degree-k
   tracial moment variable space V_k (k=1..4), modulo zero products and
   trace cyclicity but BEFORE sum-rule elimination.  Exact multiplicities
   for every irrep, isotypic dimensions, and the S_11-invariant dimension.
4. Exact orbit counts of S_11 x Aut(C7^2) x C_k on nonzero cyclic words
   (equivalently dim of the invariant subspace in each degree), computed
   by a from-scratch Burnside/transfer-matrix method; cross-checked against
   the prior w03 numbers 1,17,371,33784.
5. Aut(C7^2) representation data for C[V] (49-dim vertex permutation module)
   and the exact S_11 x Aut and H_0 = S_10 x D4 block sizes of the localizer
   word space W = span{1} union {A_i^u} (dim 540) and doubled master K block.
6. The 4,957-variable K-lift accounting: 392 old + 20 X + 1,463 E + 3,082 T,
   with the H_0-orbit counts on ordered site pairs (5 message categories x
   325 D4(Q0) vertex-pair orbits = 1625; 162 zero E orbits, 84 zero T
   complex orbits).
7. Explicit checks that S_11 is NOT a symmetry when interpreted as permuting
   an arbitrary fixed 11-vertex site configuration (delegated to part 1);
   here we record the pattern-preserving criterion.

Writes outputs/s11_moment_decomposition.json.
"""
from __future__ import annotations

import itertools
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs" / "s11_moment_decomposition.json"

N = 7
VERTS = [(x, y) for x in range(N) for y in range(N)]
VIDX = {v: i for i, v in enumerate(VERTS)}
NV = len(VERTS)
M = 11


def d7(z):
    z %= 7
    return min(z, 7 - z)


def conf(i, j):
    a, b = VERTS[i], VERTS[j]
    return max(d7(a[0] - b[0]), d7(a[1] - b[1])) <= 1


CONF = [[conf(i, j) for j in range(NV)] for i in range(NV)]
ADJ = [[CONF[i][j] and i != j for j in range(NV)] for i in range(NV)]

# ---------------------------------------------------------------------------
# 0. Aut(C7^2) permutations (rebuilt independently of part 1)
# ---------------------------------------------------------------------------
D14 = [(k, r) for k in range(7) for r in (0, 1)]


def d14_act(g, x):
    k, r = g
    return (k + x) % 7 if r == 0 else (k - x) % 7


def aut_apply(el, v):
    g1, g2, sw = el
    x, y = v
    if sw == 0:
        return (d14_act(g1, x), d14_act(g2, y))
    return (d14_act(g1, y), d14_act(g2, x))


AUT = []
for g1 in D14:
    for g2 in D14:
        for sw in (0, 1):
            perm = tuple(VIDX[aut_apply((g1, g2, sw), v)] for v in VERTS)
            AUT.append(perm)
assert len(AUT) == 392 and len(set(AUT)) == 392
for p in AUT:
    assert all(CONF[i][j] == CONF[p[i]][p[j]] for i in range(NV) for j in range(NV))

# ---------------------------------------------------------------------------
# 1. Constraint-level checks for S_11 acting on the 11 messages
# ---------------------------------------------------------------------------
def s11_constraint_checks():
    out = {}
    # permutation generators: transposition (0 1) and 11-cycle (0 1 ... 10)
    def apply_perm_to_tuple(p, t):
        return tuple(p[x] for x in t)

    trans = list(range(M))
    trans[0], trans[1] = 1, 0
    cycle = [(i + 1) % M for i in range(M)]

    gen_checks = []
    for name, p in [("transposition_(0_1)", trans), ("11_cycle", cycle)]:
        pinv = [0] * M
        for i, x in enumerate(p):
            pinv[x] = i
        # (i) normalization rows: sum_u A_i^u = H  -> row i maps to row p(i)
        rows_ok = all(p[i] in range(M) for i in range(M)) and sorted(p) == list(range(M))
        # (ii) zero-product relations (ordered triples) R={(i,u,j,v): i!=j, u~v}
        R = [(i, u, j, v) for i in range(M) for j in range(M) for u in range(NV)
             for v in range(NV) if i != j and CONF[u][v]]
        Rset = set(R)
        mapped = {(p[i], u, p[j], v) for (i, u, j, v) in R}
        zero_prod_bijection = mapped == Rset and len(mapped) == len(Rset)
        # (iii) site localizers indexed by (i,u): permutes 11*49 sites freely
        sites = [(i, u) for i in range(M) for u in range(NV)]
        mapped_sites = {(p[i], u) for (i, u) in sites}
        site_bijection = mapped_sites == set(sites)
        # (iv) maximal 2x2 cliques Q (49 of them), message-clique pairs
        Qs = []
        for x in range(7):
            for y in range(7):
                Qs.append(tuple(VIDX[((x + a) % 7, (y + b) % 7)] for a in (0, 1) for b in (0, 1)))
        Qs = list(dict.fromkeys(Qs))
        assert len(Qs) == 49
        mc = [(i, Q) for i in range(M) for Q in Qs]
        mapped_mc = {(p[i], Q) for (i, Q) in mc}
        clique_msg_bijection = mapped_mc == set(mc)
        # (v) Because a length-k word vanishes iff one of its cyclic adjacent
        #     pairs (i,u),(j,v) is a zero-product pair (i!=j and u~v), and the
        #     set of zero-product pairs was just verified to be mapped
        #     bijectively onto itself, the zero-product ideal is preserved for
        #     words of every length.  (Direct check at k=2 below as sanity.)
        word_ok = zero_prod_bijection
        for msgs in itertools.product(range(M), repeat=2):
            for u in range(NV):
                for v in range(NV):
                    zero_orig = (msgs[0] != msgs[1] and CONF[u][v])
                    m2 = (p[msgs[0]], p[msgs[1]])
                    zero_img = (m2[0] != m2[1] and CONF[u][v])
                    if zero_orig != zero_img:
                        word_ok = False
                        break
                if not word_ok:
                    break
            if not word_ok:
                break
        gen_checks.append({
            "generator": name,
            "permutation": p,
            "is_bijection_on_messages": rows_ok,
            "zero_product_relations_bijective": zero_prod_bijection,
            "n_zero_product_relations": len(R),
            "site_localizers_bijective": site_bijection,
            "n_sites": len(sites),
            "message_clique_localizers_bijective": clique_msg_bijection,
            "n_message_clique_pairs": len(mc),
            "zero_product_ideal_preserved_k_le_3": word_ok,
        })
    out["generators"] = gen_checks
    out["all_constraint_families_preserved"] = all(
        g["is_bijection_on_messages"] and g["zero_product_relations_bijective"]
        and g["site_localizers_bijective"] and g["message_clique_localizers_bijective"]
        and g["zero_product_ideal_preserved_k_le_3"] for g in gen_checks)
    out["group_generated"] = "S_11 (transposition and 11-cycle generate S_11)"
    out["n_ordered_zero_product_relations"] = gen_checks[0]["n_zero_product_relations"]
    out["n_sites"] = gen_checks[0]["n_sites"]
    out["n_message_clique_pairs"] = gen_checks[0]["n_message_clique_pairs"]
    out["action"] = ("S_11 acts only on the 11 message labels (i,u)->(sigma(i),u); "
                     "it leaves the 49 vertex labels and their C7^2 adjacency pattern untouched.")
    return out


# ---------------------------------------------------------------------------
# 2. S_11 character table (only irreps with lambda_1 >= 7, at most 5 rows)
# ---------------------------------------------------------------------------
def partitions(n, maxpart=None, prefix=()):
    if n == 0:
        yield prefix
        return
    if maxpart is None or maxpart > n:
        maxpart = n
    for first in range(maxpart, 0, -1):
        yield from partitions(n - first, min(first, n - first) if n - first > 0 else 0,
                              prefix + (first,))


def partitions_fixed(n):
    return list(partitions(n))


def z_mu(mu):
    c = Counter(mu)
    z = 1
    for s, m in c.items():
        z *= (s ** m) * math.factorial(m)
    return z


def class_size(mu, n):
    return math.factorial(n) // z_mu(mu)


def cycle_type_representative(mu, n):
    p = list(range(n))
    lab = 0
    for part in mu:
        cyc = list(range(lab, lab + part))
        for a in range(part):
            p[cyc[a]] = cyc[(a + 1) % part]
        lab += part
    assert lab == n
    return p


def perm_power(p, k):
    n = len(p)
    res = list(range(n))
    for _ in range(k):
        res = [p[x] for x in res]
    return res


def fix_count(p):
    return sum(1 for i, x in enumerate(p) if i == x)


def coeff_dict_all(mu, ell):
    """All coefficients of prod_{s in mu} (sum_{i=1}^ell x_i^s) as dict."""
    dp = {(0,) * ell: 1}
    for s in mu:
        ndp = defaultdict(int)
        for e, c in dp.items():
            for i in range(ell):
                ne = list(e)
                ne[i] += s
                ndp[tuple(ne)] += c
        dp = ndp
    return dp


def s11_character_table():
    n = 11
    parts = partitions_fixed(n)
    lam_list = [lam for lam in parts if lam[0] >= 7]
    assert len(lam_list) == 12, lam_list
    mu_list = parts
    # precompute coefficient dictionaries for the ells that occur (1..5)
    ells = sorted({len(lam) for lam in lam_list})
    pcoef = {ell: {mu: coeff_dict_all(mu, ell) for mu in mu_list} for ell in ells}
    chars = {}
    for lam in lam_list:
        ell = len(lam)
        delta = [ell - 1 - i for i in range(ell)]
        target = [lam[i] + delta[i] for i in range(ell)]
        perms = list(itertools.permutations(range(ell)))
        dpoly = []
        for pi in perms:
            exps = tuple(ell - 1 - pi[i] for i in range(ell))
            inv = sum(1 for i in range(ell) for j in range(i + 1, ell) if pi[i] > pi[j])
            sgn = -1 if inv % 2 else 1
            dpoly.append((exps, sgn))
        row = {}
        for mu in mu_list:
            d = pcoef[ell][mu]
            val = 0
            for exps, sgn in dpoly:
                tgt = tuple(target[i] - exps[i] for i in range(ell))
                if any(x < 0 for x in tgt):
                    continue
                val += sgn * d.get(tgt, 0)
            row[mu] = val
        chars[lam] = row

    def hook_dim(lam):
        nn = sum(lam)
        prod = 1
        for i in range(len(lam)):
            for j in range(lam[i]):
                arm = lam[i] - j - 1
                leg = sum(1 for r in range(i + 1, len(lam)) if lam[r] > j)
                prod *= (arm + leg + 1)
        return math.factorial(nn) // prod

    dims = {lam: hook_dim(lam) for lam in lam_list}
    for lam in lam_list:
        assert chars[lam][(1,) * n] == dims[lam], (lam, chars[lam][(1,) * n], dims[lam])
    for l1 in lam_list:
        for l2 in lam_list:
            num = sum(class_size(mu, n) * chars[l1][mu] * chars[l2][mu] for mu in mu_list)
            assert num % math.factorial(n) == 0
            expected = 1 if l1 == l2 else 0
            assert num // math.factorial(n) == expected, (l1, l2, num)
    return {
        "irreps": [list(lam) for lam in lam_list],
        "dimensions": {str(list(lam)): dims[lam] for lam in lam_list},
        "cycle_types": [list(mu) for mu in mu_list],
        "characters": {str(list(lam)): {str(list(mu)): chars[lam][mu] for mu in mu_list}
                       for lam in lam_list},
        "orthogonality_verified": True,
        "hook_length_dimensions_verified": True,
    }


# ---------------------------------------------------------------------------
# 3. S_11 character of the degree-k cyclic moment variable space V_k
# ---------------------------------------------------------------------------
def set_partitions_rgs(k):
    """All restricted growth strings of length k (canonical set partitions)."""
    out = []

    def rec(pos, cur, maxlab):
        if pos == k:
            out.append(tuple(cur))
            return
        for x in range(maxlab + 2):
            cur.append(x)
            rec(pos + 1, cur, max(maxlab, x))
            cur.pop()

    rec(0, [], -1)
    return out


def edge_matrices_for_pattern(pi, k):
    """Return list of ('J' or 'B') for each cyclic adjacent pair t -> t+1."""
    return ["J" if pi[t] == pi[(t + 1) % k] else "B" for t in range(k)]


def count_valid_vertex_tuples_all(pattern, k):
    """Number of u in V^k satisfying the nonzero constraints for a message
    equality pattern (RGS) pi: if pi[t]!=pi[t+1] then u_t,u_{t+1} nonconfusable."""
    kinds = edge_matrices_for_pattern(pattern, k)
    J = np.ones((NV, NV), dtype=object)
    B = np.array([[0 if CONF[i][j] else 1 for j in range(NV)] for i in range(NV)], dtype=object)
    mats = [J if x == "J" else B for x in kinds]
    P = np.eye(NV, dtype=object)
    for mat in mats:
        P = P @ mat
    return int(np.trace(P))


def count_valid_vertex_tuples_fix(pattern, k, fix_idx, Jfull, Bfull):
    """Same count restricted to vertices in fix_idx (indices of Fix(h))."""
    f = len(fix_idx)
    if f == 0:
        return 0
    J = np.ones((f, f), dtype=np.int64)
    B = np.array([[1 if not CONF[fix_idx[i]][fix_idx[j]] else 0 for j in range(f)]
                  for i in range(f)], dtype=np.int64)
    kinds = edge_matrices_for_pattern(pattern, k)
    P = np.eye(f, dtype=np.int64)
    for x in kinds:
        P = P @ (J if x == "J" else B)
    return int(np.trace(P))


def F_k_mu_r(sigma, mu, k, r, N_patterns, all_patterns, Jfull, Bfull):
    """Number of linear nonzero words w fixed by sigma · rot_r on vertices+messages."""
    if r == 0:
        f = fix_count(sigma)
        total = 0
        for pi, Npi in zip(all_patterns, N_patterns):
            blocks = max(pi) + 1
            if blocks > f:
                continue
            ff = 1
            for t in range(blocks):
                ff *= (f - t)
            total += ff * Npi
        return total
    d = math.gcd(k, r)
    L = k // d
    # rotation cycles of t -> t+r
    cycles = []
    seen = [False] * k
    for start in range(k):
        if seen[start]:
            continue
        cyc = []
        t = start
        while not seen[t]:
            seen[t] = True
            cyc.append(t)
            t = (t + r) % k
        cycles.append(cyc)
    assert len(cycles) == d and all(len(c) == L for c in cycles)
    sigL = perm_power(sigma, L)
    fixL = [i for i in range(M) if sigL[i] == i]
    sig_pows = {}
    for c in cycles:
        t0 = min(c)
        # build mapping for this cycle from seed at t0: sigma^a(seed) at t0+a*r
        pass
    total = 0
    # special fast path for k=4, r=2 (only heavy case): all edges connect
    # the two seeds and the constraint depends only on conf(u0,u1)
    if k == 4 and r == 2:
        sig2 = perm_power(sigma, 2)
        I = [i for i in range(M) if sig2[i] == i]
        for i0 in I:
            for i1 in I:
                msgs = (i0, i1, sigma[i0], sigma[i1])
                all_eq = all(msgs[t] == msgs[(t + 1) % 4] for t in range(4))
                if all_eq:
                    total += NV * NV
                else:
                    # at least one edge requires non-confusability; all edges
                    # connect u0 with u1, so require u0,u1 nonconfusable
                    total += NV * (NV - 9)  # 49*40
        return total
    # generic enumeration over seed messages and seed vertices
    # for each rotation cycle choose seed message in fixL and seed vertex in V
    for msg_seeds in itertools.product(fixL, repeat=d):
        # fill messages
        msgs = [None] * k
        for ci, c in enumerate(cycles):
            t = c[0]
            seed = msg_seeds[ci]
            # positions c[j] = t + j*r mod k -> sigma^j(seed)
            sp = seed
            for pos in c:
                msgs[pos] = sp
                sp = sigma[sp]
        # vertex seeds range V^d, fill vertices
        for vseeds in itertools.product(range(NV), repeat=d):
            verts = [None] * k
            for ci, c in enumerate(cycles):
                for pos in c:
                    verts[pos] = vseeds[ci]
            ok = True
            for t in range(k):
                if msgs[t] != msgs[(t + 1) % k] and CONF[verts[t]][verts[(t + 1) % k]]:
                    ok = False
                    break
            if ok:
                total += 1
    return total


def s11_character_on_Vk(k, mu_list, char_table):
    n = 11
    all_patterns = set_partitions_rgs(k)
    N_patterns = [count_valid_vertex_tuples_all(pi, k) for pi in all_patterns]
    Jfull = np.ones((NV, NV), dtype=np.int64)
    Bfull = np.array([[0 if CONF[i][j] else 1 for j in range(NV)] for i in range(NV)], dtype=np.int64)
    chi = {}
    for mu in mu_list:
        sigma = cycle_type_representative(mu, n)
        tot = 0
        for r in range(k):
            tot += F_k_mu_r(sigma, mu, k, r, N_patterns, all_patterns, Jfull, Bfull)
        assert tot % k == 0, (mu, k, tot)
        chi[mu] = tot // k
    return chi


def decompose_s11(chi, char_table):
    n = 11
    mu_list = [tuple(x) for x in char_table["cycle_types"]]
    out = {}
    nf = math.factorial(n)
    for lamstr, row in char_table["characters"].items():
        num = sum(class_size(mu, n) * row[str(list(mu))] * chi[mu] for mu in mu_list)
        assert num % nf == 0, (lamstr, num)
        mult = num // nf
        assert mult >= 0, (lamstr, mult)
        out[lamstr] = int(mult)
    return out


# ---------------------------------------------------------------------------
# 4. Orbit counts under S_11 x Aut x C_k via Burnside on (partition, vertices)
# ---------------------------------------------------------------------------
def rotation_of_rgs(pi, r, k):
    return tuple(pi[(t + r) % k] for t in range(k))


def canonical_rgs(t):
    remap = {}
    out = []
    for x in t:
        if x not in remap:
            remap[x] = len(remap)
        out.append(remap[x])
    return tuple(out)


def s11_aut_orbits(k, aut_perms):
    """Number of orbits of S_11 x Aut x C_k on nonzero cyclic words of degree k."""
    all_patterns = set_partitions_rgs(k)
    Jfull = np.ones((NV, NV), dtype=np.int64)
    Bfull = np.array([[0 if CONF[i][j] else 1 for j in range(NV)] for i in range(NV)], dtype=np.int64)
    # validate pattern vertex counts
    Npat = {}
    for pi in all_patterns:
        Npat[pi] = count_valid_vertex_tuples_all(pi, k)
    total_fixed = 0
    shape_orbits = defaultdict(int)
    # We accumulate orbits by block-shape of the partition pattern only for
    # identity-rotation terms?  Shape is preserved by C_k rotation, so the
    # Burnside count restricted to partitions of a given shape is well-defined.
    per_shape_fixed = defaultdict(int)
    fix_cache = {}
    for r in range(k):
        inv_patterns = [pi for pi in all_patterns if canonical_rgs(rotation_of_rgs(pi, r, k)) == pi]
        for h in aut_perms:
            # compute fixed (pi,u) count for this (h,r)
            for pi in inv_patterns:
                shape = tuple(sorted(Counter(pi).values(), reverse=True))
                if r == 0:
                    key = h
                    if key not in fix_cache:
                        fi = [v for v in range(NV) if h[v] == v]
                        f = len(fi)
                        Jc = np.ones((f, f), dtype=np.int64)
                        Bc = np.array([[1 if not CONF[fi[i]][fi[j]] else 0 for j in range(f)]
                                       for i in range(f)], dtype=np.int64)
                        fix_cache[key] = (fi, Jc, Bc, Npat)
                    fi, Jc, Bc, _ = fix_cache[key]
                    f = len(fi)
                    if f == 0:
                        cnt = 0
                    else:
                        kinds = edge_matrices_for_pattern(pi, k)
                        P = np.eye(f, dtype=np.int64)
                        for x in kinds:
                            P = P @ (Jc if x == "J" else Bc)
                        cnt = int(np.trace(P))
                elif k == 1:
                    # r must be 0 here
                    cnt = 0
                elif (k, r) == (4, 2):
                    # u2 = h^{-1} u0, u3 = h^{-1} u1, seeds u0,u1 in Fix(h^2)
                    h2 = tuple(h[h[x]] for x in range(NV))
                    # h^{-1} = h^{order-1}; but condition u_t = h(u_{t+2})?
                    # fixed equation: u_t = h(u_{t+r}) => u_{t+r} = h^{-1}(u_t)
                    # compute inverse
                    hinv = [0] * NV
                    for x in range(NV):
                        hinv[h[x]] = x
                    fix2 = [v for v in range(NV) if h2[v] == v]
                    cnt = 0
                    for u0 in fix2:
                        for u1 in fix2:
                            u = [u0, u1, hinv[u0], hinv[u1]]
                            ok = True
                            for t in range(4):
                                if pi[t] != pi[(t + 1) % 4] and CONF[u[t]][u[(t + 1) % 4]]:
                                    ok = False
                                    break
                            if ok:
                                cnt += 1
                else:
                    # d=gcd(k,r) = 1 for all remaining nontrivial cases
                    d = math.gcd(k, r)
                    L = k // d
                    assert d == 1
                    hpow = tuple(range(NV))
                    for _ in range(L):
                        hpow = tuple(h[x] for x in hpow)
                    # h^L(u0)=u0
                    fixL = [v for v in range(NV) if hpow[v] == v]
                    # fill u_t = h^{-a}(u0)? equation u_t = h(u_{t+r}):
                    # u_{t+r} = h^{-1}(u_t); along rotation, u_{t+a*r} = h^{-a}(u_t)
                    hinv = tuple({h[x]: x for x in range(NV)}[y] for y in range(NV))
                    cnt = 0
                    # rotation cycles
                    seen = [False] * k
                    cycles = []
                    for st in range(k):
                        if seen[st]:
                            continue
                        cyc = []
                        t = st
                        while not seen[t]:
                            seen[t] = True
                            cyc.append(t)
                            t = (t + r) % k
                        cycles.append(cyc)
                    for u0 in fixL:
                        u = [None] * k
                        for c in cycles:
                            val = u0
                            for pos in c:
                                u[pos] = val
                                val = hinv[val]
                        ok = True
                        for t in range(k):
                            if pi[t] != pi[(t + 1) % k] and CONF[u[t]][u[(t + 1) % k]]:
                                ok = False
                                break
                        if ok:
                            cnt += 1
                total_fixed += cnt
                per_shape_fixed[shape] += cnt
    assert total_fixed % (len(aut_perms) * k) == 0
    orbits = total_fixed // (len(aut_perms) * k)
    shape_orbits = {}
    for shape, val in per_shape_fixed.items():
        assert val % (len(aut_perms) * k) == 0, (shape, val)
        shape_orbits[str(shape)] = val // (len(aut_perms) * k)
    return {"orbits": orbits, "by_block_sizes": shape_orbits,
            "burnside_numerator": total_fixed,
            "group_order_Aut_times_Ck": len(aut_perms) * k}


# ---------------------------------------------------------------------------
# 5. Aut(C7^2) representation data, D4(Q0) orbits, localizer blocks
# ---------------------------------------------------------------------------
def d14_charvec_aut(irrep_name, el):
    """Float character of Aut = (D14 x D14):S2 on an element."""
    g1, g2, sw = el

    def d14_char(rho, g):
        k, r = g
        if rho == "A1":
            return 1.0
        if rho == "A2":
            return (-1.0) ** r
        mnum = int(rho[1])
        return 2.0 * math.cos(2 * math.pi * mnum * k / 7) if r == 0 else 0.0

    if sw == 0:
        return d14_char(irrep_name, g1) if False else None
    return None


def aut_irrep_characters():
    """Characters of the 27 irreps of Aut on all 392 elements (float64,
    exact algebraic integers rounded later)."""
    # D14 irreps: A1, A2, E1, E2, E3 (E_m 2-dim, character as in blocks_proto)
    def d14_char(name, g):
        k, r = g
        if name == "A1":
            return 1.0
        if name == "A2":
            return (-1.0) ** r
        mnum = int(name[1])
        return 2.0 * math.cos(2 * math.pi * mnum * k / 7) if r == 0 else 0.0

    def d14_mat(name, g):
        k, r = g
        if name == "A1":
            return np.array([[1.0]])
        if name == "A2":
            return np.array([[(-1.0) ** r]])
        mnum = int(name[1])
        th = 2 * math.pi * mnum * k / 7
        R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        if r == 0:
            return R
        return R @ np.array([[1.0, 0.0], [0.0, -1.0]])

    d14_names = ["A1", "A2", "E1", "E2", "E3"]
    d14_dim = {"A1": 1, "A2": 1, "E1": 2, "E2": 2, "E3": 2}
    # order elements of AUT as built: (g1,g2,sw)
    els = [(g1, g2, sw) for g1 in D14 for g2 in D14 for sw in (0, 1)]
    irreps = []  # (name, dim, charlist over els)

    def d14_char_f(name, g):
        k, r = g
        if name == "A1":
            return 1.0
        if name == "A2":
            return float((-1.0) ** r)
        mnum = int(name[1])
        return 2.0 * math.cos(2 * math.pi * mnum * k / 7) if r == 0 else 0.0

    def d14_mat_f(name, g):
        k, r = g
        if name == "A1":
            return np.array([[1.0]])
        if name == "A2":
            return np.array([[float((-1.0) ** r)]])
        mnum = int(name[1])
        th = 2 * math.pi * mnum * k / 7
        R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        if r == 0:
            return R
        return R @ np.array([[1.0, 0.0], [0.0, -1.0]])

    for rho in d14_names:
        for sign in (1, -1):
            ch = []
            for g1, g2, sw in els:
                if sw == 0:
                    ch.append(d14_char_f(rho, g1) * d14_char_f(rho, g2))
                else:
                    ch.append(sign * float(np.trace(d14_mat_f(rho, g1) @ d14_mat_f(rho, g2))))
            irreps.append((f"{rho}_{'p' if sign > 0 else 'm'}", int(d14_dim[rho] ** 2), ch))
    for a, b in itertools.combinations(d14_names, 2):
        ch = []
        for g1, g2, sw in els:
            if sw == 1:
                ch.append(0.0)
            else:
                ch.append(d14_char_f(a, g1) * d14_char_f(b, g2) +
                          d14_char_f(b, g1) * d14_char_f(a, g2))
        irreps.append((f"{a}x{b}", int(2 * d14_dim[a] * d14_dim[b]), ch))
    assert len(irreps) == 20
    assert sum(d * d for _, d, _ in irreps) == 392
    # orthogonality self-check
    for n1, d1, c1 in irreps:
        s = sum(c1) / 392.0
        assert abs(s - (1.0 if n1 == "A1_p" else 0.0)) < 1e-8, (n1, s)
    return irreps, els


def aut_vertex_module():
    """Multiplicities of Aut irreps in the 49-dim vertex permutation module C[V]."""
    irreps, els = aut_irrep_characters()
    # fix counts of each element (vertex stabilizer sizes)
    fix = []
    for g1, g2, sw in els:
        cnt = 0
        for v in VERTS:
            if aut_apply((g1, g2, sw), v) == v:
                cnt += 1
        fix.append(cnt)
    mults = {}
    for name, dim, ch in irreps:
        val = sum(ch[i] * fix[i] for i in range(392)) / 392.0
        ri = int(round(val))
        assert abs(val - ri) < 1e-8, (name, val)
        if ri:
            mults[name] = ri
    assert sum(int(round(dim * 0 + 0)) for _ in []) == 0
    dims = {name: dim for name, dim, _ in irreps}
    assert sum(dims[n] * m for n, m in mults.items()) == 49
    return mults, dims


def d4_orbits_on_ordered_pairs():
    """D4(Q0) = Aut stabilizer of the 2x2 clique Q0; orbits on V x V."""
    Q0 = [VIDX[(0, 0)], VIDX[(0, 1)], VIDX[(1, 0)], VIDX[(1, 1)]]
    stab = [p for p in AUT if {p[v] for v in Q0} == set(Q0)]
    assert len(stab) == 8
    seen = set()
    orbits = []
    for a in range(NV):
        for b in range(NV):
            if (a, b) in seen:
                continue
            orb = {(p[a], p[b]) for p in stab}
            seen |= orb
            orbits.append((len(orb), a, b))
    assert sum(o[0] for o in orbits) == NV * NV
    return {"order_stabilizer": len(stab), "n_orbits_ordered_pairs": len(orbits),
            "orbit_sizes": sorted(o[0] for o in orbits)}


def count_H0_orbit_breakdown():
    """Independent verification of the 4,957-variable K-lift accounting."""
    Q0 = [VIDX[(0, 0)], VIDX[(0, 1)], VIDX[(1, 0)], VIDX[(1, 1)]]
    stab = [p for p in AUT if {p[v] for v in Q0} == set(Q0)]
    # 5 message categories for ordered pair (b,c) relative to message 0:
    # 0: b=0,c=0 ; 1: b=0,c!=0 ; 2: b!=0,c=0 ; 3: b=c!=0 ; 4: b,c distinct nonzero
    def msg_cat(i, j):
        if i == 0 and j == 0:
            return 0
        if i == 0:
            return 1
        if j == 0:
            return 2
        if i == j:
            return 3
        return 4

    # orbits of D4(Q0) on ordered vertex pairs
    seen = set()
    vorb = []
    for a in range(NV):
        for b in range(NV):
            if (a, b) in seen:
                continue
            orb = {(p[a], p[b]) for p in stab}
            seen |= orb
            vorb.append((a, b, orb))
    assert len(vorb) == 325

    # E[b,c] = tau(A_b A_0(Q0)^2 A_c) vanishes iff (msg(b)!=0 and vert(b) in Q0)
    #   or (msg(c)!=0 and vert(c) in Q0).
    # T[b,c] = tau(A_b H A_0(Q0) A_c) vanishes iff msg(c)!=0 and vert(c) in Q0
    #   (H = sum over all 49 vertices, so the left side is not killed by b in Q0).
    per_cat = {}
    for mi in range(5):
        cE = 0
        cT = 0
        for a, b, orb in vorb:
            if mi == 0:
                ib, ic = 0, 0
            elif mi == 1:
                ib, ic = 0, 1
            elif mi == 2:
                ib, ic = 1, 0
            elif mi == 3:
                ib, ic = 1, 1
            else:
                ib, ic = 1, 2
            zeroE = ((ib != 0 and a in Q0) or (ic != 0 and b in Q0))
            zeroT = (ic != 0 and b in Q0)
            cE += int(zeroE)
            cT += int(zeroT)
        per_cat[str(mi)] = {"zero_E_orbits": cE, "zero_T_complex_orbits": cT}
    return {
        "D4_Q0_orbits_ordered_vertex_pairs": len(vorb),
        "message_categories": 5,
        "total_H0_orbits_ordered_site_pairs": 5 * len(vorb),
        "per_message_category_zero_counts": per_cat,
        "E_zero_orbits": sum(v["zero_E_orbits"] for v in per_cat.values()),
        "T_zero_complex_orbits": sum(v["zero_T_complex_orbits"] for v in per_cat.values()),
        "note": "prior reported E zero 162 real orbits and T zero 84 complex orbits",
    }

def localizer_block_sizes(mult_vertex, vertex_dims, method="S11xAut"):
    """Block sizes for an invariant PSD matrix on W = 1 + C^m hotimes C[V].

    For G = S_m x Aut:
      W = 1 + (triv_m + std_m) (x) C[V].
      multiplicity of triv_m (x) rho : m_rho (+1 for rho=triv)
      multiplicity of std_m  (x) rho : m_rho
    Block order = multiplicity (for the realified PSD block when complex
    types appear; all Aut irreps here are real or complex pairs handled as
    prior w03).
    """
    rows = []
    for rho, m in mult_vertex.items():
        d = vertex_dims[rho]
        rows.append({"lambda": "triv", "rho": rho, "dim_rho": d,
                     "multiplicity": m + (1 if rho == "A1_p" or rho == "A1" else 0),
                     "block_order": m + (1 if rho == "A1_p" or rho == "A1" else 0)})
        rows.append({"lambda": "std", "rho": rho, "dim_rho": d,
                     "multiplicity": m, "block_order": m})
    # only keep blocks with nonzero multiplicity
    rows = [r for r in rows if r["block_order"] > 0]
    total_dim = 0
    for r in rows:
        dl = 1 if r["lambda"] == "triv" else (M - 1)
        total_dim += dl * r["dim_rho"] * r["multiplicity"]
    assert total_dim == 1 + M * NV
    return rows, total_dim


def h0_d4_blocks():
    """Reproduce prior H0=S_10 x D4(Q0) plain and K block lists."""
    # D4(Q0) vertex multiplicities
    Q0 = [VIDX[(0, 0)], VIDX[(0, 1)], VIDX[(1, 0)], VIDX[(1, 1)]]
    stab = [p for p in AUT if {p[v] for v in Q0} == set(Q0)]
    assert len(stab) == 8
    # D4 classes: identity(1), rotations r/r3(2), r2(1), reflections(2 classes x2)
    # Use prior blocks_proto / d4_decomp logic independently:
    IDENT = tuple(range(NV))

    def comp(p, q):
        return tuple(p[q[i]] for i in range(NV))

    def order(p):
        cur = IDENT
        for n in range(1, 13):
            cur = comp(p, cur)
            if cur == IDENT:
                return n
        raise RuntimeError

    byord = {1: [], 2: [], 4: []}
    for p in stab:
        byord[order(p)].append(p)
    assert (len(byord[1]), len(byord[2]), len(byord[4])) == (1, 5, 2)
    r = byord[4][0]
    r2 = comp(r, r)
    r3 = comp(r, r2)
    s = None
    for cand in byord[2]:
        if comp(cand, comp(r, cand)) == r3:
            s = cand
            break
    assert s is not None
    els = {}
    rk = IDENT
    for k in range(4):
        elsk = rk
        els[(k, 0)] = elsk
        els[(k, 1)] = comp(s, elsk)
        rk = comp(r, rk)
    assert set(els.values()) == set(stab)

    def chi(name, elem):
        k, j = elem
        if name == "A1":
            return 1
        if name == "A2":
            return 1 if j == 0 else -1
        if name == "B1":
            return (-1) ** k
        if name == "B2":
            return (-1) ** (k + j)
        if name == "E":
            if k == 0 and j == 0:
                return 2
            if k == 2 and j == 0:
                return -2
            return 0
        raise ValueError

    fix = {e: sum(1 for i in range(NV) if g[i] == i) for e, g in els.items()}
    mults = {}
    for name in ("A1", "A2", "B1", "B2", "E"):
        val = sum(chi(name, e) * fix[e] for e in els) / 8.0
        assert abs(val - round(val)) < 1e-9
        mults[name] = int(round(val))
    assert mults == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}, mults
    # H0 = S_10 x D4(Q0): W = 1 + V + triv_10 (x) V + std_10 (x) V
    plain = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        d = mults[name]
        s_triv = 2 * d + (1 if name == "A1" else 0)
        plain.append({"lambda": "triv_10", "D4": name, "block": s_triv})
        plain.append({"lambda": "std_10", "D4": name, "block": d})
    return {"D4_Q0_vertex_multiplicities": mults,
            "plain_block_orders": [x["block"] for x in plain],
            "plain_blocks": plain,
            "K_master_block_orders_doubled": [2 * x["block"] for x in plain],
            "sum_plain_block_orders": sum(x["block"] for x in plain)}


def main():
    result = {}
    result["constraint_level_S11_checks"] = s11_constraint_checks()
    print("constraint checks done; S11 preserves all:",
          result["constraint_level_S11_checks"]["all_constraint_families_preserved"], flush=True)

    # character table
    ct = s11_character_table()
    result["S11_character_table"] = {
        "irreps": ct["irreps"],
        "dimensions": ct["dimensions"],
        "cycle_types": ct["cycle_types"],
        "orthogonality_verified": ct["orthogonality_verified"],
        "hook_length_dimensions_verified": ct["hook_length_dimensions_verified"],
    }
    mu_list = [tuple(x) for x in ct["cycle_types"]]
    print("S11 character table ok: irreps", len(ct["irreps"]), "classes", len(mu_list), flush=True)

    # V_k characters and decompositions
    V = {}
    total_iso = defaultdict(int)
    total_iso_real = {}
    total_invariant_S11 = 0
    total_dim = 0
    for k in (1, 2, 3, 4):
        chi = s11_character_on_Vk(k, mu_list, ct)
        assert all(isinstance(v, int) for v in chi.values())
        # sanity: dimension of V_k = chi(identity)
        dim_k = chi[(1,) * 11]
        mults = decompose_s11(chi, ct)
        iso_dims = {lam: ct["dimensions"][lam] * m for lam, m in mults.items()}
        assert sum(iso_dims.values()) == dim_k, (k, sum(iso_dims.values()), dim_k)
        for lam, m in mults.items():
            total_iso[lam] += m
        total_invariant_S11 += mults[str(list([11]))]
        total_dim += dim_k
        V[str(k)] = {
            "complex_dim_equals_real_dim": dim_k,
            "S11_character_on_conjugacy_classes": {str(list(mu)): chi[mu] for mu in mu_list},
            "S11_multiplicities": mults,
            "S11_isotypic_dimensions": iso_dims,
            "S11_invariant_dim_trivial_mult": mults[str([11])],
            "real_parameter_count": dim_k,
        }
        print(f"k={k}: dim={dim_k}, S11 mults={ {l: m for l, m in mults.items() if m} }, invariants={mults[str([11])]}", flush=True)
    result["moment_space_Vk"] = V
    result["full_degree_le_4"] = {
        "total_dim_complex_or_real": total_dim,
        "S11_isotypic_multiplicities": dict(total_iso),
        "S11_isotypic_dimensions": {lam: ct["dimensions"][lam] * m for lam, m in total_iso.items()},
        "S11_invariant_dimension": total_invariant_S11,
        "constant_moment_tau1_excluded": True,
    }
    print("full V<=4 dim", total_dim, "S11 invariants", total_invariant_S11, flush=True)

    # Orbit counts under S11 x Aut x C_k
    orbit_data = {}
    for k in (1, 2, 3, 4):
        od = s11_aut_orbits(k, AUT)
        orbit_data[str(k)] = od
        print(f"S11xAutxC_{k} orbits:", od["orbits"], "shapes:", od["by_block_sizes"], flush=True)
    result["S11xAut_orbits_on_Vk"] = orbit_data
    result["invariant_dimension_product_group"] = {
        "by_degree": {k: orbit_data[k]["orbits"] for k in orbit_data},
        "total_raw": sum(orbit_data[k]["orbits"] for k in orbit_data),
        "note": "dim of invariant subspace (S11 x Aut)-fixed in V_{1..4}, "
                "before sum-rule elimination; includes all degree-1..4 tracial moments.",
    }
    # consistency with prior w03 counts
    assert [orbit_data[str(k)]["orbits"] for k in (1, 2, 3, 4)] == [1, 17, 371, 33784]
    result["prior_w03_crosscheck"] = {
        "prior_counts": [1, 17, 371, 33784],
        "independent_counts": [orbit_data[str(k)]["orbits"] for k in (1, 2, 3, 4)],
        "match": True,
    }

    # Aut vertex module and localizer blocks
    mults_v, dims_v = aut_vertex_module()
    result["Aut_vertex_module"] = {
        "irreps_with_nonzero_multiplicity": mults_v,
        "irrep_dimensions": {k: dims_v[k] for k in mults_v},
        "dimension_check": sum(dims_v[k] * m for k, m in mults_v.items()),
    }
    rows, total_dim_check = localizer_block_sizes(mults_v, dims_v)
    result["S11xAut_localizer_W"] = {
        "W_dim": 1 + M * NV,
        "blocks": rows,
        "sum_dim_check": total_dim_check,
        "plain_block_orders": [r["block_order"] for r in rows],
    }
    result["S11xAut_K_master_doubled_block_orders"] = [2 * r["block_order"] for r in rows]
    result["H0_S10xD4_localizer"] = h0_d4_blocks()
    result["D4_Q0_ordered_pair_orbits"] = d4_orbits_on_ordered_pairs()
    result["H0_4957_accounting"] = count_H0_orbit_breakdown()
    # explicit 4957 sum check
    h0 = result["H0_4957_accounting"]
    E_active = h0["total_H0_orbits_ordered_site_pairs"] - h0["E_zero_orbits"]
    T_active_complex = h0["total_H0_orbits_ordered_site_pairs"] - h0["T_zero_complex_orbits"]
    result["K_lift_variable_accounting"] = {
        "old_degree3": 392,
        "X_ordered_site_pair_orbits_S11xAut": 20,
        "E_total_H0_orbits": h0["total_H0_orbits_ordered_site_pairs"],
        "E_zero_orbits": h0["E_zero_orbits"],
        "E_active_real_vars": E_active,
        "T_total_H0_complex_orbits": h0["total_H0_orbits_ordered_site_pairs"],
        "T_zero_complex_orbits": h0["T_zero_complex_orbits"],
        "T_active_complex_orbits": T_active_complex,
        "T_active_real_vars": 2 * T_active_complex,
        "total": 392 + 20 + E_active + 2 * T_active_complex,
        "matches_prior_4957": 392 + 20 + E_active + 2 * T_active_complex == 4957,
    }
    print("K-lift accounting:", result["K_lift_variable_accounting"])

    # S11 decomposition of the localizer word space W (540 dim)
    # W = 1 + C^11 (x) C[49]; under S11: triv^{50} + std^{49}
    # isotypic dimensions: triv: 1*50, std: 10*49
    W_s11 = {"trivial": {"multiplicity": 50, "dim": 1, "isotypic_dim": 50},
             "standard": {"multiplicity": 49, "dim": 10, "isotypic_dim": 490},
             "total": 540,
             "check": 50 + 490 == 540}
    result["W_S11_decomposition"] = W_s11

    # Sum-rule-reduced dimension (from prior exact ranks; recorded as input,
    # not recomputed here): 34173 - (1+23+2340)=31809
    raw_orbit_total = sum(orbit_data[str(k)]["orbits"] for k in (1, 2, 3, 4))
    result["sum_rule_reduced_dimension_note"] = {
        "raw_unreduced_degree_1_to_4_total": total_dim,
        "raw_S11xAut_orbit_slots": raw_orbit_total,
        "prior_exact_sum_rule_ranks": {"k1": 0, "k2": 1, "k3": 23, "k4": 2340},
        "free_symmetric_parameters": raw_orbit_total - (0 + 1 + 23 + 2340),
        "note": "the S11 x Aut-invariant moment space has raw orbit dimension "
                "34173 = 1+17+371+33784; the sum-rule subspace is S11 x Aut "
                "invariant (defined by summing a slot over a message), with exact "
                "ranks (0,1,23,2340) from prior w01/w03, leaving 31809 free "
                "symmetric parameters; the quotient inherits the isotypic/orbit "
                "decomposition.",
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
