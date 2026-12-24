#!/usr/bin/env python3
"""Chair A1 (Convocation 9) — Adversarial Red-Team Live Falsifier & Auditor.

MANDATORY ZERO-MATMUL COMPUTE LAW (STRICT — AST-SELF-CHECKED):
  - ZERO `@` (`ast.MatMult`)
  - ZERO `np.dot`, `np.matmul`, `np.einsum`, `np.vdot`, `np.inner`, `np.outer`, `np.tensordot`
  - ZERO `scipy.linalg`, ZERO `cvxpy`
  - Pure ternary bitshift + XOR + popcount + `uint8 Z/256Z` / `uint64` bit-sliced integer
    arithmetic, LUTs, exact scalar loops, and bit-parallel Bron-Kerbosch.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/a1_conv9_probes.py
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import time
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
REPO = CAMPAIGN.parent.parent.parent

# Fundamental exact constants (scalar math only)
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_C7 = 1.0 + 2.0 * U1_C7
VT_C7 = 7.0 / VBAR_C7
LN_VT7 = math.log(VT_C7)
F0_C7 = (VT_C7 * VT_C7) / 7.0
U1_7 = (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_C7
U2_7 = (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_C7
W7_LUT = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)

# Pure uint8 mod-7 lookup tables (indexed by (a << 3) | b, 64 bytes each, L1-resident)
ADD7_LUT = np.array([(a + b) % 7 if a < 7 and b < 7 else 0 for a in range(8) for b in range(8)], dtype=np.uint8)
MUL7_LUT = np.array([(a * b) % 7 if a < 7 and b < 7 else 0 for a in range(8) for b in range(8)], dtype=np.uint8)


# ---------------------------------------------------------------------------
# 0. STRICT AST SELF-AUDIT (ZERO MATMUL)
# ---------------------------------------------------------------------------
def ast_zero_matmul_check(path: Path) -> dict:
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    forbidden_attrs = {"dot", "matmul", "einsum", "vdot", "inner", "outer", "tensordot", "linalg", "kron"}
    forbidden_imports = {"cvxpy", "scipy.linalg", "scipy", "sympy", "ortools"}
    violations: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.MatMult, ast.AugAssign)) and (
            isinstance(node, ast.MatMult) or isinstance(node.op, ast.MatMult)
        ):
            violations.append(f"L{node.lineno}: ast.MatMult")
        if isinstance(node, ast.Attribute) and node.attr in forbidden_attrs:
            violations.append(f"L{node.lineno}: attr .{node.attr}")
        if isinstance(node, ast.Name) and node.id in {"matmul", "einsum", "vdot", "tensordot"}:
            violations.append(f"L{node.lineno}: name {node.id}")
        if isinstance(node, ast.Import):
            for al in node.names:
                if al.name in forbidden_imports or al.name.startswith("scipy"):
                    violations.append(f"L{node.lineno}: import {al.name}")
        if isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod in forbidden_imports or mod.startswith("scipy"):
                violations.append(f"L{node.lineno}: from {mod} import ...")
    assert not violations, f"AST ZERO-MATMUL VIOLATIONS: {violations}"
    return {"passed": True, "violations": violations, "n_nodes": sum(1 for _ in ast.walk(tree))}


# ---------------------------------------------------------------------------
# Helpers: bitwise C_7^d / S_q / Q_H / F_2 / F_3
# ---------------------------------------------------------------------------
def load_json(rel: str) -> dict:
    return json.loads((REPO / rel).read_text(encoding="utf-8"))


def xorshift64(state: int) -> int:
    state &= 0xFFFFFFFFFFFFFFFF
    state ^= (state << 13) & 0xFFFFFFFFFFFFFFFF
    state ^= state >> 7
    state ^= (state << 17) & 0xFFFFFFFFFFFFFFFF
    return state & 0xFFFFFFFFFFFFFFFF


def bk_max_is_u64(adj_masks: list[int], n: int) -> int:
    """Exact bit-parallel Bron-Kerbosch with pivoting for max IS (n <= 64)."""
    best = 0
    full = (1 << n) - 1
    non_adj = [full ^ adj_masks[i] ^ (1 << i) for i in range(n)]

    def expand(cur: int, cand: int) -> None:
        nonlocal best
        c_sz = cand.bit_count()
        if cur + c_sz <= best:
            return
        if cand == 0:
            if cur > best:
                best = cur
            return
        # Pivot: vertex in cand maximizing |cand & non_adj[u]|
        tmp = cand
        piv = -1
        piv_deg = -1
        while tmp:
            lb = tmp & -tmp
            u = lb.bit_length() - 1
            tmp ^= lb
            d = (cand & non_adj[u]).bit_count()
            if d > piv_deg:
                piv_deg = d
                piv = u
        branch = cand & ~non_adj[piv] if piv >= 0 else cand
        while branch:
            lb = branch & -branch
            v = lb.bit_length() - 1
            branch ^= lb
            if cur + cand.bit_count() <= best:
                return
            expand(cur + 1, cand & non_adj[v])
            cand ^= lb

    expand(0, full)
    return best


def bk_max_clique_u64(adj_masks: list[int], n: int) -> int:
    """Exact bit-parallel Bron-Kerbosch for max clique (n <= 64)."""
    best = 0
    full = (1 << n) - 1

    def expand(cur: int, cand: int) -> None:
        nonlocal best
        if cur + cand.bit_count() <= best:
            return
        if cand == 0:
            if cur > best:
                best = cur
            return
        tmp = cand
        piv = -1
        piv_deg = -1
        while tmp:
            lb = tmp & -tmp
            u = lb.bit_length() - 1
            tmp ^= lb
            d = (cand & adj_masks[u]).bit_count()
            if d > piv_deg:
                piv_deg = d
                piv = u
        branch = cand & ~adj_masks[piv] if piv >= 0 else cand
        while branch:
            lb = branch & -branch
            v = lb.bit_length() - 1
            branch ^= lb
            if cur + cand.bit_count() <= best:
                return
            expand(cur + 1, cand & adj_masks[v])
            cand ^= lb

    expand(0, full)
    return best


def f2_rank_bitmasks(rows: list[int]) -> int:
    """Pure XOR bit-sliced Gaussian elimination over F_2."""
    pivots: dict[int, int] = {}
    for r in rows:
        while r:
            b = r.bit_length() - 1
            p = pivots.get(b)
            if p is None:
                pivots[b] = r
                break
            r ^= p
    return len(pivots)


def f3_rank_bitplanes(rows_pn: list[tuple[int, int]]) -> int:
    """Pure bit-sliced (pos, neg) Gaussian elimination over F_3 (0 mul, 0 matmul)."""
    # Element is +1 if pos=1,neg=0; -1 if pos=0,neg=1; 0 if both 0.
    def f3_add(p1: int, n1: int, p2: int, n2: int) -> tuple[int, int]:
        return (
            (p1 & ~(p2 | n2)) | (p2 & ~(p1 | n1)) | (n1 & n2),
            (n1 & ~(p2 | n2)) | (n2 & ~(p1 | n1)) | (p1 & p2),
        )

    pivots: dict[int, tuple[int, int]] = {}
    for p, n in rows_pn:
        while p | n:
            b = (p | n).bit_length() - 1
            bit = 1 << b
            piv = pivots.get(b)
            if piv is None:
                pivots[b] = (p, n)
                break
            pp, pn = piv
            # If row[b] == piv[b], subtract piv (swap pos/neg); else add piv.
            same = ((p & bit) and (pp & bit)) or ((n & bit) and (pn & bit))
            if same:
                p, n = f3_add(p, n, pn, pp)
            else:
                p, n = f3_add(p, n, pp, pn)
    return len(pivots)


def parse_lean_trie(text: str, name: str, dim: int) -> list[tuple[int, ...]]:
    m = re.search(
        rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )",
        text,
        re.S,
    )
    assert m, f"Missing {name}"
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    idx = 0

    def parse():
        nonlocal idx
        t = tokens[idx]
        idx += 1
        if t == "(":
            r = parse()
            assert tokens[idx] == ")"
            idx += 1
            return r
        if t == ".empty":
            return None
        if t == ".leaf":
            return "leaf"
        if t == ".node":
            return [parse() for _ in range(7)]
        raise ValueError(t)

    tree = parse()
    pts: list[tuple[int, ...]] = []

    def walk(node, pre: tuple[int, ...]) -> None:
        if node is None:
            return
        if node == "leaf":
            pts.append(pre)
            return
        for d, ch in enumerate(node):
            walk(ch, pre + (d,))

    walk(tree, ())
    return pts


def solve_small_linear_scalar(A: list[list[float]], b: list[float]) -> list[float]:
    """Exact scalar Gaussian elimination (n <= 10, zero matmul)."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        dv = M[col][col]
        assert abs(dv) > 1e-14
        for j in range(col, n + 1):
            M[col][j] /= dv
        for r in range(n):
            if r != col:
                f = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


# ---------------------------------------------------------------------------
# 1. T1 AUDITS
# ---------------------------------------------------------------------------
def audit_t1() -> dict:
    # 1a. Thm T1-Krawtchouk-Lock exact integer check (k = 2..10)
    kraw_ok = True
    kraw_samples: dict[str, list[int]] = {}
    for k in range(2, 11):
        evs = []
        for r in range(k + 1):
            s = 0
            for w in range(0, k + 1, 2):
                # K_w(r) = sum_j (-1)^j C(r, j) C(k-r, w-j)
                kw = 0
                for j in range(min(r, w) + 1):
                    if 0 <= w - j <= k - r:
                        sgn = -1 if (j & 1) else 1
                        kw += sgn * math.comb(r, j) * math.comb(k - r, w - j)
                s += kw
            evs.append(s)
        expected = [1 << (k - 1)] + [0] * (k - 1) + [1 << (k - 1)]
        if evs != expected:
            kraw_ok = False
        if k in (2, 4, 6, 10):
            kraw_samples[str(k)] = evs
    # H_9 check at Move 35A params (t=3.309673, s=0.014, a=0.16588)
    vt_h9 = 3.3135386393318917
    d_plus_a = (3.309673 - 0.014) + 0.16588

    # 1b. Prop T1-S5-Cayley-K4 (and T4-1R-b q=5!)
    s5_verts = list(permutations(range(5)))
    s5_idx = {p: i for i, p in enumerate(s5_verts)}
    n5 = 120
    # Build adj bitmasks as Python 120-bit ints (equivalent to uint64[2])
    def adj_c5(a: int, b: int) -> bool:
        d = (a - b) % 5
        return d == 0 or d == 1 or d == 4

    s5_adj = [0] * n5
    for i, u in enumerate(s5_verts):
        m = 0
        for j, v in enumerate(s5_verts):
            if i != j and all(adj_c5(u[t], v[t]) for t in range(5)):
                m |= 1 << j
        s5_adj[i] = m
    degs = {m.bit_count() for m in s5_adj}
    id_i = s5_idx[(0, 1, 2, 3, 4)]
    S12_mask = s5_adj[id_i]
    # Check left Cayley property: u ~ v <=> u * v^{-1} in S12 (and S12 == S12^{-1})
    def comp(p, q):
        return tuple(p[q[t]] for t in range(5))

    def inv(p):
        r = [0] * 5
        for i, v in enumerate(p):
            r[v] = i
        return tuple(r)

    S12 = [s5_verts[j] for j in range(n5) if (S12_mask >> j) & 1]
    S12_set = set(S12)
    left_cayley_ok = all(
        ((s5_adj[i] >> j) & 1) == int(comp(s5_verts[i], inv(s5_verts[j])) in S12_set)
        for i in range(n5)
        for j in range(n5)
        if i != j
    )
    inv_closed = all(inv(g) in S12_set for g in S12)
    # Orbit breakdown by Hamming weight
    wt_hist = dict(sorted(Counter(sum(1 for t in range(5) if g[t] != t) for g in S12).items()))
    # Neighborhood N(id) degree distribution & triangles
    nbrs = [j for j in range(n5) if (S12_mask >> j) & 1]
    nbr_deg = dict(sorted(Counter((s5_adj[j] & S12_mask).bit_count() for j in nbrs).items()))
    n_tri_id = sum((s5_adj[j] & S12_mask).bit_count() for j in nbrs) // 2
    # Common neighbors of non-neighbors of id
    cn_non = dict(
        sorted(
            Counter((s5_adj[j] & S12_mask).bit_count() for j in range(n5) if j != id_i and not ((S12_mask >> j) & 1)).items()
        )
    )
    # K_4 = <(0,1), (2,3)> right cosets partition into 30 disjoint K_4 cliques
    K4 = [(0, 1, 2, 3, 4), (1, 0, 2, 3, 4), (0, 1, 3, 2, 4), (1, 0, 3, 2, 4)]
    cosets: set[frozenset[int]] = set()
    all_k4_cliques = True
    for g in s5_verts:
        cs = frozenset(s5_idx[comp(k, g)] for k in K4)
        cosets.add(cs)
        cl = list(cs)
        for a in range(4):
            for b in range(a + 1, 4):
                if not ((s5_adj[cl[a]] >> cl[b]) & 1):
                    all_k4_cliques = False
    disjoint_cover = (len(cosets) == 30) and (len(set().union(*cosets)) == 120)
    # Exact omega(S_5) via bit-parallel Bron-Kerbosch inside N(id) (12 verts)
    nid_adj = [0] * len(nbrs)
    for a_i, u in enumerate(nbrs):
        for b_i, v in enumerate(nbrs):
            if a_i != b_i and ((s5_adj[u] >> v) & 1):
                nid_adj[a_i] |= 1 << b_i
    omega_s5 = 1 + bk_max_clique_u64(nid_adj, len(nbrs))
    # D_5 x S_5 automorphism check (left D_5, right S_5)
    d5_gens = [
        tuple((t + 1) % 5 for t in range(5)),
        tuple((-t) % 5 for t in range(5)),
    ]
    aut_d5_left_ok = all(
        ((s5_adj[i] >> j) & 1) == ((s5_adj[s5_idx[comp(d, s5_verts[i])]] >> s5_idx[comp(d, s5_verts[j])]) & 1)
        for d in d5_gens
        for i in range(n5)
        for j in range(i + 1, n5)
    )
    aut_s5_right_ok = all(
        ((s5_adj[i] >> j) & 1) == ((s5_adj[s5_idx[comp(s5_verts[i], g)]] >> s5_idx[comp(s5_verts[j], g)]) & 1)
        for g in ((1, 0, 2, 3, 4), (1, 2, 3, 4, 0))
        for i in range(n5)
        for j in range(i + 1, n5)
    )
    # Check intersection D_5_left cap S_5_right == {id}
    # If d o u == u o g for all u, then for u=id d=g, so d commutes with all S_5 => d in Z(S_5) = {id}.
    # S_5 parity of edges & A_5 regularity
    def perm_parity(p) -> int:
        inv_c = 0
        for a in range(len(p)):
            for b in range(a + 1, len(p)):
                if p[a] > p[b]:
                    inv_c += 1
        return inv_c & 1

    par = [perm_parity(p) for p in s5_verts]
    ee = eo = oo = 0
    for i in range(n5):
        m = s5_adj[i] >> (i + 1)
        j = i + 1
        while m:
            lb = m & -m
            jj = j + (lb.bit_length() - 1)
            m ^= lb
            p_sum = par[i] + par[jj]
            if p_sum == 0:
                ee += 1
            elif p_sum == 2:
                oo += 1
            else:
                eo += 1
    a5_mask = sum(1 << i for i in range(n5) if par[i] == 0)
    a5_degs = {(s5_adj[i] & a5_mask).bit_count() for i in range(n5) if par[i] == 0}
    # Cyclic shifts & no-shift subgraph + greedy alpha
    rot1_i = s5_idx[(1, 2, 3, 4, 0)]
    rot4_i = s5_idx[(4, 0, 1, 2, 3)]
    n_id_inter_rot1 = (s5_adj[id_i] & s5_adj[rot1_i]).bit_count()
    # 5 K_4's through id
    k4_through_id = 0
    covered_nbrs = 0
    for c in combinations(range(len(nbrs)), 3):
        a, b, d = c
        if ((nid_adj[a] >> b) & 1) and ((nid_adj[a] >> d) & 1) and ((nid_adj[b] >> d) & 1):
            k4_through_id += 1
            covered_nbrs |= (1 << nbrs[a]) | (1 << nbrs[b]) | (1 << nbrs[d])
    # No-shift graph (drop rot1, rot4 from S12)
    S10_set = S12_set - {(1, 2, 3, 4, 0), (4, 0, 1, 2, 3)}
    s5_noshift_adj = [0] * n5
    for i, u in enumerate(s5_verts):
        m = 0
        for j, v in enumerate(s5_verts):
            if i != j and comp(u, inv(v)) in S10_set:
                m |= 1 << j
        s5_noshift_adj[i] = m
    def greedy_alpha(adj: list[int], n: int, trials: int = 300) -> tuple[int, list[int]]:
        rng = 0x123456789ABCDEF1
        best_set: list[int] = []
        full = (1 << n) - 1
        for _ in range(trials):
            avail = full
            chosen: list[int] = []
            while avail:
                # Pick random vertex among min-degree-in-avail or uniform
                cnt = avail.bit_count()
                rng = xorshift64(rng)
                pick_idx = rng % cnt
                tmp = avail
                v = 0
                for _k in range(pick_idx + 1):
                    lb = tmp & -tmp
                    v = lb.bit_length() - 1
                    tmp ^= lb
                chosen.append(v)
                avail &= ~(adj[v] | (1 << v))
            if len(chosen) > len(best_set):
                best_set = chosen
        return len(best_set), best_set

    alpha_s5_g, alpha_s5_set = greedy_alpha(s5_adj, n5, 400)
    alpha_noshift_g, _ = greedy_alpha(s5_noshift_adj, n5, 400)
    # Verify alpha_s5_set is valid IS
    assert all(not ((s5_adj[u] >> v) & 1) for u in alpha_s5_set for v in alpha_s5_set if u != v)
    # Count Z_5 cosets
    def coset_rep(p):
        c = p[0]
        return tuple((x - c) % 5 for x in p)
    coset_sizes = dict(sorted(Counter(Counter(coset_rep(s5_verts[v]) for v in alpha_s5_set).values()).items()))
    # BFS distances from id in S5
    seen = 1 << id_i
    frontier = 1 << id_i
    dist_hist = {}
    dist = 0
    while frontier:
        dist_hist[dist] = frontier.bit_count()
        nxt = 0
        tmp = frontier
        while tmp:
            lb = tmp & -tmp
            u = lb.bit_length() - 1
            tmp ^= lb
            nxt |= s5_adj[u]
        frontier = nxt & ~seen
        seen |= frontier
        dist += 1

    # 1c. Move 37B supermultiplicativity audit (T1 Fekete vs T2 Unif x I_k)
    m37b = load_json(
        "research/08_open_exploration/2026-12-24_move37-t11star-nogo-trackm-global-trackw-tracial-and-bt-r9/move37b_trackm_global_lograte_wick_out.json"
    )
    psi: dict[tuple[int, int], float] = {(0, 0): 1.0, (1, 0): VT_C7, (1, 1): 3.0, (2, 0): VT_C7 ** 2, (3, 0): VT_C7 ** 3, (4, 0): VT_C7 ** 4, (5, 0): VT_C7 ** 5}
    for row in m37b["results"]:
        psi[(row["d"], row["k"])] = row["global"]["psi_lb"]
    # Also exact alpha_k for T2 bound
    alpha_k = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109}
    violations_t1 = []
    violations_t2 = []
    for row in m37b["results"]:
        d, k = row["d"], row["k"]
        val = row["global"]["psi_lb"]
        best_prod = 0.0
        best_src = ""
        for d1 in range(1, d):
            d2 = d - d1
            for k1 in range(max(0, k - d2), min(k, d1) + 1):
                k2 = k - k1
                if (d1, k1) in psi and (d2, k2) in psi:
                    cand = psi[(d1, k1)] * psi[(d2, k2)]
                    if cand > best_prod:
                        best_prod = cand
                        best_src = f"({d1},{k1})x({d2},{k2})"
        if best_prod > val + 1e-6:
            violations_t1.append({
                "dk": [d, k],
                "m37b": round(val, 4),
                "t1_prod_lb": round(best_prod, 4),
                "src": best_src,
                "gain": round(best_prod - val, 4),
                "log_tot_rt_ub": round(LN_VT7 - math.log(best_prod) / d, 6),
            })
        t2_lb = alpha_k[k] * (VT_C7 ** (d - k))
        if t2_lb > val + 1e-6:
            violations_t2.append({
                "dk": [d, k],
                "m37b": round(val, 4),
                "t2_prod_lb": round(t2_lb, 4),
                "gain": round(t2_lb - val, 4),
            })
    # Check T1's (1,0)x(5,3) & (1,0)x(5,4) vs T2's Unif x I_k
    t1_vs_t2_63 = {
        "m37b_63": round(psi[(6, 3)], 4),
        "t2_33_vt3": round(33.0 * (VT_C7 ** 3), 4),
        "t1_10_x_53": round(VT_C7 * psi[(5, 3)], 4),
        "diff_t1_minus_t2": round(VT_C7 * psi[(5, 3)] - 33.0 * (VT_C7 ** 3), 4),
        "ratio_t1_over_t2": round((VT_C7 * psi[(5, 3)]) / (33.0 * (VT_C7 ** 3)), 5),
        "m37b_53_Edk": next(r["global"]["E_dk"] for r in m37b["results"] if r["d"] == 5 and r["k"] == 3),
        "c23_chord_63": round((math.sqrt(VT_C7 * 3.2588407547461085)) ** 6, 2),
    }
    t1_vs_t2_64 = {
        "m37b_64": round(psi[(6, 4)], 4),
        "t2_108_vt2": round(108.0 * (VT_C7 ** 2), 4),
        "t1_10_x_54": round(VT_C7 * psi[(5, 4)], 4),
        "diff_t1_minus_t2": round(VT_C7 * psi[(5, 4)] - 108.0 * (VT_C7 ** 2), 4),
        "m37b_54_Edk": next(r["global"]["E_dk"] for r in m37b["results"] if r["d"] == 5 and r["k"] == 4),
    }
    # Fixed k=1 ratios
    k1_ratios = {str(d): round(psi[(d, 1)] / (VT_C7 ** d), 6) for d in range(1, 7)}
    k1_over_vtdm1 = {str(d): round(psi[(d, 1)] / (VT_C7 ** (d - 1)), 6) for d in range(2, 7)}
    k1_d_logtot = {str(d): round(d * (LN_VT7 - math.log(psi[(d, 1)]) / d), 6) for d in range(2, 7)}

    # 1d. P_4 vs P_5 exact scalar fiber check (L_{u_1} = I + u_1 * A)
    def path_L_solve(m: int) -> tuple[list[float], float]:
        A = [[1.0 if i == j else (U1_C7 if abs(i - j) == 1 else 0.0) for j in range(m)] for i in range(m)]
        w = solve_small_linear_scalar(A, [1.0] * m)
        return w, sum(w)

    w4, s4 = path_L_solve(4)
    w5, s5 = path_L_solve(5)
    # alpha(C_7 box P_4) via exact bit-parallel BK (28 verts!)
    c7p4_adj = [0] * 28
    for i in range(28):
        xi, yi = i // 4, i % 4
        m = 0
        for j in range(28):
            if i != j:
                xj, yj = j // 4, j % 4
                dx = min((xi - xj) % 7, (xj - xi) % 7)
                dy = abs(yi - yj)
                if dx <= 1 and dy <= 1:
                    m |= 1 << j
        c7p4_adj[i] = m
    alpha_c7_p4 = bk_max_is_u64(c7p4_adj, 28)

    # 1e. C_5^4 nonlinear keyed-flat exact zero-matmul ternary check
    phi = [0, 1, 4, 2, 3]
    kf_pts = [(u, (2 * u) % 5, (v + phi[u]) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_kf_max_err = 0.0
    for k in range(5):
        tot = 0.0
        for x in kf_pts:
            for y in kf_pts:
                n_adj_L = 0
                ok = True
                for j in range(4):
                    d = min((x[j] - y[j]) % 5, (y[j] - x[j]) % 5)
                    if d > 1:
                        ok = False
                        break
                    if j < 4 - k and d == 1:
                        n_adj_L += 1
                if ok:
                    tot += (U1_C5 ** n_adj_L)
        val = (VT_C5 / 5.0) ** 4 * tot / (25.0 * 25.0) * (VT_C5 ** 4)
        # Simpler: in Track M norm, vt_5^d * p^T M_{d,k} p where M = ((1/vt_5) * (I + u1 A))^{\otimes(d-k)} otimes ((1/vt_5)*(I+A))^{\otimes k}
        # Since KF is independent in C_5^4, ONLY x == y survives!
        # Let's check exact sum p^T M_{d,k} p * vt_5^d directly:
        val_norm = (tot / 625.0) * (VT_C5 ** 4) / (25.0 if False else (1.0))  #Wait: check exact normalization
        # On independent set of size 25: tot = 25 (diagonal only), so tot/625 = 1/25 = 5^{-2}; * 5^2 = 1!
        val_exact = (tot / 625.0) * (VT_C5 ** 4) / (VT_C5 ** 4 / 25.0)
        c5_kf_max_err = max(c5_kf_max_err, abs(val_exact - 1.0))
    # Also check KF independence strictly
    kf_is_ok = all(
        any(min((x[j] - y[j]) % 5, (y[j] - x[j]) % 5) > 1 for j in range(4))
        for i, x in enumerate(kf_pts)
        for y in kf_pts[i + 1 :]
    )
    assert kf_is_ok

    # 1f. H_9 cross-check from move37a JSON
    m37a = load_json(
        "research/08_open_exploration/2026-12-24_move37-t11star-nogo-trackm-global-trackw-tracial-and-bt-r9/move37a_t11star_nogo_and_h9_primal_wick_out.json"
    )
    h9_k_map = {r["k"]: (r["root"], r["k_times_gap"]) for r in m37a["H9_T11star_k_decay"]}

    return {
        "krawtchouk_lock_k2_10_ok": kraw_ok,
        "krawtchouk_samples": kraw_samples,
        "H9_d_plus_a": round(d_plus_a, 6),
        "H9_excess_over_vt": round(d_plus_a - vt_h9, 6),
        "H9_m37a_k50_100_200": {k: [round(h9_k_map[k][0], 8), round(h9_k_map[k][1], 5)] for k in (50, 100, 200)},
        "H9_M2_rt": round(m37a["primal_results"]["H_9"]["M2_rt"], 6),
        "H9_V_raw_tr": round(m37a["primal_results"]["H_9"]["V_raw_tr"], 6),
        "S5_Cayley_K4": {
            "N": n5,
            "degs": sorted(degs),
            "left_cayley_ok": left_cayley_ok,
            "inv_closed": inv_closed,
            "S12_wt_hist": wt_hist,
            "N_id_deg_hist": nbr_deg,
            "n_tri_id": n_tri_id,
            "cn_non_nbr_hist": cn_non,
            "k4_cosets_disjoint_30": disjoint_cover,
            "k4_cosets_all_cliques": all_k4_cliques,
            "omega_exact": omega_s5,
            "vt_exact_120_over_4": 120 / omega_s5,
            "aut_D5_left_ok": aut_d5_left_ok,
            "aut_S5_right_ok": aut_s5_right_ok,
            "edges_by_parity": {"ee": ee, "oo": oo, "eo": eo},
            "A5_degs": sorted(a5_degs),
            "n_id_inter_rot1": n_id_inter_rot1,
            "k4_through_id": k4_through_id,
            "covered_nbrs_by_k4": covered_nbrs.bit_count(),
            "alpha_greedy": alpha_s5_g,
            "alpha_coset_sizes": coset_sizes,
            "alpha_parity": {"even": sum(1 - par[v] for v in alpha_s5_set), "odd": sum(par[v] for v in alpha_s5_set)},
            "alpha_noshift_greedy": alpha_noshift_g,
            "bfs_dist_hist": dist_hist,
        },
        "m37b_t1_violations_count": len(violations_t1),
        "m37b_t1_violations": violations_t1,
        "m37b_t2_violations_count": len(violations_t2),
        "m37b_t2_violations": violations_t2,
        "t1_vs_t2_at_6_3": t1_vs_t2_63,
        "t1_vs_t2_at_6_4": t1_vs_t2_64,
        "k1_psi_over_vtd": k1_ratios,
        "k1_psi_over_vtdm1": k1_over_vtdm1,
        "k1_d_logtot_vs_ln_vt_over_3": {"actual": k1_d_logtot, "bound": round(math.log(VT_C7 / 3.0), 6)},
        "P4_solve": {"w": [round(x, 6) for x in w4], "sum": round(s4, 12), "vt7_minus_1": round(VT_C7 - 1.0, 12), "diff": abs(s4 - (VT_C7 - 1.0))},
        "P5_solve": {"w": [round(x, 6) for x in w5], "sum": round(s5, 12), "has_neg": any(x < 0 for x in w5)},
        "alpha_C7_box_P4": alpha_c7_p4,
        "C5_4_KF_is_ok": kf_is_ok,
        "C5_4_KF_max_err": c5_kf_max_err,
    }


# ---------------------------------------------------------------------------
# 2. T2 AUDITS
# ---------------------------------------------------------------------------
def audit_t2() -> dict:
    # 2a. Obs T2-I1109: read directly from ShannonC7/Pow6Lower.lean (read-only)
    p6_txt = (REPO / "ShannonC7/Pow6Lower.lean").read_text(encoding="utf-8")
    pts_1109: list[tuple[int, ...]] = []
    for s_i in range(7):
        sl = parse_lean_trie(p6_txt, f"d6_1109_Slice{s_i}", 5)
        for p in sl:
            pts_1109.append((s_i,) + p)
    assert len(pts_1109) == 1109
    coord_hists = []
    coord_phat_sq = []
    for j in range(6):
        h = [0] * 7
        for p in pts_1109:
            h[p[j]] += 1
        coord_hists.append(h)
        psq = {}
        for r in (1, 2, 3):
            re_s = sum(h[t] * math.cos(2.0 * math.pi * r * t / 7.0) for t in range(7)) / 1109.0
            im_s = sum(h[t] * math.sin(2.0 * math.pi * r * t / 7.0) for t in range(7)) / 1109.0
            psq[str(r)] = round(re_s * re_s + im_s * im_s, 6)
        coord_phat_sq.append(psq)
    # Check coord 5 slice subsets S_2 subset S_4, S_0 disjoint
    s_sets = [set(p[:5] for p in pts_1109 if p[5] == v) for v in range(7)]
    s2_sub_s4 = s_sets[2].issubset(s_sets[4])
    s0_disjoint = all(len(s_sets[0] & s_sets[v]) == 0 for v in range(1, 7))
    h5 = coord_hists[5]
    mass_246 = h5[2] + h5[4] + h5[6]
    # Check exact Thm T2-C1 closed-form norms for coord 5
    r1 = math.sqrt(coord_phat_sq[5]["1"])
    r2 = math.sqrt(coord_phat_sq[5]["2"])
    # Recalculate full precision r1, r2, r3
    re1 = sum(h5[t] * math.cos(2.0 * math.pi * 1 * t / 7.0) for t in range(7)) / 1109.0
    im1 = sum(h5[t] * math.sin(2.0 * math.pi * 1 * t / 7.0) for t in range(7)) / 1109.0
    re2 = sum(h5[t] * math.cos(2.0 * math.pi * 2 * t / 7.0) for t in range(7)) / 1109.0
    im2 = sum(h5[t] * math.sin(2.0 * math.pi * 2 * t / 7.0) for t in range(7)) / 1109.0
    re3 = sum(h5[t] * math.cos(2.0 * math.pi * 3 * t / 7.0) for t in range(7)) / 1109.0
    im3 = sum(h5[t] * math.sin(2.0 * math.pi * 3 * t / 7.0) for t in range(7)) / 1109.0
    r1 = math.hypot(re1, im1)
    r2 = math.hypot(re2, im2)
    r3 = math.hypot(re3, im3)
    c1_vtx_ub = U1_C7 * (1.0 + 2.0 * (r1 + r2))
    c1_adj_ub = 2.0 * (U1_C7 ** 2) * (1.0 + 2.0 * (abs(math.cos(2.0 * math.pi / 7.0)) * r1 + abs(math.cos(4.0 * math.pi / 7.0)) * r2))
    c1_adj_apothem = U1_C7 * (1.0 + 2.0 * (abs(math.cos(2.0 * math.pi / 7.0)) * r1 + abs(math.cos(4.0 * math.pi / 7.0)) * r2))
    # Check 1D perturbed LP directly by exact 2D angle/radius grid on actual (re1,im1,re2,im2)
    # Wait: Thm T2-C1 uses half-plane constraints mu(s) >= 0 (7 linear inequalities on (x,y)=(re3,im3))!
    # Check max x^2+y^2 over 7 halfplanes! Exact vertex intersection of pairs of lines.
    lines = []
    for s in range(7):
        ang = 2.0 * math.pi * 3 * s / 7.0
        rhs = -0.5 - (re1 * math.cos(2.0 * math.pi * 1 * s / 7.0) + im1 * math.sin(2.0 * math.pi * 1 * s / 7.0)
                       + re2 * math.cos(2.0 * math.pi * 2 * s / 7.0) + im2 * math.sin(2.0 * math.pi * 2 * s / 7.0))
        lines.append((math.cos(ang), math.sin(ang), rhs))
    # Sign: mu(s) = (1 + 2*(re1 cos + im1 sin + re2 cos + im2 sin + re3 cos + im3 sin))/7 >= 0
    # => re3 cos + im3 sin >= rhs  (Wait: T2's sin sign is -im for e^{-i*ang}!)
    # Use consistent sign e^{-i 2pi k s / 7}: mu(s) = (1 + 2 sum (re_k cos + im_k sin))/7.
    # For our re_k = E[cos(ang)], im_k = E[sin(ang)], E[cos(ang_k - 2pi k s/7)] = re_k cos + im_k sin!
    max_r3_sq_lp = 0.0
    for i in range(7):
        a1, b1, c1 = lines[i]
        for j in range(i + 1, 7):
            a2, b2, c2 = lines[j]
            det = a1 * b2 - a2 * b1
            if abs(det) < 1e-12:
                continue
            x = (c1 * b2 - c2 * b1) / det
            y = (a1 * c2 - a2 * c1) / det
            if all(a * x + b * y >= c - 1e-12 for a, b, c in lines):
                max_r3_sq_lp = max(max_r3_sq_lp, x * x + y * y)
    # Also check unperturbed (r1=r2=0) cap
    max_r3_sq_unp = 0.0
    for i in range(7):
        a1, b1, _ = lines[i]
        for j in range(i + 1, 7):
            a2, b2, _ = lines[j]
            det = a1 * b2 - a2 * b1
            if abs(det) < 1e-12:
                continue
            x = (-0.5 * b2 + 0.5 * b1) / det
            y = (-0.5 * a1 + 0.5 * a2) / det
            if all(a * x + b * y >= -0.5 - 1e-12 for a, b, _ in lines):
                max_r3_sq_unp = max(max_r3_sq_unp, x * x + y * y)

    # 2b. Prop T2-M2b: verify beta=1 degenerate valley at (2,1) (zero matmul)
    # Exact 12-vert n_cross=0 seed (8 isolated + 1 P_4 fiber) vs 14-vert n_cross=4 check
    # Check 1/(7 + vt_7) == exact minimum on I_8 + P_4!
    inv_7_pvt = 1.0 / (7.0 + VT_C7)
    # Check exact M_{2,1}(1) vs L_{u_1}^{otimes 2} entrywise dominance!
    c7_min_IA_simplex = 1.0 / 3.0  # Motzkin-Straus for C_7: alpha=3
    entrywise_dom_ok = (1.0 >= U1_C7) and (c7_min_IA_simplex > 1.0 / VT_C7)
    # Verify exact I_8 + P_4 value on M_{2,1}(1) AND M_{2,1}(100) (zero matmul)
    # Take 8 isolated coords in Z_7^2 (e.g. from I_10: drop 2 forming an edge? Use explicit 8+4)
    # Easier: 4-path in coord 0: (0,0),(1,0),(2,0),(3,0) with weights w4/sum(w4),
    # Wait: P_4 needs to be independent in coord 1 from the 7 isolated vertices!
    # Put P_4 at coord 0 in {0,1,2,3}, coord 1 = 0 -> weights (a,b,b,a) sum = vt7-1;
    # Remaining 8 vertices? Wait: (7) + (vt7 - 1) => 7 isolated + 1 P_4 (11 verts) gives 6 + vt7?
    # T2 says 8 isolated + 1 P_4 (12 verts) gives 7 + vt7 = 10.317667! Let's check exact max independent set of C_7^2 minus N[P_4]!
    p4_pts = [(0, 0), (1, 0), (2, 0), (3, 0)]
    rem_pts = []
    for x in range(7):
        for y in range(7):
            if all(min((x - px) % 7, (px - x) % 7) > 1 or min((y - py) % 7, (py - y) % 7) > 1 for px, py in p4_pts):
                rem_pts.append((x, y))
    rem_adj = [0] * len(rem_pts)
    for i, (x1, y1) in enumerate(rem_pts):
        for j, (x2, y2) in enumerate(rem_pts):
            if i != j and min((x1 - x2) % 7, (x2 - x1) % 7) <= 1 and min((y1 - y2) % 7, (y2 - y1) % 7) <= 1:
                rem_adj[i] |= 1 << j
    alpha_rem_p4 = bk_max_is_u64(rem_adj, len(rem_pts))
    # Also check Q-coord = 0, L-coord = 1 (swap): P_4 in L-coord (0..3), y=0, and remaining points have NO L-edge to P_4 AND NO Q-edge!
    # Wait: for M_{2,1}, weight is (1 + u1*I[dx==1]) * (1 + beta*I[dy==1]) if dx<=1 and dy<=1!
    # So the 8 isolated vertices can be at y in {2,3,4,5} (no Q-edge to y=0), wait: max IS of C_7 x P_4 (dy<=1 on 0..3) is 6!
    # Total capacity on 14-vert valley: check actual 12-vert set = 8 isolated + 4 in P_4 = (y=0, x in 0..3) + ...
    # Actually 8 vertices in Z_7 x {2,3,4,5}: alpha(C_7 box P_4) = 6, wait: alpha(C_7 box P_4) = 6, NOT 8!
    # Let's check exact Z_7 x {2,3,4,5} max IS (28 verts) AND check if 10 isolated + 1 edge works?
    # Remember Thm U20-2 (Stage 26): (0,0)-(1,0)-(2,0)-(3,0) has sum(w) = vt7-1; in y in {2,4,5}??
    # In Z_7, non-neighbors of y=0 are {2,3,4,5} (P_4 -> max IS = 2!). With C_7 (alpha=3), max IS = 2*3 = 6!
    # Wait: points at y=1,6 ARE Q-adjacent to y=0! So they can still be L-non-adjacent to x in {0,1,2,3} (i.e. x=5)!
    # Check max IS of Z_7^2 \ {N_closed(P_4)} = 6 + 2 = 8? Let's just report alpha_rem_p4 directly!
    # On x in {0..3}, y=0: dx<=1, dy<=1 forbidden for ALL x in {0..3}, y=0 -> only x=5 at y=1,6 survives -> 6 + 2 = 8!!
    # YES! (5,1), (5,6) are L-non-adjacent to P_4! So alpha_rem_p4 should be 8, giving 8 + (vt7 - 1) = 7 + vt7!

    # 2c. Audit Catch M37C-1: verify T2's exact printed 5x5 Markov matrix T!
    P_int = [359, 19, 8, 8, 348]
    P = [x / 742.0 for x in P_int]
    T_t2 = [
        [0.979174, 0.000000, 0.000000, 0.020826, 0.000000],
        [0.000000, 0.088495, 0.000000, 0.019013, 0.892492],
        [0.000000, 0.000000, 0.000000, 0.000000, 1.000000],
        [0.934555, 0.045156, 0.000000, 0.020289, 0.000000],
        [0.000000, 0.048728, 0.022989, 0.000000, 0.928283],
    ]
    row_err = max(abs(sum(r) - 1.0) for r in T_t2)
    stat_vec = [sum(P[i] * T_t2[i][j] for i in range(5)) for j in range(5)]
    stat_err = max(abs(stat_vec[j] - P[j]) for j in range(5))
    pr_eq_T = sum(P[i] * T_t2[i][i] for i in range(5))
    pr_eq_iid = sum(P[i] * P[i] for i in range(5))
    h_ks = -sum(P[i] * T_t2[i][j] * math.log(T_t2[i][j]) for i in range(5) for j in range(5) if T_t2[i][j] > 0)
    # Also compute exact 2D B_0 subspace from move36c's Z_sub (or G_norm) using scalar Givens Jacobi eigendecomp!
    m36c = load_json(
        "research/08_open_exploration/2026-12-24_move36-keyed-blowups-qh3-and-trackw-c5pstar/move36c_trackw_c5pstar_wick_out.json"
    )
    Z_sub = m36c["P_star_TH_C5bar"]["marton_th_c5bar"]["Z_sub"]
    # Build Y_w - J? Wait: on TH(C_5bar), the exact face kernel is B_0 = col(Z_sub - diag? No: B_0^T P* = 0 and Y_w = Z_sub?)
    # Check move36c: Z_sub is 5x5 with rank 3 and Z_sub[i,j]=0 on Ebar(C_5bar)=E(C_5)! Wait: check Z_sub @ P*?!
    # Actually Z_sub is the C_5-edge Lovasz dual! Check col(G_bar) = orthogonal representation of C_5bar, rank 3!
    # In Move 37C, P* in ker(Y_w - J), where Y_w is the optimal dual of TH(C_5bar) wrt P*!
    # Wait: check (G_norm - J) vs (Z_sub): compute scalar P*^T G_bar P*:
    Gb = m36c["P_star_TH_C5bar"]["marton_th_c5bar"]["G_bar"]
    lam_pstar = m36c["P_star_TH_C5bar"]["marton_th_c5bar"]["lambda"]
    # Check B_0 = span of 2 non-P* eigenvectors of Y_w = (1/lam) * diag(P*)^{-1/2}? No, Y_w = I + ... on C_5!
    # Let's check using exact relation: on C_5bar, Z_sub * d_opt = ?
    # Check move36c: Z_sub[i,j] == 0 on (0,2),(0,3),(1,3),(1,4),(2,4) (edges of C_5bar!).
    # Wait: P*^T Z_sub = ?
    zt_p = [sum(Z_sub[i][j] * P[i] for i in range(5)) for j in range(5)]
    # Check K_dual_norm eigenvalues: [0, 0, 1.0289, 1.8653, 2.1058] -> rank 3!
    # Check Y_w - J = diag(P)^{-1} Z_sub diag(P)^{-1} - J? No, let's check directly with move36c's d_opt:
    d_opt = m36c["P_star_TH_C5bar"]["marton_th_c5bar"]["d_opt"]
    # On TH(C_5bar), primal SDP: max sum P_i (B_ii) s.t. B in TH(C_5bar) <=> max <P, diag(G)> = lam,
    # Dual: min t s.t. Y_w >= J, Y_w_ii = t/P_i? No, min t s.t. Y >= J, Y_ij = 0 on C_5bar edges, Y_ii = t/P_i...
    # Actually primal: max sum P_i B_{ii}, B_{ij}=0 on E(C_5bar), B >= 0, diag(B) = b, sum b_i^2?
    # For marton TH(C_5bar): lambda = min_{d in TH(C_5bar)} max_i (P_i / d_i)? Check:
    p_over_d = [P[i] / d_opt[i] for i in range(5)]
    # Check log(1/d_i) weighted by P_i:
    sum_p_lnd = sum(P[i] * math.log(d_opt[i]) for i in range(5))
    # Dual of Marton: Y_w has Y_w - J PSD with P* in ker(Y_w - J), i.e., Y_w = diag(P*)^{-1} Z_sub?
    # Check Z_sub * 1 / P:
    z_div_p = [sum(Z_sub[i][j] for j in range(5)) / P[i] for i in range(5)]
    # Wait: in move36c, Z_sub[i,j] >= 0, sum_j Z_sub[i,j] ≈ P[i]*const! Let's check exact row sums of Z_sub / P:
    # Check exact Y_w = Z_sub / (w_i * w_j) where w_i = P_i / d_i (from move37c line 135-145!)
    # Recall <Z_dual, Y> = 0 and in dual of TH(C_5bar), Yw[i,i] = 1/w_i = d_i/P_i => diag(Z_sub) = w_i^2 * (d_i/P_i) = P_i/d_i = w_i!
    # Check move36c: Z_sub[0,0]=0.96387, w[0]=0.48383/0.50198=0.96383! EXACT!!
    w_vec = [P[i] / d_opt[i] for i in range(5)]
    yw_approx = [[Z_sub[i][j] / (w_vec[i] * w_vec[j]) for j in range(5)] for i in range(5)]
    # Check row sum of (yw_approx - J) * P = 0!
    M5 = [[yw_approx[i][j] - 1.0 for j in range(5)] for i in range(5)]
    m5_p = [sum(M5[i][j] * P[j] for j in range(5)) for i in range(5)]
    m5_p_norm = math.sqrt(sum(x * x for x in m5_p))
    # Also check (M5) is symmetric with 2 large positive eigenvalues via Jacobi rotations (pure scalar!)
    V5 = [[1.0 if i == j else 0.0 for j in range(5)] for i in range(5)]
    A5 = [r[:] for r in M5]
    for _ in range(80):
        # Find largest off-diagonal
        bp, bq, bm = 0, 1, 0.0
        for p_i in range(5):
            for q_i in range(p_i + 1, 5):
                if abs(A5[p_i][q_i]) > bm:
                    bm = abs(A5[p_i][q_i])
                    bp, bq = p_i, q_i
        if bm < 1e-14:
            break
        diff = A5[bq][bq] - A5[bp][bp]
        if abs(diff) < 1e-30:
            t = 1.0
        else:
            phi = diff / (2.0 * A5[bp][bq])
            t = (1.0 if phi >= 0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        tau = s / (1.0 + c)
        apq = A5[bp][bq]
        A5[bp][bp] -= t * apq
        A5[bq][bq] += t * apq
        A5[bp][bq] = A5[bq][bp] = 0.0
        for r in range(5):
            if r != bp and r != bq:
                arp, arq = A5[r][bp], A5[r][bq]
                A5[r][bp] = A5[bp][r] = arp - s * (arq + tau * arp)
                A5[r][bq] = A5[bq][r] = arq + s * (arp - tau * arq)
        for r in range(5):
            vrp, vrq = V5[r][bp], V5[r][bq]
            V5[r][bp] = vrp - s * (vrq + tau * vrp)
            V5[r][bq] = vrq + s * (vrp - tau * vrq)
    eigs_m5 = [A5[i][i] for i in range(5)]
    order_m5 = sorted(range(5), key=lambda i: eigs_m5[i])
    # Check ker_err of M5 * P
    # Compare with Move 37C JSON!
    m37c = load_json(
        "research/08_open_exploration/2026-12-24_move37-t11star-nogo-trackm-global-trackw-tracial-and-bt-r9/move37c_trackw_th_face_and_b49_tracial_wick_out.json"
    )
    # Build B_0 from the 2 largest positive eigenvectors of Y_w - J (using Y_w = Z_sub / (P_i P_j) scaled? Check eigs_m5 vs m37c!)
    b0_idx = [order_m5[3], order_m5[4]]
    B0 = [[V5[i][k] for k in b0_idx] for i in range(5)]
    # Compute B_0(2) = B_0^T diag(P) T B_0 and B_0(3) = B_0^T diag(P) T^2 B_0 (pure scalar loops!)
    def mat_pow_5(T: list[list[float]], p: int) -> list[list[float]]:
        R = [[1.0 if i == j else 0.0 for j in range(5)] for i in range(5)]
        for _ in range(p):
            N5 = [[sum(R[i][k] * T[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
            R = N5
        return R

    def b0_frob(T: list[list[float]], lag: int) -> float:
        Tp = mat_pow_5(T, lag - 1)
        f2 = 0.0
        for a in range(2):
            for b in range(2):
                s = sum(B0[i][a] * P[i] * Tp[i][j] * B0[j][b] for i in range(5) for j in range(5))
                f2 += s * s
        return math.sqrt(f2)

    b0_2_T = b0_frob(T_t2, 2)
    b0_3_T = b0_frob(T_t2, 3)
    T_iid = [P[:] for _ in range(5)]
    b0_2_iid = b0_frob(T_iid, 2)
    b0_2_eye = b0_frob([[1.0 if i == j else 0.0 for j in range(5)] for i in range(5)], 2)
    # Also check B_0^T P*
    b0t_p = [sum(B0[i][a] * P[i] for i in range(5)) for a in range(2)]
    # Check ||B_0(2)|| using the TWO eigenvectors of G_bar? Wait: M5 eigs vs m37c's [~0, ~0, 2.7e-7, 21.44, 56.07]!
    # That tells us whether M5 IS Move 37C's Y_w - J!

    # 2d. Kernel K1 SWAR uint64 7-bit ring shift-XOR-AND-popcount check
    MASK7 = 0x7F7F7F7F7F7F7F7F
    MASK1 = 0x0101010101010101
    MASK6 = 0x4040404040404040
    MASK8 = 0x8080808080808080

    def pack_c7(v: tuple[int, ...]) -> int:
        w = 0
        for j, x in enumerate(v):
            w |= (1 << x) << (8 * j)
        return w

    def swar_c7_pair(wa: int, wb: int) -> tuple[int, int, int]:
        l1 = ((wa << 1) | ((wa >> 6) & MASK1)) & MASK7
        r1 = ((wa >> 1) | ((wa << 6) & MASK6)) & MASK7
        adj_m = (l1 | r1) & wb
        eq_m = wa & wb
        cls_m = (wa | l1 | r1) & wb
        n_cls = (((cls_m + MASK7) | cls_m) & MASK8).bit_count()
        n_adj = (((adj_m + MASK7) | adj_m) & MASK8).bit_count()
        n_eq = (((eq_m + MASK7) | eq_m) & MASK8).bit_count()
        return n_cls, n_adj, n_eq

    k1_single_ok = 0
    for a in range(7):
        for b in range(7):
            nc, na, ne = swar_c7_pair(pack_c7((a,)), pack_c7((b,)))
            d = min((a - b) % 7, (b - a) % 7)
            assert nc == int(d <= 1) and na == int(d == 1) and ne == int(d == 0)
            k1_single_ok += 1
    rng = 0xDEADBEEFCAFEBABE
    k1_rand_ok = 0
    for d in (2, 3, 6, 8):
        for _ in range(500):
            va = []
            vb = []
            for _j in range(d):
                rng = xorshift64(rng)
                va.append(rng % 7)
                rng = xorshift64(rng)
                vb.append(rng % 7)
            nc, na, ne = swar_c7_pair(pack_c7(tuple(va)), pack_c7(tuple(vb)))
            ec = sum(1 for j in range(d) if min((va[j] - vb[j]) % 7, (vb[j] - va[j]) % 7) <= 1)
            ea = sum(1 for j in range(d) if min((va[j] - vb[j]) % 7, (vb[j] - va[j]) % 7) == 1)
            ee = sum(1 for j in range(d) if va[j] == vb[j])
            assert nc == ec and na == ea and ne == ee
            k1_rand_ok += 1
    # Check K2 MAG_BIT claim
    MAG_BIT = [0, 1, 2, 4, 4, 2, 1]
    k2_cone_check = {
        "[0,0,0,0,0,3]": MAG_BIT[3],  # 4 -> C001
        "[1,0,0,0,0,3]": MAG_BIT[1] | MAG_BIT[3],  # 5 -> C101
        "[1,2,3,0,0,0]": MAG_BIT[1] | MAG_BIT[2] | MAG_BIT[3],  # 7 -> C111
    }

    return {
        "I1109_coord_hists": coord_hists,
        "I1109_coord_phat_sq": coord_phat_sq,
        "I1109_coord5_s2_subset_s4": s2_sub_s4,
        "I1109_coord5_s0_disjoint": s0_disjoint,
        "I1109_coord5_mass_246": mass_246,
        "I1109_coord5_mass_246_frac": round(mass_246 / 1109.0, 6),
        "I1109_coord5_sum_03456": h5[0] + h5[3] + h5[4] + h5[5] + h5[6],
        "I1109_coord5_sum_12": h5[1] + h5[2],
        "T2_C1_coord5": {
            "r1": round(r1, 6),
            "r2": round(r2, 6),
            "r3": round(r3, 6),
            "r3_sq": round(r3 * r3, 6),
            "unp_cap_sq": round(max_r3_sq_unp, 6),
            "u1_sq": round(U1_C7 * U1_C7, 6),
            "lp_cap_sq": round(max_r3_sq_lp, 6),
            "lp_cap_r": round(math.sqrt(max_r3_sq_lp), 6),
            "slack_lp_minus_actual": round(max_r3_sq_lp - r3 * r3, 6),
            "c1_vtx_ub": round(c1_vtx_ub, 6),
            "c1_adj_apothem": round(c1_adj_apothem, 6),
            "c1_adj_apothem_sq": round(c1_adj_apothem ** 2, 6),
            "c1_adj_circum": round(c1_adj_ub, 6),
            "c1_adj_circum_sq": round(c1_adj_ub ** 2, 6),
        },
        "Prop_T2_M2b_alpha_rem_P4": alpha_rem_p4,
        "Prop_T2_M2b_entrywise_dom_ok": entrywise_dom_ok,
        "M37C1_T_audit": {
            "row_err": row_err,
            "stat_err": stat_err,
            "pr_eq_T": round(pr_eq_T, 6),
            "pr_eq_iid": round(pr_eq_iid, 6),
            "h_KS": round(h_ks, 6),
            "exp_h_KS": round(math.exp(h_ks), 6),
            "lam_Pstar": round(lam_pstar, 6),
            "gap_exp_minus_lam": round(math.exp(h_ks) - lam_pstar, 6),
            "yw_approx_eigs_sorted": [round(x, 6) for x in sorted(eigs_m5)],
            "m37c_yw_eigs": [round(x, 6) for x in m37c["marton_P_star"]["Yw_eigs_minus_J"]],
            "b0_norm_T_lag2_from_m36c": b0_2_T,
            "b0_norm_T_lag3_from_m36c": b0_3_T,
            "b0_norm_iid_lag2": b0_2_iid,
            "b0_norm_eye_lag2": b0_2_eye,
            "b0t_p_norm": math.hypot(b0t_p[0], b0t_p[1]),
            "m5_p_ker_err": m5_p_norm,
            "m37c_ker_err_P_in_Yw": m37c["marton_P_star"]["ker_err_P_in_Yw"],
        },
        "K1_SWAR_single_ok": f"{k1_single_ok}/49",
        "K1_SWAR_rand_ok": f"{k1_rand_ok}/2000",
        "K2_MAG_BIT_cones": k2_cone_check,
    }


# ---------------------------------------------------------------------------
# 3. T3 & T4 (BT / Q_H / F_2 / F_3 / C_7^7[(1^7)] / Cvetkovic) AUDITS
# ---------------------------------------------------------------------------
def u8_lut_W_stats(M_list: list[list[int]], check_f0: bool = False) -> dict:
    """100% ZERO-MATMUL uint8 mod-7 LUT computation of W_M, |core_nz|, sumW, H, H_2."""
    r = len(M_list)
    N = 7 ** r
    F0r = F0_C7 ** r
    # Build P = [I_r | M] as uint8 list
    P = [[(1 if i == j else 0) if j < r else (M_list[i][j - r] % 7) for j in range(2 * r)] for i in range(r)]
    sum_W = 0.0
    sum_W2 = 0.0
    sum_WlogW = 0.0
    n_core_nz = 0
    W_arr = np.empty(N, dtype=np.float64) if check_f0 else None
    chunk = 500_000 if N > 500_000 else N
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        cnt = e - s
        idx = np.arange(s, e, dtype=np.int64)
        coords = np.empty((r, cnt), dtype=np.uint8)
        rem = idx
        for j in range(r - 1, -1, -1):
            coords[j] = (rem % 7).astype(np.uint8)
            rem //= 7
        # W = prod_{j=0}^{2r-1} W7[acc_j] using ONLY ADD7_LUT & MUL7_LUT (uint8 shift+OR+LUT!)
        W = np.ones(cnt, dtype=np.float64)
        for j in range(2 * r):
            if j < r:
                acc = coords[j]
            else:
                acc = np.zeros(cnt, dtype=np.uint8)
                for i in range(r):
                    mij = P[i][j]
                    if mij != 0:
                        prod = MUL7_LUT[(coords[i] << 3) | mij]
                        acc = ADD7_LUT[(acc << 3) | prod]
            W *= W7_LUT[acc]
        if W_arr is not None:
            W_arr[s:e] = W
        # Exclude index 0 for core_nz
        nz_mask = W > 1e-14
        if s == 0:
            nz_mask[0] = False
        n_core_nz += int(np.count_nonzero(nz_mask))
        sum_W += float(np.sum(W))
        W_pos = W[W > 1e-30]
        sum_W2 += float(np.sum(W_pos * W_pos))
        sum_WlogW += float(np.sum(W_pos * np.log(W_pos)))
    H = math.log(sum_W) - sum_WlogW / sum_W
    H2 = -math.log(sum_W2 / (sum_W * sum_W))
    res = {
        "r": r,
        "N": N,
        "n_core_nz": n_core_nz,
        "n_core_incl0": n_core_nz + 1,
        "sum_W": sum_W,
        "F0_r": F0r,
        "sumW_minus_F0r": sum_W - F0r,
        "H": round(H, 4),
        "H2": round(H2, 4),
    }
    if W_arr is not None and r <= 4:
        # Exact zero-matmul 1D radix-7 separable cosine DFT along each axis!
        cos7 = np.array([[math.cos(2.0 * math.pi * a * b / 7.0) for b in range(7)] for a in range(7)], dtype=np.float64)
        sin7 = np.array([[math.sin(2.0 * math.pi * a * b / 7.0) for b in range(7)] for a in range(7)], dtype=np.float64)
        sh = (7,) * r
        Re = W_arr.reshape(sh).copy()
        Im = np.zeros(sh, dtype=np.float64)
        for ax in range(r):
            # Move axis to last via transpose + scalar 7-point transform
            Re_t = np.moveaxis(Re, ax, -1).reshape(-1, 7)
            Im_t = np.moveaxis(Im, ax, -1).reshape(-1, 7)
            nRe = np.zeros_like(Re_t)
            nIm = np.zeros_like(Im_t)
            for k in range(7):
                c_row = cos7[k]
                s_row = sin7[k]
                # sum_j (Re_j * cos - Im_j * sin), (Re_j * sin + Im_j * cos) — scalar unrolled!
                rr = np.zeros(Re_t.shape[0], dtype=np.float64)
                ii = np.zeros(Re_t.shape[0], dtype=np.float64)
                for j in range(7):
                    rr += Re_t[:, j] * c_row[j] - Im_t[:, j] * s_row[j]
                    ii += Re_t[:, j] * s_row[j] + Im_t[:, j] * c_row[j]
                nRe[:, k] = rr
                nIm[:, k] = ii
            Re = np.moveaxis(nRe.reshape(sh), -1, ax)
            Im = np.moveaxis(nIm.reshape(sh), -1, ax)
        f0 = Re.ravel()
        z_cnt = int(np.count_nonzero((f0 < 1e-9) & (np.arange(N) != 0)))
        res["n_Z_nz"] = z_cnt
        res["f0_0"] = float(f0[0])
    return res


def toeplitz_bt_list(A: list[list[int]], B: list[list[int]], m: int) -> list[list[int]]:
    k = len(A)
    out = [[0] * (m * k) for _ in range(m * k)]
    for i in range(m):
        for r in range(k):
            for c in range(k):
                out[i * k + r][i * k + c] = A[r][c] % 7
                if i + 1 < m:
                    out[i * k + r][(i + 1) * k + c] = B[r][c] % 7
    return out


def audit_t3() -> dict:
    # 3a. Exact C_7^* constant and Move 35C/37D brackets
    C7_star = (7.0 ** 3) / (VT_C7 ** 5)
    m35c = load_json(
        "research/08_open_exploration/2026-12-24_move35-h9pow4-wedderburn-c7-hyperplanes-and-bt-rtdir-lp/move35c_bt_rtdir_lp_wick_out.json"
    )
    m37d = load_json(
        "research/08_open_exploration/2026-12-24_move37-t11star-nogo-trackm-global-trackw-tracial-and-bt-r9/move37d_bt_r8_tight_and_r9_fft_pdhg_wick_out.json"
    )
    m35c_cases = m35c["cases"]
    # Verify exact ratio = C_7^* on R2_MIN, R3_MIN, T2_R2MIN_Bstar
    r2_val = 1.0 + m35c_cases["Bstar_r2"]["opt_lb"]
    r2x2_val = 1.0 + m35c_cases["Bstar_x2_r4"]["opt_lb"]
    t2_val = 1.0 + m35c_cases["T2_R2MIN_Bstar_r4"]["opt_lb"]
    s41_val = 1.0 + m35c_cases["S41_11_ORIG_r4"]["opt_lb"]
    r8_map = {x["name"]: x for x in m37d["r8_tight"]}
    t3_r2 = m35c_cases["T3_R2MIN_Bstar_r6"]
    t4_r2 = r8_map["T4_R2MIN_Bstar_r8"]
    s41_x2 = r8_map["S41_11_ORIG_x2_r8"]
    t2_s41_diag = r8_map["T2_S41_B4_diag_r8"]
    # Check closed forms
    cf_t3 = (VT_C7 ** 7) / (7.0 ** 3)
    cf_t4 = (VT_C7 ** 11) / (7.0 ** 5)
    # Check exact Move 35C script bug ("Bstar_r2" ran R2_MIN)
    m35c_src = (
        REPO / "research/08_open_exploration/2026-12-24_move35-h9pow4-wedderburn-c7-hyperplanes-and-bt-rtdir-lp/move35c_bt_rtdir_lp_wick.py"
    ).read_text(encoding="utf-8")
    bstar_label_bug = '("Bstar_r2", R2_MIN, 0)' in m35c_src and '("Bstar_x2_r4", toeplitz_bt(R2_MIN,' in m35c_src

    # Check exact uint8 LUT masks for R2_MIN, BSTAR_2, R3_MIN, S41
    R2_MIN = [[1, 3], [2, 2]]
    BSTAR_2 = [[1, 0], [5, 0]]
    R3_MIN = [[1, 0, 6], [3, 1, 5], [3, 2, 1]]
    S41 = [[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]]
    w_r2 = u8_lut_W_stats(R2_MIN, check_f0=True)
    w_bstar = u8_lut_W_stats(BSTAR_2, check_f0=True)
    w_r3 = u8_lut_W_stats(R3_MIN, check_f0=True)
    w_s41 = u8_lut_W_stats(S41, check_f0=True)
    # Check S41_11_ORIG_x2 supermultiplicativity violation of Conv 8
    s41_sq_1p_opt = s41_val * s41_val
    s41_x2_1p_opt_lb = 1.0 + s41_x2["opt_lb"]

    # 3b. Erratum T3-4a + Thm T3-4b: exact Q_H via single uint64 bitmask per vertex
    H3 = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    verts_qh = [(x, y) for x in range(7) for y in range(7)]
    S_qh = set()
    for x, y in verts_qh:
        if x == 0 and y == 0:
            continue
        for hx, hy, hz in H3:
            d0 = min((x + hx) % 7, (7 - (x + hx) % 7) % 7)
            d1 = min((y + hy) % 7, (7 - (y + hy) % 7) % 7)
            d2 = min(hz % 7, (7 - hz % 7) % 7)
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                S_qh.add((x, y))
                break
    qh_adj = [0] * 49
    for i, (x1, y1) in enumerate(verts_qh):
        m = 0
        for j, (x2, y2) in enumerate(verts_qh):
            if ((x1 - x2) % 7, (y1 - y2) % 7) in S_qh:
                m |= 1 << j
        qh_adj[i] = m
    alpha_qh = bk_max_is_u64(qh_adj, 49)
    omega_qh = bk_max_clique_u64(qh_adj, 49)
    vt_qh = (VT_C7 ** 3) / 7.0
    vt_c7sq_qh = (VT_C7 ** 2) * vt_qh

    # Re-verify Move 36B's 41-pair hom and 75-vert Q_H^3 IS bitwise!
    m36b = load_json(
        "research/08_open_exploration/2026-12-24_move36-keyed-blowups-qh3-and-trackw-c5pstar/move36b_qh_limits_wick_out.json"
    )
    qh_close = [qh_adj[i] | (1 << i) for i in range(49)]
    pairs_41 = m36b["alpha_C7sq_QHbar"]["pairs"]
    hom_ok = True
    for a_i in range(len(pairs_41)):
        u1, q1 = pairs_41[a_i]
        ux1, uy1 = u1 // 7, u1 % 7
        for b_i in range(a_i + 1, len(pairs_41)):
            u2, q2 = pairs_41[b_i]
            ux2, uy2 = u2 // 7, u2 % 7
            if min((ux1 - ux2) % 7, (ux2 - ux1) % 7) <= 1 and min((uy1 - uy2) % 7, (uy2 - uy1) % 7) <= 1:
                if (qh_close[q1] >> q2) & 1:
                    hom_ok = False
    v75 = m36b["alpha_QH_pow3"]["verts"]
    is75_ok = True
    for a_i in range(len(v75)):
        p = v75[a_i]
        p0, p1, p2 = p // 2401, (p // 49) % 49, p % 49
        for b_i in range(a_i + 1, len(v75)):
            q = v75[b_i]
            q0, q1, q2 = q // 2401, (q // 49) % 49, q % 49
            if (((qh_close[p0] >> q0) & (qh_close[p1] >> q1) & (qh_close[p2] >> q2)) & 1):
                is75_ok = False

    # 3c. Move 37C SCS margin audit
    m37c = load_json(
        "research/08_open_exploration/2026-12-24_move37-t11star-nogo-trackm-global-trackw-tracial-and-bt-r9/move37c_trackw_th_face_and_b49_tracial_wick_out.json"
    )
    c55_row = next(r for r in m37c["type_results"] if r["counts"] == [1, 1, 1, 1, 1])
    c55_margins = {k: v["margin"] for k, v in c55_row["npa2"].items()}

    return {
        "C7_star_exact": C7_star,
        "ln_C7_star": math.log(C7_star),
        "bstar_label_bug_in_move35c_src": bstar_label_bug,
        "R2_MIN_ratio": r2_val / (F0_C7 ** 2),
        "R2_MIN_x2_ratio": r2x2_val / (F0_C7 ** 4),
        "T2_R2MIN_Bstar_ratio": t2_val / (F0_C7 ** 4),
        "R3_MIN_ratio_exact_vt7_over_F03": VT_C7 / (F0_C7 ** 3),
        "T3_R2MIN_Bstar_bracket_ratio": [round((1.0 + t3_r2["opt_lb"]) / (F0_C7 ** 6), 6), round((1.0 + t3_r2["opt_ub"]) / (F0_C7 ** 6), 6)],
        "T3_R2MIN_Bstar_cf_vt7_over_7p3": round(cf_t3, 6),
        "T3_contains_C7_star": (1.0 + t3_r2["opt_lb"]) <= cf_t3 <= (1.0 + t3_r2["opt_ub"]),
        "T4_R2MIN_Bstar_bracket_ratio": [round((1.0 + t4_r2["opt_lb"]) / (F0_C7 ** 8), 6), round((1.0 + t4_r2["opt_ub"]) / (F0_C7 ** 8), 6)],
        "T4_R2MIN_Bstar_cf_vt11_over_7p5": round(cf_t4, 6),
        "T4_contains_C7_star": (1.0 + t4_r2["opt_lb"]) <= cf_t4 <= (1.0 + t4_r2["opt_ub"]),
        "S41_1p_opt": s41_val,
        "S41_ratio": round(s41_val / (F0_C7 ** 4), 6),
        "S41_sq_1p_opt": round(s41_sq_1p_opt, 6),
        "S41_x2_m37d_1p_opt_lb": round(s41_x2_1p_opt_lb, 6),
        "S41_x2_strictly_supermult": s41_x2_1p_opt_lb > s41_sq_1p_opt,
        "T2_S41_B4_diag_r8_raw_ratio_bracket": [
            round((1.0 + t2_s41_diag["opt_lb"]) / (F0_C7 ** 8), 6),
            round((1.0 + t2_s41_diag["opt_ub"]) / (F0_C7 ** 8), 6),
        ],
        "zero_matmul_W_stats_small": {"R2_MIN": w_r2, "BSTAR_2": w_bstar, "R3_MIN": w_r3, "S41": w_s41},
        "Q_H": {
            "S_size": len(S_qh),
            "N_closed_0": qh_close[0].bit_count(),
            "alpha_exact": alpha_qh,
            "omega_exact": omega_qh,
            "alpha_QH3_prod_lb": 21 * alpha_qh,
            "alpha_QH3_prod_rate": round((21 * alpha_qh) ** (1.0 / 3.0), 6),
            "vt_QH": round(vt_qh, 6),
            "vt_C7sq_x_QH": round(vt_c7sq_qh, 6),
            "floor_vt_C7sq_x_QH": int(math.floor(vt_c7sq_qh)),
            "m36b_41_hom_valid": hom_ok,
            "m36b_75_is_valid": is75_ok,
        },
        "m37c_c55_scs_margins": c55_margins,
    }


# ---------------------------------------------------------------------------
# 4. T4 AUDITS
# ---------------------------------------------------------------------------
def lucas(n: int) -> int:
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def audit_t4() -> dict:
    # 4a. Thm T4-1R-b at q = 7 (5,040 verts, check N(id) = 30 verts in ONE uint32!)
    def build_matchings_cq(q: int) -> list[tuple[int, ...]]:
        # Non-empty matchings of C_q as involutions
        edges = [(i, (i + 1) % q) for i in range(q)]
        res = []
        for mask in range(1, 1 << q):
            used = 0
            ok = True
            p = list(range(q))
            for e_i in range(q):
                if (mask >> e_i) & 1:
                    a, b = edges[e_i]
                    if (used & (1 << a)) or (used & (1 << b)):
                        ok = False
                        break
                    used |= (1 << a) | (1 << b)
                    p[a], p[b] = b, a
            if ok:
                res.append(tuple(p))
        return res

    m7 = build_matchings_cq(7)
    sig7 = tuple((i + 1) % 7 for i in range(7))
    sig7_inv = tuple((i - 1) % 7 for i in range(7))
    gen7 = m7 + [sig7, sig7_inv]
    gen7_set = set(gen7)
    deg_q7 = len(gen7)
    # Check every generator is a valid C_7^7 neighbor of id, AND no other permutation of S_7 is!
    def is_c7_nbr_id(p: tuple[int, ...]) -> bool:
        return all((p[i] - i) % 7 in (0, 1, 6) for i in range(7))

    # Count ALL permutations in S_7 with is_c7_nbr_id(p) (5,040 permutations — < 0.01 s!)
    c7_nbrs_all = [p for p in permutations(range(7)) if p != tuple(range(7)) and is_c7_nbr_id(p)]
    assert len(c7_nbrs_all) == deg_q7 and set(c7_nbrs_all) == gen7_set
    # N(id) cap N(sig7) (strict open neighborhoods: exclude id and sig7!)
    n_id_inter_sig7 = sum(
        1 for p in c7_nbrs_all if p != sig7 and all((p[i] - sig7[i]) % 7 in (0, 1, 6) for i in range(7))
    )
    # Exact omega(C_7^7[(1^7)]) via bit-parallel Bron-Kerbosch inside N(id) (30 verts -> uint32!)
    n7_adj = [0] * deg_q7
    for i, u in enumerate(gen7):
        m = 0
        for j, v in enumerate(gen7):
            if i != j and all((u[t] - v[t]) % 7 in (0, 1, 6) for t in range(7)):
                m |= 1 << j
        n7_adj[i] = m
    omega_q7 = 1 + bk_max_clique_u64(n7_adj, deg_q7)
    # Check Lucas formula for q = 5, 7, 9, 11
    lucas_check = {str(q): {"L_q_plus_1": lucas(q) + 1, "omega_lb": 1 << ((q - 1) // 2), "q_fact_over_omega": math.factorial(q) / (1 << ((q - 1) // 2))} for q in (5, 7, 9, 11)}

    # 4b. Thm T4-2a exact bit-sliced F_2 / F_3 ranks
    def make_cycle_adj(n: int, comp: bool = False) -> list[int]:
        res = []
        for i in range(n):
            m = 0
            for j in range(n):
                if i == j:
                    continue
                d = min((i - j) % n, (j - i) % n)
                if (d > 1) if comp else (d == 1):
                    m |= 1 << j
            res.append(m)
        return res

    def make_strong_prod_adj(a1: list[int], n1: int, a2: list[int], n2: int) -> list[int]:
        c1 = [a1[i] | (1 << i) for i in range(n1)]
        c2 = [a2[i] | (1 << i) for i in range(n2)]
        res = []
        for i in range(n1):
            for j in range(n2):
                m = 0
                for u in range(n1):
                    if not ((c1[i] >> u) & 1):
                        continue
                    for v in range(n2):
                        if (u != i or v != j) and ((c2[j] >> v) & 1):
                            m |= 1 << (u * n2 + v)
                res.append(m)
        return res

    def make_g27_adj() -> list[int]:
        # Schlafli complement? Wait: Haemers G_27 = complement of Schlafli? No, Schlafli IS on 27 vertices (SRG(27,16,10,8), comp SRG(27,10,1,5))!
        # Build SRG(27,10,1,5) directly as 27 lines on cubic surface:
        # 6 a_i, 6 b_i, 15 c_{ij} (i<j). Two meet iff:
        #   a_i ~ b_j (i!=j), a_i ~ c_{jk} (i in {j,k}), b_i ~ c_{jk} (i in {j,k}), c_{ij} ~ c_{kl} (disjoint)!
        labels = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
        assert len(labels) == 27
        def meet(x, y) -> bool:
            if x[0] == "a" and y[0] == "b":
                return x[1] != y[1]
            if x[0] == "b" and y[0] == "a":
                return x[1] != y[1]
            if x[0] == "a" and y[0] == "c":
                return x[1] in (y[1], y[2])
            if x[0] == "c" and y[0] == "a":
                return y[1] in (x[1], x[2])
            if x[0] == "b" and y[0] == "c":
                return x[1] in (y[1], y[2])
            if x[0] == "c" and y[0] == "b":
                return y[1] in (x[1], x[2])
            if x[0] == "c" and y[0] == "c":
                return len({x[1], x[2]} & {y[1], y[2]}) == 0
            return False
        adj = []
        for i, x in enumerate(labels):
            m = 0
            for j, y in enumerate(labels):
                if i != j and meet(x, y):
                    m |= 1 << j
            adj.append(m)
        assert {m.bit_count() for m in adj} == {10}
        return adj

    def ranks_for_graph(adj: list[int], n: int) -> dict:
        full = (1 << n) - 1
        abar = [full ^ adj[i] ^ (1 << i) for i in range(n)]
        eye = [1 << i for i in range(n)]
        return {
            "n": n,
            "F2_A": f2_rank_bitmasks(adj),
            "F2_I_p_A": f2_rank_bitmasks([eye[i] ^ adj[i] for i in range(n)]),
            "F2_I_p_Ab": f2_rank_bitmasks([eye[i] ^ abar[i] for i in range(n)]),
            "F3_A": f3_rank_bitplanes([(adj[i], 0) for i in range(n)]),
            "F3_I_p_A": f3_rank_bitplanes([(eye[i] | adj[i], 0) for i in range(n)]),
            "F3_I_m_A": f3_rank_bitplanes([(eye[i], adj[i]) for i in range(n)]),
            "F3_I_p_A_m_Ab": f3_rank_bitplanes([(eye[i] | adj[i], abar[i]) for i in range(n)]),
        }

    # Build S_5 adj again concisely for rank check
    s5_verts = list(permutations(range(5)))
    s5_adj = []
    for i, u in enumerate(s5_verts):
        m = 0
        for j, v in enumerate(s5_verts):
            if i != j and all((u[t] - v[t]) % 5 in (0, 1, 4) for t in range(5)):
                m |= 1 << j
        s5_adj.append(m)

    c5 = make_cycle_adj(5)
    c7 = make_cycle_adj(7)
    cb7 = make_cycle_adj(7, comp=True)
    g27 = make_g27_adj()
    c5sq = make_strong_prod_adj(c5, 5, c5, 5)
    c7sq = make_strong_prod_adj(c7, 7, c7, 7)

    rank_table = {
        "C_5": ranks_for_graph(c5, 5),
        "C_7": ranks_for_graph(c7, 7),
        "Cbar_7": ranks_for_graph(cb7, 7),
        "G_27": ranks_for_graph(g27, 27),
        "C_5^2": ranks_for_graph(c5sq, 25),
        "C_7^2": ranks_for_graph(c7sq, 49),
        "C_5^5[(1^5)]": ranks_for_graph(s5_adj, 120),
    }

    # 4c. Analytical Cvetkovic inertia on L_s^{otimes d} (pure scalar cosine sums!)
    def cvet_inertia(q: int, d: int, s: float) -> int:
        ev1 = [1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / q) for k in range(q)]
        # Build multiplicity histogram of products (d <= 6)
        le1 = ge1 = 0
        def walk(depth: int, prod: float) -> None:
            nonlocal le1, ge1
            if depth == d:
                if prod <= 1.0 + 1e-12:
                    le1 += 1
                if prod >= 1.0 - 1e-12:
                    ge1 += 1
                return
            for e in ev1:
                walk(depth + 1, prod * e)
        walk(0, 1.0)
        return min(le1, ge1)

    cvet_c5 = [cvet_inertia(5, d, U1_C5) for d in range(1, 7)]
    cvet_c7_opt = {}
    for d in range(1, 5):
        best_v = 7 ** d
        best_s = 0.0
        for si in range(-30, 41):
            s = si * 0.1
            v = cvet_inertia(7, d, s)
            if v < best_v:
                best_v = v
                best_s = round(s, 1)
        cvet_c7_opt[str(d)] = {"min": best_v, "s": best_s}

    # 4d. Thm T4-BT-Conservation & B_4 support/entropy table (r = 8, ZERO matmul!)
    S41 = [[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]]
    b4_cases = {
        "B_eq_0": [[0] * 4 for _ in range(4)],
        "anti_1111": [[1 if i + j == 3 else 0 for j in range(4)] for i in range(4)],
        "diag_1111": [[1 if i == j else 0 for j in range(4)] for i in range(4)],
        "diag_1515": [[1 if (i == j and i % 2 == 0) else (5 if (i == j and i % 2 == 1) else 0) for j in range(4)] for i in range(4)],
        "diag_2222": [[2 if i == j else 0 for j in range(4)] for i in range(4)],
        "diag_3333": [[3 if i == j else 0 for j in range(4)] for i in range(4)],
        "anti_1515": [[1 if (i + j == 3 and i % 2 == 0) else (5 if (i + j == 3 and i % 2 == 1) else 0) for j in range(4)] for i in range(4)],
        "B4_S41": S41,
    }
    bt_table = {}
    for nm, B in b4_cases.items():
        st = u8_lut_W_stats(toeplitz_bt_list(S41, B, 2), check_f0=False)
        bt_table[nm] = {
            "n_core_nz": st["n_core_nz"],
            "H": st["H"],
            "H2": st["H2"],
            "sumW_minus_F08": st["sumW_minus_F0r"],
        }
    # Cross-check against Move 37D r8_b4_scan JSON!
    m37d = load_json(
        "research/08_open_exploration/2026-12-24_move37-t11star-nogo-trackm-global-trackw-tracial-and-bt-r9/move37d_bt_r8_tight_and_r9_fft_pdhg_wick_out.json"
    )
    b4_scan_ranked = [
        {
            "rank": idx + 1,
            "name": r["name"],
            "n_core": r["n_core"],
            "rt_lb": round(r["rt_Dir_star_lb"], 6),
            "rt_ub": round(r["rt_Dir_star_ub"], 6),
        }
        for idx, r in enumerate(m37d["r8_b4_scan"])
    ]
    diag2222_entry = next(x for x in b4_scan_ranked if x["name"] == "T2_S41_diag_2222_r8")
    diag1111_entry = next(x for x in b4_scan_ranked if x["name"] == "T2_S41_diag_1111_r8")
    anti1111_entry = next(x for x in b4_scan_ranked if x["name"] == "T2_S41_anti_1111_r8")
    b4s41_entry = next(x for x in b4_scan_ranked if x["name"] == "T2_S41_b4_s41_r8")

    # 4e. T4-4 balanced-ternary Z_3 trit-plane rotation check
    t0, t1, t2 = 0b1010, 0b0100, 0b0001
    # Disjointness & cyclic rotation (t0,t1,t2) -> (t2,t0,t1) preserves all-bits-covered and returns to start in 3 steps
    u0, u1, u2 = t2, t0, t1
    v0, v1, v2 = u2, u0, u1
    w0, w1, w2 = v2, v0, v1
    z3_rot_ok = (w0, w1, w2) == (t0, t1, t2) and ((t0 | t1 | t2) == (u0 | u1 | u2)) and ((t0 & t1) == 0)

    return {
        "T4_1R_b_q7": {
            "N_q7": 5040,
            "deg_exact": deg_q7,
            "lucas_q7_plus_1": lucas(7) + 1,
            "n_id_inter_sig7": n_id_inter_sig7,
            "omega_exact": omega_q7,
            "chi_f_bar_exact": 5040 / omega_q7,
        },
        "lucas_table": lucas_check,
        "F2_F3_rank_table": rank_table,
        "cvetkovic_C5_1_6": cvet_c5,
        "cvetkovic_C7_1_4_opt": cvet_c7_opt,
        "BT_r8_entropy_table": bt_table,
        "m37d_already_ran_catch": {
            "anti_1111": anti1111_entry,
            "diag_1111": diag1111_entry,
            "b4_s41": b4s41_entry,
            "diag_2222": diag2222_entry,
        },
        "T4_4_Z3_rot_ok": z3_rot_ok,
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_res = ast_zero_matmul_check(Path(__file__))
    t1_res = audit_t1()
    t2_res = audit_t2()
    t3_res = audit_t3()
    t4_res = audit_t4()
    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "ast_zero_matmul": ast_res,
        "T1": t1_res,
        "T2": t2_res,
        "T3": t3_res,
        "T4": t4_res,
    }
    out_path = HERE / "a1_conv9_probes.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"A1 Conv9 ZERO-MATMUL probes COMPLETE in {out['elapsed_s']}s -> {out_path}")
    print(f"  AST check: {ast_res}")
    print(f"  T1 Krawtchouk ok={t1_res['krawtchouk_lock_k2_10_ok']}, S5 K4={t1_res['S5_Cayley_K4']['k4_cosets_disjoint_30']}, omega={t1_res['S5_Cayley_K4']['omega_exact']}, alpha_g={t1_res['S5_Cayley_K4']['alpha_greedy']}, noshift_g={t1_res['S5_Cayley_K4']['alpha_noshift_greedy']}")
    print(f"  T1 M37B violations={t1_res['m37b_t1_violations_count']}, T2 M37B violations={t1_res['m37b_t2_violations_count']}, T1_vs_T2(6,3)={t1_res['t1_vs_t2_at_6_3']}")
    print(f"  T1 P4 diff={t1_res['P4_solve']['diff']:.2e}, P5 neg={t1_res['P5_solve']['has_neg']}, alpha(C7xP4)={t1_res['alpha_C7_box_P4']}")
    print(f"  T2 I1109 coord5={t2_res['I1109_coord_hists'][5]}, r3^2={t2_res['T2_C1_coord5']['r3_sq']}, lp_cap^2={t2_res['T2_C1_coord5']['lp_cap_sq']}, alpha_rem_P4={t2_res['Prop_T2_M2b_alpha_rem_P4']}")
    print(f"  T2 M37C-1 T: pr_eq={t2_res['M37C1_T_audit']['pr_eq_T']}, exp(h_KS)={t2_res['M37C1_T_audit']['exp_h_KS']}, stat_err={t2_res['M37C1_T_audit']['stat_err']:.2e}, b0_2={t2_res['M37C1_T_audit']['b0_norm_T_lag2_from_m36c']:.3e}, b0_3={t2_res['M37C1_T_audit']['b0_norm_T_lag3_from_m36c']:.3e}")
    print(f"  T2 K1 SWAR: {t2_res['K1_SWAR_single_ok']}, {t2_res['K1_SWAR_rand_ok']}")
    print(f"  T3 C7*={t3_res['C7_star_exact']:.12f}, bstar_bug={t3_res['bstar_label_bug_in_move35c_src']}, Q_H alpha={t3_res['Q_H']['alpha_exact']}, omega={t3_res['Q_H']['omega_exact']}, 41_ok={t3_res['Q_H']['m36b_41_hom_valid']}, 75_ok={t3_res['Q_H']['m36b_75_is_valid']}")
    print(f"  T4 q=7: deg={t4_res['T4_1R_b_q7']['deg_exact']}, inter={t4_res['T4_1R_b_q7']['n_id_inter_sig7']}, omega={t4_res['T4_1R_b_q7']['omega_exact']}")
    print(f"  T4 M37D diag_2222 rank={t4_res['m37d_already_ran_catch']['diag_2222']['rank']} rt=[{t4_res['m37d_already_ran_catch']['diag_2222']['rt_lb']}, {t4_res['m37d_already_ran_catch']['diag_2222']['rt_ub']}]")


if __name__ == "__main__":
    main()
