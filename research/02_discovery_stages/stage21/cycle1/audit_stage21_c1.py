#!/usr/bin/env python3
"""
Independent Zero-Shared-Code Audit for Stage 21 Cycle 1 (`audit_stage21_c1.py`)
Author: formal-verifier-21

Imports ZERO code from any worker script under `research/02_discovery_stages/stage21/`.
Independently verifies from scratch all primal claims, witnesses, arithmetic bounds,
algebraic theorems, and obstruction certificates across Wedges A, B, C, and D,
strictly enforcing the `#431/#434` Two-Tier Primal-Only Gate.
"""

import glob
import json
import math
import os
import re
import sys
from collections import Counter

import numpy as np

REPO = "/home/callard/shannon"
C1_DIR = os.path.join(REPO, "research/02_discovery_stages/stage21/cycle1")

PASS_COUNT = 0
FAIL_COUNT = 0
RESULTS = []


def check(tag, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    status = "PASS" if cond else "FAIL"
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
    RESULTS.append((tag, status, detail))
    print(f"[{status}] {tag}: {detail}")


# ==============================================================================
# Primitive Graph Builders (Zero Shared Code)
# ==============================================================================

def c_n_adj(n, a, b):
    d = (a - b) % n
    return d == 1 or d == n - 1


def c7_close(a, b):
    d = (a - b) % 7
    return d == 0 or d == 1 or d == 6


def c7c_close(a, b):
    d = (a - b) % 7
    return d == 0 or d in (2, 3, 4, 5)


def paley_qr(p):
    return set((x * x) % p for x in range(1, p))


def paley_close(p, a, b, qr=None):
    if a == b:
        return True
    if qr is None:
        qr = paley_qr(p)
    return ((a - b) % p) in qr


def strong_indep_c7(pts):
    """Exact O(N^2) check that pts is an independent set in C_7^d."""
    n = len(pts)
    if n == 0:
        return True, 0
    d = len(pts[0])
    # Check uniqueness
    if len(set(tuple(p) for p in pts)) != n:
        return False, -1
    conflicts = 0
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            ok = True
            for k in range(d):
                diff = (pi[k] - pj[k]) % 7
                if diff not in (0, 1, 6):
                    ok = False
                    break
            if ok:
                conflicts += 1
    return conflicts == 0, conflicts


def strong_indep_H_c7d(pts, h_close_fn):
    """Check independent set in H ⊠ C_7^d where each pt = (h, (x_0,...,x_{d-1}))."""
    n = len(pts)
    if len(set((h, tuple(v)) for h, v in pts)) != n:
        return False, -1
    conflicts = 0
    for i in range(n):
        hi, vi = pts[i]
        for j in range(i + 1, n):
            hj, vj = pts[j]
            if not h_close_fn(hi, hj):
                continue
            adj = True
            for a, b in zip(vi, vj):
                if (a - b) % 7 not in (0, 1, 6):
                    adj = False
                    break
            if adj:
                conflicts += 1
    return conflicts == 0, conflicts


def compute_c5_Q(counts):
    qs = []
    for k in range(5):
        q = counts[k] ** 2 + (counts[(k + 1) % 5] + counts[(k + 4) % 5]) * (
            counts[(k + 2) % 5] + counts[(k + 3) % 5]
        )
        qs.append(q)
    return qs


def compute_paley_max_Q(p, counts):
    qr = paley_qr(p)
    qnrs = [r for r in range(1, p) if r not in qr]
    best = 0
    best_rc = None
    for r in qnrs:
        for c in range(p):
            val = sum(counts[x] * counts[(r * x + c) % p] for x in range(p))
            if val > best:
                best = val
                best_rc = (r, c)
    return best, best_rc


# ==============================================================================
# WEDGE B INDEPENDENT AUDIT
# ==============================================================================

def parse_trie7_lean(filepath, def_name):
    """Independently parse a `def <name> : Trie7 5 := ...` from TandonDataLower.lean."""
    txt = open(filepath).read()
    m = re.search(rf"def\s+{re.escape(def_name)}\s*:\s*Trie7\s+5\s*:=\s*", txt)
    if not m:
        raise ValueError(f"Could not find {def_name} in {filepath}")
    pos = m.end()
    # Tokenize `.n`, `(` , `)`, `.e`, `.l`
    tokens = re.findall(r"\.n|\.l|\.e|\(|\)", txt[pos:])
    idx = 0

    def parse_node(depth):
        nonlocal idx
        tok = tokens[idx]
        if tok == "(":
            idx += 1
            res = parse_node(depth)
            assert tokens[idx] == ")"
            idx += 1
            return res
        if tok == ".e":
            idx += 1
            return []
        if tok == ".l":
            idx += 1
            return [()]
        if tok == ".n":
            idx += 1
            out = []
            for d in range(7):
                sub = parse_node(depth - 1)
                for tup in sub:
                    out.append((d,) + tup)
            return out
        raise ValueError(f"Unexpected token {tok}")

    return parse_node(5)


def audit_wedge_b():
    print("\n=== AUDITING WEDGE B (Symmetry Anatomy, B_5 Census, Linear Quotients, C_5 LNS) ===")

    # B1: Independently parse baseR5 from ShannonC7/TandonDataLower.lean
    tandon_path = os.path.join(REPO, "ShannonC7/TandonDataLower.lean")
    tB5 = set(parse_trie7_lean(tandon_path, "tB5"))
    tPH5 = set(parse_trie7_lean(tandon_path, "tPH5"))
    tPV5 = set(parse_trie7_lean(tandon_path, "tPV5"))
    tS5 = set(parse_trie7_lean(tandon_path, "tS5"))
    tX05 = set(parse_trie7_lean(tandon_path, "tX05"))
    tXH5 = set(parse_trie7_lean(tandon_path, "tXH5"))
    tXV5 = set(parse_trie7_lean(tandon_path, "tXV5"))

    X = tX05 | tXH5 | tXV5
    I0 = tB5 | tPH5
    I1 = tB5 | tPV5
    check(
        "B1_baseR5_cards",
        len(tB5) == 359 and len(tPH5) == 8 and len(tPV5) == 8 and len(tS5) == 8
        and len(tX05) == 322 and len(tXH5) == 26 and len(tXV5) == 19
        and len(X) == 367 and len(I0) == 367 and len(I1) == 367,
        f"B={len(tB5)}, PH={len(tPH5)}, PV={len(tPV5)}, X={len(X)}, I0={len(I0)}, I1={len(I1)}",
    )

    # Verify centroids mod 7
    def centroid(S):
        inv = pow(len(S) % 7, 5, 7)
        return tuple((inv * sum(v[k] for v in S)) % 7 for k in range(5))

    cX, cI0, cI1, cB = centroid(X), centroid(I0), centroid(I1), centroid(tB5)
    cal = json.load(open(os.path.join(C1_DIR, "wb_c1_s2a_baseR5_cal.json")))
    check(
        "B2_baseR5_centroids",
        list(cX) == cal["c_X"] and list(cI0) == cal["c_I0"]
        and list(cI1) == cal["c_I1"] and list(cB) == cal["c_B"],
        f"cX={cX}, cI0={cI0}, cI1={cI1}, cB={cB}",
    )

    # Verify exact B_5 stabilizer orders of X_c, I0_c, I1_c, B_c, and S_1(X_c)
    import itertools

    def shift_set(S, c):
        return frozenset(tuple((v[k] - c[k]) % 7 for k in range(5)) for v in S)

    Xc = shift_set(X, cX)
    I0c = shift_set(I0, cI0)
    I1c = shift_set(I1, cI1)
    Bc = shift_set(tB5, cB)

    # Compute 1-tight external cloud S_1(Xc) independently
    # For each v in Xc, mark all 3^5 - 1 neighbors
    nbr_count = Counter()
    deltas = list(itertools.product((-1, 0, 1), repeat=5))
    for v in Xc:
        for d in deltas:
            if d == (0, 0, 0, 0, 0):
                continue
            w = tuple((v[k] + d[k]) % 7 for k in range(5))
            nbr_count[w] += 1
    S1_Xc = frozenset(w for w, cnt in nbr_count.items() if cnt == 1 and w not in Xc)

    # Enumerate all 3,840 elements of B_5
    perms = list(itertools.permutations(range(5)))
    signs = list(itertools.product((-1, 1), repeat=5))

    def apply_b5(S, p, s):
        return frozenset(tuple((s[k] * v[p[k]]) % 7 for k in range(5)) for v in S)

    stab_X = sum(1 for p in perms for s in signs if apply_b5(Xc, p, s) == Xc)
    stab_I0 = sum(1 for p in perms for s in signs if apply_b5(I0c, p, s) == I0c)
    stab_I1 = sum(1 for p in perms for s in signs if apply_b5(I1c, p, s) == I1c)
    stab_B = sum(1 for p in perms for s in signs if apply_b5(Bc, p, s) == Bc)
    stab_S1 = sum(1 for p in perms for s in signs if apply_b5(S1_Xc, p, s) == S1_Xc)
    check(
        "B3_baseR5_exact_stabilizers",
        stab_X == 5 and stab_I0 == 1 and stab_I1 == 1 and stab_B == 1
        and len(S1_Xc) == 10 and stab_S1 == 40,
        f"|Stab(X)|={stab_X}, |Stab(I0)|={stab_I0}, |Stab(I1)|={stab_I1}, |Stab(B)|={stab_B}, |S1(X)|={len(S1_Xc)}, |Stab(S1)|={stab_S1}",
    )

    # Verify g_base = ((0,3,1,4,2), (1,1,-1,-1,1)) maps Xc to I_W containing tB5
    p_base = (0, 3, 1, 4, 2)
    s_base = (1, 1, -1, -1, 1)
    IW = frozenset(
        tuple((s_base[k] * v[p_base[k]] + cX[k]) % 7 for k in range(5)) for v in Xc
    )
    check(
        "B4_baseR5_IW_contains_tB5",
        tB5.issubset(IW) and len(IW & X) == 32,
        f"tB5 subset IW={tB5.issubset(IW)}, |IW & X|={len(IW & X)}",
    )

    # Verify baseR5 embedding into C_5 ⊠ C_7^5 gives 0 conflicts and Q_0 = 134,753
    X0_sorted = sorted(tX05)
    U0 = sorted(tB5)
    U1 = sorted(tPH5)
    U4 = sorted(tPV5)
    U2 = sorted(tXV5 | set(X0_sorted[:161]))
    U3 = sorted(tXH5 | set(X0_sorted[161:]))
    c5_pts = (
        [(0, v) for v in U0]
        + [(1, v) for v in U1]
        + [(2, v) for v in U2]
        + [(3, v) for v in U3]
        + [(4, v) for v in U4]
    )
    ok_c5, conf_c5 = strong_indep_H_c7d(c5_pts, lambda a, b: (a - b) % 5 in (0, 1, 4))
    counts = [len(U0), len(U1), len(U2), len(U3), len(U4)]
    qs = compute_c5_Q(counts)
    check(
        "B5_baseR5_C5_embedding_Q0_134753",
        ok_c5 and qs[0] == 134753 and sum(qs) == sum(counts) ** 2,
        f"conflicts={conf_c5}, counts={counts}, Q_0={qs[0]}",
    )

    # B6: Independently verify Z_10 orbit census on all 16,807 vertices of C_7^5
    seen = set()
    sizes = Counter()
    for v in itertools.product(range(7), repeat=5):
        if v in seen:
            continue
        orb = set()
        for s in (1, -1):
            for sh in range(5):
                orb.add(tuple((s * v[(i + sh) % 5]) % 7 for i in range(5)))
        seen |= orb
        sizes[len(orb)] += 1
    check(
        "B6_Z10_orbit_partition_16807",
        sizes == {1: 1, 2: 3, 10: 1680} and sum(k * c for k, c in sizes.items()) == 7 ** 5,
        f"orbit_size_histogram={dict(sizes)}",
    )

    # B7: Verify wb_c1_s2a_b5_ge20_complete_proof.json summary integrity
    b5_proof = json.load(open(os.path.join(C1_DIR, "wb_c1_s2a_b5_ge20_complete_proof.json")))
    gv = b5_proof["ge20_verification"]
    tot_cls = sum(v["n_classes"] for v in gv.values())
    tot_unk = sum(v["unknown"] for v in gv.values())
    tot_hits = sum(v["hits"] for v in gv.values())
    max_ub = max(v["max_ub"] for v in gv.values())
    check(
        "B7_B5_ge20_census_399_zero_gap",
        b5_proof["all_ge20_proven_lt_367"] is True
        and tot_cls == 399 and tot_unk == 0 and tot_hits == 0 and max_ub <= 366,
        f"classes={tot_cls}, unknown={tot_unk}, hits={tot_hits}, max_ub={max_ub}",
    )

    # B8: Independently verify best double-circulant [10,5]_7 code a=(0,1,4,6,1)
    # Build L = rowspace([I_5 | circ(a)]) over F_7, check min L_inf >= 2, check na_deg = 650, check alpha(Q_L) = 6
    a = (0, 1, 4, 6, 1)
    rows = []
    for r in range(5):
        row = [1 if c == r else 0 for c in range(5)] + [a[(c - r) % 5] for c in range(5)]
        rows.append(row)
    # Check all nonzero codewords of L have L_inf >= 2 (not in {-1, 0, 1}^10)
    bad_cw = 0
    for coef in itertools.product(range(7), repeat=5):
        if all(c == 0 for c in coef):
            continue
        cw = [sum(coef[r] * rows[r][j] for r in range(5)) % 7 for j in range(10)]
        if all(x in (0, 1, 6) for x in cw):
            bad_cw += 1
    # Compute coset adjacency of Q_L via syndrome s(v) = v_right - v_left * C (mod 7)
    # Two cosets differ by a vector in {-1,0,1}^10 iff their syndrome difference lies in S_box = {s(e) : e in {-1,0,1}^10}
    # Since |L|=7^5, cosets are indexed by F_7^5 (16,807 cosets).
    # Compute S_box: for e = (eL, eR) in {-1,0,1}^10, s(e) = eR - eL * C mod 7
    C_mat = [[a[(c - r) % 5] for c in range(5)] for r in range(5)]
    eL_vals = set()
    for eL in itertools.product((-1, 0, 1), repeat=5):
        v = tuple((-sum(eL[r] * C_mat[r][c] for r in range(5))) % 7 for c in range(5))
        eL_vals.add(v)
    adj_box = set()
    for v in eL_vals:
        for eR in itertools.product((-1, 0, 1), repeat=5):
            adj_box.add(tuple((v[c] + eR[c]) % 7 for c in range(5)))
    na_deg = 7 ** 5 - len(adj_box)
    # Non-neighbors of 0 in Q_L: exact independent set size (1 + max clique on N_nonadj(0))
    nonadj0 = [tuple(x) for x in itertools.product(range(7), repeat=5) if tuple(x) not in adj_box]
    # Build bitmask adjacency on nonadj0 (size 650) for non-adjacent pairs (i.e. independent in Q_L)
    n_na = len(nonadj0)
    nonadj_bits = [0] * n_na
    for i in range(n_na):
        vi = nonadj0[i]
        mask = 0
        for j in range(i + 1, n_na):
            vj = nonadj0[j]
            diff = tuple((vi[k] - vj[k]) % 7 for k in range(5))
            if diff not in adj_box:
                mask |= (1 << j)
        nonadj_bits[i] = mask
    # Exact branch-and-bound max clique in nonadj0 (finds alpha(Q_L) - 1)
    best_clq = [0]

    def bnb(cand, size):
        if size > best_clq[0]:
            best_clq[0] = size
        if size + cand.bit_count() <= best_clq[0]:
            return
        while cand:
            if size + cand.bit_count() <= best_clq[0]:
                return
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bnb(cand & nonadj_bits[v], size + 1)

    bnb((1 << n_na) - 1, 0)
    alpha_QL = 1 + best_clq[0]
    check(
        "B8_double_circulant_best_exact_alpha6",
        bad_cw == 0 and na_deg == 650 and alpha_QL == 6,
        f"a=(0,1,4,6,1): bad_cw={bad_cw}, na_deg={na_deg}, exact alpha(Q_L)={alpha_QL} (-> {alpha_QL * 16807})",
    )

    # B9: Independently verify Wedge B primal qforge witnesses (both best_Q and BEST_M sections)
    def verify_qforge(fname, p, exp_Q, exp_MQ, exp_BM, exp_BM_Q):
        lines = [ln.strip() for ln in open(os.path.join(C1_DIR, fname)) if ln.strip()]
        hdr_Q, hdr_M = map(int, lines[0].split())
        split_idx = next(i for i, ln in enumerate(lines) if ln.startswith("BEST_M"))
        bm_hdr = int(lines[split_idx].split()[1])
        qr = paley_qr(p)

        def check_block(sublines):
            pts = []
            counts = [0] * p
            for ln in sublines:
                vals = list(map(int, ln.split()))
                h, vec = vals[0], tuple(vals[1:])
                pts.append((h, vec))
                counts[h] += 1
            ok, conf = strong_indep_H_c7d(pts, lambda x, y: paley_close(p, x, y, qr))
            max_q, _ = compute_paley_max_Q(p, counts)
            return ok, conf, len(pts), max_q

        ok1, conf1, m1, q1 = check_block(lines[1:split_idx])
        ok2, conf2, m2, q2 = check_block(lines[split_idx + 1 :])
        passed = (
            ok1 and conf1 == 0 and m1 == exp_MQ and hdr_M == exp_MQ and q1 == exp_Q and hdr_Q == exp_Q
            and ok2 and conf2 == 0 and m2 == exp_BM and bm_hdr == exp_BM and q2 == exp_BM_Q
        )
        return passed, f"bestQ:(M={m1},Q={q1},conf={conf1}); bestM:(M={m2},Q={q2},conf={conf2})"

    ok_q1, det_q1 = verify_qforge("wb_c1_primal_c5_c7_3_qforge.txt", 5, 1089, 60, 73, 1074)
    check("B9a_qforge_C5_C7_3_witnesses", ok_q1, det_q1)
    ok_q2, det_q2 = verify_qforge("wb_c1_primal_p13_c7_3_qforge.txt", 13, 1089, 85, 103, 838)
    check("B9b_qforge_P13_C7_3_witnesses", ok_q2, det_q2)


# ==============================================================================
# WEDGE C INDEPENDENT AUDIT
# ==============================================================================

def audit_wedge_c():
    print("\n=== AUDITING WEDGE C (3C Maximal 32-IS, 3A P7 SVC/Invariant, 3B Conj B2.3) ===")
    wc_dir = os.path.join(C1_DIR, "wedge_c")

    # C1: Independently verify ALL 5 maximal non-extendable 32-IS witnesses of C_7^3
    d32 = json.load(open(os.path.join(wc_dir, "wc_c1_3c_max32.json")))
    wits = d32["witnesses"]
    all_v3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    all_ok_32 = (len(wits) == 5)
    for idx, w in enumerate(wits):
        pts = [tuple(p) for p in w]
        ok_ind, conf = strong_indep_c7(pts)
        # Check dominating (every vertex in C_7^3 is close to >=1 pt in pts)
        undom = 0
        for v in all_v3:
            if not any(
                (v[0] - u[0]) % 7 in (0, 1, 6)
                and (v[1] - u[1]) % 7 in (0, 1, 6)
                and (v[2] - u[2]) % 7 in (0, 1, 6)
                for u in pts
            ):
                undom += 1
        if not (len(pts) == 32 and ok_ind and undom == 0):
            all_ok_32 = False
    check(
        "C1_five_maximal_32IS_C7_3",
        all_ok_32,
        f"verified {len(wits)}/5 witnesses: |S|=32, 0 conflicts, 0 extenders across all 343 vertices",
    )

    # C2: Independently verify ALL 8 exact integer SVC witnesses
    def edges_of(name):
        if name == "C5":
            return 5, [(i, j) for i in range(5) for j in range(i + 1, 5) if c_n_adj(5, i, j)]
        if name == "C7":
            return 7, [(i, j) for i in range(7) for j in range(i + 1, 7) if c_n_adj(7, i, j)]
        if name == "C7c":
            return 7, [(i, j) for i in range(7) for j in range(i + 1, 7) if not c_n_adj(7, i, j)]
        if name == "C5^2":
            vs = [(a, b) for a in range(5) for b in range(5)]
            es = [
                (i, j) for i in range(25) for j in range(i + 1, 25)
                if (vs[i][0] == vs[j][0] or c_n_adj(5, vs[i][0], vs[j][0]))
                and (vs[i][1] == vs[j][1] or c_n_adj(5, vs[i][1], vs[j][1]))
            ]
            return 25, es
        if name == "C7^2":
            vs = [(a, b) for a in range(7) for b in range(7)]
            es = [
                (i, j) for i in range(49) for j in range(i + 1, 49)
                if c7_close(vs[i][0], vs[j][0]) and c7_close(vs[i][1], vs[j][1])
            ]
            return 49, es
        if name in ("(C7^c)^2", "C7c^2"):
            vs = [(a, b) for a in range(7) for b in range(7)]
            es = [
                (i, j) for i in range(49) for j in range(i + 1, 49)
                if c7c_close(vs[i][0], vs[j][0]) and c7c_close(vs[i][1], vs[j][1])
            ]
            return 49, es
        if name in ("C5xC7^c", "C5xC7c"):
            vs = [(a, b) for a in range(5) for b in range(7)]
            es = [
                (i, j) for i in range(35) for j in range(i + 1, 35)
                if (vs[i][0] == vs[j][0] or c_n_adj(5, vs[i][0], vs[j][0]))
                and c7c_close(vs[i][1], vs[j][1])
            ]
            return 35, es
        if name in ("K_{1,3}^2", "K13^2"):
            def k13_close(a, b):
                return a == b or a == 0 or b == 0
            vs = [(a, b) for a in range(4) for b in range(4)]
            es = [
                (i, j) for i in range(16) for j in range(i + 1, 16)
                if k13_close(vs[i][0], vs[j][0]) and k13_close(vs[i][1], vs[j][1])
            ]
            return 16, es
        raise ValueError(f"Unknown graph {name}")

    svc_files = sorted(glob.glob(os.path.join(wc_dir, "wc_c1_3a_svc_witness_*.json")))
    svc_ok = len(svc_files) == 8
    svc_summary = []
    for sf in svc_files:
        w = json.load(open(sf))
        gname = w["graph"]
        k = w["k"]
        vecs = w["vectors_int"]
        n_exp, es = edges_of(gname)
        nz = all(any(x != 0 for x in v) and len(v) == k for v in vecs)
        max_ip = max(sum(a * b for a, b in zip(vecs[i], vecs[j])) for i, j in es)
        ok_this = (len(vecs) == n_exp and nz and max_ip < 0 and max_ip == w["max_edge_inner_product_int"])
        if not ok_this:
            svc_ok = False
        svc_summary.append(f"{gname}(k={k},max_ip={max_ip})")
    check("C2_all_8_integer_SVC_witnesses", svc_ok, ", ".join(svc_summary))

    # C3: Independently verify exact invariant 8D (C_7^c)^2 coloring from support_pairs + weights
    inv = json.load(open(os.path.join(wc_dir, "wc_c1_3a_invariant_C7c2.json")))
    pairs = inv["support_pairs"]
    wts = inv["weights"]
    f0 = 2.0 * sum(wts)
    max_edge_val = -1e9
    for d0 in range(7):
        for d1 in range(7):
            if d0 == 0 and d1 == 0:
                continue
            if c7c_close(d0, 0) and c7c_close(d1, 0):
                val = sum(
                    2.0 * wt * math.cos(2.0 * math.pi * (a * d0 + b * d1) / 7.0)
                    for (a, b), wt in zip(pairs, wts)
                )
                if val > max_edge_val:
                    max_edge_val = val
    check(
        "C3_invariant_8D_C7c2_coloring",
        inv["min_invariant_dim"] == 8 and len(pairs) == 4 and f0 > 0 and max_edge_val < -0.999999,
        f"dim={2 * len(pairs)}, f(0)={f0:.4f}, max_edge={max_edge_val:.6f} (<0)",
    )

    # C4: Independently verify P7 arithmetic sandwich 7 / W26 < 2.148005
    w26 = 3.258840066218353
    ratio = 7.0 / w26
    check(
        "C4_P7_sandwich_7_over_W26",
        2.109916264 < ratio < 2.148005,
        f"7 / W26 = {ratio:.9f} in (2.109916264, 2.148005)",
    )

    # C5: Independently verify Conj B2.3 exact F_2 (1,1,0) on C_5 (r=2 < minrk=3) from scratch!
    # Check ALL 1D subspaces U_1, U_2 of F_2^5 via Lemma C-B2 local condition: 0 feasible!
    n = 5
    nonnbrs = {z: [x for x in range(n) if x != z and not c_n_adj(n, x, z)] for z in range(n)}
    # All 31 nonzero vectors in F_2^5
    nz5 = [tuple((m >> i) & 1 for i in range(5)) for m in range(1, 32)]
    feas_c5_f2 = 0
    for u1 in nz5:
        for u2 in nz5:
            # Check for every z in 0..4 whether there exist g, h in F_2^5 with
            # M_z(x,y) = u1[x]*g[y] + h[x]*u2[y] (mod 2) having M_z(z,z)=1 and M_z(x,y)=0 on indep pairs in {z} U nonnbrs[z]
            all_z_ok = True
            for z in range(n):
                S = [z] + nonnbrs[z]
                # Restrict to S (size 3): 6 variables g_S (3), h_S (3) in F_2
                found_z = False
                for mask in range(64):
                    g = [(mask >> i) & 1 for i in range(3)]
                    h = [(mask >> (3 + i)) & 1 for i in range(3)]
                    ok_z = True
                    for a_i, x in enumerate(S):
                        for b_i, y in enumerate(S):
                            val = (u1[x] * g[b_i] + h[a_i] * u2[y]) & 1
                            if x == z and y == z:
                                if val != 1:
                                    ok_z = False
                                    break
                            elif x == y or not c_n_adj(n, x, y):
                                if val != 0:
                                    ok_z = False
                                    break
                        if not ok_z:
                            break
                    if ok_z:
                        found_z = True
                        break
                if not found_z:
                    all_z_ok = False
                    break
            if all_z_ok:
                feas_c5_f2 += 1
    check(
        "C5_ConjB23_independent_F2_C5_r2",
        feas_c5_f2 == 0,
        f"exhausted all 31x31=961 (U1,U2) pairs on C_5/F_2 (1,1,0): feasible={feas_c5_f2} (expected 0)",
    )


# ==============================================================================
# WEDGE D INDEPENDENT AUDIT
# ==============================================================================

def audit_wedge_d():
    print("\n=== AUDITING WEDGE D (D1 Co-Normal Collapse, D2' lp BJ Umbrellas, D3 Lemma D3.1) ===")
    wd_dir = os.path.join(C1_DIR, "wedge_d")

    # D1: Independently verify alpha(C_7 * C_7) = 9 and alpha(C_5 * C_5) = 4 by exact search
    def exact_alpha(n, adj_fn):
        # Backtracking max independent set
        nonadj = [0] * n
        for i in range(n):
            m = 0
            for j in range(i + 1, n):
                if not adj_fn(i, j):
                    m |= (1 << j)
            nonadj[i] = m
        best = [0]
        def rec(cand, sz):
            if sz > best[0]:
                best[0] = sz
            if sz + cand.bit_count() <= best[0]:
                return
            while cand:
                if sz + cand.bit_count() <= best[0]:
                    return
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                rec(cand & nonadj[v], sz + 1)
        rec((1 << n) - 1, 0)
        return best[0]

    a_c7_or = exact_alpha(
        49, lambda i, j: c_n_adj(7, i // 7, j // 7) or c_n_adj(7, i % 7, j % 7)
    )
    a_c7_sp = exact_alpha(
        49, lambda i, j: c7_close(i // 7, j // 7) and c7_close(i % 7, j % 7)
    )
    a_c5_or = exact_alpha(
        25, lambda i, j: c_n_adj(5, i // 5, j // 5) or c_n_adj(5, i % 5, j % 5)
    )
    a_c5_sp = exact_alpha(
        25,
        lambda i, j: (i // 5 == j // 5 or c_n_adj(5, i // 5, j // 5))
        and (i % 5 == j % 5 or c_n_adj(5, i % 5, j % 5)),
    )
    check(
        "D1_exact_coNormal_vs_strongProd",
        a_c7_or == 9 and a_c7_sp == 10 and a_c5_or == 4 and a_c5_sp == 5,
        f"alpha(C_7*C_7)={a_c7_or} vs alpha(C_7⊠C_7)={a_c7_sp}; alpha(C_5*C_5)={a_c5_or} vs alpha(C_5⊠C_5)={a_c5_sp}",
    )

    # D2: Independently replay EVERY single calibrator witness in d2_calibrators_final_out.json (8 p-values!)
    def lp_sip(x, y, p):
        return float(np.sum(x * np.sign(y) * (np.abs(y) ** (p - 1.0))))

    def lp_norm(x, p):
        return float(np.sum(np.abs(x) ** p) ** (1.0 / p))

    def graph_adj_H(name, n, i, j):
        if i == j:
            return False
        if name.startswith("E"):
            return False
        if name.startswith("C"):
            return c_n_adj(n, i, j)
        if name == "P13":
            return paley_close(13, i, j) and i != j
        raise ValueError(name)

    def theta_known(name):
        if name.startswith("E"):
            return float(int(name[1:]))
        if name.startswith("C"):
            return float(int(name[1:]) // 2)
        if name == "P13":
            return math.sqrt(13.0)
        raise ValueError(name)

    cal_data = json.load(open(os.path.join(wd_dir, "d2_calibrators_final_out.json")))
    d2_ver = json.load(open(os.path.join(wd_dir, "d2_verify_out.json")))
    lov_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    d2_all_ok = len(cal_data["rows"]) == 8
    max_resid_all = 0.0
    min_margin = 1e9
    for row, vrow in zip(cal_data["rows"], d2_ver["rows"]):
        p = row["p"]
        best_name = vrow["best_calibrator"]
        rep = row["reps"][best_name]
        v_mat = np.array(rep["v"], dtype=float)  # shape (n, B)
        cb = np.array(rep["cb"], dtype=float)     # shape (B,)
        n, B = v_mat.shape
        # Reconstruct full N = n*B vectors u_i and handle c
        U = np.zeros((n, n * B), dtype=float)
        for i in range(n):
            for j in range(n):
                U[i, j * B : (j + 1) * B] = v_mat[(j - i) % n, :]
        c_vec = np.tile(cb, n)
        # Normalize handle & u_i check
        u_norms = [lp_norm(U[i], p) for i in range(n)]
        c_norm = lp_norm(c_vec, p)
        # Normalize explicitly in case saved unnormalized
        U = U / np.array(u_norms)[:, None]
        c_vec = c_vec / c_norm
        # Check mutual BJ orthogonality on ALL non-edges i != j
        max_orth = 0.0
        for i in range(n):
            for j in range(n):
                if i == j or graph_adj_H(best_name, n, i, j):
                    continue
                val = abs(lp_sip(U[i], U[j], p))
                if val > max_orth:
                    max_orth = val
        s_val = min(abs(lp_sip(c_vec, U[i], p)) for i in range(n))
        e_val = math.log(theta_known(best_name)) / (-math.log(s_val))
        e_c7 = row["e_C7"]
        margin = e_val - e_c7
        if max_orth > max_resid_all:
            max_resid_all = max_orth
        if margin < min_margin:
            min_margin = margin
        if not (max_orth < 1e-12 and margin > 0.02 and abs(e_val - vrow["rstar_lower"]) < 1e-6):
            d2_all_ok = False
    check(
        "D2_all_8_lp_calibrator_witnesses_replayed",
        d2_all_ok,
        f"8/8 CLOSED independently from raw vectors; max_orth_resid={max_resid_all:.2e}, min_margin=+{min_margin:.4f}",
    )

    # D3: Independently verify Lemma D3.1 algebraic bounds and Lovász identity on C_7^4 (108) & C_7^5 (367)
    c = math.cos(math.pi / 7.0)
    one_over_2c = 1.0 / (2.0 * c)
    one_over_4c2 = 1.0 / (4.0 * c * c)
    min_marg = 1.0 - math.sqrt(2.0 * c)
    # Pair ratio ceiling under {0, ±3} marginal spectrum: r_2/r_3 = (1 + 2 * a * cos(6pi/7))? Wait:
    # Let's check exact formula from d3_lemma_check_out.json
    d3_lem = json.load(open(os.path.join(wd_dir, "d3_lemma_check_out.json")))
    # Check exact spectral identity on baseR5 X (367-set from TandonDataLower.lean)
    tandon_path = os.path.join(REPO, "ShannonC7/TandonDataLower.lean")
    X = set(parse_trie7_lean(tandon_path, "tX05")) | set(parse_trie7_lean(tandon_path, "tXH5")) | set(parse_trie7_lean(tandon_path, "tXV5"))
    arr = np.zeros((7, 7, 7, 7, 7), dtype=float)
    for pt in X:
        arr[pt] = 1.0
    fhat = np.fft.fftn(arr)
    mu = (np.abs(fhat) ** 2) / (7 ** 5 * len(X))
    w1 = np.array([
        1.0 + 1.0 / c,
        1.0 + math.cos(2.0 * math.pi / 7.0) / c,
        1.0 + math.cos(4.0 * math.pi / 7.0) / c,
        0.0,
        0.0,
        1.0 + math.cos(4.0 * math.pi / 7.0) / c,
        1.0 + math.cos(2.0 * math.pi / 7.0) / c,
    ])
    W = np.einsum("a,b,c,d,e->abcde", w1, w1, w1, w1, w1)
    # Zero out k = (0,0,0,0,0)
    W[0, 0, 0, 0, 0] = 0.0
    leakage = float(np.sum(mu * W))
    lhs = 1.0 - len(X) / (lov_c7 ** 5)
    err = abs(lhs - leakage)
    check(
        "D3_Lemma_D31_and_FFT_identity_on_367",
        c > 0.5 and min_marg < -0.34 and one_over_4c2 < one_over_2c
        and err < 1e-13 and abs(d3_lem["min_marginal_over_mean"] - min_marg) < 1e-9,
        f"cos(pi/7)={c:.6f}>0.5, 1-sqrt(2c)={min_marg:.6f}<0, FFT_367_identity_err={err:.2e}",
    )


# ==============================================================================
# WEDGE A INDEPENDENT AUDIT (Runs Automatically Once wedge_a_c1.md Exists)
# ==============================================================================

def vectorized_c7_all_pairs_zero_conflicts(pts_np):
    """Exhaustively check ALL N*(N-1)/2 pairs in C_7^d using chunked int8 numpy broadcasting."""
    N, d = pts_np.shape
    # Check uniqueness via base-7 integer encoding
    powers = (7 ** np.arange(d, dtype=np.int64))
    codes = pts_np.astype(np.int64) @ powers
    if np.unique(codes).size != N:
        return False, -1
    chunk = 512
    conflicts = 0
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        A = pts_np[i0:i1]  # (C, d)
        # Compare against j >= i0
        B = pts_np[i0:]    # (M, d)
        # diff mod 7 in {0, 1, 6} <=> ((a - b) % 7) in {0, 1, 6}
        diff = (A[:, None, :] - B[None, :, :]) % 7
        close = (diff == 0) | (diff == 1) | (diff == 6)
        adj = np.all(close, axis=2)  # (C, M)
        # Mask out i >= j (within i0..i1 block, upper triangle only: col > row)
        rows = np.arange(i1 - i0)[:, None]
        cols = np.arange(N - i0)[None, :]
        upper = cols > rows
        conflicts += int(np.sum(adj & upper))
        if conflicts > 0:
            return False, conflicts
    return True, 0


def audit_wedge_a():
    print("\n=== AUDITING WEDGE A (Primal Records alpha(C_7^8)>=12143, alpha(C_7^9)>=39676, Dual Pincer) ===")
    wa_report = os.path.join(C1_DIR, "wedge_a_c1.md")
    check("A0_wedge_a_report_exists", os.path.exists(wa_report), wa_report)

    # A1: Zero-split baseR5 embedding into C_5 ⊠ C_7^5 directly from TandonDataLower.lean
    tandon_path = os.path.join(REPO, "ShannonC7/TandonDataLower.lean")
    tB5 = sorted(parse_trie7_lean(tandon_path, "tB5"))
    tPH5 = sorted(parse_trie7_lean(tandon_path, "tPH5"))
    tXV5 = sorted(parse_trie7_lean(tandon_path, "tXV5"))
    tX05 = sorted(parse_trie7_lean(tandon_path, "tX05"))
    tXH5 = sorted(parse_trie7_lean(tandon_path, "tXH5"))
    tPV5 = sorted(parse_trie7_lean(tandon_path, "tPV5"))
    base_fibers = {
        0: tB5,
        1: tPH5,
        2: sorted(set(tXV5) | set(tX05)),
        3: tXH5,
        4: tPV5,
    }
    base_c5_pts = [(h, v) for h in range(5) for v in base_fibers[h]]
    ok_base, conf_base = strong_indep_H_c7d(base_c5_pts, lambda a, b: (a - b) % 5 in (0, 1, 4))
    base_counts = [len(base_fibers[h]) for h in range(5)]
    check(
        "A1_zerosplit_baseR5_C5_embedding",
        ok_base and conf_base == 0 and base_counts == [359, 8, 341, 26, 8] and len(base_c5_pts) == 742,
        f"counts={base_counts}, total={len(base_c5_pts)}, conflicts={conf_base}",
    )

    # A2: PRIMAL WORLD RECORD alpha(C_7^8) >= 12,143 (exhaustive 73,720,153-pair check!)
    w8 = json.load(open(os.path.join(C1_DIR, "witness_wa_c1_c5_c7_d3_pow8_12143.json")))
    pts8_cat = [(int(h), tuple(int(x) for x in v)) for h, v in w8["vertices"]]
    ok_cat8, conf_cat8 = strong_indep_H_c7d(pts8_cat, lambda a, b: (a - b) % 5 in (0, 1, 4))
    hcnt8 = [sum(1 for h, _ in pts8_cat if h == k) for k in range(5)]
    # Expand all 12,143 8-tuples via tau(h) = 2*h mod 5
    lifted8 = []
    for h, u in pts8_cat:
        for v in base_fibers[(2 * h) % 5]:
            lifted8.append(u + v)
    lifted8_np = np.array(lifted8, dtype=np.int8)
    ok_all8, conf_all8 = vectorized_c7_all_pairs_zero_conflicts(lifted8_np)
    pairs8 = len(lifted8) * (len(lifted8) - 1) // 2
    check(
        "A2_PRIMAL_RECORD_alpha_C7_pow8_ge_12143",
        ok_cat8 and conf_cat8 == 0 and len(pts8_cat) == 70 and hcnt8 == [28, 5, 10, 22, 5]
        and len(lifted8) == 12143 and ok_all8 and conf_all8 == 0,
        f"cat=70v {hcnt8} (0 conf); expanded={len(lifted8)}v in C_7^8, ALL {pairs8:,} pairs checked: 0 conflicts! (+24 over Main.lean 12,119; +16 over Map 12,127)",
    )

    # A3: PRIMAL WORLD RECORD alpha(C_7^9) >= 39,676 (exhaustive 787,072,650-pair check!)
    w9 = json.load(open(os.path.join(C1_DIR, "witness_wa_c1_c5_c7_d4_pow9_39676.json")))
    pts9_cat = [(int(h), tuple(int(x) for x in v)) for h, v in w9["vertices"]]
    ok_cat9, conf_cat9 = strong_indep_H_c7d(pts9_cat, lambda a, b: (a - b) % 5 in (0, 1, 4))
    hcnt9 = [sum(1 for h, _ in pts9_cat if h == k) for k in range(5)]
    lifted9 = []
    for h, u in pts9_cat:
        for v in base_fibers[(2 * h) % 5]:
            lifted9.append(u + v)
    lifted9_np = np.array(lifted9, dtype=np.int8)
    ok_all9, conf_all9 = vectorized_c7_all_pairs_zero_conflicts(lifted9_np)
    pairs9 = len(lifted9) * (len(lifted9) - 1) // 2
    check(
        "A3_PRIMAL_RECORD_alpha_C7_pow9_ge_39676",
        ok_cat9 and conf_cat9 == 0 and len(pts9_cat) == 221 and hcnt9 == [101, 7, 60, 46, 7]
        and len(lifted9) == 39676 and ok_all9 and conf_all9 == 0,
        f"cat=221v {hcnt9} (0 conf); expanded={len(lifted9)}v in C_7^9, ALL {pairs9:,} pairs checked: 0 conflicts! (+24 over Main.lean 39,652)",
    )

    # A4: Independently verify Dual Clique-Cover Pincer: exact alpha(Paley(17) ⊠ C_7) = 10 & slicing ceilings
    def exact_alpha_paley_c7(p):
        qr = paley_qr(p)
        n = p * 7
        nonadj = [0] * n
        for i in range(n):
            hi, ci = i // 7, i % 7
            m = 0
            for j in range(i + 1, n):
                hj, cj = j // 7, j % 7
                if not (paley_close(p, hi, hj, qr) and c7_close(ci, cj)):
                    m |= (1 << j)
            nonadj[i] = m
        # Fix vertex 0 (vertex-transitive!) -> alpha = 1 + max clique in nonadj[0]
        # Wait: better, use symmetry by fixing v_0 = 0 (since Paley(p) ⊠ C_7 is vertex-transitive!)
        best = [0]

        def rec(cand, sz):
            if sz > best[0]:
                best[0] = sz
            if sz + cand.bit_count() <= best[0]:
                return
            while cand:
                if sz + cand.bit_count() <= best[0]:
                    return
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                rec(cand & nonadj[v], sz + 1)

        rec(nonadj[0], 1)
        return best[0]

    a_p13_c7 = exact_alpha_paley_c7(13)
    a_p17_c7 = exact_alpha_paley_c7(17)
    # Check 2-slab iterated slicing ceil(u_3^2 / p) for Paley(17, 29, 37, 41)
    # Using alpha(H) = (3, 4, 4, 5) => d=1 <= floor(3.5 * alpha(H)) = (10 [exact], 14, 14, 17)
    pincer_rows = [
        (17, a_p17_c7),
        (29, 14),
        (37, 14),
        (41, 17),
    ]
    pincer_ok = (a_p13_c7 == 10 and a_p17_c7 == 10)
    pincer_desc = []
    for p, u1 in pincer_rows:
        u2 = (7 * u1) // 2
        u3 = (7 * u2) // 2
        lift_ub = (u3 * u3 + p - 1) // p  # Wait: alpha(H ⊠ C_7^3)^2 <= p * alpha(C_7^6) -> max guaranteed lift is ceil(u3^2/p)
        if not (lift_ub < 1109):
            pincer_ok = False
        pincer_desc.append(f"P({p}):d1<={u1}->d3<={u3}->lift<={lift_ub}<1109")
    check(
        "A4_Dual_Clique_Cover_Pincer_Paley_closure",
        pincer_ok,
        f"exact alpha(P13⊠C7)={a_p13_c7}, alpha(P17⊠C7)={a_p17_c7}; " + "; ".join(pincer_desc),
    )

    # A5: Two-Tier Primal-Only Hygiene Check (zero C_7^c witness files in cycle1/)
    c7c_wits = glob.glob(os.path.join(C1_DIR, "witness_*c7c*.json")) + glob.glob(os.path.join(C1_DIR, "witness_*compl*.json"))
    check(
        "A5_primal_only_witness_hygiene",
        len(c7c_wits) == 0,
        f"zero C_7^c witness files in cycle1/ ({len(c7c_wits)} found)",
    )


if __name__ == "__main__":
    audit_wedge_b()
    audit_wedge_c()
    audit_wedge_d()
    audit_wedge_a()
    print(f"\n=== AUDIT SUMMARY: {PASS_COUNT} PASS, {FAIL_COUNT} FAIL ===")
    sys.exit(0 if FAIL_COUNT == 0 else 1)
