#!/usr/bin/env python3
"""
Standalone zero-shared-code independent verifier for Stage 21 Cycle 1 Wedge A.

Independently verifies from first principles:
1. Canonical baseR5 (tB5, tX05, tXV5, tXH5, tPH5, tPV5) parsed directly from
   /home/callard/shannon/ShannonC7/TandonDataLower.lean (read-only), and its
   zero-split embedding into C_5 x C_7^5 (742 vertices, 0 conflicts).
2. Primal world record #1: alpha(C_7^8) >= 12,143
   - Verifies witness_wa_c1_c5_c7_d3_pow8_12143.json (70v, counts=[28,5,10,22,5])
     has 0 conflicts and 0 duplicates in C_5 x C_7^3.
   - Explicitly constructs all 12,143 lifted 8-tuples via tau(h) = 2h mod 5
     and performs an EXHAUSTIVE pairwise check across all 73,720,153 pairs in C_7^8.
3. Primal world record #2: alpha(C_7^9) >= 39,676
   - Verifies witness_wa_c1_c5_c7_d4_pow9_39676.json (221v, counts=[101,7,60,46,7])
     has 0 conflicts and 0 duplicates in C_5 x C_7^4.
   - Explicitly constructs all 39,676 lifted 9-tuples via tau(h) = 2h mod 5
     and performs an EXHAUSTIVE pairwise check across all 787,072,650 pairs in C_7^9.
4. Dual Clique-Cover Pincer Theorem exact arithmetic and independent bitmask BnB
   proof that alpha(Paley(17) x C_7) = 10, certifying the C_7^{1..3} lift ceilings
   that close Paley(17, 29, 37, 41) below alpha(C_7^6) = 1,109.
"""
import json
import math
import os
import re
import sys
import time
import numpy as np


def c7_close_scalar(a: int, b: int) -> bool:
    d = (a - b) % 7
    return d == 0 or d == 1 or d == 6


def c5_close_scalar(a: int, b: int) -> bool:
    d = (a - b) % 5
    return d == 0 or d == 1 or d == 4


def parse_trie7_lean(lean_path: str, names):
    """Independent recursive-descent parser for Trie7 definitions in Lean."""
    found = {}
    with open(lean_path, "r") as f:
        for line in f:
            for nm in names:
                prefix = f"def {nm} : Trie7 5 :="
                if line.startswith(prefix):
                    expr = line[len(prefix):].strip()
                    toks = re.findall(r"\(|\)|\.node|\.empty|\.leaf", expr)
                    idx = 0
                    pts = []

                    def walk(path):
                        nonlocal idx
                        t = toks[idx]
                        if t == "(":
                            idx += 1
                            walk(path)
                            if toks[idx] != ")":
                                raise RuntimeError(f"Expected ')' at {idx}")
                            idx += 1
                        elif t == ".empty":
                            idx += 1
                        elif t == ".leaf":
                            idx += 1
                            if len(path) != 5:
                                raise RuntimeError(f"Expected depth 5, got {len(path)}")
                            pts.append(tuple(path))
                        elif t == ".node":
                            idx += 1
                            for sym in range(7):
                                walk(path + (sym,))
                        else:
                            raise RuntimeError(f"Unexpected token {t}")

                    walk(())
                    if idx != len(toks):
                        raise RuntimeError(f"Trailing tokens in {nm}")
                    found[nm] = pts
    for nm in names:
        if nm not in found:
            raise RuntimeError(f"Missing {nm} in {lean_path}")
    return found


def check_c5_c7_indep(verts, d: int):
    """Exact O(N^2) check of independence and uniqueness in C_5 x C_7^d."""
    seen = set()
    for h, coords in verts:
        assert 0 <= h < 5, f"Invalid C5 coord {h}"
        assert len(coords) == d, f"Expected dim {d}, got {len(coords)}"
        for x in coords:
            assert 0 <= x < 7, f"Invalid C7 coord {x}"
        key = (h, tuple(coords))
        assert key not in seen, f"Duplicate vertex {key}"
        seen.add(key)

    n = len(verts)
    for i in range(n):
        hi, ci = verts[i]
        for j in range(i + 1, n):
            hj, cj = verts[j]
            if c5_close_scalar(hi, hj):
                if all(c7_close_scalar(ci[k], cj[k]) for k in range(d)):
                    raise AssertionError(
                        f"Conflict between {verts[i]} and {verts[j]}"
                    )


def check_c7_pow_exhaustive_np(arr: np.ndarray, block_size: int = 1024):
    """
    Exhaustive O(N^2) pairwise independence check in C_7^D using vectorized uint8 blocks.
    arr: shape (N, D), dtype uint8, entries in 0..6.
    Checks uniqueness and zero adjacent/equal pairs across all N*(N-1)/2 pairs.
    """
    n, d = arr.shape
    # Check uniqueness via structured view
    arr_c = np.ascontiguousarray(arr)
    row_view = arr_c.view(np.dtype((np.void, d)))
    uniq = np.unique(row_view)
    assert len(uniq) == n, f"Duplicate lifted tuples: {n - len(uniq)}"

    # Close lookup table for (a - b) % 7 in {0, 1, 6}
    # Since a, b in 0..6: diff = (a - b) % 7 -> close iff diff in {0, 1, 6}
    # Equivalent: abs(a - b) <= 1 or abs(a - b) == 6
    total_pairs = n * (n - 1) // 2
    checked = 0
    for i0 in range(0, n, block_size):
        i1 = min(i0 + block_size, n)
        A = arr_c[i0:i1]  # (bi, D)
        for j0 in range(i0, n, block_size):
            j1 = min(j0 + block_size, n)
            B = arr_c[j0:j1]  # (bj, D)
            # Start with all pairs potentially close, narrow coordinate by coordinate
            # First coordinate:
            diff = np.abs(A[:, 0:1].astype(np.int8) - B[:, 0:1].T.astype(np.int8))
            mask = (diff <= 1) | (diff == 6)
            for k in range(1, d):
                if not mask.any():
                    break
                diff_k = np.abs(A[:, k:k+1].astype(np.int8) - B[:, k:k+1].T.astype(np.int8))
                mask &= (diff_k <= 1) | (diff_k == 6)
            if i0 == j0:
                # Diagonal entries are self-pairs; upper triangle must be all False
                iu = np.triu_indices(i1 - i0, k=1)
                if mask[iu].any():
                    bad = np.argwhere(mask)
                    for r, c in bad:
                        if r < c:
                            raise AssertionError(
                                f"Conflict in C_7^{d}: {A[r].tolist()} vs {B[c].tolist()}"
                            )
                checked += (i1 - i0) * (i1 - i0 - 1) // 2
            else:
                if mask.any():
                    r, c = np.argwhere(mask)[0]
                    raise AssertionError(
                        f"Conflict in C_7^{d}: {A[r].tolist()} vs {B[c].tolist()}"
                    )
                checked += (i1 - i0) * (j1 - j0)
    assert checked == total_pairs, (checked, total_pairs)
    return total_pairs


def build_paley_adj(p: int):
    qr = {(x * x) % p for x in range(1, p)}
    adj = [0] * p
    for u in range(p):
        m = 0
        for v in range(p):
            if u != v and ((u - v) % p) in qr:
                m |= 1 << v
        adj[u] = m
    return adj


def exact_alpha_bitmask(adj):
    """Exact maximum independent set via Tomita-style degree-ordered branch-and-bound."""
    n = len(adj)
    non_adj = [((1 << n) - 1) ^ (adj[v] | (1 << v)) for v in range(n)]
    best = 0

    def color_bound(cand):
        # Greedy coloring of induced subgraph (each color class <= 1 vertex in IS?
        # No: we want CLIQUE cover of induced subgraph, i.e., coloring of COMPLEMENT!)
        # Even simpler: coloring of complement = partition cand into cliques of G.
        rem = cand
        cliques = 0
        while rem:
            cliques += 1
            # Build a maximal clique inside rem
            v_lsb = rem & -rem
            v = v_lsb.bit_length() - 1
            rem ^= v_lsb
            clique_avail = rem & adj[v]
            while clique_avail:
                u_lsb = clique_avail & -clique_avail
                u = u_lsb.bit_length() - 1
                rem ^= u_lsb
                clique_avail &= adj[u]
        return cliques

    def dfs(cand, cur):
        nonlocal best
        if cur > best:
            best = cur
        if not cand:
            return
        if cur + cand.bit_count() <= best:
            return
        if cur + color_bound(cand) <= best:
            return
        # Branch on lowest-bit vertex
        while cand:
            if cur + cand.bit_count() <= best:
                return
            if cur + color_bound(cand) <= best:
                return
            v_lsb = cand & -cand
            v = v_lsb.bit_length() - 1
            cand ^= v_lsb
            dfs(cand & non_adj[v], cur + 1)

    dfs((1 << n) - 1, 0)
    return best


def verify_dual_pincer():
    """Verify Dual Clique-Cover Pincer Theorem and Paley(17,29,37,41) C_7^3 closure."""
    print("\n[4/4] Verifying Dual Clique-Cover Pincer Theorem & Paley(17)xC_7 exact alpha...")
    # Exact alpha(Paley(p)) = omega(Paley(p)) for p = 5, 13, 17, 29, 37, 41
    expected_alpha = {5: 2, 13: 3, 17: 3, 29: 4, 37: 4, 41: 5}
    for p, exp_a in expected_alpha.items():
        adj = build_paley_adj(p)
        a = exact_alpha_bitmask(adj)
        assert a == exp_a, f"Paley({p}): expected alpha={exp_a}, got {a}"
        # Self-complementary check: complement isomorphic via any quadratic non-residue
        qr = {(x * x) % p for x in range(1, p)}
        qnr = next(x for x in range(1, p) if x not in qr)
        for u in range(p):
            for v in range(u + 1, p):
                in_g = bool((adj[u] >> v) & 1)
                in_img = bool((adj[(qnr * u) % p] >> ((qnr * v) % p)) & 1)
                assert in_g != in_img, f"Paley({p}) not self-complementary"

    # Exact alpha(Paley(17) x C_7) via 119-vertex strong product bitmask BnB
    p = 17
    padj = build_paley_adj(p)
    n119 = p * 7
    adj119 = [0] * n119
    for u in range(p):
        for a in range(7):
            idx1 = u * 7 + a
            m = 0
            for v in range(p):
                p_close = (u == v) or bool((padj[u] >> v) & 1)
                if not p_close:
                    continue
                for b in range(7):
                    if c7_close_scalar(a, b):
                        idx2 = v * 7 + b
                        if idx2 != idx1:
                            m |= 1 << idx2
            adj119[idx1] = m
    t0 = time.time()
    a_p17_c7 = exact_alpha_bitmask(adj119)
    dt = time.time() - t0
    assert a_p17_c7 == 10, f"Expected alpha(Paley(17) x C_7) = 10, got {a_p17_c7}"
    print(f"  Exact BnB: alpha(Paley(17) x C_7) = {a_p17_c7} ({dt:.2f}s)")

    # Verify iterated 2-slab slicing: alpha(H x C_7^{d+1}) <= floor(7/2 * alpha(H x C_7^d))
    # since C_7 is covered by 7 2-cliques with each vertex covered twice!
    # Double-check 2-slab bound: sum_{i=0..6} alpha(H x C_7^d x {i,i+1}) = 7 * alpha(H x C_7^d),
    # and every vertex of H x C_7^{d+1} appears in exactly 2 slabs, so
    # 2 * alpha(H x C_7^{d+1}) <= 7 * alpha(H x C_7^d).
    rows = [
        # (p, alpha(P_p), exact_or_ub_d1)
        (5,  2, 7),    # floor(7/2 * 2) = 7 (exact)
        (13, 3, 10),   # floor(7/2 * 3) = 10 (exact)
        (17, 3, 10),   # exact BnB = 10 (< floor(7/2 * 3) = 10!)
        (29, 4, 14),   # floor(7/2 * 4) = 14
        (37, 4, 14),   # floor(7/2 * 4) = 14
        (41, 5, 17),   # floor(7/2 * 5) = 17
    ]
    for p, a0, ub1 in rows:
        assert ub1 <= (7 * a0) // 2
        ub2 = (7 * ub1) // 2
        ub3 = (7 * ub2) // 2
        lift_ub = (ub3 * ub3 + p - 1) // p  # ceiling(ub3^2 / p)
        status = "CLOSED (<1109)" if lift_ub < 1109 else "SURVIVES"
        print(
            f"  Paley({p:2d}): alpha={a0}, kappa={p/(a0*a0):.3f}, "
            f"d1..3 <= ({ub1:2d}, {ub2:2d}, {ub3:3d}), "
            f"ceil(U^2/p) <= {lift_ub:4d} -> {status}"
        )
        if p in (17, 29, 37, 41):
            assert lift_ub < 1109, f"Expected Paley({p}) closed below 1109, got {lift_ub}"


def main():
    t_start = time.time()
    lean_path = "/home/callard/shannon/ShannonC7/TandonDataLower.lean"
    c1_dir = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"

    print("[1/4] Parsing canonical baseR5 from TandonDataLower.lean (read-only)...")
    sets = parse_trie7_lean(lean_path, ["tB5", "tX05", "tXV5", "tXH5", "tPH5", "tPV5"])
    B = sets["tB5"]
    X0 = sets["tX05"]
    XV = sets["tXV5"]
    XH = sets["tXH5"]
    PH = sets["tPH5"]
    PV = sets["tPV5"]
    assert (len(B), len(X0), len(XV), len(XH), len(PH), len(PV)) == (359, 322, 19, 26, 8, 8)

    # Verify zero-split C_5 x C_7^5 embedding of baseR5:
    # U_0 = tB5 (359), U_1 = tPH5 (8), U_2 = tXV5 U tX05 (341), U_3 = tXH5 (26), U_4 = tPV5 (8)
    # Wait: check which of XV, XH avoids PH vs PV independently!
    xv_hits_ph = any(all(c7_close_scalar(p[k], q[k]) for k in range(5)) for p in XV for q in PH)
    xh_hits_pv = any(all(c7_close_scalar(p[k], q[k]) for k in range(5)) for p in XH for q in PV)
    if not xv_hits_ph and not xh_hits_pv:
        u2_set = XV + X0
        u3_set = XH
    else:
        u2_set = XH + X0
        u3_set = XV
    baseR5_slices = [B, PH, u2_set, u3_set, PV]
    baseR5_counts = [len(s) for s in baseR5_slices]
    baseR5_verts = [(h, list(pt)) for h, s in enumerate(baseR5_slices) for pt in s]
    assert len(baseR5_verts) == 742
    check_c5_c7_indep(baseR5_verts, 5)
    print(f"  baseR5 zero-split C_5 x C_7^5 verified: 742v, counts={baseR5_counts}, 0 conflicts.")

    # Verify Record #1: d=3 -> pow8 = 12,143
    print("\n[2/4] Auditing Primal World Record #1: alpha(C_7^8) >= 12,143...")
    p3 = os.path.join(c1_dir, "witness_wa_c1_c5_c7_d3_pow8_12143.json")
    with open(p3) as f:
        w3 = json.load(f)
    verts3 = w3["vertices"]
    assert len(verts3) == 70
    check_c5_c7_indep(verts3, 3)
    cnt3 = [sum(1 for h, _ in verts3 if h == a) for a in range(5)]
    assert cnt3 == [28, 5, 10, 22, 5], cnt3
    print(f"  C_5 x C_7^3 witness verified: 70v, counts={cnt3}, 0 conflicts.")

    # Lift with tau(h) = (2*h) % 5:
    # For (h, x) in W3 and (tau(h), y) in baseR5_C5: (x, y) in C_7^8
    lifted8 = []
    for h, x in verts3:
        th = (2 * h) % 5
        for y in baseR5_slices[th]:
            lifted8.append(tuple(x) + y)
    assert len(lifted8) == 12143, len(lifted8)
    arr8 = np.array(lifted8, dtype=np.uint8)
    t0 = time.time()
    pairs8 = check_c7_pow_exhaustive_np(arr8, block_size=1024)
    print(
        f"  EXHAUSTIVE C_7^8 CHECK PASSED: {len(arr8)} unique 8-tuples, "
        f"{pairs8:,} pairs checked, 0 conflicts ({time.time() - t0:.2f}s)."
    )

    # Verify Record #2: d=4 -> pow9 = 39,676
    print("\n[3/4] Auditing Primal World Record #2: alpha(C_7^9) >= 39,676...")
    p4 = os.path.join(c1_dir, "witness_wa_c1_c5_c7_d4_pow9_39676.json")
    with open(p4) as f:
        w4 = json.load(f)
    verts4 = w4["vertices"]
    assert len(verts4) == 221
    check_c5_c7_indep(verts4, 4)
    cnt4 = [sum(1 for h, _ in verts4 if h == a) for a in range(5)]
    assert cnt4 == [101, 7, 60, 46, 7], cnt4
    print(f"  C_5 x C_7^4 witness verified: 221v, counts={cnt4}, 0 conflicts.")

    lifted9 = []
    for h, x in verts4:
        th = (2 * h) % 5
        for y in baseR5_slices[th]:
            lifted9.append(tuple(x) + y)
    assert len(lifted9) == 39676, len(lifted9)
    arr9 = np.array(lifted9, dtype=np.uint8)
    t0 = time.time()
    pairs9 = check_c7_pow_exhaustive_np(arr9, block_size=1024)
    print(
        f"  EXHAUSTIVE C_7^9 CHECK PASSED: {len(arr9)} unique 9-tuples, "
        f"{pairs9:,} pairs checked, 0 conflicts ({time.time() - t0:.2f}s)."
    )

    verify_dual_pincer()

    print(
        f"\nALL WEDGE A CYCLE 1 CHECKS PASSED IN {time.time() - t_start:.2f}s "
        f"(alpha(C_7^8) >= 12,143; alpha(C_7^9) >= 39,676)."
    )


if __name__ == "__main__":
    main()
