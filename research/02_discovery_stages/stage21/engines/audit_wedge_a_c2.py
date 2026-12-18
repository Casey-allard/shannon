#!/usr/bin/env python3
"""
Standalone zero-shared-code independent verifier for Stage 21 Cycle 2 Wedge A.

Independently verifies from first principles:
1. Canonical zero-split baseR5 embedding in C_5 x C_7^5 parsed directly from
   /home/callard/shannon/ShannonC7/TandonDataLower.lean (read-only).
2. Canonical C_5-embedding of s15SepP0 parsed directly from
   /home/callard/shannon/ShannonC7/Pow15to19Lower.lean (read-only), verifying
   every within-fiber and adjacent-fiber separation against sep_p0.
3. Primal World Record #1: alpha(C_7^9) >= 39,684 (or higher if updated)
   - Checks 0 conflicts & 0 duplicates on the canonical C_5 x C_7^4 witness.
   - Explicitly constructs ALL lifted 9-tuples via tau(h) = 2h mod 5 and performs
     an EXHAUSTIVE pairwise check across all N*(N-1)/2 pairs in C_7^9.
4. Primal World Record #2: alpha(C_7^18) >= 1,643,048,719 (+4,825,296 vs Main.lean)
   - Re-verifies Cycle 1's 70v C_5 x C_7^3 witness and exact lift against s15SepP0.
5. Primal World Record #3: alpha(C_7^19) >= 5,359,696,580 (+6,900,728 vs Main.lean)
   - Verifies exact lift of the new C_5 x C_7^4 witness against s15SepP0.
"""
import json
import os
import re
import time
import numpy as np


def c7_close(a: int, b: int) -> bool:
    d = (a - b) % 7
    return d == 0 or d == 1 or d == 6


def c5_close(a: int, b: int) -> bool:
    d = (a - b) % 5
    return d == 0 or d == 1 or d == 4


def parse_trie7_lean(lean_path: str, names):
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
                            assert toks[idx] == ")"
                            idx += 1
                        elif t == ".empty":
                            idx += 1
                        elif t == ".leaf":
                            idx += 1
                            assert len(path) == 5
                            pts.append(tuple(path))
                        elif t == ".node":
                            idx += 1
                            for sym in range(7):
                                walk(path + (sym,))
                        else:
                            raise RuntimeError(f"Unexpected token {t}")

                    walk(())
                    assert idx == len(toks)
                    found[nm] = pts
    for nm in names:
        assert nm in found, f"Missing {nm}"
    return found


def parse_s15_lean(lean_path: str):
    with open(lean_path, "r") as f:
        txt = f.read()
    # Parse sep_p0
    m = re.search(r"def sep_p0\s*\(i j : Fin 19\)\s*:\s*Bool\s*:=\s*match i\.val, j with(.*?)(?:\n\n|\nprivate |\ndef |\ntheorem )", txt, re.S)
    assert m, "sep_p0 not found"
    sep = [[False] * 19 for _ in range(19)]
    for line in m.group(1).splitlines():
        line = line.strip()
        if not line.startswith("|"):
            continue
        lhs, rhs = line[1:].split("=>", 1)
        lhs_i = lhs.split(",")[0].strip()
        i = 18 if lhs_i == "_" else int(lhs_i)
        for j in [int(x) for x in re.findall(r"j\.val\s*==\s*(\d+)", rhs)]:
            sep[i][j] = True
    for i in range(19):
        assert not sep[i][i]
        for j in range(19):
            assert sep[i][j] == sep[j][i]

    # Parse s15Card
    mc = re.search(r"def s15Card : Fin 19 → ℕ(.*?)(?:\n\n|\nprivate |\ntheorem )", txt, re.S)
    assert mc, "s15Card not found"
    cards = [0] * 19
    for line in mc.group(1).splitlines():
        line = line.strip()
        if not line.startswith("|"):
            continue
        lhs, rhs = line[1:].split("=>", 1)
        lhs = lhs.strip()
        i = 18 if lhs == "_" else int(lhs)
        cards[i] = int(rhs.strip())
    return sep, cards


def verify_c5_c7_indep(verts, d: int):
    seen = set()
    for h, coords in verts:
        assert 0 <= h < 5 and len(coords) == d
        for x in coords:
            assert 0 <= x < 7
        key = (h, tuple(coords))
        assert key not in seen, f"Duplicate vertex {key}"
        seen.add(key)
    n = len(verts)
    for i in range(n):
        hi, ci = verts[i]
        for j in range(i + 1, n):
            hj, cj = verts[j]
            if c5_close(hi, hj):
                if all(c7_close(ci[k], cj[k]) for k in range(d)):
                    raise AssertionError(f"Conflict between {verts[i]} and {verts[j]}")


def verify_c7_pow_exhaustive(arr: np.ndarray, block_size: int = 1024):
    n, d = arr.shape
    arr_c = np.ascontiguousarray(arr)
    uniq = np.unique(arr_c.view(np.dtype((np.void, d))))
    assert len(uniq) == n, f"Duplicate tuples: {n - len(uniq)}"
    total_pairs = n * (n - 1) // 2
    checked = 0
    for i0 in range(0, n, block_size):
        i1 = min(i0 + block_size, n)
        A = arr_c[i0:i1]
        for j0 in range(i0, n, block_size):
            j1 = min(j0 + block_size, n)
            B = arr_c[j0:j1]
            diff = np.abs(A[:, 0:1].astype(np.int8) - B[:, 0:1].T.astype(np.int8))
            mask = (diff <= 1) | (diff == 6)
            for k in range(1, d):
                if not mask.any():
                    break
                dk = np.abs(A[:, k:k+1].astype(np.int8) - B[:, k:k+1].T.astype(np.int8))
                mask &= (dk <= 1) | (dk == 6)
            if i0 == j0:
                iu = np.triu_indices(i1 - i0, k=1)
                assert not mask[iu].any(), "Conflict found in diagonal block!"
                checked += (i1 - i0) * (i1 - i0 - 1) // 2
            else:
                assert not mask.any(), "Conflict found in off-diagonal block!"
                checked += (i1 - i0) * (j1 - j0)
    assert checked == total_pairs
    return total_pairs


def main():
    t0 = time.time()
    # 1. Zero-split baseR5 in C_5 x C_7^5
    print("[1/5] Parsing & verifying zero-split baseR5 from TandonDataLower.lean...")
    sets = parse_trie7_lean(
        "/home/callard/shannon/ShannonC7/TandonDataLower.lean",
        ["tB5", "tX05", "tXV5", "tXH5", "tPH5", "tPV5"],
    )
    b5_slices = [
        sets["tB5"],
        sets["tPH5"],
        sets["tXV5"] + sets["tX05"],
        sets["tXH5"],
        sets["tPV5"],
    ]
    b5_cnt = [len(s) for s in b5_slices]
    assert b5_cnt == [359, 8, 341, 26, 8], b5_cnt
    b5_verts = [(h, list(p)) for h, s in enumerate(b5_slices) for p in s]
    verify_c5_c7_indep(b5_verts, 5)
    print(f"  PASS: baseR5 C_5xC_7^5 verified (742v, counts={b5_cnt}, 0 conflicts).")

    # 2. s15SepP0 C_5-embedding
    print("\n[2/5] Parsing & verifying s15SepP0 C_5-embedding from Pow15to19Lower.lean...")
    sep_p0, s15_card = parse_s15_lean("/home/callard/shannon/ShannonC7/Pow15to19Lower.lean")
    s15_fibers = [[0], [1, 3, 5], [7, 9, 11, 14, 15], [8, 10, 12, 13], [2, 4, 6]]
    s15_cnt = []
    for h, fib in enumerate(s15_fibers):
        assert len(fib) == len(set(fib))
        for a in range(len(fib)):
            for b in range(a + 1, len(fib)):
                assert sep_p0[fib[a]][fib[b]], f"Within fiber {h}: ({fib[a]},{fib[b]}) not sep"
        s15_cnt.append(sum(s15_card[x] for x in fib))
    for h in range(5):
        h2 = (h + 1) % 5
        for x in s15_fibers[h]:
            for y in s15_fibers[h2]:
                assert x != y and sep_p0[x][y], f"Across ({h},{h2}): ({x},{y}) not sep"
    assert s15_cnt == [46990439, 2504616, 41253285, 8180458, 2504616], s15_cnt
    print(f"  PASS: s15SepP0 C_5-embedding verified (counts={s15_cnt}, 0 separation violations).")

    # 3. Record #1: alpha(C_7^9) >= 39,684 (EXHAUSTIVE pairwise check!)
    print("\n[3/5] Auditing Primal Record #1: alpha(C_7^9) >= 39,684...")
    w4_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json"
    with open(w4_path) as f:
        w4 = json.load(f)
    verts4 = w4["vertices"]
    verify_c5_c7_indep(verts4, 4)
    cnt4 = [sum(1 for h, _ in verts4 if h == a) for a in range(5)]
    u1_set = {tuple(c) for h, c in verts4 if h == 1}
    u4_set = {tuple(c) for h, c in verts4 if h == 4}
    assert len(u1_set & u4_set) == 0, "Expected U1 ∩ U4 = empty"
    lifted9 = []
    for h, x in verts4:
        th = (2 * h) % 5
        for y in b5_slices[th]:
            lifted9.append(tuple(x) + y)
    assert len(lifted9) == w4["baseR5_lift_size"] and len(lifted9) >= 39684, len(lifted9)
    arr9 = np.array(lifted9, dtype=np.uint8)
    t1 = time.time()
    pairs9 = verify_c7_pow_exhaustive(arr9, block_size=1024)
    print(
        f"  PASS: C_5xC_7^4 ({len(verts4)}v, counts={cnt4}, |U1∩U4|=0) lifts to {len(arr9):,} unique 9-tuples; "
        f"ALL {pairs9:,} pairs checked, 0 conflicts ({time.time() - t1:.2f}s)."
    )

    # 4. Record #2: alpha(C_7^18) >= 1,643,048,719
    print("\n[4/5] Auditing Primal Record #2: alpha(C_7^18) >= 1,643,048,719...")
    w3_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"
    with open(w3_path) as f:
        w3 = json.load(f)
    verts3 = w3["vertices"]
    verify_c5_c7_indep(verts3, 3)
    cnt3 = [sum(1 for h, _ in verts3 if h == a) for a in range(5)]
    lift18 = sum(cnt3[h] * s15_cnt[(2 * h) % 5] for h in range(5))
    assert lift18 == 1643048719, lift18
    print(
        f"  PASS: C_5xC_7^3 ({len(verts3)}v, counts={cnt3}) x s15SepP0 -> {lift18:,} "
        f"(+{lift18 - 1638223423:,} over Main.lean 1,638,223,423)."
    )

    # 5. Record #3: alpha(C_7^19) >= 5,359,696,580
    print("\n[5/5] Auditing Primal Record #3: alpha(C_7^19) >= 5,359,696,580...")
    lift19 = sum(cnt4[h] * s15_cnt[(2 * h) % 5] for h in range(5))
    assert lift19 == w4["s15_lift_size"] and lift19 >= 5359696580, lift19
    print(
        f"  PASS: C_5xC_7^4 ({len(verts4)}v, counts={cnt4}) x s15SepP0 -> {lift19:,} "
        f"(+{lift19 - 5352795852:,} over Main.lean 5,352,795,852)."
    )

    print(
        f"\nALL WEDGE A CYCLE 2 CHECKS PASSED IN {time.time() - t0:.2f}s!\n"
        f"  NEW PRIMAL RECORDS: d=9 >= {len(arr9):,}; d=18 >= {lift18:,}; d=19 >= {lift19:,}."
    )


if __name__ == "__main__":
    main()
