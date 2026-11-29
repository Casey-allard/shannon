#!/usr/bin/env python3
"""Deterministic generator for `ShannonC7/J10ppDataLower.lean` (`J_{10}^{++}` pure-kernel data)."""

from __future__ import annotations

import argparse
import itertools
import json
from collections import defaultdict
from pathlib import Path

DEFAULT_BUNDLE_CERT = Path(
    "/mnt/nvme2tb/shannon_external/c7_proof_bundle/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json"
)
DEFAULT_J10PP_CERT = Path(
    "/mnt/nvme2tb/shannon_research/track_a_lower/subst_arch/winner_j10pp_d660_cert.json"
)
DEFAULT_OUT = Path(__file__).resolve().parents[2] / "ShannonC7" / "J10ppDataLower.lean"

POW7_5 = [2401, 343, 49, 7, 1]
N5 = 16807


def idx_to_coords(idx: int) -> tuple[int, int, int, int, int]:
    return tuple((idx // p) % 7 for p in POW7_5)  # type: ignore[return-value]


def coords_to_idx(c: tuple[int, ...]) -> int:
    return sum(c[k] * POW7_5[k] for k in range(5))


def build_trie_expr(words: list[tuple[int, ...]], depth: int) -> str:
    if not words:
        return ".empty"
    if depth == 0:
        return ".leaf"
    buckets: list[list[tuple[int, ...]]] = [[] for _ in range(7)]
    for w in words:
        buckets[w[0]].append(w[1:])
    children = " ".join(build_trie_expr(b, depth - 1) for b in buckets)
    return f"(.node {children})"


def build_mtrie_expr(word_vals: dict[tuple[int, ...], int], depth: int) -> str:
    if not word_vals:
        return ".empty"
    if depth == 0:
        val = word_vals[()]
        return f"(.leaf {val})"
    buckets: list[dict[tuple[int, ...], int]] = [{} for _ in range(7)]
    for w, val in word_vals.items():
        buckets[w[0]][w[1:]] = val
    children = " ".join(build_mtrie_expr(b, depth - 1) for b in buckets)
    return f"(.node {children})"


def fmt_vec16(v: list[int]) -> str:
    return "⟨" + ", ".join(str(x) for x in v) + "⟩"


def fmt_hist(h: list[tuple[int, int]]) -> str:
    return "[" + ", ".join(f"({k}, {c})" for k, c in h) + "]"


def generate_j10pp_data(bundle_cert_path: Path, j10pp_cert_path: Path, out_path: Path) -> None:
    cert = json.loads(bundle_cert_path.read_text(encoding="utf-8"))
    jcert = json.loads(j10pp_cert_path.read_text(encoding="utf-8"))

    w5 = [idx_to_coords(i) for i in range(N5)]
    adj5: list[set[int]] = [set() for _ in range(N5)]
    shifts = list(itertools.product((-1, 0, 1), repeat=5))
    for i in range(N5):
        ci = w5[i]
        for sh in shifts:
            nb = coords_to_idx(tuple((ci[k] + sh[k]) % 7 for k in range(5)))
            adj5[i].add(nb)

    g5 = cert["G5_explicit_sets"]
    B5 = [int(x) for x in g5["B5_359"]]
    R5 = [int(x) for x in g5["R5_8"]]
    PH5 = [int(x) for x in g5["PH5_8"]]
    PV5 = [int(x) for x in g5["PV5_8"]]
    X0 = [int(x) for x in g5["X5_0_322"]]
    XH = [int(x) for x in g5["X5_H_26"]]
    XV = [int(x) for x in g5["X5_V_19"]]
    X1 = XH + XV

    X0s = set(X0)
    X1s = set(X1)
    nX0 = [bool(adj5[u] & X0s) for u in range(N5)]
    nX1 = [bool(adj5[u] & X1s) for u in range(N5)]

    T5_map = [
        coords_to_idx(((2 - w5[i][1]) % 7, w5[i][3], w5[i][0], (2 - w5[i][2]) % 7, w5[i][4]))
        for i in range(N5)
    ]

    def st10(u: int, v: int) -> int:
        in0 = (nX0[u] and nX0[v]) or (nX1[u] and nX1[v])
        in1 = (nX0[u] and nX1[v]) or (nX1[u] and nX0[v])
        return (1 if in0 else 0) | (2 if in1 else 0)

    pairs = [(int(u), int(v)) for u, v in jcert["J10_pp_pairs"]]
    if len(pairs) != 134753:
        raise ValueError(f"Expected 134753 pairs, got {len(pairs)}")

    rect_sets: dict[frozenset[int], int] = {}
    rect_list: list[frozenset[int]] = []
    out_rects: list[tuple[int, int]] = []
    in_notx1_rects: list[tuple[int, int]] = []
    in_x1_rects: list[tuple[int, int]] = []

    for st_val, target in [(2, out_rects), (1, in_notx1_rects), (3, in_x1_rects)]:
        by_u: dict[int, list[int]] = defaultdict(list)
        for u, v in pairs:
            if st10(u, v) == st_val:
                by_u[u].append(v)
        by_V: dict[frozenset[int], list[int]] = defaultdict(list)
        for u, vs in by_u.items():
            by_V[frozenset(vs)].append(u)
        for vs, us in sorted(by_V.items(), key=lambda kv: (-len(kv[0]) * len(kv[1]), sorted(kv[1])[0])):
            U = frozenset(us)
            if U not in rect_sets:
                rect_sets[U] = len(rect_list)
                rect_list.append(U)
            if vs not in rect_sets:
                rect_sets[vs] = len(rect_list)
                rect_list.append(vs)
            target.append((rect_sets[U], rect_sets[vs]))

    assert len(out_rects) == 19
    assert len(in_notx1_rects) == 15
    assert len(in_x1_rects) == 56
    assert len(rect_list) == 156
    in_rects = in_notx1_rects + in_x1_rects

    # Build ppMTrie: word -> bitmask of which rect_list[i] contain word
    pp_word_masks: dict[tuple[int, ...], int] = defaultdict(int)
    for i, rs in enumerate(rect_list):
        for u in rs:
            pp_word_masks[w5[u]] |= (1 << i)
    assert len(pp_word_masks) == 712

    # Compute ppKeyOf for every vertex w in Z_7^5 needed for T5 sets
    def pp_key_of(w: int) -> int:
        sig = (2 if nX0[w] else 0) + (1 if nX1[w] else 0)
        mask = 0
        for i, rs in enumerate(rect_list):
            if adj5[w] & rs:
                mask |= (1 << i)
        return sig + 4 * mask

    t5_sets_base = [
        ("tTB5", [T5_map[u] for u in B5]),
        ("tTS5", [T5_map[u] for u in R5]),
        ("tTPH5", [T5_map[u] for u in PH5]),
        ("tTPV5", [T5_map[u] for u in PV5]),
        ("tTX05", [T5_map[u] for u in X0]),
        ("tTXH5", [T5_map[u] for u in XH]),
        ("tTXV5", [T5_map[u] for u in XV]),
        ("tTX15", [T5_map[u] for u in X1]),
    ]
    t5_rect_lists = [[T5_map[u] for u in rs] for rs in rect_list]

    all_t5_verts: set[int] = set()
    for _, vs in t5_sets_base:
        all_t5_verts.update(vs)
    for vs in t5_rect_lists:
        all_t5_verts.update(vs)

    t5_key_vals: dict[tuple[int, ...], int] = {w5[w]: pp_key_of(w) + 1 for w in sorted(all_t5_verts)}

    def sorted_hist_of(verts: list[int]) -> list[tuple[int, int]]:
        counts: dict[int, int] = defaultdict(int)
        for w in verts:
            counts[pp_key_of(w)] += 1
        return sorted(counts.items())

    # Precompute d16, d15, d30, c5 values
    out_req_cache: dict[int, int] = {}
    in_req_cache: dict[int, int] = {}

    def req_mask(rects: list[tuple[int, int]], m0: int) -> int:
        acc = 0
        for ia, ib in rects:
            if (m0 >> ia) & 1:
                acc |= (1 << ib)
        return acc

    def sig10_vec_from_hists(hA: list[tuple[int, int]], hB: list[tuple[int, int]]) -> list[int]:
        v = [0] * 16
        for kA, cA in hA:
            sA = kA % 4
            mA = kA // 4
            a0 = (sA >> 1) & 1
            a1 = sA & 1
            ro = req_mask(out_rects, mA)
            ri = req_mask(in_rects, mA)
            for kB, cB in hB:
                sB = kB % 4
                mB = kB // 4
                b0 = (sB >> 1) & 1
                b1 = sB & 1
                inX0 = (a0 & b0) | (a1 & b1)
                inX1 = (a0 & b1) | (a1 & b0)
                inJo = 1 if (mB & ro) != 0 else 0
                inJi = 1 if (mB & ri) != 0 else 0
                v[(inX0 << 3) | (inX1 << 2) | (inJo << 1) | inJi] += cA * cB
        return v

    def vec_add(a: list[int], b: list[int]) -> list[int]:
        return [x + y for x, y in zip(a, b)]

    def vec_sum(vs: list[list[int]]) -> list[int]:
        acc = [0] * 16
        for v in vs:
            acc = vec_add(acc, v)
        return acc

    h_base = {name: sorted_hist_of(vs) for name, vs in t5_sets_base}
    h_t5rects = [sorted_hist_of(vs) for vs in t5_rect_lists]

    v_out = [sig10_vec_from_hists(h_t5rects[a], h_t5rects[b]) for a, b in out_rects]
    v_in = [sig10_vec_from_hists(h_t5rects[a], h_t5rects[b]) for a, b in in_rects]

    d16_TJout = vec_sum(v_out)
    d16_TJin = vec_sum(v_in)
    assert sum(d16_TJout) == 27488
    assert sum(d16_TJin) == 107265

    d16_TB = vec_sum([
        sig10_vec_from_hists(h_base["tTB5"], h_base["tTB5"]),
        sig10_vec_from_hists(h_base["tTPH5"], h_base["tTXH5"]),
        sig10_vec_from_hists(h_base["tTPV5"], h_base["tTXV5"]),
        sig10_vec_from_hists(h_base["tTXH5"], h_base["tTPV5"]),
        sig10_vec_from_hists(h_base["tTXV5"], h_base["tTPH5"]),
    ])
    d16_TS = vec_add(sig10_vec_from_hists(h_base["tTS5"], h_base["tTX05"]), sig10_vec_from_hists(h_base["tTX05"], h_base["tTS5"]))
    d16_TPH = vec_add(sig10_vec_from_hists(h_base["tTPH5"], h_base["tTX05"]), sig10_vec_from_hists(h_base["tTX05"], h_base["tTPV5"]))
    d16_TPV = vec_add(sig10_vec_from_hists(h_base["tTPV5"], h_base["tTX05"]), sig10_vec_from_hists(h_base["tTX05"], h_base["tTPH5"]))
    d16_TX0 = vec_add(sig10_vec_from_hists(h_base["tTX05"], h_base["tTX05"]), sig10_vec_from_hists(h_base["tTX15"], h_base["tTX15"]))
    d16_TXH = vec_add(sig10_vec_from_hists(h_base["tTXH5"], h_base["tTX05"]), sig10_vec_from_hists(h_base["tTX05"], h_base["tTXV5"]))
    d16_TXV = vec_add(sig10_vec_from_hists(h_base["tTXV5"], h_base["tTX05"]), sig10_vec_from_hists(h_base["tTX05"], h_base["tTXH5"]))

    # d5 values (matching TandonDataLower)
    d5_TB5 = [0, 16, 23, 0, 320, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TS5 = [0, 3, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TPH5 = [0, 3, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TPV5 = [0, 3, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TX05 = [0, 0, 0, 0, 206, 46, 68, 2, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TXH5 = [0, 0, 0, 0, 2, 7, 8, 9, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TXV5 = [0, 0, 0, 0, 2, 4, 5, 8, 0, 0, 0, 0, 0, 0, 0, 0]
    d5_TX15 = [0, 0, 0, 0, 4, 11, 13, 17, 0, 0, 0, 0, 0, 0, 0, 0]

    def lift15(d16: list[int], d5t: list[int]) -> list[int]:
        acc = [0] * 16
        for s10 in range(16):
            v10 = d16[s10]
            if v10 == 0:
                continue
            x0 = (s10 >> 3) & 1; x1 = (s10 >> 2) & 1; jo = (s10 >> 1) & 1; ji = s10 & 1
            for s5 in range(8):
                v5 = d5t[s5]
                if v5 == 0:
                    continue
                w0 = (s5 >> 2) & 1; wh = (s5 >> 1) & 1; wv = s5 & 1
                w1 = wh | wv
                u0 = (x0 & w0) | (x1 & w1); u1 = (x0 & w1) | (x1 & w0)
                v0 = (x0 & w0) | (jo & wh) | (x1 & wv)
                v1 = (x1 & w0) | (x0 & wv) | (ji & wh)
                acc[(u0 << 3) | (u1 << 2) | (v0 << 1) | v1] += v10 * v5
        return acc

    d15_TB = vec_sum([
        lift15(d16_TB, d5_TB5), lift15(d16_TPH, d5_TXH5), lift15(d16_TPV, d5_TXV5),
        lift15(d16_TXH, d5_TPV5), lift15(d16_TXV, d5_TPH5),
    ])
    d15_TS = vec_add(lift15(d16_TS, d5_TX05), lift15(d16_TX0, d5_TS5))
    d15_TPH = vec_add(lift15(d16_TPH, d5_TX05), lift15(d16_TX0, d5_TPV5))
    d15_TPV = vec_add(lift15(d16_TPV, d5_TX05), lift15(d16_TX0, d5_TPH5))
    d15_TX0 = vec_add(lift15(d16_TX0, d5_TX05), lift15(d16_TJout, d5_TX15))
    d15_TXH = vec_add(lift15(d16_TXH, d5_TX05), lift15(d16_TJin, d5_TXV5))
    d15_TXV = vec_add(lift15(d16_TXV, d5_TX05), lift15(d16_TJin, d5_TXH5))

    def count_avoid30(dL: list[int], dR: list[int]) -> int:
        L4 = [0] * 4
        R4 = [0] * 4
        for s in range(16):
            L4[(s >> 2) & 3] += dL[s]
            R4[s & 3] += dR[s]
        tot = 0
        for u in range(4):
            for v in range(4):
                if (((u >> 1) & 1) & ((v >> 1) & 1)) | ((u & 1) & (v & 1)) == 0:
                    tot += L4[u] * R4[v]
        return tot

    c4_vals = [
        count_avoid30(d15_TB, d15_TB),
        count_avoid30(d15_TS, d15_TX0),
        count_avoid30(d15_TPH, d15_TXH),
        count_avoid30(d15_TPV, d15_TXV),
        count_avoid30(d15_TX0, d15_TS),
        count_avoid30(d15_TXH, d15_TPV),
        count_avoid30(d15_TXV, d15_TPH),
    ]
    assert sum(c4_vals) == 842152880291812

    def conv4(dL: list[int], dR: list[int]) -> list[int]:
        L4 = [0] * 4
        R4 = [0] * 4
        for s in range(16):
            L4[(s >> 2) & 3] += dL[s]
            R4[s & 3] += dR[s]
        acc = [0] * 16
        for u in range(4):
            u1 = (u >> 1) & 1; u0 = u & 1
            for v in range(4):
                v1 = (v >> 1) & 1; v0 = v & 1
                idx = (((u1 & v1) | (u0 & v0)) << 1) | ((u0 & v1) | (u1 & v0))
                acc[idx] += L4[u] * R4[v]
        return acc

    d30_TB = vec_sum([
        conv4(d15_TB, d15_TB), conv4(d15_TPH, d15_TXH), conv4(d15_TPV, d15_TXV),
        conv4(d15_TXH, d15_TPV), conv4(d15_TXV, d15_TPH),
    ])
    d30_TS = vec_add(conv4(d15_TS, d15_TX0), conv4(d15_TX0, d15_TS))
    d30_TPH = vec_add(conv4(d15_TPH, d15_TX0), conv4(d15_TX0, d15_TPV))
    d30_TPV = vec_add(conv4(d15_TPV, d15_TX0), conv4(d15_TX0, d15_TPH))
    d30_TX0 = vec_add(conv4(d15_TX0, d15_TX0), conv4(vec_add(d15_TXH, d15_TXV), vec_add(d15_TXH, d15_TXV)))
    d30_TXH = vec_add(conv4(d15_TXH, d15_TX0), conv4(d15_TX0, d15_TXV))
    d30_TXV = vec_add(conv4(d15_TXV, d15_TX0), conv4(d15_TX0, d15_TXH))

    def count_avoid45(d30L: list[int], d15R: list[int]) -> int:
        R4 = [0] * 4
        for s in range(16):
            R4[s & 3] += d15R[s]
        tot = 0
        for u in range(4):
            for v in range(4):
                if (((u >> 1) & 1) & ((v >> 1) & 1)) | ((u & 1) & (v & 1)) == 0:
                    tot += d30L[u] * R4[v]
        return tot

    c5_vals = [
        count_avoid45(d30_TB, d15_TB),
        count_avoid45(d30_TS, d15_TX0),
        count_avoid45(d30_TPH, d15_TXH),
        count_avoid45(d30_TPV, d15_TXV),
        count_avoid45(d30_TX0, d15_TS),
        count_avoid45(d30_TXH, d15_TPV),
        count_avoid45(d30_TXV, d15_TPH),
    ]
    assert sum(c5_vals) == 44533418777857086691200

    # Emit ShannonC7/J10ppDataLower.lean
    lines: list[str] = [
        "import ShannonC7.TandonDataLower",
        "",
        "/-!",
        "# `J₁₀^{++}` Pure-Kernel Data Module (`ShannonC7/J10ppDataLower.lean`)",
        "",
        "Deterministically generated from `winner_j10pp_d660_cert.json` (`134,753` vertices,",
        "`90` pairwise-separated rectangles over `156` distinct 5D sets, `712` distinct vertices).",
        "Provides `MTrie7`, `ppMTrie`, `T5_keyTrie`, sorted-key `mergeSortedHist` / `histOf_pp`,",
        "and exact `C₁`, `C₃`, `C₄`, `C₅` histograms for `J₁₀^{++}`.",
        "-/",
        "",
        "namespace ShannonC7.J10ppData",
        "",
        "open ShannonC7 ShannonC7.TandonData",
        "",
        "/-! ## Section 1: `156` Distinct 5D Rectangle Factor Sets (`ppRect0..ppRect155`) -/",
        "",
    ]

    for i, rs in enumerate(rect_list):
        words = sorted(w5[u] for u in rs)
        lines.append(f"def ppRect{i} : Trie7 5 := {build_trie_expr(words, 5)}")

    lines.extend(["", "def ppRectAt (i : Nat) : Trie7 5 :=", "  match i / 16 with"])
    for q in range(10):
        lines.append(f"  | {q} => match i % 16 with")
        for r in range(16):
            idx = q * 16 + r
            if idx < 156:
                if r == 15 or idx == 155:
                    lines.append(f"    | _ => ppRect{idx}")
                else:
                    lines.append(f"    | {r} => ppRect{idx}")
            if idx == 155:
                break
        if q == 9:
            break
    lines.append("  | _ => .empty")
    lines.append("")

    # Independent check in 4 chunks
    for c_idx, lo in enumerate([0, 39, 78, 117]):
        idx_expr = "k.val" if lo == 0 else f"{lo} + k.val"
        lines.append(
            f"private theorem ppRects_indep_{c_idx} : ((List.finRange 39).all fun k => (ppRectAt ({idx_expr})).isIndep) = true := by decide"
        )
    lines.extend(
        [
            "",
            "theorem ppRectAt_indep (i : Nat) (hi : i < 156) : (ppRectAt i).isIndep = true := by",
            "  by_cases h0 : i < 39",
            "  · exact List.all_eq_true.mp ppRects_indep_0 ⟨i, h0⟩ (List.mem_finRange _)",
            "  · by_cases h1 : i < 78",
            "    · simpa [show 39 + (i - 39) = i by omega] using",
            "        List.all_eq_true.mp ppRects_indep_1 ⟨i - 39, by omega⟩ (List.mem_finRange _)",
            "    · by_cases h2 : i < 117",
            "      · simpa [show 78 + (i - 78) = i by omega] using",
            "          List.all_eq_true.mp ppRects_indep_2 ⟨i - 78, by omega⟩ (List.mem_finRange _)",
            "      · simpa [show 117 + (i - 117) = i by omega] using",
            "          List.all_eq_true.mp ppRects_indep_3 ⟨i - 117, by omega⟩ (List.mem_finRange _)",
            "",
        ]
    )

    def fmt_pairs(ps: list[tuple[int, int]]) -> str:
        return "[" + ", ".join(f"({a}, {b})" for a, b in ps) + "]"

    lines.extend(
        [
            f"def ppOutRects : List (Nat × Nat) := {fmt_pairs(out_rects)}",
            f"def ppInNotX1Rects : List (Nat × Nat) := {fmt_pairs(in_notx1_rects)}",
            f"def ppInX1Rects : List (Nat × Nat) := {fmt_pairs(in_x1_rects)}",
            "def ppInRects : List (Nat × Nat) := ppInNotX1Rects ++ ppInX1Rects",
            "",
            "theorem ppOutRects_bound : ∀ p ∈ ppOutRects, p.1 < 156 ∧ p.2 < 156 := by decide",
            "theorem ppInNotX1Rects_bound : ∀ p ∈ ppInNotX1Rects, p.1 < 156 ∧ p.2 < 156 := by decide",
            "theorem ppInX1Rects_bound : ∀ p ∈ ppInX1Rects, p.1 < 156 ∧ p.2 < 156 := by decide",
            "theorem ppInRects_bound : ∀ p ∈ ppInRects, p.1 < 156 ∧ p.2 < 156 := by",
            "  intro p hp",
            "  rcases List.mem_append.mp hp with h | h",
            "  · exact ppInNotX1Rects_bound p h",
            "  · exact ppInX1Rects_bound p h",
            "",
            "def ppRectsDisj1 (a1 b1 a2 b2 : Nat) : Bool :=",
            "  (ppRectAt a1).disjoint (ppRectAt a2) || (ppRectAt b1).disjoint (ppRectAt b2)",
            "",
            "def ppRectListPairwiseDisj : List (Nat × Nat) → Bool",
            "  | [] => true",
            "  | (a, b) :: rest => rest.all (fun (a', b') => ppRectsDisj1 a b a' b') && ppRectListPairwiseDisj rest",
            "",
            "def ppRectListCrossDisj (xs ys : List (Nat × Nat)) : Bool :=",
            "  xs.all (fun (a, b) => ys.all (fun (a', b') => ppRectsDisj1 a b a' b'))",
            "",
            "theorem ppRectListCrossDisj_append_left (xs1 xs2 ys : List (Nat × Nat))",
            "    (h1 : ppRectListCrossDisj xs1 ys = true)",
            "    (h2 : ppRectListCrossDisj xs2 ys = true) :",
            "    ppRectListCrossDisj (xs1 ++ xs2) ys = true := by",
            "  simp only [ppRectListCrossDisj, List.all_append, Bool.and_eq_true]",
            "  exact ⟨h1, h2⟩",
            "",
            "theorem ppRectListCrossDisj_append_right (xs ys1 ys2 : List (Nat × Nat))",
            "    (h1 : ppRectListCrossDisj xs ys1 = true)",
            "    (h2 : ppRectListCrossDisj xs ys2 = true) :",
            "    ppRectListCrossDisj xs (ys1 ++ ys2) = true := by",
            "  simp only [ppRectListCrossDisj, List.all_eq_true] at h1 h2 ⊢",
            "  intro p hp q hq",
            "  rcases List.mem_append.mp hq with hq1 | hq2",
            "  · exact h1 p hp q hq1",
            "  · exact h2 p hp q hq2",
            "",
            "theorem ppRectListPairwiseDisj_append (xs ys : List (Nat × Nat))",
            "    (hx : ppRectListPairwiseDisj xs = true)",
            "    (hy : ppRectListPairwiseDisj ys = true)",
            "    (hxy : ppRectListCrossDisj xs ys = true) :",
            "    ppRectListPairwiseDisj (xs ++ ys) = true := by",
            "  induction xs with",
            "  | nil => exact hy",
            "  | cons p rest ih =>",
            "    rcases p with ⟨a, b⟩",
            "    simp only [List.cons_append, ppRectListPairwiseDisj, Bool.and_eq_true, List.all_append] at hx hxy ⊢",
            "    simp only [ppRectListCrossDisj, List.all_cons, Bool.and_eq_true] at hxy",
            "    exact ⟨⟨hx.1, hxy.1⟩, ih hx.2 hxy.2⟩",
            "",
            "theorem ppOutRects_disj : ppRectListPairwiseDisj ppOutRects = true := by decide",
            "theorem ppInNotX1Rects_disj : ppRectListPairwiseDisj ppInNotX1Rects = true := by decide",
            "theorem ppInX1Rects_disj : ppRectListPairwiseDisj ppInX1Rects = true := by decide",
            "",
            "private theorem ppInSplit_cross_00 : ppRectListCrossDisj (ppInNotX1Rects.take 8) (ppInX1Rects.take 28) = true := by decide",
            "private theorem ppInSplit_cross_01 : ppRectListCrossDisj (ppInNotX1Rects.take 8) (ppInX1Rects.drop 28) = true := by decide",
            "private theorem ppInSplit_cross_10 : ppRectListCrossDisj (ppInNotX1Rects.drop 8) (ppInX1Rects.take 28) = true := by decide",
            "private theorem ppInSplit_cross_11 : ppRectListCrossDisj (ppInNotX1Rects.drop 8) (ppInX1Rects.drop 28) = true := by decide",
            "",
            "theorem ppInSplit_cross_disj : ppRectListCrossDisj ppInNotX1Rects ppInX1Rects = true := by",
            "  rw [← List.take_append_drop 8 ppInNotX1Rects, ← List.take_append_drop 28 ppInX1Rects]",
            "  exact ppRectListCrossDisj_append_left _ _ _",
            "    (ppRectListCrossDisj_append_right _ _ _ ppInSplit_cross_00 ppInSplit_cross_01)",
            "    (ppRectListCrossDisj_append_right _ _ _ ppInSplit_cross_10 ppInSplit_cross_11)",
            "",
            "theorem ppInRects_disj : ppRectListPairwiseDisj ppInRects = true :=",
            "  ppRectListPairwiseDisj_append ppInNotX1Rects ppInX1Rects ppInNotX1Rects_disj ppInX1Rects_disj ppInSplit_cross_disj",
            "",
            "private theorem ppOutIn_cross_0n : ppRectListCrossDisj (ppOutRects.take 7) ppInNotX1Rects = true := by decide",
            "private theorem ppOutIn_cross_1n : ppRectListCrossDisj ((ppOutRects.drop 7).take 6) ppInNotX1Rects = true := by decide",
            "private theorem ppOutIn_cross_2n : ppRectListCrossDisj (ppOutRects.drop 13) ppInNotX1Rects = true := by decide",
            "private theorem ppOutIn_cross_0x0 : ppRectListCrossDisj (ppOutRects.take 7) (ppInX1Rects.take 28) = true := by decide",
            "private theorem ppOutIn_cross_0x1 : ppRectListCrossDisj (ppOutRects.take 7) (ppInX1Rects.drop 28) = true := by decide",
            "private theorem ppOutIn_cross_1x0 : ppRectListCrossDisj ((ppOutRects.drop 7).take 6) (ppInX1Rects.take 28) = true := by decide",
            "private theorem ppOutIn_cross_1x1 : ppRectListCrossDisj ((ppOutRects.drop 7).take 6) (ppInX1Rects.drop 28) = true := by decide",
            "private theorem ppOutIn_cross_2x0 : ppRectListCrossDisj (ppOutRects.drop 13) (ppInX1Rects.take 28) = true := by decide",
            "private theorem ppOutIn_cross_2x1 : ppRectListCrossDisj (ppOutRects.drop 13) (ppInX1Rects.drop 28) = true := by decide",
            "",
            "theorem ppOutIn_cross_disj : ppRectListCrossDisj ppOutRects ppInRects = true := by",
            "  have hsplit : ppOutRects = ppOutRects.take 7 ++ ((ppOutRects.drop 7).take 6 ++ ppOutRects.drop 13) := by decide",
            "  have hn : ppRectListCrossDisj ppOutRects ppInNotX1Rects = true := by",
            "    rw [hsplit]",
            "    exact ppRectListCrossDisj_append_left _ _ _ ppOutIn_cross_0n",
            "      (ppRectListCrossDisj_append_left _ _ _ ppOutIn_cross_1n ppOutIn_cross_2n)",
            "  have hx : ppRectListCrossDisj ppOutRects ppInX1Rects = true := by",
            "    rw [hsplit, ← List.take_append_drop 28 ppInX1Rects]",
            "    exact ppRectListCrossDisj_append_left _ _ _",
            "      (ppRectListCrossDisj_append_right _ _ _ ppOutIn_cross_0x0 ppOutIn_cross_0x1)",
            "      (ppRectListCrossDisj_append_left _ _ _",
            "        (ppRectListCrossDisj_append_right _ _ _ ppOutIn_cross_1x0 ppOutIn_cross_1x1)",
            "        (ppRectListCrossDisj_append_right _ _ _ ppOutIn_cross_2x0 ppOutIn_cross_2x1))",
            "  exact ppRectListCrossDisj_append_right ppOutRects ppInNotX1Rects ppInX1Rects hn hx",
            "",
            "theorem ppOutRects_card_sum : (ppOutRects.map (fun (a, b) => (ppRectAt a).card * (ppRectAt b).card)).sum = 27488 := by decide",
            "theorem ppInNotX1Rects_card_sum : (ppInNotX1Rects.map (fun (a, b) => (ppRectAt a).card * (ppRectAt b).card)).sum = 104781 := by decide",
            "theorem ppInX1Rects_card_sum : (ppInX1Rects.map (fun (a, b) => (ppRectAt a).card * (ppRectAt b).card)).sum = 2484 := by decide",
            "theorem ppInRects_card_sum : (ppInRects.map (fun (a, b) => (ppRectAt a).card * (ppRectAt b).card)).sum = 107265 := by",
            "  rw [ppInRects, List.map_append, List.sum_append, ppInNotX1Rects_card_sum, ppInX1Rects_card_sum]",
            "",
            "def ppOutRectPairAvoids (a b : Nat) : Bool :=",
            "  (!trieAny (fun w => tX05.inClosedNbr w) (ppRectAt a) || !trieAny (fun w => tX05.inClosedNbr w) (ppRectAt b)) &&",
            "  (!trieAny (fun w => tX15.inClosedNbr w) (ppRectAt a) || !trieAny (fun w => tX15.inClosedNbr w) (ppRectAt b))",
            "",
            "theorem ppOutRects_avoid_R10N : ppOutRects.all (fun (a, b) => ppOutRectPairAvoids a b) = true := by decide",
            "",
            "def ppInNotX1PairAvoids (a b : Nat) : Bool :=",
            "  (!trieAny (fun w => tX05.inClosedNbr w) (ppRectAt a) || !trieAny (fun w => tX15.inClosedNbr w) (ppRectAt b)) &&",
            "  (!trieAny (fun w => tX15.inClosedNbr w) (ppRectAt a) || !trieAny (fun w => tX05.inClosedNbr w) (ppRectAt b))",
            "",
            "theorem ppInNotX1Rects_avoid_X1 : ppInNotX1Rects.all (fun (a, b) => ppInNotX1PairAvoids a b) = true := by decide",
            "",
        ]
    )

    # Section 2: MTrie7, ppMTrie, T5_keyTrie, mergeSortedHist, histOf_pp
    lines.extend(
        [
            "/-! ## Section 2: `MTrie7`, `ppMTrie`, Memoized `T5_keyTrie`, and Sorted `mergeSortedHist` -/",
            "",
            "inductive MTrie7 : ℕ → Type",
            "  | empty {d : ℕ} : MTrie7 d",
            "  | leaf (val : ℕ) : MTrie7 0",
            "  | node {d : ℕ} (c0 c1 c2 c3 c4 c5 c6 : MTrie7 d) : MTrie7 (d + 1)",
            "",
            "namespace MTrie7",
            "",
            "def inClosedNbrMask : {d : ℕ} → MTrie7 d → StrongPowV (ZMod 7) d → ℕ",
            "  | _, .empty, _ => 0",
            "  | 0, .leaf m, _ => m",
            "  | _ + 1, .node c0 c1 c2 c3 c4 c5 c6, (w, rest) =>",
            "    match w.val with",
            "    | 0 => inClosedNbrMask c6 rest ||| inClosedNbrMask c0 rest ||| inClosedNbrMask c1 rest",
            "    | 1 => inClosedNbrMask c0 rest ||| inClosedNbrMask c1 rest ||| inClosedNbrMask c2 rest",
            "    | 2 => inClosedNbrMask c1 rest ||| inClosedNbrMask c2 rest ||| inClosedNbrMask c3 rest",
            "    | 3 => inClosedNbrMask c2 rest ||| inClosedNbrMask c3 rest ||| inClosedNbrMask c4 rest",
            "    | 4 => inClosedNbrMask c3 rest ||| inClosedNbrMask c4 rest ||| inClosedNbrMask c5 rest",
            "    | 5 => inClosedNbrMask c4 rest ||| inClosedNbrMask c5 rest ||| inClosedNbrMask c6 rest",
            "    | _ => inClosedNbrMask c5 rest ||| inClosedNbrMask c6 rest ||| inClosedNbrMask c0 rest",
            "",
            "def getVal : {d : ℕ} → MTrie7 d → StrongPowV (ZMod 7) d → ℕ",
            "  | _, .empty, _ => 0",
            "  | 0, .leaf m, _ => m",
            "  | _ + 1, .node c0 c1 c2 c3 c4 c5 c6, (w, rest) =>",
            "    match w.val with",
            "    | 0 => getVal c0 rest",
            "    | 1 => getVal c1 rest",
            "    | 2 => getVal c2 rest",
            "    | 3 => getVal c3 rest",
            "    | 4 => getVal c4 rest",
            "    | 5 => getVal c5 rest",
            "    | _ => getVal c6 rest",
            "",
            "def allVals : {d : ℕ} → (StrongPowV (ZMod 7) d → ℕ → Bool) → MTrie7 d → Bool",
            "  | _, _, .empty => true",
            "  | 0, p, .leaf m => p PUnit.unit m",
            "  | _ + 1, p, .node c0 c1 c2 c3 c4 c5 c6 =>",
            "    allVals (fun r => p (0, r)) c0 &&",
            "    allVals (fun r => p (1, r)) c1 &&",
            "    allVals (fun r => p (2, r)) c2 &&",
            "    allVals (fun r => p (3, r)) c3 &&",
            "    allVals (fun r => p (4, r)) c4 &&",
            "    allVals (fun r => p (5, r)) c5 &&",
            "    allVals (fun r => p (6, r)) c6",
            "",
            "theorem getVal_of_allVals : {d : ℕ} → {p : StrongPowV (ZMod 7) d → ℕ → Bool} →",
            "    {mt : MTrie7 d} → mt.allVals p = true →",
            "    ∀ w, mt.getVal w ≠ 0 → p w (mt.getVal w) = true",
            "  | _, _, .empty, _, w, hw => absurd rfl hw",
            "  | 0, _, .leaf _, h, ⟨⟩, _ => h",
            "  | _ + 1, p, .node c0 c1 c2 c3 c4 c5 c6, h, (a, rest), hw => by",
            "    simp only [allVals, Bool.and_eq_true] at h",
            "    rcases h with ⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩",
            "    fin_cases a",
            "    · exact getVal_of_allVals h0 rest hw",
            "    · exact getVal_of_allVals h1 rest hw",
            "    · exact getVal_of_allVals h2 rest hw",
            "    · exact getVal_of_allVals h3 rest hw",
            "    · exact getVal_of_allVals h4 rest hw",
            "    · exact getVal_of_allVals h5 rest hw",
            "    · exact getVal_of_allVals h6 rest hw",
            "",
            "def trieIsEmpty : {d : ℕ} → Trie7 d → Bool",
            "  | _, .empty => true",
            "  | 0, .leaf => false",
            "  | _ + 1, .node c0 c1 c2 c3 c4 c5 c6 =>",
            "    trieIsEmpty c0 && trieIsEmpty c1 && trieIsEmpty c2 && trieIsEmpty c3 &&",
            "    trieIsEmpty c4 && trieIsEmpty c5 && trieIsEmpty c6",
            "",
            "theorem inClosedNbr_eq_false_of_trieIsEmpty : {d : ℕ} → {t : Trie7 d} →",
            "    trieIsEmpty t = true → ∀ w, t.inClosedNbr w = false",
            "  | _, .empty, _, _ => rfl",
            "  | 0, .leaf, h, _ => Bool.noConfusion h",
            "  | _ + 1, .node c0 c1 c2 c3 c4 c5 c6, h, (a, rest) => by",
            "    simp only [trieIsEmpty, Bool.and_eq_true] at h",
            "    rcases h with ⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩",
            "    have ih0 := inClosedNbr_eq_false_of_trieIsEmpty h0 rest",
            "    have ih1 := inClosedNbr_eq_false_of_trieIsEmpty h1 rest",
            "    have ih2 := inClosedNbr_eq_false_of_trieIsEmpty h2 rest",
            "    have ih3 := inClosedNbr_eq_false_of_trieIsEmpty h3 rest",
            "    have ih4 := inClosedNbr_eq_false_of_trieIsEmpty h4 rest",
            "    have ih5 := inClosedNbr_eq_false_of_trieIsEmpty h5 rest",
            "    have ih6 := inClosedNbr_eq_false_of_trieIsEmpty h6 rest",
            "    rcases (show a.val = 0 ∨ a.val = 1 ∨ a.val = 2 ∨ a.val = 3 ∨ a.val = 4 ∨ a.val = 5 ∨ a.val = 6",
            "        by have := ZMod.val_lt a; omega) with hv | hv | hv | hv | hv | hv | hv <;>",
            "      simp [Trie7.inClosedNbr, hv, ih0, ih1, ih2, ih3, ih4, ih5, ih6]",
            "",
            "def hasBitExact (i : ℕ) : {d : ℕ} → MTrie7 d → Trie7 d → Bool",
            "  | _, .empty, t => trieIsEmpty t",
            "  | 0, .leaf m, .empty => !(m.testBit i)",
            "  | 0, .leaf m, .leaf => m.testBit i",
            "  | _ + 1, .node a0 a1 a2 a3 a4 a5 a6, .empty =>",
            "    hasBitExact i a0 .empty && hasBitExact i a1 .empty && hasBitExact i a2 .empty &&",
            "    hasBitExact i a3 .empty && hasBitExact i a4 .empty && hasBitExact i a5 .empty &&",
            "    hasBitExact i a6 .empty",
            "  | _ + 1, .node a0 a1 a2 a3 a4 a5 a6, .node b0 b1 b2 b3 b4 b5 b6 =>",
            "    hasBitExact i a0 b0 && hasBitExact i a1 b1 && hasBitExact i a2 b2 &&",
            "    hasBitExact i a3 b3 && hasBitExact i a4 b4 && hasBitExact i a5 b5 &&",
            "    hasBitExact i a6 b6",
            "",
            "theorem testBit_inClosedNbrMask : {d : ℕ} → (mt : MTrie7 d) → (t : Trie7 d) → (i : ℕ) →",
            "    mt.hasBitExact i t = true → ∀ w : StrongPowV (ZMod 7) d, (mt.inClosedNbrMask w).testBit i = t.inClosedNbr w",
            "  | _, .empty, t, i, h, w => by",
            "    simp only [inClosedNbrMask, Nat.zero_testBit]",
            "    exact (inClosedNbr_eq_false_of_trieIsEmpty h w).symm",
            "  | 0, .leaf m, .empty, i, h, _ => by",
            "    simp only [hasBitExact, Bool.not_eq_true'] at h",
            "    simp [inClosedNbrMask, Trie7.inClosedNbr, h]",
            "  | 0, .leaf m, .leaf, i, h, _ => by",
            "    simpa [hasBitExact, inClosedNbrMask, Trie7.inClosedNbr] using h",
            "  | d + 1, .node a0 a1 a2 a3 a4 a5 a6, .empty, i, h, (a, rest) => by",
            "    simp only [hasBitExact, Bool.and_eq_true] at h",
            "    rcases h with ⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩",
            "    have ih0 := testBit_inClosedNbrMask a0 .empty i h0 rest",
            "    have ih1 := testBit_inClosedNbrMask a1 .empty i h1 rest",
            "    have ih2 := testBit_inClosedNbrMask a2 .empty i h2 rest",
            "    have ih3 := testBit_inClosedNbrMask a3 .empty i h3 rest",
            "    have ih4 := testBit_inClosedNbrMask a4 .empty i h4 rest",
            "    have ih5 := testBit_inClosedNbrMask a5 .empty i h5 rest",
            "    have ih6 := testBit_inClosedNbrMask a6 .empty i h6 rest",
            "    simp only [Trie7.inClosedNbr] at ih0 ih1 ih2 ih3 ih4 ih5 ih6",
            "    rcases (show a.val = 0 ∨ a.val = 1 ∨ a.val = 2 ∨ a.val = 3 ∨ a.val = 4 ∨ a.val = 5 ∨ a.val = 6",
            "        by have := ZMod.val_lt a; omega) with hv | hv | hv | hv | hv | hv | hv <;>",
            "      simp [inClosedNbrMask, Trie7.inClosedNbr, hv, Nat.testBit_or, ih0, ih1, ih2, ih3, ih4, ih5, ih6]",
            "  | d + 1, .node a0 a1 a2 a3 a4 a5 a6, .node b0 b1 b2 b3 b4 b5 b6, i, h, (a, rest) => by",
            "    simp only [hasBitExact, Bool.and_eq_true] at h",
            "    rcases h with ⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩",
            "    have ih0 := testBit_inClosedNbrMask a0 b0 i h0 rest",
            "    have ih1 := testBit_inClosedNbrMask a1 b1 i h1 rest",
            "    have ih2 := testBit_inClosedNbrMask a2 b2 i h2 rest",
            "    have ih3 := testBit_inClosedNbrMask a3 b3 i h3 rest",
            "    have ih4 := testBit_inClosedNbrMask a4 b4 i h4 rest",
            "    have ih5 := testBit_inClosedNbrMask a5 b5 i h5 rest",
            "    have ih6 := testBit_inClosedNbrMask a6 b6 i h6 rest",
            "    rcases (show a.val = 0 ∨ a.val = 1 ∨ a.val = 2 ∨ a.val = 3 ∨ a.val = 4 ∨ a.val = 5 ∨ a.val = 6",
            "        by have := ZMod.val_lt a; omega) with hv | hv | hv | hv | hv | hv | hv <;>",
            "      simp [inClosedNbrMask, Trie7.inClosedNbr, hv, Nat.testBit_or, ih0, ih1, ih2, ih3, ih4, ih5, ih6]",
            "",
            "end MTrie7",
            "",
            f"def ppMTrie : MTrie7 5 := {build_mtrie_expr(pp_word_masks, 5)}",
            "",
        ]
    )

    for c_idx, lo in enumerate([0, 39, 78, 117]):
        idx_expr = "k.val" if lo == 0 else f"{lo} + k.val"
        lines.append(
            f"private theorem ppMTrie_ok_{c_idx} : ((List.finRange 39).all fun k => ppMTrie.hasBitExact ({idx_expr}) (ppRectAt ({idx_expr}))) = true := by decide"
        )
    lines.extend(
        [
            "",
            "theorem ppMTrie_testBit (i : Fin 156) (w : StrongPowV (ZMod 7) 5) :",
            "    (ppMTrie.inClosedNbrMask w).testBit i.val = (ppRectAt i.val).inClosedNbr w := by",
            "  have hok : ppMTrie.hasBitExact i.val (ppRectAt i.val) = true := by",
            "    by_cases h0 : i.val < 39",
            "    · exact List.all_eq_true.mp ppMTrie_ok_0 ⟨i.val, h0⟩ (List.mem_finRange _)",
            "    · by_cases h1 : i.val < 78",
            "      · simpa [show 39 + (i.val - 39) = i.val by omega] using",
            "          List.all_eq_true.mp ppMTrie_ok_1 ⟨i.val - 39, by omega⟩ (List.mem_finRange _)",
            "      · by_cases h2 : i.val < 117",
            "        · simpa [show 78 + (i.val - 78) = i.val by omega] using",
            "            List.all_eq_true.mp ppMTrie_ok_2 ⟨i.val - 78, by omega⟩ (List.mem_finRange _)",
            "        · simpa [show 117 + (i.val - 117) = i.val by omega] using",
            "            List.all_eq_true.mp ppMTrie_ok_3 ⟨i.val - 117, by have := i.isLt; omega⟩ (List.mem_finRange _)",
            "  exact MTrie7.testBit_inClosedNbrMask ppMTrie (ppRectAt i.val) i.val hok w",
            "",
            "def ppMaskOf (w : StrongPowV (ZMod 7) 5) : Nat := ppMTrie.inClosedNbrMask w",
            "def ppKeyOf (w : StrongPowV (ZMod 7) 5) : Nat := sig5Bool w + 4 * ppMaskOf w",
            "",
            "theorem ppKeyOf_mod_four (w : StrongPowV (ZMod 7) 5) : ppKeyOf w % 4 = sig5Bool w := by",
            "  dsimp only [ppKeyOf]",
            "  have hlt : sig5Bool w < 4 := by dsimp [sig5Bool]; split_ifs <;> omega",
            "  omega",
            "",
            "theorem ppKeyOf_div_four (w : StrongPowV (ZMod 7) 5) : ppKeyOf w / 4 = ppMaskOf w := by",
            "  dsimp only [ppKeyOf]",
            "  have hlt : sig5Bool w < 4 := by dsimp [sig5Bool]; split_ifs <;> omega",
            "  omega",
            "",
        ]
    )

    # T5_keyTrie split into 7 slices
    key_buckets: list[dict[tuple[int, ...], int]] = [{} for _ in range(7)]
    for w_tup, v in t5_key_vals.items():
        key_buckets[w_tup[0]][w_tup[1:]] = v
    for s_idx in range(7):
        lines.append(f"private def T5_keySlice{s_idx} : MTrie7 4 := {build_mtrie_expr(key_buckets[s_idx], 4)}")
    lines.append(
        "def T5_keyTrie : MTrie7 5 := .node " + " ".join(f"T5_keySlice{i}" for i in range(7))
    )
    lines.append("")
    for s_idx in range(7):
        lines.append(
            f"private theorem T5_keySlice{s_idx}_ok : T5_keySlice{s_idx}.allVals (fun r v => v == ppKeyOf ({s_idx}, r) + 1) = true := by decide"
        )
    lines.extend(
        [
            "",
            "theorem T5_keyTrie_ok :",
            "    T5_keyTrie.allVals (fun w v => v == ppKeyOf w + 1) = true := by",
            "  simp only [T5_keyTrie, MTrie7.allVals, Bool.and_eq_true]",
            "  exact ⟨⟨⟨⟨⟨⟨T5_keySlice0_ok, T5_keySlice1_ok⟩, T5_keySlice2_ok⟩, T5_keySlice3_ok⟩,",
            "    T5_keySlice4_ok⟩, T5_keySlice5_ok⟩, T5_keySlice6_ok⟩",
            "",
            "theorem T5_keyTrie_getVal_eq (w : StrongPowV (ZMod 7) 5)",
            "    (hw : (T5_keyTrie.getVal w != 0) = true) :",
            "    T5_keyTrie.getVal w - 1 = ppKeyOf w := by",
            "  have hne : T5_keyTrie.getVal w ≠ 0 := by simpa using hw",
            "  have h := MTrie7.getVal_of_allVals T5_keyTrie_ok w hne",
            "  have heq : T5_keyTrie.getVal w = ppKeyOf w + 1 := by simpa using h",
            "  omega",
            "",
            "def mergeSortedHistFuel : Nat → List (Nat × Nat) → List (Nat × Nat) → List (Nat × Nat)",
            "  | 0, xs, ys => xs ++ ys",
            "  | _ + 1, [], ys => ys",
            "  | _ + 1, xs, [] => xs",
            "  | n + 1, (kx, cx) :: xs, (ky, cy) :: ys =>",
            "    if kx < ky then (kx, cx) :: mergeSortedHistFuel n xs ((ky, cy) :: ys)",
            "    else if ky < kx then (ky, cy) :: mergeSortedHistFuel n ((kx, cx) :: xs) ys",
            "    else (kx, cx + cy) :: mergeSortedHistFuel n xs ys",
            "",
            "def mergeSortedHist (xs ys : List (Nat × Nat)) : List (Nat × Nat) :=",
            "  mergeSortedHistFuel (xs.length + ys.length) xs ys",
            "",
            "theorem mergeSortedHistFuel_ge : ∀ (n m : Nat) (xs ys : List (Nat × Nat)),",
            "    xs.length + ys.length ≤ n → xs.length + ys.length ≤ m →",
            "    mergeSortedHistFuel n xs ys = mergeSortedHistFuel m xs ys",
            "  | 0, m, xs, ys, hn, hm => by",
            "    have hx : xs = [] := List.eq_nil_of_length_eq_zero (by omega)",
            "    have hy : ys = [] := List.eq_nil_of_length_eq_zero (by omega)",
            "    subst hx; subst hy; cases m <;> rfl",
            "  | _ + 1, 0, xs, ys, hn, hm => by",
            "    have hx : xs = [] := List.eq_nil_of_length_eq_zero (by omega)",
            "    have hy : ys = [] := List.eq_nil_of_length_eq_zero (by omega)",
            "    subst hx; subst hy; rfl",
            "  | n + 1, m + 1, [], ys, _, _ => rfl",
            "  | n + 1, m + 1, _ :: _, [], _, _ => rfl",
            "  | n + 1, m + 1, (kx, cx) :: xs, (ky, cy) :: ys, hn, hm => by",
            "    simp only [mergeSortedHistFuel]",
            "    split_ifs",
            "    · congr 1; exact mergeSortedHistFuel_ge n m xs ((ky, cy) :: ys) (by simp at hn ⊢; omega) (by simp at hm ⊢; omega)",
            "    · congr 1; exact mergeSortedHistFuel_ge n m ((kx, cx) :: xs) ys (by simp at hn ⊢; omega) (by simp at hm ⊢; omega)",
            "    · congr 1; exact mergeSortedHistFuel_ge n m xs ys (by simp at hn ⊢; omega) (by simp at hm ⊢; omega)",
            "",
            "theorem mergeSortedHist_nil_left (ys : List (Nat × Nat)) : mergeSortedHist [] ys = ys := by",
            "  cases ys <;> rfl",
            "",
            "theorem mergeSortedHist_nil_right (xs : List (Nat × Nat)) : mergeSortedHist xs [] = xs := by",
            "  cases xs <;> rfl",
            "",
            "theorem mergeSortedHist_cons (kx cx : Nat) (xs : List (Nat × Nat)) (ky cy : Nat) (ys : List (Nat × Nat)) :",
            "    mergeSortedHist ((kx, cx) :: xs) ((ky, cy) :: ys) =",
            "      if kx < ky then (kx, cx) :: mergeSortedHist xs ((ky, cy) :: ys)",
            "      else if ky < kx then (ky, cy) :: mergeSortedHist ((kx, cx) :: xs) ys",
            "      else (kx, cx + cy) :: mergeSortedHist xs ys := by",
            "  dsimp [mergeSortedHist]",
            "  have heq : xs.length + 1 + (ys.length + 1) = (xs.length + ys.length + 1) + 1 := by omega",
            "  rw [heq]",
            "  simp only [mergeSortedHistFuel]",
            "  split_ifs <;> congr 1 <;> exact mergeSortedHistFuel_ge _ _ _ _ (by simp; try omega) (by simp; try omega)",
            "",
            "private theorem mergeSortedHist_nil_left_split (p : Nat) (xs₂ ys₁ ys₂ : List (Nat × Nat))",
            "    (hx2 : ∀ x ∈ xs₂, p ≤ x.1) (hy1 : ∀ y ∈ ys₁, y.1 < p) :",
            "    mergeSortedHist xs₂ (ys₁ ++ ys₂) = ys₁ ++ mergeSortedHist xs₂ ys₂ := by",
            "  induction ys₁ with",
            "  | nil => rfl",
            "  | cons y ys₁ ih =>",
            "    cases xs₂ with",
            "    | nil => simp [mergeSortedHist_nil_left]",
            "    | cons x xs₂' =>",
            "      rcases x with ⟨kx, cx⟩; rcases y with ⟨ky, cy⟩",
            "      have hky : ky < p := hy1 (ky, cy) (by simp)",
            "      have hkx : p ≤ kx := hx2 (kx, cx) (by simp)",
            "      have hlt : ky < kx := by omega",
            "      have hnlt : ¬(kx < ky) := by omega",
            "      rw [List.cons_append, mergeSortedHist_cons, if_neg hnlt, if_pos hlt]",
            "      rw [ih (fun z hz => hy1 z (by simp [hz])), List.cons_append]",
            "",
            "private theorem mergeSortedHist_nil_right_split (p : Nat) (xs₁ xs₂ ys₂ : List (Nat × Nat))",
            "    (hx1 : ∀ x ∈ xs₁, x.1 < p) (hy2 : ∀ y ∈ ys₂, p ≤ y.1) :",
            "    mergeSortedHist (xs₁ ++ xs₂) ys₂ = xs₁ ++ mergeSortedHist xs₂ ys₂ := by",
            "  induction xs₁ with",
            "  | nil => rfl",
            "  | cons x xs₁ ih =>",
            "    cases ys₂ with",
            "    | nil => simp [mergeSortedHist_nil_right]",
            "    | cons y ys₂' =>",
            "      rcases x with ⟨kx, cx⟩; rcases y with ⟨ky, cy⟩",
            "      have hkx : kx < p := hx1 (kx, cx) (by simp)",
            "      have hky : p ≤ ky := hy2 (ky, cy) (by simp)",
            "      have hlt : kx < ky := by omega",
            "      rw [List.cons_append, mergeSortedHist_cons, if_pos hlt]",
            "      rw [ih (fun z hz => hx1 z (by simp [hz])), List.cons_append]",
            "",
            "theorem mergeSortedHist_split (p : Nat) :",
            "    ∀ (n : Nat) (xs₁ xs₂ ys₁ ys₂ : List (Nat × Nat)),",
            "    xs₁.length + ys₁.length ≤ n →",
            "    (∀ x ∈ xs₁, x.1 < p) → (∀ y ∈ ys₁, y.1 < p) →",
            "    (∀ x ∈ xs₂, p ≤ x.1) → (∀ y ∈ ys₂, p ≤ y.1) →",
            "    mergeSortedHist (xs₁ ++ xs₂) (ys₁ ++ ys₂) =",
            "      mergeSortedHist xs₁ ys₁ ++ mergeSortedHist xs₂ ys₂",
            "  | 0, xs₁, xs₂, ys₁, ys₂, hn, _, _, _, _ => by",
            "    have hx : xs₁ = [] := List.eq_nil_of_length_eq_zero (by omega)",
            "    have hy : ys₁ = [] := List.eq_nil_of_length_eq_zero (by omega)",
            "    subst hx; subst hy; simp [mergeSortedHist_nil_left]",
            "  | _ + 1, [], xs₂, ys₁, ys₂, _, _, hy1, hx2, _ => by",
            "    simp only [List.nil_append, mergeSortedHist_nil_left]",
            "    exact mergeSortedHist_nil_left_split p xs₂ ys₁ ys₂ hx2 hy1",
            "  | _ + 1, xs₁, xs₂, [], ys₂, _, hx1, _, _, hy2 => by",
            "    simp only [List.nil_append, mergeSortedHist_nil_right]",
            "    exact mergeSortedHist_nil_right_split p xs₁ xs₂ ys₂ hx1 hy2",
            "  | n + 1, (kx, cx) :: xs₁, xs₂, (ky, cy) :: ys₁, ys₂, hn, hx1, hy1, hx2, hy2 => by",
            "    have hx1' : ∀ x ∈ xs₁, x.1 < p := fun z hz => hx1 z (by simp [hz])",
            "    have hy1' : ∀ y ∈ ys₁, y.1 < p := fun z hz => hy1 z (by simp [hz])",
            "    rw [List.cons_append, List.cons_append, mergeSortedHist_cons, mergeSortedHist_cons]",
            "    split_ifs",
            "    · have ih := mergeSortedHist_split p n xs₁ xs₂ ((ky, cy) :: ys₁) ys₂ (by simp at hn ⊢; omega) hx1' hy1 hx2 hy2",
            "      simpa [List.cons_append] using ih",
            "    · have ih := mergeSortedHist_split p n ((kx, cx) :: xs₁) xs₂ ys₁ ys₂ (by simp at hn ⊢; omega) hx1 hy1' hx2 hy2",
            "      simpa [List.cons_append] using ih",
            "    · have ih := mergeSortedHist_split p n xs₁ xs₂ ys₁ ys₂ (by simp at hn ⊢; omega) hx1' hy1' hx2 hy2",
            "      simpa [List.cons_append] using ih",
            "",
            "theorem mergeSortedHist_split_bool (p : Nat) (xs₁ xs₂ ys₁ ys₂ : List (Nat × Nat))",
            "    (hx1 : xs₁.all (fun x => decide (x.1 < p)) = true)",
            "    (hy1 : ys₁.all (fun y => decide (y.1 < p)) = true)",
            "    (hx2 : xs₂.all (fun x => decide (p ≤ x.1)) = true)",
            "    (hy2 : ys₂.all (fun y => decide (p ≤ y.1)) = true) :",
            "    mergeSortedHist (xs₁ ++ xs₂) (ys₁ ++ ys₂) =",
            "      mergeSortedHist xs₁ ys₁ ++ mergeSortedHist xs₂ ys₂ :=",
            "  mergeSortedHist_split p (xs₁.length + ys₁.length) xs₁ xs₂ ys₁ ys₂ le_rfl",
            "    (fun x hx => of_decide_eq_true (List.all_eq_true.mp hx1 x hx))",
            "    (fun y hy => of_decide_eq_true (List.all_eq_true.mp hy1 y hy))",
            "    (fun x hx => of_decide_eq_true (List.all_eq_true.mp hx2 x hx))",
            "    (fun y hy => of_decide_eq_true (List.all_eq_true.mp hy2 y hy))",
            "",
            "theorem mergeSortedHist_split3 (p1 p2 p3 : Nat) (hp12 : p1 ≤ p2) (hp23 : p2 ≤ p3)",
            "    (x0 x1 x2 x3 y0 y1 y2 y3 : List (Nat × Nat))",
            "    (hx0 : x0.all (fun x => decide (x.1 < p1)) = true)",
            "    (hx1a : x1.all (fun x => decide (p1 ≤ x.1)) = true)",
            "    (hx1b : x1.all (fun x => decide (x.1 < p2)) = true)",
            "    (hx2a : x2.all (fun x => decide (p2 ≤ x.1)) = true)",
            "    (hx2b : x2.all (fun x => decide (x.1 < p3)) = true)",
            "    (hx3 : x3.all (fun x => decide (p3 ≤ x.1)) = true)",
            "    (hy0 : y0.all (fun y => decide (y.1 < p1)) = true)",
            "    (hy1a : y1.all (fun y => decide (p1 ≤ y.1)) = true)",
            "    (hy1b : y1.all (fun y => decide (y.1 < p2)) = true)",
            "    (hy2a : y2.all (fun y => decide (p2 ≤ y.1)) = true)",
            "    (hy2b : y2.all (fun y => decide (y.1 < p3)) = true)",
            "    (hy3 : y3.all (fun y => decide (p3 ≤ y.1)) = true) :",
            "    mergeSortedHist (x0 ++ (x1 ++ (x2 ++ x3))) (y0 ++ (y1 ++ (y2 ++ y3))) =",
            "      mergeSortedHist x0 y0 ++ (mergeSortedHist x1 y1 ++ (mergeSortedHist x2 y2 ++ mergeSortedHist x3 y3)) := by",
            "  have h1 := mergeSortedHist_split_bool p1 x0 (x1 ++ (x2 ++ x3)) y0 (y1 ++ (y2 ++ y3)) hx0 hy0",
            "    (by simp only [List.all_append, Bool.and_eq_true]",
            "        refine ⟨hx1a, List.all_eq_true.mpr (fun x hx => ?_), List.all_eq_true.mpr (fun x hx => ?_)⟩",
            "        · have := of_decide_eq_true (List.all_eq_true.mp hx2a x hx); exact decide_eq_true (Nat.le_trans hp12 this)",
            "        · have := of_decide_eq_true (List.all_eq_true.mp hx3 x hx); exact decide_eq_true (Nat.le_trans hp12 (Nat.le_trans hp23 this)))",
            "    (by simp only [List.all_append, Bool.and_eq_true]",
            "        refine ⟨hy1a, List.all_eq_true.mpr (fun y hy => ?_), List.all_eq_true.mpr (fun y hy => ?_)⟩",
            "        · have := of_decide_eq_true (List.all_eq_true.mp hy2a y hy); exact decide_eq_true (Nat.le_trans hp12 this)",
            "        · have := of_decide_eq_true (List.all_eq_true.mp hy3 y hy); exact decide_eq_true (Nat.le_trans hp12 (Nat.le_trans hp23 this)))",
            "  have h2 := mergeSortedHist_split_bool p2 x1 (x2 ++ x3) y1 (y2 ++ y3) hx1b hy1b",
            "    (by simp only [List.all_append, Bool.and_eq_true]",
            "        refine ⟨hx2a, List.all_eq_true.mpr (fun x hx => ?_)⟩",
            "        have := of_decide_eq_true (List.all_eq_true.mp hx3 x hx); exact decide_eq_true (Nat.le_trans hp23 this))",
            "    (by simp only [List.all_append, Bool.and_eq_true]",
            "        refine ⟨hy2a, List.all_eq_true.mpr (fun y hy => ?_)⟩",
            "        have := of_decide_eq_true (List.all_eq_true.mp hy3 y hy); exact decide_eq_true (Nat.le_trans hp23 this))",
            "  have h3 := mergeSortedHist_split_bool p3 x2 x3 y2 y3 hx2b hy2b hx3 hy3",
            "  rw [h1, h2, h3]",
            "",
            "def histTrieSorted : {d : ℕ} → (StrongPowV (ZMod 7) d → Nat) → Trie7 d → List (Nat × Nat)",
            "  | _, _, .empty => []",
            "  | 0, f, .leaf => [(f PUnit.unit, 1)]",
            "  | _ + 1, f, .node c0 c1 c2 c3 c4 c5 c6 =>",
            "    let h0 := histTrieSorted (fun r => f (0, r)) c0",
            "    let h1 := histTrieSorted (fun r => f (1, r)) c1",
            "    let h2 := histTrieSorted (fun r => f (2, r)) c2",
            "    let h3 := histTrieSorted (fun r => f (3, r)) c3",
            "    let h4 := histTrieSorted (fun r => f (4, r)) c4",
            "    let h5 := histTrieSorted (fun r => f (5, r)) c5",
            "    let h6 := histTrieSorted (fun r => f (6, r)) c6",
            "    mergeSortedHist h0 (mergeSortedHist h1 (mergeSortedHist h2 (mergeSortedHist h3 (mergeSortedHist h4 (mergeSortedHist h5 h6)))))",
            "",
            "def histOf_pp (t : Trie7 5) : List (Nat × Nat) :=",
            "  histTrieSorted (fun w => T5_keyTrie.getVal w - 1) t",
            "",
            "def dist10_16_row_pp (kA cA : Nat) (hB : List (Nat × Nat)) : Vec16 :=",
            "  let sA := kA % 4; let mA := kA / 4",
            "  let a0 := (sA >>> 1) &&& 1; let a1 := sA &&& 1",
            "  let ro := reqMask ppOutRects mA; let ri := reqMask ppInRects mA",
            "  go cA a0 a1 ro ri hB {}",
            "where",
            "  go (cA a0 a1 ro ri : Nat) : List (Nat × Nat) → Vec16 → Vec16",
            "    | [], acc => acc",
            "    | (kB, cB) :: rest, acc =>",
            "      let sB := kB % 4; let mB := kB / 4",
            "      let b0 := (sB >>> 1) &&& 1; let b1 := sB &&& 1",
            "      let inX0 := (a0 &&& b0) ||| (a1 &&& b1)",
            "      let inX1 := (a0 &&& b1) ||| (a1 &&& b0)",
            "      let inJo := if (mB &&& ro) != 0 then 1 else 0",
            "      let inJi := if (mB &&& ri) != 0 then 1 else 0",
            "      let idx := (inX0 <<< 3) ||| (inX1 <<< 2) ||| (inJo <<< 1) ||| inJi",
            "      go cA a0 a1 ro ri rest (acc.addAt idx (cA * cB))",
            "",
            "def dist10_16_hist_pp (hA hB : List (Nat × Nat)) : Vec16 :=",
            "  go hA {}",
            "where",
            "  go : List (Nat × Nat) → Vec16 → Vec16",
            "    | [], acc => acc",
            "    | (kA, cA) :: rest, acc => go rest (acc.add (dist10_16_row_pp kA cA hB))",
            "",
            "theorem vec16_add_assoc (a b c : Vec16) : (a.add b).add c = a.add (b.add c) := by",
            "  cases a; cases b; cases c; simp [Vec16.add, Nat.add_assoc]",
            "",
            "theorem vec16_add_comm (a b : Vec16) : a.add b = b.add a := by",
            "  cases a; cases b; simp [Vec16.add, Nat.add_comm]",
            "",
            "theorem vec16_zero_add (a : Vec16) : Vec16.add {} a = a := by",
            "  cases a; simp [Vec16.add]",
            "",
            "theorem vec16_add_zero (a : Vec16) : Vec16.add a {} = a := by",
            "  cases a; simp [Vec16.add]",
            "",
            "theorem vec16_add_addAt (a b : Vec16) (i val : Nat) :",
            "    (a.add b).addAt i val = a.add (b.addAt i val) := by",
            "  cases a; cases b",
            "  rcases i with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ <;>",
            "    simp [Vec16.add, Vec16.addAt, Nat.add_assoc]",
            "",
            "theorem vec16_addAt_eq_add (a : Vec16) (i val : Nat) :",
            "    a.addAt i val = a.add (Vec16.addAt {} i val) := by",
            "  rw [← vec16_add_addAt, vec16_add_zero]",
            "",
            "private theorem dist10_16_row_pp_go_acc (cA a0 a1 ro ri : Nat) (xs : List (Nat × Nat)) (acc : Vec16) :",
            "    dist10_16_row_pp.go cA a0 a1 ro ri xs acc = acc.add (dist10_16_row_pp.go cA a0 a1 ro ri xs {}) := by",
            "  induction xs generalizing acc with",
            "  | nil => simp [dist10_16_row_pp.go, vec16_add_zero]",
            "  | cons p xs ih =>",
            "    rcases p with ⟨kB, cB⟩",
            "    simp only [dist10_16_row_pp.go]",
            "    rw [ih (acc.addAt _ _), ih (Vec16.addAt {} _ _), vec16_addAt_eq_add acc, vec16_add_assoc]",
            "",
            "theorem dist10_16_row_pp_go_append (cA a0 a1 ro ri : Nat) (xs ys : List (Nat × Nat)) :",
            "    dist10_16_row_pp.go cA a0 a1 ro ri (xs ++ ys) {} =",
            "      (dist10_16_row_pp.go cA a0 a1 ro ri xs {}).add (dist10_16_row_pp.go cA a0 a1 ro ri ys {}) := by",
            "  induction xs with",
            "  | nil => simp [dist10_16_row_pp.go, vec16_zero_add]",
            "  | cons p xs ih =>",
            "    rcases p with ⟨kB, cB⟩",
            "    simp only [List.cons_append, dist10_16_row_pp.go]",
            "    rw [dist10_16_row_pp_go_acc, dist10_16_row_pp_go_acc _ _ _ _ _ xs, ih, vec16_add_assoc]",
            "",
            "def preRowKey (kA cA : Nat) : Nat × Nat × Nat × Nat × Nat :=",
            "  let sA := kA % 4; let mA := kA / 4",
            "  (cA, (sA >>> 1) &&& 1, sA &&& 1, reqMask ppOutRects mA, reqMask ppInRects mA)",
            "",
            "def preHistA (hA : List (Nat × Nat)) : List (Nat × Nat × Nat × Nat × Nat) :=",
            "  hA.map (fun (kA, cA) => preRowKey kA cA)",
            "",
            "def dist10_16_hist_pre (pA : List (Nat × Nat × Nat × Nat × Nat)) (hB : List (Nat × Nat)) : Vec16 :=",
            "  go pA {}",
            "where",
            "  go : List (Nat × Nat × Nat × Nat × Nat) → Vec16 → Vec16",
            "    | [], acc => acc",
            "    | (cA, a0, a1, ro, ri) :: rest, acc =>",
            "      go rest (acc.add (dist10_16_row_pp.go cA a0 a1 ro ri hB {}))",
            "",
            "private theorem dist10_16_hist_pp_go_eq_pre (hA hB : List (Nat × Nat)) (acc : Vec16) :",
            "    dist10_16_hist_pp.go hB hA acc = dist10_16_hist_pre.go hB (preHistA hA) acc := by",
            "  induction hA generalizing acc with",
            "  | nil => rfl",
            "  | cons p hA ih =>",
            "    rcases p with ⟨kA, cA⟩",
            "    simp only [preHistA, List.map_cons, preRowKey, dist10_16_hist_pp.go, dist10_16_hist_pre.go]",
            "    exact ih _",
            "",
            "theorem dist10_16_hist_pp_eq_pre (hA hB : List (Nat × Nat)) :",
            "    dist10_16_hist_pp hA hB = dist10_16_hist_pre (preHistA hA) hB :=",
            "  dist10_16_hist_pp_go_eq_pre hA hB {}",
            "",
            "private theorem dist10_16_hist_pre_go_acc (pA : List (Nat × Nat × Nat × Nat × Nat)) (hB : List (Nat × Nat)) (acc : Vec16) :",
            "    dist10_16_hist_pre.go hB pA acc = acc.add (dist10_16_hist_pre.go hB pA {}) := by",
            "  induction pA generalizing acc with",
            "  | nil => simp [dist10_16_hist_pre.go, vec16_add_zero]",
            "  | cons p pA ih =>",
            "    rcases p with ⟨cA, a0, a1, ro, ri⟩",
            "    simp only [dist10_16_hist_pre.go]",
            "    rw [ih (acc.add _), ih (Vec16.add {} _), vec16_zero_add, vec16_add_assoc]",
            "",
            "theorem dist10_16_hist_pre_append_left (xs ys : List (Nat × Nat × Nat × Nat × Nat)) (hB : List (Nat × Nat)) :",
            "    dist10_16_hist_pre (xs ++ ys) hB = (dist10_16_hist_pre xs hB).add (dist10_16_hist_pre ys hB) := by",
            "  dsimp only [dist10_16_hist_pre]",
            "  induction xs with",
            "  | nil => simp [dist10_16_hist_pre.go, vec16_zero_add]",
            "  | cons p xs ih =>",
            "    rcases p with ⟨cA, a0, a1, ro, ri⟩",
            "    simp only [List.cons_append, dist10_16_hist_pre.go, vec16_zero_add]",
            "    rw [dist10_16_hist_pre_go_acc, dist10_16_hist_pre_go_acc xs, ih, vec16_add_assoc]",
            "",
            "theorem dist10_16_hist_pre_append_right (pA : List (Nat × Nat × Nat × Nat × Nat)) (xs ys : List (Nat × Nat)) :",
            "    dist10_16_hist_pre pA (xs ++ ys) = (dist10_16_hist_pre pA xs).add (dist10_16_hist_pre pA ys) := by",
            "  dsimp only [dist10_16_hist_pre]",
            "  induction pA with",
            "  | nil => simp [dist10_16_hist_pre.go, vec16_zero_add]",
            "  | cons p pA ih =>",
            "    rcases p with ⟨cA, a0, a1, ro, ri⟩",
            "    simp only [dist10_16_hist_pre.go, vec16_zero_add]",
            "    rw [dist10_16_hist_pre_go_acc, dist10_16_hist_pre_go_acc pA xs, dist10_16_hist_pre_go_acc pA ys]",
            "    rw [dist10_16_row_pp_go_append, ih]",
            "    simp only [vec16_add_assoc]",
            "    congr 1",
            "    rw [← vec16_add_assoc, vec16_add_comm (dist10_16_row_pp.go cA a0 a1 ro ri ys {}), vec16_add_assoc]",
            "",
        ]
    )

    # Section 3: t5ppRect0..155, hist values, d16, d15, d30, c5
    lines.extend(["/-! ## Section 3: `T₅`-Transformed Sets, Memoized Histograms, and `C₁/C₃/C₄/C₅` Tables -/", ""])

    CHUNK = 16

    def emit_chunk_tree(prefix: str, hist: list[tuple[int, int]]):
        """Emit balanced tree of <= CHUNK literal sublists and return (def_expr, tree_struct)."""
        if len(hist) <= CHUNK:
            return fmt_hist(hist), ("leaf", prefix, hist)
        chunks = [hist[i : i + CHUNK] for i in range(0, len(hist), CHUNK)]
        leaves = []
        for idx, ch in enumerate(chunks):
            cname = f"{prefix}_c{idx}"
            lines.append(f"private def {cname} : List (Nat × Nat) := {fmt_hist(ch)}")
            leaves.append(("leaf", cname, ch))

        def build_bal(nodes: list):
            if len(nodes) == 1:
                return nodes[0]
            mid = len(nodes) // 2
            L = build_bal(nodes[:mid])
            R = build_bal(nodes[mid:])
            L_expr = L[1] if L[0] == "leaf" else L[1]
            R_expr = R[1] if R[0] == "leaf" else R[1]
            combined_hist = L[2] + R[2]
            return ("node", f"({L_expr} ++ {R_expr})", combined_hist, L, R)

        tree = build_bal(leaves)
        return tree[1], tree

    hist_trees: dict[str, tuple] = {}

    # Special pivot-split handling for tTB5 (278 entries)
    tTB5_verts = [T5_map[u] for u in B5]
    tTB5_slices = [sorted_hist_of([v for v in tTB5_verts if w5[v][0] == j]) for j in range(7)]
    full_tb5 = h_base["tTB5"]
    p1 = full_tb5[70][0]
    p2 = full_tb5[140][0]
    p3 = full_tb5[210][0]
    assert p1 < p2 < p3

    def split4(h: list[tuple[int, int]]) -> tuple[list[tuple[int, int]], list[tuple[int, int]], list[tuple[int, int]], list[tuple[int, int]]]:
        return (
            [x for x in h if x[0] < p1],
            [x for x in h if p1 <= x[0] < p2],
            [x for x in h if p2 <= x[0] < p3],
            [x for x in h if p3 <= x[0]],
        )

    tb5_buckets = split4(full_tb5)
    b_trees = []
    for r, br in enumerate(tb5_buckets):
        b_expr, b_tree = emit_chunk_tree(f"h_tTB5_pp_b{r}", br)
        lines.append(f"private def h_tTB5_pp_b{r} : List (Nat × Nat) := {b_expr}")
        # Rebuild tree with named root for rewrite clarity if leaf else unwrap
        if b_tree[0] == "leaf":
            b_trees.append(("leaf", f"h_tTB5_pp_b{r}", br))
        else:
            b_trees.append(("node", f"h_tTB5_pp_b{r}", br, b_tree[3], b_tree[4]))

    tb5_tree = (
        "node",
        "h_tTB5_pp",
        full_tb5,
        b_trees[0],
        ("node", "(h_tTB5_pp_b1 ++ (h_tTB5_pp_b2 ++ h_tTB5_pp_b3))", tb5_buckets[1] + tb5_buckets[2] + tb5_buckets[3],
         b_trees[1],
         ("node", "(h_tTB5_pp_b2 ++ h_tTB5_pp_b3)", tb5_buckets[2] + tb5_buckets[3], b_trees[2], b_trees[3])),
    )
    hist_trees["h_tTB5_pp"] = tb5_tree

    lines.append("theorem tTB5_key_cov : trieAll (fun w => T5_keyTrie.getVal w != 0) tTB5 = true := by decide")
    lines.append("def h_tTB5_pp : List (Nat × Nat) := h_tTB5_pp_b0 ++ (h_tTB5_pp_b1 ++ (h_tTB5_pp_b2 ++ h_tTB5_pp_b3))")

    # Emit 7 slices of tTB5 and pivot-split merge proof
    for j in range(7):
        pat = " ".join("c" if k == j else "_" for k in range(7))
        lines.append(f"private def tTB5_s{j} : Trie7 4 := match tTB5 with | .empty => .empty | .node {pat} => c")
        s_buckets = split4(tTB5_slices[j])
        for r, sb in enumerate(s_buckets):
            lines.append(f"private def tTB5_s{j}_b{r} : List (Nat × Nat) := {fmt_hist(sb)}")
        lines.append(
            f"private theorem tTB5_s{j}_hist_eq : histTrieSorted (fun r => T5_keyTrie.getVal ({j}, r) - 1) tTB5_s{j} = tTB5_s{j}_b0 ++ (tTB5_s{j}_b1 ++ (tTB5_s{j}_b2 ++ tTB5_s{j}_b3)) := by decide"
        )

    lines.append(f"private theorem tb5_hp12 : {p1} ≤ {p2} := by decide")
    lines.append(f"private theorem tb5_hp23 : {p2} ≤ {p3} := by decide")

    # Fold slices from 6 down to 0 via mergeSortedHist_split3
    def merge_hists(h1: list[tuple[int, int]], h2: list[tuple[int, int]]) -> list[tuple[int, int]]:
        d: dict[int, int] = defaultdict(int)
        for k, c in h1:
            d[k] += c
        for k, c in h2:
            d[k] += c
        return sorted(d.items())

    cur_buckets = split4(tTB5_slices[6])
    cur_names = [f"tTB5_s6_b{r}" for r in range(4)]
    for j in range(5, -1, -1):
        sj_buckets = split4(tTB5_slices[j])
        new_buckets = [merge_hists(sj_buckets[r], cur_buckets[r]) for r in range(4)]
        new_names = [f"tTB5_m{j}_b{r}" for r in range(4)]
        for r in range(4):
            lines.append(f"private def {new_names[r]} : List (Nat × Nat) := {fmt_hist(new_buckets[r])}")
            lines.append(
                f"private theorem {new_names[r]}_eq : mergeSortedHist tTB5_s{j}_b{r} {cur_names[r]} = {new_names[r]} := by decide"
            )
        lines.extend(
            [
                f"private theorem tTB5_merge_{j} :",
                f"    mergeSortedHist (tTB5_s{j}_b0 ++ (tTB5_s{j}_b1 ++ (tTB5_s{j}_b2 ++ tTB5_s{j}_b3)))",
                f"      ({cur_names[0]} ++ ({cur_names[1]} ++ ({cur_names[2]} ++ {cur_names[3]}))) =",
                f"      {new_names[0]} ++ ({new_names[1]} ++ ({new_names[2]} ++ {new_names[3]})) := by",
                f"  rw [mergeSortedHist_split3 {p1} {p2} {p3} tb5_hp12 tb5_hp23",
                "    _ _ _ _ _ _ _ _",
                "    (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)",
                "    (by decide) (by decide) (by decide) (by decide) (by decide) (by decide),",
                f"    {new_names[0]}_eq, {new_names[1]}_eq, {new_names[2]}_eq, {new_names[3]}_eq]",
            ]
        )
        cur_buckets = new_buckets
        cur_names = new_names

    for r in range(4):
        assert cur_buckets[r] == tb5_buckets[r]
        lines.append(f"private theorem tTB5_final_b{r}_eq : {cur_names[r]} = h_tTB5_pp_b{r} := by decide")

    lines.extend(
        [
            "theorem h_tTB5_pp_eq : histOf_pp tTB5 = h_tTB5_pp := by",
            "  change histTrieSorted (fun w => T5_keyTrie.getVal w - 1)",
            "      (.node tTB5_s0 tTB5_s1 tTB5_s2 tTB5_s3 tTB5_s4 tTB5_s5 tTB5_s6) = h_tTB5_pp",
            "  dsimp only [histTrieSorted]",
            "  rw [tTB5_s0_hist_eq, tTB5_s1_hist_eq, tTB5_s2_hist_eq, tTB5_s3_hist_eq,",
            "    tTB5_s4_hist_eq, tTB5_s5_hist_eq, tTB5_s6_hist_eq]",
            "  rw [tTB5_merge_5, tTB5_merge_4, tTB5_merge_3, tTB5_merge_2, tTB5_merge_1, tTB5_merge_0]",
            "  rw [tTB5_final_b0_eq, tTB5_final_b1_eq, tTB5_final_b2_eq, tTB5_final_b3_eq]",
            "  rfl",
            "",
        ]
    )

    for name, vs in t5_sets_base:
        if name == "tTB5":
            continue
        lines.append(f"theorem {name}_key_cov : trieAll (fun w => T5_keyTrie.getVal w != 0) {name} = true := by decide")
        expr, tree = emit_chunk_tree(f"h_{name}_pp", h_base[name])
        lines.append(f"def h_{name}_pp : List (Nat × Nat) := {expr}")
        if tree[0] == "leaf":
            hist_trees[f"h_{name}_pp"] = ("leaf", f"h_{name}_pp", h_base[name])
        else:
            hist_trees[f"h_{name}_pp"] = ("node", f"h_{name}_pp", h_base[name], tree[3], tree[4])
        lines.append(f"theorem h_{name}_pp_eq : histOf_pp {name} = h_{name}_pp := by decide")
    lines.append("")

    for i, vs in enumerate(t5_rect_lists):
        words = sorted(w5[u] for u in vs)
        lines.append(f"def t5ppRect{i} : Trie7 5 := {build_trie_expr(words, 5)}")
        lines.append(f"theorem t5ppRect{i}_card_eq : t5ppRect{i}.card = (ppRectAt {i}).card := by decide")
        lines.append(f"theorem t5ppRect{i}_map_ok : trieAll (fun w => t5ppRect{i}.memBool (T5_fn w)) (ppRectAt {i}) = true := by decide")
        lines.append(f"theorem t5ppRect{i}_key_cov : trieAll (fun w => T5_keyTrie.getVal w != 0) t5ppRect{i} = true := by decide")
        expr, tree = emit_chunk_tree(f"h_t5ppRect{i}", h_t5rects[i])
        lines.append(f"def h_t5ppRect{i} : List (Nat × Nat) := {expr}")
        if tree[0] == "leaf":
            hist_trees[f"h_t5ppRect{i}"] = ("leaf", f"h_t5ppRect{i}", h_t5rects[i])
        else:
            hist_trees[f"h_t5ppRect{i}"] = ("node", f"h_t5ppRect{i}", h_t5rects[i], tree[3], tree[4])
        lines.append(f"theorem h_t5ppRect{i}_eq : histOf_pp t5ppRect{i} = h_t5ppRect{i} := by decide")

    lines.extend(["", "def t5ppRectAt (i : Nat) : Trie7 5 :=", "  match i / 16 with"])
    for q in range(10):
        lines.append(f"  | {q} => match i % 16 with")
        for r in range(16):
            idx = q * 16 + r
            if idx < 156:
                if r == 15 or idx == 155:
                    lines.append(f"    | _ => t5ppRect{idx}")
                else:
                    lines.append(f"    | {r} => t5ppRect{idx}")
            if idx == 155:
                break
        if q == 9:
            break
    lines.append("  | _ => .empty")
    lines.append("")

    for i in range(156):
        lines.append(f"theorem h_t5ppRect{i}_def : t5ppRectAt {i} = t5ppRect{i} := rfl")
    lines.append("")

    pre_tree_cache: dict[str, tuple] = {}
    pre_node_counter = 0

    def ensure_pre_tree(treeA: tuple) -> tuple:
        nonlocal pre_node_counter
        key = treeA[1]
        if key in pre_tree_cache:
            return pre_tree_cache[key]
        if treeA[0] == "leaf":
            cname = treeA[1]
            hist = treeA[2]
            pname = f"pre_{cname}"
            plist = [
                (cA, ((kA % 4) >> 1) & 1, (kA % 4) & 1, req_mask(out_rects, kA // 4), req_mask(in_rects, kA // 4))
                for kA, cA in hist
            ]
            pstr = "[" + ", ".join(f"({a}, {b}, {c}, {d}, {e})" for a, b, c, d, e in plist) + "]"
            lines.append(f"private def {pname} : List (Nat × Nat × Nat × Nat × Nat) := {pstr}")
            lines.append(f"private theorem {pname}_eq : preHistA {cname} = {pname} := by decide")
            res = ("leaf", pname, hist, f"{pname}_eq")
            pre_tree_cache[key] = res
            return res
        pL = ensure_pre_tree(treeA[3])
        pR = ensure_pre_tree(treeA[4])
        pre_node_counter += 1
        tname = f"pre_node_eq_{pre_node_counter}"
        pexpr = f"({pL[1]} ++ {pR[1]})"
        if treeA[1].startswith("("):
            lines.append(
                f"private theorem {tname} : preHistA {treeA[1]} = {pexpr} := by "
                f"dsimp only [preHistA]; rw [List.map_append]; exact congrArg₂ (· ++ ·) {pL[3]} {pR[3]}"
            )
        else:
            lines.append(
                f"private theorem {tname} : preHistA {treeA[1]} = {pexpr} := by "
                f"change preHistA ({treeA[3][1]} ++ {treeA[4][1]}) = {pexpr}; "
                f"dsimp only [preHistA]; rw [List.map_append]; exact congrArg₂ (· ++ ·) {pL[3]} {pR[3]}"
            )
        res = ("node", pexpr, treeA[2], tname, pL, pR)
        pre_tree_cache[key] = res
        return res

    dist_cache_counter = 0
    dist_pre_cache: dict[tuple[str, str], tuple[str, str, list[int]]] = {}

    def prove_dist10_16_pre(pA: tuple, treeB: tuple) -> tuple[str, str, list[int]]:
        nonlocal dist_cache_counter
        ckey = (pA[1], treeB[1])
        if ckey in dist_pre_cache:
            return dist_pre_cache[ckey]
        if pA[0] == "leaf" and treeB[0] == "leaf":
            vec = sig10_vec_from_hists(pA[2], treeB[2])
            dist_cache_counter += 1
            vname = f"dist_leaf_v_{dist_cache_counter}"
            tname = f"dist_leaf_t_{dist_cache_counter}"
            lines.append(f"private def {vname} : Vec16 := {fmt_vec16(vec)}")
            lines.append(f"private theorem {tname} : dist10_16_hist_pre {pA[1]} {treeB[1]} = {vname} := by decide")
            dist_pre_cache[ckey] = (tname, vname, vec)
            return tname, vname, vec
        if pA[0] == "node":
            tL, _, vL = prove_dist10_16_pre(pA[4], treeB)
            tR, _, vR = prove_dist10_16_pre(pA[5], treeB)
            vec = vec_add(vL, vR)
            dist_cache_counter += 1
            vname = f"dist_node_v_{dist_cache_counter}"
            tname = f"dist_node_t_{dist_cache_counter}"
            lines.append(f"private def {vname} : Vec16 := {fmt_vec16(vec)}")
            lines.append(
                f"private theorem {tname} : dist10_16_hist_pre {pA[1]} {treeB[1]} = {vname} := by "
                f"rw [dist10_16_hist_pre_append_left, {tL}, {tR}]; decide"
            )
            dist_pre_cache[ckey] = (tname, vname, vec)
            return tname, vname, vec
        tL, _, vL = prove_dist10_16_pre(pA, treeB[3])
        tR, _, vR = prove_dist10_16_pre(pA, treeB[4])
        vec = vec_add(vL, vR)
        dist_cache_counter += 1
        vname = f"dist_node_v_{dist_cache_counter}"
        tname = f"dist_node_t_{dist_cache_counter}"
        lines.append(f"private def {vname} : Vec16 := {fmt_vec16(vec)}")
        if treeB[1].startswith("("):
            lines.append(
                f"private theorem {tname} : dist10_16_hist_pre {pA[1]} {treeB[1]} = {vname} := by "
                f"rw [dist10_16_hist_pre_append_right, {tL}, {tR}]; decide"
            )
        else:
            lines.append(
                f"private theorem {tname} : dist10_16_hist_pre {pA[1]} {treeB[1]} = {vname} := by "
                f"change dist10_16_hist_pre {pA[1]} ({treeB[3][1]} ++ {treeB[4][1]}) = {vname}; "
                f"rw [dist10_16_hist_pre_append_right, {tL}, {tR}]; decide"
            )
        dist_pre_cache[ckey] = (tname, vname, vec)
        return tname, vname, vec

    def prove_dist10_16(treeA: tuple, treeB: tuple, target_vec_name: str | None = None, public_thm: str | None = None) -> tuple[str, list[int]]:
        pA = ensure_pre_tree(treeA)
        tpre, vname, vec = prove_dist10_16_pre(pA, treeB)
        if public_thm is not None and target_vec_name is not None:
            lines.append(
                f"theorem {public_thm} : dist10_16_hist_pp {treeA[1]} {treeB[1]} = {target_vec_name} := by "
                f"rw [dist10_16_hist_pp_eq_pre, {pA[3]}, {tpre}]; rfl"
            )
            return target_vec_name, vec
        nonlocal dist_cache_counter
        dist_cache_counter += 1
        tfull = f"dist_pp_full_{dist_cache_counter}"
        lines.append(
            f"private theorem {tfull} : dist10_16_hist_pp {treeA[1]} {treeB[1]} = {vname} := by "
            f"rw [dist10_16_hist_pp_eq_pre, {pA[3]}, {tpre}]"
        )
        return tfull, vec

    # Emit v_pp_out_0..18 and v_pp_in_0..70
    for idx, ((a, b), vec) in enumerate(zip(out_rects, v_out)):
        lines.append(f"def v_pp_out_{idx} : Vec16 := {fmt_vec16(vec)}")
        prove_dist10_16(hist_trees[f"h_t5ppRect{a}"], hist_trees[f"h_t5ppRect{b}"], f"v_pp_out_{idx}", f"v_pp_out_{idx}_eq")

    for idx, ((a, b), vec) in enumerate(zip(in_rects, v_in)):
        lines.append(f"def v_pp_in_{idx} : Vec16 := {fmt_vec16(vec)}")
        prove_dist10_16(hist_trees[f"h_t5ppRect{a}"], hist_trees[f"h_t5ppRect{b}"], f"v_pp_in_{idx}", f"v_pp_in_{idx}_eq")

    def fold_add(names: list[str]) -> str:
        s = names[-1]
        for n in reversed(names[:-1]):
            s = f"({n}.add {s})"
        return s

    out_fold = fold_add([f"v_pp_out_{i}" for i in range(len(out_rects))])
    in_fold = fold_add([f"v_pp_in_{i}" for i in range(len(in_rects))])

    def emit_d16_sum(thm_name: str, val_name: str, val: list[int], pairs: list[tuple[str, str]]) -> None:
        lines.append(f"def {val_name} : Vec16 := {fmt_vec16(val)}")
        thms = []
        for a, b in pairs:
            tname, _ = prove_dist10_16(hist_trees[a], hist_trees[b])
            thms.append(tname)
        lhs = fold_add([f"(dist10_16_hist_pp {a} {b})" for a, b in pairs])
        rws = ", ".join(thms)
        lines.append(f"theorem {thm_name} : {lhs} = {val_name} := by rw [{rws}]; decide")

    lines.extend(
        [
            f"def d16_pp_TJout_val : Vec16 := {fmt_vec16(d16_TJout)}",
            f"theorem d16_pp_TJout_val_eq : {out_fold} = d16_pp_TJout_val := by decide",
            f"def d16_pp_TJin_val : Vec16 := {fmt_vec16(d16_TJin)}",
            f"theorem d16_pp_TJin_val_eq : {in_fold} = d16_pp_TJin_val := by decide",
            "",
        ]
    )
    emit_d16_sum("d16_pp_TB_val_eq", "d16_pp_TB_val", d16_TB, [("h_tTB5_pp", "h_tTB5_pp"), ("h_tTPH5_pp", "h_tTXH5_pp"), ("h_tTPV5_pp", "h_tTXV5_pp"), ("h_tTXH5_pp", "h_tTPV5_pp"), ("h_tTXV5_pp", "h_tTPH5_pp")])
    emit_d16_sum("d16_pp_TS_val_eq", "d16_pp_TS_val", d16_TS, [("h_tTS5_pp", "h_tTX05_pp"), ("h_tTX05_pp", "h_tTS5_pp")])
    emit_d16_sum("d16_pp_TPH_val_eq", "d16_pp_TPH_val", d16_TPH, [("h_tTPH5_pp", "h_tTX05_pp"), ("h_tTX05_pp", "h_tTPV5_pp")])
    emit_d16_sum("d16_pp_TPV_val_eq", "d16_pp_TPV_val", d16_TPV, [("h_tTPV5_pp", "h_tTX05_pp"), ("h_tTX05_pp", "h_tTPH5_pp")])
    emit_d16_sum("d16_pp_TX0_val_eq", "d16_pp_TX0_val", d16_TX0, [("h_tTX05_pp", "h_tTX05_pp"), ("h_tTX15_pp", "h_tTX15_pp")])
    emit_d16_sum("d16_pp_TXH_val_eq", "d16_pp_TXH_val", d16_TXH, [("h_tTXH5_pp", "h_tTX05_pp"), ("h_tTX05_pp", "h_tTXV5_pp")])
    emit_d16_sum("d16_pp_TXV_val_eq", "d16_pp_TXV_val", d16_TXV, [("h_tTXV5_pp", "h_tTX05_pp"), ("h_tTX05_pp", "h_tTXH5_pp")])
    lines.append("")
    lines.extend(
        [
            f"def d15_pp_TB_val : Vec16 := {fmt_vec16(d15_TB)}",
            "theorem d15_pp_TB_val_eq : (lift15 d16_pp_TB_val d5_TB5_val).add ((lift15 d16_pp_TPH_val d5_TXH5_val).add ((lift15 d16_pp_TPV_val d5_TXV5_val).add ((lift15 d16_pp_TXH_val d5_TPV5_val).add (lift15 d16_pp_TXV_val d5_TPH5_val)))) = d15_pp_TB_val := by decide",
            f"def d15_pp_TS_val : Vec16 := {fmt_vec16(d15_TS)}",
            "theorem d15_pp_TS_val_eq : (lift15 d16_pp_TS_val d5_TX05_val).add (lift15 d16_pp_TX0_val d5_TS5_val) = d15_pp_TS_val := by decide",
            f"def d15_pp_TPH_val : Vec16 := {fmt_vec16(d15_TPH)}",
            "theorem d15_pp_TPH_val_eq : (lift15 d16_pp_TPH_val d5_TX05_val).add (lift15 d16_pp_TX0_val d5_TPV5_val) = d15_pp_TPH_val := by decide",
            f"def d15_pp_TPV_val : Vec16 := {fmt_vec16(d15_TPV)}",
            "theorem d15_pp_TPV_val_eq : (lift15 d16_pp_TPV_val d5_TX05_val).add (lift15 d16_pp_TX0_val d5_TPH5_val) = d15_pp_TPV_val := by decide",
            f"def d15_pp_TX0_val : Vec16 := {fmt_vec16(d15_TX0)}",
            "theorem d15_pp_TX0_val_eq : (lift15 d16_pp_TX0_val d5_TX05_val).add (lift15 d16_pp_TJout_val d5_TX15_val) = d15_pp_TX0_val := by decide",
            f"def d15_pp_TXH_val : Vec16 := {fmt_vec16(d15_TXH)}",
            "theorem d15_pp_TXH_val_eq : (lift15 d16_pp_TXH_val d5_TX05_val).add (lift15 d16_pp_TJin_val d5_TXV5_val) = d15_pp_TXH_val := by decide",
            f"def d15_pp_TXV_val : Vec16 := {fmt_vec16(d15_TXV)}",
            "theorem d15_pp_TXV_val_eq : (lift15 d16_pp_TXV_val d5_TX05_val).add (lift15 d16_pp_TJin_val d5_TXH5_val) = d15_pp_TXV_val := by decide",
            "",
        ]
    )

    for i, c4v in enumerate(c4_vals):
        lines.append(f"def c4_pp_{i}_val : Nat := {c4v}")
    lines.extend(
        [
            "theorem c4_pp_0_val_eq : countAvoid30 d15_pp_TB_val d15_pp_TB_val = c4_pp_0_val := by decide",
            "theorem c4_pp_1_val_eq : countAvoid30 d15_pp_TS_val d15_pp_TX0_val = c4_pp_1_val := by decide",
            "theorem c4_pp_2_val_eq : countAvoid30 d15_pp_TPH_val d15_pp_TXH_val = c4_pp_2_val := by decide",
            "theorem c4_pp_3_val_eq : countAvoid30 d15_pp_TPV_val d15_pp_TXV_val = c4_pp_3_val := by decide",
            "theorem c4_pp_4_val_eq : countAvoid30 d15_pp_TX0_val d15_pp_TS_val = c4_pp_4_val := by decide",
            "theorem c4_pp_5_val_eq : countAvoid30 d15_pp_TXH_val d15_pp_TPV_val = c4_pp_5_val := by decide",
            "theorem c4_pp_6_val_eq : countAvoid30 d15_pp_TXV_val d15_pp_TPH_val = c4_pp_6_val := by decide",
            "theorem c4_pp_exact_val_eq : c4_pp_0_val + c4_pp_1_val + c4_pp_2_val + c4_pp_3_val + c4_pp_4_val + c4_pp_5_val + c4_pp_6_val = 842152880291812 := rfl",
            "",
            "def proj15U (d15 : Vec16) : Vec16 :=",
            "  (List.finRange 16).foldl (fun acc s => Vec16.addAt acc ((s.val >>> 2) &&& 3) (Vec16.get d15 s.val)) ({} : Vec16)",
            "",
            "def proj15V (d15 : Vec16) : Vec16 :=",
            "  (List.finRange 16).foldl (fun acc s => Vec16.addAt acc (s.val &&& 3) (Vec16.get d15 s.val)) ({} : Vec16)",
            "",
            "def idx30Of4 (u v : Nat) : Nat :=",
            "  let u1 := (u >>> 1) &&& 1; let u0 := u &&& 1",
            "  let v1 := (v >>> 1) &&& 1; let v0 := v &&& 1",
            "  (((u1 &&& v1) ||| (u0 &&& v0)) <<< 1) ||| ((u0 &&& v1) ||| (u1 &&& v0))",
            "",
            "def conv4 (dL dR : Vec16) : Vec16 :=",
            "  let L4 := proj15U dL",
            "  let R4 := proj15V dR",
            "  (List.finRange 4).foldl (fun acc u =>",
            "    (List.finRange 4).foldl (fun acc2 v =>",
            "      Vec16.addAt acc2 (idx30Of4 u.val v.val) (Vec16.get L4 u.val * Vec16.get R4 v.val)",
            "    ) acc",
            "  ) ({} : Vec16)",
            "",
            "def countAvoid45 (d30L d15R : Vec16) : Nat :=",
            "  let R4 := proj15V d15R",
            "  (List.finRange 4).foldl (fun acc u =>",
            "    (List.finRange 4).foldl (fun acc2 v =>",
            "      let u0 := (u.val >>> 1) &&& 1; let u1 := u.val &&& 1",
            "      let v0 := (v.val >>> 1) &&& 1; let v1 := v.val &&& 1",
            "      if ((u0 &&& v0) ||| (u1 &&& v1)) == 0 then acc2 + (Vec16.get d30L u.val) * (Vec16.get R4 v.val) else acc2",
            "    ) acc",
            "  ) 0",
            "",
            f"def d30_pp_TB_val : Vec16 := {fmt_vec16(d30_TB)}",
            "theorem d30_pp_TB_val_eq : (conv4 d15_pp_TB_val d15_pp_TB_val).add ((conv4 d15_pp_TPH_val d15_pp_TXH_val).add ((conv4 d15_pp_TPV_val d15_pp_TXV_val).add ((conv4 d15_pp_TXH_val d15_pp_TPV_val).add (conv4 d15_pp_TXV_val d15_pp_TPH_val)))) = d30_pp_TB_val := by decide",
            f"def d30_pp_TS_val : Vec16 := {fmt_vec16(d30_TS)}",
            "theorem d30_pp_TS_val_eq : (conv4 d15_pp_TS_val d15_pp_TX0_val).add (conv4 d15_pp_TX0_val d15_pp_TS_val) = d30_pp_TS_val := by decide",
            f"def d30_pp_TPH_val : Vec16 := {fmt_vec16(d30_TPH)}",
            "theorem d30_pp_TPH_val_eq : (conv4 d15_pp_TPH_val d15_pp_TX0_val).add (conv4 d15_pp_TX0_val d15_pp_TPV_val) = d30_pp_TPH_val := by decide",
            f"def d30_pp_TPV_val : Vec16 := {fmt_vec16(d30_TPV)}",
            "theorem d30_pp_TPV_val_eq : (conv4 d15_pp_TPV_val d15_pp_TX0_val).add (conv4 d15_pp_TX0_val d15_pp_TPH_val) = d30_pp_TPV_val := by decide",
            f"def d30_pp_TX0_val : Vec16 := {fmt_vec16(d30_TX0)}",
            "theorem d30_pp_TX0_val_eq : (conv4 d15_pp_TX0_val d15_pp_TX0_val).add (conv4 (d15_pp_TXH_val.add d15_pp_TXV_val) (d15_pp_TXH_val.add d15_pp_TXV_val)) = d30_pp_TX0_val := by decide",
            f"def d30_pp_TXH_val : Vec16 := {fmt_vec16(d30_TXH)}",
            "theorem d30_pp_TXH_val_eq : (conv4 d15_pp_TXH_val d15_pp_TX0_val).add (conv4 d15_pp_TX0_val d15_pp_TXV_val) = d30_pp_TXH_val := by decide",
            f"def d30_pp_TXV_val : Vec16 := {fmt_vec16(d30_TXV)}",
            "theorem d30_pp_TXV_val_eq : (conv4 d15_pp_TXV_val d15_pp_TX0_val).add (conv4 d15_pp_TX0_val d15_pp_TXH_val) = d30_pp_TXV_val := by decide",
            "",
        ]
    )

    for i, c5v in enumerate(c5_vals):
        lines.append(f"def c5_pp_{i}_val : Nat := {c5v}")
    lines.extend(
        [
            "theorem c5_pp_0_val_eq : countAvoid45 d30_pp_TB_val d15_pp_TB_val = c5_pp_0_val := by decide",
            "theorem c5_pp_1_val_eq : countAvoid45 d30_pp_TS_val d15_pp_TX0_val = c5_pp_1_val := by decide",
            "theorem c5_pp_2_val_eq : countAvoid45 d30_pp_TPH_val d15_pp_TXH_val = c5_pp_2_val := by decide",
            "theorem c5_pp_3_val_eq : countAvoid45 d30_pp_TPV_val d15_pp_TXV_val = c5_pp_3_val := by decide",
            "theorem c5_pp_4_val_eq : countAvoid45 d30_pp_TX0_val d15_pp_TS_val = c5_pp_4_val := by decide",
            "theorem c5_pp_5_val_eq : countAvoid45 d30_pp_TXH_val d15_pp_TPV_val = c5_pp_5_val := by decide",
            "theorem c5_pp_6_val_eq : countAvoid45 d30_pp_TXV_val d15_pp_TPH_val = c5_pp_6_val := by decide",
            "theorem c5_pp_exact_val_eq : c5_pp_0_val + c5_pp_1_val + c5_pp_2_val + c5_pp_3_val + c5_pp_4_val + c5_pp_5_val + c5_pp_6_val = 44533418777857086691200 := rfl",
            "",
            "end ShannonC7.J10ppData",
            "",
        ]
    )

    out_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate ShannonC7/J10ppDataLower.lean")
    parser.add_argument("--bundle-cert", type=Path, default=DEFAULT_BUNDLE_CERT)
    parser.add_argument("--j10pp-cert", type=Path, default=DEFAULT_J10PP_CERT)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    generate_j10pp_data(args.bundle_cert, args.j10pp_cert, args.out)
    print(f"Generated {args.out} ({args.out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
