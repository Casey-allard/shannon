#!/usr/bin/env python3
"""Deterministic generator for `ShannonC7/W2BJ10Data.lean` and `ShannonC7/W2BJ15Data.lean`."""

from __future__ import annotations

import argparse
import itertools
import json
from collections import defaultdict
from pathlib import Path

DEFAULT_BUNDLE_CERT = Path(
    "/mnt/nvme2tb/shannon_external/c7_proof_bundle/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json"
)
DEFAULT_W2B_CERT = Path(
    "/mnt/nvme2tb/shannon_wave2/w2_b_gamma15/certs/w2b_winner_d660_cert.json"
)
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT_J10 = REPO_ROOT / "ShannonC7" / "W2BJ10Data.lean"
DEFAULT_OUT_J15 = REPO_ROOT / "ShannonC7" / "W2BJ15Data.lean"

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


def build_5d_env(cert: dict) -> dict:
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
    X5 = [int(x) for x in g5["X5_367"]]
    X1 = XH + XV

    X0s = set(X0)
    X1s = set(X1)
    nX0 = [bool(adj5[u] & X0s) for u in range(N5)]
    nX1 = [bool(adj5[u] & X1s) for u in range(N5)]

    return {
        "w5": w5,
        "adj5": adj5,
        "B5": B5,
        "R5": R5,
        "PH5": PH5,
        "PV5": PV5,
        "X0": X0,
        "XH": XH,
        "XV": XV,
        "X5": X5,
        "X1": X1,
        "nX0": nX0,
        "nX1": nX1,
    }


def generate_w2b_j10_data(bundle_cert_path: Path, w2b_cert_path: Path, out_path: Path) -> None:
    cert = json.loads(bundle_cert_path.read_text(encoding="utf-8"))
    jcert = json.loads(w2b_cert_path.read_text(encoding="utf-8"))

    env = build_5d_env(cert)
    w5 = env["w5"]
    adj5 = env["adj5"]
    B5, R5, PH5, PV5 = env["B5"], env["R5"], env["PH5"], env["PV5"]
    X0, XH, XV, X1 = env["X0"], env["XH"], env["XV"], env["X1"]
    nX0, nX1 = env["nX0"], env["nX1"]

    T5_map = [
        coords_to_idx(((2 - w5[i][1]) % 7, w5[i][3], w5[i][0], (2 - w5[i][2]) % 7, w5[i][4]))
        for i in range(N5)
    ]

    def st10(u: int, v: int) -> int:
        in0 = (nX0[u] and nX0[v]) or (nX1[u] and nX1[v])
        in1 = (nX0[u] and nX1[v]) or (nX1[u] and nX0[v])
        return (1 if in0 else 0) | (2 if in1 else 0)

    pairs = [(int(u), int(v)) for u, v in jcert["J10_pairs"]]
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
    assert len(in_notx1_rects) == 13
    assert len(in_x1_rects) == 54
    assert len(rect_list) == 152
    in_rects = in_notx1_rects + in_x1_rects

    w2b_word_masks: dict[tuple[int, ...], int] = defaultdict(int)
    for i, rs in enumerate(rect_list):
        for u in rs:
            w2b_word_masks[w5[u]] |= (1 << i)
    assert len(w2b_word_masks) == 710

    def w2b_key_of(w: int) -> int:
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

    t5_key_vals: dict[tuple[int, ...], int] = {w5[w]: w2b_key_of(w) + 1 for w in sorted(all_t5_verts)}

    def sorted_hist_of(verts: list[int]) -> list[tuple[int, int]]:
        counts: dict[int, int] = defaultdict(int)
        for w in verts:
            counts[w2b_key_of(w)] += 1
        return sorted(counts.items())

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
    assert sum(c4_vals) == 842153256554016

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
    assert sum(c5_vals) == 44533437908687626600716

    lines: list[str] = [
        "import ShannonC7.J10ppDataLower",
        "",
        "/-!",
        "# `J₁₀^{W2B}` Pure-Kernel Data Module (`ShannonC7/W2BJ10Data.lean`)",
        "",
        "Deterministically generated from `w2b_winner_d660_cert.json` (`134,753` vertices,",
        "`86` `st10`-split pairwise-separated rectangles over `152` distinct 5D sets, `710` distinct vertices).",
        "Reuses `MTrie7`, `mergeSortedHist`, `histTrieSorted`, `Vec16` lemmas, and `conv4`/`countAvoid45`",
        "from `ShannonC7.J10ppData`, proving `C₁ = 27,488`, `p₁ = 104,785`, `p₃ = 2,480`,",
        "`C₄ = 842,153,256,554,016`, and `C₅ = 44,533,437,908,687,626,600,716`.",
        "-/",
        "",
        "namespace ShannonC7.W2BJ10Data",
        "",
        "open ShannonC7 ShannonC7.TandonData ShannonC7.J10ppData",
        "",
        "/-! ## Section 1: `152` Distinct 5D Rectangle Factor Sets (`w2bRect0..w2bRect151`) -/",
        "",
    ]

    for i, rs in enumerate(rect_list):
        words = sorted(w5[u] for u in rs)
        lines.append(f"def w2bRect{i} : Trie7 5 := {build_trie_expr(words, 5)}")

    lines.extend(["", "def w2bRectAt (i : Nat) : Trie7 5 :=", "  match i / 16 with"])
    for q in range(10):
        lines.append(f"  | {q} => match i % 16 with")
        for r in range(16):
            idx = q * 16 + r
            if idx < 152:
                if r == 15 or idx == 151:
                    lines.append(f"    | _ => w2bRect{idx}")
                else:
                    lines.append(f"    | {r} => w2bRect{idx}")
            if idx == 151:
                break
        if q == 9:
            break
    lines.append("  | _ => .empty")
    lines.append("")

    # Independent check in 4 chunks of 38
    for c_idx, lo in enumerate([0, 38, 76, 114]):
        idx_expr = "k.val" if lo == 0 else f"{lo} + k.val"
        lines.append(
            f"private theorem w2bRects_indep_{c_idx} : ((List.finRange 38).all fun k => (w2bRectAt ({idx_expr})).isIndep) = true := by decide"
        )
    lines.extend(
        [
            "",
            "theorem w2bRectAt_indep (i : Nat) (hi : i < 152) : (w2bRectAt i).isIndep = true := by",
            "  by_cases h0 : i < 38",
            "  · exact List.all_eq_true.mp w2bRects_indep_0 ⟨i, h0⟩ (List.mem_finRange _)",
            "  · by_cases h1 : i < 76",
            "    · simpa [show 38 + (i - 38) = i by omega] using",
            "        List.all_eq_true.mp w2bRects_indep_1 ⟨i - 38, by omega⟩ (List.mem_finRange _)",
            "    · by_cases h2 : i < 114",
            "      · simpa [show 76 + (i - 76) = i by omega] using",
            "          List.all_eq_true.mp w2bRects_indep_2 ⟨i - 76, by omega⟩ (List.mem_finRange _)",
            "      · simpa [show 114 + (i - 114) = i by omega] using",
            "          List.all_eq_true.mp w2bRects_indep_3 ⟨i - 114, by omega⟩ (List.mem_finRange _)",
            "",
        ]
    )

    def fmt_pairs(ps: list[tuple[int, int]]) -> str:
        return "[" + ", ".join(f"({a}, {b})" for a, b in ps) + "]"

    lines.extend(
        [
            f"def w2bOutRects : List (Nat × Nat) := {fmt_pairs(out_rects)}",
            f"def w2bInNotX1Rects : List (Nat × Nat) := {fmt_pairs(in_notx1_rects)}",
            f"def w2bInX1Rects : List (Nat × Nat) := {fmt_pairs(in_x1_rects)}",
            "def w2bInRects : List (Nat × Nat) := w2bInNotX1Rects ++ w2bInX1Rects",
            "",
            "theorem w2bOutRects_bound : ∀ p ∈ w2bOutRects, p.1 < 152 ∧ p.2 < 152 := by decide",
            "theorem w2bInNotX1Rects_bound : ∀ p ∈ w2bInNotX1Rects, p.1 < 152 ∧ p.2 < 152 := by decide",
            "theorem w2bInX1Rects_bound : ∀ p ∈ w2bInX1Rects, p.1 < 152 ∧ p.2 < 152 := by decide",
            "theorem w2bInRects_bound : ∀ p ∈ w2bInRects, p.1 < 152 ∧ p.2 < 152 := by",
            "  intro p hp",
            "  rcases List.mem_append.mp hp with h | h",
            "  · exact w2bInNotX1Rects_bound p h",
            "  · exact w2bInX1Rects_bound p h",
            "",
            "def w2bRectsDisj1 (a1 b1 a2 b2 : Nat) : Bool :=",
            "  (w2bRectAt a1).disjoint (w2bRectAt a2) || (w2bRectAt b1).disjoint (w2bRectAt b2)",
            "",
            "def w2bRectListPairwiseDisj : List (Nat × Nat) → Bool",
            "  | [] => true",
            "  | (a, b) :: rest => rest.all (fun (a', b') => w2bRectsDisj1 a b a' b') && w2bRectListPairwiseDisj rest",
            "",
            "def w2bRectListCrossDisj (xs ys : List (Nat × Nat)) : Bool :=",
            "  xs.all (fun (a, b) => ys.all (fun (a', b') => w2bRectsDisj1 a b a' b'))",
            "",
            "theorem w2bRectListCrossDisj_append_left (xs1 xs2 ys : List (Nat × Nat))",
            "    (h1 : w2bRectListCrossDisj xs1 ys = true)",
            "    (h2 : w2bRectListCrossDisj xs2 ys = true) :",
            "    w2bRectListCrossDisj (xs1 ++ xs2) ys = true := by",
            "  simp only [w2bRectListCrossDisj, List.all_append, Bool.and_eq_true]",
            "  exact ⟨h1, h2⟩",
            "",
            "theorem w2bRectListCrossDisj_append_right (xs ys1 ys2 : List (Nat × Nat))",
            "    (h1 : w2bRectListCrossDisj xs ys1 = true)",
            "    (h2 : w2bRectListCrossDisj xs ys2 = true) :",
            "    w2bRectListCrossDisj xs (ys1 ++ ys2) = true := by",
            "  simp only [w2bRectListCrossDisj, List.all_eq_true] at h1 h2 ⊢",
            "  intro p hp q hq",
            "  rcases List.mem_append.mp hq with hq1 | hq2",
            "  · exact h1 p hp q hq1",
            "  · exact h2 p hp q hq2",
            "",
            "theorem w2bRectListPairwiseDisj_append (xs ys : List (Nat × Nat))",
            "    (hx : w2bRectListPairwiseDisj xs = true)",
            "    (hy : w2bRectListPairwiseDisj ys = true)",
            "    (hxy : w2bRectListCrossDisj xs ys = true) :",
            "    w2bRectListPairwiseDisj (xs ++ ys) = true := by",
            "  induction xs with",
            "  | nil => exact hy",
            "  | cons p rest ih =>",
            "    rcases p with ⟨a, b⟩",
            "    simp only [List.cons_append, w2bRectListPairwiseDisj, Bool.and_eq_true, List.all_append] at hx hxy ⊢",
            "    simp only [w2bRectListCrossDisj, List.all_cons, Bool.and_eq_true] at hxy",
            "    exact ⟨⟨hx.1, hxy.1⟩, ih hx.2 hxy.2⟩",
            "",
            "theorem w2bOutRects_disj : w2bRectListPairwiseDisj w2bOutRects = true := by decide",
            "theorem w2bInNotX1Rects_disj : w2bRectListPairwiseDisj w2bInNotX1Rects = true := by decide",
            "theorem w2bInX1Rects_disj : w2bRectListPairwiseDisj w2bInX1Rects = true := by decide",
            "",
            "private theorem w2bInSplit_cross_00 : w2bRectListCrossDisj (w2bInNotX1Rects.take 7) (w2bInX1Rects.take 27) = true := by decide",
            "private theorem w2bInSplit_cross_01 : w2bRectListCrossDisj (w2bInNotX1Rects.take 7) (w2bInX1Rects.drop 27) = true := by decide",
            "private theorem w2bInSplit_cross_10 : w2bRectListCrossDisj (w2bInNotX1Rects.drop 7) (w2bInX1Rects.take 27) = true := by decide",
            "private theorem w2bInSplit_cross_11 : w2bRectListCrossDisj (w2bInNotX1Rects.drop 7) (w2bInX1Rects.drop 27) = true := by decide",
            "",
            "theorem w2bInSplit_cross_disj : w2bRectListCrossDisj w2bInNotX1Rects w2bInX1Rects = true := by",
            "  rw [← List.take_append_drop 7 w2bInNotX1Rects, ← List.take_append_drop 27 w2bInX1Rects]",
            "  exact w2bRectListCrossDisj_append_left _ _ _",
            "    (w2bRectListCrossDisj_append_right _ _ _ w2bInSplit_cross_00 w2bInSplit_cross_01)",
            "    (w2bRectListCrossDisj_append_right _ _ _ w2bInSplit_cross_10 w2bInSplit_cross_11)",
            "",
            "theorem w2bInRects_disj : w2bRectListPairwiseDisj w2bInRects = true :=",
            "  w2bRectListPairwiseDisj_append w2bInNotX1Rects w2bInX1Rects w2bInNotX1Rects_disj w2bInX1Rects_disj w2bInSplit_cross_disj",
            "",
            "private theorem w2bOutIn_cross_0n : w2bRectListCrossDisj (w2bOutRects.take 7) w2bInNotX1Rects = true := by decide",
            "private theorem w2bOutIn_cross_1n : w2bRectListCrossDisj ((w2bOutRects.drop 7).take 6) w2bInNotX1Rects = true := by decide",
            "private theorem w2bOutIn_cross_2n : w2bRectListCrossDisj (w2bOutRects.drop 13) w2bInNotX1Rects = true := by decide",
            "private theorem w2bOutIn_cross_0x0 : w2bRectListCrossDisj (w2bOutRects.take 7) (w2bInX1Rects.take 27) = true := by decide",
            "private theorem w2bOutIn_cross_0x1 : w2bRectListCrossDisj (w2bOutRects.take 7) (w2bInX1Rects.drop 27) = true := by decide",
            "private theorem w2bOutIn_cross_1x0 : w2bRectListCrossDisj ((w2bOutRects.drop 7).take 6) (w2bInX1Rects.take 27) = true := by decide",
            "private theorem w2bOutIn_cross_1x1 : w2bRectListCrossDisj ((w2bOutRects.drop 7).take 6) (w2bInX1Rects.drop 27) = true := by decide",
            "private theorem w2bOutIn_cross_2x0 : w2bRectListCrossDisj (w2bOutRects.drop 13) (w2bInX1Rects.take 27) = true := by decide",
            "private theorem w2bOutIn_cross_2x1 : w2bRectListCrossDisj (w2bOutRects.drop 13) (w2bInX1Rects.drop 27) = true := by decide",
            "",
            "theorem w2bOutIn_cross_disj : w2bRectListCrossDisj w2bOutRects w2bInRects = true := by",
            "  have hsplit : w2bOutRects = w2bOutRects.take 7 ++ ((w2bOutRects.drop 7).take 6 ++ w2bOutRects.drop 13) := by decide",
            "  have hn : w2bRectListCrossDisj w2bOutRects w2bInNotX1Rects = true := by",
            "    rw [hsplit]",
            "    exact w2bRectListCrossDisj_append_left _ _ _ w2bOutIn_cross_0n",
            "      (w2bRectListCrossDisj_append_left _ _ _ w2bOutIn_cross_1n w2bOutIn_cross_2n)",
            "  have hx : w2bRectListCrossDisj w2bOutRects w2bInX1Rects = true := by",
            "    rw [hsplit, ← List.take_append_drop 27 w2bInX1Rects]",
            "    exact w2bRectListCrossDisj_append_left _ _ _",
            "      (w2bRectListCrossDisj_append_right _ _ _ w2bOutIn_cross_0x0 w2bOutIn_cross_0x1)",
            "      (w2bRectListCrossDisj_append_left _ _ _",
            "        (w2bRectListCrossDisj_append_right _ _ _ w2bOutIn_cross_1x0 w2bOutIn_cross_1x1)",
            "        (w2bRectListCrossDisj_append_right _ _ _ w2bOutIn_cross_2x0 w2bOutIn_cross_2x1))",
            "  exact w2bRectListCrossDisj_append_right w2bOutRects w2bInNotX1Rects w2bInX1Rects hn hx",
            "",
            "theorem w2bOutRects_card_sum : (w2bOutRects.map (fun (a, b) => (w2bRectAt a).card * (w2bRectAt b).card)).sum = 27488 := by decide",
            "theorem w2bInNotX1Rects_card_sum : (w2bInNotX1Rects.map (fun (a, b) => (w2bRectAt a).card * (w2bRectAt b).card)).sum = 104785 := by decide",
            "theorem w2bInX1Rects_card_sum : (w2bInX1Rects.map (fun (a, b) => (w2bRectAt a).card * (w2bRectAt b).card)).sum = 2480 := by decide",
            "theorem w2bInRects_card_sum : (w2bInRects.map (fun (a, b) => (w2bRectAt a).card * (w2bRectAt b).card)).sum = 107265 := by",
            "  rw [w2bInRects, List.map_append, List.sum_append, w2bInNotX1Rects_card_sum, w2bInX1Rects_card_sum]",
            "",
            "def w2bOutRectPairAvoids (a b : Nat) : Bool :=",
            "  (!trieAny (fun w => tX05.inClosedNbr w) (w2bRectAt a) || !trieAny (fun w => tX05.inClosedNbr w) (w2bRectAt b)) &&",
            "  (!trieAny (fun w => tX15.inClosedNbr w) (w2bRectAt a) || !trieAny (fun w => tX15.inClosedNbr w) (w2bRectAt b))",
            "",
            "theorem w2bOutRects_avoid_R10N : w2bOutRects.all (fun (a, b) => w2bOutRectPairAvoids a b) = true := by decide",
            "",
            "def w2bInNotX1PairAvoids (a b : Nat) : Bool :=",
            "  (!trieAny (fun w => tX05.inClosedNbr w) (w2bRectAt a) || !trieAny (fun w => tX15.inClosedNbr w) (w2bRectAt b)) &&",
            "  (!trieAny (fun w => tX15.inClosedNbr w) (w2bRectAt a) || !trieAny (fun w => tX05.inClosedNbr w) (w2bRectAt b))",
            "",
            "theorem w2bInNotX1Rects_avoid_X1 : w2bInNotX1Rects.all (fun (a, b) => w2bInNotX1PairAvoids a b) = true := by decide",
            "",
            "/-! ## Section 2: `w2bMTrie`, Memoized `T5_w2b_keyTrie`, and `dist10_16_hist_w2b` -/",
            "",
            f"def w2bMTrie : MTrie7 5 := {build_mtrie_expr(w2b_word_masks, 5)}",
            "",
        ]
    )

    for c_idx, lo in enumerate([0, 38, 76, 114]):
        idx_expr = "k.val" if lo == 0 else f"{lo} + k.val"
        lines.append(
            f"private theorem w2bMTrie_ok_{c_idx} : ((List.finRange 38).all fun k => w2bMTrie.hasBitExact ({idx_expr}) (w2bRectAt ({idx_expr}))) = true := by decide"
        )
    lines.extend(
        [
            "",
            "theorem w2bMTrie_testBit (i : Fin 152) (w : StrongPowV (ZMod 7) 5) :",
            "    (w2bMTrie.inClosedNbrMask w).testBit i.val = (w2bRectAt i.val).inClosedNbr w := by",
            "  have hok : w2bMTrie.hasBitExact i.val (w2bRectAt i.val) = true := by",
            "    by_cases h0 : i.val < 38",
            "    · exact List.all_eq_true.mp w2bMTrie_ok_0 ⟨i.val, h0⟩ (List.mem_finRange _)",
            "    · by_cases h1 : i.val < 76",
            "      · simpa [show 38 + (i.val - 38) = i.val by omega] using",
            "          List.all_eq_true.mp w2bMTrie_ok_1 ⟨i.val - 38, by omega⟩ (List.mem_finRange _)",
            "      · by_cases h2 : i.val < 114",
            "        · simpa [show 76 + (i.val - 76) = i.val by omega] using",
            "            List.all_eq_true.mp w2bMTrie_ok_2 ⟨i.val - 76, by omega⟩ (List.mem_finRange _)",
            "        · simpa [show 114 + (i.val - 114) = i.val by omega] using",
            "            List.all_eq_true.mp w2bMTrie_ok_3 ⟨i.val - 114, by have := i.isLt; omega⟩ (List.mem_finRange _)",
            "  exact MTrie7.testBit_inClosedNbrMask w2bMTrie (w2bRectAt i.val) i.val hok w",
            "",
            "def w2bMaskOf (w : StrongPowV (ZMod 7) 5) : Nat := w2bMTrie.inClosedNbrMask w",
            "def w2bKeyOf (w : StrongPowV (ZMod 7) 5) : Nat := sig5Bool w + 4 * w2bMaskOf w",
            "",
            "theorem w2bKeyOf_mod_four (w : StrongPowV (ZMod 7) 5) : w2bKeyOf w % 4 = sig5Bool w := by",
            "  dsimp only [w2bKeyOf]",
            "  have hlt : sig5Bool w < 4 := by dsimp [sig5Bool]; split_ifs <;> omega",
            "  omega",
            "",
            "theorem w2bKeyOf_div_four (w : StrongPowV (ZMod 7) 5) : w2bKeyOf w / 4 = w2bMaskOf w := by",
            "  dsimp only [w2bKeyOf]",
            "  have hlt : sig5Bool w < 4 := by dsimp [sig5Bool]; split_ifs <;> omega",
            "  omega",
            "",
        ]
    )

    key_buckets: list[dict[tuple[int, ...], int]] = [{} for _ in range(7)]
    for w_tup, v in t5_key_vals.items():
        key_buckets[w_tup[0]][w_tup[1:]] = v
    for s_idx in range(7):
        lines.append(f"private def T5_w2b_keySlice{s_idx} : MTrie7 4 := {build_mtrie_expr(key_buckets[s_idx], 4)}")
    lines.append(
        "def T5_w2b_keyTrie : MTrie7 5 := .node " + " ".join(f"T5_w2b_keySlice{i}" for i in range(7))
    )
    lines.append("")
    for s_idx in range(7):
        lines.append(
            f"private theorem T5_w2b_keySlice{s_idx}_ok : T5_w2b_keySlice{s_idx}.allVals (fun r v => v == w2bKeyOf ({s_idx}, r) + 1) = true := by decide"
        )
    lines.extend(
        [
            "",
            "theorem T5_w2b_keyTrie_ok :",
            "    T5_w2b_keyTrie.allVals (fun w v => v == w2bKeyOf w + 1) = true := by",
            "  simp only [T5_w2b_keyTrie, MTrie7.allVals, Bool.and_eq_true]",
            "  exact ⟨⟨⟨⟨⟨⟨T5_w2b_keySlice0_ok, T5_w2b_keySlice1_ok⟩, T5_w2b_keySlice2_ok⟩, T5_w2b_keySlice3_ok⟩,",
            "    T5_w2b_keySlice4_ok⟩, T5_w2b_keySlice5_ok⟩, T5_w2b_keySlice6_ok⟩",
            "",
            "theorem T5_w2b_keyTrie_getVal_eq (w : StrongPowV (ZMod 7) 5)",
            "    (hw : (T5_w2b_keyTrie.getVal w != 0) = true) :",
            "    T5_w2b_keyTrie.getVal w - 1 = w2bKeyOf w := by",
            "  have hne : T5_w2b_keyTrie.getVal w ≠ 0 := by simpa using hw",
            "  have h := MTrie7.getVal_of_allVals T5_w2b_keyTrie_ok w hne",
            "  have heq : T5_w2b_keyTrie.getVal w = w2bKeyOf w + 1 := by simpa using h",
            "  omega",
            "",
            "def histOf_w2b (t : Trie7 5) : List (Nat × Nat) :=",
            "  histTrieSorted (fun w => T5_w2b_keyTrie.getVal w - 1) t",
            "",
            "def dist10_16_row_w2b (kA cA : Nat) (hB : List (Nat × Nat)) : Vec16 :=",
            "  let sA := kA % 4; let mA := kA / 4",
            "  let a0 := (sA >>> 1) &&& 1; let a1 := sA &&& 1",
            "  let ro := reqMask w2bOutRects mA; let ri := reqMask w2bInRects mA",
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
            "def dist10_16_hist_w2b (hA hB : List (Nat × Nat)) : Vec16 :=",
            "  go hA {}",
            "where",
            "  go : List (Nat × Nat) → Vec16 → Vec16",
            "    | [], acc => acc",
            "    | (kA, cA) :: rest, acc => go rest (acc.add (dist10_16_row_w2b kA cA hB))",
            "",
            "private theorem dist10_16_row_w2b_go_acc (cA a0 a1 ro ri : Nat) (xs : List (Nat × Nat)) (acc : Vec16) :",
            "    dist10_16_row_w2b.go cA a0 a1 ro ri xs acc = acc.add (dist10_16_row_w2b.go cA a0 a1 ro ri xs {}) := by",
            "  induction xs generalizing acc with",
            "  | nil => simp [dist10_16_row_w2b.go, vec16_add_zero]",
            "  | cons p xs ih =>",
            "    rcases p with ⟨kB, cB⟩",
            "    simp only [dist10_16_row_w2b.go]",
            "    rw [ih (acc.addAt _ _), ih (Vec16.addAt {} _ _), vec16_addAt_eq_add acc, vec16_add_assoc]",
            "",
            "theorem dist10_16_row_w2b_go_append (cA a0 a1 ro ri : Nat) (xs ys : List (Nat × Nat)) :",
            "    dist10_16_row_w2b.go cA a0 a1 ro ri (xs ++ ys) {} =",
            "      (dist10_16_row_w2b.go cA a0 a1 ro ri xs {}).add (dist10_16_row_w2b.go cA a0 a1 ro ri ys {}) := by",
            "  induction xs with",
            "  | nil => simp [dist10_16_row_w2b.go, vec16_zero_add]",
            "  | cons p xs ih =>",
            "    rcases p with ⟨kB, cB⟩",
            "    simp only [List.cons_append, dist10_16_row_w2b.go]",
            "    rw [dist10_16_row_w2b_go_acc, dist10_16_row_w2b_go_acc _ _ _ _ _ xs, ih, vec16_add_assoc]",
            "",
            "def preRowKey_w2b (kA cA : Nat) : Nat × Nat × Nat × Nat × Nat :=",
            "  let sA := kA % 4; let mA := kA / 4",
            "  (cA, (sA >>> 1) &&& 1, sA &&& 1, reqMask w2bOutRects mA, reqMask w2bInRects mA)",
            "",
            "def preHistA_w2b (hA : List (Nat × Nat)) : List (Nat × Nat × Nat × Nat × Nat) :=",
            "  hA.map (fun (kA, cA) => preRowKey_w2b kA cA)",
            "",
            "def dist10_16_hist_pre_w2b (pA : List (Nat × Nat × Nat × Nat × Nat)) (hB : List (Nat × Nat)) : Vec16 :=",
            "  go pA {}",
            "where",
            "  go : List (Nat × Nat × Nat × Nat × Nat) → Vec16 → Vec16",
            "    | [], acc => acc",
            "    | (cA, a0, a1, ro, ri) :: rest, acc =>",
            "      go rest (acc.add (dist10_16_row_w2b.go cA a0 a1 ro ri hB {}))",
            "",
            "private theorem dist10_16_hist_w2b_go_eq_pre (hA hB : List (Nat × Nat)) (acc : Vec16) :",
            "    dist10_16_hist_w2b.go hB hA acc = dist10_16_hist_pre_w2b.go hB (preHistA_w2b hA) acc := by",
            "  induction hA generalizing acc with",
            "  | nil => rfl",
            "  | cons p hA ih =>",
            "    rcases p with ⟨kA, cA⟩",
            "    simp only [preHistA_w2b, List.map_cons, preRowKey_w2b, dist10_16_hist_w2b.go, dist10_16_hist_pre_w2b.go]",
            "    exact ih _",
            "",
            "theorem dist10_16_hist_w2b_eq_pre (hA hB : List (Nat × Nat)) :",
            "    dist10_16_hist_w2b hA hB = dist10_16_hist_pre_w2b (preHistA_w2b hA) hB :=",
            "  dist10_16_hist_w2b_go_eq_pre hA hB {}",
            "",
            "private theorem dist10_16_hist_pre_w2b_go_acc (pA : List (Nat × Nat × Nat × Nat × Nat)) (hB : List (Nat × Nat)) (acc : Vec16) :",
            "    dist10_16_hist_pre_w2b.go hB pA acc = acc.add (dist10_16_hist_pre_w2b.go hB pA {}) := by",
            "  induction pA generalizing acc with",
            "  | nil => simp [dist10_16_hist_pre_w2b.go, vec16_add_zero]",
            "  | cons p pA ih =>",
            "    rcases p with ⟨cA, a0, a1, ro, ri⟩",
            "    simp only [dist10_16_hist_pre_w2b.go]",
            "    rw [ih (acc.add _), ih (Vec16.add {} _), vec16_zero_add, vec16_add_assoc]",
            "",
            "theorem dist10_16_hist_pre_w2b_append_left (xs ys : List (Nat × Nat × Nat × Nat × Nat)) (hB : List (Nat × Nat)) :",
            "    dist10_16_hist_pre_w2b (xs ++ ys) hB = (dist10_16_hist_pre_w2b xs hB).add (dist10_16_hist_pre_w2b ys hB) := by",
            "  dsimp only [dist10_16_hist_pre_w2b]",
            "  induction xs with",
            "  | nil => simp [dist10_16_hist_pre_w2b.go, vec16_zero_add]",
            "  | cons p xs ih =>",
            "    rcases p with ⟨cA, a0, a1, ro, ri⟩",
            "    simp only [List.cons_append, dist10_16_hist_pre_w2b.go, vec16_zero_add]",
            "    rw [dist10_16_hist_pre_w2b_go_acc, dist10_16_hist_pre_w2b_go_acc xs, ih, vec16_add_assoc]",
            "",
            "theorem dist10_16_hist_pre_w2b_append_right (pA : List (Nat × Nat × Nat × Nat × Nat)) (xs ys : List (Nat × Nat)) :",
            "    dist10_16_hist_pre_w2b pA (xs ++ ys) = (dist10_16_hist_pre_w2b pA xs).add (dist10_16_hist_pre_w2b pA ys) := by",
            "  dsimp only [dist10_16_hist_pre_w2b]",
            "  induction pA with",
            "  | nil => simp [dist10_16_hist_pre_w2b.go, vec16_zero_add]",
            "  | cons p pA ih =>",
            "    rcases p with ⟨cA, a0, a1, ro, ri⟩",
            "    simp only [dist10_16_hist_pre_w2b.go, vec16_zero_add]",
            "    rw [dist10_16_hist_pre_w2b_go_acc, dist10_16_hist_pre_w2b_go_acc pA xs, dist10_16_hist_pre_w2b_go_acc pA ys]",
            "    rw [dist10_16_row_w2b_go_append, ih]",
            "    simp only [vec16_add_assoc]",
            "    congr 1",
            "    rw [← vec16_add_assoc, vec16_add_comm (dist10_16_row_w2b.go cA a0 a1 ro ri ys {}), vec16_add_assoc]",
            "",
        ]
    )

    lines.extend(["/-! ## Section 3: `T₅`-Transformed Sets, Memoized Histograms, and `C₁/C₃/C₄/C₅` Tables -/", ""])

    CHUNK = 16

    def emit_chunk_tree(prefix: str, hist: list[tuple[int, int]]):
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
            L_expr = L[1]
            R_expr = R[1]
            combined_hist = L[2] + R[2]
            return ("node", f"({L_expr} ++ {R_expr})", combined_hist, L, R)

        tree = build_bal(leaves)
        return tree[1], tree

    hist_trees: dict[str, tuple] = {}

    tTB5_verts = [T5_map[u] for u in B5]
    tTB5_slices = [sorted_hist_of([v for v in tTB5_verts if w5[v][0] == j]) for j in range(7)]
    full_tb5 = h_base["tTB5"]
    assert len(full_tb5) == 277
    p1 = full_tb5[70][0]
    p2 = full_tb5[140][0]
    p3 = full_tb5[210][0]
    assert p1 < p2 < p3

    def split4(h: list[tuple[int, int]]):
        return (
            [x for x in h if x[0] < p1],
            [x for x in h if p1 <= x[0] < p2],
            [x for x in h if p2 <= x[0] < p3],
            [x for x in h if p3 <= x[0]],
        )

    tb5_buckets = split4(full_tb5)
    b_trees = []
    for r, br in enumerate(tb5_buckets):
        b_expr, b_tree = emit_chunk_tree(f"h_tTB5_w2b_b{r}", br)
        lines.append(f"private def h_tTB5_w2b_b{r} : List (Nat × Nat) := {b_expr}")
        if b_tree[0] == "leaf":
            b_trees.append(("leaf", f"h_tTB5_w2b_b{r}", br))
        else:
            b_trees.append(("node", f"h_tTB5_w2b_b{r}", br, b_tree[3], b_tree[4]))

    tb5_tree = (
        "node",
        "h_tTB5_w2b",
        full_tb5,
        b_trees[0],
        ("node", "(h_tTB5_w2b_b1 ++ (h_tTB5_w2b_b2 ++ h_tTB5_w2b_b3))", tb5_buckets[1] + tb5_buckets[2] + tb5_buckets[3],
         b_trees[1],
         ("node", "(h_tTB5_w2b_b2 ++ h_tTB5_w2b_b3)", tb5_buckets[2] + tb5_buckets[3], b_trees[2], b_trees[3])),
    )
    hist_trees["h_tTB5_w2b"] = tb5_tree

    lines.append("theorem tTB5_key_cov : trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) tTB5 = true := by decide")
    lines.append("def h_tTB5_w2b : List (Nat × Nat) := h_tTB5_w2b_b0 ++ (h_tTB5_w2b_b1 ++ (h_tTB5_w2b_b2 ++ h_tTB5_w2b_b3))")

    for j in range(7):
        pat = " ".join("c" if k == j else "_" for k in range(7))
        lines.append(f"private def tTB5_s{j} : Trie7 4 := match tTB5 with | .empty => .empty | .node {pat} => c")
        s_buckets = split4(tTB5_slices[j])
        for r, sb in enumerate(s_buckets):
            lines.append(f"private def tTB5_s{j}_b{r} : List (Nat × Nat) := {fmt_hist(sb)}")
        lines.append(
            f"private theorem tTB5_s{j}_hist_eq : histTrieSorted (fun r => T5_w2b_keyTrie.getVal ({j}, r) - 1) tTB5_s{j} = tTB5_s{j}_b0 ++ (tTB5_s{j}_b1 ++ (tTB5_s{j}_b2 ++ tTB5_s{j}_b3)) := by decide"
        )

    lines.append(f"private theorem tb5_hp12 : {p1} ≤ {p2} := by decide")
    lines.append(f"private theorem tb5_hp23 : {p2} ≤ {p3} := by decide")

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
        lines.append(f"private theorem tTB5_final_b{r}_eq : {cur_names[r]} = h_tTB5_w2b_b{r} := by decide")

    lines.extend(
        [
            "theorem h_tTB5_w2b_eq : histOf_w2b tTB5 = h_tTB5_w2b := by",
            "  change histTrieSorted (fun w => T5_w2b_keyTrie.getVal w - 1)",
            "      (.node tTB5_s0 tTB5_s1 tTB5_s2 tTB5_s3 tTB5_s4 tTB5_s5 tTB5_s6) = h_tTB5_w2b",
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
        lines.append(f"theorem {name}_key_cov : trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) {name} = true := by decide")
        expr, tree = emit_chunk_tree(f"h_{name}_w2b", h_base[name])
        lines.append(f"def h_{name}_w2b : List (Nat × Nat) := {expr}")
        if tree[0] == "leaf":
            hist_trees[f"h_{name}_w2b"] = ("leaf", f"h_{name}_w2b", h_base[name])
        else:
            hist_trees[f"h_{name}_w2b"] = ("node", f"h_{name}_w2b", h_base[name], tree[3], tree[4])
        lines.append(f"theorem h_{name}_w2b_eq : histOf_w2b {name} = h_{name}_w2b := by decide")
    lines.append("")

    for i, vs in enumerate(t5_rect_lists):
        words = sorted(w5[u] for u in vs)
        lines.append(f"def t5w2bRect{i} : Trie7 5 := {build_trie_expr(words, 5)}")
        lines.append(f"theorem t5w2bRect{i}_card_eq : t5w2bRect{i}.card = (w2bRectAt {i}).card := by decide")
        lines.append(f"theorem t5w2bRect{i}_map_ok : trieAll (fun w => t5w2bRect{i}.memBool (T5_fn w)) (w2bRectAt {i}) = true := by decide")
        lines.append(f"theorem t5w2bRect{i}_key_cov : trieAll (fun w => T5_w2b_keyTrie.getVal w != 0) t5w2bRect{i} = true := by decide")
        expr, tree = emit_chunk_tree(f"h_t5w2bRect{i}", h_t5rects[i])
        lines.append(f"def h_t5w2bRect{i} : List (Nat × Nat) := {expr}")
        if tree[0] == "leaf":
            hist_trees[f"h_t5w2bRect{i}"] = ("leaf", f"h_t5w2bRect{i}", h_t5rects[i])
        else:
            hist_trees[f"h_t5w2bRect{i}"] = ("node", f"h_t5w2bRect{i}", h_t5rects[i], tree[3], tree[4])
        lines.append(f"theorem h_t5w2bRect{i}_eq : histOf_w2b t5w2bRect{i} = h_t5w2bRect{i} := by decide")

    lines.extend(["", "def t5w2bRectAt (i : Nat) : Trie7 5 :=", "  match i / 16 with"])
    for q in range(10):
        lines.append(f"  | {q} => match i % 16 with")
        for r in range(16):
            idx = q * 16 + r
            if idx < 152:
                if r == 15 or idx == 151:
                    lines.append(f"    | _ => t5w2bRect{idx}")
                else:
                    lines.append(f"    | {r} => t5w2bRect{idx}")
            if idx == 151:
                break
        if q == 9:
            break
    lines.append("  | _ => .empty")
    lines.append("")

    for i in range(152):
        lines.append(f"theorem h_t5w2bRect{i}_def : t5w2bRectAt {i} = t5w2bRect{i} := rfl")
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
            lines.append(f"private theorem {pname}_eq : preHistA_w2b {cname} = {pname} := by decide")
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
                f"private theorem {tname} : preHistA_w2b {treeA[1]} = {pexpr} := by "
                f"dsimp only [preHistA_w2b]; rw [List.map_append]; exact congrArg₂ (· ++ ·) {pL[3]} {pR[3]}"
            )
        else:
            lines.append(
                f"private theorem {tname} : preHistA_w2b {treeA[1]} = {pexpr} := by "
                f"change preHistA_w2b ({treeA[3][1]} ++ {treeA[4][1]}) = {pexpr}; "
                f"dsimp only [preHistA_w2b]; rw [List.map_append]; exact congrArg₂ (· ++ ·) {pL[3]} {pR[3]}"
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
            lines.append(f"private theorem {tname} : dist10_16_hist_pre_w2b {pA[1]} {treeB[1]} = {vname} := by decide")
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
                f"private theorem {tname} : dist10_16_hist_pre_w2b {pA[1]} {treeB[1]} = {vname} := by "
                f"rw [dist10_16_hist_pre_w2b_append_left, {tL}, {tR}]; decide"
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
                f"private theorem {tname} : dist10_16_hist_pre_w2b {pA[1]} {treeB[1]} = {vname} := by "
                f"rw [dist10_16_hist_pre_w2b_append_right, {tL}, {tR}]; decide"
            )
        else:
            lines.append(
                f"private theorem {tname} : dist10_16_hist_pre_w2b {pA[1]} {treeB[1]} = {vname} := by "
                f"change dist10_16_hist_pre_w2b {pA[1]} ({treeB[3][1]} ++ {treeB[4][1]}) = {vname}; "
                f"rw [dist10_16_hist_pre_w2b_append_right, {tL}, {tR}]; decide"
            )
        dist_pre_cache[ckey] = (tname, vname, vec)
        return tname, vname, vec

    def prove_dist10_16(treeA: tuple, treeB: tuple, target_vec_name: str | None = None, public_thm: str | None = None) -> tuple[str, list[int]]:
        pA = ensure_pre_tree(treeA)
        tpre, vname, vec = prove_dist10_16_pre(pA, treeB)
        if public_thm is not None and target_vec_name is not None:
            lines.append(
                f"theorem {public_thm} : dist10_16_hist_w2b {treeA[1]} {treeB[1]} = {target_vec_name} := by "
                f"rw [dist10_16_hist_w2b_eq_pre, {pA[3]}, {tpre}]; rfl"
            )
            return target_vec_name, vec
        nonlocal dist_cache_counter
        dist_cache_counter += 1
        tfull = f"dist_w2b_full_{dist_cache_counter}"
        lines.append(
            f"private theorem {tfull} : dist10_16_hist_w2b {treeA[1]} {treeB[1]} = {vname} := by "
            f"rw [dist10_16_hist_w2b_eq_pre, {pA[3]}, {tpre}]"
        )
        return tfull, vec

    for idx, ((a, b), vec) in enumerate(zip(out_rects, v_out)):
        lines.append(f"def v_w2b_out_{idx} : Vec16 := {fmt_vec16(vec)}")
        prove_dist10_16(hist_trees[f"h_t5w2bRect{a}"], hist_trees[f"h_t5w2bRect{b}"], f"v_w2b_out_{idx}", f"v_w2b_out_{idx}_eq")

    for idx, ((a, b), vec) in enumerate(zip(in_rects, v_in)):
        lines.append(f"def v_w2b_in_{idx} : Vec16 := {fmt_vec16(vec)}")
        prove_dist10_16(hist_trees[f"h_t5w2bRect{a}"], hist_trees[f"h_t5w2bRect{b}"], f"v_w2b_in_{idx}", f"v_w2b_in_{idx}_eq")

    def fold_add(names: list[str]) -> str:
        s = names[-1]
        for n in reversed(names[:-1]):
            s = f"({n}.add {s})"
        return s

    out_fold = fold_add([f"v_w2b_out_{i}" for i in range(len(out_rects))])
    in_fold = fold_add([f"v_w2b_in_{i}" for i in range(len(in_rects))])

    def emit_d16_sum(thm_name: str, val_name: str, val: list[int], pairs_list: list[tuple[str, str]]) -> None:
        lines.append(f"def {val_name} : Vec16 := {fmt_vec16(val)}")
        thms = []
        for a, b in pairs_list:
            tname, _ = prove_dist10_16(hist_trees[a], hist_trees[b])
            thms.append(tname)
        lhs = fold_add([f"(dist10_16_hist_w2b {a} {b})" for a, b in pairs_list])
        rws = ", ".join(thms)
        lines.append(f"theorem {thm_name} : {lhs} = {val_name} := by rw [{rws}]; decide")

    lines.extend(
        [
            f"def d16_w2b_TJout_val : Vec16 := {fmt_vec16(d16_TJout)}",
            f"theorem d16_w2b_TJout_val_eq : {out_fold} = d16_w2b_TJout_val := by decide",
            f"def d16_w2b_TJin_val : Vec16 := {fmt_vec16(d16_TJin)}",
            f"theorem d16_w2b_TJin_val_eq : {in_fold} = d16_w2b_TJin_val := by decide",
            "",
        ]
    )
    emit_d16_sum("d16_w2b_TB_val_eq", "d16_w2b_TB_val", d16_TB, [("h_tTB5_w2b", "h_tTB5_w2b"), ("h_tTPH5_w2b", "h_tTXH5_w2b"), ("h_tTPV5_w2b", "h_tTXV5_w2b"), ("h_tTXH5_w2b", "h_tTPV5_w2b"), ("h_tTXV5_w2b", "h_tTPH5_w2b")])
    emit_d16_sum("d16_w2b_TS_val_eq", "d16_w2b_TS_val", d16_TS, [("h_tTS5_w2b", "h_tTX05_w2b"), ("h_tTX05_w2b", "h_tTS5_w2b")])
    emit_d16_sum("d16_w2b_TPH_val_eq", "d16_w2b_TPH_val", d16_TPH, [("h_tTPH5_w2b", "h_tTX05_w2b"), ("h_tTX05_w2b", "h_tTPV5_w2b")])
    emit_d16_sum("d16_w2b_TPV_val_eq", "d16_w2b_TPV_val", d16_TPV, [("h_tTPV5_w2b", "h_tTX05_w2b"), ("h_tTX05_w2b", "h_tTPH5_w2b")])
    emit_d16_sum("d16_w2b_TX0_val_eq", "d16_w2b_TX0_val", d16_TX0, [("h_tTX05_w2b", "h_tTX05_w2b"), ("h_tTX15_w2b", "h_tTX15_w2b")])
    emit_d16_sum("d16_w2b_TXH_val_eq", "d16_w2b_TXH_val", d16_TXH, [("h_tTXH5_w2b", "h_tTX05_w2b"), ("h_tTX05_w2b", "h_tTXV5_w2b")])
    emit_d16_sum("d16_w2b_TXV_val_eq", "d16_w2b_TXV_val", d16_TXV, [("h_tTXV5_w2b", "h_tTX05_w2b"), ("h_tTX05_w2b", "h_tTXH5_w2b")])
    lines.append("")
    lines.extend(
        [
            f"def d15_w2b_TB_val : Vec16 := {fmt_vec16(d15_TB)}",
            "theorem d15_w2b_TB_val_eq : (lift15 d16_w2b_TB_val d5_TB5_val).add ((lift15 d16_w2b_TPH_val d5_TXH5_val).add ((lift15 d16_w2b_TPV_val d5_TXV5_val).add ((lift15 d16_w2b_TXH_val d5_TPV5_val).add (lift15 d16_w2b_TXV_val d5_TPH5_val)))) = d15_w2b_TB_val := by decide",
            f"def d15_w2b_TS_val : Vec16 := {fmt_vec16(d15_TS)}",
            "theorem d15_w2b_TS_val_eq : (lift15 d16_w2b_TS_val d5_TX05_val).add (lift15 d16_w2b_TX0_val d5_TS5_val) = d15_w2b_TS_val := by decide",
            f"def d15_w2b_TPH_val : Vec16 := {fmt_vec16(d15_TPH)}",
            "theorem d15_w2b_TPH_val_eq : (lift15 d16_w2b_TPH_val d5_TX05_val).add (lift15 d16_w2b_TX0_val d5_TPV5_val) = d15_w2b_TPH_val := by decide",
            f"def d15_w2b_TPV_val : Vec16 := {fmt_vec16(d15_TPV)}",
            "theorem d15_w2b_TPV_val_eq : (lift15 d16_w2b_TPV_val d5_TX05_val).add (lift15 d16_w2b_TX0_val d5_TPH5_val) = d15_w2b_TPV_val := by decide",
            f"def d15_w2b_TX0_val : Vec16 := {fmt_vec16(d15_TX0)}",
            "theorem d15_w2b_TX0_val_eq : (lift15 d16_w2b_TX0_val d5_TX05_val).add (lift15 d16_w2b_TJout_val d5_TX15_val) = d15_w2b_TX0_val := by decide",
            f"def d15_w2b_TXH_val : Vec16 := {fmt_vec16(d15_TXH)}",
            "theorem d15_w2b_TXH_val_eq : (lift15 d16_w2b_TXH_val d5_TX05_val).add (lift15 d16_w2b_TJin_val d5_TXV5_val) = d15_w2b_TXH_val := by decide",
            f"def d15_w2b_TXV_val : Vec16 := {fmt_vec16(d15_TXV)}",
            "theorem d15_w2b_TXV_val_eq : (lift15 d16_w2b_TXV_val d5_TX05_val).add (lift15 d16_w2b_TJin_val d5_TXH5_val) = d15_w2b_TXV_val := by decide",
            "",
        ]
    )

    for i, c4v in enumerate(c4_vals):
        lines.append(f"def c4_w2b_{i}_val : Nat := {c4v}")
    lines.extend(
        [
            "theorem c4_w2b_0_val_eq : countAvoid30 d15_w2b_TB_val d15_w2b_TB_val = c4_w2b_0_val := by decide",
            "theorem c4_w2b_1_val_eq : countAvoid30 d15_w2b_TS_val d15_w2b_TX0_val = c4_w2b_1_val := by decide",
            "theorem c4_w2b_2_val_eq : countAvoid30 d15_w2b_TPH_val d15_w2b_TXH_val = c4_w2b_2_val := by decide",
            "theorem c4_w2b_3_val_eq : countAvoid30 d15_w2b_TPV_val d15_w2b_TXV_val = c4_w2b_3_val := by decide",
            "theorem c4_w2b_4_val_eq : countAvoid30 d15_w2b_TX0_val d15_w2b_TS_val = c4_w2b_4_val := by decide",
            "theorem c4_w2b_5_val_eq : countAvoid30 d15_w2b_TXH_val d15_w2b_TPV_val = c4_w2b_5_val := by decide",
            "theorem c4_w2b_6_val_eq : countAvoid30 d15_w2b_TXV_val d15_w2b_TPH_val = c4_w2b_6_val := by decide",
            "theorem c4_w2b_exact_val_eq : c4_w2b_0_val + c4_w2b_1_val + c4_w2b_2_val + c4_w2b_3_val + c4_w2b_4_val + c4_w2b_5_val + c4_w2b_6_val = 842153256554016 := rfl",
            "",
            f"def d30_w2b_TB_val : Vec16 := {fmt_vec16(d30_TB)}",
            "theorem d30_w2b_TB_val_eq : (conv4 d15_w2b_TB_val d15_w2b_TB_val).add ((conv4 d15_w2b_TPH_val d15_w2b_TXH_val).add ((conv4 d15_w2b_TPV_val d15_w2b_TXV_val).add ((conv4 d15_w2b_TXH_val d15_w2b_TPV_val).add (conv4 d15_w2b_TXV_val d15_w2b_TPH_val)))) = d30_w2b_TB_val := by decide",
            f"def d30_w2b_TS_val : Vec16 := {fmt_vec16(d30_TS)}",
            "theorem d30_w2b_TS_val_eq : (conv4 d15_w2b_TS_val d15_w2b_TX0_val).add (conv4 d15_w2b_TX0_val d15_w2b_TS_val) = d30_w2b_TS_val := by decide",
            f"def d30_w2b_TPH_val : Vec16 := {fmt_vec16(d30_TPH)}",
            "theorem d30_w2b_TPH_val_eq : (conv4 d15_w2b_TPH_val d15_w2b_TX0_val).add (conv4 d15_w2b_TX0_val d15_w2b_TPV_val) = d30_w2b_TPH_val := by decide",
            f"def d30_w2b_TPV_val : Vec16 := {fmt_vec16(d30_TPV)}",
            "theorem d30_w2b_TPV_val_eq : (conv4 d15_w2b_TPV_val d15_w2b_TX0_val).add (conv4 d15_w2b_TX0_val d15_w2b_TPH_val) = d30_w2b_TPV_val := by decide",
            f"def d30_w2b_TX0_val : Vec16 := {fmt_vec16(d30_TX0)}",
            "theorem d30_w2b_TX0_val_eq : (conv4 d15_w2b_TX0_val d15_w2b_TX0_val).add (conv4 (d15_w2b_TXH_val.add d15_w2b_TXV_val) (d15_w2b_TXH_val.add d15_w2b_TXV_val)) = d30_w2b_TX0_val := by decide",
            f"def d30_w2b_TXH_val : Vec16 := {fmt_vec16(d30_TXH)}",
            "theorem d30_w2b_TXH_val_eq : (conv4 d15_w2b_TXH_val d15_w2b_TX0_val).add (conv4 d15_w2b_TX0_val d15_w2b_TXV_val) = d30_w2b_TXH_val := by decide",
            f"def d30_w2b_TXV_val : Vec16 := {fmt_vec16(d30_TXV)}",
            "theorem d30_w2b_TXV_val_eq : (conv4 d15_w2b_TXV_val d15_w2b_TX0_val).add (conv4 d15_w2b_TX0_val d15_w2b_TXH_val) = d30_w2b_TXV_val := by decide",
            "",
        ]
    )

    for i, c5v in enumerate(c5_vals):
        lines.append(f"def c5_w2b_{i}_val : Nat := {c5v}")
    lines.extend(
        [
            "theorem c5_w2b_0_val_eq : countAvoid45 d30_w2b_TB_val d15_w2b_TB_val = c5_w2b_0_val := by decide",
            "theorem c5_w2b_1_val_eq : countAvoid45 d30_w2b_TS_val d15_w2b_TX0_val = c5_w2b_1_val := by decide",
            "theorem c5_w2b_2_val_eq : countAvoid45 d30_w2b_TPH_val d15_w2b_TXH_val = c5_w2b_2_val := by decide",
            "theorem c5_w2b_3_val_eq : countAvoid45 d30_w2b_TPV_val d15_w2b_TXV_val = c5_w2b_3_val := by decide",
            "theorem c5_w2b_4_val_eq : countAvoid45 d30_w2b_TX0_val d15_w2b_TS_val = c5_w2b_4_val := by decide",
            "theorem c5_w2b_5_val_eq : countAvoid45 d30_w2b_TXH_val d15_w2b_TPV_val = c5_w2b_5_val := by decide",
            "theorem c5_w2b_6_val_eq : countAvoid45 d30_w2b_TXV_val d15_w2b_TPH_val = c5_w2b_6_val := by decide",
            "theorem c5_w2b_exact_val_eq : c5_w2b_0_val + c5_w2b_1_val + c5_w2b_2_val + c5_w2b_3_val + c5_w2b_4_val + c5_w2b_5_val + c5_w2b_6_val = 44533437908687626600716 := rfl",
            "",
            "end ShannonC7.W2BJ10Data",
            "",
        ]
    )

    out_path.write_text("\n".join(lines), encoding="utf-8")


def generate_w2b_j15_data(bundle_cert_path: Path, w2b_cert_path: Path, out_path: Path) -> None:
    cert = json.loads(bundle_cert_path.read_text(encoding="utf-8"))
    jcert = json.loads(w2b_cert_path.read_text(encoding="utf-8"))

    env = build_5d_env(cert)
    w5 = env["w5"]
    adj5 = env["adj5"]
    B5, R5, PH5, PV5 = env["B5"], env["R5"], env["PH5"], env["PV5"]
    X5 = env["X5"]
    nX0, nX1 = env["nX0"], env["nX1"]

    ph_list, pv_list = [], []
    for r in R5:
        if r in PH5:
            q = [pv for pv in PV5 if pv in adj5[r]][0]
            ph_list.append(r); pv_list.append(q)
        else:
            q = [ph for ph in PH5 if ph in adj5[r]][0]
            ph_list.append(q); pv_list.append(r)

    A_idx, B_idx, C_idx = [0, 1, 6], [2, 3, 4], [5, 7]
    HA = [ph_list[i] for i in A_idx]
    VA = [pv_list[i] for i in A_idx]
    HB = [ph_list[i] for i in B_idx]
    VB = [pv_list[i] for i in B_idx]
    HC = [ph_list[i] for i in C_idx]
    VC = [pv_list[i] for i in C_idx]

    HAs, VAs = set(HA), set(VA)
    HBs, VBs = set(HB), set(VB)
    HCs, VCs = set(HC), set(VC)

    xbuck: dict[str, list[int]] = {}
    for x in X5:
        sA = (1 if (adj5[x] & HAs) else 0) + (2 if (adj5[x] & VAs) else 0)
        sB = (1 if (adj5[x] & HBs) else 0) + (2 if (adj5[x] & VBs) else 0)
        sC = (1 if (adj5[x] & HCs) else 0) + (2 if (adj5[x] & VCs) else 0)
        xbuck.setdefault(f"X{sA}{sB}{sC}", []).append(x)

    G15_sets = [B5, HA, VA, HB, VB, HC, VC] + [v for _, v in sorted(xbuck.items())]
    assert len(G15_sets) == 15
    assert sum(len(s) for s in G15_sets) == 742

    # Compute SEP15
    sep15 = [[False] * 15 for _ in range(15)]
    for i in range(15):
        si = set(G15_sets[i])
        for j in range(15):
            if i == j:
                continue
            if all(not (adj5[u] & set(G15_sets[j])) for u in si):
                sep15[i][j] = True

    blocks = [tuple(int(x) for x in b) for b in jcert["J15_blocks"]]
    assert len(blocks) == 339
    j15_size = sum(len(G15_sets[a]) * len(G15_sets[b]) * len(G15_sets[c]) for a, b, c in blocks)
    assert j15_size == 49496279

    # T0: (w2, 2 - w4, 2 - w1, w3, w0)
    # T4: (w0, 2 - w2, w4, w1, 2 - w3)
    T0_map = [
        coords_to_idx((w5[i][2], (2 - w5[i][4]) % 7, (2 - w5[i][1]) % 7, w5[i][3], w5[i][0]))
        for i in range(N5)
    ]
    T4_map = [
        coords_to_idx((w5[i][0], (2 - w5[i][2]) % 7, w5[i][4], w5[i][1], (2 - w5[i][3]) % 7))
        for i in range(N5)
    ]

    def sig5_vec(verts: list[int]) -> list[int]:
        v = [0] * 16
        for u in verts:
            s = (2 if nX0[u] else 0) + (1 if nX1[u] else 0)
            v[s] += 1
        return v

    t0_G15 = [[T0_map[u] for u in s] for s in G15_sets]
    t4_G15 = [[T4_map[u] for u in s] for s in G15_sets]
    d0_vecs = [sig5_vec(s) for s in t0_G15]
    d4_vecs = [sig5_vec(s) for s in t4_G15]

    def count_avoid15_3(dA: list[int], dB: list[int], dC: list[int]) -> int:
        tot = 0
        for sa in range(4):
            a0 = (sa >> 1) & 1; a1 = sa & 1
            for sb in range(4):
                b0 = (sb >> 1) & 1; b1 = sb & 1
                u0 = (a0 & b0) | (a1 & b1)
                u1 = (a0 & b1) | (a1 & b0)
                cab = dA[sa] * dB[sb]
                for sc in range(4):
                    c0 = (sc >> 1) & 1; c1 = sc & 1
                    if ((u0 & c0) | (u1 & c1)) == 0:
                        tot += cab * dC[sc]
        return tot

    clean_sum = sum(count_avoid15_3(d0_vecs[a], d4_vecs[b], d4_vecs[c]) for a, b, c in blocks)
    assert clean_sum == 12843088

    lines: list[str] = [
        "import ShannonC7.ParityPeakLower",
        "",
        "/-!",
        "# `J₁₅^{W2B}` Pure-Kernel Data Module (`ShannonC7/W2BJ15Data.lean`)",
        "",
        "Deterministically generated from `w2b_winner_d660_cert.json` (`339` `Γ₁₅³` blocks over",
        "`15` `G15` 5D sets summing to `742` vertices, total size `49,496,279`, clean count `12,843,088`",
        "under `(T₀, T₄, T₄)` against `R15_AX.P .N`).",
        "-/",
        "",
        "namespace ShannonC7.W2BJ15Data",
        "",
        "open ShannonC7 ShannonC7.TandonData",
        "",
        "/-! ## Section 1: `T₀` Automorphism and `T₁₅^{W2B}` (`(T₀, T₄, T₄)`) -/",
        "",
        "def T0_fn : StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5",
        "  | (w0, w1, w2, w3, w4, ()) => (w2, 2 - w4, 2 - w1, w3, w0, PUnit.unit)",
        "",
        "def T0_inv : StrongPowV (ZMod 7) 5 → StrongPowV (ZMod 7) 5",
        "  | (u0, u1, u2, u3, u4, ()) => (u4, 2 - u2, u0, u3, 2 - u1, PUnit.unit)",
        "",
        "private theorem zmod7_two_sub_adj' (a b : ZMod 7) :",
        "    ((2 - a : ZMod 7) = 2 - b ∨ C7.Adj (2 - a) (2 - b)) ↔ (a = b ∨ C7.Adj a b) := by",
        "  revert a b; decide",
        "",
        "def T0_iso : strongPow C7 5 ≃g strongPow C7 5 where",
        "  toFun := T0_fn",
        "  invFun := T0_inv",
        "  left_inv x := by",
        "    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩",
        "    simp [T0_fn, T0_inv]",
        "  right_inv x := by",
        "    rcases x with ⟨w0, w1, w2, w3, w4, ⟨⟩⟩",
        "    simp [T0_fn, T0_inv]",
        "  map_rel_iff' {u v} := by",
        "    have hneq : T0_fn u ≠ T0_fn v ↔ u ≠ v := by",
        "      constructor",
        "      · intro h heq; exact h (congrArg T0_fn heq)",
        "      · intro h heq",
        "        apply h",
        "        have hi := congrArg T0_inv heq",
        "        rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩",
        "        rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩",
        "        simpa [T0_fn, T0_inv] using hi",
        "    have hclose : (T0_fn u = T0_fn v ∨ (strongPow C7 5).Adj (T0_fn u) (T0_fn v)) ↔",
        "        (u = v ∨ (strongPow C7 5).Adj u v) := by",
        "      rw [strongPow5_close_iff, strongPow5_close_iff]",
        "      rcases u with ⟨u0, u1, u2, u3, u4, ⟨⟩⟩",
        "      rcases v with ⟨v0, v1, v2, v3, v4, ⟨⟩⟩",
        "      dsimp only [T0_fn]",
        "      rw [zmod7_two_sub_adj' u4 v4, zmod7_two_sub_adj' u1 v1]",
        "      exact ⟨fun ⟨h2, h4, h1, h3, h0⟩ => ⟨h0, h1, h2, h3, h4⟩,",
        "             fun ⟨h0, h1, h2, h3, h4⟩ => ⟨h2, h4, h1, h3, h0⟩⟩",
        "    have hadj (x y : StrongPowV (ZMod 7) 5) :",
        "        (strongPow C7 5).Adj x y ↔ (x = y ∨ (strongPow C7 5).Adj x y) ∧ x ≠ y :=",
        "      ⟨fun h => ⟨Or.inr h, (strongPow C7 5).ne_of_adj h⟩, fun ⟨h1, h2⟩ => h1.resolve_left h2⟩",
        "    change (strongPow C7 5).Adj (T0_fn u) (T0_fn v) ↔ (strongPow C7 5).Adj u v",
        "    rw [hadj _ _, hadj u v, hclose, hneq]",
        "",
        "def T0_pi_iso : strongPowPi C7 5 ≃g strongPowPi C7 5 :=",
        "  RelIso.trans (strongPowEquivPi C7 5).symm (RelIso.trans T0_iso (strongPowEquivPi C7 5))",
        "",
        "def T10_w2b_pi_iso : strongPowPi C7 10 ≃g strongPowPi C7 10 :=",
        "  RelIso.trans (strongProdIsoAdd C7 5 5).symm",
        "    (RelIso.trans (prodCongr T0_pi_iso T4_pi_iso) (strongProdIsoAdd C7 5 5))",
        "",
        "def T15_w2b_pi_iso : strongPowPi C7 15 ≃g strongPowPi C7 15 :=",
        "  RelIso.trans (strongProdIsoAdd C7 10 5).symm",
        "    (RelIso.trans (prodCongr T10_w2b_pi_iso T4_pi_iso) (strongProdIsoAdd C7 10 5))",
        "",
        "/-! ## Section 2: `15` `G15` 5D Factor Sets and `15 × 15` Separation Table -/",
        "",
    ]

    for i, s in enumerate(G15_sets):
        words = sorted(w5[u] for u in s)
        lines.append(f"def g15_{i} : Trie7 5 := {build_trie_expr(words, 5)}")

    lines.extend(["", "def g15At : Nat → Trie7 5"])
    for i in range(14):
        lines.append(f"  | {i} => g15_{i}")
    lines.append("  | _ => g15_14")
    lines.append("")

    lines.extend([
        "private theorem g15s_indep : ((List.finRange 15).all fun k => (g15At k.val).isIndep) = true := by decide",
        "",
        "theorem g15At_indep (i : Nat) (hi : i < 15) : (g15At i).isIndep = true :=",
        "  List.all_eq_true.mp g15s_indep ⟨i, hi⟩ (List.mem_finRange _)",
        "",
    ])

    # sep15Entry table
    lines.append("def sep15Entry (i j : Nat) : Bool :=")
    lines.append("  match i, j with")
    for i in range(15):
        true_js = [j for j in range(15) if sep15[i][j]]
        if true_js:
            for j in true_js:
                lines.append(f"  | {i}, {j} => true")
    lines.append("  | _, _ => false")
    lines.append("")
    lines.extend([
        "theorem sep15Entry_sound : ∀ i j : Fin 15, sep15Entry i.val j.val = true → (g15At i.val).disjoint (g15At j.val) = true := by decide",
        "",
        "/-! ## Section 3: `339` `Γ₁₅³` Blocks and `J₁₅^{W2B}` (`49,496,279` vertices) -/",
        "",
        "@[irreducible] def blockPi15 (a b c : Nat) : Finset (Fin 15 → ZMod 7) :=",
        "  prodSet (prodSet (piSet5 (g15At a)) (piSet5 (g15At b))) (piSet5 (g15At c))",
        "",
        "theorem blockPi15_def (a b c : Nat) :",
        "    blockPi15 a b c = prodSet (prodSet (piSet5 (g15At a)) (piSet5 (g15At b))) (piSet5 (g15At c)) := by",
        "  unfold blockPi15; rfl",
        "",
        "private theorem piSet5_indep_of_isIndep' {t : Trie7 5} (ht : t.isIndep = true) :",
        "    (strongPowPi C7 5).IsIndepSet (piSet5 t : Set (Fin 5 → ZMod 7)) := by",
        "  rw [piSet5_def]",
        "  exact isIndepSet_map_iso (strongPowEquivPi C7 5) (Trie7.to_indepSet_of_isIndep ht)",
        "",
        "theorem blockPi15_indep {a b c : Nat} (ha : a < 15) (hb : b < 15) (hc : c < 15) :",
        "    (strongPowPi C7 15).IsIndepSet (blockPi15 a b c : Set (Fin 15 → ZMod 7)) := by",
        "  rw [blockPi15_def, prodSet_def]",
        "  refine isIndepSet_map_iso (strongProdIsoAdd C7 10 5) (isIndepSet_strongProd ?_ (piSet5_indep_of_isIndep' (g15At_indep c hc)))",
        "  rw [prodSet_def]",
        "  exact isIndepSet_map_iso (strongProdIsoAdd C7 5 5) (isIndepSet_strongProd (piSet5_indep_of_isIndep' (g15At_indep a ha)) (piSet5_indep_of_isIndep' (g15At_indep b hb)))",
        "",
        "theorem blockPi15_card (a b c : Nat) :",
        "    (blockPi15 a b c).card = (g15At a).card * (g15At b).card * (g15At c).card := by",
        "  rw [blockPi15_def, prodSet_card, prodSet_card, piSet5_card, piSet5_card, piSet5_card]",
        "",
        "def blocksDisj1 (b1 b2 : Nat × Nat × Nat) : Bool :=",
        "  sep15Entry b1.1 b2.1 || sep15Entry b1.2.1 b2.2.1 || sep15Entry b1.2.2 b2.2.2",
        "",
        "theorem blockPi15_sep {b1 b2 : Nat × Nat × Nat}",
        "    (hb1 : b1.1 < 15 ∧ b1.2.1 < 15 ∧ b1.2.2 < 15)",
        "    (hb2 : b2.1 < 15 ∧ b2.2.1 < 15 ∧ b2.2.2 < 15)",
        "    (h : blocksDisj1 b1 b2 = true) :",
        "    Sep (strongPowPi C7 15) (blockPi15 b1.1 b1.2.1 b1.2.2) (blockPi15 b2.1 b2.2.1 b2.2.2) := by",
        "  have hpiSep : ∀ {i j : Nat} (hi : i < 15) (hj : j < 15),",
        "      sep15Entry i j = true → Sep (strongPowPi C7 5) (piSet5 (g15At i)) (piSet5 (g15At j)) := by",
        "    intro i j hi hj hs x hx y hy hc",
        "    have hdisj := sep15Entry_sound ⟨i, hi⟩ ⟨j, hj⟩ hs",
        "    rw [piSet5_def] at hx hy",
        "    rcases Finset.mem_map.mp hx with ⟨x', hx', rfl⟩",
        "    rcases Finset.mem_map.mp hy with ⟨y', hy', rfl⟩",
        "    apply sep_of_trieDisjoint hdisj x' hx' y' hy'",
        "    rcases hc with heq | hadj",
        "    · left; exact (strongPowEquivPi C7 5).injective heq",
        "    · right; exact (strongPowEquivPi C7 5).map_rel_iff.mp hadj",
        "  rw [blockPi15_def, blockPi15_def]",
        "  change Sep (strongPowPi C7 (10 + 5)) _ _",
        "  refine prodSet_sep ?_",
        "  dsimp only [blocksDisj1] at h",
        "  rcases Bool.or_eq_true _ _ |>.mp h with hab | hc",
        "  · left",
        "    change Sep (strongPowPi C7 (5 + 5)) _ _",
        "    refine prodSet_sep ?_",
        "    rcases Bool.or_eq_true _ _ |>.mp hab with ha | hb",
        "    · exact Or.inl (hpiSep hb1.1 hb2.1 ha)",
        "    · exact Or.inr (hpiSep hb1.2.1 hb2.2.1 hb)",
        "  · exact Or.inr (hpiSep hb1.2.2 hb2.2.2 hc)",
        "",
        "def blocksListPairwiseDisj : List (Nat × Nat × Nat) → Bool",
        "  | [] => true",
        "  | b :: rest => rest.all (fun b' => blocksDisj1 b b') && blocksListPairwiseDisj rest",
        "",
        "def blocksListCrossDisj (xs ys : List (Nat × Nat × Nat)) : Bool :=",
        "  xs.all (fun b => ys.all (fun b' => blocksDisj1 b b'))",
        "",
        "theorem blocksListCrossDisj_append_left (xs1 xs2 ys : List (Nat × Nat × Nat))",
        "    (h1 : blocksListCrossDisj xs1 ys = true)",
        "    (h2 : blocksListCrossDisj xs2 ys = true) :",
        "    blocksListCrossDisj (xs1 ++ xs2) ys = true := by",
        "  simp only [blocksListCrossDisj, List.all_append, Bool.and_eq_true]; exact ⟨h1, h2⟩",
        "",
        "theorem blocksListCrossDisj_append_right (xs ys1 ys2 : List (Nat × Nat × Nat))",
        "    (h1 : blocksListCrossDisj xs ys1 = true)",
        "    (h2 : blocksListCrossDisj xs ys2 = true) :",
        "    blocksListCrossDisj xs (ys1 ++ ys2) = true := by",
        "  simp only [blocksListCrossDisj, List.all_eq_true] at h1 h2 ⊢",
        "  intro p hp q hq",
        "  rcases List.mem_append.mp hq with hq1 | hq2",
        "  · exact h1 p hp q hq1",
        "  · exact h2 p hp q hq2",
        "",
        "theorem blocksListPairwiseDisj_append (xs ys : List (Nat × Nat × Nat))",
        "    (hx : blocksListPairwiseDisj xs = true)",
        "    (hy : blocksListPairwiseDisj ys = true)",
        "    (hxy : blocksListCrossDisj xs ys = true) :",
        "    blocksListPairwiseDisj (xs ++ ys) = true := by",
        "  induction xs with",
        "  | nil => exact hy",
        "  | cons b rest ih =>",
        "    simp only [List.cons_append, blocksListPairwiseDisj, Bool.and_eq_true, List.all_append] at hx hxy ⊢",
        "    simp only [blocksListCrossDisj, List.all_cons, Bool.and_eq_true] at hxy",
        "    exact ⟨⟨hx.1, hxy.1⟩, ih hx.2 hxy.2⟩",
        "",
    ])

    def fmt_triples(ts: list[tuple[int, int, int]]) -> str:
        return "[" + ", ".join(f"({a}, {b}, {c})" for a, b, c in ts) + "]"

    b_chunks = [blocks[0:85], blocks[85:170], blocks[170:255], blocks[255:339]]
    for idx, ch in enumerate(b_chunks):
        lines.append(f"def j15Blocks_c{idx} : List (Nat × Nat × Nat) := {fmt_triples(ch)}")
    lines.append("def j15Blocks : List (Nat × Nat × Nat) := j15Blocks_c0 ++ (j15Blocks_c1 ++ (j15Blocks_c2 ++ j15Blocks_c3))")
    lines.append("")
    lines.append("private theorem j15Blocks_bound_0 : ∀ b ∈ j15Blocks_c0, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15 := by decide")
    lines.append("private theorem j15Blocks_bound_1 : ∀ b ∈ j15Blocks_c1, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15 := by decide")
    lines.append("private theorem j15Blocks_bound_2 : ∀ b ∈ j15Blocks_c2, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15 := by decide")
    lines.append("private theorem j15Blocks_bound_3 : ∀ b ∈ j15Blocks_c3, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15 := by decide")
    lines.extend([
        "",
        "theorem j15Blocks_bound : ∀ b ∈ j15Blocks, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15 := by",
        "  intro b hb",
        "  rw [j15Blocks] at hb",
        "  rcases List.mem_append.mp hb with h | h",
        "  · exact j15Blocks_bound_0 b h",
        "  · rcases List.mem_append.mp h with h | h",
        "    · exact j15Blocks_bound_1 b h",
        "    · rcases List.mem_append.mp h with h | h",
        "      · exact j15Blocks_bound_2 b h",
        "      · exact j15Blocks_bound_3 b h",
        "",
    ])
    for i in range(4):
        lines.append(f"private theorem j15_pdisj_{i} : blocksListPairwiseDisj j15Blocks_c{i} = true := by decide")
    for i in range(4):
        for j in range(i + 1, 4):
            lines.append(f"private theorem j15_cdisj_{i}{j} : blocksListCrossDisj j15Blocks_c{i} j15Blocks_c{j} = true := by decide")
    card_chunks = [sum(len(G15_sets[a]) * len(G15_sets[b]) * len(G15_sets[c]) for a, b, c in ch) for ch in b_chunks]
    assert sum(card_chunks) == 49496279
    lines.extend([
        "",
        "theorem j15Blocks_disj : blocksListPairwiseDisj j15Blocks = true := by",
        "  rw [j15Blocks]",
        "  refine blocksListPairwiseDisj_append _ _ j15_pdisj_0",
        "    (blocksListPairwiseDisj_append _ _ j15_pdisj_1",
        "      (blocksListPairwiseDisj_append _ _ j15_pdisj_2 j15_pdisj_3 j15_cdisj_23)",
        "      (blocksListCrossDisj_append_right _ _ _ j15_cdisj_12 j15_cdisj_13))",
        "    (blocksListCrossDisj_append_right _ _ _ j15_cdisj_01",
        "      (blocksListCrossDisj_append_right _ _ _ j15_cdisj_02 j15_cdisj_03))",
        "",
        f"private theorem j15Blocks_card_c0 : (j15Blocks_c0.map (fun b => (g15At b.1).card * (g15At b.2.1).card * (g15At b.2.2).card)).sum = {card_chunks[0]} := by decide",
        f"private theorem j15Blocks_card_c1 : (j15Blocks_c1.map (fun b => (g15At b.1).card * (g15At b.2.1).card * (g15At b.2.2).card)).sum = {card_chunks[1]} := by decide",
        f"private theorem j15Blocks_card_c2 : (j15Blocks_c2.map (fun b => (g15At b.1).card * (g15At b.2.1).card * (g15At b.2.2).card)).sum = {card_chunks[2]} := by decide",
        f"private theorem j15Blocks_card_c3 : (j15Blocks_c3.map (fun b => (g15At b.1).card * (g15At b.2.1).card * (g15At b.2.2).card)).sum = {card_chunks[3]} := by decide",
        "",
        "theorem j15Blocks_card_sum :",
        "    (j15Blocks.map (fun b => (g15At b.1).card * (g15At b.2.1).card * (g15At b.2.2).card)).sum = 49496279 := by",
        "  rw [j15Blocks, List.map_append, List.sum_append, List.map_append, List.sum_append, List.map_append, List.sum_append,",
        "      j15Blocks_card_c0, j15Blocks_card_c1, j15Blocks_card_c2, j15Blocks_card_c3]",
        "",
        "theorem biUnion_blockPi15_indep (l : List (Nat × Nat × Nat))",
        "    (hdisj : blocksListPairwiseDisj l = true)",
        "    (hb : ∀ b ∈ l, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15) :",
        "    (strongPowPi C7 15).IsIndepSet",
        "      ((l.toFinset.biUnion fun b => blockPi15 b.1 b.2.1 b.2.2) : Set (Fin 15 → ZMod 7)) := by",
        "  induction l with",
        "  | nil => simp",
        "  | cons b rest ih =>",
        "    simp only [blocksListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj",
        "    have hrest := ih hdisj.2 (fun q hq => hb q (by simp [hq]))",
        "    have hba := hb b (by simp)",
        "    have hhead := blockPi15_indep hba.1 hba.2.1 hba.2.2",
        "    rw [List.toFinset_cons, Finset.biUnion_insert]",
        "    refine isIndepSet_union_of_sep hhead hrest ?_",
        "    intro x hx y hy",
        "    rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩",
        "    have hqb := hb q (by simp [List.mem_toFinset.mp hq])",
        "    exact blockPi15_sep hba hqb (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq",
        "",
        "theorem biUnion_blockPi15_card (l : List (Nat × Nat × Nat))",
        "    (hdisj : blocksListPairwiseDisj l = true)",
        "    (hb : ∀ b ∈ l, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15) :",
        "    (l.toFinset.biUnion fun b => blockPi15 b.1 b.2.1 b.2.2).card =",
        "      (l.map fun b => (g15At b.1).card * (g15At b.2.1).card * (g15At b.2.2).card).sum := by",
        "  induction l with",
        "  | nil => simp",
        "  | cons b rest ih =>",
        "    simp only [blocksListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj",
        "    have hba := hb b (by simp)",
        "    have hsep : Sep (strongPowPi C7 15) (blockPi15 b.1 b.2.1 b.2.2)",
        "        (rest.toFinset.biUnion fun q => blockPi15 q.1 q.2.1 q.2.2) := by",
        "      intro x hx y hy",
        "      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩",
        "      have hqb := hb q (by simp [List.mem_toFinset.mp hq])",
        "      exact blockPi15_sep hba hqb (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq",
        "    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.card_union_of_disjoint hsep.disjoint,",
        "        blockPi15_card, ih hdisj.2 (fun q hq => hb q (by simp [hq])), List.map_cons, List.sum_cons]",
        "",
        "@[irreducible] def J15_w2b_raw : Finset (Fin 15 → ZMod 7) :=",
        "  j15Blocks.toFinset.biUnion fun b => blockPi15 b.1 b.2.1 b.2.2",
        "",
        "theorem J15_w2b_raw_def :",
        "    J15_w2b_raw = j15Blocks.toFinset.biUnion fun b => blockPi15 b.1 b.2.1 b.2.2 := by",
        "  unfold J15_w2b_raw; rfl",
        "",
        "theorem J15_w2b_raw_indep : (strongPowPi C7 15).IsIndepSet (J15_w2b_raw : Set (Fin 15 → ZMod 7)) := by",
        "  rw [J15_w2b_raw_def]; exact biUnion_blockPi15_indep j15Blocks j15Blocks_disj j15Blocks_bound",
        "",
        "theorem J15_w2b_raw_card : J15_w2b_raw.card = 49496279 := by",
        "  rw [J15_w2b_raw_def, biUnion_blockPi15_card j15Blocks j15Blocks_disj j15Blocks_bound]",
        "  exact j15Blocks_card_sum",
        "",
        "@[irreducible] def J15_w2b : Finset (Fin 15 → ZMod 7) :=",
        "  J15_w2b_raw.map T15_w2b_pi_iso.toEquiv.toEmbedding",
        "",
        "theorem J15_w2b_def :",
        "    J15_w2b = J15_w2b_raw.map T15_w2b_pi_iso.toEquiv.toEmbedding := by",
        "  unfold J15_w2b; rfl",
        "",
        "theorem J15_w2b_indep : (strongPowPi C7 15).IsIndepSet (J15_w2b : Set (Fin 15 → ZMod 7)) := by",
        "  rw [J15_w2b_def]; exact isIndepSet_map_iso T15_w2b_pi_iso J15_w2b_raw_indep",
        "",
        "theorem J15_w2b_card : J15_w2b.card = 49496279 := by",
        "  rw [J15_w2b_def, Finset.card_map, J15_w2b_raw_card]",
        "",
        "open Classical in",
        "noncomputable def J15_w2b_out : Finset (Fin 15 → ZMod 7) :=",
        "  J15_w2b.filter fun w => ¬inNbr (strongPowPi C7 15) (R15_AX.P .N) w",
        "",
        "open Classical in",
        "@[irreducible] noncomputable def J15_w2b_in : Finset (Fin 15 → ZMod 7) :=",
        "  J15_w2b \\ J15_w2b_out",
        "",
        "open Classical in",
        "theorem J15_w2b_out_indep : (strongPowPi C7 15).IsIndepSet (J15_w2b_out : Set (Fin 15 → ZMod 7)) :=",
        "  isIndepSet_subset J15_w2b_indep (Finset.filter_subset _ _)",
        "",
        "open Classical in",
        "theorem J15_w2b_in_indep : (strongPowPi C7 15).IsIndepSet (J15_w2b_in : Set (Fin 15 → ZMod 7)) := by",
        "  unfold J15_w2b_in",
        "  exact isIndepSet_subset J15_w2b_indep Finset.sdiff_subset",
        "",
        "open Classical in",
        "theorem J15_w2b_out_sep_in : Sep (strongPowPi C7 15) J15_w2b_out J15_w2b_in := by",
        "  unfold J15_w2b_in",
        "  exact fun _ hx _ hy hc => isIndepSet_not_close_of_ne J15_w2b_indep",
        "    (Finset.filter_subset _ _ hx) (Finset.mem_sdiff.mp hy).1",
        "    (fun h => (Finset.mem_sdiff.mp hy).2 (h ▸ hx)) hc",
        "",
        "open Classical in",
        "theorem J15_w2b_out_sep_R15N : Sep (strongPowPi C7 15) J15_w2b_out (R15_AX.P .N) := by",
        "  rw [sep_iff_not_inNbr]; intro w hw; exact (Finset.mem_filter.mp hw).2",
        "",
        "/-! ## Section 4: `T₀`/`T₄`-Transformed `G15` Sets, `sig5` Distributions, and `J15_w2b_out.card = 12843088` -/",
        "",
    ])

    for i, s in enumerate(t0_G15):
        words = sorted(w5[u] for u in s)
        lines.append(f"def t0G15_{i} : Trie7 5 := {build_trie_expr(words, 5)}")
        lines.append(f"theorem t0G15_{i}_card_eq : t0G15_{i}.card = (g15At {i}).card := by decide")
        lines.append(f"theorem t0G15_{i}_map_ok : trieAll (fun w => t0G15_{i}.memBool (T0_fn w)) (g15At {i}) = true := by decide")
    lines.extend(["", "def t0G15At : Nat → Trie7 5"])
    for i in range(14):
        lines.append(f"  | {i} => t0G15_{i}")
    lines.append("  | _ => t0G15_14")
    lines.append("")

    for i, s in enumerate(t4_G15):
        words = sorted(w5[u] for u in s)
        lines.append(f"def t4G15_{i} : Trie7 5 := {build_trie_expr(words, 5)}")
        lines.append(f"theorem t4G15_{i}_card_eq : t4G15_{i}.card = (g15At {i}).card := by decide")
        lines.append(f"theorem t4G15_{i}_map_ok : trieAll (fun w => t4G15_{i}.memBool (ParityPeakData.T4_fn w)) (g15At {i}) = true := by decide")
    lines.extend(["", "def t4G15At : Nat → Trie7 5"])
    for i in range(14):
        lines.append(f"  | {i} => t4G15_{i}")
    lines.append("  | _ => t4G15_14")
    lines.append("")

    lines.extend([
        "theorem piSet5_map_T0 {t tT : Trie7 5}",
        "    (hmap : trieAll (fun w => tT.memBool (T0_fn w)) t = true)",
        "    (hcard : tT.card = t.card) :",
        "    (piSet5 t).map T0_pi_iso.toEquiv.toEmbedding = piSet5 tT := by",
        "  have hsub : t.toFinset.map T0_iso.toEquiv.toEmbedding ⊆ tT.toFinset := by",
        "    intro y hy",
        "    rcases Finset.mem_map.mp hy with ⟨x, hx, rfl⟩",
        "    exact Trie7.mem_toFinset_iff_memBool.mpr ((trieAll_eq_true _ t).mp hmap x hx)",
        "  have heq : t.toFinset.map T0_iso.toEquiv.toEmbedding = tT.toFinset := by",
        "    apply Finset.eq_of_subset_of_card_le hsub",
        "    rw [Finset.card_map, Trie7.toFinset_card, Trie7.toFinset_card, hcard]",
        "  rw [piSet5_def, piSet5_def, ← heq, Finset.map_map, Finset.map_map]",
        "  ext y",
        "  simp only [Finset.mem_map, Function.Embedding.trans_apply, Equiv.coe_toEmbedding, T0_pi_iso]",
        "  rfl",
        "",
        "theorem piSet5_map_T4 {t tT : Trie7 5}",
        "    (hmap : trieAll (fun w => tT.memBool (ParityPeakData.T4_fn w)) t = true)",
        "    (hcard : tT.card = t.card) :",
        "    (piSet5 t).map T4_pi_iso.toEquiv.toEmbedding = piSet5 tT := by",
        "  have hsub : t.toFinset.map T4_iso.toEquiv.toEmbedding ⊆ tT.toFinset := by",
        "    intro y hy",
        "    rcases Finset.mem_map.mp hy with ⟨x, hx, rfl⟩",
        "    exact Trie7.mem_toFinset_iff_memBool.mpr ((trieAll_eq_true _ t).mp hmap x hx)",
        "  have heq : t.toFinset.map T4_iso.toEquiv.toEmbedding = tT.toFinset := by",
        "    apply Finset.eq_of_subset_of_card_le hsub",
        "    rw [Finset.card_map, Trie7.toFinset_card, Trie7.toFinset_card, hcard]",
        "  rw [piSet5_def, piSet5_def, ← heq, Finset.map_map, Finset.map_map]",
        "  ext y",
        "  simp only [Finset.mem_map, Function.Embedding.trans_apply, Equiv.coe_toEmbedding, T4_pi_iso]",
        "  rfl",
        "",
        "theorem piSet5_map_t0G15At (i : Nat) (hi : i < 15) :",
        "    (piSet5 (g15At i)).map T0_pi_iso.toEquiv.toEmbedding = piSet5 (t0G15At i) := by",
        "  rcases i with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | i",
    ])
    for i in range(15):
        lines.append(f"  · simpa [g15At, t0G15At] using piSet5_map_T0 t0G15_{i}_map_ok t0G15_{i}_card_eq")
    lines.extend([
        "  · omega",
        "",
        "theorem piSet5_map_t4G15At (i : Nat) (hi : i < 15) :",
        "    (piSet5 (g15At i)).map T4_pi_iso.toEquiv.toEmbedding = piSet5 (t4G15At i) := by",
        "  rcases i with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | i",
    ])
    for i in range(15):
        lines.append(f"  · simpa [g15At, t4G15At] using piSet5_map_T4 t4G15_{i}_map_ok t4G15_{i}_card_eq")
    lines.extend([
        "  · omega",
        "",
    ])

    for i, dv in enumerate(d0_vecs):
        lines.append(f"def d0_{i} : Vec16 := {fmt_vec16(dv)}")
        lines.append(f"theorem d0_{i}_eq : dist5_3Trie sig5Bool (t0G15At {i}) = d0_{i} := by decide")
    lines.extend(["", "def d0At : Nat → Vec16"])
    for i in range(14):
        lines.append(f"  | {i} => d0_{i}")
    lines.append("  | _ => d0_14")
    lines.append("")

    for i, dv in enumerate(d4_vecs):
        lines.append(f"def d4_{i} : Vec16 := {fmt_vec16(dv)}")
        lines.append(f"theorem d4_{i}_eq : dist5_3Trie sig5Bool (t4G15At {i}) = d4_{i} := by decide")
    lines.extend(["", "def d4At : Nat → Vec16"])
    for i in range(14):
        lines.append(f"  | {i} => d4_{i}")
    lines.append("  | _ => d4_14")
    lines.append("")

    lines.extend([
        "theorem d0At_eq (i : Nat) (hi : i < 15) : dist5_3Trie sig5Bool (t0G15At i) = d0At i := by",
        "  rcases i with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | i",
    ])
    for i in range(15):
        lines.append(f"  · exact d0_{i}_eq")
    lines.extend([
        "  · omega",
        "",
        "theorem d4At_eq (i : Nat) (hi : i < 15) : dist5_3Trie sig5Bool (t4G15At i) = d4At i := by",
        "  rcases i with _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | _ | i",
    ])
    for i in range(15):
        lines.append(f"  · exact d4_{i}_eq")
    lines.extend([
        "  · omega",
        "",
        "def avoid15Bit (sa sb sc : Nat) : Nat :=",
        "  let a0 := (sa >>> 1) &&& 1; let a1 := sa &&& 1",
        "  let b0 := (sb >>> 1) &&& 1; let b1 := sb &&& 1",
        "  let u0 := (a0 &&& b0) ||| (a1 &&& b1)",
        "  let u1 := (a0 &&& b1) ||| (a1 &&& b0)",
        "  let c0 := (sc >>> 1) &&& 1; let c1 := sc &&& 1",
        "  if ((u0 &&& c0) ||| (u1 &&& c1)) == 0 then 1 else 0",
        "",
        "def countAvoid15_3 (dA dB dC : Vec16) : Nat :=",
        "  let a0 := Vec16.get dA 0; let a1 := Vec16.get dA 1; let a2 := Vec16.get dA 2; let a3 := Vec16.get dA 3",
        "  let b0 := Vec16.get dB 0; let b1 := Vec16.get dB 1; let b2 := Vec16.get dB 2; let b3 := Vec16.get dB 3",
        "  let c0 := Vec16.get dC 0; let c1 := Vec16.get dC 1; let c2 := Vec16.get dC 2; let c3 := Vec16.get dC 3",
        "  let u00 := a0 * (b0 + b1 + b2 + b3) + (a1 + a2 + a3) * b0",
        "  let u10 := a2 * b2 + a1 * b1",
        "  let u01 := a2 * b1 + a1 * b2",
        "  let u11 := a3 * (b1 + b2 + b3) + (a1 + a2) * b3",
        "  u00 * (c0 + c1 + c2 + c3) + u10 * (c0 + c1) + u01 * (c0 + c2) + u11 * c0",
        "",
        "private theorem sig5Bool_lt_four (w : StrongPowV (ZMod 7) 5) : sig5Bool w < 4 := by",
        "  dsimp [sig5Bool]; split_ifs <;> omega",
        "",
        "private theorem sig5Bool_eq_sig5Pi (w : StrongPowV (ZMod 7) 5) :",
        "    sig5Bool w = sig5Pi (strongPowEquivPi C7 5 w) := by",
        "  simp only [sig5Bool, sig5Pi, inNbr_piSet5]",
        "",
        "private theorem eval_dist5_3Trie_sig5 (t : Trie7 5) (g : Nat → Nat) :",
        "    vec16Eval (dist5_3Trie sig5Bool t) g = ∑ x ∈ piSet5 t, g (sig5Pi x) := by",
        "  rw [eval_dist5_3Trie sig5Bool (fun w => Nat.lt_trans (sig5Bool_lt_four w) (by decide)) t g,",
        "      piSet5_def, Finset.sum_map]",
        "  refine Finset.sum_congr rfl fun w _ => ?_",
        "  rw [sig5Bool_eq_sig5Pi]; rfl",
        "",
        "private theorem sig5Pi_lt_four (x : Fin 5 → ZMod 7) : sig5Pi x < 4 := by",
        "  by_cases h0 : inNbr (strongPowPi C7 5) (piSet5 tX05) x <;>",
        "  by_cases h1 : inNbr (strongPowPi C7 5) (piSet5 tX15) x <;>",
        "  simp [sig5Pi, h0, h1]",
        "",
    ])
    avoid_names = []
    for sa in range(4):
        a0, a1 = (sa >> 1) & 1, sa & 1
        for sb in range(4):
            b0, b1 = (sb >> 1) & 1, sb & 1
            u0 = (a0 & b0) | (a1 & b1)
            u1 = (a0 & b1) | (a1 & b0)
            for sc in range(4):
                c0, c1 = (sc >> 1) & 1, sc & 1
                val = 1 if ((u0 & c0) | (u1 & c1)) == 0 else 0
                nm = f"avoid15Bit_v_{sa}_{sb}_{sc}"
                avoid_names.append(nm)
                lines.append(f"private theorem {nm} : avoid15Bit {sa} {sb} {sc} = {val} := rfl")
    lines.extend([
        "",
        "private theorem countAvoid15_3_eq_vec16Eval (dA dB dC : Vec16) :",
        "    countAvoid15_3 dA dB dC =",
        "      vec16Eval dA (fun sa => if sa < 4 then vec16Eval dB (fun sb => if sb < 4 then vec16Eval dC (fun sc =>",
        "        if sc < 4 then avoid15Bit sa sb sc else 0) else 0) else 0) := by",
        "  cases dA; cases dB; cases dC",
        "  simp only [countAvoid15_3, vec16Eval, Vec16.get,",
        "    " + ", ".join(avoid_names) + ",",
        "    Nat.reduceLT, ↓reduceIte, Nat.add_zero, Nat.mul_zero, Nat.mul_one]",
        "  ring",
        "",
        "open Classical in",
        "theorem eval_countAvoid15_3_prod (tA tB tC : Trie7 5) :",
        "    ∑ w ∈ prodSet (prodSet (piSet5 tA) (piSet5 tB)) (piSet5 tC),",
        "        (if ¬inNbr (strongPowPi C7 15) (R15_AX.P .N) w then 1 else 0) =",
        "      countAvoid15_3 (dist5_3Trie sig5Bool tA) (dist5_3Trie sig5Bool tB) (dist5_3Trie sig5Bool tC) := by",
        "  rw [prodSet_def, Finset.sum_map, Finset.sum_product, prodSet_def, Finset.sum_map, Finset.sum_product]",
        "  simp only [Equiv.toEmbedding_apply, RelIso.coe_fn_toEquiv]",
        "  have hbit : ∀ x0 x1 x2,",
        "      (if ¬inNbr (strongPowPi C7 15) (R15_AX.P .N)",
        "          ((strongProdIsoAdd C7 10 5) ((strongProdIsoAdd C7 5 5) (x0, x1), x2)) then 1 else 0) =",
        "      avoid15Bit (sig5Pi x0) (sig5Pi x1) (sig5Pi x2) := by",
        "    intro x0 x1 x2",
        "    have hn : inNbr (strongPowPi C7 15) (R15_AX.P .N)",
        "        ((strongProdIsoAdd C7 10 5) ((strongProdIsoAdd C7 5 5) (x0, x1), x2)) ↔",
        "        ((inNbr (strongPowPi C7 5) (piSet5 tX05) x0 ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x1 ∨",
        "          inNbr (strongPowPi C7 5) (piSet5 tX15) x0 ∧ inNbr (strongPowPi C7 5) (piSet5 tX15) x1) ∧",
        "         inNbr (strongPowPi C7 5) (piSet5 tX05) x2) ∨",
        "        ((inNbr (strongPowPi C7 5) (piSet5 tX05) x0 ∧ inNbr (strongPowPi C7 5) (piSet5 tX15) x1 ∨",
        "          inNbr (strongPowPi C7 5) (piSet5 tX15) x0 ∧ inNbr (strongPowPi C7 5) (piSet5 tX05) x1) ∧",
        "         inNbr (strongPowPi C7 5) (piSet5 tX15) x2) := by",
        "      rw [R15_AX_N_eq, inNbr_union, inNbr_prodSet (dL := 10) (dR := 5), inNbr_prodSet (dL := 10) (dR := 5),",
        "          X0_10, X1_10, inNbr_union, inNbr_union,",
        "          inNbr_prodSet (dL := 5) (dR := 5), inNbr_prodSet (dL := 5) (dR := 5),",
        "          inNbr_prodSet (dL := 5) (dR := 5), inNbr_prodSet (dL := 5) (dR := 5)]",
        "    rw [ite_congr (propext (not_congr hn)) (fun _ => rfl) (fun _ => rfl)]",
        "    dsimp only [sig5Pi, avoid15Bit]",
        "    by_cases h00 : inNbr (strongPowPi C7 5) (piSet5 tX05) x0 <;>",
        "    by_cases h01 : inNbr (strongPowPi C7 5) (piSet5 tX15) x0 <;>",
        "    by_cases h10 : inNbr (strongPowPi C7 5) (piSet5 tX05) x1 <;>",
        "    by_cases h11 : inNbr (strongPowPi C7 5) (piSet5 tX15) x1 <;>",
        "    by_cases h20 : inNbr (strongPowPi C7 5) (piSet5 tX05) x2 <;>",
        "    by_cases h21 : inNbr (strongPowPi C7 5) (piSet5 tX15) x2 <;>",
        "    (simp [h00, h01, h10, h11, h20, h21]; try decide)",
        "  simp_rw [hbit]",
        "  have h2 : ∀ x0 x1 : Fin 5 → ZMod 7,",
        "      (∑ x2 ∈ piSet5 tC, avoid15Bit (sig5Pi x0) (sig5Pi x1) (sig5Pi x2)) =",
        "      vec16Eval (dist5_3Trie sig5Bool tC) (fun sc => if sc < 4 then avoid15Bit (sig5Pi x0) (sig5Pi x1) sc else 0) := by",
        "    intro x0 x1",
        "    rw [eval_dist5_3Trie_sig5]",
        "    exact Finset.sum_congr rfl fun x2 _ => by rw [if_pos (sig5Pi_lt_four x2)]",
        "  simp_rw [h2]",
        "  have h1 : ∀ x0 : Fin 5 → ZMod 7,",
        "      (∑ x1 ∈ piSet5 tB, vec16Eval (dist5_3Trie sig5Bool tC) (fun sc => if sc < 4 then avoid15Bit (sig5Pi x0) (sig5Pi x1) sc else 0)) =",
        "      vec16Eval (dist5_3Trie sig5Bool tB) (fun sb => if sb < 4 then vec16Eval (dist5_3Trie sig5Bool tC) (fun sc => if sc < 4 then avoid15Bit (sig5Pi x0) sb sc else 0) else 0) := by",
        "    intro x0",
        "    rw [eval_dist5_3Trie_sig5]",
        "    exact Finset.sum_congr rfl fun x1 _ => by rw [if_pos (sig5Pi_lt_four x1)]",
        "  simp_rw [h1]",
        "  have h0 : (∑ x0 ∈ piSet5 tA, vec16Eval (dist5_3Trie sig5Bool tB) (fun sb => if sb < 4 then vec16Eval (dist5_3Trie sig5Bool tC) (fun sc => if sc < 4 then avoid15Bit (sig5Pi x0) sb sc else 0) else 0)) =",
        "      ∑ x0 ∈ piSet5 tA, (fun sa => if sa < 4 then vec16Eval (dist5_3Trie sig5Bool tB) (fun sb => if sb < 4 then vec16Eval (dist5_3Trie sig5Bool tC) (fun sc => if sc < 4 then avoid15Bit sa sb sc else 0) else 0) else 0) (sig5Pi x0) := by",
        "    exact Finset.sum_congr rfl fun x0 _ => by dsimp only; rw [if_pos (sig5Pi_lt_four x0)]",
        "  rw [h0, ← eval_dist5_3Trie_sig5 tA (fun sa => if sa < 4 then vec16Eval (dist5_3Trie sig5Bool tB) (fun sb => if sb < 4 then vec16Eval (dist5_3Trie sig5Bool tC) (fun sc => if sc < 4 then avoid15Bit sa sb sc else 0) else 0) else 0), ← countAvoid15_3_eq_vec16Eval]",
        "",
    ])

    chunk_sums = [sum(count_avoid15_3(d0_vecs[a], d4_vecs[b], d4_vecs[c]) for a, b, c in ch) for ch in b_chunks]
    assert sum(chunk_sums) == 12843088
    for idx, cs in enumerate(chunk_sums):
        lines.append(
            f"private theorem j15Blocks_avoid_c{idx} : (j15Blocks_c{idx}.map (fun b => countAvoid15_3 (d0At b.1) (d4At b.2.1) (d4At b.2.2))).sum = {cs} := by decide"
        )
    lines.extend([
        "",
        "theorem j15Blocks_avoid_sum :",
        "    (j15Blocks.map (fun b => countAvoid15_3 (d0At b.1) (d4At b.2.1) (d4At b.2.2))).sum = 12843088 := by",
        "  rw [j15Blocks, List.map_append, List.sum_append, List.map_append, List.sum_append, List.map_append, List.sum_append,",
        "      j15Blocks_avoid_c0, j15Blocks_avoid_c1, j15Blocks_avoid_c2, j15Blocks_avoid_c3]",
        "",
        "open Classical in",
        "theorem sum_biUnion_blockPi15_map_T15_w2b : ∀ (l : List (Nat × Nat × Nat)),",
        "    blocksListPairwiseDisj l = true →",
        "    (∀ b ∈ l, b.1 < 15 ∧ b.2.1 < 15 ∧ b.2.2 < 15) →",
        "    ∑ w ∈ (l.toFinset.biUnion fun b => blockPi15 b.1 b.2.1 b.2.2).map T15_w2b_pi_iso.toEquiv.toEmbedding,",
        "        (if ¬inNbr (strongPowPi C7 15) (R15_AX.P .N) w then 1 else 0) =",
        "      (l.map fun b => countAvoid15_3 (d0At b.1) (d4At b.2.1) (d4At b.2.2)).sum",
        "  | [], _, _ => by simp",
        "  | (a, b, c) :: rest, hdisj, hb => by",
        "    simp only [blocksListPairwiseDisj, Bool.and_eq_true, List.all_eq_true] at hdisj",
        "    have hba := hb (a, b, c) (by simp)",
        "    have hsep : Sep (strongPowPi C7 15) (blockPi15 a b c)",
        "        (rest.toFinset.biUnion fun q => blockPi15 q.1 q.2.1 q.2.2) := by",
        "      intro x hx y hy",
        "      rcases Finset.mem_biUnion.mp hy with ⟨q, hq, hyq⟩",
        "      have hqb := hb q (by simp [List.mem_toFinset.mp hq])",
        "      exact blockPi15_sep hba hqb (hdisj.1 q (List.mem_toFinset.mp hq)) x hx y hyq",
        "    have hmap : (blockPi15 a b c).map T15_w2b_pi_iso.toEquiv.toEmbedding =",
        "        prodSet (prodSet (piSet5 (t0G15At a)) (piSet5 (t4G15At b))) (piSet5 (t4G15At c)) := by",
        "      rw [blockPi15_def, T15_w2b_pi_iso, prodSet_map_iso, T10_w2b_pi_iso, prodSet_map_iso,",
        "          piSet5_map_t0G15At a hba.1, piSet5_map_t4G15At b hba.2.1, piSet5_map_t4G15At c hba.2.2]",
        "    rw [List.toFinset_cons, Finset.biUnion_insert, Finset.map_union,",
        "        Finset.sum_union ((Finset.disjoint_map _).mpr hsep.disjoint),",
        "        hmap, eval_countAvoid15_3_prod, d0At_eq a hba.1, d4At_eq b hba.2.1, d4At_eq c hba.2.2,",
        "        sum_biUnion_blockPi15_map_T15_w2b rest hdisj.2 (fun q hq => hb q (by simp [hq])),",
        "        List.map_cons, List.sum_cons]",
        "",
        "open Classical in",
        "theorem J15_w2b_out_card : J15_w2b_out.card = 12843088 := by",
        "  rw [J15_w2b_out, Finset.card_filter, J15_w2b_def, J15_w2b_raw_def,",
        "      sum_biUnion_blockPi15_map_T15_w2b j15Blocks j15Blocks_disj j15Blocks_bound, j15Blocks_avoid_sum]",
        "",
        "open Classical in",
        "theorem J15_w2b_in_card : J15_w2b_in.card = 36653191 := by",
        "  unfold J15_w2b_in",
        "  rw [Finset.card_sdiff_of_subset (by rw [J15_w2b_out]; exact Finset.filter_subset _ _), J15_w2b_card, J15_w2b_out_card]",
        "",
        "end ShannonC7.W2BJ15Data",
        "",
    ])

    out_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate W2BJ10Data.lean and W2BJ15Data.lean")
    parser.add_argument("--bundle-cert", type=Path, default=DEFAULT_BUNDLE_CERT)
    parser.add_argument("--w2b-cert", type=Path, default=DEFAULT_W2B_CERT)
    parser.add_argument("--mode", choices=["j10", "j15", "all"], default="all")
    parser.add_argument("--out-j10", type=Path, default=DEFAULT_OUT_J10)
    parser.add_argument("--out-j15", type=Path, default=DEFAULT_OUT_J15)
    args = parser.parse_args()
    if args.mode in ("j10", "all"):
        generate_w2b_j10_data(args.bundle_cert, args.w2b_cert, args.out_j10)
        print(f"Generated {args.out_j10} ({args.out_j10.stat().st_size} bytes)")
    if args.mode in ("j15", "all"):
        generate_w2b_j15_data(args.bundle_cert, args.w2b_cert, args.out_j15)
        print(f"Generated {args.out_j15} ({args.out_j15.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
