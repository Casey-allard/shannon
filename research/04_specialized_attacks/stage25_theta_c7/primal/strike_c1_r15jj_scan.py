#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C1 FINAL 4.75-TRILLION-VERTEX CHECK (`< 3 seconds`!):
  EXACT scan of ALL 4,747,561,509,943 vertices of C_7^{15} for Wave26's ACTUAL
  15D heterogeneous building blocks:
    - R15_JJ_w2b   = R10A.hetGao(baseR5, inp10A_JJ_w2b)  [46990439, 35275258, 8180458, 5978027, 2504616^3]
    - R15_Ahet_w2b = R10A.hetGao(baseR5, inp10A_JX_w2b)  [46990439, 35303606, 8180458, 5948463, 2504616^3]
  Parses exact w2bRectAt (152 tries) & w2bOutRects / w2bInRects directly from
  ShannonC7/W2BJ10Data.lean!
  Checks EVERY letter B, N, A, D, O, H, V for free +1 additions across ALL 7^15 vertices!
"""
import json
import re
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import (
    ALL_C5, FORBID, LETTERS, LIDX, N5, OFFS5, POW7, S2A_STR,
    apply_sigma, compute_5d_nb_stats, ids5, parse_tandon_baseR5, sig_str,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"


def parse_trie_expr(expr):
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", expr)
    pos = [0]
    pts = []

    def rec(prefix):
        tok = tokens[pos[0]]
        if tok == "(":
            pos[0] += 1
            assert tokens[pos[0]] == ".node"
            pos[0] += 1
            for d in range(7):
                rec(prefix + (d,))
            assert tokens[pos[0]] == ")"
            pos[0] += 1
        elif tok == ".empty":
            pos[0] += 1
        elif tok == ".leaf":
            pos[0] += 1
            pts.append(prefix)
        else:
            raise ValueError(tok)

    rec(())
    if not pts:
        return np.zeros((0, 5), dtype=np.int8)
    return np.array(pts, dtype=np.int8)


def parse_w2b_j10_data():
    """Parse all 152 w2bRectAt tries + w2bOutRects + w2bInRects from ShannonC7/W2BJ10Data.lean."""
    txt = open("/home/callard/shannon/ShannonC7/W2BJ10Data.lean").read()
    # Find all def w2bRect{i} : Trie7 5 := ...
    rects = {}
    for m in re.finditer(r"^def w2bRect(\d+)\s*:\s*Trie7 5\s*:=\s*(.+)$", txt, re.M):
        idx = int(m.group(1))
        rects[idx] = parse_trie_expr(m.group(2))
    assert len(rects) == 152, f"Expected 152 w2bRects, found {len(rects)}"

    def parse_pairs(name):
        m = re.search(rf"^def {name}\s*:\s*List \(Nat × Nat\)\s*:=\s*\[(.+)\]$", txt, re.M)
        assert m, f"Missing {name}"
        return [(int(a), int(b)) for a, b in re.findall(r"\((\d+),\s*(\d+)\)", m.group(1))]

    out_rects = parse_pairs("w2bOutRects")
    in_notx1 = parse_pairs("w2bInNotX1Rects")
    in_x1 = parse_pairs("w2bInX1Rects")
    in_rects = in_notx1 + in_x1
    c_out = sum(len(rects[a]) * len(rects[b]) for a, b in out_rects)
    c_in = sum(len(rects[a]) * len(rects[b]) for a, b in in_rects)
    assert c_out == 27488, f"J10w2b_out={c_out}"
    assert c_in == 107265, f"J10w2b_in={c_in}"
    return rects, out_rects, in_rects


def closed_nb_bool(coords):
    m = np.zeros(N5, dtype=np.bool_)
    for v in ids5(coords):
        c = ALL_C5[int(v)]
        nb = (((c[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        m[nb] = True
    return m


def pack_bits(bool_mask):
    padded = np.zeros(263 * 64, dtype=np.uint8)
    padded[:N5] = bool_mask.astype(np.uint8)
    return np.packbits(padded, bitorder="little").view(np.uint64)


def build_10d_packed_nb(pairs_bool_masks):
    """
    Given a list of (mask_u_bool, mask_v_bool) for 10D rectangles X_i x Y_i:
    Returns a (N5, 263) uint64 array where row u is the packed closed-neighborhood mask on v!
    Groups u by which X_i contain u for blazing speed!
    """
    n_p = len(pairs_bool_masks)
    y_packed = [pack_bits(my) for _, my in pairs_bool_masks]
    # Build (N5, 263) output
    out = np.zeros((N5, 263), dtype=np.uint64)
    # Accumulate rectangle by rectangle: for each rect i, OR y_packed[i] into out[mask_u]!
    for i, (mx, _) in enumerate(pairs_bool_masks):
        rows = np.flatnonzero(mx)
        if len(rows) > 0:
            out[rows] |= y_packed[i][None, :]
    return out


def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("CYCLE 6 STRIKE C1 — EXACT 4.75T SCAN OF R15_JJ_w2b & R15_Ahet_w2b", flush=True)
    print("=" * 80, flush=True)

    R5 = parse_tandon_baseR5()
    R5s = apply_sigma(R5)
    st5 = compute_5d_nb_stats(R5)
    _, _, cls5 = st5

    rects, out_rects, in_rects = parse_w2b_j10_data()
    print(f"Parsed 152 w2bRects (J10w2b_out=27,488, J10w2b_in=107,265) in {time.time()-t0:.2f}s", flush=True)

    # Precompute 5D closed-nb masks for R5, R5s, and all 152 w2bRects
    nb_R5 = {l: closed_nb_bool(R5[l]) for l in LETTERS}
    nb_R5s = {l: closed_nb_bool(R5s[l]) for l in LETTERS}
    nb_rect = {i: closed_nb_bool(rects[i]) for i in range(152)}

    # Build packed (N5, 263) uint64 10D closed-nb masks for ALL 10D components!
    # R10A = s2a(R5s, R5)
    nb10 = {}
    for l in LETTERS:
        pairs = [(nb_R5s[a], nb_R5[b]) for a, b in S2A_STR[l]]
        nb10[l] = build_10d_packed_nb(pairs)
    nb10["J_out"] = build_10d_packed_nb([(nb_rect[a], nb_rect[b]) for a, b in out_rects])
    nb10["J_in"] = build_10d_packed_nb([(nb_rect[a], nb_rect[b]) for a, b in in_rects])
    nb10["AD"] = nb10["A"] | nb10["D"]
    print(f"Built all 10 packed (16807 x 263 uint64) 10D neighborhood tables in {time.time()-t0:.2f}s", flush=True)

    # Exact valid mask for last uint64 word (bits 0..N5-1 are valid; bits >= N5 are padding!)
    valid_last_bits = N5 - 262 * 64  # 16807 - 16768 = 39
    pad_mask = np.uint64(~((1 << valid_last_bits) - 1) & ((1 << 64) - 1))
    full_u64 = np.uint64(0xFFFFFFFFFFFFFFFF)

    def scan_het15(name, defs15):
        """
        defs15: dict letter -> list of (key10, letter5) pairs defining P_15(letter) = union (S10(key10) x R5(letter5)).
        EXACT scan over ALL 7^15 = 4,747,561,509,943 vertices!
        """
        print(f"\n[{name}] scanning ALL 4,747,561,509,943 vertices across all 7 letters:", flush=True)
        res = {}
        for l in LETTERS:
            # Collect forbidden (key10, letter5) pairs
            forb_pairs = []
            for l2 in FORBID[l]:
                forb_pairs.extend(defs15[l2])
            # Group w-classes by WHICH subset of key10 blocks them!
            by_kset = {}
            for s5, cnt5, _ in cls5:
                active_k10 = frozenset(k10 for k10, l5 in forb_pairs if (s5 >> LIDX[l5]) & 1)
                by_kset[active_k10] = by_kset.get(active_k10, 0) + cnt5

            total_free = 0
            free_examples = []
            for kset, cnt5_tot in by_kset.items():
                if not kset:
                    total_free += N5 * N5 * cnt5_tot
                    free_examples.append({"kset": [], "free_10d": N5 * N5, "cnt5": cnt5_tot})
                    continue
                klist = list(kset)
                acc = nb10[klist[0]].copy()
                for k in klist[1:]:
                    acc |= nb10[k]
                # Set padding bits in last word so we can check == 0xFFFFFFFFFFFFFFFF
                acc[:, 262] |= pad_mask
                # Fast row check: any word != full_u64?
                not_full_rows = np.flatnonzero(np.any(acc != full_u64, axis=1))
                if len(not_full_rows) > 0:
                    # Count exact 0 bits across those rows!
                    free_10d = 0
                    for r in not_full_rows:
                        inv_words = ~acc[r]
                        # popcount via unpackbits or Python int bit_count
                        for w in inv_words:
                            if w:
                                free_10d += int(w).bit_count()
                    total_free += free_10d * cnt5_tot
                    free_examples.append({
                        "kset": sorted(klist), "free_10d": free_10d,
                        "cnt5": cnt5_tot, "prod": free_10d * cnt5_tot,
                    })
            res[l] = {"free": total_free, "details": free_examples}
            print(f"  {name}.{l}: free = {total_free:,} ({len(free_examples)} active ksets)", flush=True)
            for ex in free_examples[:3]:
                print(f"      {ex}", flush=True)
        return res

    # Exact definitions from ShannonC7/W2BLower.lean:
    # hetGao(L, R, inp):
    #   B = L.B x R.B + L.H x R.D + L.V x R.A + L.D x R.V + L.A x R.H
    #   N = J0_N x R.N + JH_out x R.D + JV_out x R.A
    #   A = J0_A x R.N + JH_in x R.D
    #   D = J0_D x R.N + JV_in x R.A
    #   O = L.O x R.N + L.N x R.O
    #   H = L.H x R.N + L.N x R.V
    #   V = L.V x R.N + L.N x R.H
    base_B = [("B", "B"), ("H", "D"), ("V", "A"), ("D", "V"), ("A", "H")]
    base_O = [("O", "N"), ("N", "O")]
    base_H = [("H", "N"), ("N", "V")]
    base_V = [("V", "N"), ("N", "H")]

    R15_JJ_defs = {
        "B": base_B, "O": base_O, "H": base_H, "V": base_V,
        "N": [("N", "N"), ("J_out", "D"), ("J_out", "A")],
        "A": [("A", "N"), ("J_in", "D")],
        "D": [("D", "N"), ("J_in", "A")],
    }
    # R15_Ahet_w2b uses inp10_JX: JH = (J_out, J_in), JV = (R10A.A u R10A.D, R10A.N)!
    R15_Ahet_defs = {
        "B": base_B, "O": base_O, "H": base_H, "V": base_V,
        "N": [("N", "N"), ("J_out", "D"), ("AD", "A")],
        "A": [("A", "N"), ("J_in", "D")],
        "D": [("D", "N"), ("N", "A")],
    }

    out = {}
    out["R15_JJ_w2b"] = scan_het15("R15_JJ_w2b", R15_JJ_defs)
    out["R15_Ahet_w2b"] = scan_het15("R15_Ahet_w2b", R15_Ahet_defs)
    out["elapsed_sec"] = round(time.time() - t0, 3)

    out_path = f"{PRIMAL_DIR}/strike_c1_r15jj_scan_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved exact R15_JJ_w2b / R15_Ahet_w2b 4.75T scan to {out_path} in {out['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
