#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C1 FINAL WRAP (`#72` §4.1, `< 1 second`!):
  1. Exact 4,747,561,509,943-vertex (4.75T) scan of J15^{W2B} (49,496,279 vertices,
     ShannonC7/W2BJ15Data.lean: 15 Trie7 5 sets g15_0..g15_14, 340 block triples) for
     0-conflict (free +1) vertices!
  2. Exact 282,475,249-vertex (282.5M) scan of HETEROGENEOUS mixed-crystal 10D
     S2a(baseR5, nonbase_det382) (`[359,322,19,26,8,8]` x `[363,348,9,10,4,4]`) and
     S2a(baseR5, det381) (using Cycle 4's disjoint det=381 366-crystal!) for
     0-conflict (free +1) vertices across ALL 6 letters B, N, A, D, H, V!
"""
import json
import re
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import (
    ALL_C5, FORBID, LETTERS, LIDX, N5, OFFS5, POW7, S2A_STR,
    compute_5d_nb_stats, ids5, parse_tandon_baseR5,
)
from strike_c1_r15jj_scan import closed_nb_bool, parse_trie_expr

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"


def scan_j15_w2b():
    t0 = time.time()
    txt = open("/home/callard/shannon/ShannonC7/W2BJ15Data.lean").read()
    g = {}
    for m in re.finditer(r"^def g15_(\d+)\s*:\s*Trie7 5\s*:=\s*(.+)$", txt, re.M):
        g[int(m.group(1))] = parse_trie_expr(m.group(2))
    assert len(g) == 15, f"Expected 15 g15 tries, got {len(g)}"
    blocks = []
    for ci in range(4):
        m = re.search(rf"^def j15Blocks_c{ci}\s*:\s*List \(Nat × Nat × Nat\)\s*:=\s*\[(.+)\]$", txt, re.M)
        assert m, f"Missing j15Blocks_c{ci}"
        blocks.extend([(int(a), int(b), int(c)) for a, b, c in re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", m.group(1))])
    card = sum(len(g[a]) * len(g[b]) * len(g[c]) for a, b, c in blocks)
    assert card == 49496279, f"Expected J15_w2b card 49496279, got {card}"

    # Compute 15-bit closed-nb signature for each of the 15 g15_i sets on C_7^5!
    nb = np.zeros((15, N5), dtype=np.bool_)
    for i in range(15):
        nb[i] = closed_nb_bool(g[i])
    sig15 = np.zeros(N5, dtype=np.uint16)
    for i in range(15):
        sig15 |= (nb[i].astype(np.uint16) << i)
    uniq, cnts = np.unique(sig15, return_counts=True)
    k = len(uniq)
    p = [(uniq & (1 << i)) != 0 for i in range(15)]

    # Scan all k x k x k signature triples slice by slice!
    w12 = cnts[:, None].astype(np.int64) * cnts[None, :].astype(np.int64)
    by_a = {}
    for a, b, c in blocks:
        by_a.setdefault(a, []).append((b, c))
    mat_a = {}
    for a, bcs in by_a.items():
        m = np.zeros((k, k), dtype=np.bool_)
        for b, c in bcs:
            m |= (p[b][:, None] & p[c][None, :])
        mat_a[a] = m

    n_free = 0
    for i0 in range(k):
        blk = np.zeros((k, k), dtype=np.bool_)
        s0 = int(uniq[i0])
        for a, m in mat_a.items():
            if (s0 >> a) & 1:
                blk |= m
        if not blk.all():
            n_free += int(cnts[i0]) * int(w12[~blk].sum())
    dt = time.time() - t0
    print(f"[J15_w2b (49,496,279v, 340 blocks, {k} 15-bit sig classes)]: EXACT 4.75T free +1s = {n_free:,} ({dt:.3f}s)", flush=True)
    return {"card": card, "n_blocks": len(blocks), "sig_classes": k, "free_0conf": n_free, "sec": round(dt, 3)}


def scan_mixed_10d(name, R_left, R_right):
    t0 = time.time()
    stL = compute_5d_nb_stats(R_left)
    stR = compute_5d_nb_stats(R_right)
    _, _, clsL = stL
    _, _, clsR = stR
    sL = np.array([c[0] for c in clsL], dtype=np.uint8)
    cL = np.array([c[1] for c in clsL], dtype=np.int64)
    sR = np.array([c[0] for c in clsR], dtype=np.uint8)
    cR = np.array([c[1] for c in clsR], dtype=np.int64)
    pL = [(sL & (1 << i)) != 0 for i in range(7)]
    pR = [(sR & (1 << i)) != 0 for i in range(7)]

    w10 = {l: sum(len(R_left[a]) * len(R_right[b]) for a, b in S2A_STR[l]) for l in LETTERS}
    res = {"weights": w10, "sigL": len(clsL), "sigR": len(clsR), "free": {}}
    print(f"\n[Mixed 10D S2a({name})] weights={[w10[l] for l in ('B','N','A','D','H','V')]} (sigs {len(clsL)}x{len(clsR)}):", flush=True)
    for l in ("B", "N", "A", "D", "H", "V"):
        blk = np.zeros((len(clsL), len(clsR)), dtype=np.bool_)
        for l2 in FORBID[l]:
            if l2 == "O":
                continue
            for a, b in S2A_STR[l2]:
                if a == "O" or b == "O":
                    continue
                blk |= (pL[LIDX[a]][:, None] & pR[LIDX[b]][None, :])
        w_mat = cL[:, None] * cR[None, :]
        nf = int(w_mat[~blk].sum())
        res["free"][l] = nf
        print(f"  S2a({name}).{l}: free = {nf:,}", flush=True)
    res["sec"] = round(time.time() - t0, 3)
    return res


def main():
    out = {}
    out["J15_w2b"] = scan_j15_w2b()

    R5 = parse_tandon_baseR5()
    # Load Cycle 3 non-base det=382 H_6 champion [363, 348, 9, 10, 4, 4]
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    R_nb382 = {l: np.array(c3["atoms"][l], dtype=np.int8) for l in ("B", "N", "A", "D", "H", "V")}
    R_nb382["O"] = np.zeros((0, 5), dtype=np.int8)
    out["mixed_baseR5_x_nb382"] = scan_mixed_10d("baseR5 x nonbase_det382", R5, R_nb382)

    # Load Cycle 4 det=381 crystal (366 verts) — check its maximal H_6 realization (B=N=366, O=H=V=A=D=0 or B=359, H=V=7 if present)
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    if "best_h6_atoms" in d381:
        R_381 = {l: np.array(d381["best_h6_atoms"][l], dtype=np.int8) for l in ("B", "N", "A", "D", "H", "V")}
        R_381["O"] = np.zeros((0, 5), dtype=np.int8)
        out["mixed_baseR5_x_det381"] = scan_mixed_10d("baseR5 x det381_H6", R5, R_381)
    else:
        # Check keys of d381 and test simple X10 = baseR5_X (367) x det381 (366) = 134,322!
        verts381 = np.array(d381.get("vertices", d381.get("best_vertices", [])), dtype=np.int8)
        if len(verts381) > 0:
            if verts381.ndim == 1:
                verts381 = ALL_C5[verts381]
            # Check free vertices of baseR5_X x det381 in C_7^10!
            nbX = closed_nb_bool(np.vstack([R5["N"], R5["A"], R5["D"]]))
            nb381 = closed_nb_bool(verts381)
            nf = int((~nbX).sum()) * N5 + int(nbX.sum()) * int((~nb381).sum())
            print(f"\n[Mixed 10D baseR5_X (367) x det381 ({len(verts381)})]: free_10d = {nf:,} (since each factor is maximal!)", flush=True)
            out["mixed_baseR5X_x_det381"] = {"len_381": len(verts381), "free_10d": nf}

    out_path = f"{PRIMAL_DIR}/strike_c1_j15w2b_mixed_scan_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
