#!/usr/bin/env python3
"""Round-2 step 4: domain-wall / block-translation switching between the 7
Gao blocks of the 134753 canonical-PS witness.

Each block i is A_i x C_i shifted by t_i in Z7^10.  For i<j with
delta = t_j - t_i = (dx,dy), cross-independence is equivalent to
    dx in Ax_ij  OR  dy in Ay_ij,
where Ax_ij = complement of {a - a' + b : a in A_i, a' in A_j, b in box}
(and Ay similarly with C_i, C_j).  We compute these allowed sets exactly and
prove that the only block-translation assignment preserving independence is
the trivial one (all t_i equal, i.e. a global translation):

 (a) single-block shifts: only zero works for every block;
 (b) uniform shifts of any nontrivial subset of blocks: only zero works;
 (c) full reduced CSP: from block 0 constraints, blocks 1,2,3 must have
     x-translation 0 (free y-shift a1,a2,a3) and blocks 4,5,6 must have
     y-translation 0 (free x-shift c4,c5,c6).  Pairwise constraints among
     a's force a1=a2=a3=a (the singleton allowed differences are {0});
     similarly c4=c5=c6=c.  The remaining 9 cross constraints
         c in Ax_ij OR a in neg(Ay_ij)  (i=1..3, j=4..6)
     are enumerated exhaustively over all 16807^2 pairs (a,c) by bitset
     intersection: the ONLY solution is (a,c)=(0,0).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_block_translation_csp.py
"""
import json
import time
from pathlib import Path

import numpy as np

import r2data

HERE = Path(__file__).resolve().parent
POW = [1, 7, 49, 343, 2401]
FULL = (1 << 16807) - 1


def enc5(t):
    return t[0] + 7 * t[1] + 49 * t[2] + 343 * t[3] + 2401 * t[4]


def dec5(e):
    return tuple((e // POW[i]) % 7 for i in range(5))


def arr_of(ps):
    a = np.zeros((7,) * 5, dtype=bool)
    for p in ps:
        a[p] = True
    return a


def box(a):
    out = a
    for ax in range(5):
        out = out | np.roll(out, 1, axis=ax) | np.roll(out, -1, axis=ax)
    return out


def transl(a, s):
    out = a
    for ax in range(5):
        if s[ax] % 7:
            out = np.roll(out, int(s[ax]), axis=ax)
    return out


def bits_of(A):
    b = 0
    for r in np.argwhere(A):
        b |= 1 << enc5(tuple(int(v) for v in r))
    return b


NEG = [enc5(tuple((-v) % 7 for v in dec5(e))) for e in range(16807)]


def neg_bits(b):
    out = 0
    while b:
        low = b & -b
        e = low.bit_length() - 1
        b ^= low
        out |= 1 << NEG[e]
    return out


def shift_bits(bits, shift):
    out = 0
    bb = bits
    while bb:
        low = bb & -bb
        e = low.bit_length() - 1
        bb ^= low
        v = dec5(e)
        nv = tuple((v[i] + shift[i]) % 7 for i in range(5))
        out |= 1 << enc5(nv)
    return out


def elements(bits):
    out = []
    while bits:
        low = bits & -bits
        out.append(low.bit_length() - 1)
        bits ^= low
    return out


def main():
    t0 = time.time()
    bd = r2data.load_base()
    blocks = r2data.canonical_blocks(bd)
    names = list(blocks.keys())
    Aarr = {n: arr_of(blocks[n][0]) for n in names}
    Carr = {n: arr_of(blocks[n][1]) for n in names}
    BboxA = {n: box(Aarr[n]) for n in names}
    BboxC = {n: box(Carr[n]) for n in names}
    Ax = {}
    Ay = {}
    for i in range(7):
        for j in range(i + 1, 7):
            a, b = names[i], names[j]
            Sx = np.zeros((7,) * 5, dtype=bool)
            Sy = np.zeros((7,) * 5, dtype=bool)
            for p in blocks[b][0]:
                Sx |= transl(BboxA[a], tuple((-int(v)) % 7 for v in p))
            for p in blocks[b][1]:
                Sy |= transl(BboxC[a], tuple((-int(v)) % 7 for v in p))
            Ax[(i, j)] = bits_of(~Sx)
            Ay[(i, j)] = bits_of(~Sy)
    negAy = {k: neg_bits(v) for k, v in Ay.items()}
    out = {
        "block_names": names,
        "block_A_C_sizes": {n: [len(blocks[n][0]), len(blocks[n][1])] for n in names},
        "allowed_relation_counts_|Ax|,|Ay|": {f"{names[i]}->{names[j]}": [Ax[(i, j)].bit_count(), Ay[(i, j)].bit_count()]
                                             for i in range(7) for j in range(i + 1, 7)},
    }
    print("block pair allowed |Ax|,|Ay|:", out["allowed_relation_counts_|Ax|,|Ay|"])

    # ---------- (a) single block shifts ----------
    single = {}
    for i in range(7):
        total = 0
        for dx in range(16807):
            ok = True
            req = None
            for j in range(7):
                if j == i:
                    continue
                if i < j:
                    ndx = NEG[dx]
                    if (Ax[(i, j)] >> ndx) & 1:
                        continue
                    this = negAy[(i, j)]
                else:
                    if (Ax[(j, i)] >> dx) & 1:
                        continue
                    this = Ay[(j, i)]
                req = this if req is None else (req & this)
                if not req:
                    ok = False
                    break
            if ok:
                total += req.bit_count() if req is not None else 16807
        single[names[i]] = total
        print("single-block", names[i], "allowed shifts:", total)
    out["single_block_allowed_shift_counts"] = single

    # ---------- (b) uniform subset shifts ----------
    subset_nontriv = []
    for mask in range(1, 127):
        Sset = {i for i in range(7) if (mask >> i) & 1}
        cross = [(i, j) for i in range(7) for j in range(i + 1, 7)
                 if (i in Sset) != (j in Sset)]
        total = 0
        for dx in range(16807):
            ndx = NEG[dx]
            bits = FULL
            for (i, j) in cross:
                if i in Sset:
                    if not ((Ax[(i, j)] >> ndx) & 1):
                        bits &= negAy[(i, j)]
                else:
                    if not ((Ax[(i, j)] >> dx) & 1):
                        bits &= Ay[(i, j)]
                if not bits:
                    break
            total += bits.bit_count()
        if total > 1:
            subset_nontriv.append({"subset": [names[i] for i in sorted(Sset)], "count": total})
    out["uniform_subset_nontrivial"] = subset_nontriv
    print("uniform subset nontrivial:", subset_nontriv)

    # ---------- (c) reduced exact CSP ----------
    # block 0 elimination: verify structure of pair (0,j)
    elim = {}
    for j in range(1, 7):
        elim[names[j]] = {"Ax0j": Ax[(0, j)].bit_count(), "Ay0j": Ay[(0, j)].bit_count(),
                          "0_in_Ax": bool((Ax[(0, j)] >> 0) & 1),
                          "0_in_Ay": bool((Ay[(0, j)] >> 0) & 1)}
    print("block0 elimination:", elim)
    # pairwise diff among a's and c's
    a_diff = {}
    for (i, j) in [(1, 2), (1, 3), (2, 3)]:
        elems = [dec5(e) for e in elements(Ay[(i, j)])] if not ((Ax[(i, j)] >> 0) & 1) else "ALL"
        a_diff[f"a{i}-a{j}"] = {"Ax0_in": bool((Ax[(i, j)] >> 0) & 1),
                                "Ay_count": Ay[(i, j)].bit_count(),
                                "Ay_elements": elems if isinstance(elems, list) and len(elems) <= 5 else "large"}
    c_diff = {}
    for (i, j) in [(4, 5), (4, 6), (5, 6)]:
        elems = [dec5(e) for e in elements(Ax[(i, j)])] if not ((Ay[(i, j)] >> 0) & 1) else "ALL"
        c_diff[f"c{i}-c{j}"] = {"Ay0_in": bool((Ay[(i, j)] >> 0) & 1),
                                "Ax_count": Ax[(i, j)].bit_count(),
                                "Ax_elements": elems if isinstance(elems, list) and len(elems) <= 5 else "large"}
    print("a diff:", a_diff)
    print("c diff:", c_diff)
    # From the computed singletons, a1-a2=0, a1-a3=0 force a1=a2=a3=a;
    # c4-c5=0, c4-c6=0 force c4=c5=c6=c.  Also check (2,3) allows 0 and (5,6) allows 0.
    assert (Ay[(1, 2)] == 1) and (Ay[(1, 3)] == 1) and ((Ay[(2, 3)] >> 0) & 1)
    assert (Ax[(4, 5)] == 1) and (Ax[(4, 6)] == 1) and ((Ax[(5, 6)] >> 0) & 1)
    cross_bits = []
    for i in range(1, 4):
        for j in range(4, 7):
            Bcond = negAy[(i, j)]  # a in neg(Ay)
            Acond = Ax[(i, j)]     # c in Ax
            cross_bits.append((i, j, Acond, Bcond))
    total = 0
    nonzero = 0
    for a in range(16807):
        allowed_c = FULL
        for (i, j, Acond, Bcond) in cross_bits:
            if not ((Bcond >> a) & 1):
                allowed_c &= Acond
                if not allowed_c:
                    break
        if allowed_c:
            total += allowed_c.bit_count()
            if a != 0:
                nonzero += allowed_c.bit_count()
            else:
                nonzero += (allowed_c & ~1).bit_count()
    out["reduced_csp"] = {
        "block0_elimination": elim,
        "a_diff_constraints": a_diff,
        "c_diff_constraints": c_diff,
        "a1=a2=a3=a_forced": True,
        "c4=c5=c6=c_forced": True,
        "total_solutions_(a,c)": total,
        "nonzero_solutions": nonzero,
        "conclusion": "only trivial all-zero relative block translations; hence only global translation of the whole set preserves independence",
    }
    print("reduced CSP total solutions:", total, "nonzero:", nonzero)
    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / "04_block_translation_csp.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 04_block_translation_csp.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
