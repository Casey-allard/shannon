#!/usr/bin/env python3
"""Construct exact full-support |H|=7 quotient witnesses in Z_7^8 using the
Exact Upper-Triangular Shear Lift Theorem:
  v = (v_5, w_3) in (F_7^*)^8,
  I_w = U_{(a, b) in C_5 x I_3} ((a, b) + <v>),
  M = 7 * |C_5| * |I_3| = 7 * 49 * 33 = 11,319 (K = 1,617 cosets)
with zero conflicts in C_7^{boxtimes 8}.
"""
import os
import sys
import numpy as np
from itertools import product

def load_q5(path):
    v = fcs = None
    cs = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('# v:'):
                v = [int(x) for x in s.split(':')[1].split()]
            elif s.startswith('# fcs:'):
                fcs = [int(x) for x in s.split(':')[1].split()]
            elif s and not s.startswith('#'):
                cs.append(int(s))
    return v, fcs, cs

def canon_prof(vec):
    c = [min(x % 7, (7 - x % 7) % 7) for x in vec]
    p = (c.count(1), c.count(2), c.count(3))
    return min(p, (p[1], p[2], p[0]), (p[2], p[0], p[1]))

def build_and_write(out_dir, fname, label, q5_file, w3, I3):
    v5, fcs5, cs5 = load_q5(os.path.join(out_dir, q5_file))
    hv = [x % 7 for x in v5] + [x % 7 for x in w3]
    assert all(x != 0 for x in hv), "not full support"
    piv = 0
    iv = pow(hv[piv], -1, 7)
    hm = [(x * iv) % 7 for x in hv]
    for a in range(1, 7):
        assert any(((a * x) % 7) not in (0, 1, 6) for x in hm), "hits B1"
    fcs7 = list(range(1, 8))
    # Reconstruct 5D coset reps (pivot of v5 was 0)
    cs7 = []
    for cid5 in cs5:
        a5 = [0] * 5
        t = cid5
        for fc in fcs5:
            a5[fc] = t % 7
            t //= 7
        for b3 in I3:
            vec = a5 + [int(x) for x in b3]
            mul = (vec[piv] * iv) % 7
            red = [(vec[j] - mul * hv[j]) % 7 for j in range(8)]
            cid7 = 0
            p7 = 1
            for fc in fcs7:
                cid7 += red[fc] * p7
                p7 *= 7
            cs7.append(cid7)
    assert len(cs7) == len(set(cs7)) == len(cs5) * len(I3)
    # Exact degree formula for full-support |H|=7:
    # if one cyclic profile count is 0: 6560 - 2^{n_1_non_zero_small}, else 6560
    cc = [min(x, 7 - x) for x in hv]
    c1, c2, c3 = cc.count(1), cc.count(2), cc.count(3)
    if c1 == 0:
        deg = 6560 - (1 << c2)
    elif c2 == 0:
        deg = 6560 - (1 << c3)
    elif c3 == 0:
        deg = 6560 - (1 << c1)
    else:
        deg = 6560
    path = os.path.join(out_dir, fname)
    with open(path, 'w') as f:
        f.write(f"# label={label} H_size=7 deg={deg} profile={canon_prof(hv)} K={len(cs7)} M={7*len(cs7)}\n")
        f.write(f"# v: {' '.join(map(str, hv))}\n")
        f.write(f"# free_cols: {' '.join(map(str, fcs7))}\n")
        for c in cs7:
            f.write(f"{c}\n")
    return hv, canon_prof(hv), deg, len(cs7), 7 * len(cs7)

def main():
    out_dir = sys.argv[1]
    I3 = np.loadtxt(os.path.join(out_dir, "seed_I3_33.txt"), dtype=np.int8)
    assert I3.shape == (33, 3)
    # Map EVERY valid full-support |H|=7 canonical class in Z_7^8!
    targets = [
        ("h7_062_K1617.txt", "q5_032_w222_062", "q5_032_K49.txt", [2, 2, 2]),
        ("h7_053_K1617.txt", "q5_032_w223_053", "q5_032_K49.txt", [2, 2, 3]),
        ("h7_044_K1617.txt", "q5_032_w233_044", "q5_032_K49.txt", [2, 3, 3]),
        ("h7_035_K1617.txt", "q5_014_w223_035", "q5_014_K49.txt", [2, 2, 3]),
        ("h7_026_K1617.txt", "q5_014_w233_026", "q5_014_K49.txt", [2, 3, 3]),
        ("h7_017_K1617.txt", "q5_014_w333_017", "q5_014_K49.txt", [3, 3, 3]),
        ("h7_116_K1617.txt", "q5_113_w333_116", "q5_113_K49.txt", [3, 3, 3]),
        ("h7_125_K1617.txt", "q5_113_w233_125", "q5_113_K49.txt", [2, 3, 3]),
        ("h7_134_K1617.txt", "q5_113_w223_134", "q5_113_K49.txt", [2, 2, 3]),
        ("h7_143_K1617.txt", "q5_113_w222_143", "q5_113_K49.txt", [2, 2, 2]),
        ("h7_152_K1617.txt", "q5_032_w122_152", "q5_032_K49.txt", [1, 2, 2]),
        ("h7_224_K1617.txt", "q5_113_w123_224", "q5_113_K49.txt", [1, 2, 3]),
        ("h7_233_K1617.txt", "q5_113_w122_233", "q5_113_K49.txt", [1, 2, 2]),
        # (0,7,1) deg=6432: from q5_041_K48 -> M=11,088 (K=1,584)!
        ("h7_071_K1584.txt", "q5_041_w222_071", "q5_041_K48.txt", [2, 2, 2]),
    ]
    seen_profs = {}
    for fname, lbl, q5f, w3 in targets:
        hv, cp, deg, K, M = build_and_write(out_dir, fname, lbl, q5f, w3, I3)
        seen_profs[cp] = (M, K, deg, fname)
        print(f"WROTE {fname}: prof={cp} deg={deg} K={K} M={M} v={hv}")
    print(f"Total distinct valid canonical |H|=7 classes written: {len(seen_profs)} / 14")

if __name__ == "__main__":
    main()
