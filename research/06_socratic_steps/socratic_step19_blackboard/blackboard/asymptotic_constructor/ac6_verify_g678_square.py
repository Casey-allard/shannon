#!/usr/bin/env python3
"""AC6: zero-shared-code verification that alpha(G_678^{x2}) >= 112,289 inside C_7^{10}.

Rebuilds the 9 Venn atoms of baseR5 from the raw JSON (no import from AC5), lifts the
13-word optimal letter code of the port channel H' (found by AC5) to explicit vertices of
Z_7^10 that avoid the 32 isolated vertices, and checks independence in C_7^{10} by cell
occupancy: v occupies cells prod_i {v_i, v_i+1 mod 7}; two vertices are equal/adjacent in
C_7^{10} iff they share a cell.  Also checks every coordinate-block lies in G_678.

Consequences (see note):  Theta(G_678) >= sqrt(112289) = 335.0955 > 335, hence
Theta(G_710) = 32 + Theta(G_678) >= 367.0955, and every integer-valued upper bound on
Theta(G_710) (minrank over any field, clique cover, ...) is >= 368 > C23^5 = 367.5494.
"""
import json
import sys
import itertools

import numpy as np

ROOT = "/home/callard/shannon"
B5 = f"{ROOT}/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"
G710 = f"{ROOT}/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt"


def main():
    with open(B5) as fh:
        b5 = json.load(fh)
    keys = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    S = {k: set(int(i) for i in b5[k]) for k in keys}
    union = set().union(*S.values())
    atom = {}
    for i in union:
        atom.setdefault(frozenset(k for k in keys if i in S[k]), []).append(i)

    def A(*ks):
        return sorted(atom[frozenset(ks)])

    L = {  # letters of H' (labels as in the note)
        0: A("tB5"), 1: A("tX05"), 2: A("tXH5"), 3: A("tXV5"),
        4: A("tPH5"), 5: A("tS5", "tPV5"), 6: A("tS5", "tPH5"), 7: A("tPV5"),
    }
    iso = A("tB5", "tX05")
    print("letter sizes:", {k: len(v) for k, v in L.items()}, "iso atom:", len(iso))
    words = [(0, 0), (1, 4), (4, 1), (1, 6), (6, 1), (2, 5), (4, 2), (3, 4), (5, 3),
             (2, 7), (6, 2), (3, 6), (7, 3)]
    # sanity: lifted letters all lie in G_710 and none is isolated
    with open(G710) as fh:
        g710 = {tuple(int(t) for t in line.split()) for line in fh}

    def dec(i):
        return tuple((i // 7 ** j) % 7 for j in range(5))
    assert all(dec(i) in g710 for k in L for i in L[k])
    assert set().union(*map(set, L.values())).isdisjoint(iso)
    pts = np.array([dec(i) for k in range(8) for i in L[k]], dtype=np.int64)
    off = np.cumsum([0] + [len(L[k]) for k in range(8)])
    total = 0
    occ = np.zeros(7 ** 10, dtype=np.uint8)
    pw = 7 ** np.arange(10, dtype=np.int64)
    shifts = np.array(list(itertools.product((0, 1), repeat=10)), dtype=np.int64)  # 1024 x 10
    for (a, b) in words:
        Pa = pts[off[a]:off[a + 1]]
        Pb = pts[off[b]:off[b + 1]]
        V = np.concatenate([np.repeat(Pa, len(Pb), 0), np.tile(Pb, (len(Pa), 1))], axis=1)  # n x 10
        total += len(V)
        for s in range(0, len(V), 4000):
            chunk = V[s:s + 4000]
            cells = ((chunk[:, None, :] + shifts[None, :, :]) % 7) @ pw  # n x 1024
            cells = cells.ravel()
            if occ[cells].any():
                print("CONFLICT with earlier vertices in word", (a, b))
                return 1
            if np.unique(cells).size != cells.size:
                print("CONFLICT inside chunk of word", (a, b))
                return 1
            occ[cells] = 1
    print(f"verified independent set in C_7^10 of size {total} built from G_678 x G_678 "
          f"(335^2 = {335 ** 2}, excess {total - 335 ** 2})")
    print(f"=> Theta(G_678) >= {total ** 0.5:.6f};  Theta(G_710) = 32 + Theta(G_678) >= {32 + total ** 0.5:.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
