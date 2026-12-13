#!/usr/bin/env python3
r"""
Stage 32 Phase 2 — Track 32-2 (Spark S2 Export for Track 32-3)
Exports exact coupled RS[m, s]_7 and no-diagonal GRS[m, 2]_7 toy graphs
(generators, parity checks, exact edge lists E_H \ {0} in H-coords and F_7^{2m})
to rs_toys_export.json for cross-track 3-point / Lasserre-2 / exact-alpha testing.
"""
import json
import os
from itertools import product
import numpy as np


def build_grs_toy(name, m, s, col_mult=None):
    eval_pts = list(range(m))
    G_rs = np.array([[pow(int(a), j, 7) for a in eval_pts] for j in range(s)], dtype=np.int64) % 7
    if col_mult is not None:
        G_rs = (G_rs * np.array(col_mult, dtype=np.int64)[None, :]) % 7
    dim_H = m + s
    # Basis of H = H_0^m + Q in F_7^{2m}, where H_0 = <(1, 3)> <= F_7^2 (pi(a, b) = a + 2b mod 7)
    G_H = np.zeros((dim_H, 2 * m), dtype=np.int64)
    for i in range(m):
        G_H[i, 2 * i] = 1
        G_H[i, 2 * i + 1] = 3
    for j in range(s):
        for i in range(m):
            G_H[m + j, 2 * i] = G_rs[j, i]

    # Single-block coset edges E0[u] = {h_coord in F_7 : (u, 0) + h_coord*(1, 3) in {0, 1, 6}^2}
    E0 = {u: [] for u in range(7)}
    for a in [0, 1, 6]:
        for b in [0, 1, 6]:
            u = (a + 2 * b) % 7
            h_coord = (5 * b) % 7
            assert (u + h_coord) % 7 == a and (3 * h_coord) % 7 == b
            E0[u].append(h_coord)

    edges_H = []
    for c in product(range(7), repeat=s):
        if all(x == 0 for x in c):
            continue
        q = [(sum(c[j] * int(G_rs[j, i]) for j in range(s))) % 7 for i in range(m)]
        for hs in product(*(E0[u] for u in q)):
            edges_H.append(list(hs) + list(c))
    E_arr = np.array(edges_H, dtype=np.int64)
    Y = (E_arr @ G_H) % 7
    assert np.all((Y == 0) | (Y == 1) | (Y == 6))
    assert np.all(np.any(Y != 0, axis=1))

    return {
        "name": name,
        "m": m,
        "s": s,
        "n_ambient": 2 * m,
        "dim_H": dim_H,
        "order_H": int(7 ** dim_H),
        "H0_gen": [1, 3],
        "H0_syndrome": [1, 2],
        "eval_pts": eval_pts,
        "col_mult": col_mult if col_mult is not None else [1] * m,
        "G_rs": G_rs.tolist(),
        "G_H": G_H.tolist(),
        "num_nonzero_edges": int(len(edges_H)),
        "edges_H_coords": edges_H,
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "rs_toys_export.json")
    specs = [
        ("RS_4_1_diag", 4, 1, None),
        ("RS_5_1_diag", 5, 1, None),
        ("RS_3_2", 3, 2, None),
        ("RS_4_2", 4, 2, None),
        ("RS_5_2", 5, 2, None),
        ("RS_6_2", 6, 2, None),
        ("RS_7_2", 7, 2, None),
        ("RS_4_3", 4, 3, None),
        ("GRS_nodiag_4_2", 4, 2, [1, 2, 3, 1]),
        ("GRS_nodiag_5_2", 5, 2, [1, 2, 3, 1, 2]),
        ("GRS_nodiag_6_2", 6, 2, [1, 2, 3, 1, 2, 3]),
    ]
    toys = [build_grs_toy(*sp) for sp in specs]
    payload = {
        "description": "Exact coupled RS[m,s]_7 and no-diagonal GRS[m,2]_7 Cayley graphs G_H = Cay(H, E_H\\0) for Stage 32 Spark S2 (Track 32-2 <-> Track 32-3).",
        "H0_info": "H_0 = <(1,3)> <= F_7^2, pi(a,b) = a + 2b mod 7, |E0(u)| = {0:1, 1:2, 2:1, 3:1, 4:1, 5:1, 6:2}, bar_theta^2 = 4.451747.",
        "toys": {t["name"]: t for t in toys},
    }
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"Exported {len(toys)} exact RS/GRS toys to {out_path} ({os.path.getsize(out_path)/1024:.1f} KB)")
    for t in toys:
        print(f"  {t['name']:16s}: dim={t['dim_H']}, |H|={t['order_H']:10d}, |E\\0|={t['num_nonzero_edges']}")


if __name__ == "__main__":
    main()
