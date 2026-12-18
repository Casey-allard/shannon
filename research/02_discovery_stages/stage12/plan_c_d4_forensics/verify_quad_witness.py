#!/usr/bin/env python3
"""
Standalone zero-float verifier & structural/Fourier forensic analyzer for C_7^{boxtimes 4} packings.
Workspace: /home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/
"""

import json
import math
import sys
from collections import Counter
from itertools import permutations, product


def is_c7_adj_or_eq(a: int, b: int) -> bool:
    d = abs(a - b)
    return d <= 1 or d == 6


def verify_quad_words(words, expected_size=None):
    """Exact zero-float pairwise independent set verifier on Z_7^4."""
    seen = set()
    pts = []
    for w in words:
        assert len(w) == 4, f"Bad tuple len: {w}"
        t = tuple(int(c) for c in w)
        for c in t:
            assert 0 <= c < 7, f"Coord out of range: {t}"
        assert t not in seen, f"Duplicate vertex: {t}"
        seen.add(t)
        pts.append(t)

    n = len(pts)
    if expected_size is not None:
        assert n == expected_size, f"Expected size {expected_size}, got {n}"

    pairs_checked = 0
    for i in range(n):
        u = pts[i]
        for j in range(i + 1, n):
            v = pts[j]
            pairs_checked += 1
            if all(is_c7_adj_or_eq(u[k], v[k]) for k in range(4)):
                raise AssertionError(f"Edge conflict between {u} and {v}")

    return pts, pairs_checked


def int_to_tuple(idx: int):
    w0 = idx // 343
    r = idx % 343
    w1 = r // 49
    r %= 49
    w2 = r // 7
    w3 = r % 7
    return (w0, w1, w2, w3)


def tuple_to_int(t):
    return ((t[0] * 7 + t[1]) * 7 + t[2]) * 7 + t[3]


def canon_d7(seq):
    n = len(seq)
    best = tuple(seq)
    for sh in range(n):
        f = tuple(seq[(sh + i) % n] for i in range(n))
        b = tuple(seq[(sh - i) % n] for i in range(n))
        if f < best:
            best = f
        if b < best:
            best = b
    return best


def compute_aut4_stab_and_canon(pts):
    """Exact canonical form and stabilizer order under D_7 wr S_4 (order 921,984).
    Note: translating one point to (0,0,0,0) reduces search to n * 16 * 24 = n * 384 ops.
    """
    n = len(pts)
    pts_sorted = sorted(pts)
    best = None
    stab = 0
    # Precompute all 16 sign combos and 24 axis perms
    perms = list(permutations(range(4)))
    signs = list(product([1, 6], repeat=4))
    for anchor in pts_sorted:
        ax0, ax1, ax2, ax3 = anchor
        diffs = [((p[0] - ax0) % 7, (p[1] - ax1) % 7, (p[2] - ax2) % 7, (p[3] - ax3) % 7) for p in pts_sorted]
        for perm in perms:
            p0, p1, p2, p3 = perm
            for sg in signs:
                s0, s1, s2, s3 = sg
                img = sorted(
                    ((s0 * d[p0]) % 7, (s1 * d[p1]) % 7, (s2 * d[p2]) % 7, (s3 * d[p3]) % 7)
                    for d in diffs
                )
                img_t = tuple(img)
                if best is None or img_t < best:
                    best = img_t
                    stab = 1
                elif img_t == best:
                    stab += 1
    return best, stab


def analyze_packing(pts, label=""):
    n = len(pts)
    pt_set = set(pts)
    # 1. Maximality & 1-blocked counts
    deg = {}
    free_verts = 0
    deg1_by_v = Counter()
    for w0, w1, w2, w3 in product(range(7), repeat=4):
        if (w0, w1, w2, w3) in pt_set:
            continue
        nbrs = []
        for p in pts:
            if (is_c7_adj_or_eq(w0, p[0]) and is_c7_adj_or_eq(w1, p[1]) and
                is_c7_adj_or_eq(w2, p[2]) and is_c7_adj_or_eq(w3, p[3])):
                nbrs.append(p)
        if len(nbrs) == 0:
            free_verts += 1
        elif len(nbrs) == 1:
            deg1_by_v[nbrs[0]] += 1

    # 2. Slice profiles, bands, overlaps along all 4 axes
    axis_info = []
    for ax in range(4):
        slices = [[] for _ in range(7)]
        for p in pts:
            rest = tuple(p[k] for k in range(4) if k != ax)
            slices[p[ax]].append(rest)
        counts = [len(s) for s in slices]
        bands = [counts[i] + counts[(i + 1) % 7] for i in range(7)]
        d2_ov = [len(set(slices[i]) & set(slices[(i + 2) % 7])) for i in range(7)]
        d3_ov = [len(set(slices[i]) & set(slices[(i + 3) % 7])) for i in range(7)]
        # Also count how many 10-bands each 2-slice band S_i U S_{i+1} has inside C_7^3!
        band_10s = []
        for i in range(7):
            B = set(slices[i]) | set(slices[(i + 1) % 7])
            b10_ax = []
            for sub_ax in range(3):
                sc = [0] * 7
                for v in B:
                    sc[v[sub_ax]] += 1
                b10_ax.append(sum(1 for t in range(7) if sc[t] + sc[(t + 1) % 7] == 10))
            band_10s.append(tuple(sorted(b10_ax)))
        axis_info.append({
            "axis": ax,
            "counts": counts,
            "canon_profile": list(canon_d7(counts)),
            "bands": bands,
            "canon_bands": list(canon_d7(bands)),
            "max_band": max(bands),
            "min_band": min(bands),
            "cnt33": sum(1 for b in bands if b == 33),
            "cnt32": sum(1 for b in bands if b == 32),
            "cnt31": sum(1 for b in bands if b == 31),
            "d2_overlap": d2_ov,
            "d3_overlap": d3_ov,
            "band_10s_per_3d_band": band_10s,
        })

    # 3. 2D Slabs (6 pairs of axes)
    slab_max = {}
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            grid = [[0] * 7 for _ in range(7)]
            for p in pts:
                grid[p[a1]][p[a2]] += 1
            slabs = [
                grid[i][j] + grid[(i + 1) % 7][j] + grid[i][(j + 1) % 7] + grid[(i + 1) % 7][(j + 1) % 7]
                for i in range(7) for j in range(7)
            ]
            slab_max[f"{a1},{a2}"] = {
                "max": max(slabs),
                "min": min(slabs),
                "cnt10": sum(1 for s in slabs if s == 10),
                "cnt9": sum(1 for s in slabs if s == 9),
            }

    # 4. Tubes (4 triples of axes -> alpha <= 3)
    tube_max = {}
    for free_ax in range(4):
        fixed_axes = [a for a in range(4) if a != free_ax]
        cnts = Counter()
        for p in pts:
            cnts[(p[fixed_axes[0]], p[fixed_axes[1]], p[fixed_axes[2]])] += 1
        tubes = []
        for i, j, k in product(range(7), repeat=3):
            tot = 0
            for di, dj, dk in product([0, 1], repeat=3):
                tot += cnts[((i + di) % 7, (j + dj) % 7, (k + dk) % 7)]
            tubes.append(tot)
        tube_max[f"free_{free_ax}"] = {
            "max": max(tubes),
            "cnt3": sum(1 for t in tubes if t == 3),
            "cnt2": sum(1 for t in tubes if t == 2),
        }

    # 5. Box-cliques (16-boxes)
    box_hist = Counter()
    for i0, i1, i2, i3 in product(range(7), repeat=4):
        cnt = 0
        for d0, d1, d2, d3 in product([0, 1], repeat=4):
            if ((i0 + d0) % 7, (i1 + d1) % 7, (i2 + d2) % 7, (i3 + d3) % 7) in pt_set:
                cnt += 1
        box_hist[cnt] += 1

    canon, stab = compute_aut4_stab_and_canon(pts)

    # 6. Exact DFT Fourier spectrum over Z_7^4 (grouped by D_7 wr S_4 frequency orbits)
    # Using exact complex DFT via math.cos/sin for inspection
    power_by_sig = Counter()
    mult_by_sig = Counter()
    w_arr = [tuple(p) for p in pts]
    for k0, k1, k2, k3 in product(range(7), repeat=4):
        re = 0.0
        im = 0.0
        for x0, x1, x2, x3 in w_arr:
            ang = 2.0 * math.pi * ((k0 * x0 + k1 * x1 + k2 * x2 + k3 * x3) % 7) / 7.0
            re += math.cos(ang)
            im -= math.sin(ang)
        p2 = re * re + im * im
        sig = tuple(sorted(min(k, 7 - k) for k in (k0, k1, k2, k3)))
        power_by_sig[sig] += p2
        mult_by_sig[sig] += 1

    total_p = sum(power_by_sig.values())  # should equal n * 2401
    top_fourier = sorted(
        [(sig, mult_by_sig[sig], power_by_sig[sig], 100.0 * power_by_sig[sig] / total_p) for sig in power_by_sig],
        key=lambda x: -x[2],
    )[:10]

    return {
        "label": label,
        "size": n,
        "stab_order": stab,
        "orbit_size": 921984 // stab,
        "free_vertices": free_verts,
        "deg1_min_max_mean": (
            min(deg1_by_v.get(p, 0) for p in pts),
            max(deg1_by_v.get(p, 0) for p in pts),
            sum(deg1_by_v.get(p, 0) for p in pts) / n,
        ),
        "box_hist": dict(sorted(box_hist.items())),
        "axes": axis_info,
        "slabs": slab_max,
        "tubes": tube_max,
        "total_fourier_l2": total_p,
        "top_fourier": top_fourier,
        "canon_hash": hash(canon),
    }


def main():
    wit1_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt"
    wit2_path = "/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json"

    with open(wit1_path) as f:
        idxs1 = [int(line.strip()) for line in f if line.strip()]
    words1 = [int_to_tuple(i) for i in idxs1]
    pts1, pc1 = verify_quad_words(words1, 108)

    with open(wit2_path) as f:
        data2 = json.load(f)
    pts2, pc2 = verify_quad_words(data2["words"], 108)

    print(f"Verified WIT_CAL4_d4_sz108.txt: {len(pts1)} pts, {pc1} pairs checked, 0 conflicts.")
    print(f"Verified witness_k4_108.json:   {len(pts2)} pts, {pc2} pairs checked, 0 conflicts.")

    a1 = analyze_packing(pts1, "WIT_CAL4_d4_sz108")
    a2 = analyze_packing(pts2, "witness_k4_108")

    c1, s1 = compute_aut4_stab_and_canon(pts1)
    c2, s2 = compute_aut4_stab_and_canon(pts2)
    print(f"Same Aut(C_7^4)-orbit? {c1 == c2} (stabs: {s1}, {s2})")

    for a in (a1, a2):
        print(f"\n=== {a['label']} (|Stab|={a['stab_order']}, free={a['free_vertices']}) ===")
        print(f"  16-box hist: {a['box_hist']} | deg1 range: {a['deg1_min_max_mean']}")
        for ax in a["axes"]:
            print(f"  ax{ax['axis']}: slices={ax['counts']} canon={ax['canon_profile']} bands={ax['bands']} "
                  f"d2ov={ax['d2_overlap']} b10s={ax['band_10s_per_3d_band']}")
        print(f"  slabs: {a['slabs']}")
        print(f"  tubes: {a['tubes']}")
        print(f"  top Fourier sigs (pct of {a['total_fourier_l2']:.0f}):")
        for sig, mult, pwr, pct in a["top_fourier"][:6]:
            print(f"    {sig} x{mult}: {pct:.2f}% (mean={pwr/mult:.2f})")


if __name__ == "__main__":
    main()
