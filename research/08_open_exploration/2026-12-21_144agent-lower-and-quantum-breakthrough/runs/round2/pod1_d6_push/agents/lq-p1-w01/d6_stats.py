#!/usr/bin/env python3
"""Round-2 d=6: verify START M=1120 and compute Lovasz-field / deep-void stats."""
import json
import math
from collections import Counter, deque
from itertools import combinations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parents[1]              # .../runs/round2/pod1_d6_push
R2ROOT = HERE.parents[4]          # campaign root .../2026-12-21_144agent...
START = R2 / "START_d6_M1120.json"
D = 6
N = 7 ** D
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
SHIFT_ARR = np.array([v for v in product((-1, 0, 1), repeat=D)], dtype=np.int64)
WFLAT = np.array([C1 ** int(np.count_nonzero(s)) for s in SHIFT_ARR], dtype=np.float64)
TAPS_W = {-1: C1, 0: 1.0, 1: C1}


def load_witness(path):
    obj = json.loads(Path(path).read_text())
    pts = [tuple(int(v) for v in p) for p in obj["points"]]
    return obj, pts


def flat_of(p):
    return int(np.array(p, dtype=np.int64) @ POW7)


def coord_of(flat):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = flat % 7
        flat //= 7
    return tuple(out)


def verify_two_methods(pts):
    M = len(pts)
    res = {"M": M, "distinct": len(set(pts))}
    # -------- Method A: exact big-integer bit rotation (729 shifted copies)
    A = 0
    for p in pts:
        A |= 1 << flat_of(p)
    res["bit_count_eq_M"] = (A.bit_count() == M)
    masks = []
    for axis in range(D):
        stride = 7 ** (D - 1 - axis)
        block = 7 * stride
        pattern = ((1 << N) - 1) // ((1 << block) - 1)
        base = (1 << stride) - 1
        masks.append([pattern * (base << (r * stride)) for r in range(7)])

    def shift_coord(V, axis, s):
        if s == 0:
            return V
        stride = 7 ** (D - 1 - axis)
        out = 0
        for r in range(7):
            part = V & masks[axis][r]
            if not part:
                continue
            delta = (((r + s) % 7) - r) * stride
            if delta > 0:
                out |= part << delta
            else:
                out |= part >> (-delta)
        return out

    variants = [A]
    for axis in range(D):
        nxt = []
        for V in variants:
            nxt.append(V)
            nxt.append(shift_coord(V, axis, 1))
            nxt.append(shift_coord(V, axis, -1))
        variants = nxt
    # variants[0] is A itself (all zero shifts) if ordering keeps it first
    conflicts_A = sum(1 for V in variants[1:] if (A & V) != 0)
    res["method_A_rotation_conflicting_shifts"] = int(conflicts_A)
    res["method_A_total_shifts_checked"] = len(variants) - 1
    # -------- Method B: direct pairwise cyclic Chebyshev via numpy integer arithmetic
    P = np.array(pts, dtype=np.int16)
    conflict_pairs = 0
    # chunk rows to bound memory
    for i0 in range(0, M, 256):
        chunk = P[i0:i0 + 256]
        diff = (chunk[:, None, :] - P[None, :, :]) % 7
        cd = np.minimum(diff, 7 - diff)
        conf = np.all(cd <= 1, axis=2)
        # count pairs with j>i, exclude diagonal i==j
        rows = np.arange(i0, i0 + len(chunk))[:, None]
        cols = np.arange(M)[None, :]
        conf &= (cols > rows)
        conflict_pairs += int(conf.sum())
    res["method_B_direct_conflict_pairs"] = conflict_pairs
    res["zero_conflict"] = (conflicts_A == 0 and conflict_pairs == 0 and res["distinct"] == M)
    from fractions import Fraction
    base = Fraction("3.2588407547461085")
    res["rate_M_pow_1_over_d"] = float(M) ** (1.0 / D)
    res["exact_M_gt_baseline_pow_d"] = bool(Fraction(M) > base ** D)
    return res


def fields(pts):
    X = np.zeros((7,) * D, dtype=np.float64)
    for p in pts:
        X[p] = 1.0
    B = X.astype(np.int64)
    for ax in range(D):
        B = np.roll(B, 1, ax) + B + np.roll(B, -1, ax)
    L = X.copy()
    for ax in range(D):
        L = C1 * np.roll(L, 1, ax) + L + C1 * np.roll(L, -1, ax)
    return B, L


def quantiles(arr, qs=(0, 1, 5, 25, 50, 75, 95, 99, 100)):
    a = np.sort(np.asarray(arr).ravel())
    out = {}
    for q in qs:
        pos = (len(a) - 1) * q / 100.0
        lo = int(math.floor(pos))
        hi = int(math.ceil(pos))
        out[str(q)] = float(a[lo] if lo == hi else a[lo] + (a[hi] - a[lo]) * (pos - lo))
    return out


def main():
    obj, pts = load_witness(START)
    out = {}
    out["start_file"] = str(START.relative_to(R2ROOT))
    out["witness_id"] = obj.get("witness_id")
    out["source_meta"] = {k: v for k, v in obj.items() if k not in ("points",)}
    out["verification"] = verify_two_methods(pts)
    out["c1"] = C1
    out["theta_C7"] = 7.0 / (1.0 + 2.0 * C1)
    out["theta6"] = out["theta_C7"] ** D
    M = len(pts)
    B, L = fields(pts)
    assert int(B.sum()) == M * 3 ** D
    assert all(int(B[p]) == 1 for p in pts)
    assert all(abs(float(L[p]) - 1.0) < 1e-11 for p in pts)
    out["B_stats"] = {
        "min": int(B.min()), "max": int(B.max()),
        "mean": float(B.mean()), "var": float(B.var()), "std": float(B.std()),
        "histogram": {str(k): int(v) for k, v in sorted(Counter(B.ravel().tolist()).items())},
        "quantiles": quantiles(B),
    }
    out["L_stats"] = {
        "min": float(L.min()), "max": float(L.max()),
        "mean": float(L.mean()), "var": float(L.var()), "std": float(L.std()),
        "mean_theory": M / out["theta6"],
        "quantiles": quantiles(L),
        "counts_below": {str(t): int((L < t).sum()) for t in
                         (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)},
        "counts_ge_1_minus_eps": int((L >= 1.0 - 1e-9).sum()),
    }
    Bflat = B.ravel()
    Lflat = L.ravel()
    # insertable points
    ins_idx = np.flatnonzero(Bflat == 0)
    ins_pts = [coord_of(int(i)) for i in ins_idx]
    out["insertable"] = {"count": len(ins_pts), "points": [list(p) for p in ins_pts[:500]]}
    # external B=1 points: map to unique neighbor p
    ptset = set(pts)
    pt_index = {p: i for i, p in enumerate(pts)}
    ext1 = []
    N1 = {}
    for i, p in enumerate(pts):
        nb = ((np.array(p, dtype=np.int64) + SHIFT_ARR) % 7) @ POW7
        vals = Bflat[nb]
        cand = nb[vals == 1]
        for f in cand:
            x = coord_of(int(f))
            if x == p or x in ptset:
                continue
            ext1.append((x, p))
            N1.setdefault(i, []).append(x)
    out["external_B1"] = {"count": len(ext1),
                          "points": [[list(x), list(p)] for x, p in ext1]}
    out["N1_per_point"] = {
        "max": max([len(v) for v in N1.values()], default=0),
        "histogram": {str(k): sum(1 for v in N1.values() if len(v) == k) for k in range(0, 8)},
        "points_with_N1": [{"p": list(pts[i]), "N1": [list(x) for x in v]} for i, v in N1.items()],
    }

    def is_conflict(a, b):
        return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(D))

    def exact_alpha(C):
        n = len(C)
        if n == 0:
            return 0
        adj = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if is_conflict(C[i], C[j]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        best = 0

        def color_bound(rem):
            # greedy coloring on induced subgraph of rem mask
            cols = []
            rr = rem
            verts = []
            while rr:
                lb = rr & -rr
                v = lb.bit_length() - 1
                rr ^= lb
                verts.append(v)
            for v in verts:
                placed = False
                for col in cols:
                    ok = True
                    for u in col:
                        if (adj[v] >> u) & 1:
                            ok = False
                            break
                    if ok:
                        col.append(v)
                        placed = True
                        break
                if not placed:
                    cols.append([v])
            return len(cols), verts, cols

        def rec(rem, size):
            nonlocal best
            if size > best:
                best = size
            if rem == 0:
                return
            k, verts, cols = color_bound(rem)
            if size + k <= best:
                return
            # branch on a vertex in smallest? use first color class vertex
            v = verts[0]
            # include v
            rec(rem & ~(1 << v) & ~adj[v], size + 1)
            # exclude v
            rec(rem & ~(1 << v), size)
        rec((1 << n) - 1, 0)
        return best

    # 1-removal analysis over bucket C_p = box-neighbors x with S(x)={p}
    one_res = []
    for i, p in enumerate(pts):
        nb = ((np.array(p, dtype=np.int64) + SHIFT_ARR) % 7) @ POW7
        C = []
        for f in nb:
            x = coord_of(int(f))
            if int(Bflat[f]) == 1 and (x == p or x not in ptset):
                C.append(x)
        # C above = {p} + external unique-neighbor points
        a = exact_alpha(C)
        if a > 1:
            one_res.append({"p": list(p), "C_size": len(C), "alpha": a,
                            "C": [list(x) for x in C]})
    out["one_removal"] = {"max_improvement": max([r["alpha"] - 1 for r in one_res], default=0),
                          "count_alpha_gt_1": len(one_res),
                          "records": one_res[:50]}
    # deep voids
    deep_mask = L < 0.7
    deep_idx = np.flatnonzero(deep_mask.ravel())
    deep_pts = [coord_of(int(i)) for i in deep_idx]
    # type profile n_h for each void (points of I in box at Hamming weight h)
    inIflat = np.zeros(N, dtype=bool)
    for p in pts:
        inIflat[flat_of(p)] = True
    HAMMING_W = np.array([int(np.count_nonzero(s)) for s in SHIFT_ARR], dtype=np.int64)

    def void_types(x):
        nb = ((np.array(x, dtype=np.int64) + SHIFT_ARR) % 7) @ POW7
        sel = HAMMING_W[inIflat[nb]]
        bc = np.bincount(sel, minlength=D + 1)
        return tuple(int(bc[h]) for h in range(1, D + 1))

    type_hist = Counter()
    deep_records = []
    # To bound cost, compute type only if deep count <= 20000
    types = {}
    for x in deep_pts:
        t = void_types(x)
        types[x] = t
        type_hist[t] += 1
    out["deep_voids_0.7"] = {
        "count": len(deep_pts),
        "type_histogram": {"x".join(map(str, k)): int(v) for k, v in sorted(type_hist.items())},
        "coords": [list(p) for p in deep_pts[:2000]],
        "coords_total": len(deep_pts),
    }
    # connected components on deep voids via Chebyshev adjacency (cap on work)
    if len(deep_pts) <= 30000:
        deepset = set(deep_idx.tolist())
        seen = set()
        comps = []
        for f0 in deep_idx.tolist():
            if f0 in seen:
                continue
            dq = deque([f0])
            seen.add(f0)
            comp = []
            while dq:
                f = dq.popleft()
                comp.append(f)
                x = coord_of(int(f))
                nb = (((np.array(x, dtype=np.int64) + SHIFT_ARR) % 7) @ POW7).tolist()
                for g in nb:
                    if g in deepset and g not in seen:
                        seen.add(g)
                        dq.append(g)
            comps.append(comp)
        out["deep_voids_0.7"]["components_count"] = len(comps)
        out["deep_voids_0.7"]["components_sizes_top"] = sorted([len(c) for c in comps], reverse=True)[:50]
    # write json
    with open(HERE / "output_d6_stats.json", "w") as f:
        json.dump(out, f, indent=1)
    # text
    lines = []
    lines.append("Round-2 d=6 START M=1120 verification and field statistics (lq-p1-w01)")
    lines.append("=" * 70)
    lines.append(f"start: {out['start_file']}  witness_id={out['witness_id']}")
    v = out["verification"]
    lines.append(f"M={v['M']} distinct={v['distinct']} zero_conflict={v['zero_conflict']} "
                 f"A_conflicting_shifts={v['method_A_rotation_conflicting_shifts']} "
                 f"B_conflict_pairs={v['method_B_direct_conflict_pairs']}")
    lines.append(f"rate 1120^(1/6)={v['rate_M_pow_1_over_d']:.12f}; beats_baseline={v['exact_M_gt_baseline_pow_d']}")
    lines.append(f"c1={C1!r}; theta(C7)^6={out['theta6']:.6f}")
    lines.append("")
    lines.append("Unweighted box count B (K_box=1_{-1,0,1}); over 7^6=117649 points:")
    lines.append(f"  min={B.min()} max={B.max()} mean={out['B_stats']['mean']:.9f} var={out['B_stats']['var']:.9f} std={out['B_stats']['std']:.9f}")
    lines.append(f"  histogram: {json.dumps(out['B_stats']['histogram'])}")
    lines.append(f"  quantiles: {out['B_stats']['quantiles']}")
    lines.append("")
    lines.append("Weighted Lovasz field L (W=delta_0+c1(delta_1+delta_-1)):")
    lines.append(f"  min={L.min():.12f} max={L.max():.12f} mean={out['L_stats']['mean']:.12f} var={out['L_stats']['var']:.12f} std={out['L_stats']['std']:.12f}")
    lines.append(f"  mean_theory M/theta^6={out['L_stats']['mean_theory']:.12f}")
    lines.append(f"  quantiles: {json.dumps(out['L_stats']['quantiles'])}")
    lines.append(f"  counts below: {out['L_stats']['counts_below']}")
    lines.append("")
    lines.append(f"Insertable points B=0: {len(ins_pts)}")
    lines.append(f"External B=1 points: {len(ext1)}; N1 per point max={out['N1_per_point']['max']} hist={out['N1_per_point']['histogram']}")
    for x, p in ext1[:40]:
        lines.append(f"  x={list(x)} unique_neighbor={list(p)}")
    lines.append(f"1-removal: max_improvement={out['one_removal']['max_improvement']} count_alpha_gt_1={out['one_removal']['count_alpha_gt_1']}")
    lines.append("")
    lines.append(f"Deep voids L<0.7: {len(deep_pts)}")
    lines.append(f"  type histogram n1..n6: {out['deep_voids_0.7']['type_histogram']}")
    if "components_count" in out["deep_voids_0.7"]:
        lines.append(f"  components (Chebyshev adjacency): {out['deep_voids_0.7']['components_count']} sizes_top={out['deep_voids_0.7']['components_sizes_top']}")
    text = "\n".join(lines) + "\n"
    (HERE / "output_d6_stats.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
