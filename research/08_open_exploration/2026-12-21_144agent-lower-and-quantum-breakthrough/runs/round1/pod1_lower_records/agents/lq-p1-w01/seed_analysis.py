#!/usr/bin/env python3
"""Seed analysis for d=5: Lovasz-field distribution, insertable points, deep voids.

Reads the read-only seed seeds/d5_M367.txt, performs an independent two-method
exact 0-conflict check, then computes
  B_I(x) = (1_I * K_box^{otimes 5})(x),  K_box = 1_{-1,0,1} on Z_7  (integer box count)
  L_I(x) = (1_I * W^{otimes 5})(x),       W = d_0 + c1 (d_1 + d_{-1}), c1 = 1/(2 cos(pi/7))
and the void structure.  Writes output_seed_analysis.json and .txt.
"""
import json
import math
from collections import Counter, deque
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED = CAMPAIGN / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
SHIFTS_1D = (-1, 0, 1)
SHIFTS = [s for s in np.ndindex((3,) * D)]
SHIFTS = [tuple(x - 1 for x in s) for s in SHIFTS]


def parse_seed(path):
    pts = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        vals = [int(v) for v in line.split()]
        assert len(vals) == D, (path, raw)
        assert all(0 <= v <= 6 for v in vals), (path, raw)
        pts.append(tuple(vals))
    return pts


def encode(p):
    idx = 0
    for v in p:
        idx = idx * 7 + v
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def cyc_dist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


# ---------------------------------------------------------------- verification
def verify_bitmask(pts):
    """Method A: exact big-integer bitmask membership over all 242 forbidden shifts."""
    occ = 0
    for p in pts:
        occ |= 1 << encode(p)
    assert occ.bit_count() == len(pts), "duplicate points"
    bad = []
    for p in pts:
        for s in SHIFTS:
            if s == (0,) * D:
                continue
            q = tuple((p[i] + s[i]) % 7 for i in range(D))
            if (occ >> encode(q)) & 1:
                bad.append((p, q, s))
    return bad


def verify_direct(pts):
    """Method B: pairwise direct cyclic-coordinate / Chebyshev conflict test."""
    bad = []
    n = len(pts)
    for i in range(n):
        a = pts[i]
        for j in range(i + 1, n):
            b = pts[j]
            if all(cyc_dist(a[k], b[k]) <= 1 for k in range(D)):
                bad.append((a, b))
    return bad


def field_arrays(pts):
    X = np.zeros((7,) * D, dtype=np.int64)
    for p in pts:
        X[p] = 1
    # unweighted box count: tensor product of (shift-1 + id + shift+1), exact int
    B = X.copy()
    for ax in range(D):
        B = np.roll(B, 1, ax) + B + np.roll(B, -1, ax)
    # weighted Lovasz field
    L = X.astype(np.float64)
    for ax in range(D):
        L = C1 * np.roll(L, 1, ax) + L + C1 * np.roll(L, -1, ax)
    return B, L


def quantiles_str(arr, qs=(0, 1, 5, 25, 50, 75, 95, 99, 100)):
    a = np.sort(arr.ravel())
    out = {}
    for q in qs:
        pos = (len(a) - 1) * q / 100.0
        lo = int(math.floor(pos))
        hi = int(math.ceil(pos))
        val = a[lo] if lo == hi else a[lo] + (a[hi] - a[lo]) * (pos - lo)
        out[str(q)] = float(val)
    return out


def connected_components(points):
    """Connected components under Chebyshev cyclic distance <= 1 (King's graph)."""
    ptset = set(points)
    seen = set()
    comps = []
    offs = [s for s in SHIFTS if s != (0,) * D]
    for p in points:
        if p in seen:
            continue
        comp = []
        dq = deque([p])
        seen.add(p)
        while dq:
            u = dq.popleft()
            comp.append(u)
            for s in offs:
                v = tuple((u[i] + s[i]) % 7 for i in range(D))
                if v in ptset and v not in seen:
                    seen.add(v)
                    dq.append(v)
        comps.append(comp)
    return comps


def stabilizer_info(pts):
    ptset = set(pts)
    # translation stabilizer
    trans = []
    for t in np.ndindex((7,) * D):
        if all(tuple((p[i] + t[i]) % 7 for i in range(D)) in ptset for p in pts):
            trans.append(t)
    # sign flips fixing I (no translation)
    signs = []
    for smask in range(1 << D):
        s = tuple(1 if (smask >> i) & 1 else -1 for i in range(D))
        if all(tuple((s[i] * p[i]) % 7 for i in range(D)) in ptset for p in pts):
            signs.append(s)
    # coordinate perms fixing I
    perms = []
    from itertools import permutations
    for perm in permutations(range(D)):
        if all(tuple(p[perm[i]] for i in range(D)) in ptset for p in pts):
            perms.append(perm)
    # combined (sign,perm) mapping I onto a translate of I
    affine_trans = []
    for smask in range(1 << D):
        s = tuple(1 if (smask >> i) & 1 else -1 for i in range(D))
        for perm in permutations(range(D)):
            fp = [tuple((s[i] * p[perm[i]]) % 7 for i in range(D)) for p in pts]
            # candidate translations from image of first point to any point of I
            base = fp[0]
            fset = set(fp)
            for y in pts:
                t = tuple((y[i] - base[i]) % 7 for i in range(D))
                if all(tuple((q[i] + t[i]) % 7 for i in range(D)) in ptset for q in fset):
                    affine_trans.append({"sign": s, "perm": perm, "t": t})
                    break
    return {"translations": [list(t) for t in trans],
            "sign_flips_fixing": [list(s) for s in signs],
            "coordinate_perms_fixing": [list(p) for p in perms],
            "affine_maps_onto_I_count": len(affine_trans),
            "affine_maps": affine_trans[:200]}


def main():
    pts = parse_seed(SEED)
    out = {}
    out["seed"] = str(SEED.relative_to(CAMPAIGN))
    out["d"] = D
    out["M_seed"] = len(pts)
    out["distinct"] = len(set(pts))
    # exact double verification of seed
    badA = verify_bitmask(pts)
    badB = verify_direct(pts)
    out["seed_verification"] = {
        "method_A_bitmask_conflicts": len(badA),
        "method_B_direct_conflicts": len(badB),
        "zero_conflict": (len(badA) == 0 and len(badB) == 0),
    }
    out["baseline"] = {
        "certified_baseline": 3.2588407547461085,
        "seed_rate_M367": 367.0 ** (1.0 / D),
        "target_M": 368,
        "target_rate_M368": 368.0 ** (1.0 / D),
        "beats_certified_baseline": 368.0 ** (1.0 / D) > 3.2588407547461085,
    }
    out["definitions"] = {
        "K_box": "indicator of {-1,0,1} on Z_7",
        "B_I": "(1_I * K_box^{otimes 5})(x) = # points of I in x + {-1,0,1}^5",
        "c1": C1,
        "c1_exact": "1/(2 cos(pi/7))",
        "W": "delta_0 + c1 (delta_1 + delta_-1); same support {-1,0,1}",
        "L_I": "(1_I * W^{otimes 5})(x) weighted Lovasz field",
        "mean_L_theory": len(pts) * (1.0 + 2.0 * C1) ** D / N,
        "mean_B_theory": len(pts) * (3.0 ** D) / N,
        "theta_C7": 7.0 / (1.0 + 2.0 * C1),
        "theta_C7_pow_d": (7.0 / (1.0 + 2.0 * C1)) ** D,
        "exp143_exp144": "absent from checkout; only COMMON_BRIEF.md mentions them",
    }
    B, L = field_arrays(pts)
    # sanity: exact identities
    assert int(B.sum()) == len(pts) * 3 ** D
    assert all(int(B[p]) == 1 for p in pts)
    assert all(abs(float(L[p]) - 1.0) < 1e-12 for p in pts)
    out["B_stats"] = {
        "min": int(B.min()), "max": int(B.max()),
        "mean": float(B.mean()), "var": float(B.var()), "std": float(B.std()),
        "histogram": {str(k): int(v) for k, v in sorted(Counter(B.ravel().tolist()).items())},
        "quantiles": quantiles_str(B),
    }
    out["L_stats"] = {
        "min": float(L.min()), "max": float(L.max()),
        "mean": float(L.mean()), "var": float(L.var()), "std": float(L.std()),
        "quantiles": quantiles_str(L),
        "counts_below": {str(t): int((L < t).sum()) for t in
                         (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)},
        "counts_at_least_1_eps": int((L >= 1.0 - 1e-9).sum()),
        "L_on_I_all_1": bool(all(abs(float(L[p]) - 1.0) < 1e-12 for p in pts)),
        "B1_points_count": int((B == 1).sum()),
        "B1_points_in_I": len(pts),
        "B1_points_external": int((B == 1).sum()) - len(pts),
    }
    # insertable points: B==0  <=>  L==0
    ins_mask = B == 0
    ins_idx = np.flatnonzero(ins_mask.ravel())
    ins_pts = [decode(int(i)) for i in ins_idx]
    assert all(abs(float(L[p])) < 1e-15 for p in ins_pts)
    out["insertable"] = {"count": len(ins_pts), "points": [list(p) for p in ins_pts]}
    # deep voids L < 0.7
    deep_mask = L < 0.7
    deep_idx = np.flatnonzero(deep_mask.ravel())
    deep_pts = [decode(int(i)) for i in deep_idx]
    out["deep_voids_0.7"] = {"count": len(deep_pts)}
    # type profile of each deep void: n_h = # of points of I in box at Hamming weight h
    # For each void x, enumerate its 242 box neighbors and classify by Hamming weight.
    def void_profile(x):
        prof = Counter()
        by_h = {}
        for s in SHIFTS:
            if s == (0,) * D:
                continue
            y = tuple((x[i] + s[i]) % 7 for i in range(D))
            if B[y] and tuple(y) in set_pts:
                h = sum(1 for v in s if v != 0)
                prof[h] += 1
                by_h.setdefault(h, []).append((y, s))
        return prof, by_h
    set_pts = set(pts)
    deep_records = []
    for x in deep_pts:
        prof, by_h = void_profile(x)
        deep_records.append({
            "x": list(x),
            "L": float(L[x]),
            "B": int(B[x]),
            "n_h": {str(h): int(prof.get(h, 0)) for h in range(1, D + 1)},
            "points_by_h": {str(h): [list(y) for (y, _s) in v] for h, v in sorted(by_h.items())},
        })
    # profile-type histogram (n1..n5) among deep voids
    type_hist = Counter(tuple(r["n_h"][str(h)] for h in range(1, D + 1)) for r in deep_records)
    out["deep_voids_0.7"].update({
        "threshold": 0.7,
        "type_histogram_n1_to_n5": {"x".join(map(str, k)): int(v) for k, v in sorted(type_hist.items())},
        "records": deep_records,
    })
    # also list zero-field insertable points profile counts
    ins_records = []
    for x in ins_pts:
        prof, _ = void_profile(x)
        ins_records.append({"x": list(x), "B": int(B[x]), "L": float(L[x]),
                            "n_h": {str(h): int(prof.get(h, 0)) for h in range(1, D + 1)}})
    out["insertable"]["records"] = ins_records
    # connected components of the deep void set (Chebyshev adjacency)
    comps = connected_components(deep_pts)
    out["deep_voids_0.7"]["components_count"] = len(comps)
    out["deep_voids_0.7"]["components_sizes"] = sorted([len(c) for c in comps], reverse=True)[:50]
    out["deep_voids_0.7"]["components"] = [[list(p) for p in c] for c in comps[:50]]
    # void orbits under the stabilizer of I: compute stabilizer, then orbits of deep voids
    stab = stabilizer_info(pts)
    out["stabilizer"] = stab
    # build group generators from affine maps onto I: apply map g(x)=perm/sign then +t
    gens = []
    for rec in stab["affine_maps"]:
        s, perm, t = rec["sign"], rec["perm"], rec["t"]
        def make_g(s=s, perm=perm, t=t):
            return lambda x: tuple((s[i] * x[perm[i]] + t[i]) % 7 for i in range(D))
        gens.append(make_g())
    deep_set = set(deep_pts)
    # orbit partition by closure under gens
    remaining = set(deep_pts)
    orbits = []
    while remaining:
        root = next(iter(remaining))
        orb = {root}
        dq = deque([root])
        while dq:
            u = dq.popleft()
            for g in gens:
                v = g(u)
                if v in deep_set and v not in orb:
                    orb.add(v)
                    dq.append(v)
        remaining -= orb
        orbits.append(sorted(orb))
    out["deep_voids_0.7"]["orbits_under_stabilizer"] = {
        "group_order": len(gens),
        "orbit_count": len(orbits),
        "orbit_sizes": sorted([len(o) for o in orbits], reverse=True),
        "orbits": [[list(p) for p in o] for o in orbits[:50]],
    }
    ins_set = set(ins_pts)
    remaining = set(ins_pts)
    orbits = []
    while remaining:
        root = next(iter(remaining))
        orb = {root}
        dq = deque([root])
        while dq:
            u = dq.popleft()
            for g in gens:
                v = g(u)
                if v in ins_set and v not in orb:
                    orb.add(v)
                    dq.append(v)
        remaining -= orb
        orbits.append(sorted(orb))
    out["insertable"]["orbits_under_stabilizer"] = {
        "orbit_count": len(orbits),
        "orbit_sizes": sorted([len(o) for o in orbits], reverse=True),
        "orbits": [[list(p) for p in o] for o in orbits[:50]],
    }
    # summary also as text
    lines = []
    lines.append("d=5 M=367 seed analysis (lq-p1-w01)")
    lines.append("=" * 60)
    lines.append(f"seed file: {out['seed']}")
    lines.append(f"M={len(pts)} distinct={len(set(pts))}")
    lines.append(f"seed zero-conflict: A(bitmask)={len(badA)} conflicts, B(direct)={len(badB)} conflicts")
    lines.append(f"certified baseline={out['baseline']['certified_baseline']}; "
                 f"367^(1/5)={out['baseline']['seed_rate_M367']:.12f}; "
                 f"368^(1/5)={out['baseline']['target_rate_M368']:.12f} "
                 f"(beats={out['baseline']['beats_certified_baseline']})")
    lines.append(f"c1={C1!r}; theta(C7)={out['definitions']['theta_C7']!r}; "
                 f"theta^5={out['definitions']['theta_C7_pow_d']!r}")
    lines.append("")
    lines.append("Unweighted box-count field B_I (K_box=1_{-1,0,1}) over Z_7^5:")
    lines.append(f"  min={B.min()} max={B.max()} mean={B.mean():.9f} var={B.var():.9f} std={B.std():.9f}")
    lines.append(f"  histogram: {out['B_stats']['histogram']}")
    lines.append(f"  quantiles: {out['B_stats']['quantiles']}")
    lines.append("")
    lines.append("Weighted Lovasz field L_I (W=delta_0+c1(delta_1+delta_-1)) over Z_7^5:")
    lines.append(f"  min={L.min():.12f} max={L.max():.12f} mean={L.mean():.12f} "
                 f"var={L.var():.12f} std={L.std():.12f}")
    lines.append(f"  mean theory |I|(1+2c1)^5/7^5={out['definitions']['mean_L_theory']:.12f}")
    lines.append(f"  quantiles: {json.dumps(out['L_stats']['quantiles'])}")
    lines.append(f"  counts below: {out['L_stats']['counts_below']}")
    lines.append(f"  L=1 on I: {out['L_stats']['L_on_I_all_1']}; count L>=1-1e-9: {out['L_stats']['counts_at_least_1_eps']}")
    lines.append("")
    lines.append(f"Insertable points (B=0 <=> L=0): {len(ins_pts)}")
    for r in ins_records:
        lines.append(f"  x={r['x']} n_h={r['n_h']}")
    lines.append("")
    lines.append(f"Deep voids L<0.7: {len(deep_pts)}  (includes all insertable points)")
    lines.append(f"  connected components (Chebyshev adjacency): {len(comps)} sizes={out['deep_voids_0.7']['components_sizes']}")
    lines.append(f"  type histogram n1..n5: {out['deep_voids_0.7']['type_histogram_n1_to_n5']}")
    for r in deep_records[:80]:
        lines.append(f"  x={r['x']} L={r['L']:.9f} B={r['B']} n_h={r['n_h']}")
    lines.append("")
    lines.append("Stabilizer of seed within (D_7)^5 x S_5:")
    lines.append(f"  translations: {len(stab['translations'])}; sign flips fixing: {len(stab['sign_flips_fixing'])}; "
                 f"coordinate perms fixing: {len(stab['coordinate_perms_fixing'])}; affine maps onto I: {stab['affine_maps_onto_I_count']}")
    lines.append(f"  deep void orbits under stabilizer: group_order={out['deep_voids_0.7']['orbits_under_stabilizer']['group_order']} "
                 f"orbit_count={out['deep_voids_0.7']['orbits_under_stabilizer']['orbit_count']} "
                 f"orbit_sizes={out['deep_voids_0.7']['orbits_under_stabilizer']['orbit_sizes']}")
    lines.append(f"  insertable orbits: {out['insertable']['orbits_under_stabilizer']['orbit_count']} "
                 f"sizes={out['insertable']['orbits_under_stabilizer']['orbit_sizes']}")
    text = "\n".join(lines) + "\n"
    (HERE / "output_seed_analysis.txt").write_text(text)
    with open(HERE / "output_seed_analysis.json", "w") as f:
        json.dump(out, f, indent=1)
    print(text)


if __name__ == "__main__":
    main()
