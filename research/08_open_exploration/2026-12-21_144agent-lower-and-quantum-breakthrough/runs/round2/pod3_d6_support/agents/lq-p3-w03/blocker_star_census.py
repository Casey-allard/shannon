"""Exact blocker-count census and single-point star-release over unique-blocker
vertices for the d6 M=1120 witness.

For every vertex v in Z7^6 define blockers(v) = { p in S : v in N[p] } = S ∩ N[v]
(closed cyclic L_inf<=1 neighbourhood).  Census = histogram of |blockers(v)|.

Single-point star release: for each p in S let
  U_p = { v not in S : blockers(v) == {p} } (unique-blocker vertices).
Removing p unlocks exactly {p} ∪ U_p.  Solve the exact MIS of that tiny conflict
graph; gain = MIS_size - 1.  Any gain > 0 yields a verified witness M > 1120.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter, defaultdict

import numpy as np

from exact_utils import (BASE_WITNESS, HERE, load_witness, verify_two_methods,
                         sha256_file, make_witness_dict, beats_certified_baseline)

D6 = 6
N = 7 ** 6
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D6)), dtype=np.int64)
PW = (7 ** np.arange(D6)).astype(np.int64)
DIG = np.empty((N, D6), dtype=np.int8)
for j in range(D6):
    DIG[:, j] = (np.arange(N) // (7 ** j)) % 7


def conflict_bits(u, v):
    a = DIG[u].astype(np.int16)
    b = DIG[v].astype(np.int16)
    d = np.abs(a - b)
    return bool(np.all(np.minimum(d, 7 - d) <= 1))


def mis_small_exact(verts):
    """Exact MIS on a tiny graph via exhaustive branch and bound."""
    n = len(verts)
    if n == 0:
        return []
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if conflict_bits(verts[i], verts[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    best = [0, 0]

    def rec(avail, chosen):
        if avail == 0:
            if chosen.bit_count() > best[0]:
                best[0] = chosen.bit_count()
                best[1] = chosen
            return
        if chosen.bit_count() + avail.bit_count() <= best[0]:
            return
        v = (avail & -avail).bit_length() - 1
        rec(avail & ~(1 << v) & ~adj[v], chosen | (1 << v))
        rec(avail & ~(1 << v), chosen)

    rec((1 << n) - 1, 0)
    return [verts[i] for i in range(n) if (best[1] >> i) & 1]


def main():
    w, pts = load_witness(BASE_WITNESS)
    pts_arr = np.asarray(pts, dtype=np.int64)
    M = len(pts)
    assert M == 1120
    vb = verify_two_methods(pts, D6)
    assert vb["both_ok"]
    idx = pts_arr @ PW
    S = set(int(v) for v in idx)

    # Exact census: increment blocker counts on all 3^6 closed-neighbourhood cells.
    count = np.zeros(N, dtype=np.int16)
    for v in idx:
        nb = ((DIG[v].astype(np.int64) + OFFS) % 7) @ PW
        count[nb] += 1
    vals, cnts = np.unique(count, return_counts=True)
    census = [{"blockers": int(v), "vertices": int(c)} for v, c in zip(vals, cnts)]
    count0 = int((count == 0).sum())
    count1_idx = np.nonzero(count == 1)[0]
    inS_count1 = sum(1 for v in idx if int(count[int(v)]) == 1)
    unique_nonS = [int(u) for u in count1_idx if int(u) not in S]
    assert count0 == 0, "witness is not maximal: unblocked vertex exists"
    assert inS_count1 == M

    # Assign each unique non-S vertex to its unique blocking point in S.
    owner = defaultdict(list)
    for u in unique_nonS:
        du = DIG[u].astype(np.int64)
        found = None
        for off in OFFS:
            q = (du + off) % 7
            qi = int(q @ PW)
            if qi in S:
                found = qi
                break
        assert found is not None
        owner[found].append(u)

    unique_per_blocker_hist = Counter(len(v) for v in owner.values())
    stars = []
    improving = []
    for p in sorted(S):
        us = owner.get(p, [])
        if not us:
            # MIS of {p} alone is 1; no unique blockers to unlock.
            continue
        verts = [p] + us
        mm = mis_small_exact(verts)
        gain = len(mm) - 1
        rec = {"blocker_index": int(p), "unique_vertices": [int(u) for u in us],
               "star_size": len(verts), "mis_size": len(mm), "gain": int(gain),
               "mis_vertices": [int(v) for v in mm]}
        stars.append(rec)
        if gain > 0:
            improving.append(rec)

    result = {
        "agent": "lq-p3-w03",
        "task": "blocker_count_census_and_single_point_star_release_d6_M1120",
        "base_witness": str(BASE_WITNESS),
        "base_witness_file_sha256": sha256_file(BASE_WITNESS),
        "base_M": M,
        "base_sha256_points": vb["sha256_points"],
        "base_two_methods_ok": True,
        "census": census,
        "count0_vertices": count0,
        "count1_total": int(len(count1_idx)),
        "count1_in_S": int(inS_count1),
        "unique_nonS_vertices": len(unique_nonS),
        "blockers_with_unique_vertices": len(owner),
        "unique_per_blocker_histogram": {str(k): int(v) for k, v in sorted(unique_per_blocker_hist.items())},
        "blockers_with_zero_unique": int(M - len(owner)),
        "num_stars_solved": len(stars),
        "star_mis_size_histogram": {str(k): int(sum(1 for s in stars if s["mis_size"] == k))
                                     for k in sorted(set(s["mis_size"] for s in stars))},
        "max_gain": int(max((s["gain"] for s in stars), default=0)),
        "num_improving": len(improving),
        "improving": improving,
        "stars": stars,
        "any_improvement": bool(improving),
    }
    if improving:
        # Build one improved witness by replacing the blocker with the star MIS.
        rec = improving[0]
        p = rec["blocker_index"]
        mm = rec["mis_vertices"]
        new_idx = [int(v) for v in idx if int(v) != p] + [int(v) for v in mm]
        full = [tuple(int(x) for x in DIG[v]) for v in new_idx]
        vfull = verify_two_methods(full, D6)
        assert vfull["both_ok"]
        wd = make_witness_dict(
            full, D6, f"lq-p3-w03-d6-M{len(full)}-star-v1",
            "single-point star release over unique-blocker vertices from d6 M1120",
            {"base_witness_sha256": sha256_file(BASE_WITNESS),
             "blocker_index": p, "star_mis_size": len(mm)})
        wpath = HERE / f"witness_d6_M{len(full)}_star.json"
        wpath.write_text(json.dumps(wd, indent=1) + "\n")
        result["witness_path"] = wpath.name
        result["witness_file_sha256"] = sha256_file(wpath)
        result["full_M"] = len(full)
        result["beats_certified_baseline"] = beats_certified_baseline(len(full), D6)
    out = HERE / "blocker_star_census.json"
    out.write_text(json.dumps(result, indent=2) + "\n")
    print("census:", census)
    print("count0:", count0, "count1_total:", len(count1_idx), "inS:", inS_count1,
          "unique_nonS:", len(unique_nonS))
    print("blockers_with_unique:", len(owner), "hist:", dict(sorted(unique_per_blocker_hist.items())),
          "zero-unique:", M - len(owner))
    print("stars:", len(stars), "mis_hist:", result["star_mis_size_histogram"],
          "max_gain:", result["max_gain"], "improving:", len(improving))
    print("wrote", out.name)


if __name__ == "__main__":
    main()
