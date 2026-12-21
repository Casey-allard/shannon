#!/usr/bin/env python3
"""Stage 01: audit all available packing atoms (dimensions 1..10).

- loads witnesses from the new campaign seeds (d5,d6,d8,d10), read-only prior
  campaign seeds (d4,d7,d9), and read-only prior small witnesses (d2 M10, d3 M33);
- d1 M3 constructed explicitly;
- independently checks exact independence of every atom with an exact int64
  numpy bucketed cyclic-Chebyshev checker (no floating point);
- computes alpha(C7^2)=10 and alpha(C7^3)=33 exactly with SciPy/HiGHS MILP
  (integrality 1, exact optimum status 0), confirming the two small atoms;
- writes atoms.json with hashes, sizes and independence details.
"""
import sys, json, time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C


def check_independent_fast(points, d, batch=128, k_override=None):
    """Exact bucketed independence check in int64 numpy arithmetic.

    Returns (ok, detail).  ok=True means zero confusable unordered pairs.
    """
    M = len(points)
    if M <= 1:
        return True, {"M": M}
    t0 = time.time()
    arr = np.array(points, dtype=np.int64)
    if len(set(map(tuple, points))) != M:
        return False, {"duplicate": True}
    k = k_override
    if k is None:
        max_k = min(d, 6)
        best = None
        for kk in range(1, max_k + 1):
            score = (3 ** kk) * (np.log2(max(M, 2)) + 1) + M * ((3.0 / 7.0) ** kk) * (d - kk + 1)
            if best is None or score < best[1]:
                best = (kk, score)
        k = best[0]
    pow7 = 7 ** np.arange(k, dtype=np.int64)
    keys = (arr[:, :k] * pow7[None, :]).sum(axis=1)
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    offs = np.asarray(list(__import__("itertools").product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = offs.shape[0]
    for start in range(0, M, batch):
        stop = min(start + batch, M)
        Q = arr[start:stop, :k]
        nk = (((Q[:, None, :] + offs[None, :, :]) % 7) * pow7[None, None, :]).sum(axis=2).ravel()
        left = np.searchsorted(sorted_keys, nk, side="left")
        right = np.searchsorted(sorted_keys, nk, side="right")
        counts = right - left
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        rows_local = sel // R
        pair_row = np.repeat(np.arange(start, stop, dtype=np.int64)[rows_local], cnt)
        starts = left[sel]
        cum = np.cumsum(cnt)
        prior = cum - cnt
        within = np.arange(int(cnt.sum()), dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_idx = order[cand_pos]
        if k < d:
            qrem = arr[pair_row, k:]
            crem = arr[cand_idx, k:]
            ad = np.abs(qrem - crem)
            conflict = ((ad <= 1) | (ad == 6)).all(axis=1)
        else:
            conflict = np.ones(pair_row.size, dtype=bool)
        conflict &= pair_row != cand_idx
        if bool(conflict.any()):
            pos = int(np.flatnonzero(conflict)[0])
            return False, {"pair": [int(pair_row[pos]), int(cand_idx[pos])]}
    return True, {"M": M, "d": d, "k_bucket": int(k), "seconds": round(time.time() - t0, 2)}


def exact_alpha_milp(d, time_limit=120.0):
    n = 7 ** d
    coords = np.array(list(__import__("itertools").product(range(7), repeat=d)), dtype=np.int64)
    # index map base-7
    pow7 = 7 ** np.arange(d, dtype=np.int64)
    idxs = (coords * pow7[None, :]).sum(axis=1)
    idx_of = {int(x): i for i, x in enumerate(idxs)}
    offs = list(__import__("itertools").product((-1, 0, 1), repeat=d))
    edgelist = set()
    for i in range(n):
        p = coords[i]
        for e in offs:
            if all(x == 0 for x in e):
                continue
            q = tuple((p[j] + e[j]) % 7 for j in range(d))
            j = idx_of[int(sum(q[t] * int(pow7[t]) for t in range(d)))]
            edgelist.add((min(i, j), max(i, j)))
    m = len(edgelist)
    A = lil_matrix((m, n), dtype=float)
    for r, (i, j) in enumerate(sorted(edgelist)):
        A[r, i] = 1.0
        A[r, j] = 1.0
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf * np.ones(m), np.ones(m)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    t = time.time() - t0
    x = np.round(res.x).astype(int) if res.x is not None else None
    pts = [tuple(int(v) for v in coords[i]) for i in range(n) if x is not None and x[i] == 1]
    return {
        "d": d, "variables": n, "edges": m,
        "status": int(res.status), "message": str(res.message),
        "success": bool(res.success),
        "mip_gap": float(getattr(res, "mip_gap", float("nan"))) if res.mip_gap is not None else None,
        "objective_max": None if res.fun is None else int(round(-res.fun)),
        "seconds": round(t, 2),
        "_points": pts,
    }


def main():
    atoms = {}
    # d1 explicit
    p1 = [(0,), (2,), (4,)]
    ok, det = check_independent_fast(p1, 1)
    atoms[1] = {"d": 1, "M": 3, "points": p1, "source": "explicit smallest C7 independent set {0,2,4}",
                "independence": {"ok": ok, "detail": det}}
    # d2 / d3 from prior read-only witnesses
    for d, path in [(2, C.PRIOR_D2_WITNESS), (3, C.PRIOR_D3_WITNESS)]:
        obj, pts = C.read_witness_json(path)
        assert obj["d"] == d and len(pts) == obj["claimed_M"]
        ok, det = check_independent_fast(pts, d)
        atoms[d] = {"d": d, "M": len(pts), "points": pts,
                    "source": str(path), "source_sha256": C.sha256_file(path),
                    "independence": {"ok": ok, "detail": det}}
        print(f"atom d={d} M={len(pts)} independent={ok} {det}")
    # MILP exact small atoms
    milp_res = {}
    for d in (2, 3):
        r = exact_alpha_milp(d, time_limit=180.0)
        pts = r.pop("_points")
        r["independence_of_optimum"] = check_independent_fast(pts, d)[0]
        milp_res[d] = r
        atoms[d]["milp_exact"] = r
        print(f"MILP alpha(C7^{d}) status={r['status']} opt={r['objective_max']} gap={r['mip_gap']} msg={r['message'][:80]} sec={r['seconds']}")
    # larger atoms
    specs = [
        (4, C.PRIOR_SEEDS / "d4_M108.txt", "txt"),
        (5, C.SEEDS / "d5_M367.txt", "txt"),
        (6, C.SEEDS / "d6_M1120.json", "json"),
        (7, C.PRIOR_SEEDS / "d7_M3686.txt", "txt"),
        (8, C.SEEDS / "d8_M12143.txt", "txt"),
        (9, C.PRIOR / "runs" / "round1" / "pod3_blowup" / "common" / "witnesses" / "pod3-d9-M39636-v1.json", "json"),
        (10, C.SEEDS / "d10_M134705.json", "json"),
    ]
    for d, path, typ in specs:
        if typ == "txt":
            pts = C.read_seed_txt(path)
            src = str(path)
        else:
            obj, pts = C.read_witness_json(path)
            assert obj["d"] == d
            src = str(path)
        assert len(pts) == len(set(map(tuple, pts))), d
        ok, det = check_independent_fast(pts, d)
        atoms[d] = {"d": d, "M": len(pts), "points": pts,
                    "source": src, "source_sha256": C.sha256_file(path),
                    "independence": {"ok": ok, "detail": det},
                    "points_sha256": C.sha256_points(pts)}
        print(f"atom d={d} M={len(pts)} independent={ok} {det}")

    out = {"agent": "qd-p3-w15", "atoms": {}}
    for d in sorted(atoms):
        a = atoms[d]
        rec = {k: v for k, v in a.items() if k != "points"}
        rec["points_len"] = len(a["points"])
        out["atoms"][str(d)] = rec
    out["milp_small"] = {str(k): v for k, v in milp_res.items()}
    C.write_json(C.HERE / "atoms.json", out)
    # persist the atom point lists (including copied small witnesses) for later stages
    with open(C.HERE / "atoms_points.json", "w") as f:
        json.dump({str(d): [list(p) for p in atoms[d]["points"]] for d in sorted(atoms)}, f)
    print("wrote atoms.json, atoms_points.json")


if __name__ == "__main__":
    main()
