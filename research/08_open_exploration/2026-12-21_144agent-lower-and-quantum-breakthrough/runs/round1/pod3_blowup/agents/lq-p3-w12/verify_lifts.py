#!/usr/bin/env python3
"""Independent exact verification of the materialised lift witness by two
methods, plus re-check of the fiber families and the block lemma."""
import json, hashlib, pathlib, itertools, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
W = HERE / "lq-p3-w12-discrete_z7-d8-M8748-v1.json"

def d7arr(x):
    x = x % 7
    return np.minimum(x, (-x) % 7)

def main():
    w = json.loads(W.read_text())
    pts = [tuple(p) for p in w["points"]]
    d = w["d"]; M = len(pts)
    assert w["kind"] == "discrete_z7" and d == 8
    assert w["claimed_M"] == M == len(set(pts)) == 8748
    assert all(len(p) == d and all(0 <= x <= 6 for x in p) for p in pts)
    arr = np.array(pts, dtype=np.int16)
    # Method 1: exact cyclic box-count (closed 3-box around every point).
    shape = (7,) * d
    box = np.zeros(shape, dtype=np.int32)
    idx = np.ravel_multi_index(tuple(arr[:, j] for j in range(d)), shape)
    box.flat[idx] = 1
    for ax in range(d):
        box = box + np.roll(box, 1, axis=ax) + np.roll(box, -1, axis=ax)
    vals = box.flat[idx]
    m1 = {"method": "exact cyclic box-count in integer numpy on Z7^8",
          "min_count_at_code_point": int(vals.min()),
          "max_count_at_code_point": int(vals.max()),
          "conflicts": int(np.sum(vals > 1)),
          "pass": bool(np.all(vals == 1))}
    assert m1["pass"]
    # Method 2: independent direct cyclic-coordinate Chebyshev pairwise loop.
    conflicts = []
    chunk = 256
    for st in range(0, M, chunk):
        blk = arr[st:st + chunk]
        diff = np.abs(blk[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=2)  # max cyclic coordinate distance
        # self pairs and any earlier/later confusable pair (cheb <= 1)
        rows = np.arange(st, min(st + chunk, M))
        conf = cheb <= 1
        conf[np.arange(len(rows)), rows] = False
        ii, jj = np.nonzero(conf)
        if len(ii):
            conflicts.append((int(rows[ii[0]]), int(jj[0]), int(cheb[ii[0], jj[0]])))
            break
    m2 = {"method": "direct pairwise cyclic-coordinate L_inf (integer numpy chunks)",
          "pairs": M * (M - 1) // 2, "conflicts": conflicts[:3], "pass": len(conflicts) == 0}
    assert m2["pass"]
    # Family structural re-check
    sys.path.insert(0, str(HERE))
    import blowup_engine as BE
    fam_checks = {fid: BE.check_family(info["F"], info["e"]) for fid, info in BE.FAMILIES.items()}
    assert all(c["within_fiber_independent"] and c["cross_separation"] for c in fam_checks.values())
    res = {"witness": W.name, "sha256": hashlib.sha256(W.read_bytes()).hexdigest(),
           "d": d, "M": M, "distinct": True, "method1_box_count": m1,
           "method2_direct_chebyshev": m2, "both_pass": m1["pass"] and m2["pass"],
           "fiber_family_recheck": {k: {"e": v["e"], "weights": v["weights"],
                                         "within": v["within_fiber_independent"],
                                         "cross": v["cross_separation"]} for k, v in fam_checks.items()},
           "block_lemma": "For distinct base words a!=a', seed independence gives coordinate i with base dist>=2; family cross-separation separates every choice of fiber points there. For a=a', distinct choices differ in some coordinate i; within-fiber independence separates them. Thus the materialised lift is independent; also checked directly by methods 1 and 2 above."}
    (HERE / "verification_output.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))

if __name__ == "__main__":
    main()
