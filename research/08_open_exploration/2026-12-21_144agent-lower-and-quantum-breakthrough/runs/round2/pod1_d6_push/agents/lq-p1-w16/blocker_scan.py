"""Round-2 d6: blocker-set exchange scan with exact MIS reinsertion.

For every grid site x (or every distinct blocker set R = N_I(x) = seed points
conflicting with x) with |R| <= CMAX, remove R and compute an exact maximum
independent set T among all sites whose entire conflict set lies in R.  If
|T| > |R| the move is a strict improvement and is applied, verified two ways,
and saved as a WITNESS_FORMAT witness.  Scans repeat until no improving
blocker-set exchange remains in the scanned range.
"""
import json
import sys
import time
import numpy as np

import d6core as C


def build_groups_masks(starts, ids, counts):
    groups = {}
    for x in range(C.SIZE):
        a = int(starts[x])
        b = int(starts[x + 1])
        m = 0
        for p in ids[a:b]:
            m |= (1 << int(p))
        groups.setdefault(m, []).append(x)
    return groups


def submask_pool(Rmask, groups):
    pool = []
    s = Rmask
    while s:
        g = groups.get(s)
        if g is not None:
            pool.extend(g)
        s = (s - 1) & Rmask
    return pool


def main():
    t0 = time.time()
    start_path = sys.argv[1]
    version = sys.argv[2] if len(sys.argv) > 2 else "v2"
    cmax = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    pts, obj = C.load_witness(start_path)
    M = len(pts)
    lineage = []
    round_log = []
    witness_path = start_path
    witness_sha = None
    max_pool_seen = 0
    while True:
        round_no = len(round_log) + 1
        counts, starts, ids = C.build_csr(pts)
        groups = build_groups_masks(starts, ids, counts)
        round_info = {"round": round_no, "M": int(len(pts)), "cmax": cmax, "count_tested": {}, "gain": None}
        print("round %d M=%d groups=%d" % (round_no, len(pts), len(groups)), file=sys.stderr)
        improved = False
        for c in range(1, cmax + 1):
            sites = np.nonzero(counts == c)[0]
            if len(sites) == 0:
                continue
            tested = 0
            seen_R = set()
            t_c = time.time()
            for x in sites:
                a = int(starts[x]); b = int(starts[x + 1])
                Rmask = 0
                R_ids = []
                for p in ids[a:b]:
                    Rmask |= (1 << int(p))
                    R_ids.append(int(p))
                if Rmask in seen_R:
                    continue
                seen_R.add(Rmask)
                pool = submask_pool(Rmask, groups)
                if len(pool) > max_pool_seen:
                    max_pool_seen = len(pool)
                if len(pool) <= c:
                    continue
                tested += 1
                sz, sel = C.mis_exact(pool)
                if sz > c:
                    # apply the gain
                    keep = np.ones(len(pts), dtype=bool)
                    keep[R_ids] = False
                    newpts = np.vstack([pts[keep], C.dec(np.array(sel, dtype=np.int64))])
                    vr = C.verify_independent(newpts)
                    assert vr["valid"], vr
                    newM = len(newpts)
                    assert newM == len(pts) - c + sz and newM > len(pts)
                    method = "blocker-set exchange |R|=%d with exact MIS reinsertion (|T|=%d) from M=%d" % (c, sz, len(pts))
                    notes = ("Round-2 d6 push (task-29): targeted blocker-set LNS move; R=N_I(x) with |R|=%d, "
                             "exact MIS replacement |T|=%d. Intermediate improvement over START M=1120; %s." % (
                                 c, sz, "BEATS certified baseline (M>=1198)" if newM >= 1198 else "NOTE: still below certified baseline threshold M=1198"))
                    wpath, wsha, _ = C.save_witness(newpts, newM, method, notes, version=version)
                    lineage.append({
                        "from_M": int(len(pts)), "to_M": int(newM), "kind": "blocker-set",
                        "R_size": c, "R_seed_ids": R_ids, "T_size": sz,
                        "inserted_sites": [int(s) for s in sel],
                        "witness_path": wpath, "witness_sha256": wsha, "verify": vr,
                    })
                    with open("lineage.json", "w") as f:
                        json.dump(lineage, f, indent=1)
                    round_info["gain"] = lineage[-1]
                    pts = newpts
                    witness_path = wpath
                    witness_sha = wsha
                    improved = True
                    print("IMPROVED M=%d -> %d via |R|=%d |T|=%d witness=%s sha=%s" % (
                        len(pts) - (newM - len(pts)), newM, c, sz, wpath, wsha), file=sys.stderr)
                    break
            round_info["count_tested"][str(c)] = {"site_count": int(len(sites)), "distinct_R_tested": tested,
                                                   "seconds": time.time() - t_c}
            print("  c=%d sites=%d tested=%d %.1fs" % (c, len(sites), tested, time.time() - t_c), file=sys.stderr)
            if improved:
                break
        round_log.append(round_info)
        if not improved:
            print("no improving blocker-set exchange for c<=%d at M=%d" % (cmax, len(pts)), file=sys.stderr)
            break

    out = {
        "start_path": start_path,
        "cmax": cmax,
        "final_M": int(len(pts)),
        "final_witness_path": witness_path,
        "final_witness_sha256": witness_sha,
        "improvements": lineage,
        "round_log": round_log,
        "max_pool_seen": max_pool_seen,
        "final_verify": C.verify_independent(pts),
        "timing_sec": time.time() - t0,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
