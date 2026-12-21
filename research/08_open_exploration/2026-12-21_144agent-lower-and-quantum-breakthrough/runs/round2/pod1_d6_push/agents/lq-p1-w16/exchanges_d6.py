"""Round-2 d=6: exhaustive 1-for-2, 2-for-3 and 3-for-4 exchange search with exact MIS reinsertion.

Starting from a verified witness (default START_d6_M1120.json), repeatedly applies
any improving exchange until none is found in these classes.  Every strict
improvement is exact-verified (two methods) and saved as witness_d6_M*.json + sha256.
"""
import json
import os
import sys
import time
import numpy as np

import d6core as C

KMAX_EXCH = 4  # groups needed up to subset size 3 (but keep 4 for messages)


def build_groups(starts, ids, counts):
    groups = {}
    for x in range(C.SIZE):
        key = tuple(int(v) for v in ids[starts[x]:starts[x + 1]])
        groups.setdefault(key, []).append(x)
    return groups


def pool_for_R(R, groups):
    """All sites whose conflict key is a nonempty subset of R (R sorted tuple)."""
    pool = []
    k = len(R)
    for m in range(1, 1 << k):
        sub = tuple(R[i] for i in range(k) if (m >> i) & 1)
        g = groups.get(sub)
        if g:
            pool.extend(g)
    return pool


def subset_keys_of_R(R, groups):
    out = []
    k = len(R)
    for m in range(1, 1 << k):
        sub = tuple(R[i] for i in range(k) if (m >> i) & 1)
        if sub in groups:
            out.append(sub)
    return out


def main():
    t0 = time.time()
    start_path = sys.argv[1]
    version = sys.argv[2] if len(sys.argv) > 2 else "v1"
    pts, obj = C.load_witness(start_path)
    M = len(pts)
    lineage = []
    log = []
    witness_path = start_path
    witness_sha = None
    improved = True
    round_no = 0
    while improved:
        improved = False
        round_no += 1
        counts, starts, ids = C.build_csr(pts)
        groups = build_groups(starts, ids, counts)
        keys_by_len = {}
        for key in groups:
            keys_by_len.setdefault(len(key), []).append(key)
        print("round %d M=%d groups=%d sizes=%s" % (
            round_no, len(pts), len(groups),
            {k: len(v) for k, v in sorted(keys_by_len.items())}), file=sys.stderr)

        # ---- k = 1: 1-for-2 ----
        moves = []
        for key in keys_by_len.get(1, []):
            sites = groups[key]
            if len(sites) < 2:
                continue
            sz, sel = C.mis_exact(sites)
            if sz > 1:
                moves.append(("1-for-2", key, sz, sel))
        if not moves:
            # ---- k = 2: 2-for-3 (R must be a size-2 key when k=1 negative) ----
            tested2 = 0
            for key in keys_by_len.get(2, []):
                pool = []
                for m in range(1, 4):
                    sub = tuple(key[i] for i in range(2) if (m >> i) & 1)
                    pool.extend(groups.get(sub, []))
                tested2 += 1
                sz, sel = C.mis_exact(pool)
                if sz > 2:
                    moves.append(("2-for-3", key, sz, sel))
                    break
            log.append({"round": round_no, "M": len(pts), "tested_2for3_keys": tested2})
            print("  tested 2-for-3 keys:", tested2, file=sys.stderr)
        if not moves:
            # ---- k = 3: 3-for-4 ----
            Rset = set()
            for key in keys_by_len.get(3, []):
                Rset.add(tuple(sorted(key)))
            # unions of two size-2 keys sharing one element
            len2 = [tuple(sorted(k)) for k in keys_by_len.get(2, [])]
            by_elem = {}
            for key in len2:
                for e in key:
                    by_elem.setdefault(e, []).append(key)
            for e, lst in by_elem.items():
                for i in range(len(lst)):
                    for j in range(i + 1, len(lst)):
                        R = tuple(sorted(set(lst[i]) | set(lst[j])))
                        if len(R) == 3:
                            Rset.add(R)
            tested3 = 0
            for R in sorted(Rset):
                pool = pool_for_R(R, groups)
                if len(pool) <= 3:
                    continue
                tested3 += 1
                sz, sel = C.mis_exact(pool)
                if sz > 3:
                    moves.append(("3-for-4", R, sz, sel))
                    break
            log.append({"round": round_no, "M": len(pts), "tested_3for4_R": tested3, "R_candidates": len(Rset)})
            print("  tested 3-for-4 R:", tested3, "of", len(Rset), file=sys.stderr)

        if moves:
            kind, key, sz, sel = moves[0]
            # key is the removed seed-id tuple R (all in I); new I = (I \ R) + sel
            keep_mask = np.ones(M, dtype=bool)
            keep_mask[list(key)] = False
            newpts = np.vstack([pts[keep_mask], C.dec(np.array(sel, dtype=np.int64))])
            # sanity exact verification
            vr = C.verify_independent(newpts)
            assert vr["valid"], vr
            assert len(newpts) == M - len(key) + sz and len(newpts) > M
            newM = len(newpts)
            kind_slug = kind.replace("for-", "to")
            method = "exhaustive %s exchange with exact MIS reinsertion from M=%d" % (kind, M)
            notes = ("Round-2 d6 push (task-29): %s; removed seed points %s, inserted %d exact MIS sites %s. "
                     "Intermediate improvement over START M=1120; %s certified baseline." % (
                         kind, list(key), sz, sel,
                         "beats" if newM >= 1198 else "NOTE: still below"))
            wpath, wsha, _ = C.save_witness(newpts, newM, method, notes, version=version)
            lineage.append({
                "from_M": int(M), "to_M": int(newM), "kind": kind,
                "removed_seed_ids": list(key), "num_removed": len(key),
                "num_inserted": int(sz), "inserted_sites": [int(s) for s in sel],
                "witness_path": wpath, "witness_sha256": wsha, "verify": vr,
            })
            with open("lineage.json", "w") as f:
                json.dump(lineage, f, indent=1)
            pts = newpts
            M = newM
            witness_path = wpath
            witness_sha = wsha
            improved = True
            print("IMPROVED -> M=%d (%s) witness=%s sha=%s" % (M, kind, wpath, wsha), file=sys.stderr)
        else:
            print("no improving exchange in classes 1-for-2 / 2-for-3 / 3-for-4 at M=%d" % len(pts), file=sys.stderr)

    final_verify = C.verify_independent(pts)
    out = {
        "start_path": start_path,
        "start_M": int(len(C.load_witness(start_path)[0])),
        "final_M": int(len(pts)),
        "final_witness_path": witness_path,
        "final_witness_sha256": witness_sha,
        "improvements": lineage,
        "round_log": log,
        "final_verify": final_verify,
        "exhausted_classes": ["1-for-2", "2-for-3", "3-for-4"],
        "timing_sec": time.time() - t0,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
