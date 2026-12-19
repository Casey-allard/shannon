#!/usr/bin/env python3
"""1-out/2-in augmentation of the K=4 Toeplitz witness using a K=8 phason universe.

Reads witness_toeplitz_bestphase_K4.npy. For candidate u in the larger pool,
block(u)=N(u) cap S.  Reports count-0, count-1 and count-1 pair augmentation
possibilities (u,w free after removing one v, u,w nonadjacent).
"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track2_bragg"))
from run_lb_q1_calib import enumerate_lattice_points, build_phason_candidates  # noqa
import bragg6_search as bs  # noqa

PHI = np.array([0.6906357738886119, 0.5312917746372371, 0.14358339727614278,
                0.8092107999015096, 0.5703667322401602, 0.16009387953885745])
W = np.array([7**i for i in range(5, -1, -1)], dtype=np.int64)


def flat(A):
    return np.asarray(A, dtype=np.int64) @ W


def main():
    B = bs.toeplitz_b6(); det, ptsi, pts = enumerate_lattice_points(B)
    sc, verts = build_phason_candidates(pts, K=64, mode="closest_box", phi=PHI)
    U = np.array(verts, dtype=np.int16); print("U", len(U), flush=True)
    S0 = np.load(HERE / "witness_toeplitz_bestphase_K4.npy").astype(np.int16)
    inS = np.zeros(117649, dtype=bool); inS[flat(S0)] = True
    offs = np.array(list(itertools.product([-1, 0, 1], repeat=6)))
    offs = np.delete(offs, np.all(offs == 0, axis=1), axis=0)
    counts = np.zeros(len(U), dtype=np.int16); block = np.zeros((len(U), 728), dtype=np.int8)
    t0 = time.time()
    for i0 in range(0, len(U), 500):
        u = U[i0:i0+500]
        nb = (u[:, None, :] + offs[None, :, :]) % 7
        fl = flat(nb.reshape(-1, 6)).reshape(len(u), 728)
        block[i0:i0+len(u)] = inS[fl]
        counts[i0:i0+len(u)] = block[i0:i0+len(u)].sum(1)
    print("scan", time.time() - t0, "count0", int((counts == 0).sum()), "count1", int((counts == 1).sum()),
          "min", int(counts.min()), flush=True)
    outside = ~inS[flat(U)]
    rec = {"universe": len(U), "outside_S": int(outside.sum()),
           "count0_outside": int((counts[outside] == 0).sum()),
           "count1_outside": int((counts[outside] == 1).sum()),
           "min_blockers_outside": int(counts[outside].min())}
    # count1 groups: unique blocker = the S vertex that is a neighbor of u
    groups = {}
    for i in np.where(outside & (counts == 1))[0]:
        j = int(np.argmax(block[i]))
        vflat = int(((U[i] + offs[j]) % 7) @ W)
        groups.setdefault(vflat, []).append(i)
    print("count1 groups", len(groups), "max", max((len(v) for v in groups.values()), default=0), flush=True)
    pairs = []
    for vflat, ids in groups.items():
        if len(ids) < 2: continue
        A = U[ids]
        # compare only first up to 300 members for speed
        for a in range(min(len(ids), 300)):
            d = np.abs(A[a] - A[a+1:]) % 7
            ok = ~np.all(np.minimum(d, 7-d) <= 1, axis=1)
            if ok.any():
                jj = int(a + 1 + np.where(ok)[0][0]); pairs.append([int(ids[a]), int(ids[jj]), vflat])
                break
        if len(pairs) > 20: break
    rec["pair_augmentations"] = pairs[:20]; rec["num_pair_augmentations_found"] = len(pairs)
    print("pairs", pairs[:5], "n", len(pairs), flush=True)
    out = HERE / "bragg6_ejection_results.json"
    old = json.loads(out.read_text()) if out.exists() else {}
    old["run1"] = rec; out.write_text(json.dumps(old, indent=1) + "\n")


if __name__ == "__main__":
    main()
