#!/usr/bin/env python3
"""Track M2b — 'frame-flip closure': all Aut(C_7^5)-images F of I_tandon / X_tandon with |F \\ U| <= kmax
(U = I u X initially, then iterated).  The new vertices are port-like (6 of the 8 baseR5 ports arise this way)."""
import itertools, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2_build_frames import score_all, apply, load

HERE = os.path.dirname(os.path.abspath(__file__))
I = load(os.path.join(HERE, "data/I_tandon.txt")); X = load(os.path.join(HERE, "data/X_tandon.txt"))
P8 = set(map(tuple, load(os.path.join(HERE, "data/P8_ports.txt")).tolist()))
bases = {"I": I, "X": X}
out = {}
for kmax in [1, 2, 3, 4]:
    U = np.unique(np.vstack([I, X]), axis=0)
    rounds = []
    while True:
        Us = set(map(tuple, U.tolist()))
        newv, nfr = set(), 0
        for bname, perm, sg, ov, ne in score_all(bases, U):
            hits = np.argwhere(ov >= 367 - kmax)
            for t in hits:
                F = apply(bases[bname], perm, sg, t)
                add = [tuple(r) for r in F.tolist() if tuple(r) not in Us]
                if add:
                    nfr += 1
                    newv.update(add)
        rounds.append({"frames_adding": nfr, "new_vertices": len(newv), "new_in_P8": len(newv & P8)})
        print(kmax, rounds[-1], flush=True)
        if not newv or len(U) + len(newv) > 6000:
            break
        U = np.unique(np.vstack([U, np.array(sorted(newv))]), axis=0)
    np.savetxt(os.path.join(HERE, f"frames/U_closure_k{kmax}.txt"), U, fmt="%d")
    Us = set(map(tuple, U.tolist()))
    out[f"k{kmax}"] = {"rounds": rounds, "n": len(U), "ports_outside_IuX": len(U) - 702, "P8_contained": len(P8 & Us)}
    print(kmax, out[f"k{kmax}"], flush=True)
with open(os.path.join(HERE, "frames/closure_meta.json"), "w") as fh:
    json.dump(out, fh, indent=1)
