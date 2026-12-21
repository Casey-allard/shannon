#!/usr/bin/env python3
"""Round-2 step 7: exact per-layer 1-for-2 exchange probe on the 134753
canonical-PS witness.

For every used layer x with fibre F_x (independent subset of Z7^5), and every
point y0 in F_x, remove y0 from the fibre.  The candidate set for replacing
y0 in layer x is

    C(x,y0) = allowed_A(x)  \\  N5[F_x \\ {y0}]
    allowed_A(x) = Z7^5 \\ union_{x' in N5[x], x' != x} N5[F_{x'}],

where allowed_A(x) is the set of y nonconfusable with all OTHER layers.
Any independent subset of C(x,y0) can replace y0 and keep the whole set
independent.  Since the witness is maximal, every q in C\\{y0} is confusable
with y0; but if C contains two points q1,q2 nonconfusable with each other,
then replacing y0 by {q1,q2} gives a witness of size 134754.

We compute C exactly with bitsets for ALL 134753 points and check all pairs.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 07_local_1for2_layers.py
"""
import json
import time
from pathlib import Path

import r2data
import gtlib as G

HERE = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    w, pts = r2data.load_witness()
    fib = r2data.fibres_over(pts, outer=0)
    NB = G.build_nb()
    Fbits = {}
    for x, ys in fib.items():
        F = 0
        for y in ys:
            F |= NB[G.enc(y)]
        Fbits[x] = F

    # allowed_A(x) for every used layer
    allowed_A = {}
    for x in fib:
        Fother = 0
        for o in G.OFFS5:
            xp = tuple((x[i] + o[i]) % 7 for i in range(5))
            if xp in fib and xp != x:
                Fother |= Fbits[xp]
        allowed_A[x] = G.FULL & ~Fother
    print("built allowed_A", round(time.time() - t0, 1), "s")

    n_checked = 0
    hist_C = {}
    improvement = None
    best_C = 0
    for x, ys in fib.items():
        ylist = sorted(ys)
        m = len(ylist)
        # prefix/suffix OR of NB[y]
        pref = [0] * (m + 1)
        for i in range(m):
            pref[i + 1] = pref[i] | NB[G.enc(ylist[i])]
        suff = [0] * (m + 1)
        for i in range(m - 1, -1, -1):
            suff[i] = suff[i + 1] | NB[G.enc(ylist[i])]
        for i, y0 in enumerate(ylist):
            Frest = pref[i] | suff[i + 1]
            C = allowed_A[x] & ~Frest
            # y0 must be in C
            assert (C >> G.enc(y0)) & 1
            cnt = C.bit_count()
            n_checked += 1
            hist_C[cnt] = hist_C.get(cnt, 0) + 1
            if cnt > best_C:
                best_C = cnt
            if cnt >= 2 and improvement is None:
                # decode C (subset of N[y0], at most 243 points)
                members = []
                b = C
                while b:
                    low = b & -b
                    members.append(G.dec(low.bit_length() - 1))
                    b ^= low
                pair = None
                for ii in range(len(members)):
                    for jj in range(ii + 1, len(members)):
                        if not G.conf5(members[ii], members[jj]):
                            pair = (members[ii], members[jj])
                            break
                    if pair:
                        break
                if pair is not None:
                    improvement = {
                        "layer_x": list(x),
                        "removed_y0": list(y0),
                        "added_pair": [list(pair[0]), list(pair[1])],
                        "C_size": cnt,
                        "C_members": [list(m) for m in members[:20]],
                    }
                    print("IMPROVEMENT FOUND at layer", x, "removed", y0,
                          "add", pair, "C size", cnt)
        if len(hist_C) and n_checked % 20000 < m:
            print("  checked", n_checked, round(time.time() - t0, 1), "s", flush=True)

    out = {
        "points_checked": n_checked,
        "hist_C_size": {str(k): v for k, v in sorted(hist_C.items())},
        "max_C_size": best_C,
        "improvement": improvement,
        "found_1for2_gain": improvement is not None,
        "seconds": round(time.time() - t0, 1),
    }
    with open(HERE / "07_local_1for2_layers.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("points checked", n_checked, "hist C", out["hist_C_size"],
          "improvement", improvement is not None, "seconds", out["seconds"])


if __name__ == "__main__":
    main()
