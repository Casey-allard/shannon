#!/usr/bin/env python3
"""Exhaustive single-column neighborhood search around a low-relation matrix.

Loads an SA output line (JSON with 'vectors'), then for each column tries all
7^m replacement vectors and records the best relation count R.
"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from anneal_relations import State, make_neg_index, P


def load_last_json(path):
    with open(path) as fh:
        lines = [l for l in fh if l.strip().startswith("{")]
    return json.loads(lines[-1])


def main():
    path = sys.argv[1]
    m = int(sys.argv[2])
    n = int(sys.argv[3])
    kA = int(sys.argv[4])
    outpath = sys.argv[5]
    d = load_last_json(path)
    M0 = np.array(d["vectors"], dtype=np.int16)
    print("loaded R=", d.get("best_R"), flush=True)
    neg = make_neg_index(m)
    st = State(M0, kA, m, neg)
    print("initial R=", st.R, flush=True)
    allv = []
    for x in range(P ** m):
        t = x
        v = []
        for _ in range(m):
            v.append(t % P)
            t //= P
        allv.append(v)
    allv = np.array(allv, dtype=np.int16)
    bestR = st.R
    bestM = st.M.copy()
    t0 = time.time()
    for i in range(n):
        old = st.M[i].copy()
        blockstart = time.time()
        localbest = st.R
        for x in range(P ** m):
            if x == 0:
                continue  # zero column creates only the two trivial relations
            new = allv[x]
            if np.array_equal(new, old):
                continue
            if any(np.array_equal(new, st.M[j]) for j in range(n) if j != i):
                continue  # duplicate column creates the relation e_i - e_j
            st.M[i] = new
            if i < kA:
                st.recompute_A()
            else:
                st.recompute_B()
            R = st.calc()
            if R < localbest:
                localbest = R
                if R < bestR:
                    bestR = R
                    bestM = st.M.copy()
                    print(f"i={i} x={x} R={R} t={time.time()-t0:.1f}s", flush=True)
                    if R == 0:
                        break
            if R == 0:
                break
        st.M = bestM.copy()
        st.recompute_A()
        st.recompute_B()
        st.R = st.calc()
        print(f"col {i}: local best {localbest}, global {bestR}, elapsed {time.time()-t0:.1f}s", flush=True)
        if bestR == 0:
            break
    out = {"m": m, "n": n, "kA": kA, "source": path, "best_R": bestR,
           "vectors": bestM.tolist(), "seconds": time.time() - t0}
    with open(outpath, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
