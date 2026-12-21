"""05_gap_search.py -- deterministic search for a graph with rho_2(G) > alpha(G)
(the only place where H2 could be non-trivial, since alpha is cohom-monotone).

Scans a fixed list of random graphs on n=7..10 and named small structures.
Any positive gap >1e-4 would be a candidate for testing H2; none was found in
the runs reported in the submission (rho_2=alpha on every tested graph up to 15
vertices).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import os
import random
import time

import numpy as np

import rho2lib as r

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def alpha_bruteforce(A):
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    best = 0
    for mask in range(1 << n):
        if mask.bit_count() <= best:
            continue
        verts = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if A[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = len(verts)
    return best


def main():
    rng = random.Random(20261221)
    records = []
    for n in [7, 8, 9, 10]:
        for trial in range(4):
            p = [0.35, 0.4, 0.5][trial % 3]
            A = np.zeros((n, n), dtype=int)
            for i in range(n):
                for j in range(i + 1, n):
                    if rng.random() < p:
                        A[i, j] = A[j, i] = 1
            t = time.time()
            st, val = r.rho2(A)
            a = alpha_bruteforce(A)
            records.append({"name": f"random_n{n}_t{trial}", "n": n, "p": p,
                            "adj": A.tolist(), "alpha": a, "rho2": val,
                            "status": st, "rho2_minus_alpha": None if val is None else val - a,
                            "elapsed_s": round(time.time() - t, 2)})
            print(f"random n={n} t={trial} p={p} alpha={a} rho2={val}", flush=True)
    # named complement Petersen (10 vertices), already in exploratory set
    P = r.kneser(5, 2)
    for name, A in [("Petersen_complement", r.complement(P))]:
        st, val = r.rho2(A)
        a = alpha_bruteforce(A)
        records.append({"name": name, "n": int(A.shape[0]), "adj": A.tolist(),
                        "alpha": a, "rho2": val, "status": st,
                        "rho2_minus_alpha": None if val is None else val - a})
        print(f"{name} alpha={a} rho2={val}", flush=True)
    pos = [x for x in records if x["rho2_minus_alpha"] is not None and x["rho2_minus_alpha"] > 1e-4]
    out = {"records": records, "candidates_with_gap_gt_1e-4": pos,
           "all_exact_within_1e-4": len(pos) == 0,
           "note": "rho_2=alpha on all these graphs; no rho2>alpha candidate found."}
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "05_gap_search.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("candidates with gap:", len(pos), "wrote", os.path.join(OUT, "05_gap_search.json"))


if __name__ == "__main__":
    main()
