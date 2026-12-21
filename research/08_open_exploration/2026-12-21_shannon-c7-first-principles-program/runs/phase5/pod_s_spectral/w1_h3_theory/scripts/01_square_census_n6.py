"""01_square_census_n6.py -- systematic lower-bound search for H3 via small
graphs: for all unlabeled graphs with n<=6 compute exact alpha(G) and
alpha(G boxtimes G) (HiGHS MILP, time-limited), hence the lower bound
  rho_2(G^2)/(rho_2(G)^2) >= alpha(G^2)/alpha(G)^2
because rho_2(H)=alpha(H) for all tested n<=6 graphs (Phase-1 exhaustive
result, 208 graphs).  Also checks all pairs G,H with |V(G)|,|V(H)|<=5 using
alpha(G boxtimes H)/(alpha(G)alpha(H)) as a lower bound (rho_2=alpha for
n<=5 too).  Calibration: C5 square ratio 5/4.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import itertools
import json
import os
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def all_unlabeled_graphs(n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)
    pair_index = {p: k for k, p in enumerate(pairs)}
    perms = list(itertools.permutations(range(n)))
    maps = []
    for p in perms:
        mp = []
        for (i, j) in pairs:
            a, b = p[i], p[j]
            if a > b:
                a, b = b, a
            mp.append(pair_index[(a, b)])
        maps.append(mp)

    def apply(mask, mp):
        out = 0
        for k in range(m):
            if (mask >> k) & 1:
                out |= 1 << mp[k]
        return out

    seen = bytearray(1 << m)
    reps = []
    for mask in range(1 << m):
        if seen[mask]:
            continue
        orbit = {apply(mask, mp) for mp in maps}
        for x in orbit:
            seen[x] = 1
        rep = min(orbit)
        A = np.zeros((n, n), dtype=int)
        for k, (i, j) in enumerate(pairs):
            if (rep >> k) & 1:
                A[i, j] = A[j, i] = 1
        reps.append(A)
    return reps


def alpha_bruteforce(A):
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
                    ok = False; break
            if not ok:
                break
        if ok:
            best = len(verts)
    return best


def alpha_milp(A, tl=20):
    n = A.shape[0]
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = lil_matrix((len(E), n))
    for r, (i, j) in enumerate(E):
        M[r, i] = 1; M[r, j] = 1
    cons = LinearConstraint(M.tocsr(), -np.inf, np.ones(len(E))) if E else None
    t = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons, options={"time_limit": tl, "mip_rel_gap": 0.0})
    val = None if res.fun is None else int(round(-res.fun))
    dual = None if getattr(res, "mip_dual_bound", None) is None else float(-res.mip_dual_bound)
    return {"alpha": val, "status": int(res.status), "dual_bound": dual,
            "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
            "seconds": round(time.time() - t, 2)}


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    U = np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))
    return (U > 0).astype(int) - np.eye(n * m, dtype=int)


def main():
    t0 = time.time()
    out = {"graphs": {}, "squares": [], "pair_search_n_le5": {}, "summary": {}}
    # squares all n<=6
    for n in range(2, 7):
        reps = all_unlabeled_graphs(n)
        print(f"n={n}: {len(reps)} graphs", flush=True)
        for idx, A in enumerate(reps):
            a = alpha_bruteforce(A)
            G2 = strong(A, A)
            am = alpha_milp(G2, tl=15)
            ratio = None if am["alpha"] is None or a == 0 else am["alpha"] / (a * a)
            rec = {"n": n, "idx": idx, "edges": int(A.sum() // 2), "alpha": a,
                   "alpha_G2": am["alpha"], "alpha_G2_status": am["status"],
                   "alpha_G2_dual": am["dual_bound"], "ratio_alpha": ratio,
                   "seconds": am["seconds"], "adj": A.tolist()}
            out["squares"].append(rec)
            if ratio is not None and ratio > 1.3125 - 1e-9:
                print("  candidate ratio >=1.3125:", n, idx, "alpha", a, "alphaG2", am["alpha"],
                      "ratio", ratio, flush=True)
        print(f"  done n={n} elapsed {time.time()-t0:.1f}s", flush=True)
    # pair search n<=5 with alpha product (N=n*m<=25)
    reps_by_n = {n: all_unlabeled_graphs(n) for n in [2, 3, 4, 5]}
    best_pairs = []
    max_ratio = 1.0
    tested = 0
    for n1 in range(2, 6):
        for n2 in range(n1, 6):
            for i, A in enumerate(reps_by_n[n1]):
                a1 = alpha_bruteforce(A)
                for j, B in enumerate(reps_by_n[n2]):
                    if n1 == n2 and j < i:
                        continue
                    a2 = alpha_bruteforce(B)
                    P = strong(A, B)
                    am = alpha_milp(P, tl=10)
                    tested += 1
                    if am["alpha"] is not None:
                        r = am["alpha"] / (a1 * a2)
                        if r > max_ratio:
                            max_ratio = r
                        if r > 1.3125 - 1e-9:
                            best_pairs.append({"n1": n1, "n2": n2, "i": i, "j": j,
                                               "a1": a1, "a2": a2, "alpha_prod": am["alpha"],
                                               "ratio": r, "adj1": A.tolist(), "adj2": B.tolist()})
    out["pair_search_n_le5"] = {"pairs_tested": tested, "max_ratio": max_ratio,
                                "candidates_ge_1p3125": best_pairs}
    sq = [r for r in out["squares"] if r["ratio_alpha"] is not None]
    out["summary"] = {
        "squares_tested": len(sq),
        "max_square_ratio": max(r["ratio_alpha"] for r in sq),
        "top_squares": sorted([{k: r[k] for k in ["n", "idx", "edges", "alpha", "alpha_G2", "ratio_alpha"]}
                               for r in sq], key=lambda x: -x["ratio_alpha"])[:10],
        "pair_tested": tested, "max_pair_ratio": max_ratio,
        "any_ratio_gt_1p3125": any(r["ratio_alpha"] > 1.3125 + 1e-9 for r in sq) or bool(best_pairs),
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "01_square_census_n6.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("summary:", json.dumps(out["summary"], indent=1)[:3000])
    print("wrote", os.path.join(OUT, "01_square_census_n6.json"))


if __name__ == "__main__":
    main()
