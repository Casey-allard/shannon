#!/usr/bin/env python3
"""Circular-orbit / phase-rounding experiments for C7^d.

Appendix A of Abdul-Hadi (rowdep.txt) considers the cyclic orbit rounding
    x_i(v) = floor((7^{i+1} v + h_i)/382) mod 7,   v in Z/382, i=0..4,
and shows that the maximum code inside such an image (any phases h) is 362,
and products of k such images give 362^k.

This script
  * rebuilds the explicit 362-word image for phases (0,14,83,220,379),
  * verifies independence exactly and computes the conflict graph,
  * computes a maximum independent set of the conflict graph (should be 362),
  * explores generalised roundings  x_i(v)=floor((a_i v+h_i)/N) mod 7
    for other small dimensions N,d and slopes, plus a phase-averaged
    expected-conflict bound.
"""
import itertools
import json
import math
import os
import random

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def round_image(N, slopes, phases):
    d = len(slopes)
    assert len(phases) == d
    xs = []
    for v in range(N):
        row = []
        for i in range(d):
            row.append(((slopes[i] * v + phases[i]) // N) % 7)
        xs.append(tuple(row))
    return xs


def conflict(u, v):
    return all(((u[i] - v[i]) % 7) in (0, 1, 6) for i in range(len(u)))


def conflict_graph(xs):
    N = len(xs)
    edges = []
    for i in range(N):
        for j in range(i + 1, N):
            if conflict(xs[i], xs[j]):
                edges.append((i, j))
    return edges


def max_independent_set(N, edges, time_limit=120):
    if not edges:
        return N, list(range(N)), "trivial"
    A = lil_matrix((len(edges), N))
    for k, (i, j) in enumerate(edges):
        A[k, i] = 1
        A[k, j] = 1
    res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf * np.ones(len(edges)),
                                            np.ones(len(edges))),
               options={"disp": False, "time_limit": time_limit, "mip_rel_gap": 0.0})
    if res.x is None:
        return None, None, res.message
    chosen = [i for i in range(N) if res.x[i] > 0.5]
    return len(chosen), chosen, res.message


APPENDIX_A_PHASES = (0, 14, 83, 220, 379)
APPENDIX_A_DELETE = (0, 1, 3, 4, 12, 26, 31, 33, 55, 61, 70, 149, 164, 198,
                     218, 296, 327, 335, 373, 380)


def verify_appendix_A():
    N = 382
    slopes = (7, 49, 343, 2401, 16807)
    xs = round_image(N, slopes, APPENDIX_A_PHASES)
    distinct = len(set(xs))
    keep = [v for v in range(N) if v not in set(APPENDIX_A_DELETE)]
    # check independence of kept
    bad = []
    for a, b in itertools.combinations(keep, 2):
        if conflict(xs[a], xs[b]):
            bad.append((a, b))
    edges = conflict_graph(xs)
    deg = np.zeros(N, dtype=int)
    for i, j in edges:
        deg[i] += 1
        deg[j] += 1
    # is it circulant? check adjacency by difference
    diff_adj = {}
    circulant = True
    eset = set(edges)
    for i in range(N):
        for j in range(i + 1, N):
            d = (j - i) % N
            val = (i, j) in eset
            if d in diff_adj and diff_adj[d] != val:
                circulant = False
                break
            diff_adj[d] = val
        if not circulant:
            break
    res = {
        "N": N, "slopes": slopes, "phases": APPENDIX_A_PHASES,
        "distinct_images": distinct,
        "kept": len(keep),
        "conflicts_among_kept": len(bad),
        "num_conflict_edges": len(edges),
        "degree_min_max_mean": [int(deg.min()), int(deg.max()), float(deg.mean())],
        "conflict_graph_is_circulant": bool(circulant),
        "max_independent_set": None,
        "delete_list_is_vertex_cover": all(any(x in (i, j) for (i, j) in edges)
                                           for x in APPENDIX_A_DELETE),
    }
    # exact MIS of the conflict graph (382 vertices)
    try:
        val, chosen, msg = max_independent_set(N, edges, time_limit=90)
        res["max_independent_set"] = val
        res["mis_msg"] = msg
        if val is not None:
            res["mis_equals_382_minus_20"] = (val == 362)
    except Exception as e:  # pragma: no cover
        res["mis_error"] = repr(e)
    return res, xs, edges


def average_conflict_analysis():
    """For random independent uniform phases, compute expected number of
    conflicts among all N labels for the power-7 slopes and various N,d.

    For pair labels differing by t, coordinate i contribution is the probability
    (over uniform phase h_i mod N) that floor((a_i(v+t)+h)/N)-floor((a_i v+h)/N)
    lies in {-1,0,1} mod 7, with h integer uniform on {0,...,N-1}.
    We compute this exactly by iterating h for each (i,t).
    """
    out = []
    for d in (3, 4, 5):
        slopes = [7 ** (i + 1) for i in range(d)]
        for N in range(20, 120 if d <= 4 else 60):
            # probability per t and i
            # P_i(t) = #{h in Z_N : ((a_i*(v+t)+h)//N - (a_i*v+h)//N) mod 7 in {-1,0,1}} / N
            # depends on a_i*v mod N? floor((a_i v + h + a_i t)/N)-floor((a_i v+h)/N)
            # = floor((r + a_i t)/N) with r=(a_i v+h) mod N; as h uniform, r uniform in Z_N.
            pis = []
            for i in range(d):
                ai = slopes[i]
                pi = []
                for t in range(N):
                    ai_t = ai * t
                    k, s = divmod(ai_t, N)
                    cnt = 0
                    for r in range(N):
                        val = (k + (1 if r + s >= N else 0)) % 7
                        if val in (0, 1, 6):
                            cnt += 1
                    pi.append(cnt / N)
                pis.append(pi)
            E = 0.0
            for t in range(1, N):
                mult = N - t  # unordered pairs with cyclic difference t (one orientation)
                p = 1.0
                for i in range(d):
                    p *= pis[i][t]
                E += mult * p
            out.append({"d": d, "N": N, "expected_conflicts": E,
                        "surplus_N_minus_E": N - E,
                        "rate_lower_bound": (N - E) ** (1.0 / d) if N - E > 0 else 0})
            print(f"avg d={d} N={N}: E={E:.3f} N-E={N-E:.3f} rate={(max(N-E,0))**(1/d):.6f}")
    return out


def small_general_rounding():
    """Search generalised roundings for d=3,4: random phases and small N.

    We only report exact verified sizes of independent sets inside images.
    For N <= 80 exact MIS of the 80-vertex conflict graph is fast.
    """
    rng = random.Random(20261221)
    out = []
    # power-7 slopes, vary N around plausible ranges
    for d in (3, 4):
        slopes = [7 ** (i + 1) for i in range(d)]
        for N in ([33, 35, 40, 49, 50, 60, 70] if d == 3 else
                  [108, 110, 120, 130, 150, 170]):
            best = 0
            best_ph = None
            trials = 6
            for _ in range(trials):
                ph = tuple(rng.randrange(N) for _ in range(d))
                xs = round_image(N, slopes, ph)
                edges = conflict_graph(xs)
                val, chosen, msg = max_independent_set(N, edges, time_limit=20)
                if val is not None and val > best:
                    best = val
                    best_ph = ph
            rec = {"d": d, "N": N, "slopes": slopes, "best_found": best,
                   "best_phases": best_ph, "trials": trials,
                   "rate": (best ** (1.0 / d)) if best else 0}
            print(f"gen d={d} N={N}: best={best} rate={rec['rate']:.6f}")
            out.append(rec)
    return out


def main():
    outdir = os.path.join(os.path.dirname(__file__), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {}
    res, xs, edges = verify_appendix_A()
    report["appendix_A_362"] = res
    print("Appendix A:", json.dumps(res, indent=2))
    # save the explicit 362-word code (images of kept labels)
    keep = [v for v in range(382) if v not in set(APPENDIX_A_DELETE)]
    with open(os.path.join(outdir, "appendix_A_362_code.txt"), "w") as f:
        for v in keep:
            f.write(f"{v} " + " ".join(map(str, xs[v])) + "\n")
    print("saved 362-word code")

    # small general rounding exploration only if requested by env flag
    if os.environ.get("RUN_GENERAL") == "1":
        report["general_rounding"] = small_general_rounding()
    if os.environ.get("RUN_AVERAGE") == "1":
        report["average_conflicts"] = average_conflict_analysis()
    with open(os.path.join(outdir, "circular_rounding.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote", os.path.join(outdir, "circular_rounding.json"))


if __name__ == "__main__":
    main()
