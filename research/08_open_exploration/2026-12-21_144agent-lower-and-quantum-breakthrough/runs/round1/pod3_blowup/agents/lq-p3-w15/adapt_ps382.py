#!/usr/bin/env python3
"""Reproduce Polak-Schrijver Section 3 adaptation of S (size 382 in C_{108,382}^5)
to an independent set of size 367 in C_7^5, and record exact checks.

Steps (Section 3 of Polak-Schrijver, IPL 143 (2019) 37-40):
  (i)   S = {t*(1,7,49,343,2401) mod 382 : t in Z_382}
  (ii)  add constant word c = (40,123,40,123,40) mod 382
  (iii) map each letter i in [0,381] to floor(i/54.5) = floor(2i/109) in [0,7)
  (iv)  remove every word conflicting with another word in the mapped multiset
  (v)   in the graph induced by vertices compatible with the remaining set M,
        find a maximum independent set I and output R = M union I.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error adapt_ps382.py
"""
import hashlib
import itertools
import json
import os
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

from exact_tools import verify_discrete_points, save_json

HERE = os.path.dirname(os.path.abspath(__file__))
D, n, k = 5, 382, 108
SEED_PATH = os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt")


def conflict_matrix(words):
    words = np.asarray(words)
    if len(words) == 0:
        return np.zeros((0, 0), dtype=bool)
    diff = (words[:, None, :] - words[None, :, :]) % 7
    conf = ((diff <= 1) | (diff >= 6)).all(axis=2)
    np.fill_diagonal(conf, False)
    return conf


def max_is_scipy(conf):
    """Maximum independent set in a small graph via SciPy/HiGHS MILP."""
    m = len(conf)
    if m == 0:
        return [], 0, {"status": "empty"}
    ii, jj = np.nonzero(np.triu(conf, 1))
    if len(ii) == 0:
        return list(range(m)), m, {"status": "no_edges"}
    rows = np.concatenate([np.arange(len(ii)), np.arange(len(ii))])
    cols = np.concatenate([ii, jj])
    Amat = coo_matrix((np.ones(len(rows)), (rows, cols)),
                      shape=(len(ii), m)).tocsr()
    res = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Amat, -np.inf, 1),
               options={"presolve": True})
    sel = [i for i in range(m) if res.x is not None and res.x[i] > 0.5]
    size = int(round(-res.fun)) if res.fun is not None else None
    return sel, size, {"status": int(res.status), "message": str(res.message),
                       "fun": None if res.fun is None else float(res.fun)}


def build_S():
    a = [1, 7, 49, 343, 2401 % n]
    return np.array([[(t * x) % n for x in a] for t in range(n)], dtype=np.int64)


def word_indices_fast(words):
    """Encode words in base 7 (D=5) -> indices in [0,16807)."""
    weights = 7 ** np.arange(len(words[0]) - 1, -1, -1)
    return (np.asarray(words, dtype=np.int64) * weights).sum(axis=-1)


def box_forbidden(M):
    """Return boolean forbidden array over Z_7^5 for closed boxes of M."""
    D_ = M.shape[1]
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=D_)), dtype=np.int64)
    weights = 7 ** np.arange(D_ - 1, -1, -1)
    P = (M[:, None, :] + offs[None, :, :]) % 7
    idx = (P * weights).sum(axis=2)
    forbidden = np.zeros(7 ** D_, dtype=bool)
    forbidden[idx.ravel()] = True
    return forbidden


def decode_indices(indices, D_=5):
    out = []
    for i in indices:
        q = [0] * D_
        x = int(i)
        for j in range(D_ - 1, -1, -1):
            q[j] = x % 7
            x //= 7
        out.append(tuple(q))
    return out


def pipeline(S, c, denom, map_kind="2i/q"):
    """Run steps (ii)-(v) with offset c and map floor(2*x/denom)."""
    shifted = (S + np.asarray(c, dtype=np.int64)) % n
    if map_kind == "2i/q":
        Sp = ((2 * shifted) // denom).astype(np.int8)
    elif map_kind == "7i/n":
        Sp = ((7 * shifted) // n).astype(np.int8)
    else:
        raise ValueError(map_kind)
    if Sp.min() < 0 or Sp.max() > 6:
        return {"valid_symbol_range": False, "min": int(Sp.min()), "max": int(Sp.max())}
    conf = conflict_matrix(Sp)
    ok = ~conf.any(axis=1)
    M = Sp[ok]
    M_list = [tuple(int(x) for x in row) for row in M]
    forbidden = box_forbidden(M)
    cand_idx = np.flatnonzero(~forbidden)
    cand = np.array(decode_indices(cand_idx), dtype=np.int8)
    conf_c = conflict_matrix(cand)
    sel, size_c, solver = max_is_scipy(conf_c)
    I = [tuple(int(x) for x in cand[i]) for i in sel]
    R = [tuple(int(x) for x in row) for row in M] + I
    # verify M and I independent and combined independent
    return {
        "valid_symbol_range": True,
        "offset_c": [int(x) for x in c],
        "map": {"denom": denom, "kind": map_kind},
        "Sprime_distinct_count": int(len({tuple(int(x) for x in row) for row in Sp})),
        "Sprime_conflict_edges": int(np.triu(conf, 1).sum()),
        "M_size": int(len(M)),
        "M_words": [list(x) for x in M_list],
        "candidate_graph_vertices": int(len(cand)),
        "candidate_graph_edges": int(np.triu(conf_c, 1).sum()),
        "extension_alpha": int(size_c),
        "extension_solver": solver,
        "R_size": int(len(R)),
        "R_words": [list(x) for x in R],
        "R_independent_by_direct_chebyshev": bool(
            all(max(min(abs(R[i][q] - R[j][q]), 7 - abs(R[i][q] - R[j][q]))
                    for q in range(D)) >= 2
                for i in range(len(R)) for j in range(i + 1, len(R)))),
    }


def main():
    t0 = time.time()
    out = {}
    out["definitions"] = {
        "C_{k,n}": "vertex set Z_n; distinct u,v adjacent iff cyclic distance < k",
        "D": D, "n": n, "k": k,
        "reference": "Polak-Schrijver IPL 143 (2019) 37-40, Section 3 and Prop 2.1",
    }
    S = build_S()
    assert len(S) == 382
    # sanity: S independent in C_{108,382}^5 rechecked quickly via difference set
    vec = [1, 7, 49, 343, 2401 % n]
    min_s = min(max(min((s * v) % n, n - (s * v) % n) for v in vec)
                for s in range(1, n))
    out["S_min_nonzero_difference_distance"] = int(min_s)
    assert min_s == k

    base = pipeline(S, (40, 123, 40, 123, 40), 109)
    assert base["R_size"] == 367 and base["M_size"] == 327
    assert base["candidate_graph_vertices"] == 71 and base["candidate_graph_edges"] == 85
    assert base["extension_alpha"] == 40
    out["paper_reproduction"] = {
        "S_size": 382,
        "Sprime_distinct_count": base["Sprime_distinct_count"],
        "Sprime_conflict_edges": base["Sprime_conflict_edges"],
        "M_size": base["M_size"],
        "candidate_graph_vertices": base["candidate_graph_vertices"],
        "candidate_graph_edges": base["candidate_graph_edges"],
        "extension_alpha": base["extension_alpha"],
        "R_size": base["R_size"],
        "R_independent": base["R_independent_by_direct_chebyshev"],
        "matches_paper_counts_327_71_85_40_367":
            (base["M_size"] == 327 and base["candidate_graph_vertices"] == 71
             and base["candidate_graph_edges"] == 85
             and base["extension_alpha"] == 40 and base["R_size"] == 367),
    }

    R_pts = [tuple(x) for x in base["R_words"]]
    assert len(set(R_pts)) == 367
    ver = verify_discrete_points(R_pts, D)
    assert ver["ok"], ver
    out["R_two_method_verification"] = ver

    # compare with the seed d5 M=367 file if available (read-only input)
    if os.path.exists(SEED_PATH):
        seed = []
        with open(SEED_PATH, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith("#"):
                    seed.append(tuple(int(x) for x in line.split()))
        out["seed_comparison"] = {
            "seed_path": os.path.relpath(SEED_PATH, HERE),
            "seed_size": len(seed),
            "equal_as_sets": set(seed) == set(R_pts),
            "intersection_size": len(set(seed) & set(R_pts)),
        }

    # save exact witness JSON for the reproduced C7^5 set
    wid = "lq-p3-w15-discrete_z7-d5-M367-v1"
    witness = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": 367,
        "points": [list(p) for p in R_pts],
        "source": {
            "pod": "pod3_blowup",
            "agent": "lq-p3-w15",
            "method": "reproduction of Polak-Schrijver Section 3 adaptation of Prop 2.1 S in C_{108,382}^5: shift by (40,123,40,123,40), map floor(2i/109), delete conflicted words, exact max extension by SciPy/HiGHS",
            "reference": "Polak-Schrijver, IPL 143 (2019) 37-40",
        },
        "notes": "Exact integer coordinates in [0,6]^5; 367 distinct points; independently verified by big-integer bitmask box check and direct cyclic-Chebyshev pair loop. This is a reproduction of the known size-367 record, not a baseline improvement.",
    }
    wpath = os.path.join(HERE, wid + ".json")
    with open(wpath, "w", encoding="utf-8") as f:
        json.dump(witness, f, indent=2)
    with open(wpath, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    out["witness_file"] = {"path": os.path.basename(wpath), "sha256": sha,
                           "witness_id": wid, "d": 5, "M": 367,
                           "kind": "discrete_z7", "beats_baseline": False,
                           "representation": "materialised"}

    # variants: nearby denominators and the floor(7i/382) map, same offset c
    variants = []
    for q in [109, 110, 111, 112]:
        res = pipeline(S, (40, 123, 40, 123, 40), q)
        if not res.get("valid_symbol_range", True):
            variants.append({"denom": q, "valid_symbol_range": False})
            continue
        variants.append({
            "map": f"floor(2*(i+c)/{q})",
            "M_size": res["M_size"],
            "candidate_graph_vertices": res["candidate_graph_vertices"],
            "candidate_graph_edges": res["candidate_graph_edges"],
            "extension_alpha": res["extension_alpha"],
            "total": res["R_size"],
        })
    res7 = pipeline(S, (40, 123, 40, 123, 40), None, map_kind="7i/n")
    variants.append({
        "map": "floor(7*(i+c)/382)",
        "M_size": res7["M_size"],
        "candidate_graph_vertices": res7["candidate_graph_vertices"],
        "candidate_graph_edges": res7["candidate_graph_edges"],
        "extension_alpha": res7["extension_alpha"],
        "total": res7["R_size"],
    })
    out["adaptation_variants_tested"] = {
        "note": "Only the paper's q=109 gives 367; nearby rational maps give smaller totals. None reaches 368.",
        "variants": variants,
        "max_total_found": max([v["total"] for v in variants if "total" in v] + [367]),
        "found_ge_368": any(v.get("total", 0) >= 368 for v in variants),
    }
    out["elapsed_seconds"] = round(time.time() - t0, 2)
    out["conclusion"] = {
        "reproduced_PS_section3": True,
        "R_size": 367,
        "baseline_beating": False,
        "baseline_root_d5": "367^(1/5)=3.2578... < 3.2588407547461085",
    }
    save_json(os.path.join(HERE, "adaptation_results.json"), out)
    # print concise summary
    print(json.dumps({
        "paper_reproduction": out["paper_reproduction"],
        "R_two_method_verification": {
            "ok": ver["ok"],
            "method_A_ok": ver["method_A_bigint_bitmask_box"]["ok"],
            "method_B_ok": ver["method_B_direct_pairwise_chebyshev"]["ok"],
            "method_B_min_maxdist": ver["method_B_direct_pairwise_chebyshev"]["min_over_pairs_of_max_coordinate_cyclic_distance"],
        },
        "seed_comparison": out.get("seed_comparison"),
        "witness_file": out["witness_file"],
        "adaptation_variants_tested": out["adaptation_variants_tested"],
        "elapsed_seconds": out["elapsed_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
