"""Round-2 finalization for lq-p1-w21 (d6 explicit algebraic/coset/quotient/
product constructions).  Verifies: START M=1120, best r=4 order-49 coset
union lift (alpha=18 -> M=882), best R1 product lift d5_seed x A1 (367x3=1101).
No construction exceeds M=1120, so no witness is written.
"""
import itertools
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w21_common as C
import w21_coset as K

START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def kernel_basis(M, d):
    A = [[int(M[i][j]) % 7 for j in range(d)] for i in range(len(M))]
    r = len(A)
    pivots = []
    row = 0
    for col in range(d):
        piv = None
        for i in range(row, r):
            if A[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        inv = pow(A[row][col], -1, 7)
        A[row] = [(x * inv) % 7 for x in A[row]]
        for i in range(r):
            if i != row and A[i][col] != 0:
                f = A[i][col]
                A[i] = [(A[i][j] - f * A[row][j]) % 7 for j in range(d)]
        pivots.append(col)
        row += 1
        if row == r:
            break
    free = [c for c in range(d) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * d
        v[f] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][f]) % 7
        basis.append(tuple(v))
    return basis


def enumerate_subspace(basis, d):
    pts = set()
    for coeffs in itertools.product(range(7), repeat=len(basis)):
        v = [0] * d
        for c, b in zip(coeffs, basis):
            if c:
                for j in range(d):
                    v[j] = (v[j] + c * b[j]) % 7
        pts.add(tuple(v))
    return sorted(pts)


def lift_coset(M, d, S_vertices):
    r = len(M)
    rep = {}
    for xc in range(7 ** d):
        x = K.decode_vec(xc, d)
        y = tuple(sum(int(M[i][j]) * x[j] for j in range(d)) % 7
                  for i in range(r))
        yc = K.encode_vec(y)
        if yc not in rep:
            rep[yc] = x
    Hpts = enumerate_subspace(kernel_basis(M, d), d)
    out = []
    for sc in S_vertices:
        x0 = rep[sc]
        for h in Hpts:
            out.append(tuple((x0[j] + h[j]) % 7 for j in range(d)))
    return sorted(set(out))


def main():
    out = {"agent": "lq-p1-w21", "pod": "pod1_d6_push",
           "kind": "round2_d6_explicit_construction_tables", "d": 6,
           "start_M": 1120, "certified_baseline": str(C.CERT_BASELINE),
           "threshold_beating_baseline": 1198, "constructions": {}}

    # ---- START witness verification --------------------------------------
    with open(START, "rb") as f:
        raw = f.read()
    start = json.loads(raw)
    pts_start = [tuple(p) for p in start["points"]]
    import hashlib
    res_start = C.verify(pts_start, 6)
    out["start_witness"] = {
        "path": os.path.relpath(START, os.path.join(HERE, "..", "..", "..", "..", "..", "..")),
        "claimed_M": start["claimed_M"], "actual_M": len(pts_start),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "verification": res_start,
        "beats_certified_baseline": C.beats_baseline(len(pts_start), 6),
    }
    assert res_start["ok"] and len(pts_start) == 1120
    print("START M=1120 verified two-method ok; sha256",
          out["start_witness"]["sha256"], flush=True)

    # ---- best r=4 order-49 coset union (alpha=18 -> 882) -----------------
    with open(os.path.join(HERE, "search_d6_r4_best_a.json")) as f:
        best4 = json.load(f)
    M4 = np.array(best4["matrix"], dtype=np.int16)
    pts882 = lift_coset(M4, 6, best4["S_vertices"])
    res882 = C.verify(pts882, 6)
    assert res882["ok"] and len(pts882) == 882
    out["constructions"]["d6_r4_coset_order49_best"] = {
        "quotient_codim_r": 4, "H_dim": 2, "subgroup_order": 49,
        "alpha": best4["alpha"], "absD": best4["absD"],
        "matrix": best4["matrix"], "M": len(pts882),
        "verification": res882,
        "beats_1120": len(pts882) > 1120,
        "beats_certified_baseline": C.beats_baseline(len(pts882), 6),
    }
    print("best r=4 coset lift M=%d verified=%s" % (len(pts882), res882["ok"]),
          flush=True)

    # ---- best explicit algebraic product from R1 factors: d5 seed x A1 ---
    pts_d5, path_d5 = C.load_seed(5)
    assert C.verify(pts_d5, 5)["ok"] and len(pts_d5) == 367
    A1 = [(0,), (2,), (4,)]
    assert C.verify(A1, 1)["ok"] and len(A1) == 3
    pts1101 = [tuple(a) + tuple(b) for a in pts_d5 for b in A1]
    res1101 = C.verify(pts1101, 6)
    assert res1101["ok"] and len(pts1101) == 1101
    out["constructions"]["d6_product_seed_d5_x_A1"] = {
        "factors": ["seeds/d5_M367.txt (M=367)", "A1={0,2,4} d=1 (M=3)"],
        "M": len(pts1101), "verification": res1101,
        "beats_1120": len(pts1101) > 1120,
        "beats_certified_baseline": C.beats_baseline(len(pts1101), 6),
    }
    print("product d5_seed x A1 M=%d verified=%s" % (len(pts1101), res1101["ok"]),
          flush=True)

    # ---- heuristic survey summaries --------------------------------------
    def summarize(fn):
        with open(os.path.join(HERE, fn)) as f:
            d = json.load(f)
        al = [x["greedy_alpha"] for x in d["samples"] if "greedy_alpha" in x]
        al.sort()
        return {"samples": len(d["samples"]), "trivial_zero": len(al),
                "alpha_min": al[0], "alpha_median": al[len(al) // 2],
                "alpha_max": al[-1], "best_greedy_M": al[-1] * (49 if d["r"] == 4 else 7)}

    out["heuristic_surveys"] = {
        "r4_fast_greedy_probe_fast_r4.json": summarize("probe_fast_r4.json"),
        "r5_fast_greedy_probe_fast_r5.json": summarize("probe_fast_r5.json"),
    }
    with open(os.path.join(HERE, "search_d6_r4_log_a.json")) as f:
        loga = json.load(f)
    al = sorted(x["alpha_best"] for x in loga["samples"] if "alpha_best" in x)
    out["heuristic_surveys"]["r4_bitset_ILS_search_d6_r4_log_a.json"] = {
        "samples": len(loga["samples"]), "trivial_zero": len(al),
        "alpha_min": al[0], "alpha_median": al[len(al) // 2],
        "alpha_max": al[-1], "best_M": al[-1] * 49,
        "iters": loga["iters"], "restarts": loga["restarts"],
    }
    with open(os.path.join(HERE, "probe_d6_r4.json")) as f:
        pr = json.load(f)
    al2 = sorted(x["alpha_best"] for x in pr["samples"] if "alpha_best" in x)
    out["heuristic_surveys"]["r4_initial_probe_d6_r4.json"] = {
        "samples": len(pr["samples"]), "trivial_zero": len(al2),
        "alpha_max": al2[-1], "best_M": al2[-1] * 49,
    }

    # ---- comparison / honest verdict -------------------------------------
    out["comparison"] = {
        "start_M": 1120,
        "best_verified_R2_algebraic_M": 1101,
        "best_verified_R2_coset_family_M": 882,
        "any_construction_beats_1120": False,
        "any_construction_beats_certified_baseline": False,
        "threshold_for_certified_baseline": 1198,
        "witness_written": False,
        "reason_no_witness": (
            "No explicit algebraic/coset/quotient/product construction in this "
            "Round-2 work reached M>1120; best verified is the R1 product "
            "d5_seed x A1 = 1101 (below 1120), and best new d6 coset-union "
            "lift is 882 (alpha=18, order-49 subgroup)."),
        "negative_evidence_scope": (
            "Random/probed quotient families only (260 trivial r=4 maps fast "
            "greedy alpha<=17; 50 ILS-evaluated r=4 maps alpha<=18; 40 r=5 "
            "maps greedy alpha<=109; block-diagonal (2x3)^2 alpha<=17 in an "
            "inline check). Not an exhaustive optimality proof."),
    }
    with open(os.path.join(HERE, "construction_tables.json"), "w") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print("VERDICT: best verified algebraic M=1101 (<1120); new r4 coset M=882;"
          " no witness; beats_1120=False")


if __name__ == "__main__":
    main()
