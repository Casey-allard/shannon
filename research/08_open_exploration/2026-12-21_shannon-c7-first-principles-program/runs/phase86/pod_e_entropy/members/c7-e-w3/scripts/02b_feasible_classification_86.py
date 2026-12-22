#!/usr/bin/env python3
"""Phase 86 c7-e-w3: classify ALL 3020 feasible single-column replacement
vectors v in F7^4 for n12 K12.

For each column j, enumerate all 7^4=2401 v and keep those satisfying the
critical-word feasibility criterion (validated against direct brute in 02).
Each feasible v is placed in exactly one category:
  zero (v=0, identity),
  single_and_shear (both a single-entry vector and a multiple of a column),
  single_only, shear_only, signflip_only (v=5*K[:,j] when not above),
  genuinely_new (neither single-entry nor shear vector: not reachable by any
  single-entry edit nor by any elementary column shear).
Also records how many feasible v lie in ker B_j (dim 4-r_j, always feasible).

Pins are the numbers computed by Phase86 00b/02.  All checks must pass.
Writes outputs/02b_feasible_classification.json.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import baseline_data_12 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CHECKS = []

# Pinned partition (from Phase86 00b/02 derivation).
PINNED = {
    0: {"zero": 1, "single_only": 0, "shear_only": 0, "single_and_shear": 2,
        "both_no": 1, "signflip": 0, "kernel": 0},
    1: {"zero": 1, "single_only": 0, "shear_only": 7, "single_and_shear": 13,
        "both_no": 77, "signflip": 0, "kernel": 48},
    2: {"zero": 1, "single_only": 0, "shear_only": 14, "single_and_shear": 19,
        "both_no": 652, "signflip": 0, "kernel": 342},
    3: {"zero": 1, "single_only": 0, "shear_only": 1, "single_and_shear": 8,
        "both_no": 18, "signflip": 0, "kernel": 6},
    4: {"zero": 1, "single_only": 0, "shear_only": 1, "single_and_shear": 1,
        "both_no": 1, "signflip": 0, "kernel": 0},
    5: {"zero": 1, "single_only": 0, "shear_only": 0, "single_and_shear": 7,
        "both_no": 5, "signflip": 1, "kernel": 6},
    6: {"zero": 1, "single_only": 0, "shear_only": 13, "single_and_shear": 19,
        "both_no": 652, "signflip": 1, "kernel": 342},
    7: {"zero": 1, "single_only": 0, "shear_only": 8, "single_and_shear": 14,
        "both_no": 662, "signflip": 1, "kernel": 342},
    8: {"zero": 1, "single_only": 0, "shear_only": 13, "single_and_shear": 19,
        "both_no": 652, "signflip": 1, "kernel": 342},
    9: {"zero": 1, "single_only": 0, "shear_only": 0, "single_and_shear": 1,
        "both_no": 0, "signflip": 0, "kernel": 0},
    10: {"zero": 1, "single_only": 0, "shear_only": 2, "single_and_shear": 7,
         "both_no": 18, "signflip": 0, "kernel": 6},
    11: {"zero": 1, "single_only": 0, "shear_only": 7, "single_and_shear": 13,
         "both_no": 77, "signflip": 0, "kernel": 48},
}


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def all_vecs(m):
    idx = np.arange(7 ** m, dtype=np.int64)
    out = np.empty((len(idx), m), dtype=np.int64)
    z = idx.copy()
    for t in range(m - 1, -1, -1):
        out[:, t] = z % 7
        z //= 7
    return out


def main():
    t0 = time.time()
    K = np.array(A.K12, dtype=np.int64)
    r, n = K.shape
    with open(os.path.join(OUT, "critical_words.json"), "r") as fh:
        cw = json.load(fh)
    cc = np.asarray(cw["coeff"], dtype=np.int64)
    cv = np.asarray(cw["val"], dtype=np.int64)
    cj = np.asarray(cw["col"], dtype=np.int64)
    bycol = {j: (cc[cj == j], cv[cj == j]) for j in range(n)}
    V = all_vecs(r)
    single = set()
    for i in range(r):
        for t in range(1, 7):
            v = [0] * r
            v[i] = t
            single.add(tuple(v))
    shearvecs = {}
    for k in range(n):
        for a in range(1, 7):
            shearvecs.setdefault(
                tuple(int(x) for x in ((a * K[:, k]) % 7).tolist()), []).append((k, a))
    chk("single_vectors_24", len(single) == 24)
    chk("distinct_shear_vectors_48", len(shearvecs) == 48)
    chk("single_cap_shear_24", len(single & set(shearvecs)) == 24)

    out_rows = []
    total = 0
    all_new = {}
    for j in range(n):
        E, c = bycol[j]
        nv = (c[None, :] + V @ E.T) % 7
        ok = np.all((nv == 3) | (nv == 4), axis=1)
        feas = V[ok]
        B, piv = L.rref_gf7(E)
        kv = np.all((V @ B.T) % 7 == 0, axis=1)
        cls = {"zero": 0, "single_only": 0, "shear_only": 0,
               "single_and_shear": 0, "both_no": 0, "signflip": 0, "kernel": 0}
        newv = []
        for vv, kok in zip(feas.tolist(), kv[ok].tolist()):
            if all(x == 0 for x in vv):
                cls["zero"] += 1
                continue
            if kok:
                cls["kernel"] += 1
            tv = tuple(vv)
            s = tv in single
            sh = tv in shearvecs
            if s and sh:
                cls["single_and_shear"] += 1
            elif s:
                cls["single_only"] += 1
            elif sh:
                if shearvecs[tv] == [(j, 5)]:
                    cls["signflip"] += 1
                else:
                    cls["shear_only"] += 1
            else:
                cls["both_no"] += 1
                newv.append(vv)
        pinned = PINNED[j]
        chk("col%d_classification_equals_pinned" % j, cls == pinned,
            {"got": cls, "pinned": pinned})
        partition = (cls["zero"] + cls["single_only"] + cls["shear_only"] +
                     cls["single_and_shear"] + cls["both_no"] + cls["signflip"])
        chk("col%d_partition_sum_equals_feasible_count" % j,
            partition == len(feas),
            {"partition": partition, "feasible": int(len(feas))})
        chk("col%d_nonzero_kernel_count_equals_7pow(4-rj)-1" % j,
            cls["kernel"] == (7 ** (4 - len(piv)) - 1),
            {"kernel": cls["kernel"], "r_j": len(piv)})
        total += len(feas)
        all_new[str(j)] = newv
        out_rows.append({"col": j, "feasible_count": int(len(feas)),
                         "r_j": len(piv), "pivots_of_E_basis": [int(x) for x in piv],
                         "classification": cls,
                         "genuinely_new_count": len(newv),
                         "genuinely_new_v": newv})
    chk("total_feasible_3020", total == 3020, total)
    tot_new = sum(x["genuinely_new_count"] for x in out_rows)
    chk("total_genuinely_new_2815", tot_new == 2815, tot_new)
    out = {
        "phase": 86, "member": "c7-e-w3",
        "script": "02b_feasible_classification_86.py",
        "note": ("All feasible v = K'[:,j]-K[:,j] in F7^4 for n12 K12, "
                 "classified against the 24 single-entry vectors and 48 "
                 "distinct column-shear vectors (24 overlap). 'both_no' = "
                 "genuinely new feasible replacements (neither single-entry "
                 "nor shear)."),
        "n_columns": n, "total_feasible_v": total,
        "total_genuinely_new_v": tot_new,
        "total_single_entry_or_shear_feasible": total - tot_new,
        "rows": out_rows,
        "seconds": round(time.time() - t0, 2),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
    }
    with open(os.path.join(OUT, "02b_feasible_classification.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS  all_ok=%s  seconds=%.1f" %
          (npass, len(CHECKS), all(c["ok"] for c in CHECKS),
           time.time() - t0))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
