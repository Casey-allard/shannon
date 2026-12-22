#!/usr/bin/env python3
"""Phase 94 c7-e-w3: fast exact feasibility / guidance counts on n30.

Uses the only single-hit (critical) words of the product K21 (+) K9:
the embedded n21 single-hit words and n9 single-hit words (mixed nonzero
words have >=2 hits).  A modification changing only column j can make a
codeword bad only if it is a baseline single-hit word at column j; this
gives exact feasibility counts.  Also verifies rowspace gauge ties and
non-sign scaling infeasibility.  No candidate is claimed from guidance.

Writes outputs/03_feasibility_guidance.json.
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)
CHECKS = []


def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def main():
    t_all = time.time()
    K21 = np.array(A.K21, dtype=np.int64)
    K9 = np.array(A.K_ORDER, dtype=np.int64)
    K30 = A.K30.astype(np.int64)
    h21 = H.scan_hitting(K21, chunk=500000, collect=True)
    h9 = H.scan_hitting(K9, chunk=200000, collect=True)
    c21 = h21["crit_coeff"].astype(np.int64)
    col21 = h21["crit_col"].astype(np.int64)
    val21 = h21["crit_val"].astype(np.int64)
    c9 = h9["crit_coeff"].astype(np.int64)
    col9 = h9["crit_col"].astype(np.int64)
    val9 = h9["crit_val"].astype(np.int64)
    n21 = len(val21)
    n9 = len(val9)
    E21 = np.hstack([c21, np.zeros((n21, 3), dtype=np.int64)])
    E9 = np.hstack([np.zeros((n9, 7), dtype=np.int64), c9])
    V21 = (E21 @ K30) % 7
    V9 = (E9 @ K30) % 7
    ok21 = all(int(((V21[r] == 3) | (V21[r] == 4)).sum()) == 1 and
               V21[r, col21[r]] == val21[r] for r in range(n21))
    ok9 = all(int(((V9[r] == 3) | (V9[r] == 4)).sum()) == 1 and
              V9[r, 21 + col9[r]] == val9[r] for r in range(n9))
    cat = np.convolve(np.concatenate([[1], h21["hit_hist"][1:]]),
                      np.concatenate([[1], h9["hit_hist"][1:]]))
    chk("critical_counts_embedded_unique_and_hist_sum",
        ok21 and ok9 and int(cat[1]) == n21 + n9,
        {"n21_single_hit": n21, "n9_single_hit": n9,
         "total": n21 + n9, "convolution_single": int(cat[1])})
    print("critical single-hit words: n21=%d n9=%d total=%d" %
          (n21, n9, n21 + n9), flush=True)

    # single-entry feasibility (exact)
    allowed = {}
    single = []
    for i in range(10):
        for j in range(30):
            if j < 21:
                sel = col21 == j
                cc = c21[sel]
                vv = val21[sel]
                ai = (np.zeros(len(vv), dtype=np.int64) if i >= 7
                      else cc[:, i])
            else:
                sel = col9 == (j - 21)
                cc = c9[sel]
                vv = val9[sel]
                ai = (np.zeros(len(vv), dtype=np.int64) if i < 7
                      else cc[:, i - 7])
            vs = []
            for v in range(7):
                if v == int(K30[i, j]):
                    continue
                delta = (v - int(K30[i, j])) % 7
                nz = ai != 0
                ok = True if not np.any(nz) else bool(np.all(
                    (((vv[nz] + ai[nz] * delta) % 7) == 3) |
                    (((vv[nz] + ai[nz] * delta) % 7) == 4)))
                if ok:
                    vs.append(v)
                    single.append((i, j, v))
            allowed["%d,%d" % (i, j)] = vs
    n_in = sum(1 for i, j, v in single if (i < 7) == (j < 21))
    n_cross = len(single) - n_in
    n_cross_entries = 7 * 9 + 3 * 21
    chk("single_entry_feasible_counts_internal_external",
        len(single) == n_in + n_cross and
        n_cross == n_cross_entries * 6,
        {"total": len(single), "inside_block": n_in,
         "cross_block": n_cross, "cross_entries": n_cross_entries})
    print("single-entry feasible: total=%d inside=%d cross=%d" %
          (len(single), n_in, n_cross), flush=True)

    # column replacements (exact): for j<21 new column top7 matters,
    # bottom3 free; for j>=21 bottom3 matters, top7 free.
    V7 = np.array(list(itertools.product(range(7), repeat=7)), dtype=np.int64)
    V3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    cnt7 = {}
    cnt3 = {}
    for j in range(21):
        sel = col21 == j
        E = c21[sel]
        if len(E) == 0:
            cnt7[str(j)] = 7 ** 7
            continue
        ok = np.all((((V7 @ E.T) % 7) == 3) |
                    (((V7 @ E.T) % 7) == 4), axis=1)
        cnt7[str(j)] = int(ok.sum())
    for j in range(9):
        sel = col9 == j
        E = c9[sel]
        if len(E) == 0:
            cnt3[str(j)] = 7 ** 3
            continue
        ok = np.all((((V3 @ E.T) % 7) == 3) |
                    (((V3 @ E.T) % 7) == 4), axis=1)
        cnt3[str(j)] = int(ok.sum())
    total_col = int(sum(cnt7.values()) * 7 ** 3 +
                    sum(cnt3.values()) * 7 ** 7)
    chk("column_replacement_counts_in_range_and_positive",
        all(1 <= v <= 7 ** 7 for v in cnt7.values()) and
        all(1 <= v <= 7 ** 3 for v in cnt3.values()) and
        total_col > 0,
        {"sum_cnt7": int(sum(cnt7.values())),
         "sum_cnt3": int(sum(cnt3.values())),
         "total_feasible_v10_vectors": total_col})
    print("column replacements: sum_cnt7=%d sum_cnt3=%d total=%d" %
          (int(sum(cnt7.values())), int(sum(cnt3.values())), total_col),
          flush=True)

    # shears K[:,j] += s K[:,k] (s in 1..6): exact feasibility
    sh = []
    for j in range(30):
        if j < 21:
            cc = c21[col21 == j]
            vv = val21[col21 == j]
            # a @ K[:,k] for pure-n21 word a=(cc,0)
            contrib = (cc @ K21[:, :]) % 7 if j < 21 else None
        else:
            cc = c9[col9 == (j - 21)]
            vv = val9[col9 == (j - 21)]
            contrib = (cc @ K9[:, :]) % 7
        for k in range(30):
            if j == k:
                continue
            if j < 21:
                if k < 21:
                    con = contrib[:, k]
                else:
                    con = np.zeros(len(vv), dtype=np.int64)
            else:
                if k < 21:
                    con = np.zeros(len(vv), dtype=np.int64)
                else:
                    con = contrib[:, k - 21]
            for s in range(1, 7):
                nv = (vv + s * con) % 7
                if bool(np.all((nv == 3) | (nv == 4))):
                    sh.append((j, k, s))
    same = [x for x in sh if (x[0] < 21) == (x[1] < 21)]
    cross = [x for x in sh if (x[0] < 21) != (x[1] < 21)]
    chk("shear_feasible_counts_sum_and_bounds",
        0 < len(sh) <= 30 * 29 * 6 and
        len(sh) == len(same) + len(cross),
        {"candidates": 30 * 29 * 6, "feasible": len(sh),
         "same_block": len(same), "cross_block": len(cross)})
    print("shears feasible: %d / %d (same %d cross %d)" %
          (len(sh), 30 * 29 * 6, len(same), len(cross)), flush=True)

    # non-sign scalings
    bad = {}
    for j in range(30):
        for s in [2, 3, 4, 5]:
            if j < 21:
                vv = val21[col21 == j]
            else:
                vv = val9[col9 == (j - 21)]
            nv = (vv * s) % 7
            bad["%d,%d" % (j, s)] = int(np.sum(~((nv == 3) | (nv == 4))))
    chk("nonsign_scalings_all_break_hitting",
        120 == len(bad) and min(bad.values()) >= 1,
        {"candidates": 120, "min_bad": int(min(bad.values())),
         "max_bad": int(max(bad.values()))})

    # sign scalings of columns: exact relabeling ties (D -> D diag(sign))
    D21, _ = L.mitm_D(K21, split=(10, 11), return_weights=True)
    D9, _ = L.mitm_D(K9, split=(4, 5), return_weights=True)
    D30 = L.cartesian_D(D21, D9)
    tf0 = L.trie_float(D30)
    rngs = np.random.default_rng(940067)
    sign_ties = 0
    maxdev = 0.0
    for _ in range(5):
        sg = rngs.choice([-1, 1], size=30).astype(np.int8)
        Dp = (D30 * sg[None, :]).astype(np.int8)
        tfp = L.trie_float(Dp)
        dev = abs(tfp["R_phi"] - tf0["R_phi"])
        maxdev = max(maxdev, dev)
        if dev < 1e-12:
            sign_ties += 1
    chk("random_column_sign_scalings_are_exact_ties",
        sign_ties == 5, {"ties": sign_ties, "maxdev": maxdev})

    # gauges: rowspace-preserving operations
    R0 = L.rref_gf7(K30)[0]
    rng = np.random.default_rng(940069)
    glok = 0
    for _ in range(20):
        while True:
            M = rng.integers(0, 7, size=(10, 10), dtype=np.int64)
            if L.rank_gf7(M) == 10:
                break
        if np.array_equal(L.rref_gf7((M @ K30) % 7)[0], R0):
            glok += 1
    shok = 0
    for i in range(10):
        for k in range(10):
            if i == k:
                continue
            for s in range(1, 7):
                Kp = K30.copy()
                Kp[i] = (Kp[i] + s * Kp[k]) % 7
                if np.array_equal(L.rref_gf7(Kp)[0], R0):
                    shok += 1
    swok = 0
    for i in range(10):
        for k in range(i + 1, 10):
            Kp = K30.copy()
            Kp[[i, k]] = Kp[[k, i]]
            if np.array_equal(L.rref_gf7(Kp)[0], R0):
                swok += 1
    chk("row_GL20_rowshears540_rowswaps45_exact_gauges",
        glok == 20 and shok == 540 and swok == 45,
        {"gl": glok, "row_shears": shok, "row_swaps": swok})

    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "03_feasibility_guidance.py",
        "seconds": round(time.time() - t_all, 2),
        "critical_words": {
            "n21": n21, "n9": n9, "n30_total": n21 + n9,
            "n21_by_col": [int((col21 == j).sum()) for j in range(21)],
            "n9_by_col": [int((col9 == j).sum()) for j in range(9)],
            "n21_hit_hist": {str(i): int(c) for i, c in
                             enumerate(h21["hit_hist"]) if c},
            "n9_hit_hist": {str(i): int(c) for i, c in
                            enumerate(h9["hit_hist"]) if c},
        },
        "single_entry": {
            "total_feasible": len(single), "inside_block": n_in,
            "cross_block": n_cross,
            "allowed_values_by_i_j": allowed},
        "single_column_replacements": {
            "feasible_v7_counts_block1": cnt7,
            "feasible_v3_counts_block2": cnt3,
            "total_feasible_v10_vectors": total_col},
        "shears": {
            "total_candidates": 30 * 29 * 6, "total_feasible": len(sh),
            "same_block_feasible": len(same),
            "cross_block_feasible": len(cross),
            "feasible_list_j_k_s": sh},
        "nonsign_scalings": {
            "candidates": 120, "min_bad": int(min(bad.values())),
            "max_bad": int(max(bad.values())), "all_break_hitting": True},
        "gauges": {
            "row_GL10_ties": glok, "row_shears_ties": shok,
            "row_swaps_ties": swok,
            "sign_scaling_random_ties": sign_ties,
            "sign_scaling_maxdev": maxdev,
            "note": ("+1/-1 column sign scalings are exact trie-metric "
                     "relabeling ties; non-sign s in {2,3,4,5} all break "
                     "hitting.")},
        "scope": ("exact feasibility counts only; searching structural "
                  "moves is w1/w2 scope.  No candidate claimed here."),
        "checks_total": len(CHECKS),
        "checks_passed": int(sum(1 for c in CHECKS if c["ok"])),
        "all_checks_ok": bool(all(c["ok"] for c in CHECKS)),
        "checks": CHECKS,
        "no_global_proof": True,
    }
    with open(os.path.join(OUT, "03_feasibility_guidance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    npass = sum(1 for c in CHECKS if c["ok"])
    print("CHECKS %d/%d PASS seconds=%.1f" %
          (npass, len(CHECKS), time.time() - t_all))
    if npass != len(CHECKS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
