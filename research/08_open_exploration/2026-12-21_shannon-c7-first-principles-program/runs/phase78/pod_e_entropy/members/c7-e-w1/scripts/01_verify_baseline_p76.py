#!/usr/bin/env python3
r"""01_verify_baseline_p76.py -- independent exact verification of the CURRENT
Phase77 preferred w1-stateK n21 D7633 record (PHASE77_BRIEF.md):

    R_phi = 0.9594114929005713 (range .9594114929005704-.9594114929008537; Decimal70 .95941149290056995322...),
    rank 7, pivots [0,1,2,3,4,5,13], hitting bad 0 / 823542, D 7633.

Checks use BOTH the shared evaluator stack (n21_lib / tensor_lib) and the
copied zero-shared-code Phase73 w3 audit library (audit/own_lib.py):
  * 7x21 F7, canonical RREF rank 7, pivots [0,1,2,3,4,5,13], identity block.
  * staged hitting bad 0; independent int16 brute bad 0 / 823542;
    w3 zero-shared brute hitting bad 0 / 823542.
  * D via 10+11 MITM: size 7633, kernel membership, symbols {0,1,6},
    weights = count_nonzero, distinct; w3 MITM D equal (set + weights).
  * D via independent free-variable enumeration over 3^14 tuples: identical
    set and weight map.
  * stats via n21_lib.stats_from_D, tensor_lib.trie_stats_np,
    tensor_lib.trie_stats_ref agree < 1e-10; w3 trie_float agrees < 1e-10.
  * brief float values matched; Decimal80 w3 trie reproduces R_phi/R2.
  * C++ FastOrderEval identity matches stats; 5 random permutations match
    the Python FastOrder to < 1e-10.
Writes outputs/01_baseline_verification.json and prints a log.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402
import own_lib as OL  # noqa: E402
import p74_order as PO  # noqa: E402
import p76_lib as M  # noqa: E402

ROWS = [
    [1, 0, 0, 0, 0, 0, 3, 0, 2, 0, 4, 1, 5, 0, 1, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 0, 0, 0, 0, 3, 0, 0, 6, 0, 0, 3, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 3],
    [0, 0, 0, 1, 0, 0, 0, 4, 0, 3, 0, 0, 0, 0, 6, 2, 0, 6, 0, 1, 4],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 2, 2, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 2],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 3, 0, 0, 0],
]
BRIEF = {
    "R_phi": 0.9594114929005713,
    "R2": 0.6098371161027787,
    "R_J": 0.43516182021390915,
    "R_full": -0.49414349013438263,
    "E_a": 7.539485984017253,
    "target": 4.43972136265206,
    "C_full": 0.019340037063971798,
    "Z": 7.832192218161073,
    "D": 7633,
}


def rref_kernel_enum(R, chunk=400000):
    rr = L.rref_mod7(R)
    assert rr is not None
    R2, piv = rr
    rk, n = R2.shape
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    total = 3 ** F
    coef = R2[:, free].astype(np.int64)
    rows = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1
            t //= 3
        pv = (-(Xf @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any():
            continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        pv_ok = pv[ok]
        pv_signed = np.where(pv_ok == 6, -1, pv_ok).astype(np.int8)
        for i, c in enumerate(piv):
            X[:, c] = pv_signed[:, i]
        X[:, free] = Xf[ok].astype(np.int8)
        rows.append(X)
    D = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.int8)
    return np.where(D == -1, 6, D).astype(np.int8)


def main():
    t0 = time.time()
    K = np.array(ROWS, dtype=np.int64) % 7
    checks = []

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    check("input_shape_7x21", K.shape == (7, 21), str(K.shape))
    rr = L.rref_mod7(K)
    check("rref_rank7", rr is not None)
    R, piv = rr
    check("input_is_canonical_rref", bool(np.array_equal(R, K)), f"pivots={list(piv)}")
    check("pivots_0_1_2_3_4_5_13", tuple(int(x) for x in piv) == (0, 1, 2, 3, 4, 5, 13), str(list(piv)))
    ok_id = all(K[i, int(piv[i])] == 1 for i in range(7)) and all(
        K[i, int(c)] == 0 for i in range(7) for c in piv if int(c) != int(piv[i]))
    check("pivot_identity_block", bool(ok_id))

    bad_staged = L.hitting_bad(K)
    check("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")
    brute = L.full_hitting_bad_brute(K)
    check("brute_hitting_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542, json.dumps(brute))

    D, wt = L.buildD(K)
    t = time.time(); Df, wtf = M.buildD_fast(K); t_fast = time.time() - t
    check("D_fast_set_equals_n21_mitm",
          set(map(tuple, Df.tolist())) == set(map(tuple, D.tolist())))
    check("D_fast_weights_equal_by_row",
          {tuple(d): int(w) for d, w in zip(Df.tolist(), wtf.tolist())}
          == {tuple(d): int(w) for d, w in zip(D.tolist(), wt.tolist())})
    check("D_size_7633", len(D) == 7633, f"|D|={len(D)}")
    kern_ok = bool(not np.any((D.astype(np.int64) @ K.T) % 7))
    check("D_rows_in_kernel", kern_ok)
    check("D_symbols_0_1_6", bool(np.all(np.isin(D, [0, 1, 6]))), str(np.unique(D).tolist()))
    check("D_weights_match_count_nonzero",
          bool(np.array_equal(wt.astype(np.int64), (D != 0).sum(axis=1).astype(np.int64))))
    check("D_contains_zero_vector", bool(np.any((D == 0).all(axis=1))),
          f"zero_rows={int(np.sum((D == 0).all(axis=1)))}")
    dset = set(map(tuple, D.tolist()))
    check("D_rows_distinct", len(dset) == len(D), f"{len(dset)} vs {len(D)}")

    t = time.time(); De = rref_kernel_enum(R); t_enum = time.time() - t
    eset = set(map(tuple, De.tolist()))
    check("D_mitm_equals_enum_sets", dset == eset,
          f"|mitm|={len(dset)} |enum|={len(eset)} symdiff={len(dset ^ eset)}")
    wm = {tuple(d): int(w) for d, w in zip(D.tolist(), wt.tolist())}
    wte = (De != 0).sum(axis=1).astype(np.int8)
    we = {tuple(d): int(w) for d, w in zip(De.tolist(), wte.tolist())}
    check("D_weights_match_enum", wm == we)

    st = L.stats_from_D(D, wt)
    Ds = np.where(D == 6, -1, D).astype(np.int8)
    st_np = TL.trie_stats_np(Ds, wt, 21)
    st_ref = TL.trie_stats_ref(Ds, wt, 21)
    pairs_np = [(st["R_phi"], st_np["R_phi"]), (st["R2"], st_np["R2"]),
                (st["R_J"], st_np["R_J"]), (st["R_full"], st_np["R_full"]),
                (st["E_a"], st_np["Ea"]), (st["target"], st_np["target"]),
                (st["C_full"], st_np["C_full"]), (st["Z"], st_np["Z"])]
    max_fast_np = max(abs(a - b) for a, b in pairs_np)
    pairs_ref = [(st["R_phi"], st_ref["R_phi"]), (st["R2"], st_ref["R2"]),
                 (st["R_J"], st_ref["R_J"]), (st["R_full"], st_ref["R_full"]),
                 (st["E_a"], st_ref["Ea"]), (st["target"], st_ref["target"]),
                 (st["C_full"], st_ref["C_full"]), (st["Z"], st_ref["Z"])]
    max_fast_ref = max(abs(a - b) for a, b in pairs_ref)
    check("stats_fast_equals_tensorlib_np", max_fast_np < 1e-10, f"maxdiff={max_fast_np:.3e}")
    check("stats_fast_equals_scalar_ref", max_fast_ref < 1e-10, f"maxdiff={max_fast_ref:.3e}")

    for k, v in BRIEF.items():
        if k == "D":
            continue
        sk = "E_a" if k == "E_a" else k
        tol = 5e-12 if k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z") else 1e-14
        check(f"brief_{k}", abs(st[sk] - v) < tol, f"{st[sk]!r} vs brief {v!r} diff={st[sk]-v:.3e}")

    # ---- zero-shared-code Phase73 w3 library crosscheck ----
    rr_o = OL.rref_gf7(K)
    check("w3_rref_rank7_is_rref", rr_o is not None and OL.is_rref(K), str(rr_o[1] if isinstance(rr_o, tuple) else rr_o))
    hb = OL.hitting_brute(K)
    check("w3_hitting_brute_bad0_of_823542",
          hb["bad"] == 0 and hb["n_nonzero_codewords"] == 823542,
          json.dumps({k: hb[k] for k in ["n_nonzero_codewords", "bad", "hit_min", "hit_max"]}))
    hp = OL.hitting_projective(K)
    check("w3_hitting_projective_all_lines_cover",
          hp["lines_missing_a_class"] == 0 and hp["formula_matches_brute_per_line"],
          json.dumps(hp)[:160])
    t = time.time(); Dold, wtold = OL.mitm_D(K, return_weights=True); t_w3mitm = time.time() - t
    Do = np.where(Dold == -1, 6, Dold).astype(np.int8)
    set_o = set(map(tuple, Do.tolist()))
    check("w3_mitm_D_set_equals_n21_mitm", set_o == dset,
          f"|w3|={len(set_o)} |n21|={len(dset)} symdiff={len(set_o ^ dset)}")
    check("w3_mitm_weights_match",
          {tuple(d): int(w) for d, w in zip(Do.tolist(), wtold.tolist())} == wm)
    tf = OL.trie_float(Dold)
    md = max(abs(tf["R_phi"] - st["R_phi"]), abs(tf["R2"] - st["R2"]),
             abs(tf["R_J"] - st["R_J"]), abs(tf["R_full"] - st["R_full"]))
    check("w3_trie_float_equals_n21_stats_within_1e-10", md < 1e-10,
          f"maxdiff={md:.3e} w3_Rphi={tf['R_phi']!r}")
    from decimal import getcontext
    getcontext().prec = 80
    t = time.time(); td = OL.trie_decimal(Dold, order=list(range(21)), prec=80); t_dec = time.time() - t
    dec = {k: OL.dec_str(td[k], 70) for k in ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full"]}
    check("w3_decimal80_Rphi_consistent_with_float",
          abs(float(td["R_phi"]) - st["R_phi"]) < 1e-12, dec["R_phi"])
    check("w3_decimal80_R2_consistent_with_float",
          abs(float(td["R2"]) - st["R2"]) < 1e-12, dec["R2"])
    check("decimal70_prefix_matches_brief",
          dec["R_phi"].startswith("0.9594114929005699532261769820302845518244489518622456092255"),
          dec["R_phi"])

    # ---- C++ FastOrderEval and Python FastOrder ----
    fo_c = M.FastOrderEval(D, wt)
    r_id = fo_c.rphi(list(range(21)))
    check("fastordercpp_identity_equals_stats", abs(r_id - st["R_phi"]) < 1e-10,
          f"{r_id!r} vs {st['R_phi']!r} diff={r_id - st['R_phi']:.3e}")
    fo_py = PO.FastOrder(D, wt)
    rng = np.random.default_rng(76001)
    max_perm_diff = 0.0
    for _ in range(5):
        perm = rng.permutation(21).tolist()
        a = fo_c.rphi(perm); b = fo_py.rphi(perm)
        max_perm_diff = max(max_perm_diff, abs(a - b))
    check("fastordercpp_equals_python_fastorder_5_perms", max_perm_diff < 1e-10,
          f"maxdiff={max_perm_diff:.3e}")

    all_pass = all(c["pass"] for c in checks)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p77-w1",
        "input": "PHASE77_BRIEF preferred w1-stateK ordered n21 D7633 RREF",
        "K": [[int(x) for x in row] for row in K.tolist()],
        "rank": 7, "pivots": [int(x) for x in piv],
        "hit_bad_staged": int(bad_staged), "hitting_brute": brute,
        "w3_hitting_brute": {k: hb[k] for k in ["n_nonzero_codewords", "bad", "hit_min", "hit_max"]},
        "D": int(len(D)), "stats": st,
        "decimal80": dec,
        "brief_floats": BRIEF,
        "checks": checks, "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "all_pass": bool(all_pass),
        "timings": {"enum": t_enum, "w3_mitm": t_w3mitm, "w3_decimal80": t_dec, "fast_buildD": t_fast},
        "elapsed_sec": round(time.time() - t0, 2),
    }
    L.save_json(OUT / "01_baseline_verification.json", out)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"R_phi={st['R_phi']!r} R2={st['R2']!r} D={len(D)} pivots={list(piv)} elapsed={out['elapsed_sec']}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
