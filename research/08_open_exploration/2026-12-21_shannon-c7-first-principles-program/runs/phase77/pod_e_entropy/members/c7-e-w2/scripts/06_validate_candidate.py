#!/usr/bin/env python3
r"""06_validate_candidate.py -- exact independent validation of a Phase77 n21
D7633 candidate K (7x21 over F7).

Checks: RREF rank7 + canonical pivots, staged + independent int16 brute +
zero-shared w3 brute hitting bad 0 / 823542, exact D via 10+11 MITM and via
independent 3^14 free-variable enumeration (set + weights identical), exact
D via zero-shared w3 MITM, three stats paths (n21 stats_from_D,
tensor_lib.trie_stats_np, tensor_lib.trie_stats_ref) + zero-shared w3 trie,
Decimal80 R_phi/R2, C++ FastOrderEval identity, and comparison with the
Phase77 brief baseline R_phi .9594114929005704-.9594114929005713 / R2 .6098371161027787.

Usage: python -B -W error scripts/06_validate_candidate.py \
          --candidate outputs/new_best_candidate.json \
          --out outputs/final_validation.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402
import own_lib as OL  # noqa: E402
import p77_lib as M  # noqa: E402

BRIEF_RPHI = 0.9594114929005713
BRIEF_R2 = 0.6098371161027787
BRIEF_D = 7633
BRIEF_PIVOTS = (0, 1, 2, 3, 4, 5, 13)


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


def extract_K(obj):
    if isinstance(obj, list):
        return obj
    if isinstance(obj, dict):
        for k in ("K", "rows"):
            if k in obj:
                return obj[k]
        for k in ("best", "candidate", "new_best"):
            if k in obj and isinstance(obj[k], (dict, list)):
                return extract_K(obj[k])
    raise SystemExit("no K/rows found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--out", default=str(OUT / "final_validation.json"))
    ap.add_argument("--label", default=None)
    ap.add_argument("--full-enum", action="store_true", default=True)
    ap.add_argument("--allow-equal", action="store_true",
                    help="validate the baseline itself (at/below brief instead of strictly below)")
    ap.add_argument("--expected-d", type=int, default=None,
                    help="expected |D| (defaults to candidate JSON D or 7633)")
    args = ap.parse_args()
    t0 = time.time()
    with open(args.candidate) as f:
        obj = json.load(f)
    K = np.array(extract_K(obj), dtype=np.int64) % 7
    label = args.label or args.candidate
    expected_D = args.expected_d
    if expected_D is None and isinstance(obj, dict) and isinstance(obj.get("D"), int):
        expected_D = int(obj["D"])
    if expected_D is None:
        expected_D = BRIEF_D
    checks = []

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    check("input_shape_7x21", K.shape == (7, 21), str(K.shape))
    rr = L.rref_mod7(K)
    check("rref_rank7", rr is not None)
    if rr is None:
        L.save_json(Path(args.out), {"input": label, "checks": checks,
                                     "all_pass": False, "n_checks": len(checks),
                                     "n_pass": sum(c["pass"] for c in checks)})
        return 1
    R, piv = rr
    check("input_is_canonical_rref", bool(np.array_equal(R, K)),
          f"pivots={[int(x) for x in piv]}")
    check("pivots", True, str([int(x) for x in piv]))
    ok_id = all(K[i, int(piv[i])] == 1 for i in range(7)) and all(
        K[i, int(c)] == 0 for i in range(7) for c in piv if int(c) != int(piv[i]))
    check("pivot_identity_block", bool(ok_id))

    bad_staged = L.hitting_bad(R)
    check("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")
    brute = L.full_hitting_bad_brute(R)
    check("brute_hitting_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542, json.dumps(brute))
    hb = OL.hitting_brute(K)
    check("w3_hitting_brute_bad0_of_823542",
          hb["bad"] == 0 and hb["n_nonzero_codewords"] == 823542,
          json.dumps({k: hb[k] for k in ["n_nonzero_codewords", "bad", "hit_min", "hit_max"]}))

    D, wt = L.buildD(R)
    Df, wtf = M.buildD_fast(R)
    wm = {tuple(d): int(w) for d, w in zip(D.tolist(), wt.tolist())}
    wf = {tuple(d): int(w) for d, w in zip(Df.tolist(), wtf.tolist())}
    check("D_size", len(D) > 0, f"|D|={len(D)}")
    check("D_fast_set_equals_n21_mitm", set(wm) == set(wf))
    check("D_fast_weights_equal_by_row", wm == wf)
    check("D_rows_in_kernel", bool(not np.any((D.astype(np.int64) @ K.T) % 7)))
    check("D_symbols_0_1_6", bool(np.all(np.isin(D, [0, 1, 6]))), str(np.unique(D).tolist()))
    check("D_weights_match_count_nonzero",
          bool(np.array_equal(wt.astype(np.int64), (D != 0).sum(axis=1).astype(np.int64))))
    check("D_rows_distinct", len(wm) == len(D), f"{len(wm)} vs {len(D)}")
    check("D_size_equals_expected", len(D) == expected_D,
          f"|D|={len(D)} expected={expected_D}")

    if args.full_enum:
        t = time.time(); De = rref_kernel_enum(R); t_enum = time.time() - t
        em = {tuple(d): int(w) for d, w in
              zip(De.tolist(), (De != 0).sum(axis=1).astype(np.int8).tolist())}
        check("D_mitm_equals_enum_sets", set(wm) == set(em),
              f"|mitm|={len(wm)} |enum|={len(em)} symdiff={len(set(wm) ^ set(em))}")
        check("D_weights_match_enum", wm == em)
    else:
        t_enum = None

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

    rr_o = OL.rref_gf7(K)
    check("w3_rref_rank7_is_rref", rr_o is not None and OL.is_rref(K),
          str(rr_o[1] if isinstance(rr_o, tuple) else rr_o))
    hp = OL.hitting_projective(K)
    check("w3_hitting_projective_all_lines_cover",
          hp["lines_missing_a_class"] == 0 and hp["formula_matches_brute_per_line"],
          json.dumps(hp)[:160])
    Dold, wtold = OL.mitm_D(K, return_weights=True)
    Do = np.where(Dold == -1, 6, Dold).astype(np.int8)
    set_o = set(map(tuple, Do.tolist()))
    check("w3_mitm_D_set_equals_n21_mitm", set_o == set(wm),
          f"|w3|={len(set_o)} |n21|={len(wm)} symdiff={len(set_o ^ set(wm))}")
    check("w3_mitm_weights_match",
          {tuple(d): int(w) for d, w in zip(Do.tolist(), wtold.tolist())} == wm)
    tf = OL.trie_float(Dold)
    md = max(abs(tf["R_phi"] - st["R_phi"]), abs(tf["R2"] - st["R2"]),
             abs(tf["R_J"] - st["R_J"]), abs(tf["R_full"] - st["R_full"]))
    check("w3_trie_float_equals_n21_stats_within_1e-10", md < 1e-10,
          f"maxdiff={md:.3e} w3_Rphi={tf['R_phi']!r}")
    from decimal import getcontext
    getcontext().prec = 80
    td = OL.trie_decimal(Dold, order=list(range(21)), prec=80)
    dec = {k: OL.dec_str(td[k], 70) for k in ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "Z", "C_full"]}
    check("w3_decimal80_Rphi_consistent_with_float",
          abs(float(td["R_phi"]) - st["R_phi"]) < 1e-12, dec["R_phi"])
    check("w3_decimal80_R2_consistent_with_float",
          abs(float(td["R2"]) - st["R2"]) < 1e-12, dec["R2"])

    fo_c = M.FastOrderEval(D, wt)
    r_id = fo_c.rphi(list(range(21)))
    check("fastordercpp_identity_equals_stats", abs(r_id - st["R_phi"]) < 1e-10,
          f"{r_id!r} vs {st['R_phi']!r} diff={r_id - st['R_phi']:.3e}")

    if args.allow_equal:
        check("at_or_below_brief_R_phi",
              st["R_phi"] <= BRIEF_RPHI + 1e-12,
              f"R_phi={st['R_phi']!r} brief={BRIEF_RPHI!r} delta={st['R_phi']-BRIEF_RPHI:.6e}")
    else:
        check("strictly_below_brief_R_phi_by_over_1e-12",
              st["R_phi"] < BRIEF_RPHI - 1e-12,
              f"R_phi={st['R_phi']!r} brief={BRIEF_RPHI!r} delta={st['R_phi']-BRIEF_RPHI:.6e}")
    check("no_R_phi_le_0", st["R_phi"] > 0, repr(st["R_phi"]))
    check("R2_given", True, repr(st["R2"]))

    all_pass = all(c["pass"] for c in checks)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p77-w2",
        "input": label,
        "K": [[int(x) for x in row] for row in R.tolist()],
        "rank": 7, "pivots": [int(x) for x in piv],
        "hit_bad_staged": int(bad_staged), "hitting_brute": brute,
        "D": int(len(D)), "Z": st["Z"], "E_a": st["E_a"], "target": st["target"],
        "C_full": st["C_full"], "stats": st,
        "R_phi": st["R_phi"], "R2": st["R2"], "R_J": st["R_J"], "R_full": st["R_full"],
        "R_phi_hex": float(st["R_phi"]).hex(), "R2_hex": float(st["R2"]).hex(),
        "brief_R_phi": BRIEF_RPHI, "brief_R2": BRIEF_R2,
        "delta_R_phi_vs_brief": st["R_phi"] - BRIEF_RPHI,
        "delta_R2_vs_brief": st["R2"] - BRIEF_R2,
        "decimal80": dec,
        "checks": checks, "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "all_pass": bool(all_pass),
        "elapsed_sec": round(time.time() - t0, 2),
        "timings": {"enum": t_enum},
    }
    L.save_json(Path(args.out), out)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"R_phi={st['R_phi']!r} R2={st['R2']!r} D={len(D)} pivots={list(piv)} elapsed={out['elapsed_sec']}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
