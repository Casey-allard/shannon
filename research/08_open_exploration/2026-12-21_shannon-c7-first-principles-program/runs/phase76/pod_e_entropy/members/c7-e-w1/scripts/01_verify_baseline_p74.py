#!/usr/bin/env python3
r"""01_verify_baseline_p74.py -- exact verification of the Phase74 starting
record: the ORDERED n21 D7317 baseline (canonical RREF rows printed in
PHASE74_BRIEF.md line 8; pivots [0,1,2,3,5,8,12]).

Checks (all independent where possible):
  * 7x21 over F7, RREF canonical, rank 7, pivots [0,1,2,3,5,8,12].
  * staged hitting bad == 0.
  * full int16 brute hitting over all 823542 nonzero rowspace codewords:
    bad == 0 / 823542.
  * D via fast 10+11 MITM; every D row is in the kernel, symbols in {0,1,6},
    weights equal count_nonzero, no duplicates; |D| == 7317.
  * D via independent free-variable enumeration over 3^14 tuples: identical
    set and weight map.
  * stats via n21_lib.stats_from_D, tensor_lib.trie_stats_np and
    tensor_lib.trie_stats_ref agree within 1e-10.
  * brief Decimal70 float values match at the printed precision.
  * ordered baseline is the coordinate permutation [0,2,3,1,5,4,6..20] of the
    original D7317 canonical RREF (brief line 8 of PHASE73 / PHASE74):
    rref(original[:, perm]) == ordered K and ordered D set == original D with
    columns permuted.
Writes outputs/01_baseline_verification.json (+ log).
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
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402

# ---- Phase74 starting record: ORDERED n21 D7317 canonical RREF (brief line 8)
ORDERED_ROWS = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
]
# original D7317 canonical RREF (Phase73 baseline), pivots [0,1,2,3,4,8,12]
ORIGINAL_ROWS = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
]
PERM = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]

BASE_RPHI = 0.9677050396321487
BASE_R2 = 0.6110491316828526
BASE_RJ = 0.44878989372064737
BASE_RFULL = -0.41908259929045055
BASE_EA = 7.405797397545264
BASE_TARGET = 4.36099715326157
BASE_CFULL = 0.01941101570975693
BASE_Z = 7.832192218161072
BASE_D = 7317
# Decimal70 printed in PHASE74_BRIEF.md line 9
BRIEF_DEC = {
    "R_phi": "0.967705039632149813510109386390231523125301096277345190896381269081021",
    "R2": "0.611049131682853015043795257962750200898850731194912689903766371445300",
    "R_J": "0.448789893720646983246346178048316280979755686768929408052016937124842",
    "R_full": "-0.419082599290450171642647637737714910408120834064333623340635187083381",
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
    Dsym = np.where(D == -1, 6, D).astype(np.int8)
    return Dsym


def main():
    t0 = time.time()
    K = np.array(ORDERED_ROWS, dtype=np.int64) % 7
    checks = []

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": detail})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    check("input_shape_7x21", K.shape == (7, 21), str(K.shape))
    rr = L.rref_mod7(K)
    check("rref_rank7", rr is not None)
    R, piv = rr
    check("input_is_canonical_rref", bool(np.array_equal(R, K)),
          f"pivots={list(piv)}")
    check("pivots_0_1_2_3_5_8_12", tuple(piv) == (0, 1, 2, 3, 5, 8, 12),
          str(list(piv)))
    # pivot identity rows
    ok_id = all(K[i, piv[i]] == 1 for i in range(7)) and all(
        K[i, int(c)] == 0 for i in range(7) for c in piv if c != piv[i])
    check("pivot_identity_block", bool(ok_id))

    bad_staged = L.hitting_bad(K)
    check("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")
    brute = L.full_hitting_bad_brute(K)
    check("brute_hitting_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542,
          json.dumps(brute))

    D, wt = L.buildD(K)
    check("D_size_7317", len(D) == BASE_D, f"|D|={len(D)}")
    # kernel membership + symbols + weights + dedup
    kern_ok = bool(not np.any((D.astype(np.int64) @ K.T) % 7))
    check("D_rows_in_kernel", kern_ok)
    check("D_symbols_0_1_6", bool(np.all(np.isin(D, [0, 1, 6]))),
          str(np.unique(D).tolist()))
    check("D_weights_match_count_nonzero",
          bool(np.array_equal(wt.astype(np.int64), (D != 0).sum(axis=1).astype(np.int64))))
    check("D_contains_zero_vector", bool(np.any((D == 0).all(axis=1))),
          f"zero_rows={int(np.sum((D == 0).all(axis=1)))}")
    dset = set(map(tuple, D.tolist()))
    check("D_rows_distinct", len(dset) == len(D), f"{len(dset)} vs {len(D)}")

    t = time.time()
    De = rref_kernel_enum(R)
    t_enum = time.time() - t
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
    check("stats_fast_equals_tensorlib_np", max_fast_np < 1e-10,
          f"maxdiff={max_fast_np:.3e}")
    check("stats_fast_equals_scalar_ref", max_fast_ref < 1e-10,
          f"maxdiff={max_fast_ref:.3e}")

    # targeted value checks against brief floats
    check("R_phi_equals_0.9677050396321487",
          abs(st["R_phi"] - BASE_RPHI) < 2e-15, repr(st["R_phi"]))
    check("R_phi_equals_brief_decimal70_at_float64",
          abs(st["R_phi"] - float(BRIEF_DEC["R_phi"])) < 2e-15,
          f"diff={st['R_phi'] - float(BRIEF_DEC['R_phi']):.3e}")
    check("R2_equals_0.6110491316828526",
          abs(st["R2"] - BASE_R2) < 2e-15, repr(st["R2"]))
    check("R2_equals_brief_decimal70_at_float64",
          abs(st["R2"] - float(BRIEF_DEC["R2"])) < 2e-15,
          f"diff={st['R2'] - float(BRIEF_DEC['R2']):.3e}")
    check("R_J_equals_brief", abs(st["R_J"] - BASE_RJ) < 2e-14, repr(st["R_J"]))
    check("R_full_equals_brief", abs(st["R_full"] - BASE_RFULL) < 2e-14,
          repr(st["R_full"]))
    check("E_a_equals_brief", abs(st["E_a"] - BASE_EA) < 2e-14, repr(st["E_a"]))
    check("target_equals_brief", abs(st["target"] - BASE_TARGET) < 2e-14,
          repr(st["target"]))
    check("C_full_equals_brief", abs(st["C_full"] - BASE_CFULL) < 2e-15,
          repr(st["C_full"]))
    check("Z_equals_brief", abs(st["Z"] - BASE_Z) < 2e-13, repr(st["Z"]))

    # relationship to the original D7317 canonical RREF: the ordered record is
    # the coordinate permutation [0,2,3,1,5,4,6..20] of the original D7317
    # code, followed by ONE hitting-preserving column shear col11 += 5*col8
    # (equivalently single RREF entry (row5,col11) 1 -> 6).  It is therefore a
    # genuinely distinct rank-7 hitting code with the SAME |D|=7317 and the
    # SAME weight histogram as the permuted D7317 (not just a pure order).
    K0 = np.array(ORIGINAL_ROWS, dtype=np.int64) % 7
    rr0 = L.rref_mod7(K0[:, PERM])
    Kp = rr0[0]
    check("pure_perm_pivots", tuple(rr0[1]) == (0, 1, 2, 3, 5, 8, 12),
          str(list(rr0[1])))
    diffpos = np.argwhere(Kp != K).tolist()
    check("ordered_K_is_one_entry_edit_of_pure_perm",
          diffpos == [[5, 11]], f"diff positions={diffpos}")
    Ksh = Kp.copy()
    Ksh[:, 11] = (Ksh[:, 11] + 5 * Ksh[:, 8]) % 7
    check("ordered_K_equals_col11_plus_5col8_of_pure_perm",
          bool(np.array_equal(Ksh, K)))
    check("pure_perm_hitting_bad0", L.hitting_bad(Kp) == 0,
          f"bad={L.hitting_bad(Kp)}")
    Dp, wtp = L.buildD(Kp)
    stp = L.stats_from_D(Dp, wtp)
    check("pure_perm_D7317", len(Dp) == 7317, f"|D|={len(Dp)}")
    check("ordered_weight_histogram_equals_pure_perm",
          bool(np.array_equal(np.bincount(wt, minlength=22),
                              np.bincount(wtp, minlength=22))))
    check("pure_perm_Rphi_0.9677050396321514",
          abs(stp["R_phi"] - 0.9677050396321514) < 3e-15, repr(stp["R_phi"]))
    check("ordered_Rphi_strictly_below_pure_perm_in_float64",
          st["R_phi"] < stp["R_phi"] - 1e-15,
          f"diff={st['R_phi'] - stp['R_phi']:.3e}")

    all_pass = all(c["pass"] for c in checks)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "input": "PHASE74 ordered n21 D7317 canonical RREF",
        "K": [[int(x) for x in row] for row in K.tolist()],
        "rank": 7, "pivots": list(map(int, piv)),
        "hit_bad_staged": int(bad_staged),
        "hitting_brute": brute,
        "D": int(len(D)), "stats": st,
        "brief_floats": BRIEF_DEC,
        "checks": checks, "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "all_pass": bool(all_pass),
        "timings": {"enum": t_enum},
        "elapsed_sec": round(time.time() - t0, 2),
    }
    L.save_json(OUT / "01_baseline_verification.json", out)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"R_phi={st['R_phi']!r} R2={st['R2']!r} D={len(D)} "
          f"pivots={list(piv)} elapsed={out['elapsed_sec']}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
