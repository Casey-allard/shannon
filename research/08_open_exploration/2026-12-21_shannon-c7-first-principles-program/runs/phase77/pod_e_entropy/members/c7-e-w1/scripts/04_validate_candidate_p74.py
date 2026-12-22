#!/usr/bin/env python3
r"""04_validate_candidate_p74.py -- independent exact validation of an n21
rank-7 hitting candidate (or of the Phase74 ordered baseline record).

Checks:
  * 7x21 F7 matrix, RREF rank 7, records canonical pivots.
  * staged hitting bad == 0; full int16 brute hitting over all 823542 nonzero
    rowspace codewords: bad == 0 / 823542.
  * D via 10+11 MITM (buildD_fast) and independently via exact free-variable
    enumeration over 3^14 tuples: set equality + weight equality; D rows in
    kernel, symbols {0,1,6}, D distinct, |D| recorded.
  * stats via n21_lib.stats_from_D, tensor_lib.trie_stats_np and
    tensor_lib.trie_stats_ref agree within 1e-10.
  * Decimal80 sequential-trie recomputation (own_lib.trie_decimal from the
    audited Phase73 w3 scripts) for R_phi/R2/R_J/R_full exact strings.
  * comparisons vs Phase74 baseline record R_phi=.9677050396321487,
    R2=.6110491316828526, D=7317.
Usage:
  python -B -W error scripts/04_validate_candidate_p74.py \
      --candidate outputs/final_best_candidate.json \
      --out outputs/04_candidate_validation.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
W3_SCRIPTS = (MEMBER.parents[3] / "phase73" / "pod_e_entropy" / "members"
              / "c7-e-w3" / "scripts")
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
if str(W3_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(W3_SCRIPTS))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402
import p74_lib as M  # noqa: E402

BASE_RPHI = 0.9606797317418048
BASE_R2 = 0.6198393001165323
BASE_RJ = 0.43623425454101294
BASE_RFULL = -0.4941434901343822
BASE_D = 7633
BRIEF_RPHI_DEC = ("0.96067973174180403964111214082381870084142968471843804018002044747"
                  "0052")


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


def extract_K(obj):
    if isinstance(obj, list):
        return obj
    if "best" in obj and isinstance(obj["best"], dict):
        return extract_K(obj["best"])
    if "candidate" in obj:
        return extract_K(obj["candidate"])
    for key in ("K", "rows", "best_rows"):
        if key in obj:
            return obj[key]
    raise SystemExit("no K/rows/best found in candidate file")


def dec_str(x, digits=70):
    return format(x, "." + str(digits) + "g")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--out", default=str(OUT / "04_candidate_validation.json"))
    ap.add_argument("--skip-enum", action="store_true")
    ap.add_argument("--skip-decimal", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    if args.candidate:
        with open(args.candidate) as f:
            obj = json.load(f)
        K = extract_K(obj)
        label = args.candidate
    else:
        K = M.ORDERED_BASELINE.tolist()
        label = "ordered_baseline"
    K = np.array(K, dtype=np.int64) % 7
    checks = []
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    check("input_shape_7x21", K.shape == (7, 21), str(K.shape))
    rr = L.rref_mod7(K)
    check("rref_rank7", rr is not None)
    if rr is None:
        L.save_json(out_path, {"input": label, "checks": checks,
                               "all_pass": False})
        return 1
    R, piv = rr
    check("pivots_recorded", True, str(list(piv)))
    check("pivot_identity_block",
          all(R[i, int(piv[i])] == 1 for i in range(7)) and
          all(R[i, int(c)] == 0 for i in range(7) for c in piv
              if int(c) != int(piv[i])))
    bad_staged = L.hitting_bad(R)
    check("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")
    brute = L.full_hitting_bad_brute(R)
    check("brute_hitting_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542,
          json.dumps(brute))

    t = time.time()
    Dm, wtm = M.buildD_fast(R)
    t_mitm = time.time() - t
    check("D_rows_in_kernel",
          bool(not np.any((Dm.astype(np.int64) @ R.T) % 7)))
    check("D_symbols_0_1_6", bool(np.all(np.isin(Dm, [0, 1, 6]))),
          str(np.unique(Dm).tolist()))
    check("D_weights_match_count_nonzero",
          bool(np.array_equal(wtm.astype(np.int64),
                              (Dm != 0).sum(axis=1).astype(np.int64))))
    set_m = set(map(tuple, Dm.tolist()))
    check("D_rows_distinct", len(set_m) == len(Dm),
          f"|D|={len(Dm)}")
    t = time.time()
    st = L.stats_from_D(Dm, wtm)
    t_fast = time.time() - t
    Ds = np.where(Dm == 6, -1, Dm).astype(np.int8)
    t = time.time(); st_np = TL.trie_stats_np(Ds, wtm, 21); t_np = time.time() - t
    t = time.time(); st_ref = TL.trie_stats_ref(Ds, wtm, 21); t_ref = time.time() - t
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

    # independent D enumeration
    t_enum = None
    if not args.skip_enum:
        t = time.time()
        De = rref_kernel_enum(R)
        t_enum = time.time() - t
        set_e = set(map(tuple, De.tolist()))
        check("D_mitm_equals_enum_sets", set_m == set_e,
              f"|mitm|={len(set_m)} |enum|={len(set_e)} "
              f"symdiff={len(set_m ^ set_e)}")
        wte = (De != 0).sum(axis=1).astype(np.int8)
        wm = {tuple(d): int(w) for d, w in zip(Dm.tolist(), wtm.tolist())}
        we = {tuple(d): int(w) for d, w in zip(De.tolist(), wte.tolist())}
        check("D_weights_match_enum", wm == we)

    # Decimal80 exact recomputation
    dec = None
    if not args.skip_decimal:
        try:
            import own_lib as W3
            getcontext().prec = 80
            t = time.time()
            dres = W3.trie_decimal(Ds, order=None, prec=80)
            t_dec = time.time() - t
            dec = {k: dec_str(dres[k], 70) for k in
                   ("R_phi", "R2", "R_J", "R_full")}
            check("decimal80_Rphi_float_agrees",
                  abs(float(dres["R_phi"]) - st["R_phi"]) < 1e-13,
                  f"dec={dec['R_phi']} floatdiff="
                  f"{abs(float(dres['R_phi']) - st['R_phi']):.3e}")
            check("decimal80_R2_float_agrees",
                  abs(float(dres["R2"]) - st["R2"]) < 1e-13,
                  f"floatdiff={abs(float(dres['R2']) - st['R2']):.3e}")
            check("decimal80_RJ_float_agrees",
                  abs(float(dres["R_J"]) - st["R_J"]) < 1e-13)
            check("decimal80_Rfull_float_agrees",
                  abs(float(dres["R_full"]) - st["R_full"]) < 1e-13)
        except Exception as e:
            t_dec = None
            check("decimal80_available", False, repr(e))
    else:
        t_dec = None

    rphi = st["R_phi"]; r2 = st["R2"]
    delta_phi = rphi - BASE_RPHI
    delta_r2 = r2 - BASE_R2
    check("candidate_Rphi_le_baseline",
          rphi <= BASE_RPHI + 1e-13,
          f"Rphi={rphi!r} baseline={BASE_RPHI!r} delta={delta_phi:.6e}")
    improved = bool(rphi < BASE_RPHI - 1e-14)
    improved_strict = bool(rphi < BASE_RPHI)
    is_baseline = (abs(rphi - BASE_RPHI) < 1e-13 and
                   tuple(piv) == (0, 1, 2, 3, 4, 5, 13) and len(Dm) == BASE_D)
    out = {
        "input": label, "is_baseline_record": bool(is_baseline),
        "completed": time.strftime("%Y-%m-%d %H:%M:%S"),
        "checks": checks, "all_pass": all(c["pass"] for c in checks),
        "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "candidate": {
            "K": [[int(x) for x in row] for row in R.tolist()],
            "input_K_rref_equal": bool(np.array_equal(R, K)),
            "rank": 7, "pivots": [int(x) for x in piv],
            "hit_bad_staged": int(bad_staged), "hitting_brute": brute,
            "D": int(len(Dm)), "Z": st["Z"], "E_a": st["E_a"],
            "target": st["target"], "C_full": st["C_full"],
            "R_phi": rphi, "R2": r2, "R_J": st["R_J"],
            "R_full": st["R_full"],
            "R_phi_hex": float(rphi).hex(), "R2_hex": float(r2).hex(),
            "R_phi_decimal70": None if dec is None else dec["R_phi"],
            "R2_decimal70": None if dec is None else dec["R2"],
            "R_J_decimal70": None if dec is None else dec["R_J"],
            "R_full_decimal70": None if dec is None else dec["R_full"],
            "delta_R_phi_vs_baseline": delta_phi,
            "delta_R2_vs_baseline": delta_r2,
            "improves_R_phi_strictly": improved_strict,
            "improves_R_phi_beyond_1e-14": improved,
            "R_phi_le_zero": bool(rphi <= 0.0),
            "R2_le_zero": bool(r2 <= 0.0),
            "baseline_R_phi": BASE_RPHI, "baseline_R2": BASE_R2,
            "baseline_R_phi_decimal70": BRIEF_RPHI_DEC,
        },
        "timings": {"D_mitm": t_mitm, "stats_fast": t_fast,
                    "trie_np": t_np, "trie_ref": t_ref,
                    "D_enum": t_enum, "decimal80": t_dec},
        "elapsed_sec": round(time.time() - t0, 2),
    }
    L.save_json(out_path, out)
    print(f"DONE all_pass={out['all_pass']} pass={out['n_pass']}/"
          f"{out['n_checks']} R_phi={rphi!r} R2={r2!r} D={len(Dm)} "
          f"pivots={list(piv)} delta_Rphi={delta_phi:.3e}", flush=True)
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
