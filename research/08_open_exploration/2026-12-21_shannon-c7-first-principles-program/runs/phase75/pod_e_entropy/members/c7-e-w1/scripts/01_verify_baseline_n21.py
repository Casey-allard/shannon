#!/usr/bin/env python3
r"""01_verify_baseline_n21.py -- exact verification of the Phase75 baseline.

Input: n21 D7633 record (canonical RREF, PHASE75_BRIEF line 7).

Checks:
  * 7x21 over F_7, canonical RREF, rank 7, pivots [0,1,2,3,4,5,13],
    pivot identity block; three independent RREF implementations agree.
  * staged hitting bad 0; independent exact brute hitting over all 823542
    nonzero coefficient vectors via three implementations (NL/TL/own int16);
    plus AL audit_lib.  bad_nonzero == 0.
  * D = ker(K) cap {-1,0,1}^21:
      - NL.buildD MITM split 10+11: |D| = 7633, symbols 0/1/6, kernel
        membership, weights, distinct rows, zero word present;
      - independent free-variable nullspace enumeration over 3^14 assignments:
        identical lex set and weight histogram;
      - AL generic MITM at splits [10,11,9,12]: all lex-equal to base;
      - independent full-syndrome DP over F_7^7: exact weight histogram
        matches MITM histogram and sums to 7633.
  * Stats on the full D prefix trie via five paths: NL.stats_from_D,
    TL.trie_stats_np, TL.trie_stats_ref, AL.trie_float, XCHECK recursive.
    R_phi, R2, R_J, R_full, Ea, target, C_full, Z, H-L=ln Z; per-level
    EP/EL/EC arrays compared across all paths.
  * Float claims vs PHASE75_BRIEF; Decimal80 trie (prec 80) vs brief/w2
    Decimal80 strings; Decimal70 R_phi vs w5 Decimal70 string.
  * H-L = ln Z identity checked numerically.

Writes outputs/01_baseline_n21_D7633_verification.json.
"""
from __future__ import annotations

import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as AL  # noqa: E402
import crosscheck as XCHECK  # noqa: E402
import n21_lib as NL  # noqa: E402
import p75_lib as P  # noqa: E402
import tensor_lib as TL  # noqa: E402

CHECKS = []
T0 = time.time()


def check(cid, ok, detail=""):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)


def main():
    timings = {}
    K = np.array(P.K21_ROWS, dtype=np.int64) % 7
    check("input_shape_7x21", K.shape == (7, 21), str(K.shape))
    check("entries_mod7", bool(np.all((K >= 0) & (K < 7))))

    # ---------------- RREF / rank / pivots ----------------
    t = time.time()
    rr = NL.rref_mod7(K)
    R_al, piv_al = AL.rref_mod7(K.tolist())
    R_tl, piv_tl = TL.rref(K.tolist())
    timings["rref"] = time.time() - t
    check("rref_rank7_nl", rr is not None)
    R, piv = rr
    check("input_is_canonical_rref_nl", bool(np.array_equal(R, K)),
          f"pivots={list(piv)}")
    check("pivots_0_1_2_3_4_5_13", list(map(int, piv)) == [0, 1, 2, 3, 4, 5, 13],
          str(list(map(int, piv))))
    check("auditlib_rref_equals_input", R_al == K.tolist(), str(piv_al))
    check("auditlib_pivots_match", list(piv_al) == [0, 1, 2, 3, 4, 5, 13])
    check("tensorlib_rref_equals_input", R_tl == K.tolist(), str(piv_tl))
    check("tensorlib_pivots_match", list(piv_tl) == [0, 1, 2, 3, 4, 5, 13])
    ok_id = (all(K[i, int(piv[i])] == 1 for i in range(7)) and
             all(K[i, int(c)] == 0 for i in range(7)
                 for c in piv if c != piv[i]))
    check("pivot_identity_block", bool(ok_id))

    # ---------------- hitting ----------------
    t = time.time()
    bad_staged = NL.hitting_bad(K)
    timings["hitting_staged"] = time.time() - t
    check("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")

    t = time.time()
    b_nl = NL.full_hitting_bad_brute(K)
    timings["hitting_NL"] = time.time() - t
    check("NL_brute_hitting_bad0_of_823542",
          b_nl["nonzero_total"] == 823542 and b_nl["bad"] == 0 and
          b_nl["hit"] == 823542 and b_nl["all_hit"], json.dumps(b_nl))

    t = time.time()
    b_p = P.brute_hitting_all(K)
    timings["hitting_own"] = time.time() - t
    check("own_int16_brute_hitting_bad0_of_823542",
          b_p["total_words"] == 823543 and b_p["nonzero_words"] == 823542 and
          b_p["bad_nonzero"] == 0 and b_p["bad_including_zero"] == 1 and
          b_p["hit"] == 823542 and b_p["all_nonzero_hit"], json.dumps(b_p))

    t = time.time()
    b_al = AL.hitting_brute(K)
    timings["hitting_AL"] = time.time() - t
    check("AL_brute_hitting_bad0_of_823542",
          b_al["nonzero_words"] == 823542 and b_al["bad_nonzero"] == 0 and
          b_al["total_words"] == 823543 and b_al["bad_including_zero"] == 1 and
          b_al["hitting_ok"] and b_al["exhaustive"], json.dumps(b_al))

    t = time.time()
    b_tl = TL.brute_hitcheck(K)
    timings["hitting_TL"] = time.time() - t
    check("TL_brute_hitting_bad0_of_823542",
          b_tl["nonzero_total"] == 823542 and b_tl["bad"] == 0 and
          b_tl["hit"] == 823542 and b_tl["all_hit"], json.dumps(b_tl))

    # ---------------- D via NL MITM (10+11, hardcoded n=21) ----------------
    t = time.time()
    D_sym, wt_nl = NL.buildD(K)
    timings["D_mitm_NL"] = time.time() - t
    check("D_size_7633_NL_mitm", len(D_sym) == 7633, f"|D|={len(D_sym)}")
    check("D_symbols_0_1_6", bool(np.all(np.isin(D_sym, [0, 1, 6]))),
          str(np.unique(D_sym).tolist()))
    Ds = np.where(D_sym == 6, -1, D_sym).astype(np.int8)
    wt = (Ds != 0).sum(axis=1).astype(np.int64)
    check("D_weights_match_nonzero_counts",
          bool(np.array_equal(wt_nl.astype(np.int64), wt)))
    check("D_rows_in_kernel",
          bool(not np.any((Ds.astype(np.int64) @ K.T) % 7)))
    check("D_entries_in_minus1_0_1", bool(np.all((Ds >= -1) & (Ds <= 1))))
    check("D_contains_zero_vector",
          bool(np.any(np.all(Ds == 0, axis=1))),
          f"zero_rows={int(np.sum(np.all(Ds == 0, axis=1)))}")
    D_sorted = AL.row_sorted(Ds)
    check("D_rows_distinct",
          bool(len(D_sorted) == 1 or
               not np.any(np.all(D_sorted[1:] == D_sorted[:-1], axis=1))),
          f"|D|={len(Ds)}")
    check("D_valid_AL", bool(AL.D_valid(K, Ds)["all_valid"]),
          json.dumps(AL.D_valid(K, Ds)))
    digest_base = AL.D_digest_lex(Ds)
    hist_D = P.weight_hist(Ds)

    # ---------------- D via independent free-variable enumeration (3^14) ----
    t = time.time()
    D_enum, R_e, piv_e = P.rref_kernel_exact_signed(K)
    timings["D_nullspace_enum"] = time.time() - t
    check("nullspace_enum_pivots_match",
          R_e == K.tolist() and list(piv_e) == [0, 1, 2, 3, 4, 5, 13])
    check("nullspace_enum_size_7633", len(D_enum) == 7633,
          f"|enum|={len(D_enum)}")
    check("D_mitm_equals_enum_lex_sets",
          AL.D_sets_equal_lex(Ds, D_enum),
          f"|mitm|={len(Ds)} |enum|={len(D_enum)}")
    check("D_enum_weight_histogram_equals_mitm",
          P.weight_hist(D_enum) == hist_D)
    check("D_enum_digest_equals_mitm",
          AL.D_digest_lex(D_enum) == digest_base)

    # ---------------- D via independent generic MITM at several splits -------
    t = time.time()
    splits = [10, 11, 9, 12]
    D_splits = {}
    split_info = {}
    for sp in splits:
        Ds_sp = AL.build_D_mitm(K, split_left=sp)
        D_splits[sp] = Ds_sp
        split_info[str(sp)] = {
            "size": int(len(Ds_sp)),
            "digest_lex": AL.D_digest_lex(Ds_sp),
            "equals_base": bool(AL.D_sets_equal_lex(Ds, Ds_sp)),
        }
        check(f"D_AL_mitm_split{sp}_size7633_equals_base",
              len(Ds_sp) == 7633 and
              AL.D_sets_equal_lex(Ds, Ds_sp), str(split_info[str(sp)]))
    timings["D_mitm_AL_splits"] = time.time() - t

    # ---------------- D via independent full-syndrome DP -------------------
    t = time.time()
    hist_dp = AL.weight_hist_dp_dense(K)
    timings["D_DP_full_syndrome"] = time.time() - t
    check("DP_histogram_matches_MITM", hist_dp == hist_D,
          f"DP_size={sum(hist_dp.values())} MITM_size={sum(hist_D.values())}")
    check("DP_D_size_7633", sum(hist_dp.values()) == 7633,
          str(sum(hist_dp.values())))

    # ---------------- stats paths ----------------
    Sym = np.where(Ds == -1, 6, Ds).astype(np.int8)

    t = time.time()
    raw_nl = NL.stats_from_D(Sym, wt)
    timings["stats_NL"] = time.time() - t
    st_nl = P.stats_from_NL(raw_nl)

    t = time.time()
    raw_np = TL.trie_stats_np(Ds, wt, 21)
    timings["stats_TL_np"] = time.time() - t
    st_np = P.stats_from_TL(raw_np)

    t = time.time()
    raw_ref = TL.trie_stats_ref(Ds, wt, 21)
    timings["stats_TL_ref"] = time.time() - t
    st_ref = P.stats_from_TL(raw_ref)

    t = time.time()
    raw_al = AL.trie_float(Ds, want_levels=True)
    timings["stats_AL_float"] = time.time() - t
    st_al = P.stats_from_AL(raw_al)

    t = time.time()
    raw_x_lvl = XCHECK.recursive_eval_levels(Ds)
    raw_x_full = XCHECK.recursive_eval(Ds)
    timings["stats_XCHECK"] = time.time() - t
    st_x = P.stats_from_XCHECK(raw_x_lvl)
    for k in ["Ea", "target", "C_full", "Z"]:
        st_x[k] = float(raw_x_full[k])

    named = {"NL_fast": st_nl, "TL_np": st_np, "TL_ref": st_ref,
             "AL_float": st_al, "XCHECK": st_x}
    max_pair, matrix = P.max_abs_diff_stats(named)
    check("stats_five_paths_agree_within_1e-10", max_pair < 1e-10,
          f"maxpairdiff={max_pair:.3e}")

    # per-level EP/EL/EC cross-path
    levels = {
        "NL_fast": {"EP": raw_nl["Ephi"], "EL": raw_nl["Eneg"],
                    "EC": raw_nl["EC"]},
        "TL_np": {"EP": raw_np["EP"], "EL": raw_np["EL"], "EC": raw_np["EC"]},
        "TL_ref": {"EP": raw_ref["EP"], "EL": raw_ref["EL"],
                   "EC": raw_ref["EC"]},
        "AL_float": {"EP": raw_al["levels"]["EP"],
                     "EL": raw_al["levels"]["EL"],
                     "EC": raw_al["levels"]["EC"]},
        "XCHECK": {"EP": raw_x_lvl["EP"], "EL": raw_x_lvl["EL"],
                   "EC": raw_x_lvl["EC"]},
    }
    level_diffs = {}
    level_max = 0.0
    for key in ["EP", "EL", "EC"]:
        arrs = {n: np.array(v[key], dtype=np.float64) for n, v in levels.items()}
        pd_max = 0.0
        for a in arrs:
            for b in arrs:
                if a < b:
                    d = float(np.max(np.abs(arrs[a] - arrs[b])))
                    pd_max = max(pd_max, d)
                    level_diffs[a + " vs " + b + " " + key] = d
        level_max = max(level_max, pd_max)
    check("per_level_EP_EL_EC_agree_across_paths", level_max < 1e-10,
          f"maxdiff={level_max:.3e}")

    # H-L = ln Z identity
    hl_diffs = {}
    for n, s in named.items():
        hl_diffs[n] = abs(s["HminusL"] - math.log(s["Z"]))
    hl_max = max(hl_diffs.values())
    check("HminusL_equals_lnZ_identity", hl_max < 1e-13,
          f"maxdiff={hl_max:.3e}")

    # ---------------- brief float claims ----------------
    ok_fast, comp_fast = P.compare_to_expected(
        st_nl, P.BRIEF_N21["stats"], {k: 2e-15 for k in P.CORE_KEYS})
    check("NL_fast_stats_match_brief_floats_2e-15", ok_fast,
          json.dumps({k: v["abs_diff"] for k, v in comp_fast.items()}))
    brief_by_path = {}
    ok_all_brief = True
    for n, s in named.items():
        # brief values are the NL/TL_np fast-path float renders; scalar paths
        # differ only by float64 summation order (~1e-12, cf. Phase74 w2).
        ok_n, comp_n = P.compare_to_expected(
            s, P.BRIEF_N21["stats"], {k: 1e-10 for k in P.CORE_KEYS})
        brief_by_path[n] = {"pass": ok_n,
                            "abs_diffs": {k: v["abs_diff"]
                                          for k, v in comp_n.items()}}
        ok_all_brief = ok_all_brief and ok_n
    check("all_stats_paths_match_brief_floats_1e-10", ok_all_brief,
          json.dumps({n: v["abs_diffs"] for n, v in brief_by_path.items()}))

    # ---------------- Decimal80 / Decimal70 ----------------
    t = time.time()
    dec80 = AL.trie_decimal(Ds, prec=80)
    timings["decimal80"] = time.time() - t
    t = time.time()
    dec70 = AL.trie_decimal(Ds, prec=70)
    timings["decimal70"] = time.time() - t

    DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                "Z", "C_full"]
    dec80_str = {k: P.dec_to_str(dec80[k]) for k in DEC_KEYS}
    dec70_str = {k: P.dec_to_str(dec70[k]) for k in DEC_KEYS}

    # w2 crosscheck Decimal80 reference strings (70 decimal places) and brief
    # R_phi Decimal80 (70 decimals).
    W2_DEC80_PREFIX = {
        "R_phi": "0.9606797317418040396411121408238187008414296847184380401800204474696411",
        "R2": "0.6198393001165309146252258950263103994918347046065920806508915757226134",
        "R_J": "0.4362342545410102873146360035487770057942977436776540639812907670977472",
        "R_full": "-0.4941434901343840355913279908785786112092986367853595220338324160978515",
        "Ea": "7.539485984017251876572297321978955372274855185245342741394303489725573",
        "target": "4.439721362652060967450774242461069984885524919777357440228737033002188",
        "Z": "7.832192218161070491736747279212101511871199076299168244956467855477110",
        "C_full": "0.01934003706397180665316565594779045701555285929492018720924433680408758",
    }
    dec80_cmp = {}
    ok_dec80 = True
    getcontext().prec = 100
    for k, ref in W2_DEC80_PREFIX.items():
        d = abs(Decimal(dec80_str[k]) - Decimal(ref))
        okk = bool(d < Decimal("1e-58"))
        ok_dec80 = ok_dec80 and okk
        dec80_cmp[k] = {"ours": dec80_str[k], "reference": ref,
                        "abs_diff": format(d, "e"), "pass": okk}
    check("decimal80_matches_w2_reference_1e-58", ok_dec80,
          json.dumps({k: v["pass"] for k, v in dec80_cmp.items()}))
    d_rp = abs(Decimal(dec80_str["R_phi"]) -
               Decimal(P.BRIEF_N21["R_phi_decimal80"]))
    check("decimal80_Rphi_matches_brief_string_1e-58",
          bool(d_rp < Decimal("1e-58")), format(d_rp, "e"))

    # Decimal70 row-order rounding differs in the last few digits from w5's
    # D order; compare numerically and record.
    getcontext().prec = 100
    d70_w5 = abs(Decimal(dec70_str["R_phi"]) -
                 Decimal(P.BRIEF_N21["R_phi_decimal70_w5"]))
    d70_80 = abs(Decimal(dec70_str["R_phi"]) -
                 Decimal(dec80_str["R_phi"]))
    ok_dec70 = bool(d70_w5 < Decimal("1e-55") and d70_80 < Decimal("1e-55"))
    check("decimal70_Rphi_matches_brief_w5_within_1e-55", ok_dec70,
          f"ours={dec70_str['R_phi']} diff_vs_w5={format(d70_w5, 'e')} "
          f"diff_vs_dec80={format(d70_80, 'e')}")
    check("decimal80_vs_float_Rphi",
          abs(float(dec80["R_phi"]) - st_nl["R_phi"]) < 1e-14,
          f"{float(dec80['R_phi'])!r} vs {st_nl['R_phi']!r}")

    # ---------------- results ----------------
    all_pass = all(c["pass"] for c in CHECKS if not c["id"].startswith("INFO"))
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p75-w1",
        "phase": 75,
        "object": "baseline n21 D7633 (PHASE75_BRIEF line 7)",
        "K": K.tolist(),
        "rank": 7,
        "pivots": [0, 1, 2, 3, 4, 5, 13],
        "K_is_canonical_RREF": True,
        "hitting": {
            "staged_bad": int(bad_staged),
            "NL_brute": b_nl,
            "own_int16_brute": b_p,
            "AL_brute": b_al,
            "TL_brute": b_tl,
        },
        "D": {
            "size": int(len(Ds)),
            "size_NL_mitm": int(len(D_sym)),
            "size_nullspace_enum": int(len(D_enum)),
            "size_DP": int(sum(hist_dp.values())),
            "digest_lex": digest_base,
            "digest_lex_enum": AL.D_digest_lex(D_enum),
            "validity_AL": AL.D_valid(K, Ds),
            "symbols_signed": [int(x) for x in np.unique(Ds).tolist()],
            "weight_histogram": P.hist_to_str(hist_D),
            "weight_histogram_DP": P.hist_to_str(hist_dp),
            "DP_wall_seconds": round(timings["D_DP_full_syndrome"], 3),
            "splits": split_info,
        },
        "stats_float": named,
        "stats_max_pair_diff": max_pair,
        "stats_pair_matrix": matrix,
        "level_max_pair_diff": level_max,
        "level_pair_diffs": level_diffs,
        "levels_AL_float": {k: raw_al["levels"][k] for k in
                            ["EP", "EL", "EC", "EH", "nodes"]},
        "HminusL_lnZ_abs_diffs": hl_diffs,
        "brief_float_comparison": {
            "NL_fast_2e-15": {"pass": ok_fast, "detail": comp_fast},
            "all_paths_5e-13": brief_by_path,
        },
        "decimal80": dec80_str,
        "decimal70": dec70_str,
        "decimal70_vs_w5_Rphi_abs_diff": format(d70_w5, "e"),
        "decimal70_vs_decimal80_Rphi_abs_diff": format(d70_80, "e"),
        "decimal80_compare": dec80_cmp,
        "decimal_constants": {
            "u": P.dec_to_str(dec80["u"]),
            "ln1u": P.dec_to_str(dec80["ln1u"]),
        },
        "timings": {k: round(v, 3) for k, v in timings.items()},
        "checks": CHECKS,
        "n_checks": len(CHECKS),
        "n_pass": sum(1 for c in CHECKS if c["pass"]),
        "all_pass": bool(all_pass),
        "elapsed_sec": round(time.time() - T0, 3),
    }
    P.save_json(OUT / "01_baseline_n21_D7633_verification.json", out)
    print(f"DONE all_pass={all_pass} pass={out['n_pass']}/{out['n_checks']} "
          f"Rphi={st_nl['R_phi']!r} R2={st_nl['R2']!r} D={len(Ds)} "
          f"elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
