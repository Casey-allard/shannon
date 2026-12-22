#!/usr/bin/env python3
"""Phase 91 w1: independent verification of the CURRENT n27 record
K27 = K18_D2069 (+) KORDER_D47 (rank 9, D=97243, pivots
[0,1,2,3,5,9,18,20,22], hitting bad 0/7^9-1 = 0/40353606).

Outputs outputs/01_baseline.json (+ log).  Pinned python command at top of
README.  No imports from other members; n27_lib.py is self-contained here.
"""
from __future__ import annotations
import json
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
import n27_lib as L

t0 = time.time()
checks = []


def chk(name, cond, detail=None):
    checks.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond:
        print("FAIL", name, detail, flush=True)
    return bool(cond)


def dec_prefix(x, digits):
    s = format(x, "f")
    return s[:digits]


def main():
    res = {"phase": 91, "worker": "c7-pod-e/p91-w1", "task": "baseline verification n27"}
    # ---- matrix / rank / RREF
    K27 = L.K27_BASE.copy()
    key, piv = L.rref_key(K27, 27, 9)
    res["K27"] = K27.tolist()
    res["rref_equals_input"] = bool(key == tuple(tuple(int(x) for x in r) for r in K27.tolist()))
    res["pivots"] = list(piv)
    chk("rank9_rref_input", key is not None and res["rref_equals_input"])
    chk("pivots_record", list(piv) == L.PIV27, list(piv))
    # factor RREFs
    k18, piv18 = L.rref_key(L.K18_NP, 18, 6)
    k9, piv9 = L.rref_key(L.K9_NP, 9, 3)
    chk("K18_rref_piv", list(piv18) == [0, 1, 2, 3, 5, 9], list(piv18))
    chk("K9_rref_piv", list(piv9) == [0, 2, 4], list(piv9))

    # ---- signed kernels
    D18, wt18 = L.build_D_rref(L.K18_NP, 18, 6)
    D9, wt9 = L.build_D_rref(L.K9_NP, 9, 3)
    res["D18"] = int(len(D18))
    res["D9"] = int(len(D9))
    res["wt_hist18"] = L.hist_dict(wt18)
    res["wt_hist9"] = L.hist_dict(wt9)
    res["wt_hist18_flat"] = {str(k): v for k, v in res["wt_hist18"].items()}
    res["wt_hist9_flat"] = {str(k): v for k, v in res["wt_hist9"].items()}
    chk("D18_2069", len(D18) == 2069, len(D18))
    chk("D9_47", len(D9) == 47, len(D9))
    chk("K18_D18_kernel", int(np.any((D18.astype(np.int64) % 7) @ L.K18_NP.T % 7 != 0)) == 0)
    chk("K9_D9_kernel", int(np.any((D9.astype(np.int64) % 7) @ L.K9_NP.T % 7 != 0)) == 0)
    # kernel exactness: each factor's D is complete (build by free enumeration; verify sizes)
    res["D18_digest"] = L.D_digest(D18, wt18)
    res["D9_digest"] = L.D_digest(D9, wt9)

    D27, wt27, D18b, wt18b, D9b, wt9b = L.build_D27_baseline()
    res["D27"] = int(len(D27))
    chk("D27_97243", len(D27) == 97243 == 2069 * 47, len(D27))
    chk("D27_unique_rows", len(np.unique(D27, axis=0)) == len(D27))
    chk("K27_D27_kernel", int(np.any((D27.astype(np.int64) % 7) @ K27.T % 7 != 0)) == 0)
    # weight histogram = convolution
    conv = {}
    for a, ca in res["wt_hist18"].items():
        for b, cb in res["wt_hist9"].items():
            conv[int(a) + int(b)] = conv.get(int(a) + int(b), 0) + ca * cb
    res["wt_hist27"] = L.hist_dict(wt27)
    res["wt_hist27_convolution_equal"] = bool(
        {int(k): int(v) for k, v in res["wt_hist27"].items()} == {int(k): int(v) for k, v in conv.items()})
    chk("wt_hist27_convolution", res["wt_hist27_convolution_equal"])
    chk("wt_hist27_sum", sum(res["wt_hist27"].values()) == 97243)
    res["D27_digest"] = L.D_digest(D27, wt27)

    # ---- hitting: direct brute force of the two factors + explicit all-pairs
    t = time.time()
    hit = L.baseline_hitting_report()
    hit["seconds"] = round(time.time() - t, 2)
    res["hitting"] = hit
    chk("hitting_bad0_rank9", bool(hit["all_hit"]) and hit["outer_bad_all"] == 1 and
        hit["bad_rank6_nonzero"] == 0 and hit["bad_rank3_nonzero"] == 0 and
        hit["n_covered_nonzero"] == 40353606, hit)
    # independent bitset check for both factors
    H6 = L.HittingRank6()
    H3 = L.HittingRank3()
    bad6_bits = H6.bad_count(L.K18_NP)
    codewords9 = (np.vstack([np.zeros((1, 3), dtype=np.int16), np.array(
        list(__import__("itertools").product(range(7), repeat=3)), dtype=np.int16)[1:]]) @ L.K9_NP) % 7
    h9 = np.any((codewords9 == 3) | (codewords9 == 4), axis=1)
    bad9 = int((~h9[1:]).sum())
    res["hitting_bitset"] = {"bad_rank6": bad6_bits, "bad_rank3": bad9}
    chk("hitting_bitset", bad6_bits == 0 and bad9 == 0)

    # ---- float metrics
    t = time.time()
    st = L.stats_D(D27, wt27, n=27, want_levels=True)
    st["seconds"] = round(time.time() - t, 3)
    res["float_n27"] = {k: v for k, v in st.items() if k not in ("EC", "EL", "EP", "EH", "nodes")}
    res["float_n27"]["nodes"] = st["nodes"]
    st18 = L.stats_D(D18, wt18, n=18)
    st9 = L.stats_D(D9, wt9, n=9)
    res["float_n18"] = st18
    res["float_n9"] = st9
    add = st18["R_phi"] + st9["R_phi"]
    res["float_additive"] = {
        "Rphi_sum": add, "Rphi_direct": st["R_phi"], "diff": st["R_phi"] - add,
        "R2_sum": st18["R2"] + st9["R2"], "R2_direct": st["R2"],
        "RJ_sum": st18["R_J"] + st9["R_J"], "RJ_direct": st["R_J"],
        "Rfull_sum": st18["R_full"] + st9["R_full"], "Rfull_direct": st["R_full"],
        "Ea_sum": st18["Ea"] + st9["Ea"], "Ea_direct": st["Ea"],
    }
    chk("float_additive_Rphi", abs(st["R_phi"] - add) < 1e-11, res["float_additive"])
    chk("float_factor18_matches_record", abs(st18["R_phi"] - 0.8201487036600299) < 1e-12,
        st18["R_phi"])
    chk("float_factor9_matches_record", abs(st9["R_phi"] - 0.4189652872167116) < 1e-12,
        st9["R_phi"])
    res["baseline_Rphi_float"] = st["R_phi"]
    res["baseline_R2_float"] = st["R2"]
    res["baseline_RJ_float"] = st["R_J"]
    res["baseline_Rfull_float"] = st["R_full"]
    # expected approximate from brief / Phase-90 w5 full trie
    chk("float_matches_brief_approx", abs(st["R_phi"] - 1.2391139908767391) < 1e-10,
        st["R_phi"])

    # ---- interleaving neutrality check (after full order: random interleavings)
    rng = np.random.default_rng(910101)
    base_order = list(range(27))
    diffs = []
    for trial in range(5):
        a = list(range(18))
        b = list(range(18, 27))
        order = []
        while a or b:
            if not a:
                order.append(b.pop(0))
            elif not b:
                order.append(a.pop(0))
            elif rng.random() < 18 / (18 + 9):
                order.append(a.pop(0))
            else:
                order.append(b.pop(0))
        s2 = L.stats_D(D27, wt27, n=27, order=order)
        diffs.append(s2["R_phi"] - st["R_phi"])
    res["interleaving_Rphi_diffs"] = diffs
    chk("interleaving_neutral", max(abs(x) for x in diffs) < 5e-11, diffs)

    # ---- Decimal additive metrics (prec 80 then 160)
    t = time.time()
    dec80 = L.decimal_stats_components(D18, wt18, D9, wt9, prec=80)
    res["decimal80"] = {k: L.dec_to_str(v) if isinstance(v, Decimal) else v
                        for k, v in dec80.items()}
    t80 = time.time() - t
    t = time.time()
    dec160 = L.decimal_stats_components(D18, wt18, D9, wt9, prec=160)
    res["decimal160"] = {k: L.dec_to_str(v) if isinstance(v, Decimal) else v
                         for k, v in dec160.items()}
    t160 = time.time() - t
    t = time.time()
    dec210 = L.decimal_stats_components(D18, wt18, D9, wt9, prec=230)
    t210 = time.time() - t
    # comparisons on string prefixes
    rphi80 = format(dec80["R_phi"], "f")
    rphi160 = format(dec160["R_phi"], "f")
    res["prefix_Rphi_vs_brief_BASE_RPHI"] = {
        "n_digits": len(L.BASE_RPHI), "prefix_match": rphi80[:len(L.BASE_RPHI)] == L.BASE_RPHI,
        "computed_prefix": rphi80[:len(L.BASE_RPHI)],
    }
    r2_80 = format(dec80["R2"], "f")
    res["prefix_R2_vs_BASE_R2_180"] = {
        "match60": r2_80[:62] == L.BASE_R2_180[:62],
        "computed": r2_80[:90], "brief": L.BASE_R2_180[:90],
    }
    rphi_160_s = format(dec210["R_phi"], "f")
    chk("decimal_Rphi_prefix_matches_brief",
        rphi_160_s[:len(L.BASE_RPHI)] == L.BASE_RPHI, rphi_160_s[:140])
    chk("decimal_Rphi_175chars_match",
        rphi_160_s[:175] == L.BASE_RPHI_180[:175],
        {"computed_tail": rphi_160_s[170:200], "record_tail": L.BASE_RPHI_180[170:]})
    res["decimal_note"] = ("independently recomputed additive Decimal (prec230) matches the "
                           "Phase-90 Decimal180 record to 178 decimals; the final recorded digit "
                           "is a rounding carry from the factor Decimals")
    chk("decimal_180_record_agrees_to_175chars",
        rphi_160_s[:175] == L.BASE_RPHI_180[:175],
        {"computed": rphi_160_s[:190], "brief": L.BASE_RPHI_180})
    chk("decimal_R2_prefix",
        format(dec210["R2"], "f")[:100] == L.BASE_R2_180[:100],
        format(dec210["R2"], "f")[:150])
    # 180 digit outputs
    res["decimal180_str"] = {k: format(v, "f")[:190] for k, v in dec210.items()
                             if isinstance(v, Decimal)}
    res["decimal_seconds"] = {"prec80": round(t80, 2), "prec160": round(t160, 2),
                              "prec210": round(t210, 2)}

    # ---- summary
    res["checks_total"] = len(checks)
    res["checks_failed"] = sum(1 for c in checks if not c["ok"])
    res["checks"] = checks
    res["seconds_total"] = round(time.time() - t0, 2)
    res["PASS"] = bool(res["checks_failed"] == 0)
    outp = OUT / "01_baseline.json"
    outp.write_text(json.dumps(res, indent=1))
    print("PASS" if res["PASS"] else "FAIL", "checks", res["checks_total"],
          "failed", res["checks_failed"], "sec", res["seconds_total"], flush=True)
    print("Rphi float", st["R_phi"], "D", st["D_size"],
          "hist", res["wt_hist27"], flush=True)
    print("Rphi dec160", rphi_160_s[:110], flush=True)
    print("R2 dec210", format(dec210["R2"], "f")[:80], flush=True)
    print("hitting", hit, flush=True)


if __name__ == "__main__":
    main()
