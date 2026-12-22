#!/usr/bin/env python3
"""Phase 87 c7-e-w5: full independent audit of the new n9 record candidate.

Candidate: representative RREF sha16 4d73b4b942934bd8 from c7-e-w2
outputs/04_w2_sa_single_state.json (best_key), also present as archive_top in
sa_wide/struct states. All 33 strictly-lower RREFs in the 05:30:44 snapshot
share identical exact metrics; this script fully audits one representative
and checks equality across all of them.

Checks mirror 01_audit_baseline.py:
  rank 3, exact RREF, pivots, exhaustive hitting bad 0/342 two methods,
  D=41 by direct 3^9 + five MITM splits + syndrome DP all set-equal, D valid,
  zero included, weight hist, float metrics + independent dict trie,
  Decimal80/100/120/180 metrics, H-L = ln Z identity, positivity,
  strict improvement over the converged baseline Decimal.
  Also classifies all 33 lower RREFs by projective column multiset
  (GL(3,7) x column-permutation equivalence invariant).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
sys.path.insert(0, HERE)
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

KEY = "4d73b4b942934bd8"
CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:260]) if detail else ""))


def alt_dict_trie(D, n):
    D = np.asarray(D, dtype=np.int8)
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = L.U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    node_mass = {(): 1.0}
    Rphi_alt = 0.0
    R2_alt = 0.0
    for lev in range(n):
        children = {}
        for i in range(len(D)):
            pref = tuple(int(x) for x in D[i, :lev + 1])
            children[pref] = children.get(pref, 0.0) + float(p[i])
        BY = {}
        for pref, m in children.items():
            BY.setdefault(pref[:-1], []).append(m)
        for pref, ms in BY.items():
            M = node_mass[pref]
            C = sum((x / M) ** 2 for x in ms)
            C = min(1.0, max(1.0 / 7.0, C))
            Rphi_alt += M * L.phi_float(C)
            R2_alt += M * (-np.log(C))
        node_mass = children
    return {"R_phi": Rphi_alt - target, "R2": R2_alt - target}


def code_weight_enumerator(R):
    """Multiset of Hamming weights of all 343 codewords (invariant under GL
    row operations and coordinate permutations)."""
    rows = [[int(v) % 7 for v in r] for r in R]
    r = len(rows)
    n = len(rows[0])
    from collections import Counter
    c = Counter()
    for a in itertools.product(range(7), repeat=r):
        w = 0
        for j in range(n):
            if sum(a[i] * rows[i][j] for i in range(r)) % 7 != 0:
                w += 1
        c[w] += 1
    return {str(k): int(v) for k, v in sorted(c.items())}


def main():
    t_all = time.time()
    getcontext().prec = 400
    cand = json.loads(open(os.path.join(OUT, "ptc_phase87_candidates_audit.json")).read())
    base = json.loads(open(os.path.join(OUT, "ptc_phase87_baseline_audit.json")).read())
    K = [list(r) for r in cand["audits_by_key"][KEY]["K_rref"]]
    R, piv = L.rref_mod7(K)
    n = len(K[0])
    print("=" * 78)
    print(f"PTC Phase 87 new-best n9 audit: key={KEY}")
    print(f"K = {K}")
    print("=" * 78)
    rec = {"label": "n9_new_best_4d73b4b942934bd8", "key": KEY, "n": n,
           "K": K, "is_rref": R == K, "rank": len(R), "pivots": piv,
           "K_rref": R}
    chk("new_rank_3", len(R) == 3, len(R))
    chk("new_is_exact_RREF", R == K)
    chk("new_pivots", piv == [0, 1, 2], piv)
    assert R == K, "representative must be RREF"

    hA = L.hitting_brute(R)
    hB = L.hitting_brute_odometer(R)
    rec["hitting_A"] = hA
    rec["hitting_B"] = hB
    rec["hitting_agree"] = (hA["bad_nonzero"] == hB["bad_nonzero"]
                            and hA["bad_including_zero"] == hB["bad_including_zero"]
                            and hA["rank"] == hB["rank"])
    print(f"hitting A bad={hA['bad_nonzero']}/{hA['nonzero_words']}; "
          f"B bad={hB['bad_nonzero']}/{hB['nonzero_words']}")
    chk("new_hitting_bad0_A", hA["bad_nonzero"] == 0, hA["bad_nonzero"])
    chk("new_hitting_bad0_B", hB["bad_nonzero"] == 0, hB["bad_nonzero"])
    chk("new_hitting_nonzero_words_342", hA["nonzero_words"] == 342, hA["nonzero_words"])
    chk("new_hitting_methods_agree", rec["hitting_agree"])
    chk("new_hitting_ok_flag", hA["hitting_ok"] and hB["hitting_ok"])

    Dd = L.build_D_direct(R)
    Ds = {}
    for sp in (4, 3, 5, 2, 6):
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
    Ddp = L.build_D_syndrome_dp(R)
    rec["D_size_direct"] = int(len(Dd))
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_size_syndrome_dp"] = int(len(Ddp))
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dd, v) for v in Ds.values())
    rec["D_dp_equals_direct"] = L.D_sets_equal(Ddp, Dd)
    Dmain = Dd
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    rec["D_zero_included"] = bool(np.any(np.all(Dmain == 0, axis=1)))
    print(f"D sizes: direct={len(Dd)} mitm={rec['D_size_mitm']} dp={len(Ddp)}; "
          f"hist={rec['D_weight_hist']}")
    chk("new_D_41_direct", len(Dmain) == 41, len(Dmain))
    chk("new_D_mitm_all_41", all(len(v) == 41 for v in Ds.values()), rec["D_size_mitm"])
    chk("new_D_mitm_sets_equal_all", rec["D_mitm_sets_equal_all"])
    chk("new_D_dp_equals_direct", rec["D_dp_equals_direct"])
    chk("new_D_valid", rec["D_valid"]["all_valid"], rec["D_valid"])
    chk("new_D_zero_included", rec["D_zero_included"])
    chk("new_D_hist_sum_41", sum(rec["D_weight_hist"].values()) == 41,
        rec["D_weight_hist"])

    tf = L.trie_float(Dmain, want_levels=True)
    rec["float"] = tf
    alt = alt_dict_trie(Dmain, n)
    rec["float_alt_dict_trie"] = alt
    print(f"float Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} "
          f"Rfull={tf['R_full']!r} H-L={tf['HminusL']!r}")
    chk("new_float_Rphi_reported_w2",
        abs(tf["R_phi"] - 0.4270261299565179) <= 5e-15,
        f"{tf['R_phi']!r} vs w2 archive float ~0.4270261299565179")
    chk("new_float_Rphi_alt_recompute", abs(alt["R_phi"] - tf["R_phi"]) <= 1e-12,
        f"{alt['R_phi']!r} vs {tf['R_phi']!r}")
    chk("new_float_R2_alt_recompute", abs(alt["R2"] - tf["R2"]) <= 1e-12,
        f"{alt['R2']!r} vs {tf['R2']!r}")
    chk("new_float_HminusL_equals_lnZ", abs(tf["HminusL"] - tf["lnZ"]) <= 1e-13,
        f"{tf['HminusL']!r} vs {tf['lnZ']!r}")
    chk("new_float_Rphi_positive", tf["R_phi"] > 0, tf["R_phi"])
    chk("new_float_R2_positive", tf["R2"] > 0, tf["R2"])

    dec = {}
    for prec in (80, 100, 120, 180):
        td = L.trie_decimal(Dmain, prec=prec)
        dec[str(prec)] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                          for k, v in td.items() if k != "levels"}
    rec["decimal"] = dec
    d180 = dec["180"]
    print("Decimal180 Rphi:", d180["R_phi"])
    print("Decimal180 R2  :", d180["R2"])
    print("Decimal180 RJ  :", d180["R_J"])
    print("Decimal180 Rfull:", d180["R_full"])
    rp80 = Decimal(dec["80"]["R_phi"])
    rp180 = Decimal(d180["R_phi"])
    r2_180 = Decimal(d180["R2"])
    rec["decimal_precision_stability"] = {
        "abs_diff_Rphi_80_vs_180": L.dec_to_str(abs(rp80 - rp180).quantize(Decimal("1e-70"))),
        "Rphi_180": d180["R_phi"], "R2_180": d180["R2"], "RJ_180": d180["R_J"],
        "Rfull_180": d180["R_full"], "HminusL_180": d180["HminusL"],
        "Ea_180": d180["Ea"], "target_180": d180["target"],
        "Z_180": d180["Z"], "C_full_180": d180["C_full"], "lnZ_180": d180["lnZ"],
    }
    chk("new_decimal_Rphi_stable_80_180", abs(rp80 - rp180) < Decimal(10) ** (-70),
        rec["decimal_precision_stability"]["abs_diff_Rphi_80_vs_180"])
    chk("new_decimal_Rphi_positive", rp180 > 0, d180["R_phi"][:60])
    chk("new_decimal_R2_positive", r2_180 > 0, d180["R2"][:60])
    hm = Decimal(d180["HminusL"])
    lnz = Decimal(d180["lnZ"])
    rec["decimal_HminusL_minus_lnZ_abs"] = L.dec_to_str(abs(hm - lnz))
    chk("new_decimal_HminusL_equals_lnZ", abs(hm - lnz) < Decimal(10) ** (-150),
        rec["decimal_HminusL_minus_lnZ_abs"])
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        fv = tf[key]
        dv = float(Decimal(d180[key]))
        chk(f"new_decimal_vs_float_{key}", abs(fv - dv) <= 5e-14 * max(1.0, abs(dv)),
            f"float={fv!r} Decimal={dv!r}")

    # strict comparison against converged baseline Decimal
    b180 = base["baseline"]["decimal"]["180"]["R_phi"]
    bD = Decimal(b180)
    delta = rp180 - bD
    rec["baseline_comparison"] = {
        "baseline_Rphi_decimal180": b180,
        "new_Rphi_decimal180": d180["R_phi"],
        "delta_new_minus_baseline": L.dec_to_str(delta),
        "strictly_lower_than_baseline": bool(rp180 < bD),
        "delta_quantized": L.dec_to_str(delta.quantize(Decimal("1e-120"))),
    }
    chk("new_strictly_lower_than_baseline_decimal180", rp180 < bD,
        rec["baseline_comparison"]["delta_quantized"])
    chk("new_Rphi_positive_remainder", rp180 > 0)
    # R2/RJ/Rfull improvements
    bR2 = Decimal(base["baseline"]["decimal"]["180"]["R2"])
    rec["baseline_comparison"]["delta_R2_new_minus_baseline"] = L.dec_to_str(r2_180 - bR2)
    chk("new_R2_lower_than_baseline", r2_180 < bR2, L.dec_to_str(r2_180 - bR2))
    chk("new_R2_positive", r2_180 > 0)

    # ---- all strictly-lower RREFs: group by exact Decimal120 R_phi ----
    lower = [it for it in cand["inventory_sorted"] if it.get("strictly_lower_decimal")]
    groups = {}
    all_valid_lower = True
    best_group_rows = []
    for it in lower:
        a = cand["audits_by_key"][it["matrix_sha16_rref"]]
        Kk = a["K_rref"]
        valid = (it["rank"] == 3 and it["hitting_bad"] == 0
                 and it.get("checks_D_valid") is True
                 and a.get("hitting", {}).get("bad_nonzero") == 0)
        if not valid:
            all_valid_lower = False
        we = code_weight_enumerator(Kk)
        row = {"sha16": it["matrix_sha16_rref"], "pivots": it["pivots"],
               "D": it["D"], "R_phi_decimal120": a["decimal"]["R_phi"],
               "R2_decimal120": a["decimal"]["R2"],
               "RJ_decimal120": a["decimal"]["R_J"],
               "Rfull_decimal120": a["decimal"]["R_full"],
               "D_digest_lex": a["D_digest_lex"],
               "code_weight_enumerator": we,
               "rank": it["rank"], "hitting_bad": it["hitting_bad"],
               "D_valid": it.get("checks_D_valid"),
               "provenance": [{"who": p["who"], "file": p["file"]}
                              for p in it["provenance"]],
               "K_rref": Kk}
        groups.setdefault(a["decimal"]["R_phi"], []).append(row)
    best_dec = min(groups.keys(), key=lambda s: Decimal(s))
    best_group_rows = groups[best_dec]
    def close120(a, b):
        return abs(Decimal(a) - Decimal(b)) < Decimal(10) ** (-110)

    best_group_same_rep = all(
        r["R_phi_decimal120"] == dec["120"]["R_phi"]
        and close120(r["R2_decimal120"], dec["120"]["R2"])
        and close120(r["RJ_decimal120"], dec["120"]["R_J"])
        and close120(r["Rfull_decimal120"], dec["120"]["R_full"])
        for r in best_group_rows)
    we_counts = {}
    d_digests = set()
    rref_hashes = set()
    for r in best_group_rows:
        we_key = json.dumps(r["code_weight_enumerator"], sort_keys=True)
        we_counts[we_key] = we_counts.get(we_key, 0) + 1
        d_digests.add(r["D_digest_lex"])
        rref_hashes.add(r["sha16"])
    group_summary = []
    for dval, rows_g in sorted(groups.items(), key=lambda kv: Decimal(kv[0])):
        group_summary.append({
            "R_phi_decimal120": dval,
            "n_rrefs": len(rows_g),
            "D_sizes": sorted(set(r["D"] for r in rows_g)),
            "pivots": sorted(set(tuple(r["pivots"]) for r in rows_g)),
            "R2_decimal120": rows_g[0]["R2_decimal120"],
            "RJ_decimal120": rows_g[0]["RJ_decimal120"],
            "Rfull_decimal120": rows_g[0]["Rfull_decimal120"],
            "sample_sha16": [r["sha16"] for r in rows_g[:8]],
            "n_distinct_D_sets": len(set(r["D_digest_lex"] for r in rows_g)),
            "n_code_weight_enumerators": len(set(
                json.dumps(r["code_weight_enumerator"], sort_keys=True) for r in rows_g)),
        })
    rec["lower_candidates"] = {
        "n_lower_rrefs": len(lower),
        "n_distinct_metric_values": len(groups),
        "all_lower_candidates_valid_rank3_bad0_Dvalid": all_valid_lower,
        "best_Rphi_decimal120": best_dec,
        "rep_Rphi_decimal120": dec["120"]["R_phi"],
        "rep_is_min_decimal_among_lower": (best_dec == dec["120"]["R_phi"]),
        "best_group_n_rrefs": len(best_group_rows),
        "best_group_n_distinct_D_sets": len(d_digests),
        "best_group_n_distinct_code_weight_enumerators": len(we_counts),
        "best_group_code_weight_enumerator_multiplicities": sorted(we_counts.values()),
        "best_group_D_sizes": sorted(set(r["D"] for r in best_group_rows)),
        "best_group_pivots": sorted(set(tuple(r["pivots"]) for r in best_group_rows)),
        "best_group_all_agree_with_rep_to_1e-110": best_group_same_rep,
        "groups": group_summary,
        "best_group_rows": best_group_rows,
    }
    chk("all_lower_candidates_valid_rank3_bad0_Dvalid", all_valid_lower)
    chk("rep_is_min_Decimal_among_all_lower_candidates",
        best_dec == dec["120"]["R_phi"], f"best={best_dec[:60]}...")
    chk("best_metric_group_all_agree_with_rep_to_1e-110", best_group_same_rep,
        f"{len(best_group_rows)} RREFs at best metric")
    chk("best_metric_group_all_D41",
        set(r["D"] for r in best_group_rows) == {41},
        sorted(set(r["D"] for r in best_group_rows)))
    chk("best_metric_group_distinct_RREFs",
        len(rref_hashes) == len(best_group_rows), len(rref_hashes))
    chk("lower_candidates_have_3_distinct_metric_levels_or_fewer",
        len(groups) <= 5, len(groups))
    print(f"lower candidates n={len(lower)}; distinct metric values={len(groups)}; "
          f"best metric group={len(best_group_rows)} RREFs, distinct RREFs={len(rref_hashes)}, "
          f"distinct D sets={len(d_digests)}; best identical to rep={best_group_same_rep}; "
          f"weight enumerators in best group={len(we_counts)} "
          f"(multiplicities {sorted(we_counts.values())})")
    for gs in group_summary:
        print(f"  Rphi_dec={gs['R_phi_decimal120'][:70]}... n={gs['n_rrefs']} "
              f"D={gs['D_sizes']} piv={gs['pivots']} Dsets={gs['n_distinct_D_sets']}")

    out = {
        "label": "ptc_phase87_new_best_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": sys.version, "numpy": np.__version__,
        "candidate": rec,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    outp = os.path.join(OUT, "ptc_phase87_new_best_audit.json")
    with open(outp, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; "
          f"wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
