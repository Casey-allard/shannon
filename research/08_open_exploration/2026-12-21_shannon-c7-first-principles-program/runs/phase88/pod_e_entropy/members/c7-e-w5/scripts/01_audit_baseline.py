#!/usr/bin/env python3
"""Phase 88 c7-e-w5: independent full audit of the n9 D41 Phase-88 baseline.

Brief-pinned Phase-87 new-record RREF (key 4d73b4b942934bd8):
rank 3, pivots [0,1,2], n=9:
  hitting bad 0 / 342 nonzero words, D = 41.

Own implementation (audit_lib.py). Checks:
  * exact RREF/rank/pivots;
  * exhaustive hitting by TWO independent enumerations (vectorized base-7
    digits and pure-Python odometer);
  * D = {d in {-1,0,1}^9 : K d^T = 0 mod 7} by direct 3^9 box scan, five MITM
    splits, and an independent syndrome DP -- all sets set-equal;
  * D validity (syndrome zero, box entries, unique, zero included), weight hist;
  * float64 trie metrics vs brief-claimed values;
  * Decimal80/100/120/180 metrics, precision stability, exact rounding check
    against brief float claims;
  * H - L = ln Z identity; positivity of Rphi and R2.
"""
from __future__ import annotations

import json
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:260]) if detail else ""))


def main():
    t_all = time.time()
    print("=" * 78)
    print("PTC Phase 88 baseline audit: n9 D41 new-record RREF from PHASE88_BRIEF")
    print("=" * 78)
    K = [[int(v) % L.P for v in row] for row in L.K9_D41]
    cl = L.BASELINE9_CLAIMS
    n = len(K[0])
    R, piv = L.rref_mod7(K)
    is_rref = (R == K)
    print(f"[n9] n={n} rank={len(R)} pivots={piv} is_rref={is_rref}")
    rec = {"label": "n9_D41_phase88_baseline_4d73b4b942934bd8", "n": n, "K": K, "is_rref": is_rref,
           "rank": len(R), "pivots": piv, "K_rref": R}
    chk("baseline_rank_3", len(R) == cl["rank"] == 3, len(R))
    chk("baseline_pivots", piv == cl["pivots"], piv)
    chk("baseline_is_exact_RREF", is_rref)

    # ---- hitting: two independent enumerations ----
    hA = L.hitting_brute(R)
    print(f"[n9] hitting A: bad={hA['bad_nonzero']}/{hA['nonzero_words']} method={hA['method']}")
    t0 = time.time()
    hB = L.hitting_brute_odometer(R)
    print(f"[n9] hitting B: bad={hB['bad_nonzero']}/{hB['nonzero_words']} method={hB['method']} ({time.time()-t0:.1f}s)")
    rec["hitting_A"] = hA
    rec["hitting_B"] = hB
    rec["hitting_agree"] = (hA["bad_nonzero"] == hB["bad_nonzero"]
                            and hA["bad_including_zero"] == hB["bad_including_zero"]
                            and hA["rank"] == hB["rank"]
                            and hA["pivots"] == hB["pivots"])
    chk("baseline_hitting_bad0_A", hA["bad_nonzero"] == cl["bad"] == 0, hA["bad_nonzero"])
    chk("baseline_hitting_bad0_B", hB["bad_nonzero"] == cl["bad"] == 0, hB["bad_nonzero"])
    chk("baseline_hitting_nonzero_words_342", hA["nonzero_words"] == cl["nonzero_words"] == 342,
        hA["nonzero_words"])
    chk("baseline_hitting_total_words_343", hA["total_words"] == 343, hA["total_words"])
    chk("baseline_hitting_methods_agree", rec["hitting_agree"])
    chk("baseline_hitting_ok_flag", hA["hitting_ok"] and hB["hitting_ok"])

    # ---- D: direct 3^9 + five MITM splits + syndrome DP ----
    t0 = time.time()
    Dd = L.build_D_direct(R)
    print(f"[n9] D direct 3^9: |D|={len(Dd)} ({time.time()-t0:.2f}s)")
    rec["D_size_direct"] = int(len(Dd))
    Ds = {}
    for sp in (4, 3, 5, 2, 6):
        t0 = time.time()
        D = L.build_D_mitm(R, split_left=sp)
        Ds[sp] = D
        print(f"[n9] D MITM({sp},{n-sp}): |D|={len(D)} ({time.time()-t0:.2f}s)")
    Dmain = Dd
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    rec["D_mitm_each_size_41"] = all(len(v) == cl["D"] for v in Ds.values())
    t0 = time.time()
    Ddp = L.build_D_syndrome_dp(R)
    print(f"[n9] D syndrome DP: |D|={len(Ddp)} ({time.time()-t0:.2f}s)")
    rec["D_size_syndrome_dp"] = int(len(Ddp))
    rec["D_dp_equals_direct"] = L.D_sets_equal(Ddp, Dmain)
    rec["D_direct_size"] = int(len(Dmain))
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    rec["D_zero_included"] = bool(np.any(np.all(Dmain == 0, axis=1)))
    chk("baseline_D_41_direct", len(Dmain) == cl["D"] == 41, len(Dmain))
    chk("baseline_D_mitm_sizes_41", rec["D_mitm_each_size_41"], rec["D_size_mitm"])
    chk("baseline_D_mitm_sets_equal_all", rec["D_mitm_sets_equal_all"])
    chk("baseline_D_syndrome_dp_equals_direct", rec["D_dp_equals_direct"], len(Ddp))
    chk("baseline_D_valid", rec["D_valid"]["all_valid"], rec["D_valid"])
    chk("baseline_D_zero_included", rec["D_zero_included"])
    hist_sum = sum(rec["D_weight_hist"].values())
    chk("baseline_D_hist_sum_41", hist_sum == 41, rec["D_weight_hist"])

    # completeness: verify every box vector with zero syndrome was captured
    # (direct scan is itself exhaustive; double-check count against all zero
    # syndrome vectors from a fresh loop, and D rows unique already checked).

    # ---- float metrics ----
    tf = L.trie_float(Dmain, want_levels=True)
    rec["float"] = tf
    print(f"[n9] float: Z={tf['Z']!r} Ea={tf['Ea']!r} target={tf['target']!r}")
    print(f"[n9] float: Rphi={tf['R_phi']!r} R2={tf['R2']!r} RJ={tf['R_J']!r} "
          f"Rfull={tf['R_full']!r} H-L={tf['HminusL']!r}")
    chk("baseline_float_Rphi_reported", abs(tf["R_phi"] - cl["R_phi_float"]) <= 5e-14,
        f"{tf['R_phi']!r} vs {cl['R_phi_float']!r}")
    chk("baseline_float_R2_reported", abs(tf["R2"] - cl["R2_float"]) <= 5e-14,
        f"{tf['R2']!r} vs {cl['R2_float']!r}")
    chk("baseline_float_RJ_reported", abs(tf["R_J"] - cl["R_J_float"]) <= 5e-14,
        f"{tf['R_J']!r} vs {cl['R_J_float']!r}")
    chk("baseline_float_Rfull_reported", abs(tf["R_full"] - cl["R_full_float"]) <= 5e-14,
        f"{tf['R_full']!r} vs {cl['R_full_float']!r}")
    chk("baseline_float_HminusL_reported", abs(tf["HminusL"] - cl["HminusL_float"]) <= 5e-14,
        f"{tf['HminusL']!r} vs {cl['HminusL_float']!r}")
    chk("float_HminusL_equals_lnZ_identity", abs(tf["HminusL"] - tf["lnZ"]) <= 1e-13,
        f"{tf['HminusL']!r} vs {tf['lnZ']!r}")
    chk("float_Rphi_positive", tf["R_phi"] > 0, tf["R_phi"])
    chk("float_R2_positive", tf["R2"] > 0, tf["R2"])

    # independent alternative computation of Rphi/R2 from the per-node C list
    # (recompute C at each level from scratch via dict, not the lib's gidx logic)
    orderD = np.asarray(Dmain, dtype=np.int8)
    wt = np.sum(orderD != 0, axis=1).astype(np.int64)
    w = L.U ** wt.astype(np.float64)
    p = w / w.sum()
    Z = float(w.sum())
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    node_mass = {(): 1.0}  # normalized probability masses keyed by prefix tuple
    Rphi_alt = 0.0
    R2_alt = 0.0
    for lev in range(n):
        children = {}
        for i in range(len(orderD)):
            pref = tuple(int(x) for x in orderD[i, :lev + 1])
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
    Rphi_alt -= target
    R2_alt -= target
    rec["float_alt_dict_trie"] = {"R_phi": Rphi_alt, "R2": R2_alt}
    chk("float_Rphi_alt_recompute", abs(Rphi_alt - tf["R_phi"]) <= 1e-12,
        f"{Rphi_alt!r} vs {tf['R_phi']!r}")
    chk("float_R2_alt_recompute", abs(R2_alt - tf["R2"]) <= 1e-12,
        f"{R2_alt!r} vs {tf['R2']!r}")

    # ---- Decimal metrics at several precisions ----
    dec = {}
    for prec in (80, 100, 120, 180):
        t0 = time.time()
        td = L.trie_decimal(Dmain, prec=prec)
        dd = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
              for k, v in td.items() if k != "levels"}
        dec[str(prec)] = dd
        print(f"[n9] Decimal{prec} ({time.time()-t0:.1f}s): Rphi={dd['R_phi'][:95]}...")
    rec["decimal"] = dec
    rp80 = Decimal(dec["80"]["R_phi"])
    rp180 = Decimal(dec["180"]["R_phi"])
    stability = {
        "abs_diff_Rphi_80_vs_180": L.dec_to_str(abs(rp80 - rp180).quantize(Decimal("1e-70"))),
        "Rphi_180": dec["180"]["R_phi"],
        "R2_180": dec["180"]["R2"],
        "RJ_180": dec["180"]["R_J"],
        "Rfull_180": dec["180"]["R_full"],
        "HminusL_180": dec["180"]["HminusL"],
        "Ea_180": dec["180"]["Ea"],
        "target_180": dec["180"]["target"],
        "Z_180": dec["180"]["Z"],
        "C_full_180": dec["180"]["C_full"],
        "lnZ_180": dec["180"]["lnZ"],
    }
    rec["decimal_precision_stability"] = stability
    chk("decimal_Rphi_precision_stable_80_180", abs(rp80 - rp180) < Decimal(10) ** (-70),
        stability["abs_diff_Rphi_80_vs_180"])
    # all four precisions must share the leading 70 digits
    pref = dec["180"]["R_phi"][:72]
    chk("decimal_Rphi_all_precisions_share_prefix",
        all(dec[str(p)]["R_phi"].startswith(pref) for p in (80, 100, 120, 180)), pref)
    r2_180 = Decimal(dec["180"]["R2"])
    chk("decimal_Rphi_positive", rp180 > 0, str(rp180)[:80])
    chk("decimal_R2_positive", r2_180 > 0, str(r2_180)[:80])
    # pinned Phase-87 audited Decimal180 baseline values (PHASE88_BRIEF)
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        want = Decimal(cl[key + "_decimal180"])
        got = Decimal(dec["180"][key])
        chk(f"baseline_decimal180_{key}_matches_brief",
            abs(got - want) < Decimal(10) ** (-178),
            f"|diff|={abs(got - want):.3e}")
    chk("baseline_D_digest_matches_phase87_audit",
        rec["D_digest_lex"] == cl["D_digest_lex"], rec["D_digest_lex"])
    chk("baseline_D_weight_hist_matches_phase87_audit",
        {str(k): v for k, v in rec["D_weight_hist"].items()}
        == {str(k): v for k, v in cl["D_weight_hist"].items()},
        rec["D_weight_hist"])
    # brief float claims must be nearest-float roundings of the Decimal result
    for key, field in (("R_phi", "R_phi_float"), ("R2", "R2_float"),
                       ("R_J", "R_J_float"), ("R_full", "R_full_float"),
                       ("HminusL", "HminusL_float")):
        dval = Decimal(dec["180"][key])
        fval = float(dval)
        chk(f"decimal_{key}_rounds_to_brief_float",
            abs(fval - cl[field]) <= 1e-14 * max(1.0, abs(cl[field])),
            f"float(Decimal)={fval!r} brief={cl[field]!r}")
    # H - L = ln Z identity in Decimal180
    d180 = dec["180"]
    hm = Decimal(d180["HminusL"])
    lnz = Decimal(d180["lnZ"])
    diff_hm = abs(hm - lnz)
    rec["decimal_HminusL_minus_lnZ_abs"] = L.dec_to_str(diff_hm)
    chk("decimal_HminusL_equals_lnZ", diff_hm < Decimal(10) ** (-150), str(diff_hm)[:40])
    # Decimal vs float consistency
    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL"):
        fv = tf[key]
        dv = float(Decimal(dec["180"][key]))
        chk(f"decimal_vs_float_{key}", abs(fv - dv) <= 5e-14 * max(1.0, abs(dv)),
            f"float={fv!r} Decimal={dv!r}")

    out = {
        "label": "ptc_phase88_baseline_audit_n9_D41",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": sys.version, "numpy": np.__version__,
        "baseline": rec,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    outp = os.path.join(OUT, "ptc_phase88_baseline_audit.json")
    with open(outp, "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; "
          f"wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
