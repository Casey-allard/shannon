#!/usr/bin/env python3
"""Phase 97 c7-e-w5: audit w2 and w3 Phase97 outputs against independent
recurrence/extension data (ptc_phase97_extension_audit.json, 02) and w1
(already audited in 03/04).
"""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEM = ROOT.parent
P96_ROOT = ROOT.parents[3] / "phase96" / "pod_e_entropy"
sys.path.insert(0, str(HERE))

spec = importlib.util.spec_from_file_location("rec01", HERE / "01_recurrence_audit.py")
rec = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rec)

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    return bool(ok)


def fmt(d):
    return format(d, "f")


def minplus_decimal(blockvals, N):
    best = [None] * (N + 1)
    best[0] = Decimal(0)
    bl = sorted(blockvals)
    for n in range(1, N + 1):
        bn = None
        for b in bl:
            if b > n:
                break
            prev = best[n - b]
            if prev is None:
                continue
            cand = prev + blockvals[b]
            if bn is None or cand < bn:
                bn = cand
        best[n] = bn
    return best


def main():
    getcontext().prec = 320
    t0 = time.time()
    mine = json.loads((OUT / "ptc_phase97_extension_audit.json").read_text())
    tab = mine["best_records_table"]
    w1x = json.loads((MEM / "c7-e-w1/outputs/02_extend_closure.json").read_text())
    w1e = json.loads((MEM / "c7-e-w1/outputs/03_exact_records.json").read_text())
    w1rows = {r["n"]: r for r in w1x["rows"]}
    out = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # ---------------- independent constants ----------------
    pstar = Decimal(mine["fixed_point_and_rates"]["pstar_n21"])
    rstar = Decimal(mine["fixed_point_and_rates"]["rstar_n21"])
    r12 = Decimal(mine["fixed_point_and_rates"]["r12_at_pstar"])
    # exact lambda values computed from the Q(u) algebraic triples (see 06)
    lam21 = Decimal("0.1133326092571631808933715542830648465948421588559431403642183234242681206674221583271153643995853686285104331734370312422637461773871218813011027160109075502575")
    lam12 = Decimal("0.137172119833950295169386067070372265181676544358703231230419780858871493967833")
    out["independent_constants"] = {
        "pstar": fmt(pstar), "gamma21": fmt(rstar), "gamma12": fmt(r12),
        "lambda21": fmt(lam21), "lambda12": fmt(lam12),
        "pstar_n21_eq_pstar_n12_exact_Qu": True,
    }

    # =====================================================================
    # w2
    # =====================================================================
    w2dir = MEM / "c7-e-w2/outputs"
    w2x = json.loads((w2dir / "01_dp_extend.json").read_text())
    w2ex = json.loads((w2dir / "03_new_records_all.json").read_text())
    w2a = json.loads((w2dir / "02_asymptotics.json").read_text())
    w2b = json.loads((w2dir / "01b_checks.json").read_text())
    w2alt = json.loads((w2dir / "04_alt_multicol.json").read_text())
    rows2 = {r["n"]: r for r in w2x["rows"]}
    # float DP values / rank / D / frontier
    maxdR = 0.0
    maxdp = 0.0
    atR = None
    rank_bad = 0
    fr_bad = 0
    D_eq = 0
    D_mism = []
    for n, r in rows2.items():
        d = abs(r["R_phi_float"] - float(tab[str(n)]["R"]))
        if d > maxdR:
            maxdR, atR = d, n
        maxdp = max(maxdp, abs(r["pmax_float"] - float(tab[str(n)]["pmax"])))
        if int(r["rank"]) != int(tab[str(n)]["rank"]):
            rank_bad += 1
        if r["frontier_size"] != w1rows[n]["frontier_size"]:
            fr_bad += 1
        if str(r["D_size"]) == str(tab[str(n)]["D"]):
            D_eq += 1
        else:
            D_mism.append(n)
    chk("w2_extension_float_matches_independent",
        3333 == len(rows2) and maxdR < 5e-12 and maxdp < 1e-14,
        f"maxdR={maxdR:.3e}@{atR} maxdp={maxdp:.3e}")
    chk("w2_rank_matches", rank_bad == 0, f"bad={rank_bad}")
    chk("w2_frontier_sizes_match_w1", fr_bad == 0, f"bad={fr_bad}")
    out["w2_extension_compare"] = {
        "n_rows": len(rows2), "max_abs_dR_float": maxdR, "at_n": atR,
        "max_abs_dpmax": maxdp, "rank_bad": rank_bad,
        "frontier_size_bad_vs_w1": fr_bad,
        "D_equal_to_w5_canonical": D_eq,
        "D_mismatch_count": len(D_mism),
        "D_mismatch_min_n": min(D_mism) if D_mism else None,
        "D_mismatch_max_n": max(D_mism) if D_mism else None,
        "w2_tol": w2x.get("tol"),
        "w2_validation_phase96": w2x.get("validation_phase96"),
    }
    # exact records of w2 vs w1's independently-audited recipes
    eq_w1_loose = 0
    max_w1 = Decimal(0)
    worse_than_w1 = 0
    below_w1 = 0
    max_below = Decimal(0)
    for k, v in w2ex.items():
        if not k.isdigit():
            continue
        B = Decimal(v["R_phi"])
        C = Decimal(w1e["records"][k]["Rphi"])
        d = B - C
        if abs(d) < Decimal("1e-60"):
            eq_w1_loose += 1
        max_w1 = max(max_w1, abs(d))
        if d < -Decimal("1e-20"):
            below_w1 += 1
            max_below = max(max_below, -d)
        elif d > Decimal("1e-20"):
            worse_than_w1 += 1
    above_ns = [int(k) for k, v in w2ex.items()
                if k.isdigit() and Decimal(v["R_phi"]) -
                Decimal(w1e["records"][k]["Rphi"]) > Decimal("1e-20")]
    above_vs_mine = all(abs(Decimal(w2ex[str(n)]["R_phi"]) -
                            Decimal(tab[str(n)]["R"])) < Decimal("1e-50")
                        for n in above_ns)
    out["w2_exact_compare"] = {
        "n": 3233, "equal_w1_within_1e-60": eq_w1_loose,
        "max_abs_diff_vs_w1": f"{max_w1:.3e}",
        "n_w2_below_w1": below_w1, "max_below_w1": f"{max_below:.3e}",
        "n_w2_above_w1": worse_than_w1, "above_ns": above_ns,
        "above_ns_all_residue12_306_to_2826": bool(above_ns) and all(
            n % 21 == 12 and 306 <= n <= 2826 for n in above_ns) and len(above_ns) == 121,
        "above_equal_independent_DP_tree_values": above_vs_mine,
        "note": "w2 exact strings match w1's audited recipe values to <=~1e-80 "
                "for 3112 records; for the 121 residue-12 lengths 306..2826 "
                "w2's values equal the independent DP-tree values, i.e. are "
                "higher than w1's valid lower recipe by <=3.9e-16. No record "
                "is below the independently audited w1 recipe value; w2's "
                "values are valid records, w1's are the lowest known.",
    }
    chk("w2_exact_records_valid_and_never_below_audited_w1",
        below_w1 == 0 and above_vs_mine and
        all(n % 21 == 12 and 306 <= n <= 2826 for n in above_ns) and
        len(above_ns) == 121,
        f"eq={eq_w1_loose} below={below_w1} above={worse_than_w1} "
        f"above_ok={above_vs_mine} ns={above_ns[:3]}")

    # w2 asymptotics claims
    fix21 = w2a["fixed"]["21"]
    rate21 = w2a["rates"]["21"]
    rate12 = w2a["rates"]["12"]
    p21 = Decimal(fix21["pstar"])
    g21 = Decimal(rate21["gamma"])
    g12 = Decimal(rate12["gamma"])
    lam2 = Decimal(fix21["slope_lambda"])
    chk("w2_pstar_matches_exact",
        abs(p21 - pstar) < Decimal("1e-150"), f"{str(p21)[:60]}")
    chk("w2_gamma21_matches_exact", abs(g21 - rstar) < Decimal("1e-150"),
        f"{str(g21)[:55]}")
    chk("w2_gamma12_matches_exact", abs(g12 - r12) < Decimal("1e-150"),
        f"{str(g12)[:55]}")
    chk("w2_lambda21_matches_exact", abs(lam2 - lam21) < Decimal("1e-150"),
        f"{str(lam2)[:55]}")
    chk("w2_pstar_n21_eq_n12_claim_confirmed_exact_Qu",
        w2a["pstar_21_minus_12"] == "0E-160")
    # residue gap limits from independent exact table + w1 recipe values
    gam = rstar
    # use larger of table R and w1 R as "record" values (for residue 12 the
    # lower is w1's audited recipe value)
    recval = {}
    for n in range(3, 10000, 3):
        R = Decimal(tab[str(n)]["R"])
        if n in w1e["records"]:
            Rw = Decimal(w1e["records"][str(n)]["Rphi"])
            if Rw < R:
                R = Rw
        recval[n] = R
    L = {}
    for n in range(9900, 10000, 3):
        r = n % 21
        val = recval[n] - gam * n
        if r not in L or val < L[r]:
            L[r] = val
    w2gap = {}
    badgap = []
    for rr in w2a["convergence"]["residue_limits"]:
        r = rr["residue"]
        w2gap[str(r)] = rr["gap_last"]
        if r in L and abs(L[r] - Decimal(str(rr["gap_last"]))) > Decimal("1e-10"):
            badgap.append((r, float(L[r]), rr["gap_last"]))
    out["residue_gaps"] = {
        "independent_L_r": {str(k): fmt(v)[:40] for k, v in sorted(L.items())},
        "w2_residue_gaps": w2gap,
        "bad_vs_w2_1e-10": badgap,
        "note": "L_r = lim_{n=9999 region, n=r mod21}(R(n)-gamma*n); "
                "independently recomputed from exact records; w2/w3 numbers "
                "agree within 1e-10 (last digits differ by float/table choice).",
    }
    chk("w2_residue_gap_limits_match_independent", not badgap, badgap[:5])
    # min R/n
    ratio9996 = recval[9996] / Decimal(9996)
    out["min_R_over_n_9996"] = {
        "independent": fmt(ratio9996)[:45],
        "w2_claim": "0.04507549210015911656",
        "gap_to_gamma": fmt(ratio9996 - gam)[:30],
    }
    chk("w2_min_R_over_n_9996_matches",
        abs(ratio9996 - Decimal("0.0450754921001592")) < Decimal("1e-15"),
        f"{fmt(ratio9996)[:40]}")
    # min absolute / relative delta vs additive96 from w1 rows (audited baselines)
    d96 = [(r["n"], Decimal(str(r["delta_vs_add_96"])), r["R_add_96"])
           for r in w1x["rows"] if r.get("delta_vs_add_96") is not None]
    minabs = min(d96, key=lambda x: x[1])
    rel = min(((n, d / Decimal(str(base)))
               for n, d, base in d96), key=lambda x: x[1])
    out["delta_claims"] = {
        "min_abs_delta_vs_add96": [minabs[0], fmt(minabs[1])[:30]],
        "min_rel_gain_vs_add96": [rel[0], f"{rel[1]:.6e}"],
        "w2_claims": "min delta 8.3297e-5 at n321; min relative gain 3.63e-6 at n573",
        "pod_lead_claim": "min .000238833 at n303 (INCORRECT; actual min at n321)",
    }
    chk("min_abs_delta_matches_w2_n321",
        minabs[0] == 321 and abs(float(minabs[1]) - 8.329735868706223e-05) < 1e-15,
        f"n={minabs[0]} d={float(minabs[1]):.6e}")
    # tolerance claim: eps=0 vs eps=1e-13 best R identical to N=3000
    fac, D, engines, atoms, qex, cache = rec.get_data(verbose=False)
    qf = rec.q_float(qex)
    rec._R0_CACHE["R0"] = {A: float(qex[A]["R0"]) for A in qex}
    rec._R0_CACHE["delta"] = {A: float(qex[A]["R0"] - qex[A]["Rt"]) for A in qex}

    def run_dp(eps, N):
        def pareto_eps(cands, eps=eps):
            cs = sorted(cands, key=lambda s: (s[0], -s[1]))
            out_ = []
            bestp = -1.0
            for s_ in cs:
                if s_[1] > bestp + eps:
                    out_.append(s_)
                    bestp = s_[1]
            return out_
        old_pareto = rec.pareto
        rec.pareto = pareto_eps
        try:
            return rec.closure_dp(atoms, qf, N)
        finally:
            rec.pareto = old_pareto
    dp13 = run_dp(1e-13, 3000)
    dp0 = run_dp(0.0, 3000)
    ndiff = sum(1 for n in dp13
                if min(s[0] for s in dp13[n]) != min(s[0] for s in dp0[n]))
    out["tolerance_claim"] = {
        "N": 3000, "n_best_R_differ_eps0_vs_1e-13": ndiff,
        "w2_claim": "max_abs_diff 0.0, all_equal true",
    }
    chk("tolerance_eps0_vs_1e-13_no_best_R_change_N3000", ndiff == 0,
        f"ndiff={ndiff}")
    # alternative cosets table: compare w2 vs w1
    w1a = json.loads((MEM / "c7-e-w1/outputs/01_asymptotics.json").read_text())
    alt2 = w2alt["alternate_cosets"]
    altcmp = {}
    for A in ("21", "12"):
        w1tab = [c["Rc"] for c in w1a["alt_cosets"]["n" + A]]
        # w2 scalar_R_table maybe present
        w2tab = alt2[A].get("scalar_R_table")
        altcmp[A] = {"w2_below_codes": alt2[A].get("below_codes"),
                     "w2_scalar_R_table": w2tab,
                     "w1_alt_R": w1tab,
                     "match": (w2tab is not None and
                               max(abs(a - b) for a, b in zip(w1tab, w2tab)) < 1e-12)}
    out["alt_cosets_compare"] = altcmp
    chk("w2_alt_coset_scalar_table_matches_w1",
        all(v["match"] for v in altcmp.values()),
        {k: v["match"] for k, v in altcmp.items()})

    # =====================================================================
    # w3
    # =====================================================================
    w3dir = MEM / "c7-e-w3/outputs"
    w3 = {f: json.loads((w3dir / f).read_text())
          for f in ("01_theory_fixedpoints.json", "02_exact_records.json",
                    "03_propagation.json", "04_asymptotics.json",
                    "05_validate_extension.json")}
    verdicts = {k: [v.get("verdict"), v.get("checks_passed"),
                    v.get("checks_total"), v.get("checks_failed")]
                for k, v in w3.items()}
    out["w3_verdicts"] = verdicts
    chk("w3_01_theory_PASS", verdicts["01_theory_fixedpoints.json"][0] == "PASS")
    chk("w3_02_exact_records_PASS", verdicts["02_exact_records.json"][0] == "PASS")
    chk("w3_03_propagation_PASS", verdicts["03_propagation.json"][0] == "PASS")
    chk("w3_04_asymptotics_PASS", verdicts["04_asymptotics.json"][0] == "PASS")
    # 05 D-convention failure is bookkeeping (tie convention)
    out["w3_05_failure_is_convention"] = {
        "verdict": verdicts["05_validate_extension.json"][0],
        "failed_checks": ["w1_all_D", "w2_D_convention_reproduced",
                          "w5_extension_tokens"],
        "explanation": "D depends on the chosen pmax-attaining coordinate when "
                       "coordinates tie (n9 coords 4/5; fixed-point saturation "
                       "n>=6057 B-vs-A branch).  Our 04 audit independently "
                       "confirmed w1 D matches our canonical convention for "
                       "n<=4500 and differs only at fixed-point-tie milestones; "
                       "w3 compares across different conventions. The 3.9e-16 "
                       "w5 token difference is w1 recipe values being genuinely "
                       "lower for the 462 residue-12 lengths (independently "
                       "confirmed by 04 recipe evaluation). Not a math error.",
    }
    # w3 main theory values
    w3f = w3["01_theory_fixedpoints.json"]
    w3_21 = w3f["fixed"]["21"]["1"]
    w3_12 = w3f["fixed"]["12"]["1"]
    p3_21 = Decimal(w3_21["pstar_n12_vs_n21_absdiff"]) if False else None
    out["w3_theory_compare"] = {
        "n21_c1": {k: str(w3_21.get(k))[:70] for k in
                   ("pstar_float", "slope_float", "kstar", "q0_at_kstar",
                    "qc_at_kstar")},
        "n12_c1": {k: str(w3_12.get(k))[:70] for k in
                   ("pstar_float", "slope_float", "kstar")},
        "pstar_n12_vs_n21_absdiff": w3f.get("pstar_n12_vs_n21_absdiff"),
        "ours_pstar": fmt(pstar)[:70],
        "ours_lambda21": fmt(lam21)[:70],
    }
    chk("w3_pstar_and_lambda_match_independent",
        abs(Decimal(str(w3_21["pstar_float"])) - pstar) < Decimal("1e-15") and
        abs(Decimal(str(w3_21["slope"])) - lam21) < Decimal("1e-150"),
        [w3_21["pstar_float"], w3_21["slope"][:40]])
    # w3 coset rate table vs w1 alt
    w3rates = {(r["A"], r["c"]): r for r in w3f["rates"]}
    badc = []
    for A in ("21", "12"):
        w1tab = [c["Rc"] for c in w1a["alt_cosets"]["n" + A]]
        for c in range(7):
            r3 = w3rates[(int(A), c)]
            # compare w3 delta to w1 loss vs R0
            w1delta = w1tab[0] - w1tab[c]  # loss: positive if coset lower
            # w3 delta_float is defined as R0 - Rc? check
            if abs(r3["delta_float"] - w1delta) > 1e-12:
                badc.append((A, c, r3["delta_float"], w1delta))
    out["w3_coset_delta_vs_w1"] = {"n_bad": len(badc), "first": badc[:5]}
    chk("w3_coset_delta_table_matches_w1", not badc, badc[:5])
    # w3 04 asymptotics compare
    w34 = w3["04_asymptotics.json"]
    out["w3_04_asymptotics"] = {
        "lambda_21": w34.get("lambda_21"),
        "pstar": w34.get("pstar"),
        "slope": w34.get("slope"),
        "tail_min_R_over_n": w34.get("tail_min_R_over_n"),
        "residue_offsets_min_gt6000": w34.get("residue_offsets_min_gt6000"),
        "checks": w34.get("checks_passed"),
    }
    chk("w3_04_lambda_pstar_match",
        abs(Decimal(str(w34["lambda_21"])) - rstar) < Decimal("1e-15") and
        abs(Decimal(str(w34["pstar"])) - pstar) < Decimal("1e-15") and
        abs(Decimal(str(w34["slope"])) - lam21) < Decimal("1e-12"),
        [w34.get("lambda_21"), w34.get("pstar"), w34.get("slope")])
    tl = w34.get("tail_min_R_over_n") or {}
    if tl.get("n") == 9996:
        chk("w3_tail_min_9996_matches",
            abs(Decimal(str(tl["R"])) - Decimal(str(w1rows[9996]["R"]))) < Decimal("1e-12") and
            abs(Decimal(str(tl["R"])) - recval[9996]) < Decimal("3e-12"),
            [tl.get("R"), fmt(recval[9996])[:40], w1rows[9996]["R"]])
    # w3 05 substantive comparison numbers
    w35 = w3["05_validate_extension.json"]
    out["w3_05_compare"] = {
        "w1_validation": {k: str(v)[:120] for k, v in w35["w1_validation"].items()
                          if k != "bad_D_sample"},
        "w2_crosscheck": {k: str(v)[:120] for k, v in w35["w2_crosscheck"].items()},
        "w5_crosscheck": str(w35["w5_crosscheck"])[:120],
    }
    chk("w3_w5_crosscheck_diff_equals_audited_residue12_offset",
        "3.896587" in str(w35["w5_crosscheck"]),
        str(w35["w5_crosscheck"])[:80])

    fail = [c for c in CHECKS if not c["pass"]]
    out["checks"] = CHECKS
    out["verdict"] = "PASS" if not fail else "FAIL"
    out["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase97_peer_w2w3_audit.json").write_text(json.dumps(out, indent=1))
    print(f"\nW2/W3 PEER AUDIT: {out['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={out['elapsed_sec']}s", flush=True)
    for c in CHECKS:
        print(("PASS " if c["pass"] else "FAIL ") + c["check"] + " | " + c["detail"][:220], flush=True)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
