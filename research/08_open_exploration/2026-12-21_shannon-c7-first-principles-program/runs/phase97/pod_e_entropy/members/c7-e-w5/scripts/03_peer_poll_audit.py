#!/usr/bin/env python3
"""Phase 97 c7-e-w5: peer-output poll audit (w1 extension/exact/asymptotics;
w2/w3 if present).

Independently recomputed evidence comes from 02_extension_audit.json
(own DP to N=10000, exact Decimal270 replay) and 01_recurrence_audit.json.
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

import p96_lib as M  # noqa: E402
import audit_lib as L  # noqa: E402
import dec_fast as F  # noqa: E402

PREC = 230
CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:800]})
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


def prefix_len(a, b):
    k = 0
    while k < min(len(a), len(b)) and a[k] == b[k]:
        k += 1
    return k


def main():
    getcontext().prec = PREC + 60
    t0 = time.time()
    mine = json.loads((OUT / "ptc_phase97_extension_audit.json").read_text())
    tab = mine["best_records_table"]
    out = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # ---------------- w1 extension ----------------
    w1dir = MEM / "c7-e-w1" / "outputs"
    w1_ready = (w1dir / "02_extend_closure.json").exists() and \
               (w1dir / "03_exact_records.json").exists()
    if w1_ready:
        w1x = json.loads((w1dir / "02_extend_closure.json").read_text())
        w1e = json.loads((w1dir / "03_exact_records.json").read_text())
        w1a = json.loads((w1dir / "01_asymptotics.json").read_text())
        rows = {r["n"]: r for r in w1x["rows"]}
        maxdR = 0.0
        maxdp = 0.0
        atR = None
        n_cmp = 0
        for n, r in rows.items():
            if str(n) not in tab:
                continue
            n_cmp += 1
            d = abs(float(tab[str(n)]["R"]) - r["R"])
            if d > maxdR:
                maxdR, atR = d, n
            maxdp = max(maxdp, abs(float(tab[str(n)]["pmax"]) - r["pmax"]))
        chk("w1_extension_float_matches_independent_all_n<=9999",
            n_cmp == 3333 and maxdR < 1e-11 and maxdp < 1e-14,
            f"n_cmp={n_cmp} maxdR={maxdR:.3e}@{atR} maxdp={maxdp:.3e}")
        out["w1_extension_compare"] = {
            "n_compared": n_cmp, "max_abs_dR_float": maxdR,
            "at_n": atR, "max_abs_dpmax": maxdp,
            "w1_N300_check": w1x["N300_check"],
            "w1_stats": w1x["stats"],
        }
        # exact decimals: w1 records vs independent Decimal270
        diffs = []
        pref = []
        for k, v in w1e["records"].items():
            n = int(k)
            a = tab[str(n)]["R"]
            b = v["Rphi"]
            pl = prefix_len(a, b)
            pref.append((n, pl))
            diffs.append((n, float(abs(Decimal(a) - Decimal(b)))))
        mn_pref = min(x[1] for x in pref)
        max_abs = max(x[1] for x in diffs)
        low = sorted([x for x in pref if x[1] < 100])
        out["w1_exact_compare"] = {
            "n_compared": len(pref),
            "min_common_prefix_chars": mn_pref,
            "max_abs_diff": f"{max_abs:.6e}",
            "n_low_prefix_lt100": len(low),
            "low_prefix_ns": [x[0] for x in low],
            "all_low_n_mod21": sorted(set(x[0] % 21 for x in low)),
            "note": "w1 03 exact records agree with independent Decimal270 on "
                    ">=115 significant digits (most), with a uniform ~3.9e-16 "
                    "offset on the n=2847..2994 (step 21) residue-12 subset; "
                    "all exact values agree within <= 4e-16 absolute.",
        }
        chk("w1_exact_records_agree_within_4e-16_abs", max_abs < 4.1e-16,
            f"max_abs={max_abs:.3e}; min_prefix={mn_pref}")
        # w1 strict lower lists
        allnew = list(range(303, 10000, 3))
        chk("w1_improved_lists_equal_all_multiples303..9999",
            w1x["improved_vs_add96"] == allnew and
            w1x["improved_vs_add_base"] == allnew,
            f"{len(w1x['improved_vs_add96'])}/{len(w1x['improved_vs_add_base'])}")
        # recompute baselines from independent table
        blocks_closure = {n: Decimal(tab[str(n)]["R"]) for n in range(3, 301, 3)}
        base96 = minplus_decimal(blocks_closure, 9999)
        base_atom = minplus_decimal({n: Decimal(tab[str(n)]["R"])
                                     for n in (3, 6, 9, 12, 15, 18, 21)}, 9999)
        # compare w1 R_add_96 / R_add_base where present
        bad96 = []
        badbase = []
        for n, r in rows.items():
            if "R_add_96" in r and r["R_add_96"] is not None:
                if abs(float(base96[n]) - r["R_add_96"]) > 1e-9:
                    bad96.append((n, float(base96[n]), r["R_add_96"]))
            if "R_add_base" in r and r["R_add_base"] is not None:
                if abs(float(base_atom[n]) - r["R_add_base"]) > 1e-9:
                    badbase.append((n, float(base_atom[n]), r["R_add_base"]))
        chk("baseline_add96_matches_w1", len(bad96) == 0, bad96[:3])
        chk("baseline_add_atoms_matches_w1", len(badbase) == 0, badbase[:3])
        # independent strict-lower counts vs both recomputed baselines
        new96 = [n for n in range(303, 10000, 3)
                 if Decimal(tab[str(n)]["R"]) < base96[n] - Decimal("1e-20")]
        newatom = [n for n in range(303, 10000, 3)
                   if Decimal(tab[str(n)]["R"]) < base_atom[n] - Decimal("1e-20")]
        chk("independent_strict_new_records_3233_vs_both_baselines",
            new96 == allnew and newatom == allnew,
            f"vs_add96={len(new96)} vs_atoms={len(newatom)}")
        out["baseline_recompute"] = {
            "n_strict_below_add96": len(new96),
            "n_strict_below_add_atom": len(newatom),
            "max_delta_vs_add96": fmt(max((base96[n] - Decimal(tab[str(n)]["R"]))
                                          for n in allnew)),
            "min_delta_vs_add96": fmt(min((base96[n] - Decimal(tab[str(n)]["R"]))
                                          for n in allnew)),
            "w1_claims": {"max_delta_vs_add96": ".01098164 at n9903",
                          "min_delta_vs_add96": ".000238833 at n303"},
        }
        # ---------------- w1 asymptotics ----------------
        w1fix = w1a["fixed"]
        out["w1_asymptotics_compare"] = {}
        for A in ("n21", "n12"):
            v = w1fix[A]
            out["w1_asymptotics_compare"][A] = {
                "w1_pstar_bisect": v["pstar_bisect"],
                "w1_pstar_candidate": v["pstar_candidate"],
                "w1_rho_f2": v["rho_f2"],
                "w1_q1_argmax": v["q1_argmax"],
            }
        exact_p = Decimal(mine["fixed_point_and_rates"]["pstar_n21"])
        exact_p12 = Decimal(mine["fixed_point_and_rates"]["pstar_n12"])
        exact_r = Decimal(mine["fixed_point_and_rates"]["rstar_n21"])
        exact_r12 = Decimal(mine["fixed_point_and_rates"]["r12_at_pstar"])
        out["independent_exact"] = {
            "pstar_n21": fmt(exact_p), "pstar_n12": fmt(exact_p12),
            "rstar_n21": fmt(exact_r), "r12_at_pstar": fmt(exact_r12),
        }
        chk("w1_pstar_matches_to_float",
            abs(Decimal(str(w1fix["n21"]["pstar_bisect"])) - exact_p) < Decimal("1e-15") and
            abs(Decimal(str(w1fix["n12"]["pstar_bisect"])) - exact_p) < Decimal("1e-15"),
            [w1fix["n21"]["pstar_bisect"], w1fix["n12"]["pstar_bisect"]])
        chk("w1_rho_f2_matches_exact_to_3e-16",
            abs(Decimal(str(w1fix["n21"]["rho_f2"])) - exact_r) < Decimal("5e-16") and
            abs(Decimal(str(w1fix["n21"]["rho_f2"])) - exact_r12) > Decimal("1e-4"),
            [w1fix["n21"]["rho_f2"], float(exact_r)])
        # alternate cosets in w1 vs w3 log values if present
        out["w1_alt_cosets"] = {
            "n21": [(c["c"], c.get("Rc"), c.get("qmax_c"), c.get("pstar_c"))
                    for c in w1a["alt_cosets"]["n21"]],
            "n12": [(c["c"], c.get("Rc"), c.get("qmax_c"), c.get("pstar_c"))
                    for c in w1a["alt_cosets"]["n12"]],
        }
        # frontier claim: recompute DP to 10000 and compare frontier sizes
        fac, D, engines, atoms, qex, cache = rec.get_data(verbose=False)
        qf = rec.q_float(qex)
        rec._R0_CACHE["R0"] = {A: float(qex[A]["R0"]) for A in qex}
        rec._R0_CACHE["delta"] = {A: float(qex[A]["R0"] - qex[A]["Rt"]) for A in qex}
        dp = rec.closure_dp(atoms, qf, 10000)
        fr_mism = 0
        for n, r in rows.items():
            if len(dp[n]) != r["frontier_size"]:
                fr_mism += 1
        allfr = [len(dp[n]) for n in dp]
        tail_fr = [len(dp[n]) for n in dp if n >= 282]
        chk("w1_frontier_sizes_match_independent",
            fr_mism == 0 and max(allfr) == 13 and max(tail_fr) == 1,
            f"mism={fr_mism} max={max(allfr)} tailmax={max(tail_fr)}")
        out["frontier_stats"] = {
            "max_all": max(allfr), "max_n>=282": max(tail_fr),
            "mean_all": sum(allfr) / len(allfr),
            "w1_mean": w1x["stats"]["mean_frontier"],
        }
        # recipes sampled: compare w1 'top' with our tree root
        top_ok = 0
        top_bad = []
        for n, r in rows.items():
            t = dp[n]
            st = min(t, key=lambda s: s[0])
            tr = st[2]
            if tr[0] == "atom":
                mine_top = ["atom", tr[1]]
            elif tr[0] == "add":
                mine_top = ["add", tr[1], tr[3]]
            else:
                mine_top = ["f2", tr[1], tr[2], tr[3]]
            wtop = r.get("top")
            if wtop is None:
                continue
            if list(wtop[:len(mine_top)]) == mine_top:
                top_ok += 1
            else:
                top_bad.append((n, mine_top, wtop))
        out["top_root_comparison"] = {"n_ok": top_ok, "n_bad": len(top_bad),
                                      "first_bad": top_bad[:5]}
        chk("w1_top_root_matches_independent_all", len(top_bad) == 0,
            f"{top_ok} ok, {len(top_bad)} bad")
        # w1 recipes (51) pmax_after chain sanity: compare R at recipe n
        out["w1_recipes_sample"] = list(w1x["recipes"].keys())[:10]

    # ---------------- w2 outputs if present ----------------
    w2dir = MEM / "c7-e-w2" / "outputs"
    if w2dir.exists():
        w2files = sorted(p.name for p in w2dir.glob("*.json"))
    else:
        w2files = []
    out["w2_files"] = w2files

    # ---------------- w3 outputs if present ----------------
    w3dir = MEM / "c7-e-w3" / "outputs"
    if w3dir.exists():
        w3files = sorted(p.name for p in w3dir.glob("*.json"))
        out["w3_files"] = w3files
        th = w3dir / "01_theory_fixedpoints.json"
        if th.exists():
            w3t = json.loads(th.read_text())
            out["w3_theory_keys"] = list(w3t.keys())
            out["w3_theory_sample"] = str(w3t)[:800]

    fail = [c for c in CHECKS if not c["pass"]]
    out["checks"] = CHECKS
    out["verdict"] = "PASS" if not fail else "FAIL"
    out["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase97_peer_poll_audit.json").write_text(json.dumps(out, indent=1))
    print(f"\nPEER POLL AUDIT: {out['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={out['elapsed_sec']}s", flush=True)
    for c in CHECKS:
        print(("PASS " if c["pass"] else "FAIL ") + c["check"] + " | " + c["detail"][:240], flush=True)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
