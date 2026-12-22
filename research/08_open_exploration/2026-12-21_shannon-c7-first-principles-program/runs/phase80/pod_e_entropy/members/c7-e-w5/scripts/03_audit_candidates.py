#!/usr/bin/env python3
"""p80-w5 Phase 80: independent audit of peer n21 candidate matrices.

Reads outputs/ptc_phase80_peer_candidates.json; audits each distinct
non-baseline n21 matrix selected by reported improvement / final naming / --all.
Full exact checks: RREF/rank/pivots, exhaustive hitting (7^7), exact D by
MITM at four splits, D validity, weight histogram, nullspace-enum D,
float trie, Decimal100 trie, pure-Python recursive cross-check, comparisons
against baseline D7721 (Decimal100) and reported claims.
Writes only under members/c7-e-w5/outputs/.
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
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402

DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H", "lnZ"]
CLAIM_ALIASES = {"E_a": "Ea", "RJ": "R_J", "Rfull": "R_full", "D_size": "D", "D_7721": "D",
                 "hitting_bad": "hit_bad", "bad": "hit_bad", "hit_bad_staged": "hit_bad"}


def audit_candidate(K, label, do_dp=False, do_hitting=True, splits=(10, 11, 9, 12), fast=False):
    t0 = time.time()
    Kmod = [[int(v) % al.P for v in row] for row in K]
    n = len(Kmod[0])
    rref, piv = al.rref_mod7(Kmod)
    r = len(rref)
    rec = {
        "label": label, "n": n, "K_input": Kmod, "K_rref": rref,
        "rank": r, "pivots": piv, "K_is_RREF": rref == Kmod,
        "rows_input": len(Kmod),
    }
    if do_hitting and r <= 8:
        rec["hitting"] = al.hitting_brute(rref)
    else:
        rec["hitting_skipped"] = {"reason": "rank>8" if r > 8 else "flag", "rank": r}
    Ds = {}
    for sp in splits:
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    base = Ds[splits[0]]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    wh = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    rec["D_weight_histogram"] = wh
    Dbr = al.build_D_nullspace_enum(rref)
    rec["D_nullspace_enum_size"] = int(len(Dbr))
    rec["D_nullspace_enum_equals_mitm_lex"] = al.D_sets_equal_lex(base, Dbr)
    rec["D_nullspace_enum_valid"] = al.D_valid(rref, Dbr)
    if do_dp:
        tdp = time.time()
        dp_hist = al.weight_hist_dp_dense(rref, verbose=False)
        rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
        rec["D_weight_histogram_dp_matches_mitm"] = (dp_hist == al.weight_hist(base))
        rec["D_size_dp"] = int(sum(dp_hist.values()))
        rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
        rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    td = al.trie_decimal(base, prec=100)
    rec["stats_decimal100"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
    if not fast:
        xl = xcheck.recursive_eval_levels(base)
        xd = {
            "R_phi": abs(xl["R_phi"] - st["R_phi"]),
            "R2": abs(xl["R2"] - st["R2"]),
            "R_J": abs(xl["R_J"] - st["R_J"]),
            "R_full": abs(xl["R_full"] - st["R_full"]),
            "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
            "max_level_EC_diff_vs_trie": float(np.max(np.abs(np.array(xl["EC"]) - np.array(levels["EC"])))),
            "max_level_EH_diff_vs_trie": float(np.max(np.abs(np.array(xl["EH"]) - np.array(levels["EH"])))),
        }
        rec["crosscheck_recursive"] = {
            "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"],
            "abs_diffs_vs_trie_float": xd,
            "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
        }
    else:
        rec["crosscheck_recursive_skipped"] = "fast mode: MITM/DP/nullspace/trie checks only"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec, td


def compare_claims(rec, reported, td):
    out = {}
    ok = True
    st = rec["stats_float"]
    for k0, v in reported.items():
        if not isinstance(v, (int, float, bool)):
            continue
        k = CLAIM_ALIASES.get(k0, k0)
        if k in ("D", "rank", "n"):
            okk = rec[k] == v
            out[k0] = {"reported": v, "computed": rec[k], "agree": bool(okk)}
            ok = ok and okk
        elif k == "pivots":
            out[k0] = {"reported": v, "computed": rec["pivots"], "agree": v == rec["pivots"]}
            ok = ok and v == rec["pivots"]
        elif k == "hit_bad":
            hb = rec.get("hitting", {}).get("bad_nonzero")
            if hb is None:
                continue
            okk = hb == v
            out[k0] = {"reported": v, "computed": hb, "agree": bool(okk)}
            ok = ok and okk
        elif k in st:
            diff = abs(float(st[k]) - float(v))
            okk = diff <= 1e-8 * max(1.0, abs(float(v)))
            out[k0] = {"reported": v, "computed_float": float(st[k]),
                       "abs_diff": diff, "tol_rel": 1e-8, "agree": bool(okk)}
            ok = ok and okk
    out["_all_agree"] = bool(ok)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=str(OUT / "ptc_phase80_peer_candidates.json"))
    ap.add_argument("--baseline", default=str(OUT / "ptc_phase80_baseline_D7721_audit.json"))
    ap.add_argument("--out", default="ptc_phase80_candidate_audits.json")
    ap.add_argument("--dp", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--shas", default="")
    ap.add_argument("--force-reaudit", action="store_true")
    ap.add_argument("--only-forced", action="store_true")
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--nearch", action="store_true")
    args = ap.parse_args()
    force_shas = {x.strip() for x in args.shas.split(",") if x.strip()}
    src = json.loads(Path(args.json).read_text())
    items = src.get("matrices_sorted", [])
    bl = json.loads(Path(args.baseline).read_text())
    brec = bl["baseline_n21_D7721"]
    bdec = brec["stats_decimal100"]
    bfloat = brec["stats_float"]
    BASE_RPHI_FLOAT = float(bfloat["R_phi"])
    getcontext().prec = 120
    EQ_TOL = Decimal("1e-30")
    outp0 = OUT / args.out
    cache = {}
    if outp0.exists() and not args.force_reaudit:
        try:
            old = json.loads(outp0.read_text())
            cache = {r["sha16"]: r for r in old.get("results", [])}
        except Exception:
            cache = {}
    results = []
    n_audited = 0
    n_reused = 0
    nonbase_n21 = [e for e in items if e["n"] == 21 and not e["baseline_equivalent"]]
    audit_all_small = len(nonbase_n21) <= 24

    def _is_final_prov(pv):
        f = pv["file"].lower()
        loc = pv["locator"].lower()
        base = f.rsplit("/", 1)[-1]
        if loc.endswith(".best.k") or loc.endswith(".best.k_rows") or loc == "best" or \
                loc.endswith(".k_best") or loc.endswith(".best_k") or loc.endswith(".new_best") or \
                loc.endswith(".k_best_rref") or loc.endswith(".best_matrix") or \
                loc.endswith(".k_final") or "best" in loc.split(".")[-2:-1] or \
                loc.startswith("best.") or loc == "best.k":
            return True
        if "/c7-e-w5/" in f:
            return False
        return any(t in base for t in ("final_summary", "final_best", "submission",
                                       "new_best", "newbest", "record", "best_summary",
                                       "candidate", "validation", "validate",
                                       "finalize", "best", "improved", "result"))

    for e in items:
        n = e["n"]
        base_eq = e.get("baseline_equivalent") or False
        if base_eq:
            print(f"skip baseline-equivalent {e['matrix_sha16_rref']} n={n} piv={e['pivots']} "
                  f"provenance={len(e['provenance'])}", flush=True)
            continue
        if n != 21:
            print(f"skip n={n} matrix {e['matrix_sha16_rref']}", flush=True)
            continue
        fin = any(_is_final_prov(pv) for pv in e["provenance"])
        rp = e.get("min_reported_R_phi")
        clear_better = rp is not None and rp < BASE_RPHI_FLOAT - 1e-9
        near_band = rp is not None and rp <= BASE_RPHI_FLOAT + 1e-9
        if args.only_forced:
            important = e["matrix_sha16_rref"] in force_shas
        elif args.nearch:
            important = near_band or clear_better or e["matrix_sha16_rref"] in force_shas
        else:
            important = (args.all or audit_all_small or clear_better or near_band or
                         e["matrix_sha16_rref"] in force_shas or fin)
        if not important:
            print(f"skip archived/non-improving {e['matrix_sha16_rref']} n={n} "
                  f"rank={e['rank']} minReportedRphi={rp} baseline_float={BASE_RPHI_FLOAT}", flush=True)
            continue
        if e["matrix_sha16_rref"] in force_shas:
            print(f"force-audit sha {e['matrix_sha16_rref']} n={n}", flush=True)
        if fin:
            print(f"select final/best-named {e['matrix_sha16_rref']} n={n} prov={len(e['provenance'])}", flush=True)
        K = e["K_rref"]
        label = f"{e['matrix_sha16_rref']}_n{n}"
        ca = cache.get(e["matrix_sha16_rref"])
        if (ca is not None and ca.get("audit", {}).get("K_rref") == e["K_rref"] and
                (not args.dp or "D_weight_histogram_dp_matches_mitm" in ca["audit"])):
            print(f"\n== reusing cached audit {label}: n={n} rank={e['rank']} piv={e['pivots']} ==", flush=True)
            results.append({"sha16": e["matrix_sha16_rref"], "provenance": e["provenance"],
                            "audit": ca["audit"], "comparison_baseline": ca.get("comparison_baseline")})
            n_reused += 1
            continue
        print(f"\n== auditing {label}: n={n} rank={e['rank']} piv={e['pivots']} prov={len(e['provenance'])} ==", flush=True)
        rec, td = audit_candidate(K, label, do_dp=args.dp, fast=args.fast)
        n_audited += 1
        reported = {}
        for pv in e["provenance"]:
            for k, v in pv.get("reported", {}).items():
                if k not in reported:
                    reported[k] = v
        rec["reported_claims"] = reported
        rec["comparison_reported"] = compare_claims(rec, reported, td)
        delta = Decimal(bdec["R_phi"]) - td["R_phi"]
        delta_r2 = Decimal(bdec["R2"]) - td["R2"]
        comp = {
            "baseline_R_phi_decimal100": bdec["R_phi"],
            "candidate_R_phi_decimal100": al.dec_to_str(td["R_phi"]),
            "improvement_baseline_minus_candidate": al.dec_to_str(delta),
            "equivalence_tolerance": "1e-30",
            "candidate_strictly_better_R_phi": bool(delta > EQ_TOL),
            "candidate_worse_R_phi": bool(delta < -EQ_TOL),
            "candidate_numerically_equivalent": bool(abs(delta) <= EQ_TOL),
            "candidate_R_phi_le_0": bool(td["R_phi"] <= 0),
            "candidate_R2_le_0": bool(td["R2"] <= 0),
            "baseline_R2_decimal100": bdec["R2"],
            "candidate_R2_decimal100": al.dec_to_str(td["R2"]),
            "improvement_R2_baseline_minus_candidate": al.dec_to_str(delta_r2),
            "candidate_R2_strictly_better": bool(delta_r2 > EQ_TOL),
            "candidate_R2_worse": bool(delta_r2 < -EQ_TOL),
            "baseline_D": brec["D"], "candidate_D": rec["D"],
        }
        rec["comparison_baseline"] = comp
        rec["verdict_structural"] = "PASS" if (
            rec["D_validity"]["all_valid"] and rec["D_splits_all_equal_lex"] and
            rec["D_nullspace_enum_equals_mitm_lex"] and
            rec["D_nullspace_enum_valid"]["all_valid"] and
            rec["hitting"].get("bad_nonzero", -1) == 0 and
            rec["rank"] == 7 and
            rec.get("crosscheck_recursive", {}).get("all_agree_1e-11", True)) else "FAIL"
        results.append({"sha16": e["matrix_sha16_rref"], "provenance": e["provenance"],
                        "audit": rec, "comparison_baseline": comp})
        ckpt = {"auditor": "c7-pod-e/p80-w5", "phase": 80, "checkpoint": True,
                "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                "source_candidates": args.json, "results": results}
        outp0.write_text(json.dumps(ckpt, indent=1,
                                    default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
        print(f"  n={rec['n']} rank={rec['rank']} piv={rec['pivots']} D={rec['D']} "
              f"D_valid={rec['D_validity']['all_valid']} D_splits_eq={rec['D_splits_all_equal_lex']} "
              f"hit_bad={rec['hitting'].get('bad_nonzero')}/{rec['hitting'].get('nonzero_words')} "
              f"verdict={rec['verdict_structural']}", flush=True)
        print(f"  dec100 R_phi={al.dec_to_str(td['R_phi'])}", flush=True)
        print(f"  dec100 R2={al.dec_to_str(td['R2'])}", flush=True)
        print(f"  dec100 R_J={al.dec_to_str(td['R_J'])} R_full={al.dec_to_str(td['R_full'])}", flush=True)
        print(f"  vs baseline: delta(old-new)={al.dec_to_str(delta)} "
              f"better={comp['candidate_strictly_better_R_phi']} "
              f"equiv={comp['candidate_numerically_equivalent']} Rphi<=0={comp['candidate_R_phi_le_0']}", flush=True)
        print(f"  reported comparison all_agree={rec['comparison_reported'].get('_all_agree')}", flush=True)
        for k, cv in rec["comparison_reported"].items():
            if k != "_all_agree" and isinstance(cv, dict) and not cv.get("agree", True):
                print(f"    REPORTED MISMATCH {k}: {cv}", flush=True)
    if not args.force_reaudit and cache:
        have = {r["sha16"] for r in results}
        for sha, r in cache.items():
            if sha not in have and isinstance(r, dict) and "audit" in r:
                results.append(r)
                have.add(sha)
                n_reused += 1
    out = {
        "auditor": "c7-pod-e/p80-w5", "phase": 80,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "source_candidates": args.json,
        "n_candidate_matrices_in_file": len(items),
        "n_audited": n_audited, "n_reused_from_previous_run": n_reused,
        "baseline": {"D": brec["D"], "R_phi_decimal100": bdec["R_phi"],
                     "R2_decimal100": bdec["R2"], "pivots": brec["pivots"]},
        "results": results,
    }
    outp0.write_text(json.dumps(out, indent=1,
                                default=lambda o: format(o, "f") if isinstance(o, Decimal) else o))
    print(f"\nwrote {outp0} (audited {n_audited}, reused {n_reused})", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
