#!/usr/bin/env python3
"""c7-e-w5 Phase 84: batch audit n18 candidate RREFs from peer outputs.

Reads outputs/ptc_phase84_candidate_inventory.json (or --inventory), audits
selected non-baseline n18 RREFs:
  * structural-fast: RREF/rank/pivots, exhaustive hitting, exact D via MITM
    splits 9/8/10 (lex-equal), D_valid, digest, weight histogram, float trie.
  * full: additionally exact weight-histogram DP over F7^6, Decimal160 trie
    metrics, independent pure-Python recursive evaluator cross-check.
Compares candidate exact Decimal values against baseline audit
outputs/ptc_phase84_baseline_audit.json.

Writes only under members/c7-e-w5/outputs/.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402
import importlib.util

_spec = importlib.util.spec_from_file_location("dpmod", str(HERE / "01_audit_baseline.py"))
_dp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_dp)
weight_hist_dp = _dp.weight_hist_dp

DEC_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H", "lnZ"]


def load_baseline():
    p = OUT / "ptc_phase84_baseline_audit.json"
    b = json.loads(p.read_text())
    return {
        "R_phi": b["stats_decimal160"]["R_phi"],
        "R2": b["stats_decimal160"]["R2"],
        "R_phi_float": b["stats_float"]["R_phi"],
        "D_digest": b["D_digest_lex"],
        "weight_hist": b["D_weight_histogram"],
        "D": b["D"], "rank": b["rank"], "pivots": b["pivots"],
    }


def audit_one(ent, base, do_full=False, prec=160, skip_dp=False):
    from decimal import Decimal
    t0 = time.time()
    K = ent["K_rref"]
    Kmod = [[int(v) % al.P for v in r] for r in K]
    rref, piv = al.rref_mod7(Kmod)
    rec = {
        "matrix_sha16_rref": ent["matrix_sha16_rref"],
        "label": ent["matrix_sha16_rref"],
        "n": len(Kmod[0]), "K_rref_inventory": Kmod, "K_rref_recomputed": rref,
        "rank": len(rref), "pivots": piv,
        "K_is_RREF": rref == Kmod,
        "provenance": ent["provenance"],
        "reported_D_values": ent.get("reported_D_values"),
        "min_reported_R_phi": ent.get("min_reported_R_phi"),
        "min_reported_R_phi_file": ent.get("min_reported_R_phi_file"),
    }
    rec["pivots_match_baseline"] = (piv == base["pivots"])
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    Ds = {}
    for sp in (9, 8, 10):
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    bD = Ds[9]
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(bD, D) for D in Ds.values())
    rec["D"] = int(len(bD))
    rec["D_digest_lex"] = al.D_digest_lex(bD)
    rec["D_equals_baseline"] = (rec["D_digest_lex"] == base["D_digest"])
    rec["D_validity"] = al.D_valid(rref, bD)
    wh = {str(k): v for k, v in sorted(al.weight_hist(bD).items())}
    rec["D_weight_histogram"] = wh
    rec["D_weight_histogram_equals_baseline"] = (wh == base["weight_hist"])
    st = al.trie_float(bD, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    rec["near_band"] = bool(st["R_phi"] <= base["R_phi_float"] + 1e-6)
    rec["R_phi_float_vs_baseline"] = st["R_phi"] - base["R_phi_float"]
    if do_full:
        if skip_dp:
            rec["D_dp_skipped"] = True
        else:
            dp_hist = weight_hist_dp(rref)
            rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
            rec["D_weight_histogram_dp_matches_mitm"] = (
                {str(k): v for k, v in dp_hist.items()} == wh)
            rec["D_size_dp"] = int(sum(dp_hist.values()))
            rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
        td = al.trie_decimal(bD, prec=prec)
        rec["stats_decimal%d" % prec] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
        delta = td["R_phi"] - Decimal(base["R_phi"])
        rec["R_phi_decimal%d_delta_vs_baseline" % prec] = al.dec_to_str(delta)
        if delta < Decimal("-1e-30"):
            rec["exact_classification"] = "strictly_better_R_phi"
        elif abs(delta) <= Decimal("1e-30"):
            rec["exact_classification"] = "equivalent_R_phi"
        else:
            rec["exact_classification"] = "worse_R_phi"
        delta2 = td["R2"] - Decimal(base["R2"])
        rec["R2_decimal%d_delta_vs_baseline" % prec] = al.dec_to_str(delta2)
        rec["R_phi_positive"] = bool(td["R_phi"] > 0)
        rec["R2_positive"] = bool(td["R2"] > 0)
        rec["any_R_phi_le_0"] = bool(td["R_phi"] <= 0)
        rec["any_R2_le_0"] = bool(td["R2"] <= 0)
        xl = xcheck.recursive_eval_levels(bD)
        xd = {
            "R_phi": abs(xl["R_phi"] - st["R_phi"]),
            "R2": abs(xl["R2"] - st["R2"]),
            "R_J": abs(xl["R_J"] - st["R_J"]),
            "R_full": abs(xl["R_full"] - st["R_full"]),
            "sum_EH_vs_H": abs(xl["sum_EH"] - xl["H"]),
        }
        rec["crosscheck_recursive"] = {
            "R_phi": xl["R_phi"], "R2": xl["R2"], "R_J": xl["R_J"],
            "abs_diffs_vs_trie_float": xd,
            "all_agree_1e-11": bool(all(v <= 1e-11 for v in xd.values())),
        }
    # structural verdict
    struct_ok = bool(
        rec["K_is_RREF"] and len(rref) == 6 and
        hit["bad_nonzero"] == 0 and hit["nonzero_words"] == 117648 and
        rec["D_splits_all_equal_lex"] and rec["D_validity"]["all_valid"])
    rec["structural_pass"] = struct_ok
    rec["verdict_structural"] = "PASS" if struct_ok else "FAIL"
    if do_full:
        rec["full_pass"] = bool(
            struct_ok and rec["crosscheck_recursive"]["all_agree_1e-11"] and
            (rec.get("D_weight_histogram_dp_matches_mitm", True) and
             rec.get("D_size_dp_matches_mitm", True)))
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inventory", default=str(OUT / "ptc_phase84_candidate_inventory.json"))
    ap.add_argument("--shas", default=None, help="comma-separated sha16 list")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--prec", type=int, default=160)
    ap.add_argument("--skip-dp", action="store_true")
    ap.add_argument("--full-if-near", action="store_true", help="full audit only for near_band candidates")
    ap.add_argument("--all", action="store_true", help="all nonbaseline n18 candidates")
    ap.add_argument("--include-baseline", action="store_true")
    ap.add_argument("--shard", default=None, help="i/k zero-based shard")
    ap.add_argument("--out", default=str(OUT / "ptc_phase84_candidate_audits.json"))
    ap.add_argument("--resume", action="store_true", help="merge into existing --out if present")
    args = ap.parse_args()
    inv = json.loads(Path(args.inventory).read_text())
    base = load_baseline()
    ents = [e for e in inv["matrices_sorted"]
            if e.get("n") == 18 and (args.include_baseline or not e.get("is_baseline_rref"))]
    if args.shas:
        want = {s.strip() for s in args.shas.split(",") if s.strip()}
        ents = [e for e in ents if e["matrix_sha16_rref"] in want]
    if not args.all and not args.shas:
        ents = [e for e in ents if e.get("min_reported_R_phi") is None or
                e["min_reported_R_phi"] <= base["R_phi_float"] + 1e-8]
    if args.shard:
        i, k = [int(x) for x in args.shard.split("/")]
        ents = [e for j, e in enumerate(ents) if j % k == i]
    outp = Path(args.out)
    results = []
    done = {}
    if args.resume and outp.exists():
        old = json.loads(outp.read_text())
        results = old.get("results", [])
        done = {r["matrix_sha16_rref"]: r for r in results if "error" not in r}
    print("auditing %d candidates (full=%s full_if_near=%s shard=%s)" % (
        len(ents), args.full, args.full_if_near, args.shard), flush=True)
    for ent in ents:
        sha = ent["matrix_sha16_rref"]
        if sha in done:
            print("skip done", sha, flush=True)
            continue
        t0 = time.time()
        try:
            # first fast pass; if full_if_near, decide after fast
            if args.full or not args.full_if_near:
                rec = audit_one(ent, base, do_full=args.full, prec=args.prec, skip_dp=args.skip_dp)
            else:
                rec = audit_one(ent, base, do_full=False)
                if rec["near_band"]:
                    rec = audit_one(ent, base, do_full=True, prec=args.prec, skip_dp=args.skip_dp)
                else:
                    rec["full_skipped_clearly_worse"] = True
        except Exception as e:
            rec = {"matrix_sha16_rref": sha, "error": repr(e), "wall_seconds": round(time.time() - t0, 3)}
        results.append(rec)
        if "error" in rec:
            print("ERROR", sha, rec["error"], flush=True)
        else:
            extra = ""
            if ("stats_decimal%d" % args.prec) in rec:
                dk = "stats_decimal%d" % args.prec
                extra = " dec160_Rphi=%s delta=%s %s" % (
                    rec[dk]["R_phi"],
                    rec.get("R_phi_decimal%d_delta_vs_baseline" % args.prec),
                    rec.get("exact_classification"))
            print("%s rank=%d piv=%s hitbad=%d D=%d Dbase=%s struct=%s floatRphi=%.16f%s%s (%.1fs)" % (
                sha, rec["rank"], rec["pivots"], rec["hitting"]["bad_nonzero"], rec["D"],
                rec["D_equals_baseline"], rec["verdict_structural"], rec["stats_float"]["R_phi"],
                "" if rec["near_band"] else " clearly-worse", extra, rec["wall_seconds"]), flush=True)
        # write incrementally
        outp.write_text(json.dumps({
            "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "inventory": str(args.inventory), "full": args.full,
            "n_results": len(results), "results": results}, indent=1))
    print("wrote", outp, "n=", len(results), flush=True)


if __name__ == "__main__":
    main()
