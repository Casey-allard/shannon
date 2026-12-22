#!/usr/bin/env python3
"""p83-w5 Phase 83: independent audit of polled n27 candidate matrices.

Reads outputs/ptc_phase83_peer_candidates.json, audits distinct non-baseline
27-column RREF matrices.  Near-band candidates (reported R_phi within 1e-6 of
baseline or missing) get the FULL audit: exhaustive hitting over 7^rank words
(bad must be 0/40,353,606), exact D via MITM at splits 13 and 12, D validity,
float64 trie and fast Decimal120 trie (R_phi/R2/R_J/R_full).  Other candidates
get the structural fast audit: exhaustive hitting, MITM split 13, validity,
float64 trie.

Results merge by RREF sha16 into outputs/ptc_phase83_candidate_audits.json.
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
import p83_lib as p83  # noqa: E402
import ptc83_lib as a  # noqa: E402
import ptc83_fast as af  # noqa: E402

BASE_FLOAT = p83.PHASE83_FLOAT_CLAIMS["R_phi"]
NEAR_EPS = 1e-6
TIE_EPS = Decimal(10) ** -30


def load_baseline():
    p = OUT / "ptc_phase83_baseline_n27_audit.json"
    if p.exists():
        return json.loads(p.read_text())
    # fallback before baseline audit finishes: Phase-81 w5 Decimal120 reference
    return {"baseline_n27": {"D": 84931,
                             "stats_decimal160": p83.PHASE81_DEC120,
                             "stats_float": {"R_phi": 1.2437452145095085}}}


def audit_candidate(e, base_dec, full):
    t0 = time.time()
    sha = e["matrix_sha16_rref"]
    K = [[int(v) % 7 for v in row] for row in e["K_rref"]]
    rref, piv = a.rref_mod7(K)
    rec = {
        "matrix_sha16_rref": sha,
        "label": "cand_" + sha,
        "n": len(K[0]) if K else 0,
        "K_rref": rref,
        "K_is_RREF": rref == K,
        "rows_input": e.get("rows_input"),
        "rank": len(rref),
        "pivots": piv,
        "baseline_equivalent_rref": bool(e.get("baseline_equivalent")),
        "min_reported_R_phi": e.get("min_reported_R_phi"),
        "reported_D_values": e.get("reported_D_values", []),
        "provenance": e.get("provenance", []),
        "provenance_files": sorted({pv["file"] for pv in e.get("provenance", [])}),
    }
    # exhaustive hitting
    try:
        r = rec["rank"]
        if r <= 9:
            rec["hitting"] = a.hitting_brute(rref, chunk=500_000)
        else:
            rec["hitting"] = {"skipped": True, "rank": r}
    except Exception as ex:  # pragma: no cover
        rec["hitting"] = {"error": str(ex)[:300]}
    # D via MITM
    splits = [13, 12] if full else [13]
    Ds = {}
    for sp in splits:
        if sp <= 0 or sp >= rec["n"]:
            continue
        Ds[sp] = a.build_D_mitm_chunked(rref, sp, chunk=500_000)
    if Ds:
        baseD = Ds[splits[0]]
        rec["D_mitm_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
        rec["D_splits_all_equal_lex"] = all(a.D_sets_equal_lex(baseD, D) for D in Ds.values())
        rec["D"] = int(len(baseD))
        rec["D_digest_lex"] = a.D_digest_lex(baseD)
        rec["D_validity"] = a.D_valid(rref, baseD)
        rec["D_weight_histogram"] = {str(k): int(v) for k, v in sorted(a.weight_hist(baseD).items())}
    else:
        rec["D"] = None
    # float trie
    if rec.get("D") is not None:
        st = a.trie_float(Ds[splits[0]], want_levels=False)
        rec["stats_float"] = st
    # Decimal120 trie (full only, fast branching evaluator)
    if full and rec.get("D") is not None:
        td = af.trie_decimal_fast(Ds[splits[0]], prec=120)
        rec["stats_decimal120"] = {k: a.dec_to_str(td[k]) for k in
                                   ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                                    "target", "Z", "C_full", "H")}
        getcontext().prec = 160
        cr = td["R_phi"]
        cr2 = td["R2"]
        dphi = base_dec["R_phi"] - cr
        dr2 = base_dec["R2"] - cr2
        if dphi > TIE_EPS:
            cls = "strictly_better_Rphi"
        elif dphi < -TIE_EPS:
            cls = "worse_Rphi"
        else:
            cls = "equivalent_Rphi"
        rec["vs_baseline"] = {
            "delta_R_phi_base_minus_cand": format(dphi, "f"),
            "delta_R2_base_minus_cand": format(dr2, "f"),
            "classification": cls,
            "Rphi_strictly_better_1e-30": bool(dphi > TIE_EPS),
            "Rphi_numerically_equivalent_1e-30": bool(abs(dphi) <= TIE_EPS),
            "R2_strictly_better_1e-30": bool(dr2 > TIE_EPS),
        }
    else:
        rec["stats_decimal120"] = None
        if "stats_float" in rec:
            st = rec["stats_float"]
            dphi_f = BASE_FLOAT - st["R_phi"]
            if dphi_f > 1e-9:
                cls = "float_looks_better_needs_exact"
            elif dphi_f < -1e-9:
                cls = "worse_Rphi_float"
            else:
                cls = "float_near_band_needs_exact"
            rec["vs_baseline"] = {
                "delta_R_phi_base_float_minus_cand_float": dphi_f,
                "classification_float": cls,
            }
    # checks / claims
    st = rec.get("stats_float")
    dd = rec.get("stats_decimal120")
    rep_D = rec["reported_D_values"]
    checks = {
        "rank_9": rec["rank"] == 9,
        "K_is_canonical_RREF": rec["K_is_RREF"],
        "hitting_present": "bad_nonzero" in rec.get("hitting", {}),
        "hitting_bad0_of_40353606": rec.get("hitting", {}).get("bad_nonzero") == 0
            and rec.get("hitting", {}).get("nonzero_words") == 7 ** 9 - 1,
        "D_splits_equal": bool(rec.get("D_splits_all_equal_lex", False)),
        "D_valid": bool(rec.get("D_validity", {}).get("all_valid", False)),
        "reported_D_agree": (not rep_D) or (rec.get("D") in rep_D),
        "Rphi_positive_float": bool(st is not None and st["R_phi"] > 0),
        "R2_positive_float": bool(st is not None and st["R2"] > 0),
    }
    if dd is not None:
        checks["Rphi_positive_decimal"] = bool(Decimal(dd["R_phi"]) > 0)
        checks["R2_positive_decimal"] = bool(Decimal(dd["R2"]) > 0)
    rec["checks"] = checks
    rec["structural_pass"] = all(v for k, v in checks.items()
                                 if k in ("rank_9", "K_is_canonical_RREF",
                                          "hitting_bad0_of_40353606", "D_splits_equal",
                                          "D_valid", "reported_D_agree"))
    rec["all_checks_pass"] = all(checks.values())
    rec["verdict"] = "PASS" if rec["all_checks_pass"] else "FAIL"
    rec["audit_level"] = "full" if full else "structural_fast"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nearch", action="store_true", help="audit near-band candidates (full)")
    ap.add_argument("--all", action="store_true", help="audit all non-baseline candidates")
    ap.add_argument("--non-near", action="store_true", help="audit only non-near-band candidates")
    ap.add_argument("--skip-existing", action="store_true",
                    help="skip sha16 entries already present in --out")
    ap.add_argument("--full", action="store_true", help="force full audit for all selected")
    ap.add_argument("--shas", default="", help="comma-separated RREF sha16 list")
    ap.add_argument("--shard", default="", help="i/n shard over selected list")
    ap.add_argument("--out", default="ptc_phase83_candidate_audits.json")
    ap.add_argument("--poll", default="ptc_phase83_peer_candidates.json")
    args = ap.parse_args()

    base = load_baseline()
    getcontext().prec = 170
    base_dec = {
        "R_phi": Decimal(base["baseline_n27"]["stats_decimal160"]["R_phi"]),
        "R2": Decimal(base["baseline_n27"]["stats_decimal160"]["R2"]),
    }
    poll = json.loads((OUT / args.poll).read_text())
    items = [e for e in poll["matrices_sorted"] if not e["baseline_equivalent"]]
    if args.shas:
        want = [s.strip() for s in args.shas.split(",") if s.strip()]
        sel = [e for e in items if e["matrix_sha16_rref"] in want]
    else:
        sel = []
        for e in items:
            rp = e.get("min_reported_R_phi")
            near = (rp is None) or (rp <= BASE_FLOAT + NEAR_EPS)
            if args.non_near:
                if not near:
                    sel.append(e)
                continue
            if args.all or (args.nearch and near) or (not args.all and not args.nearch and near):
                sel.append(e)
    if args.shard:
        i, n = [int(x) for x in args.shard.split("/")]
        sel = [e for j, e in enumerate(sel) if j % n == i]
    outp = OUT / args.out
    existing = {}
    if outp.exists():
        try:
            old = json.loads(outp.read_text())
            for r in old.get("candidates", []):
                existing[r["matrix_sha16_rref"]] = r
        except Exception:
            pass
    results = existing
    if args.skip_existing:
        sel = [e for e in sel if e["matrix_sha16_rref"] not in results]
    nfull = 0
    nfast = 0
    for j, e in enumerate(sel):
        rp = e.get("min_reported_R_phi")
        near = (rp is None) or (rp <= BASE_FLOAT + NEAR_EPS)
        full = args.full or near
        t0 = time.time()
        rec = audit_candidate(e, base_dec, full)
        results[rec["matrix_sha16_rref"]] = rec
        if full:
            nfull += 1
        else:
            nfast += 1
        print(f"[{j+1}/{len(sel)}] {rec['matrix_sha16_rref']} level={rec['audit_level']} "
              f"rank={rec['rank']} piv={rec['pivots']} D={rec['D']} "
              f"hitting_bad={rec.get('hitting',{}).get('bad_nonzero')} "
              f"Rphi_float={rec.get('stats_float',{}).get('R_phi')} "
              f"Rphi_dec={(rec.get('stats_decimal120') or {}).get('R_phi')} "
              f"cls={(rec.get('vs_baseline') or {}).get('classification') or (rec.get('vs_baseline') or {}).get('classification_float')} "
              f"verdict={rec['verdict']} ({time.time()-t0:.2f}s)", flush=True)
    rows = sorted(results.values(),
                  key=lambda r: (r.get("stats_float") or {}).get("R_phi", -1)
                  if r.get("stats_float") else 1e9)
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "auditor": "c7-pod-e/p83-w5 (c7-e-w5)",
        "phase": 83,
        "baseline": {"D": base["baseline_n27"]["D"],
                     "R_phi_decimal120": base["baseline_n27"]["stats_decimal160"]["R_phi"],
                     "R_phi_float": base["baseline_n27"]["stats_float"]["R_phi"]},
        "near_eps_reported": NEAR_EPS,
        "tie_eps_decimal": "1E-30",
        "selection": {"args": vars(args), "n_selected_this_run": len(sel),
                      "n_full_this_run": nfull, "n_fast_this_run": nfast,
                      "n_total_audited": len(rows)},
        "counts": {
            "strictly_better_Rphi": sum(1 for r in rows if
                (r.get("vs_baseline") or {}).get("classification") == "strictly_better_Rphi"),
            "equivalent_Rphi": sum(1 for r in rows if
                (r.get("vs_baseline") or {}).get("classification") == "equivalent_Rphi"),
            "worse_Rphi": sum(1 for r in rows if
                (r.get("vs_baseline") or {}).get("classification") == "worse_Rphi"
                or ((r.get("vs_baseline") or {}).get("classification_float") == "worse_Rphi_float")),
            "full_audited": sum(1 for r in rows if r.get("audit_level") == "full"),
            "structural_fast": sum(1 for r in rows if r.get("audit_level") != "full"),
            "structural_FAIL": sum(1 for r in rows if not r.get("structural_pass")),
            "any_Rphi_le_0": any(Decimal(r["stats_decimal120"]["R_phi"]) <= 0
                                 for r in rows if r.get("stats_decimal120")),
            "any_R2_le_0": any(Decimal(r["stats_decimal120"]["R2"]) <= 0
                               for r in rows if r.get("stats_decimal120")),
        },
        "candidates": rows,
    }
    outp.write_text(json.dumps(a.strip_private(out), indent=1))
    print("WROTE", outp, "total audited:", len(rows), "counts:", out["counts"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
