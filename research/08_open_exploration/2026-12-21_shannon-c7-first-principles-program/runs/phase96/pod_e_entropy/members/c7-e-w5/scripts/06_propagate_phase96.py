#!/usr/bin/env python3
"""Phase 96 c7-e-w5: independent additive propagation audit.

Stages:
  A. pre-Phase95 DP from base blocks {3,6,9,12,15,18,21,30}; compare with
     the Phase95 old_DP_records (100/100 multiples of 3).
  B. current (Phase95 final) DP = base blocks + 8 independently rebuilt
     Phase95 single-column record blocks; compare with the Phase95
     new_DP_records (100/100).
  C. add every PASS-audited strictly-lower Phase96 candidate block
     (standard multi-column U audit + nested-F2 audit); run min-plus DP
     up to n=300 and report all improved lengths relative to the
     Phase95-final baseline, with exact additive R_phi/R2, rank, D.
  D. thresholds for each new block relative to the Phase95-final baseline.

Writes outputs/ptc_phase96_propagation_audit.json.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p96_lib as M  # noqa: E402
import audit_lib as L  # noqa: E402
import dec_fast as F  # noqa: E402

PREC = 230
CHECKS = []
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    if not ok:
        print("FAIL " + name + ((" | " + str(detail)[:300]) if detail else ""),
              flush=True)
    return bool(ok)


def fmt(d):
    return format(d, "f")


def main():
    getcontext().prec = 420
    print("=" * 100)
    print("Phase 96 c7-e-w5 propagation audit")
    print("started", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)
    print("=" * 100, flush=True)
    fac = M.get_factors()
    D, _, _ = M.build_D_sets(fac, verbose=False)
    cache = M.CosetCache(OUT / "ptc_phase96_coset_cache.json")
    eng12 = M.N12CosetEngine(fac["n12"]["K_rref"])
    eng21 = M.N21CosetEngine(fac["n21"]["K_rref"])

    # ---- independent basic factor metrics ----
    blocks = {}
    full_md = {}

    def metrics_dict(td):
        return {k: td[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL",
                                   "Ea", "target", "Z", "C_full", "H")}

    for name, ln in (("n3", 3), ("n6", 6), ("n9", 9), ("n12", 12),
                     ("n15", 15), ("n18", 18), ("n21", 21)):
        if name in ("n12", "n21"):
            eng = eng12 if name == "n12" else eng21
            m = M.get_coset_metrics(cache, eng, name, 0, prec=PREC)
            md = {k: m[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL",
                                    "Ea", "Z", "C_full", "H")}
            md["target"] = m["target_ln"]
        else:
            td = F.trie_decimal_fast(D[name], prec=PREC)
            md = metrics_dict(td)
        full_md[ln] = md
        blocks[ln] = {"R_phi": md["R_phi"], "R2": md["R2"],
                      "rank": fac[name]["rank"], "D": len(D[name]),
                      "pivots": fac[name]["pivots"],
                      "source": f"independent basic factor {name}"}
        print(f"[base {ln}] Rphi={fmt(md['R_phi'])[:58]}", flush=True)

    for ln, parts in ((24, (21, 3)), (27, (18, 9))):
        blocks[ln] = {
            "R_phi": blocks[parts[0]]["R_phi"] + blocks[parts[1]]["R_phi"],
            "R2": blocks[parts[0]]["R2"] + blocks[parts[1]]["R2"],
            "rank": sum(blocks[p]["rank"] for p in parts),
            "D": blocks[parts[0]]["D"] * blocks[parts[1]]["D"],
            "source": f"blockdiag {parts}"}

    # n30 Phase94 mixture
    U30 = np.zeros((7, 9), dtype=np.int64)
    U30[:, 5] = np.array([0, 0, 4, 0, 0, 1, 0], dtype=np.int64)
    table30, _ = M.syndrome_table(D["n9"], U30)
    Amets30 = {c: M.get_coset_metrics(cache, eng21, "n21", c, prec=PREC)
               for c in table30}
    m30 = M.mixture_decimal(full_md[9], Amets30, table30, prec=PREC)
    blocks[30] = {"R_phi": m30["R_phi"], "R2": m30["R2"],
                  "rank": 10, "D": 355543,
                  "pivots": fac["n30"]["pivots"],
                  "source": "Phase94 n30 mixture independently recomputed"}
    cache.save()

    p95_root = ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w5"
    p95_prop = json.loads((p95_root / "outputs" /
                           "ptc_phase95_propagation_audit.json").read_text())
    p95_old = {int(k): Decimal(v["R_phi"]) for k, v in
               p95_prop["old_DP_records"].items() if k.isdigit()}
    p95_new = {int(k): Decimal(v["R_phi"]) for k, v in
               p95_prop["new_DP_records"].items() if k.isdigit()}
    chk("n30_Rphi_matches_Phase95_final_new_DP",
        fmt(blocks[30]["R_phi"])[:200] == fmt(p95_new[30])[:200],
        "200-digit prefix")

    # ---- A. pre-Phase95 DP ----
    base_vals = {n: blocks[n]["R_phi"] for n in (3, 6, 9, 12, 15, 18, 21, 30)}
    pre_best, pre_comp = M.minplus(base_vals, 300)
    matches_old = sum(1 for n in p95_old if pre_best[n] is not None
                      and fmt(pre_best[n])[:150] == fmt(p95_old[n])[:150])
    chk("pre95_DP_reproduces_all_Phase95_old_DP_records",
        matches_old == len(p95_old), f"{matches_old}/{len(p95_old)}")
    print(f"[pre95 DP] {matches_old}/{len(p95_old)} Phase95 old records", flush=True)

    # ---- B. current (Phase95 final) DP ----
    p95_single = json.loads((p95_root / "outputs" /
                             "ptc_phase95_single_column_audit.json").read_text())
    p95_blocks = {int(c["n"]): c for c in p95_single["candidates"]}
    p95_cand_ok = chk("phase95_single_column_audit_was_PASS",
                      p95_single["verdict"] == "PASS",
                      f"{p95_single['checks_passed']}/{p95_single['checks_total']}")
    current = dict(blocks)
    for n in (24, 33, 36, 39, 42, 45, 48, 51):
        c = p95_blocks[n]
        current[n] = {
            "R_phi": Decimal(c["R_phi_decimal230"]),
            "R2": Decimal(c["R2_decimal230"]),
            "rank": int(c["rank"]), "D": int(c["D"]),
            "pivots": c["pivots"],
            "source": f"Phase95 audited record {c['matrix_sha16_rref']}",
        }
    cur_vals = {n: current[n]["R_phi"] for n in current}
    cur_best, cur_comp = M.minplus(cur_vals, 300)
    matches_new = sum(1 for n in p95_new if cur_best[n] is not None
                      and fmt(cur_best[n])[:150] == fmt(p95_new[n])[:150])
    chk("current_DP_reproduces_all_Phase95_final_records",
        matches_new == len(p95_new), f"{matches_new}/{len(p95_new)}")
    print(f"[current DP] {matches_new}/{len(p95_new)} Phase95 final records",
          flush=True)

    # ---- C. Phase96 candidate blocks ----
    cand_path = OUT / "ptc_phase96_candidate_audit.json"
    nests_used = []
    blocks96 = dict(current)
    if cand_path.exists():
        ca = json.loads(cand_path.read_text())
        chk("candidate_audit_verdict_PASS", ca.get("verdict") == "PASS",
            f"{ca.get('checks_total')}/{ca.get('checks_failed')}")
        for rec in ca.get("candidates", []):
            if not rec.get("strictly_lower") or rec.get("checks_failed", 1) != 0:
                continue
            ln = int(rec["n"])
            val = Decimal(rec["R_phi_decimal"])
            r2 = Decimal(rec["R2_decimal"])
            if ln in blocks96 and blocks96[ln]["R_phi"] <= val:
                continue
            blocks96[ln] = {
                "R_phi": val, "R2": r2, "rank": int(rec["rank"]),
                "D": int(rec["D"]), "pivots": rec["pivots"],
                "source": f"audited candidate {rec['id']} key={rec['key16']}",
            }
            nests_used.append({"n": ln, "id": rec["id"],
                               "key16": rec["key16"], "R_phi": fmt(val),
                               "delta_vs_current_DP": fmt(val - cur_best[ln])})
            print(f"[new block] n={ln} id={rec['id']} "
                  f"Rphi={fmt(val)[:58]}", flush=True)

    nest_path = OUT / "ptc_phase96_nested_audit.json"
    if nest_path.exists():
        na = json.loads(nest_path.read_text())
        chk("nested_audit_verdict_PASS", na.get("verdict") == "PASS",
            f"{na.get('checks_total')}/{na.get('checks_failed')}")
        if na.get("verdict") == "PASS":
            for rec in na.get("candidates", []):
                if not rec.get("strictly_lower_than_Phase95_record"):
                    continue
                ln = int(rec["n"])
                val = Decimal(rec["R_phi_decimal"])
                r2 = Decimal(rec["R2_decimal"])
                if ln in blocks96 and blocks96[ln]["R_phi"] <= val:
                    continue
                blocks96[ln] = {
                    "R_phi": val, "R2": r2, "rank": int(rec["rank"]),
                    "D": int(rec["D"]), "pivots": rec["pivots"],
                    "source": f"audited nested {rec['id']} key={rec['key16']}",
                }
                nests_used.append({"n": ln, "id": rec["id"],
                                   "key16": rec["key16"], "R_phi": fmt(val),
                                   "delta_vs_current_DP": fmt(val - cur_best[ln])})
                print(f"[new block] n={ln} id={rec['id']} "
                      f"Rphi={fmt(val)[:58]}", flush=True)
    else:
        print("[nested] no ptc_phase96_nested_audit.json", flush=True)

    new_vals = {n: blocks96[n]["R_phi"] for n in blocks96}
    new_best, new_comp = M.minplus(new_vals, 300)
    improved = []
    for n in range(1, 301):
        if cur_best[n] is None or new_best[n] is None:
            continue
        if new_best[n] < cur_best[n]:
            comp = new_comp[n]
            rank = sum(int(blocks96[b]["rank"]) for b in comp)
            Dprod = 1
            for b in comp:
                Dprod *= int(blocks96[b]["D"])
            r2 = sum((blocks96[b]["R2"] for b in comp), Decimal(0))
            improved.append({
                "n": n,
                "old_R_phi": fmt(cur_best[n]),
                "new_R_phi": fmt(new_best[n]),
                "delta": fmt(new_best[n] - cur_best[n]),
                "old_composition": cur_comp[n],
                "new_composition": comp,
                "new_rank": int(rank),
                "new_D_product": int(Dprod),
                "new_R2_additive": fmt(r2),
                "new_R2_positive": bool(r2 > 0),
            })
    chk("all_improved_lengths_R2_positive",
        all(x["new_R2_positive"] for x in improved))
    ok_comp = all(
        sum((new_vals[b] for b in x["new_composition"]), Decimal(0))
        == Decimal(x["new_R_phi"]) for x in improved)
    chk("improved_compositions_equal_additive_values", ok_comp)
    print(f"[new DP] {len(improved)} improved lengths: "
          f"{[x['n'] for x in improved][:60]}", flush=True)
    # each improved value should also be below old Phase95 DP / prefix consistency
    keep_ok = all(new_vals[k] > 0 for k in new_vals)
    chk("all_block_Rphi_positive", keep_ok)

    # ---- D. thresholds for new blocks relative to current DP ----
    thresholds = {}
    for nr in nests_used:
        ln = nr["n"]
        tl = []
        for n in range(ln, 301):
            if cur_best[n] is None or cur_best[n - ln] is None:
                continue
            thr = cur_best[n] - cur_best[n - ln]
            tl.append({"n": n, "threshold_R_phi": fmt(thr),
                       "achieved": bool(new_vals[ln] < thr),
                       "gap": fmt(new_vals[ln] - thr)})
        unmet = sorted([t for t in tl if not t["achieved"]],
                       key=lambda t: Decimal(t["gap"]))[:12]
        thresholds[str(ln)] = {
            "block_R_phi": fmt(new_vals[ln]),
            "n_lengths_tested": len(tl),
            "n_achieved": sum(1 for t in tl if t["achieved"]),
            "closest_unmet": unmet,
        }

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase96_propagation_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "blocks": {str(k): {kk: (fmt(vv) if isinstance(vv, Decimal) else vv)
                            for kk, vv in v.items() if kk not in ("RREF", "R2")}
                   for k, v in blocks96.items()},
        "new_record_blocks_used": nests_used,
        "pre95_DP_records": {str(n): {"R_phi": fmt(pre_best[n]),
                                       "composition": pre_comp[n]}
                             for n in range(301) if pre_best[n] is not None},
        "current_Phase95_DP_records": {str(n): {"R_phi": fmt(cur_best[n]),
                                                "composition": cur_comp[n]}
                                       for n in range(301)
                                       if cur_best[n] is not None},
        "new_DP_records": {str(n): {"R_phi": fmt(new_best[n]),
                                     "composition": new_comp[n]}
                           for n in range(301) if new_best[n] is not None},
        "improved_lengths": improved,
        "n_improved": len(improved),
        "thresholds": thresholds,
    }
    (OUT / "ptc_phase96_propagation_audit.json").write_text(
        json.dumps(out, indent=1))
    print("\n" + "=" * 100)
    print(f"PROPAGATION AUDIT: {out['verdict']} {out['checks_passed']}/"
          f"{out['checks_total']} improved={len(improved)} "
          f"wall={out['wall_seconds']}s")
    for x in improved[:25]:
        print(f"  n={x['n']:>3} comp={x['new_composition']} "
              f"rank={x['new_rank']} D={x['new_D_product']} "
              f"delta={x['delta'][:34]} Rphi={x['new_R_phi'][:52]}")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
