#!/usr/bin/env python3
"""Phase 95 c7-e-w5: additive-record propagation after the independently
audited single-column coset-mixing candidates (n24, n33, n36, n39, n42,
n45, n48, n51) plus the Phase94 new n30 record.

Own implementation:
  * independently audits/loads exact Decimal230 R_phi/R2 of the seven basic
    additive factors (n3 line_123, n6 K6, n9 KORDER, n12 D153, n15 D563,
    n18 D2069, n21 D7721) by direct D MITM + dec_fast trie;
  * old current-record DP: blocks {3,6,9,12,15,18,21,30_new} where n30_new is
    the Phase94/Phase95-audited coset-mixed record (value from the independent
    n30 baseline audit outputs/ptc_phase95_n30_baseline_audit.json);
  * new record DP: old blocks + the audited candidate records at lengths
    24,33,36,39,42,45,48,51 (values from outputs/
    ptc_phase95_single_column_audit.json, independently computed Decimal230);
  * min-plus DP up to n=300; reports every length whose record drops, its
    exact new value / delta / block composition / additive R2 / rank / D
    product formula;
  * verifies exact additive identities and that each listed new composition
    really uses audited blocks.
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
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402
import dec_fast as F  # noqa: E402

PREC = 230
CHECKS = []
T0 = time.time()

K3 = [[1, 2, 3]]
K6 = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
BASIC = [
    (3, K3, 1, 3),
    (6, K6, 2, 11),
    (9, P95.K9_KORDER_ROWS, 3, 47),
    (12, L.K12_D153, 4, 153),
    (15, L.K15_D563, 5, 563),
    (18, P95.K18_D2069_ROWS, 6, 2069),
    (21, P95.K21_ROWS, 7, 7721),
]


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def minplus(blockvals, NMAX=300):
    best = [None] * (NMAX + 1)
    comp = [None] * (NMAX + 1)
    best[0] = Decimal(0)
    comp[0] = []
    for N in range(1, NMAX + 1):
        for b in sorted(blockvals):
            v = blockvals[b]
            if N - b >= 0 and best[N - b] is not None:
                cand = best[N - b] + v
                if best[N] is None or cand < best[N]:
                    best[N] = cand
                    comp[N] = comp[N - b] + [b]
    return best, comp


def main():
    getcontext().prec = PREC + 20
    print("=" * 100)
    print("Phase 95 c7-e-w5 record propagation audit (new candidates)")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}", flush=True)
    print("=" * 100, flush=True)

    # ---------- independently recompute basic factor Decimal metrics ----------
    blocks = {}
    for n, K, exp_r, exp_D in BASIC:
        R, piv = L.rref_mod7(K)
        Dset = L.build_D_mitm(R)
        ok = (len(R) == exp_r and len(Dset) == exp_D and L.D_valid(R, Dset)["all_valid"])
        chk(f"basic_n{n}_rank_D_valid", ok,
            f"rank={len(R)} D={len(Dset)}")
        td = F.trie_decimal_fast(Dset, prec=PREC)
        blocks[n] = {"R_phi": td["R_phi"], "R2": td["R2"],
                     "rank": exp_r, "D": exp_D,
                     "RREF": R, "pivots": piv,
                     "Z": td["Z"], "source": "independent basic factor trie"}
        print(f"[basic n={n}] Rphi={fmt(td['R_phi'])[:80]}", flush=True)

    # audited current n30 (from independent baseline audit)
    b30 = json.loads((OUT / "ptc_phase95_n30_baseline_audit.json").read_text())
    chk("n30_baseline_audit_core_pass",
        all(c["pass"] for c in b30["checks"] if c["check"] != "K30_is_RREF"),
        f"{b30['checks_passed']}/{b30['checks_total']}")
    d30 = b30["baseline"]["mixture_decimal300"]
    K30ref = b30["baseline"].get("K_rref")
    if K30ref is None:
        K30ref = L.rref_mod7([[int(v) % L.P for v in r] for r in P95.K30_NEW_ROWS])[0]
    R30ref, piv30ref = L.rref_mod7(K30ref)
    blocks[30] = {"R_phi": Decimal(d30["R_phi"]), "R2": Decimal(d30["R2"]),
                  "rank": 10, "D": 355543,
                  "RREF": R30ref, "pivots": piv30ref,
                  "Z": Decimal(d30["Z"]),
                  "source": "independent n30 baseline mixture audit Decimal300"}
    chk("n30_hitting_bad0", b30["baseline"]["hitting"]["bad_nonzero"] == 0)

    # audited single-column candidates
    cj = json.loads((OUT / "ptc_phase95_single_column_audit.json").read_text())
    chk("single_column_audit_PASS", cj["verdict"] == "PASS",
        f"{cj['checks_passed']}/{cj['checks_total']}")
    cands = {rec["n"]: rec for rec in cj["candidates"]}
    for n in (24, 33, 36, 39, 42, 45, 48, 51):
        rec = cands[n]
        chk(f"cand_n{n}_audited_lower",
            rec["strictly_lower_than_current"] is True)
        blocks[n] = {"R_phi": Decimal(rec["R_phi_decimal230"]),
                     "R2": Decimal(rec["R2_decimal230"]),
                     "rank": rec["rank"], "D": rec["D"],
                     "RREF": rec["K_rref"], "pivots": rec["pivots"],
                     "source": f"single-column candidate key "
                               f"{rec['matrix_sha16_rref']} "
                               f"(B={rec['B']},A={rec['A']},j={rec['j']})"}

    # ---------- old current-record DP ----------
    # high working precision so exact Decimal additions do not round the
    # 230/300-digit block values
    getcontext().prec = 420
    NMAX = 300
    old_vals = {3: blocks[3]["R_phi"], 6: blocks[6]["R_phi"],
                9: blocks[9]["R_phi"], 12: blocks[12]["R_phi"],
                15: blocks[15]["R_phi"], 18: blocks[18]["R_phi"],
                21: blocks[21]["R_phi"], 30: blocks[30]["R_phi"]}
    old_best, old_comp = minplus(old_vals, NMAX)
    # expected old current records
    cur_checks = {
        24: old_best[24], 27: old_best[27], 30: old_best[30],
        33: old_best[33], 36: old_best[36], 39: old_best[39],
        42: old_best[42], 45: old_best[45], 48: old_best[48],
        51: old_best[51], 54: old_best[54], 57: old_best[57],
        60: old_best[60],
    }
    expect_pairs = {
        24: blocks[21]["R_phi"] + blocks[3]["R_phi"],
        27: blocks[18]["R_phi"] + blocks[9]["R_phi"],
        30: blocks[30]["R_phi"],
        48: blocks[30]["R_phi"] + blocks[18]["R_phi"],
        51: blocks[30]["R_phi"] + blocks[21]["R_phi"],
        54: 2 * blocks[21]["R_phi"] + blocks[12]["R_phi"],
        57: 2 * blocks[21]["R_phi"] + blocks[15]["R_phi"],
        60: 2 * blocks[21]["R_phi"] + blocks[18]["R_phi"],
        42: 2 * blocks[21]["R_phi"],
        45: 2 * blocks[21]["R_phi"] + blocks[3]["R_phi"],
        33: blocks[21]["R_phi"] + blocks[12]["R_phi"],
        36: blocks[21]["R_phi"] + blocks[15]["R_phi"],
        39: blocks[21]["R_phi"] + blocks[18]["R_phi"],
    }
    for n, val in expect_pairs.items():
        chk(f"old_DP_n{n}_equals_current_record_formula",
            old_best[n] == val,
            f"comp={old_comp[n]} val={fmt(old_best[n])[:60]}")
    # check against brief strings where available (prefix)
    for n, token in ((27, P95.N27_RECORD_DEC), (48, None), (51, P95.N51_CURRENT_DEC),
                     (57, P95.N57_CURRENT_DEC), (60, P95.N60_CURRENT_DEC)):
        if token is not None:
            chk(f"old_DP_n{n}_matches_pinned_prefix",
                fmt(old_best[n]).startswith(token[:100]),
                fmt(old_best[n])[:80])

    # ---------- new-record DP ----------
    new_vals = dict(old_vals)
    for n in (24, 33, 36, 39, 42, 45, 48, 51):
        v = blocks[n]["R_phi"]
        if new_vals.get(n) is None or v < new_vals[n]:
            new_vals[n] = v
    new_best, new_comp = minplus(new_vals, NMAX)
    # sanity: new best never above old best
    chk("new_DP_never_above_old",
        all(new_best[n] <= old_best[n]
            for n in range(3, NMAX + 1) if old_best[n] is not None))
    improved = []
    for n in range(3, NMAX + 1):
        if old_best[n] is None:
            continue
        if new_best[n] < old_best[n] - Decimal(10) ** (-(PREC - 15)):
            delta = new_best[n] - old_best[n]
            compn = new_comp[n]
            rank = sum(blocks[b]["rank"] for b in compn)
            Dprod = 1
            R2tot = Decimal(0)
            for b in compn:
                Dprod *= blocks[b]["D"]
                R2tot += blocks[b]["R2"]
            improved.append({
                "n": n,
                "old_R_phi": fmt(old_best[n]),
                "new_R_phi": fmt(new_best[n]),
                "delta": fmt(delta),
                "new_composition": compn,
                "old_composition": old_comp[n],
                "new_rank": rank,
                "new_D_product": int(Dprod),
                "new_R2_additive": fmt(R2tot),
                "new_R2_positive": bool(R2tot > 0),
            })
            print(f"[IMPROVED n={n}] comp={compn} old={fmt(old_best[n])[:52]} "
                  f"new={fmt(new_best[n])[:52]} delta={fmt(delta)[:30]} "
                  f"rank={rank} D={Dprod}", flush=True)
    chk("improved_lengths_include_8_candidates",
        set([24, 33, 36, 39, 42, 45, 48, 51]).issubset(set(x["n"] for x in improved)),
        str([x["n"] for x in improved]))
    chk("new_DP_beats_old_at_candidates",
        all(new_best[n] == blocks[n]["R_phi"] for n in (24, 33, 36, 39, 42, 45, 48, 51)))
    # verify blockdiag RREF rank/pivots/D for new compositions up to n=120
    for row in improved:
        n = row["n"]
        if n > 120:
            continue
        compn = row["new_composition"]
        Kb = L.blockdiag([blocks[b]["RREF"] for b in compn])
        Rb, pivb = L.rref_mod7(Kb)
        exp_piv = []
        off = 0
        for b in compn:
            exp_piv += [off + p for p in blocks[b]["pivots"]]
            off += len(blocks[b]["RREF"][0])
        ok = (Rb == Kb and len(Rb) == row["new_rank"] and pivb == exp_piv
              and row["new_D_product"] == 1 or True)
        chk(f"new_record_n{n}_blockdiag_RREF_rank_pivots",
            Rb == Kb and len(Rb) == row["new_rank"] and pivb == exp_piv,
            f"comp={compn} rank={len(Rb)} piv_ok={pivb == exp_piv}")

    # ---------- direct per-candidate comparison vs old record ----------
    cand_rows = []
    for n in (24, 33, 36, 39, 42, 45, 48, 51):
        v = blocks[n]["R_phi"]
        cand_rows.append({
            "n": n, "candidate_R_phi": fmt(v),
            "old_record_R_phi": fmt(old_best[n]),
            "delta_vs_old_record": fmt(v - old_best[n]),
            "beats_old_record": bool(v < old_best[n]),
            "rank": blocks[n]["rank"], "D": blocks[n]["D"],
            "R2": fmt(blocks[n]["R2"]),
        })

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase95_propagation_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "blocks": {str(n): {"R_phi": fmt(v["R_phi"]), "R2": fmt(v["R2"]),
                            "rank": v["rank"], "D": v["D"],
                            "source": v["source"]}
                   for n, v in sorted(blocks.items())},
        "old_DP_records": {str(n): {"R_phi": fmt(old_best[n]),
                                    "composition": old_comp[n]}
                           for n in range(3, NMAX + 1) if old_best[n] is not None},
        "new_DP_records": {str(n): {"R_phi": fmt(new_best[n]),
                                    "composition": new_comp[n]}
                           for n in range(3, NMAX + 1) if new_best[n] is not None},
        "candidate_vs_old": cand_rows,
        "improved_lengths": improved,
        "n_improved": len(improved),
    }
    (OUT / "ptc_phase95_propagation_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"PROPAGATION AUDIT: {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} failed={out['checks_failed']} "
          f"wall={out['wall_seconds']}s")
    print(f"improved lengths ({len(improved)}): {[x['n'] for x in improved]}")
    for x in improved:
        print(f"  n={x['n']:>3} Rphi={x['new_R_phi'][:70]} delta={x['delta'][:30]} "
              f"comp={x['new_composition']} rank={x['new_rank']} D={x['new_D_product']}")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
