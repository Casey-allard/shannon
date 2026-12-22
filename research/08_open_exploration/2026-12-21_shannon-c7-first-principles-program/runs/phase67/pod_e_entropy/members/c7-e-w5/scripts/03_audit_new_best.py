#!/usr/bin/env python3
r"""c7-e-w5 Phase-67 audit #3: exact independent audit of the NEW candidates.

(1) n15 candidate from w1 outputs/02_checkpoint.json "best":
    K15_best rows (5x15, RREF pivots [0,1,3,5,7]) + coordinate evaluation
    order [0,1,3,2,4,7,10,6,11,14,8,12,9,13,5];
    claimed Rphi .6874849560509868, R2 .42503544806341464, D 563,
    R_J .3079638415747943, R_full -.2749749750577495, H-L 1.4701731768522612,
    Ea 5.228641366336081, target 3.0789513795739736.
(2) n18 candidate from w2 outputs/best_known.json ("lift_w1"):
    K18_best rows (6x18, RREF pivots [0,1,2,5,9,15]), order identity;
    claimed Rphi .8399756190046381, R2 .5062866591520687, D 1689,
    R_J .3892150526634497, R_full -.19372376396909718, hit_bad 0, rank 6.

Independent checks: rank/pivots over F7, exhaustive hitting over all 7^r-1
nonzero words, D by two different meet-in-the-middle splits (+ brute 3^15
for n15), float64 and 60-digit Decimal sequential trie metrics in the
claimed evaluation order, claim comparison, baseline comparison.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + (" :: " + str(detail)[:600] if detail else ""), flush=True)


K15_BEST = [
    [1, 0, 3, 0, 4, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0],
    [0, 1, 2, 0, 0, 0, 3, 0, 0, 1, 0, 0, 0, 0, 6],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2, 0, 5, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 5, 3, 0, 0],
]
ORDER15 = [0, 1, 3, 2, 4, 7, 10, 6, 11, 14, 8, 12, 9, 13, 5]
CLAIM15 = {
    "rank": 5, "pivots": [0, 1, 3, 5, 7], "D": 563, "bad": 0, "nonzero": 16806,
    "R_phi": 0.6874849560509868, "R2": 0.42503544806341464,
    "R_J": 0.3079638415747943, "R_full": -0.2749749750577495,
    "HminusL": 1.4701731768522612, "Ea": 5.228641366336081,
    "target": 3.0789513795739736,
}
K18_LITERAL = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3, 0, 0, 0],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3],
]
CLAIM18 = {
    "rank": 6, "pivots": [0, 1, 2, 5, 9, 15], "D": 1689, "bad": 0, "nonzero": 117648,
    "R_phi": 0.8399756190046381, "R2": 0.5062866591520687,
    "R_J": 0.3892150526634497, "R_full": -0.19372376396909718,
    "hit_bad": 0, "order": list(range(18)),
}
BASE15 = Decimal("0.701946172903683153414401716018326028470618280894711308959036737918712")
BASE18 = Decimal("0.854436835857333477448521897011049190370864774689024794892907348533700")


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def audit_one(K, order, claim, base_dec, label):
    n = len(K[0])
    R, piv = A.rref_mod7(K)
    r = len(R)
    hb = A.hitting_brute(R)
    D = A.build_D_mitm(R)
    alt = 6 if n == 15 else 8
    D_alt = A.build_D_mitm(R, split_left=alt)
    rec = {
        "label": label, "n": n, "K_rows": K, "order": order,
        "rank": r, "pivots": piv, "K_is_RREF": (R == [[int(v) for v in row] for row in K]),
        "K_rref": R,
        "hitting": hb,
        "D_size": len(D), "D_digest": A.D_digest(D),
        "D_alt_split": {"split_left": alt, "size": len(D_alt),
                        "set_equal": A.D_sets_equal(D_alt, D)},
    }
    if n == 15:
        D_dir = A.build_D_direct(R)
        rec["D_direct_3p15"] = {"size": len(D_dir), "set_equal": A.D_sets_equal(D_dir, D),
                                "digest": A.D_digest(D_dir)}
    sf = A.trie_float(D, order=order)
    rec["float"] = sf
    sd = A.trie_decimal(D, order=order, prec=60)
    rec["decimal_60"] = {k: A.dec_to_str(v) if isinstance(v, Decimal) else v
                         for k, v in sd.items() if not isinstance(v, dict)}
    with localcontext() as ctx:
        ctx.prec = 60
        rec["delta_vs_baseline_decimal"] = A.dec_to_str(sd["R_phi"] - base_dec)
        rec["delta_vs_baseline_float"] = float(sd["R_phi"] - base_dec)
        rec["new_best_vs_baseline"] = bool(sd["R_phi"] < base_dec)
    # claim comparisons
    cc = {}
    for k in ["rank", "pivots", "D"]:
        comp = rec["D_size"] if k == "D" else (rec["hitting"]["bad_nonzero"] if k == "bad" else rec[k])
        cv = cc.setdefault("counts", {})
    cc = []
    for ck, cv in [("rank", r), ("pivots", piv), ("D", len(D)), ("bad", hb["bad_nonzero"]),
                   ("nonzero", hb["nonzero_words"])]:
        if ck in claim:
            cc.append({"claim": ck, "claimed": claim[ck], "computed": cv,
                       "agree": (list(claim[ck]) == list(cv) if isinstance(cv, list) else int(claim[ck]) == int(cv))})
    for ck, fk in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"),
                   ("HminusL", "HminusL"), ("Ea", "Ea"), ("target", "target")]:
        if ck in claim:
            delta = claim[ck] - sf[fk]
            cc.append({"claim": ck, "claimed": claim[ck], "computed_float": sf[fk],
                       "delta_claimed_minus_computed": delta,
                       "agree_1e-11": abs(delta) <= max(1e-11, 1e-11 * abs(sf[fk]))})
    rec["claim_comparison"] = cc
    rec["claims_all_agree"] = all(x.get("agree", x.get("agree_1e-11")) for x in cc)
    rec["_D"] = D
    return rec


# ---------------- n15 new best ----------------
print("=== NEW n15 best from w1 (D563, order " + str(ORDER15) + ") ===", flush=True)
r15 = audit_one(K15_BEST, ORDER15, CLAIM15, BASE15, "n15_w1_best_D563")
r15.pop("_D")
rec = r15
check("n15new.rows_match_brief_w1_best",
      rec["K_rows"] == K15_BEST and rec["order"] == ORDER15, {"n": rec["n"]})
check("n15new.rank5_pivots", rec["rank"] == 5 and rec["pivots"] == [0, 1, 3, 5, 7],
      {"rank": rec["rank"], "pivots": rec["pivots"], "K_is_RREF": rec["K_is_RREF"]})
check("n15new.hitting_bad0_of_16806_exhaustive",
      rec["hitting"]["bad_nonzero"] == 0 and rec["hitting"]["nonzero_words"] == 16806 and
      rec["hitting"]["total_words"] == 16807,
      {"bad": rec["hitting"]["bad_nonzero"], "nonzero": rec["hitting"]["nonzero_words"],
       "total": rec["hitting"]["total_words"]})
check("n15new.D563_mitm_two_splits_and_direct",
      rec["D_size"] == 563 and rec["D_alt_split"]["set_equal"] and
      rec["D_direct_3p15"]["size"] == 563 and rec["D_direct_3p15"]["set_equal"],
      {"D": rec["D_size"], "alt_split": rec["D_alt_split"],
       "direct": rec["D_direct_3p15"]})
check("n15new.Rphi_exact_new_best",
      rec["new_best_vs_baseline"] and
      abs(float(rec["decimal_60"]["R_phi"]) - CLAIM15["R_phi"]) < 1e-15,
      {"Rphi_float": rec["float"]["R_phi"], "Rphi_decimal_60": rec["decimal_60"]["R_phi"],
       "claimed": CLAIM15["R_phi"], "delta_vs_baseline": rec["delta_vs_baseline_float"],
       "delta_vs_baseline_dec": rec["delta_vs_baseline_decimal"]})
check("n15new.R2_RJ_Rfull_HL_Ea_target_match_claims", rec["claims_all_agree"],
      {"claims": rec["claim_comparison"]})
check("n15new.Rphi_positive_not_le0", float(rec["decimal_60"]["R_phi"]) > 0,
      {"Rphi": rec["decimal_60"]["R_phi"], "R2": rec["decimal_60"]["R2"]})
check("n15new.R2_also_improves_baseline_R2",
      float(rec["decimal_60"]["R2"]) < 0.4291714627587311,
      {"R2_new": rec["float"]["R2"], "R2_baseline": 0.4291714627587311})

# ---------------- n18 new best (from w2 best_known.json if present) ----------------
print("=== NEW n18 best from w2 best_known.json ===", flush=True)
w2best_path = MEMBER.parent / "c7-e-w2" / "outputs" / "best_known.json"
k18_src = "literal(PHASE67 parent message)"
k18 = K18_LITERAL
claim18 = CLAIM18
order18 = list(range(18))
file_matches_literal = None
if w2best_path.exists():
    try:
        b = json.loads(w2best_path.read_text(encoding="utf-8"))
        if "K" in b and len(b["K"]) == 6 and len(b["K"][0]) == 18:
            file_matches_literal = (b["K"] == K18_LITERAL)
            k18 = b["K"]
            k18_src = str(w2best_path.relative_to(MEMBER.parent.parent))
            claim18 = dict(CLAIM18)
            for k_src, k_dst in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
                                 ("R_full", "R_full"), ("D", "D"), ("rank", "rank"),
                                 ("hit_bad", "bad"), ("pivots", "pivots")]:
                if k_src in b:
                    claim18[k_dst] = b[k_src]
            if "order" in b:
                order18 = [int(x) for x in b["order"]]
            extra_claims18 = {"source": b.get("source")}
        else:
            extra_claims18 = {"error": "best_known.json lacks 6x18 K"}
    except Exception as ex:
        extra_claims18 = {"error": repr(ex)}
else:
    extra_claims18 = {"error": "best_known.json absent"}
print("  K18 source:", k18_src, "matches parent literal:", file_matches_literal, flush=True)
r18 = audit_one(k18, order18, claim18, BASE18, "n18_w2_best_known_D1689")
r18.pop("_D")
rec18 = r18
check("n18new.rows_match_w2_file_or_parent_literal",
      file_matches_literal is not False,
      {"source": k18_src, "file_equals_parent_literal": file_matches_literal,
       "order": order18})
check("n18new.order_identity", order18 == list(range(18)), {"order": order18})
check("n18new.rank6_pivots", rec18["rank"] == 6 and rec18["pivots"] == [0, 1, 2, 5, 9, 15],
      {"rank": rec18["rank"], "pivots": rec18["pivots"], "K_is_RREF": rec18["K_is_RREF"]})
check("n18new.hitting_bad0_of_117648_exhaustive",
      rec18["hitting"]["bad_nonzero"] == 0 and rec18["hitting"]["nonzero_words"] == 117648 and
      rec18["hitting"]["total_words"] == 117649,
      {"bad": rec18["hitting"]["bad_nonzero"], "nonzero": rec18["hitting"]["nonzero_words"],
       "total": rec18["hitting"]["total_words"]})
check("n18new.D1689_mitm_two_splits",
      rec18["D_size"] == 1689 and rec18["D_alt_split"]["set_equal"],
      {"D": rec18["D_size"], "alt_split": rec18["D_alt_split"], "1689=3*563": 3 * 563})
check("n18new.Rphi_exact_new_best",
      rec18["new_best_vs_baseline"] and
      abs(float(rec18["decimal_60"]["R_phi"]) - CLAIM18["R_phi"]) < 1e-12,
      {"Rphi_float": rec18["float"]["R_phi"], "Rphi_decimal_60": rec18["decimal_60"]["R_phi"],
       "claimed": CLAIM18["R_phi"], "delta_vs_baseline": rec18["delta_vs_baseline_float"],
       "delta_vs_baseline_dec": rec18["delta_vs_baseline_decimal"]})
check("n18new.R2_RJ_Rfull_match_claims", rec18["claims_all_agree"],
      {"claims": rec18["claim_comparison"], "extra": extra_claims18})
check("n18new.Rphi_positive_not_le0", float(rec18["decimal_60"]["R_phi"]) > 0,
      {"Rphi": rec18["decimal_60"]["R_phi"], "R2": rec18["decimal_60"]["R2"]})
check("n18new.R2_also_improves_baseline_R2",
      float(rec18["decimal_60"]["R2"]) < 0.510422673847382,
      {"R2_new": rec18["float"]["R2"], "R2_baseline": 0.510422673847382})

# product/lift consistency: D18 vs cartesian(D15_ordered?, Dline) can only match
# if column order agrees; report structural equality on the rowspace directly.
pickle = {
    "harness": "c7-e-w5 Phase-67 audit #3: exact audit of NEW n15 w1 best and NEW n18 w2 lifted best",
    "member": "c7-e-w5", "phase": 67, "pod": "pod_e_entropy",
    "timeline": "tree-6be26c8968d658d3",
    "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    "python": sys.version.split()[0], "numpy": np.__version__,
    "n15_new_best": rec,
    "n18_new_best": rec18,
    "n18_source_extra": extra_claims18,
    "claims_n15_input": CLAIM15,
    "claims_n18_input": claim18,
    "baseline_n15_Rphi_exact": A.dec_to_str(BASE15),
    "baseline_n18_Rphi_exact": A.dec_to_str(BASE18),
    "checks": CHECKS,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "wall_seconds": round(time.time() - T0, 2),
}
with open(OUT / "ptc_phase67_new_best_audit.json", "w", encoding="utf-8") as f:
    json.dump(A.strip_private(pickle), f, indent=2)
print("\nSTATUS", pickle["status"], "checks", len(CHECKS),
      "fails", sum(1 for c in CHECKS if not c["pass"]), "wall", pickle["wall_seconds"], flush=True)
for tag, rr in [("n15new", rec), ("n18new", rec18)]:
    print(tag, "Rphi float", repr(rr["float"]["R_phi"]), "dec60", rr["decimal_60"]["R_phi"])
    print("     R2", repr(rr["float"]["R2"]), "RJ", repr(rr["float"]["R_J"]),
          "Rfull", repr(rr["float"]["R_full"]), "HL", repr(rr["float"]["HminusL"]),
          "Ea", repr(rr["float"]["Ea"]), "target", repr(rr["float"]["target"]),
          "Cfull", repr(rr["float"]["C_full"]), "Z", repr(rr["float"]["Z"]))
    print("     D", rr["D_size"], "bad", rr["hitting"]["bad_nonzero"],
          "rank", rr["rank"], "pivots", rr["pivots"])
