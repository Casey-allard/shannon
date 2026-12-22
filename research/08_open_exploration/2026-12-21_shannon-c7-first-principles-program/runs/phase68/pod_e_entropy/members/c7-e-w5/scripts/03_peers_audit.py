#!/usr/bin/env python3
r"""c7-e-w5 Phase-68 audit #3: scan sibling outputs (w1..w4, pod lead) for
candidate matrices for n in {6,9,15,21,24}, independently re-evaluate every
distinct candidate (rref/rank/pivots, exhaustive hitting, two-split MITM D,
float64 prefix-trie metrics, 70-digit Decimal for new-record candidates),
check blockdiag/additivity against the brief factors where the rowspace
matches, and compare every embedded numeric claim with the computed values.

Usage: python3 -B -W error scripts/03_peers_audit.py
Writes outputs/03_peers_audit.json
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

POD = MEMBER.parent
PHASE68 = POD.parent
RUNS = PHASE68.parent
PEER_DIRS = [POD / "members" / x for x in ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-e-w4", "c7-pod-e"]]
PEER_ROOTS = PEER_DIRS + [POD]

DIMS = (6, 9, 15, 21, 24)
EXP_RANK = {6: 2, 9: 3, 15: 5, 21: 7, 24: 8}
# Old (pre-Phase-68) record values to compare against (brief float values)
OLD_RECORD = {
    15: 0.6874849560509868,   # n15 D563 (factor baseline in brief)
    21: 0.9887710714387481,   # current n21 record (D153 (+) C1)
    24: 1.1181765605792,      # current n24 record D153^2 (brief)
}
OLD_RECORD_DEC = {
    21: Decimal("0.9887710714387452451259041686"),
    24: Decimal("1.118176560579230411326145180"),
}
# Exact additive Decimal values of the brief factor records (70-digit audit)
BRIEF_PRODUCT_ADDITIVE = {
    21: Decimal("0.9843323603923443434506983070"),
    24: Decimal("1.1171677472001163588542055595"),
}

STAT_KEYS = {
    "rphi": ["rphi", "r_phi", "r_phibest", "bestrphi", "rphibest", "bestr_phi", "rphinew"],
    "r2": ["r2", "r_2", "r2best", "bestr2"],
    "rj": ["rj", "r_j", "rjbest", "bestrj"],
    "rfull": ["rfull", "r_full", "rfullbest", "bestrfull"],
    "hminusl": ["hminusl", "h_minus_l", "hl", "h_l", "hminuslbest", "h_minus_l_best"],
    "ea": ["ea", "e_a", "eabest", "e_a_best"],
    "target": ["target", "targetbest", "target_best"],
    "cfull": ["cfull", "c_full", "cfullbest", "c_full_best"],
    "z": ["z", "zbest", "z_best"],
}
COUNT_KEYS = {
    "rank": ["rank", "rankbest", "rank_best"],
    "d": ["d", "dsize", "dsizemitm", "dsizedirect", "dsizedirectmitm", "dsizeproduct",
          "dsizealt", "dsizebest", "dunique", "dexpectedproduct", "dproduct",
          "d_count", "d_size", "d_size_best"],
    "bad": ["bad", "badnonzero", "hitbad", "hittingbad", "badnz", "badcount",
            "hittingbadbruteallnonzero", "hittingbadallnonzero", "hittingbadnonzero"],
    "nonzero": ["nonzero", "nonzerowords", "nonzerototal", "hittingnonzerototal",
                "hittingnonzerowords"],
}
PERM_KEYS = ["perm", "permutation", "order", "colorder", "coordorder", "evalorder", "reorder"]
NESTED_KEYS = {"metrics", "stats", "summary", "result", "results", "values", "claim",
               "claims", "score", "scores", "objective", "evaluation", "measures",
               "numbers", "statistics", "data", "fullproductdtrie", "statsfloat",
               "statsref", "statsscalarref", "additivemetrics", "additiveprediction",
               "additivedecimal70", "hittingbrute", "hitting", "hittingstructural",
               "briefpredicted", "briefexpected", "expectedadditive", "fulltrie",
               "fullproductlevels", "trie"}
FLOAT_RE = re.compile(r"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")


def is_int_scalar(x):
    return isinstance(x, int) and not isinstance(x, bool)


def as_matrix(obj, n):
    if not isinstance(obj, list) or len(obj) == 0 or len(obj) > 12:
        return None
    if not all(isinstance(row, list) and len(row) == n for row in obj):
        return None
    if not all(all(is_int_scalar(v) for v in row) for row in obj):
        return None
    return [[int(v) for v in row] for row in obj]


def norm_key(k):
    return "".join(ch for ch in str(k).lower() if ch.isalnum())


def find_candidates(obj, path="$", ancestors=()):
    if isinstance(obj, dict):
        anc = ancestors + (obj,)
        for k, v in obj.items():
            yield from find_candidates(v, f"{path}.{k}", anc)
    elif isinstance(obj, list):
        if obj and all(isinstance(v, list) for v in obj):
            for n in DIMS:
                m = as_matrix(obj, n)
                if m is not None:
                    yield (path, m, ancestors)
                    break
        for i, v in enumerate(obj):
            if isinstance(v, (dict, list)):
                yield from find_candidates(v, f"{path}[{i}]", ancestors)


def collect_claims(ancestors, n):
    """Collect metrics/count/perm/pivot claims from the nearest enclosing dict
    and nested metric dicts (nearest first; first canonical key wins)."""
    claims = {}

    def add(canon, typ, val, key):
        if canon not in claims:
            claims[canon] = (typ, val, key)

    def visit(d, depth, path_keys):
        if not isinstance(d, dict) or depth < 0:
            return
        for k, v in d.items():
            nk = norm_key(k)
            if isinstance(v, bool):
                continue
            if isinstance(v, (int, float)):
                for canon, names in STAT_KEYS.items():
                    if nk in names:
                        add(canon, "stat", float(v), k)
                for canon, names in COUNT_KEYS.items():
                    if nk in names:
                        add(canon, "count", int(v), k)
            elif isinstance(v, str) and FLOAT_RE.match(v.strip()):
                for canon, names in STAT_KEYS.items():
                    if nk in names:
                        add(canon, "stat", float(v), k)
                    if canon == "rphi" and nk in ("rphidec", "rphidecimal", "rphidec70",
                                                  "rphidecimal70"):
                        add(canon, "stat", float(v), k)
            elif isinstance(v, list) and all(is_int_scalar(x) for x in v):
                if nk in PERM_KEYS and len(v) == n and sorted(v) == list(range(n)):
                    add("perm", "perm", [int(x) for x in v], k)
                if nk in ("pivots", "pivotcols", "pivot", "pivotsbest") and len(v) <= n:
                    add("pivots", "list", [int(x) for x in v], k)
            elif isinstance(v, dict):
                if depth > 0:
                    visit(v, depth - 1, path_keys + (nk,))

    if ancestors:
        visit(ancestors[-1], 2, ())
    return claims


def looks_like_perm(p, n):
    return isinstance(p, list) and len(p) == n and sorted(p) == list(range(n))


KEYMAP = {"rphi": "R_phi", "r2": "R2", "rj": "R_J", "rfull": "R_full",
          "hminusl": "HminusL", "ea": "Ea", "target": "target",
          "cfull": "C_full", "z": "Z"}

BASE_D = None


def basic_candidate(K, order=None):
    """Fast independent audit: rref/rank, exhaustive hitting, two-split MITM D,
    float64 trie metrics."""
    n = len(K[0])
    R, piv = A.rref_mod7(K)
    r = len(R)
    rec = {
        "n": n, "r_in": len(K), "rank": r, "pivots": piv,
        "K_input": K, "K_rref": R,
        "order": None if order is None else [int(x) for x in order],
        "rref_digest": hashlib.sha256(json.dumps(R).encode()).hexdigest()[:24],
    }
    if r <= 8:
        rec["hitting"] = A.hitting_brute(R)
    else:
        rec["hitting"] = {"skipped": f"rank {r} too high", "hitting_ok": None}
    if r == 0:
        rec["valid_code"] = False
        return rec
    D = A.build_D_mitm(R)
    rec["D_size"] = int(len(D))
    rec["D_digest"] = A.D_digest(D)
    alt_split = n // 2 - 1 if n // 2 - 1 >= 1 else n // 2 + 1
    D_alt = A.build_D_mitm(R, split_left=alt_split)
    rec["D_alt_split"] = {"split_left": int(alt_split), "size": int(len(D_alt)),
                          "set_equal": bool(A.D_sets_equal(D_alt, D))}
    rec["float"] = A.trie_float(D, order=order)
    rec["rphi_le_0"] = rec["float"]["R_phi"] <= 0
    rec["R2_le_0"] = rec["float"]["R2"] <= 0
    exp = EXP_RANK.get(n)
    rec["valid_code"] = bool(r == exp and rec["hitting"].get("hitting_ok") is True)
    if n in OLD_RECORD:
        rec["delta_vs_old_record_float"] = rec["float"]["R_phi"] - OLD_RECORD[n]
        rec["beats_old_record_float"] = bool(rec["valid_code"] and
                                             rec["float"]["R_phi"] < OLD_RECORD[n] - 1e-9)
    # compare rowspace with the brief-constructed product where applicable
    if n == 21:
        rec["same_rowspace_as_brief_product"] = R == A.rref_mod7(A.K21)[0]
    elif n == 24:
        rec["same_rowspace_as_brief_product"] = R == A.rref_mod7(A.K24)[0]
    elif n == 15:
        rec["same_rowspace_as_brief_factor"] = R == A.rref_mod7(A.K15_D563)[0]
    elif n == 6:
        rec["same_rowspace_as_brief_factor"] = R == A.rref_mod7(A.K6MIN)[0]
    elif n == 9:
        rec["same_rowspace_as_brief_factor"] = R == A.rref_mod7(A.K9C1)[0]
    rec["_deep_done"] = False
    return rec


FSTATS_DEC = {}


def deepen_candidate(rec, K, order=None):
    """Decimal 70-digit trie + factor additivity check for record candidates."""
    n = rec["n"]
    R = rec["K_rref"]
    D = A.build_D_mitm(R)
    sd = A.trie_decimal(D, order=order, prec=70)
    out = {"decimal_70": {k: (A.dec_to_str(v) if isinstance(v, Decimal) else v)
                          for k, v in sd.items() if not isinstance(v, dict)}}
    sf = rec["float"]
    out["float_eq_decimal"] = {
        k: float(abs(Decimal(str(sf[k])) - sd[k])) for k in
        ["R_phi", "R2", "R_J", "R_full", "HminusL"]
    }
    out["float_eq_decimal_ok"] = all(v <= 1e-11 for v in out["float_eq_decimal"].values())
    sd_rphi = sd["R_phi"]
    if n in OLD_RECORD:
        with localcontext() as ctx:
            ctx.prec = 80
            d = sd_rphi - Decimal(str(OLD_RECORD[n]))
            out["delta_vs_old_record_decimal_float"] = float(d)
            out["beats_old_record_decimal"] = bool(d < 0)
            out["beats_old_record_decimal_1e-9"] = bool(d < Decimal("-1e-9"))
    # factor additivity when the rowspace is the brief product
    if n in (21, 24) and rec.get("same_rowspace_as_brief_product"):
        f1, f2 = ("n15", "k6") if n == 21 else ("n15", "n9")
        s1, s2 = FSTATS_DEC[f1], FSTATS_DEC[f2]
        add = {}
        with localcontext() as ctx:
            ctx.prec = 80
            for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "lnZ", "H"]:
                add[key] = abs(sd[key] - (s1[key] + s2[key]))
            add["Z_multiplicative"] = abs(sd["Z"] - s1["Z"] * s2["Z"])
            add["C_full_multiplicative"] = abs(sd["C_full"] - s1["C_full"] * s2["C_full"])
        out["additivity_abs_delta"] = {k: str(v) for k, v in add.items()}
        out["additivity_ok"] = all(v <= Decimal("1e-60") for v in add.values())
        with localcontext() as ctx:
            ctx.prec = 80
            out["delta_vs_exact_additive_brief_Rphi"] = float(sd_rphi - BRIEF_PRODUCT_ADDITIVE[n])
    rec.update(out)
    rec["_deep_done"] = True
    return rec


def main():
    global FSTATS_DEC
    T0 = time.time()
    ts = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    # independent Decimal stats of the brief factors (for additivity checks)
    for name, K in [("n15", A.K15_D563), ("k6", A.K6MIN), ("n9", A.K9C1)]:
        FSTATS_DEC[name] = A.trie_decimal(A.build_D_mitm(K), prec=70)

    files = []
    for root in PEER_ROOTS:
        if not root.exists():
            continue
        for p in sorted(root.rglob("*.json")):
            if MEMBER in p.parents or p == MEMBER:
                continue
            files.append(p)
    files += sorted(PHASE68.glob("*.json"))

    scanned, parse_errors, other_matrices, astats = [], [], [], {}
    for f in files:
        st = f.stat()
        rel = str(f.relative_to(RUNS))
        scanned.append({"file": rel, "size": st.st_size, "mtime": st.st_mtime,
                        "mtime_str": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(st.st_mtime))})
        try:
            obj = json.loads(f.read_text(encoding="utf-8"))
        except Exception as ex:
            parse_errors.append({"file": rel, "error": repr(ex)})
            continue
        for path, m, ancestors in find_candidates(obj):
            n = len(m[0])
            R, piv = A.rref_mod7(m)
            exp_r = EXP_RANK[n]
            if len(R) != exp_r:
                other_matrices.append({"file": rel, "path": path, "n": n,
                                       "rows": len(m), "rank": len(R)})
                continue
            claims = collect_claims(ancestors, n)
            orders = [(None, None)]
            pclaim = claims.get("perm")
            if pclaim is not None and looks_like_perm(pclaim[1], n) and pclaim[1] != list(range(n)):
                orders = [([int(x) for x in pclaim[1]], pclaim[2])]
            for order, order_key in orders:
                ckey = (n, json.dumps(R), json.dumps(order))
                if ckey not in astats:
                    astats[ckey] = {"occurrences": [], "claims": {}, "claims_meta": {}}
                astats[ckey]["occurrences"].append({"file": rel, "path": path,
                                                    "order": order, "order_key": order_key,
                                                    "matrix": m})
                for k, v in claims.items():
                    if k not in astats[ckey]["claims"]:
                        astats[ckey]["claims"][k] = v[1]
                        astats[ckey]["claims_meta"][k] = {"key": v[2], "type": v[0]}

    results = []
    for ckey, st in astats.items():
        first = st["occurrences"][0]
        rec = basic_candidate(first["matrix"], order=first["order"])
        rec["claims"] = st["claims"]
        rec["claims_meta"] = st["claims_meta"]
        rec["occurrences"] = st["occurrences"]
        comp = []
        sf = rec["float"]
        for canon, val in st["claims"].items():
            typ = st["claims_meta"][canon]["type"]
            if typ == "stat" and canon in KEYMAP:
                cval = sf[KEYMAP[canon]]
                delta = float(val) - cval
                comp.append({"claim": canon, "claimed": val, "computed_float": cval,
                             "delta": delta,
                             "agrees_1e-11": abs(delta) <= max(1e-11, 1e-11 * abs(cval))})
            elif typ == "count" and canon == "rank":
                comp.append({"claim": "rank", "claimed": val, "computed": rec["rank"],
                             "agree": int(val) == int(rec["rank"])})
            elif typ == "count" and canon == "d":
                comp.append({"claim": "d", "claimed": val, "computed": rec["D_size"],
                             "agree": int(val) == int(rec["D_size"])})
            elif typ == "count" and canon == "bad":
                hb = rec["hitting"].get("bad_nonzero")
                comp.append({"claim": "bad", "claimed": val, "computed": hb,
                             "agree": hb is not None and int(val) == int(hb)})
            elif typ == "count" and canon == "nonzero":
                hb = rec["hitting"].get("nonzero_words")
                comp.append({"claim": "nonzero", "claimed": val, "computed": hb,
                             "agree": hb is not None and int(val) == int(hb)})
            elif typ == "list" and canon == "pivots":
                comp.append({"claim": "pivots", "claimed": val, "computed": rec["pivots"],
                             "agree": list(val) == list(rec["pivots"])})
        rec["claim_comparison"] = comp
        results.append(rec)

    results.sort(key=lambda x: (x["n"], x["float"]["R_phi"]))
    # post-hoc attribution disambiguation for bundled matrices
    for r in results:
        for c in r.get("claim_comparison", []):
            ok = c.get("agree", c.get("agrees_1e-11"))
            if ok:
                continue
            canon = c["claim"]
            matches = []
            for sib in results:
                if sib is r or sib["n"] != r["n"]:
                    continue
                good = False
                if canon in KEYMAP:
                    v = sib["float"][KEYMAP[canon]]
                    good = abs(float(c["claimed"]) - v) <= max(1e-11, 1e-11 * abs(v))
                elif canon == "pivots":
                    good = [int(x) for x in c["claimed"]] == [int(x) for x in sib["pivots"]]
                elif canon in ("d", "rank", "bad", "nonzero"):
                    compv = (sib["D_size"] if canon == "d" else
                             sib["rank"] if canon == "rank" else
                             sib["hitting"].get("bad_nonzero") if canon == "bad" else
                             sib["hitting"].get("nonzero_words"))
                    good = compv is not None and int(c["claimed"]) == int(compv)
                if good:
                    matches.append({"n": sib["n"], "pivots": sib["pivots"],
                                    "rref_digest": sib["rref_digest"],
                                    "R_phi_float": sib["float"]["R_phi"],
                                    "D_size": sib["D_size"],
                                    "files": sorted(set(o["file"] for o in sib["occurrences"]))[:4]})
            if matches:
                c["attribution_ambiguity"] = True
                c["matches_sibling_matrix"] = matches
                c["resolved"] = True

    # deepen: valid n21/n24 candidates that beat the old record, or any valid
    # candidate whose JSON lives in a results/submission/final/best/pod file.
    for r in results:
        if r["n"] not in (21, 24) or not r.get("valid_code"):
            continue
        deep = bool(r.get("beats_old_record_float"))
        for occ in r["occurrences"]:
            base = Path(occ["file"]).name.lower()
            if any(tok in base for tok in ("result", "submission", "final", "best", "summary")) \
                    and r["float"]["R_phi"] < OLD_RECORD[r["n"]] + 1e-9:
                deep = True
        if deep:
            deepen_candidate(r, r["K_input"], order=r["order"])

    n_valid = sum(1 for x in results if x.get("valid_code"))
    new_bests = [x for x in results if x.get("beats_old_record_float")]
    rphi_le0 = [x for x in results if x.get("rphi_le_0")]
    r2_le0 = [x for x in results if x.get("R2_le_0")]
    claim_fails, claim_ambig = [], []
    n_claim_comparisons = 0
    for r in results:
        for c in r.get("claim_comparison", []):
            n_claim_comparisons += 1
            ok = c.get("agree", c.get("agrees_1e-11"))
            if not ok:
                if c.get("resolved"):
                    claim_ambig.append({"n": r["n"], "rref_digest": r["rref_digest"], **c})
                else:
                    claim_fails.append({"n": r["n"], "rref_digest": r["rref_digest"], **c})

    md_files = []
    for root in PEER_ROOTS:
        if root.exists():
            for p in sorted(root.rglob("*.md")):
                if MEMBER in p.parents:
                    continue
                md_files.append(str(p.relative_to(RUNS)))

    report = {
        "harness": "c7-e-w5 Phase-68 audit #3: peer candidate matrix scan + independent re-evaluation",
        "member": "c7-e-w5", "phase": 68, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3",
        "timestamp": ts,
        "python": sys.version.split()[0], "numpy": np.__version__,
        "scanned_json_files": scanned,
        "parse_errors": parse_errors,
        "excluded_non_code_matrices": other_matrices,
        "md_files_present": md_files,
        "n_distinct_candidate_evaluations": len(results),
        "n_valid_codes": int(n_valid),
        "new_bests_found": int(len(new_bests)),
        "candidates_rphi_le_0": int(len(rphi_le0)),
        "candidates_R2_le_0": int(len(r2_le0)),
        "claim_comparisons": n_claim_comparisons,
        "claim_failures": claim_fails,
        "claim_attribution_ambiguities_resolved": len(claim_ambig),
        "claim_attribution_ambiguity_details": claim_ambig,
        "old_records_float": {str(k): v for k, v in OLD_RECORD.items()},
        "brief_products_exact_additive_decimal_Rphi": {str(k): str(v) for k, v in BRIEF_PRODUCT_ADDITIVE.items()},
        "candidates": results,
        "status": ("NEW_BEST_FOUND" if new_bests else "NO_NEW_BEST"),
        "wall_seconds": round(time.time() - T0, 2),
    }
    for r in results:
        r.pop("K_input", None)
        for occ in r["occurrences"]:
            occ.pop("matrix", None)
    with open(OUT / "03_peers_audit.json", "w", encoding="utf-8") as f:
        json.dump(A.strip_private(report), f, indent=2, default=str)

    print(f"scan ts {ts}: {len(scanned)} json files, {len(results)} distinct candidate evaluations, "
          f"{n_valid} valid codes, {len(new_bests)} new best, {len(rphi_le0)} Rphi<=0, "
          f"{n_claim_comparisons} claim comparisons, {len(claim_fails)} claim fails, "
          f"{len(claim_ambig)} attribution ambiguities resolved", flush=True)
    for r in results:
        print(f"  n={r['n']} rank={r['rank']} piv={r['pivots']} D={r['D_size']} "
              f"bad={r['hitting'].get('bad_nonzero')} Rphi={r['float']['R_phi']!r} "
              f"valid={r.get('valid_code')} "
              f"delta_old={r.get('delta_vs_old_record_float')!r} "
              f"newbest={r.get('beats_old_record_float')} "
              f"deep={r.get('_deep_done')} "
              f"files={sorted(set(o['file'] for o in r['occurrences']))[:4]}", flush=True)
        for c in r.get("claim_comparison", []):
            flag = c.get("agree", c.get("agrees_1e-11"))
            print(f"      claim {c['claim']}: claimed={c['claimed']!r} "
                  f"computed={(c.get('computed', c.get('computed_float')))!r} agree={flag}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
