#!/usr/bin/env python3
r"""c7-e-w5 Phase-67 audit #2: scan sibling outputs (w1..w4, pod lead) for
candidate matrices, independently audit every distinct candidate, and compare
with baseline n15/n18 records and any embedded claimed metrics.

Usage:
    python3 -B -W error scripts/02_peers_audit.py
Writes outputs/ptc_phase67_peers_audit.json
"""
from __future__ import annotations

import hashlib
import json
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

POD = MEMBER.parent          # .../pod_e_entropy
PHASE67 = POD.parent         # .../phase67
RUNS = PHASE67.parent        # .../runs
PEER_DIRS = [POD / "members" / x for x in ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-e-w4", "c7-pod-e"]]
PEER_ROOTS = PEER_DIRS + [POD]

BASE = {
    15: {"r": 5, "R_phi_dec": Decimal("0.701946172903683153414401716018326028470618280894711308959036737918712"), "D": 539},
    18: {"r": 6, "R_phi_dec": Decimal("0.854436835857333477448521897011049190370864774689024794892907348533700"), "D": 1617},
}
THRESH = {15: Decimal("0.7019461729036891"), 18: Decimal("0.854436835857356")}

STAT_KEYS = {
    "rphi": ["r_phi", "rphi", "r_phi_best", "best_r_phi", "r_phi_new", "new_r_phi", "best_rphi"],
    "r2": ["r2", "r_2", "r2_best", "best_r2"],
    "rj": ["r_j", "rj", "r_j_best", "best_rj"],
    "rfull": ["r_full", "rfull", "r_full_best", "best_rfull"],
    "hminusl": ["hminusl", "h_minus_l", "hl", "h_l", "hminusl_best", "h_minus_l_best"],
    "ea": ["ea", "e_a", "e_a_best"],
    "target": ["target", "target_best"],
    "cfull": ["c_full", "cfull", "c_full_best"],
    "z": ["z", "z_best"],
}
COUNT_KEYS = {
    "rank": ["rank", "rank_best"],
    "d": ["d", "d_size", "dsize", "d_mitm", "d_size_mitm", "d_count", "d_size_best"],
    "bad": ["bad", "bad_nonzero", "hit_bad", "hitting_bad", "bad_nz", "bad_count"],
    "nonzero": ["nonzero", "nonzero_words", "nonzero_total"],
}
PERM_KEYS = ["perm", "permutation", "order", "col_order", "coord_order", "eval_order", "reorder"]


def is_int_scalar(x):
    return isinstance(x, int) and not isinstance(x, bool)


def as_matrix(obj, n):
    if not isinstance(obj, list) or len(obj) == 0 or len(obj) > 16:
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
            for n in (15, 18):
                m = as_matrix(obj, n)
                if m is not None:
                    yield (path, m, ancestors)
                    break
        for i, v in enumerate(obj):
            if isinstance(v, (dict, list)):
                yield from find_candidates(v, f"{path}[{i}]", ancestors)


def collect_claims(ancestors, n):
    """Collect metrics/perm claims from enclosing dicts (nearest first)."""
    claims = {}

    def visit(d, depth):
        if not isinstance(d, dict) or depth < 0:
            return
        for k, v in d.items():
            nk = norm_key(k)
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                for canon, names in STAT_KEYS.items():
                    if nk in names and canon not in claims:
                        claims[canon] = ("stat", float(v), k)
                for canon, names in COUNT_KEYS.items():
                    if nk in names and canon not in claims:
                        claims[canon] = ("count", v, k)
            elif isinstance(v, list) and all(is_int_scalar(x) for x in v):
                if nk in PERM_KEYS and len(v) == n and sorted(v) == list(range(n)):
                    if "perm" not in claims:
                        claims["perm"] = ("perm", [int(x) for x in v], k)
                if nk in ("pivots", "pivot_cols", "pivot", "pivots_best") and "pivots" not in claims:
                    claims["pivots"] = ("list", [int(x) for x in v], k)
            elif isinstance(v, dict):
                if nk in ("metrics", "stats", "summary", "result", "results", "values",
                          "claim", "claims", "score", "scores", "objective", "evaluation",
                          "measures", "numbers", "statistics", "data"):
                    visit(v, depth - 1)

    if ancestors:
        visit(ancestors[-1], 3)
    return claims


def looks_like_perm(p, n):
    return isinstance(p, list) and len(p) == n and sorted(p) == list(range(n))


def basic_candidate(K, order=None):
    """Fast independent audit: rref/rank, exhaustive hitting, D (2 MITM splits),
    float trie metrics."""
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
        rec["hitting"] = {"skipped": f"rank {r} too high for exhaustive 7^r scan", "hitting_ok": None}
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
    valid = (r == (5 if n == 15 else 6)) and rec["hitting"].get("hitting_ok") is True
    rec["valid_code"] = bool(valid)
    rec["delta_vs_baseline_float"] = rec["float"]["R_phi"] - float(BASE[n]["R_phi_dec"])
    rec["new_best_vs_baseline"] = False
    rec["rphi_le_0"] = rec["float"]["R_phi"] <= 0
    rec["_deep_done"] = False
    return rec


def deepen_candidate(rec, K, order=None):
    """Exact 60-digit Decimal metrics + brute 3^15 D cross-check (n=15) +
    decimal comparison to the baseline record."""
    n = rec["n"]
    R = A.rref_mod7(K)[0]
    D = A.build_D_mitm(R)
    sf = rec["float"]
    out = {}
    if n == 15:
        D_dir = A.build_D_direct(R)
        out["D_direct_3p15"] = {"size": int(len(D_dir)),
                                "set_equal": bool(A.D_sets_equal(D_dir, D)),
                                "digest": A.D_digest(D_dir)}
    sd = A.trie_decimal(D, order=order, prec=60)
    out["decimal_60"] = {k: A.dec_to_str(v) if isinstance(v, Decimal) else v
                         for k, v in sd.items() if not isinstance(v, dict)}
    sd_rphi = sd["R_phi"]
    with localcontext() as ctx:
        ctx.prec = 60
        delta = sd_rphi - BASE[n]["R_phi_dec"]
        out["delta_vs_baseline_decimal"] = A.dec_to_str(delta)
        out["delta_vs_baseline_decimal_float"] = float(delta)
        out["new_best_vs_baseline"] = bool(delta < -Decimal("1e-30"))
        out["ties_baseline"] = bool(abs(delta) <= Decimal("1e-20"))
        out["beats_brief_threshold"] = bool(sd_rphi < THRESH[n])
        out["rphi_le_0"] = bool(sd_rphi <= 0)
        out["R2_positive"] = bool(sd["R2"] > 0)
        out["R2_le_0"] = bool(sd["R2"] <= 0)
    rec.update(out)
    rec["_deep_done"] = True
    return rec


def main():
    T0 = time.time()
    ts = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    files = []
    for root in PEER_ROOTS:
        if not root.exists():
            continue
        for p in sorted(root.rglob("*.json")):
            if MEMBER in p.parents or p == MEMBER:
                continue
            files.append(p)
    files += sorted(PHASE67.glob("*.json"))

    scanned = []
    parse_errors = []
    astats = {}
    other_matrices = []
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
            exp_r = 5 if n == 15 else 6
            if len(R) != exp_r:
                other_matrices.append({"file": rel, "path": path, "n": n,
                                       "rows": len(m), "rank": len(R)})
                continue
            claims = collect_claims(ancestors, n)
            orders = [(None, None)]
            pclaim = claims.get("perm")
            if pclaim is not None and looks_like_perm(pclaim[1], n) and pclaim[1] != list(range(n)):
                # the entry's claimed metrics belong to its permuted evaluation order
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
        mat = first["matrix"]
        order = first["order"]
        rec = basic_candidate(mat, order=order)
        rec["claims"] = st["claims"]
        rec["claims_meta"] = st["claims_meta"]
        rec["occurrences"] = st["occurrences"]

        comp = []
        sf = rec["float"]
        keymap = {"rphi": "R_phi", "r2": "R2", "rj": "R_J", "rfull": "R_full",
                  "hminusl": "HminusL", "ea": "Ea", "target": "target",
                  "cfull": "C_full", "z": "Z"}
        for canon, val in st["claims"].items():
            typ = st["claims_meta"][canon]["type"]
            if typ == "stat" and canon in keymap:
                cval = sf[keymap[canon]]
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

    results = sorted(results, key=lambda x: (x["n"], x["float"]["R_phi"]))
    # Post-hoc attribution disambiguation: some peer JSON dicts bundle several
    # candidate matrices with one set of metrics for only one of them (e.g. w2
    # lift_audit holds the w1 RREF key, the column-permuted ordered K15, and the
    # n18 lift together). If a "failed" claim exactly matches a sibling
    # candidate's independently computed value, record it as an attribution
    # ambiguity rather than a disagreement.
    KEYMAP = {"rphi": "R_phi", "r2": "R2", "rj": "R_J", "rfull": "R_full",
              "hminusl": "HminusL", "ea": "Ea", "target": "target",
              "cfull": "C_full", "z": "Z"}
    for r in results:
        for c in r.get("claim_comparison", []):
            ok = c.get("agree", c.get("agrees_1e-11"))
            if ok is not True and ok is not False:
                ok = bool(ok)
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
                elif canon == "pivots" and "claimed" in c:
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
    # Deep (Decimal 60-digit) audit for the most promising candidates:
    # the 12 lowest-Rphi valid candidates per n, plus any candidate whose JSON
    # occurrence lives in a final/results/submission/best file and beats baseline.
    DEEP_K = 12
    for n in (15, 18):
        cand_n = [r for r in results if r["n"] == n and r.get("valid_code")]
        deep_ids = set(id(r) for r in cand_n[:DEEP_K])
        for r in cand_n:
            for occ in r["occurrences"]:
                base = Path(occ["file"]).name.lower()
                if any(tok in base for tok in ("result", "submission", "final", "best")) and \
                        r["float"]["R_phi"] < float(BASE[n]["R_phi_dec"]) + 1e-9:
                    deep_ids.add(id(r))
        for r in results:
            if id(r) in deep_ids:
                deepen_candidate(r, r["K_input"], order=r["order"])
    n_valid = sum(1 for x in results if x.get("valid_code"))
    new_bests = [x for x in results if x.get("new_best_vs_baseline")]
    rphi_le0 = [x for x in results if x.get("rphi_le_0")]
    claim_fails = []
    claim_ambig = []
    for r in results:
        for c in r.get("claim_comparison", []):
            if not c.get("agree", c.get("agrees_1e-11")):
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
        "harness": "c7-e-w5 Phase-67 audit #2: peer candidate matrix scan + independent re-evaluation",
        "member": "c7-e-w5", "phase": 67, "pod": "pod_e_entropy",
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
        "claim_failures": claim_fails,
        "claim_attribution_ambiguities_resolved": len(claim_ambig),
        "claim_attribution_ambiguity_details": claim_ambig,
        "baseline_exact": {str(k): A.dec_to_str(v["R_phi_dec"]) for k, v in BASE.items()},
        "brief_thresholds": {str(k): str(v) for k, v in THRESH.items()},
        "candidates": results,
        "status": ("NEW_BEST_FOUND" if new_bests else "NO_NEW_BEST"),
        "wall_seconds": round(time.time() - T0, 2),
    }
    for r in results:
        if not r.get("new_best_vs_baseline"):
            r.pop("K_input", None)
        for occ in r["occurrences"]:
            occ.pop("matrix", None)
    with open(OUT / "ptc_phase67_peers_audit.json", "w", encoding="utf-8") as f:
        json.dump(A.strip_private(report), f, indent=2)

    print(f"scan ts {ts}: {len(scanned)} json files, {len(results)} distinct candidate evaluations, "
          f"{n_valid} valid codes, {len(new_bests)} new best, {len(rphi_le0)} Rphi<=0, "
          f"{len(claim_fails)} claim fails", flush=True)
    for r in results:
        print(f"  n={r['n']} rank={r['rank']} piv={r['pivots']} D={r['D_size']} "
              f"bad={r['hitting'].get('bad_nonzero')} Rphi={r['float']['R_phi']!r} "
              f"valid={r.get('valid_code')} delta={r.get('delta_vs_baseline_float')!r} "
              f"newbest={r.get('new_best_vs_baseline')} "
              f"files={sorted(set(o['file'] for o in r['occurrences']))[:4]}", flush=True)
        for c in r.get("claim_comparison", []):
            flag = c.get("agree", c.get("agrees_1e-11"))
            print(f"      claim {c['claim']}: claimed={c['claimed']!r} "
                  f"computed={(c.get('computed', c.get('computed_float')))!r} agree={flag}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
