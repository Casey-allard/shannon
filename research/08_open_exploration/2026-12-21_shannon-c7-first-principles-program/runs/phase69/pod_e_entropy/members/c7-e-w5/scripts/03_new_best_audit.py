#!/usr/bin/env python3
r"""c7-e-w5 Phase-69 audit #3: independent audit of the NEW n18 best candidate
found by w2 (D2069, rank 6, pivots [0,1,2,3,5,9], R_phi < baseline .839975...).

Scans w2's outputs for every distinct rank-6 6x18 candidate record and audits
the top candidates (R_phi < 0.8203) from scratch:
  * rref / rank / pivots / is-RREF
  * exhaustive hitting over all 7^6 - 1 = 117648 nonzero words
  * exact D via MITM with three different splits; K d^T = 0 mod 7 verified for
    every reported d; rows unique; weight histogram
  * float64 prefix-trie metrics + independent naive dict-trie + Decimal 70
  * Z from the weight histogram (exact polynomial in u), cross-check vs trie
  * algebraic identity check: u = 1/(2 cos(pi/7)) satisfies
    u^3 - 2u^2 - u + 1 = 0, so a non-baseline weight enumerator may have the
    same Z; verify directly
  * compare all embedded w2 claims; flag any disagreement
  * delta vs Phase-69 baseline exact Decimal, R_phi > 0, R2 > 0, R_phi > n9

Writes outputs/ptc_phase69_new_best_audit.json and outputs/03_new_best_audit.log.
"""
from __future__ import annotations

import json
import math
import sys
import time
from decimal import Decimal, getcontext, localcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as A  # noqa: E402

W2_OUT = MEMBER.parent / "c7-e-w2" / "outputs"
T0 = time.time()
CHECKS = []

BASE18_DEC = Decimal("0.839975619004636643425494162141596622596040592326133229646757603641232")
N9_BEST = Decimal("0.429682791149131")


def check(cid, ok, detail=""):
    ok = bool(ok)
    CHECKS.append({"id": cid, "pass": ok, "detail": detail})
    print(("PASS " if ok else "FAIL ") + cid + (" :: " + str(detail)[:400] if detail else ""), flush=True)


def trie_naive(D):
    D = np.asarray(D, dtype=np.int8)
    N, n = D.shape
    wt = np.sum(D != 0, axis=1).astype(np.int64)
    w = A.U ** wt.astype(np.float64)
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * A.LN1U
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    Cfull = float(np.dot(p, p))
    rows = [bytes((D[i] + 1).astype(np.int8).tobytes()) for i in range(N)]
    EP = np.zeros(n)
    EL = np.zeros(n)
    EC = np.zeros(n)
    prev = {b"": 1.0}
    for lev in range(n):
        groups = {}
        for i in range(N):
            key = rows[i][:lev + 1]
            groups[key] = groups.get(key, 0.0) + p[i]
        child = {}
        for key, m in groups.items():
            child.setdefault(key[:-1], []).append(m)
        ep = el = ec = 0.0
        for par, ms in child.items():
            M = prev[par]
            C = sum(m * m for m in ms) / (M * M)
            C = min(max(C, 1.0 / 7.0), 1.0)
            ep += M * A.phi_float(C)
            el += M * (-math.log(C))
            ec += M * C
        EP[lev] = ep
        EL[lev] = el
        EC[lev] = ec
        prev = groups
    return {"R_phi": float(EP.sum() - target), "R2": float(EL.sum() - target),
            "R_J": float(np.sum(-np.log(EC)) - target),
            "R_full": float(-math.log(Cfull) - target),
            "HminusL": H - target, "Ea": Ea, "target": target, "C_full": Cfull, "Z": Z}


def hist_sum_dec(hist, u_dec, maxw):
    """exact Decimal sum_w hist[w] * u^w, with u given as Decimal."""
    total = Decimal(0)
    pow_u = Decimal(1)
    for w in range(maxw + 1):
        c = hist.get(w, 0)
        if c:
            total += Decimal(c) * pow_u
        pow_u *= u_dec
    return total


def audit_candidate(K, label, claims=None, parent_quoted=None):
    K = [[int(v) % 7 for v in row] for row in K]
    n = len(K[0])
    assert n == 18
    R, piv = A.rref_mod7(K)
    rec = {"label": label, "n": n, "K_input": K, "rank": len(R), "pivots": piv,
           "K_rref": R, "K_is_RREF_rows": (R == K)}
    print(f"--- {label}: rank {len(R)} piv {piv} rowsRREF {R == K}", flush=True)

    h = A.hitting_brute(R)
    rec["hitting"] = h
    check(label + ".rank6", len(R) == 6, {"rank": len(R)})
    check(label + ".hitting_bad0_of_117648",
          h["bad_nonzero"] == 0 and h["nonzero_words"] == 117648 and h["hitting_ok"], h)

    t = time.time()
    D = A.build_D_mitm(R, split_left=9)
    rec["D_size"] = int(len(D))
    rec["D_digest"] = A.D_digest(D)
    print(f"  D MITM 9+9 = {len(D)} in {time.time()-t:.2f}s", flush=True)
    D_alt = A.build_D_mitm(R, split_left=8)
    D_alt2 = A.build_D_mitm(R, split_left=10)
    rec["D_splits"] = {
        "split_9_9": int(len(D)),
        "split_8_10": int(len(D_alt)),
        "split_10_8": int(len(D_alt2)),
        "sets_equal_8_10": bool(A.D_sets_equal(D, D_alt)),
        "sets_equal_10_8": bool(A.D_sets_equal(D, D_alt2)),
        "digest_8_10": A.D_digest(D_alt),
        "digest_10_8": A.D_digest(D_alt2),
    }
    check(label + ".D_D2069_and_three_splits_agree",
          len(D) == 2069 and len(D_alt) == 2069 and len(D_alt2) == 2069
          and A.D_sets_equal(D, D_alt) and A.D_sets_equal(D, D_alt2), rec["D_splits"])

    # every reported D vector must satisfy K d^T = 0 mod 7 and be unique
    zero_ok = bool(np.all((D.astype(np.int64) @ np.array(R, dtype=np.int64).T) % 7 == 0))
    uniq = np.unique(np.asarray(D, dtype=np.int8), axis=0)
    rec["D_zero_residual_all"] = zero_ok
    rec["D_all_unique"] = bool(len(uniq) == len(D))
    rec["D_entries_in_minus1_0_1"] = bool(np.all((D >= -1) & (D <= 1)))
    check(label + ".D_vectors_exact_solutions_unique",
          zero_ok and rec["D_all_unique"] and rec["D_entries_in_minus1_0_1"],
          {"zero_ok": zero_ok, "unique": rec["D_all_unique"], "N": int(len(uniq))})

    wt = np.sum(D != 0, axis=1).astype(np.int64)
    vals, cnts = np.unique(wt, return_counts=True)
    hist = {int(v): int(c) for v, c in zip(vals, cnts)}
    rec["D_weight_histogram"] = hist
    rec["D_weight_histogram_total"] = int(sum(hist.values()))

    # float + naive + Decimal
    sf = A.trie_float(D)
    sn = trie_naive(D)
    sd = A.trie_decimal(D, prec=70)
    rec["float"] = {k: sf[k] for k in ["D_size", "n", "Z", "Ea", "target", "H", "C_full", "lnZ",
                                       "R_phi", "R2", "R_J", "R_full", "HminusL"]}
    rec["naive"] = sn
    rec["decimal_70"] = {k: A.dec_to_str(sd[k]) if isinstance(sd[k], Decimal) else sd[k]
                         for k in ["prec", "D_size", "n", "Z", "Ea", "target", "H", "C_full",
                                   "lnZ", "R_phi", "R2", "R_J", "R_full", "HminusL", "u", "ln1u", "theta"]}
    max_naive = max(abs(sn[k] - sf[k]) for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full"])
    rec["naive_minus_float_max_abs"] = max_naive
    check(label + ".second_impl_naive_trie_agrees", max_naive < 5e-13, {"max_abs": max_naive})
    check(label + ".float_vs_decimal_Rphi", abs(sf["R_phi"] - float(sd["R_phi"])) < 5e-13,
          {"float": sf["R_phi"], "decimal": A.dec_to_str(sd["R_phi"])})

    # Z from weight histogram at Decimal 70, and algebraic minimal-polynomial check
    with localcontext() as ctx:
        ctx.prec = 70
        u_dec = sd["u"]
        z_hist = hist_sum_dec(hist, u_dec, 18)
        rec["Z_from_hist_decimal70"] = A.dec_to_str(z_hist)
        rec["Z_hist_minus_trie_decimal70"] = A.dec_to_str(z_hist - sd["Z"])
        # minimal polynomial u^3 - 2u^2 - u + 1 = 0 (from 2cos(pi/7) root x^3-x^2-2x+1=0)
        mp = u_dec ** 3 - 2 * u_dec ** 2 - u_dec + 1
        rec["u_minimal_polynomial_residual"] = A.dec_to_str(mp)
    check(label + ".Z_hist_matches_trie_decimal", abs(z_hist - sd["Z"]) < Decimal("1e-60"),
          {"Z_hist": rec["Z_from_hist_decimal70"], "Z_trie": rec["decimal_70"]["Z"],
           "diff": rec["Z_hist_minus_trie_decimal70"]})
    check(label + ".u_minimal_polynomial", abs(mp) < Decimal("1e-60"), {"residual": A.dec_to_str(mp)})

    # baseline comparison
    with localcontext() as ctx:
        ctx.prec = 70
        delta = sd["R_phi"] - BASE18_DEC
        rec["delta_vs_baseline_decimal"] = A.dec_to_str(delta)
        rec["delta_vs_baseline_float"] = float(delta)
        rec["new_best_vs_baseline"] = bool(delta < -Decimal("1e-30"))
        rec["rphi_le_0"] = bool(sd["R_phi"] <= 0)
        rec["r2_le_0"] = bool(sd["R2"] <= 0)
        rec["Rphi_positive_above_n9"] = bool(sd["R_phi"] > N9_BEST)
    check(label + ".new_best_below_baseline_exact", rec["new_best_vs_baseline"],
          {"delta_decimal": rec["delta_vs_baseline_decimal"], "delta_float": rec["delta_vs_baseline_float"]})
    check(label + ".Rphi_positive_above_n9", rec["Rphi_positive_above_n9"] and not rec["r2_le_0"],
          {"Rphi": A.dec_to_str(sd["R_phi"]), "R2": A.dec_to_str(sd["R2"]), "n9_best": str(N9_BEST)})

    # claim comparison vs the record that supplied the matrix
    claim_deltas = {}
    checks_claims_ok = True
    if claims:
        keymap = {"R_phi": "R_phi", "R2": "R2", "R_J": "R_J", "R_full": "R_full",
                  "Z": "Z", "E_a": "Ea", "target": "target", "C_full": "C_full"}
        for ck, compk in keymap.items():
            if ck in claims and isinstance(claims[ck], (int, float)):
                d = float(claims[ck]) - sf[compk]
                ok = abs(d) <= max(1e-11, 1e-11 * abs(sf[compk]))
                claim_deltas[ck] = {"claimed": claims[ck], "computed": sf[compk], "delta": d, "agree": ok}
                checks_claims_ok = checks_claims_ok and ok
        for ck, compv in [("rank", len(R)), ("D", len(D)), ("hit_bad", h["bad_nonzero"])]:
            if ck in claims and claims[ck] is not None:
                ok = int(claims[ck]) == int(compv)
                claim_deltas[ck] = {"claimed": claims[ck], "computed": compv, "agree": ok}
                checks_claims_ok = checks_claims_ok and ok
        if "pivots" in claims:
            ok = list(claims["pivots"]) == list(piv)
            claim_deltas["pivots"] = {"claimed": claims["pivots"], "computed": piv, "agree": ok}
            checks_claims_ok = checks_claims_ok and ok
        rec["claim_deltas"] = claim_deltas
        rec["claims_all_agree"] = checks_claims_ok
        check(label + ".embedded_claims_all_agree", checks_claims_ok, claim_deltas)

    if parent_quoted:
        pq = {}
        for ck, compk in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full")]:
            if ck in parent_quoted:
                d = float(parent_quoted[ck]) - sf[compk]
                ok = abs(d) <= max(1e-11, 1e-11 * abs(sf[compk]))
                pq[ck] = {"quoted": parent_quoted[ck], "computed": sf[compk], "delta": d, "agree": ok}
                checks_claims_ok = checks_claims_ok and ok
        rec["parent_quoted_deltas"] = pq
        check(label + ".parent_quoted_stats_agree", all(v["agree"] for v in pq.values()), pq)
    return rec


def main():
    print("python", sys.version.split()[0], "numpy", np.__version__, flush=True)
    files = sorted(W2_OUT.glob("*.json"))
    print("w2 output files:", [f.name for f in files], flush=True)

    # Collect every dict that carries a 6x18 integer K and an R_phi.
    cands = {}

    def walk(o, src):
        if isinstance(o, dict):
            K = o.get("K")
            if isinstance(K, list) and len(K) == 6 and all(
                    isinstance(row, list) and len(row) == 18 and all(
                        isinstance(v, int) and not isinstance(v, bool) for v in row) for row in K):
                rp = o.get("R_phi")
                if isinstance(rp, (int, float)) and not isinstance(rp, bool):
                    key = tuple(tuple(int(v) % 7 for v in row) for row in K)
                    rec = cands.setdefault(key, {"K": K, "R_phis": set(), "sources": [],
                                                 "claim_sets": []})
                    rec["R_phis"].add(float(rp))
                    rec["sources"].append(src)
                    rec["claim_sets"].append({k: o[k] for k in
                                              ("R_phi", "R2", "R_J", "R_full", "Z", "E_a", "target",
                                               "C_full", "D", "rank", "hit_bad", "pivots") if k in o})
            for k, v in o.items():
                if isinstance(v, (dict, list)):
                    walk(v, src)
        elif isinstance(o, list):
            for v in o:
                if isinstance(v, (dict, list)):
                    walk(v, src)

    for f in files:
        try:
            obj = json.loads(f.read_text(encoding="utf-8"))
        except Exception as ex:
            print("skip parse error", f.name, repr(ex), flush=True)
            continue
        walk(obj, f.name)

    print(f"distinct 6x18 candidate matrices in w2 outputs: {len(cands)}", flush=True)
    listing = []
    for key, rec in cands.items():
        R, piv = A.rref_mod7([[int(x) for x in row] for row in rec["K"]])
        listing.append({"R_phi_min": min(rec["R_phis"]), "R_phis": sorted(rec["R_phis"])[:4],
                        "pivots": piv, "rank": len(R),
                        "sources": sorted(set(rec["sources"]))[:5],
                        "n_claims": len(rec["claim_sets"])})
    for item in sorted(listing, key=lambda x: x["R_phi_min"])[:25]:
        print("  cand", item, flush=True)

    # Target candidates: all distinct matrices with claimed R_phi < 0.8203
    # (covers the current best .8201487, the parent-flagged .8201613, and
    # other near-best archive entries).
    targets = [(key, rec) for key, rec in cands.items()
               if min(rec["R_phis"]) < 0.8203]
    targets.sort(key=lambda kr: min(kr[1]["R_phis"]))
    best_key, best_rec = min(cands.items(), key=lambda kr: min(kr[1]["R_phis"]))
    print(f"auditing {len(targets)} distinct candidate matrices with claimed R_phi < 0.8203", flush=True)

    bools = {}

    # best_known.json cross-check
    bk_path = W2_OUT / "best_known.json"
    bk = json.loads(bk_path.read_text()) if bk_path.exists() else None
    if bk is not None:
        same = [[int(v) % 7 for v in row] for row in bk["K"]] == [[int(v) % 7 for v in row] for row in best_rec["K"]]
        print(f"best_known.json K rows equal lowest candidate: {same}; R_phi={bk.get('R_phi')} "
              f"(will also check against every audited candidate)", flush=True)
        bools["best_known_json_is_lowest_candidate"] = same

    audited = []
    for idx, (key, rec) in enumerate(targets):
        K = rec["K"]
        rp = min(rec["R_phis"])
        # choose the claim set from the record with the lowest R_phi
        claims = None
        for cs in rec["claim_sets"]:
            if cs.get("R_phi") == rp:
                claims = cs
                break
        if claims is None and rec["claim_sets"]:
            claims = rec["claim_sets"][0]
        label = f"n18_cand{idx}_Rphi_{rp:.12f}".replace(".", "p")
        parent_quoted = None
        if abs(rp - 0.8201612758671692) < 1e-12:
            parent_quoted = {"R_phi": 0.8201612758671692, "R2": 0.5210033463093384,
                             "R_J": 0.37158423649861794, "R_full": -0.36613454723494376}
        out = audit_candidate(K, label, claims=claims, parent_quoted=parent_quoted)
        out["sources"] = sorted(set(rec["sources"]))[:12]
        out["claimed_R_phi_min"] = rp
        out["is_global_lowest_in_w2_outputs"] = bool(rp == min(v["R_phis"] for v in cands.values())
                                                      or rp == min(best_rec["R_phis"]))
        audited.append(out)
        bools[label + "_valid_new_best"] = bool(out["new_best_vs_baseline"] and out["rank"] == 6
                                                  and out["hitting"]["bad_nonzero"] == 0)

    if bk is not None:
        bk_norm = [[int(v) % 7 for v in row] for row in bk["K"]]
        matches = [c["label"] for c in audited if c["K_rref"] == bk_norm]
        bools["best_known_json_matches_audited_candidate"] = bool(matches)
        bools["best_known_json_matched_label"] = matches[0] if matches else None
        print(f"best_known.json matches audited candidate(s): {matches}", flush=True)

    # Aggregate: lowest candidate should be the new best; confirm its delta.
    report = {
        "auditor": "c7-e-w5 (p69-w5)",
        "phase": 69,
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "python": sys.version.split()[0], "numpy": np.__version__,
        "source_dir": str(W2_OUT.relative_to(HERE.parents[5])) if len(HERE.parents) > 5 else str(W2_OUT),
        "baseline_Rphi_decimal70": A.dec_to_str(BASE18_DEC),
        "n9_best_Rphi": str(N9_BEST),
        "n_distinct_6x18_candidates_in_w2_outputs": len(cands),
        "targets_audited": len(audited),
        "candidate_listing_top25": sorted(listing, key=lambda x: x["R_phi_min"])[:25],
        "best_known_checks": bools,
        "audited_candidates": audited,
        "lowest_audited": {
            "label": audited[0]["label"] if audited else None,
            "R_phi_float": audited[0]["float"]["R_phi"] if audited else None,
            "R_phi_decimal70": audited[0]["decimal_70"]["R_phi"] if audited else None,
            "R2_float": audited[0]["float"]["R2"] if audited else None,
            "R_J_float": audited[0]["float"]["R_J"] if audited else None,
            "R_full_float": audited[0]["float"]["R_full"] if audited else None,
            "D": audited[0]["D_size"] if audited else None,
            "pivots": audited[0]["pivots"] if audited else None,
            "rank": audited[0]["rank"] if audited else None,
            "hitting_bad": audited[0]["hitting"]["bad_nonzero"] if audited else None,
            "delta_vs_baseline_decimal": audited[0]["delta_vs_baseline_decimal"] if audited else None,
            "K_rref": audited[0]["K_rref"] if audited else None,
        },
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "checks": CHECKS,
        "wall_seconds": round(time.time() - T0, 2),
    }
    report["verdict"] = "PASS" if report["checks_failed"] == 0 else "FAIL"
    (OUT / "ptc_phase69_new_best_audit.json").write_text(json.dumps(report, indent=1, default=str))
    print("=== new-best audit verdict:", report["verdict"], "audited", len(audited),
          "checks", len(CHECKS), "failed", report["checks_failed"], "wall", report["wall_seconds"], flush=True)


if __name__ == "__main__":
    main()
