#!/usr/bin/env python3
"""c7-e-w5 Phase 71 independent PTC audit: n18 D2069 baseline.

Independent implementation (own audit_lib.py; no w1/w2/w3 search code):
  * F7 RREF / rank / pivots
  * exhaustive hitting over all 7^6 coefficient tuples
  * exact D = ker(K) cap {-1,0,1}^18 by MITM with splits 9/8/10, all lex-equal
  * independent exact weight-histogram DP over F7^6 syndromes (189k states)
  * float64 and Decimal70 prefix-trie metrics R_phi, R2, R_J, R_full, ...
  * claim comparison against PHASE84_BRIEF-pinned values.

Writes only under members/c7-e-w5/outputs/.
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
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402
import crosscheck as xcheck  # noqa: E402

RUNS = ROOT.parents[3]  # runs/
P69_BEST = RUNS / "phase69/pod_e_entropy/members/c7-e-w2/outputs/best_known.json"

# PHASE84_BRIEF-pinned baseline claims
CLAIM = {
    "n": 18, "rank": 6, "pivots": [0, 1, 2, 3, 5, 9], "D": 2069,
    "bad": 0, "nonzero_words": 117648,
    "R_phi": 0.8201487036600299,
    "R_phi_decimal70": "0.820148703660028165857767889573380878146407734779547047446448609530270",
    "R2": 0.5210083565049737,
    "R_J": 0.3715502260715797,
    "R_full": -0.3661345472349429,
    "HminusL": 1.764207812222712,
    "Ea": 6.359843424194515,
    "target": 3.7450739710074648,
    "C_full": 0.03408358381113028,
    "Z": 5.836946568352741,
}
NUM_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]
DEC_KEYS = NUM_KEYS + ["H", "lnZ", "pi", "u", "theta"]


def weight_hist_dp(K):
    """Exact count of d in {-1,0,1}^n with K d^T = 0 mod 7 by weight.

    Independent of MITM: dynamic programming over the syndrome group F_7^r.
    Each coordinate contributes 0 (weight 0) or +-K_j (weight 1).
    Returns dict weight -> count (zero vector included at weight 0).
    """
    K = np.asarray(K, dtype=np.int64) % al.P
    r, n = K.shape
    G = al.P ** r
    # syndrome code: sum_j s_j * 7^j
    cols = []
    for j in range(n):
        code = 0
        for i in range(r):
            code += int(K[i, j]) * (al.P ** i)
        cols.append(code)
    # dp[w] = int64 array length G
    dp = [np.zeros(G, dtype=np.int64) for _ in range(n + 1)]
    dp[0][0] = 1
    for j in range(n):
        c = cols[j]
        if c == 0:
            # 0 and +-c all shift by 0: each existing entry triples as a weight step
            # still one nonzero digit of weight 1 with 2 multiplicities
            new = [np.zeros(G, dtype=np.int64) for _ in range(n + 1)]
            for w in range(j + 1):
                new[w][:] += dp[w]
                new[w + 1][:] += 2 * dp[w]
            dp = new
            continue
        new = [np.zeros(G, dtype=np.int64) for _ in range(n + 1)]
        for w in range(j + 1):
            src = dp[w]
            new[w] += src
            # shift by +c and -c in F7^r: decompose code into base-7 digits
            idx = np.arange(G, dtype=np.int64)
            s = np.empty((G, r), dtype=np.int64)
            x = idx.copy()
            for d in range(r):
                s[:, d] = x % al.P
                x //= al.P
            cc = np.array([(c // (al.P ** d)) % al.P for d in range(r)], dtype=np.int64)
            for sign in (1, -1):
                t = (s + sign * cc) % al.P
                code = np.zeros(G, dtype=np.int64)
                for d in range(r):
                    code += t[:, d] * (al.P ** d)
                new[w + 1] += src[code]
        dp = new
    at0 = {w: int(dp[w][0]) for w in range(n + 1) if int(dp[w][0]) != 0}
    return at0


def main():
    t0 = time.time()
    Kmod = [[int(v) % al.P for v in row] for row in al.K18_D2069]
    rref, piv = al.rref_mod7(Kmod)
    n = len(Kmod[0])
    rec = {
        "name": "n18_D2069_baseline",
        "n": n, "K_input": Kmod, "K_rref": rref,
        "rank": len(rref), "pivots": piv,
        "K_is_RREF": rref == Kmod,
        "pivots_match_brief": piv == CLAIM["pivots"],
        "rank_match_brief": len(rref) == CLAIM["rank"],
    }
    # hitting exhaustive
    hit = al.hitting_brute(rref)
    rec["hitting"] = hit
    # D by MITM multiple splits
    Ds = {}
    for sp in (9, 8, 10):
        Ds[sp] = al.build_D_mitm(rref, split_left=sp)
    rec["D_splits"] = {str(sp): int(len(D)) for sp, D in Ds.items()}
    base = Ds[9]
    rec["D_splits_all_equal_lex"] = all(al.D_sets_equal_lex(base, D) for D in Ds.values())
    rec["D_digest_lex"] = al.D_digest_lex(base)
    rec["D_digest_lex_by_split"] = {str(sp): al.D_digest_lex(D) for sp, D in Ds.items()}
    rec["D"] = int(len(base))
    rec["D_validity"] = al.D_valid(rref, base)
    wh = {str(k): v for k, v in sorted(al.weight_hist(base).items())}
    rec["D_weight_histogram"] = wh
    # independent exact DP weight histogram
    tdp = time.time()
    dp_hist = weight_hist_dp(rref)
    rec["D_weight_histogram_dp"] = {str(k): v for k, v in dp_hist.items()}
    rec["D_weight_histogram_dp_matches_mitm"] = (
        {str(k): v for k, v in dp_hist.items()} == wh)
    rec["D_size_dp"] = int(sum(dp_hist.values()))
    rec["D_size_dp_matches_mitm"] = rec["D_size_dp"] == rec["D"]
    rec["dp_wall_seconds"] = round(time.time() - tdp, 3)
    # float trie
    st = al.trie_float(base, want_levels=True)
    levels = st.pop("levels")
    rec["stats_float"] = st
    rec["levels_float"] = levels
    # Decimal70 trie
    td = al.trie_decimal(base, prec=70)
    rec["stats_decimal70"] = {k: al.dec_to_str(td[k]) for k in DEC_KEYS}
    # Decimal160 trie (settles last printed digits of the Decimal70 / Decimal80 claims)
    td160 = al.trie_decimal(base, prec=160)
    rec["stats_decimal160"] = {k: al.dec_to_str(td160[k]) for k in DEC_KEYS}
    s70_rphi = al.dec_to_str(td["R_phi"])
    s160_rphi = al.dec_to_str(td160["R_phi"])
    _cp = 0
    for _a, _b in zip(s70_rphi, s160_rphi):
        if _a != _b:
            break
        _cp += 1
    rec["decimal70_vs_decimal160"] = {
        "R_phi_abs_diff": al.dec_to_str(abs(td["R_phi"] - td160["R_phi"])),
        "R2_abs_diff": al.dec_to_str(abs(td["R2"] - td160["R2"])),
        "R_phi_common_prefix_len": _cp,
    }
    # independent pure-Python recursive evaluator (separate code path from numpy trie)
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
    # claim comparisons (float, tolerance 1e-10)
    cc = {}
    okc = True
    for k in NUM_KEYS:
        v = float(st[k]); c = float(CLAIM[k]); diff = abs(v - c)
        passed = bool(diff <= 1e-10)
        cc[k] = {"claimed": c, "computed": v, "abs_diff": diff, "agree": passed}
        okc = okc and passed
    rec["claims_float"] = cc
    # brief decimal70 claim exact
    d = td["R_phi"]; c = Decimal(CLAIM["R_phi_decimal70"])
    rec["claims_decimal70_R_phi"] = {
        "claimed_str": CLAIM["R_phi_decimal70"],
        "computed_str": al.dec_to_str(d),
        "abs_diff": al.dec_to_str(abs(d - c)),
        "agree": bool(abs(d - c) < Decimal("1e-66")),
    }
    okc = okc and rec["claims_decimal70_R_phi"]["agree"]
    # Phase84 brief also prints w3's Decimal80 R_phi; compare against Decimal160 truth
    W3_RPHI80 = "0.8201487036600281658577678895733808781464077347795470474464486095301803406474230"
    s160 = al.dec_to_str(td160["R_phi"])
    s70 = al.dec_to_str(td["R_phi"])
    try:
        _oldprec = getcontext().prec
        getcontext().prec = 200
        _rounded80 = format(td160["R_phi"].quantize(Decimal(1).scaleb(-79)), "f")
        getcontext().prec = _oldprec
    except Exception:
        _rounded80 = None
    rec["claims_decimal80_w3_R_phi"] = {
        "claimed_str": W3_RPHI80,
        "computed_decimal160_str": s160,
        "brief_prefix_match_to_80": s160[:len(W3_RPHI80)] == W3_RPHI80,
        "decimal70_prefix_match_to_80": s70[:len(W3_RPHI80)] == W3_RPHI80,
        "decimal160_rounded_79dp": _rounded80,
        "w3_equals_decimal160_rounded_79dp": (_rounded80 == W3_RPHI80) if _rounded80 else None,
        "agreement_prefix_len": next((i for i, (a, b) in enumerate(zip(s160, W3_RPHI80)) if a != b), min(len(s160), len(W3_RPHI80))),
        "abs_diff_decimal160_vs_w3": al.dec_to_str(abs(td160["R_phi"] - Decimal(W3_RPHI80))),
    }
    structural = {
        "n": n == CLAIM["n"],
        "rank": len(rref) == CLAIM["rank"],
        "pivots": piv == CLAIM["pivots"],
        "D": rec["D"] == CLAIM["D"],
        "bad": hit["bad_nonzero"] == CLAIM["bad"],
        "nonzero_words": hit["nonzero_words"] == CLAIM["nonzero_words"],
        "K_is_RREF": rec["K_is_RREF"],
        "D_valid": rec["D_validity"]["all_valid"],
        "D_splits_equal": rec["D_splits_all_equal_lex"],
        "D_dp_histogram_matches": rec["D_weight_histogram_dp_matches_mitm"],
        "D_dp_size_matches": rec["D_size_dp_matches_mitm"],
        "recursive_eval_agrees": rec["crosscheck_recursive"]["all_agree_1e-11"],
    }
    rec["claims_structural"] = structural
    okc = okc and all(structural.values())
    # provenance compare with Phase 69 w2 best_known.json (read-only)
    prov = {"source": str(P69_BEST), "present": P69_BEST.exists()}
    if P69_BEST.exists():
        bk = json.loads(P69_BEST.read_text())
        prov["keys"] = list(bk.keys())
        if "K" in bk:
            Kb = [[int(v) % al.P for v in row] for row in bk["K"]]
            prov["K_equals_brief_pinned_RREF"] = (Kb == Kmod)
            prov["R_phi_reported"] = bk.get("R_phi")
            prov["D_reported"] = bk.get("D")
    rec["provenance_phase69_w2_best_known"] = prov
    rec["all_claims_agree"] = bool(okc)
    rec["verdict"] = "PASS" if okc else "FAIL"
    rec["wall_seconds"] = round(time.time() - t0, 3)

    (OUT / "ptc_phase84_baseline_audit.json").write_text(json.dumps(rec, indent=1))
    print("VERDICT:", rec["verdict"])
    print("n=%d rank=%d pivots=%s K_is_RREF=%s" % (n, len(rref), piv, rec["K_is_RREF"]))
    print("hitting bad=%d/%d" % (hit["bad_nonzero"], hit["nonzero_words"]))
    print("D=%d splits=%s equal=%s valid=%s" % (
        rec["D"], rec["D_splits"], rec["D_splits_all_equal_lex"], rec["D_validity"]["all_valid"]))
    print("D histogram =", wh)
    print("DP histogram matches:", rec["D_weight_histogram_dp_matches_mitm"], "size_dp:", rec["D_size_dp"])
    print("R_phi float=%.16f -> dec70=%s" % (st["R_phi"], rec["stats_decimal70"]["R_phi"]))
    print("R2 float=%.16f -> dec70=%s" % (st["R2"], rec["stats_decimal70"]["R2"]))
    print("all_claims_agree:", rec["all_claims_agree"], "structural:", structural)
    print("wall:", rec["wall_seconds"], "s")
    if not okc:
        print("FAILURES:", json.dumps(rec["claims_float"], indent=1))
        sys.exit(1)


if __name__ == "__main__":
    main()
