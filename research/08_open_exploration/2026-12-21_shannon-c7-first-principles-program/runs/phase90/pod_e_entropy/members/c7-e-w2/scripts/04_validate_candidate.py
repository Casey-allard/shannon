#!/usr/bin/env python3
"""p90-w2: exact independent validation of an n9 rank3 hitting candidate.

Usage:
  python3 -B -W error scripts/04_validate_candidate.py --label NAME \
      (--rref '[[...],[...],[...]]' | --state 'c0,...,c8' | --json FILE)
If neither is supplied, validates the K_ORDER baseline.
Emits JSON (and optionally --out path): rank/pivots, direct+mask hitting hist,
D enum vs 3^9 brute, Decimal180 metrics, float order DP all 9!, delta vs
baseline, and n30 / n48 / n51 / other-product propagation compares.
Fresh Phase90 exact additive records for n48 and n51 come from the
Phase89 verified authoritative additive values (pod_v_verify/c7-v-w2).
"""
from __future__ import annotations
import argparse, hashlib, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

BASE_RPHI_S = "0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720"
N15_RPHI_S = "0.687484956050986319391373981148873460695794098531819743712886993026"
N21_RPHI = ("0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797138903261014155775350240573325588298551749340205268979920597331265583454810750337244290581347309973415492182078")
N30_RECORD = "1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131454"
N48_RECORD = "2.18601180104485835274682174521658027509676337614494616938991587022745599721356165278794758623331734857394790313547209080269093831428902549143231955655789047717800981289333253827319681063870261164147508144145216407161728660982714254809435838"
N51_RECORD = "2.3127609075529493953731337594998467838427553281436791492650874844497380620870361212473260585406199140240653276794271861973721475535642245593039234540157088169022125455199257331911866419530655415095432821340801886641370172428640004"
# thresholds on a single n9 R_phi to improve additive product records (brief)
PRODUCT_THRESHOLDS = {
    "n18_n9sq": ("0.8201487037", 2, None),
    "n27_n9cube": ("1.2437452145", 3, None),
    "n24_n15n9": ("1.09938847", 0, "n15"),
}


def hitting_direct(M):
    total = bad = 0
    hist = {}
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if a == b == c == 0:
                    continue
                total += 1
                n = 0
                for j in range(9):
                    s = (a * M[0][j] + b * M[1][j] + c * M[2][j]) % 7
                    if s == 3 or s == 4:
                        n += 1
                hist[n] = hist.get(n, 0) + 1
                if n == 0:
                    bad += 1
    return total, bad, hist


def order_dp(D, wt, tol=1e-10):
    D = np.asarray(D, dtype=np.int8); m, n = D.shape
    wt = np.asarray(wt, dtype=np.int64)
    p = L.U_POW[wt]; p = p / p.sum()
    Ea = float(np.dot(p, wt.astype(np.float64))); target = Ea * L.LN1U
    dig = D.astype(np.int32) + 1
    nmask = 1 << n
    keys = np.zeros((nmask, m), dtype=np.int64)
    for mask in range(1, nmask):
        lb = mask & (-mask); b = lb.bit_length() - 1
        keys[mask] = keys[mask ^ lb] * 3 + dig[:, b]
    cost = np.full((nmask, n), np.nan)
    for mask in range(nmask - 1):
        uq, inv = np.unique(keys[mask], return_inverse=True)
        inv = inv.astype(np.int32); ng = len(uq)
        gm = np.bincount(inv, weights=p, minlength=ng).astype(np.float64)
        for j in range(n):
            if (mask >> j) & 1:
                continue
            ck = inv * 3 + dig[:, j]
            cm = np.bincount(ck, weights=p, minlength=ng * 3).reshape(ng, 3)
            ratio = cm / gm[:, None]
            C = np.sum(ratio * ratio, axis=1)
            Cc = np.clip(C, 1.0 / 3.0, 1.0)
            cost[mask, j] = float(np.dot(gm, L.phi_float(Cc)))
    INF = 1e100
    dp = np.full(nmask, INF); cnt = np.zeros(nmask, dtype=np.int64); dp[0] = 0.0; cnt[0] = 1
    for mask in range(nmask):
        for j in range(n):
            if (mask >> j) & 1:
                continue
            nv = mask | (1 << j); v = dp[mask] + cost[mask, j]
            if v < dp[nv] - tol:
                dp[nv] = v; cnt[nv] = cnt[mask]
            elif abs(v - dp[nv]) <= tol:
                cnt[nv] += cnt[mask]
                if v < dp[nv]:
                    dp[nv] = v
    return {"R_phi_opt": float(dp[-1] - target), "n_opt_orders": int(cnt[-1])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", default="candidate")
    ap.add_argument("--rref", default=None)
    ap.add_argument("--state", default=None)
    ap.add_argument("--json", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    t0 = time.time()
    src = args.json
    if args.rref is not None:
        K = json.loads(args.rref)
        src = "rref"
    elif args.state is not None:
        st = tuple(int(x) for x in args.state.split(","))
        assert len(st) == 9
        cols_in = tuple(int(L.CANON[x]) for x in st)
        key, piv = L.rref_key_from_cols(cols_in)
        assert key is not None and len(piv) == 3
        K = [[int(x) for x in row] for row in key]
        src = "state"
    elif src is not None:
        d = json.loads(Path(src).read_text())
        if "RREF" in d:
            K = d["RREF"]
        elif "key" in d:
            K = d["key"]
        elif "best_key" in d:
            K = d["best_key"]
        elif "K" in d:
            K = d["K"]
        elif "state" in d:
            cols_in = tuple(int(L.CANON[int(x)]) for x in d["state"])
            key, piv = L.rref_key_from_cols(cols_in); K = [[int(x) for x in row] for row in key]
        elif "best_state" in d:
            cols_in = tuple(int(L.CANON[int(x)]) for x in d["best_state"])
            key, piv = L.rref_key_from_cols(cols_in); K = [[int(x) for x in row] for row in key]
        else:
            raise SystemExit("no RREF/key/state in json")
    else:
        K = [[int(x) for x in row] for row in L.K9]
        src = "baseline_default"

    K = [[int(x) % 7 for x in row] for row in K]
    A, piv = L.rref_mod7(K)
    cols = L.mat_to_cols(K)
    cc = tuple(int(L.CANON[c]) for c in cols)
    total, bad, hh = hitting_direct(K)
    bad_mask = L.cols_hit_count(cc)
    rank_ok = len(piv) == 3 and [[int(x) for x in row] for row in A] == K
    key = tuple(tuple(r) for r in K) if rank_ok else None
    if key is None:
        key, lenp = L.rref_key_from_cols(cc)
    assert key is not None
    D, wt = L.D_from_rref(key)
    D_brute, wt_b = L.D_bruteforce(cols)
    D_set_equal = L.D_rows_set(D) == L.D_rows_set(D_brute)
    hist = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    rows = sorted(bytes(int(x) & 0xFF for x in r) for r in D.tolist())
    ddig = hashlib.sha256(b"".join(rows) + str(D.shape).encode()).hexdigest()
    rf = L.trie_stats(D, wt)
    dec80 = L.trie_decimal(D, wt, prec=80)
    dec180 = L.trie_decimal(D, wt, prec=180)
    r180 = {nm: L.dec_str(dec180[kk], 180) for nm, kk in
            (("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
             ("R_full", "R_full"), ("HminusL", "HminusL"))}
    getcontext().prec = 300
    rphi_dec = dec180["R_phi"]
    # compare at the published 180-fractional-digit precision
    cand = Decimal(L.dec_str(rphi_dec, 180))
    base = Decimal(BASE_RPHI_S)
    n15 = Decimal(N15_RPHI_S)
    delta_vs_base = cand - base
    n21 = Decimal(N21_RPHI)
    n30_calc = n21 + cand
    n30_rec = Decimal(N30_RECORD)
    n30_calc_q = Decimal(L.dec_str(n30_calc, 180))
    n30_delta = n30_calc_q - n30_rec
    prod = {}
    for nm, (rec_s, mult, fac) in PRODUCT_THRESHOLDS.items():
        rec = Decimal(rec_s)
        if fac == "n15":
            threshold = rec - n15
            product = n15 + cand
            delta_current = product - rec
        else:
            threshold = rec / mult
            product = mult * cand
            delta_current = product - rec
        prod[nm] = {"record": rec_s, "threshold_n9_Rphi": L.dec_str(threshold, 100),
                    "candidate_product_Rphi": L.dec_str(product, 100),
                    "delta_product_vs_record": L.dec_str(delta_current, 100),
                    "improves_record": bool(delta_current < 0)}
    odp = order_dp(D, wt)
    ident_opt = abs(odp["R_phi_opt"] - rf["R_phi"]) <= 1e-11
    out = {
        "label": args.label, "source": src, "seconds": round(time.time() - t0, 2),
        "RREF": K, "pivots": [int(x) for x in piv], "is_rref_rank3": bool(rank_ok),
        "cols": [int(x) for x in cols], "canonical_state": [int(x) for x in cc],
        "hitting_total": total, "hitting_bad_direct": bad, "hitting_bad_mask": int(bad_mask),
        "hit_hist": hh,
        "D": int(D.shape[0]), "D_brute": int(D_brute.shape[0]),
        "D_set_equal_brute": bool(D_set_equal), "D_weight_hist": hist,
        "D_digest_lex_w5": ddig,
        "float": {k: rf[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z")},
        "decimal180": r180,
        "delta_Rphi_vs_baseline_decimal": str(delta_vs_base),
        "strictly_below_baseline_Rphi": bool(cand < base),
        "R_phi_positive": bool(rphi_dec > 0),
        "R2_positive": bool(dec180["R2"] > 0),
        "order_dp": {**odp, "identity_is_optimum": bool(ident_opt)},
        "n30_propagation": {
            "formula": "n21 D7721 xor candidate n9 (additive R_phi)",
            "n21_R_phi_ref": N21_RPHI,
            "candidate_n9_R_phi": r180["R_phi"],
            "candidate_n30_R_phi": L.dec_str(n30_calc, 180),
            "n30_current_record": N30_RECORD,
            "delta_vs_n30_record": L.dec_str(n30_delta, 100),
            "strictly_better_n30": bool(n30_delta < -(Decimal(10) ** (-150))),
            "n30_matches_record_within_1e-150": bool(abs(n30_delta) < Decimal(10) ** (-150)),
            "candidate_n9_D": int(D.shape[0]),
            "candidate_n30_D": 7721 * int(D.shape[0]),
        },
        "n48_propagation": {
            "formula": "n21 D7721 xor n18 D2069 xor candidate n9 (additive R_phi)",
            "candidate_n48_R_phi": L.dec_str(Decimal(N48_RECORD) + delta_vs_base, 180),
            "n48_current_record": N48_RECORD,
            "delta_vs_n48_record": L.dec_str(delta_vs_base, 100),
            "strictly_better_n48": bool(delta_vs_base < 0),
            "candidate_n48_D": 7721 * 2069 * int(D.shape[0]),
            "candidate_n48_D_if_D47": 7721 * 2069 * 47,
        },
        "n51_propagation": {
            "formula": "n21^2 xor candidate n9 (equiv n30 xor n21; additive R_phi)",
            "candidate_n51_R_phi": L.dec_str(Decimal(N51_RECORD) + delta_vs_base, 180),
            "n51_current_record": N51_RECORD,
            "delta_vs_n51_record": L.dec_str(delta_vs_base, 100),
            "strictly_better_n51": bool(delta_vs_base < 0),
            "candidate_n51_D": 7721 * 7721 * int(D.shape[0]),
            "candidate_n51_D_if_D47": 7721 * 7721 * 47,
        },
        "other_products": prod,
    }
    if args.out:
        Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in
                      ("label", "is_rref_rank3", "pivots", "hitting_bad_direct",
                       "hitting_bad_mask", "D", "D_brute", "D_set_equal_brute",
                       "D_weight_hist", "strictly_below_baseline_Rphi",
                       "R_phi_positive", "R2_positive", "order_dp",
                       "n30_propagation", "n48_propagation",
                       "n51_propagation", "other_products")}, indent=1))
    print("Rphi_180:", r180["R_phi"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
