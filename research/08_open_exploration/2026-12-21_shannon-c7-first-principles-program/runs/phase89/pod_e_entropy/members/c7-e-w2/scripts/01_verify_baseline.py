#!/usr/bin/env python3
"""p89-w2: independent exact verification of the Phase89 n9 K_ORDER baseline.

K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
(canonical RREF, rank3, pivots [0,2,4], hitting bad 0/342, D=47).
Checks: rank/RREF/pivots, independent direct 342-word hitting, D RREF free-col
enumeration vs direct all-3^9 signed-vector brute force, weight hist, D digest,
float metrics, Decimal 100/180/220 metrics against the brief tokens,
exact 2^9 Boolean-lattice order DP over all 9! orders, and n30 additive
propagation n21 D7721 xor K_ORDER against the recorded n30 value.
"""
from __future__ import annotations
import hashlib, json, math, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

K = [[1, 4, 0, 5, 0, 6, 1, 6, 4],
     [0, 0, 1, 0, 0, 1, 0, 3, 5],
     [0, 0, 0, 0, 1, 4, 2, 4, 6]]
EXPECT_HIST = {0: 1, 3: 2, 4: 2, 5: 4, 6: 10, 7: 18, 8: 10}
EXPECT_D = 47
EXPECT_KEY16 = "f6cf1b9ffa37d333"
EXPECT_DDIGEST = "e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc"
EXPECT_HIT_HIST = {1: 66, 2: 106, 3: 98, 4: 54, 5: 14, 6: 4}
EXPECT_N_OPT_ORDERS = 120

BRIEF_DEC180 = {
    "R_phi": "0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720",
    "R2": "0.142756565792351010563480208229452186371470107371155175553098363473258025839189471211336794765867167157510562805809667441734163672150491761232161190034625067263540249199930798506200",
    "R_J": "0.087209453713094078247523074262141225693021026016349813633499703565543608031975857543079780378336056129867669007927145162850278710742710034171662882924359700426917832925706016153851",
    "R_full": "-0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362266011628682038235376998376755505",
    "HminusL": "0.882103906111356573198942658114172963500414408632462322147333541337252519420317917042555555597655149169788595826671255152689748311711120451653604246621466395618100817241286489441821",
}
N21_D7721_RPHI = ("0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797138903261014155775350240573325588298551749340205268979920597331265583454810750337244290581347309973415492182078")
N30_RECORD_RPHI = ("1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131454")


def hitting_direct_vec(M):
    total = 0
    bad = 0
    hit_hist = {}
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if a == 0 and b == 0 and c == 0:
                    continue
                total += 1
                n = 0
                for j in range(9):
                    s = (a * M[0][j] + b * M[1][j] + c * M[2][j]) % 7
                    if s == 3 or s == 4:
                        n += 1
                hit_hist[n] = hit_hist.get(n, 0) + 1
                if n == 0:
                    bad += 1
    return total, bad, hit_hist


def order_dp_with_count(D, wt=None, tol=1e-10):
    """Exact min R_phi over all 9! orders + count of float-optimal orders."""
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    if wt is None:
        wt = np.count_nonzero(D, axis=1).astype(np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    p = L.U_POW[wt]
    p = p / p.sum()
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    dig = (D.astype(np.int32) + 1)
    nmask = 1 << n
    keys = np.zeros((nmask, m), dtype=np.int64)
    for mask in range(1, nmask):
        lb = mask & (-mask)
        b = lb.bit_length() - 1
        keys[mask] = keys[mask ^ lb] * 3 + dig[:, b]
    cost = np.full((nmask, n), np.nan)
    for mask in range(nmask - 1):
        uq, inv = np.unique(keys[mask], return_inverse=True)
        inv = inv.astype(np.int32)
        ng = len(uq)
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
    dp = np.full(nmask, INF)
    cnt = np.zeros(nmask, dtype=np.int64)
    dp[0] = 0.0
    cnt[0] = 1
    for mask in range(nmask):
        for j in range(n):
            if (mask >> j) & 1:
                continue
            nv = mask | (1 << j)
            v = dp[mask] + cost[mask, j]
            if v < dp[nv] - tol:
                dp[nv] = v
                cnt[nv] = cnt[mask]
            elif abs(v - dp[nv]) <= tol:
                cnt[nv] += cnt[mask]
                if v < dp[nv]:
                    dp[nv] = v
    full = nmask - 1
    return {"R_phi_opt": float(dp[full] - target), "n_opt_orders": int(cnt[full])}


def main():
    t0 = time.time()
    checks = []

    def chk(name, cond, detail=None):
        checks.append({"name": name, "pass": bool(cond),
                       **({"detail": detail} if detail is not None else {})})

    A, piv = L.rref_mod7(K)
    chk("rank3", len(piv) == 3, len(piv))
    chk("pivots_024", tuple(piv) == (0, 2, 4), list(piv))
    chk("K_is_rref", [[int(x) for x in r] for r in A] == K)
    key_str = hashlib.sha256(json.dumps(K).encode()).hexdigest()[:16]
    chk("K_sha16_f6cf", key_str == EXPECT_KEY16, key_str)

    cols = L.mat_to_cols(K)
    total, bad, hh = hitting_direct_vec(K)
    chk("hitting_total342", total == 342, total)
    chk("hitting_bad0_direct", bad == 0, bad)
    chk("hitting_hist_matches_w3", hh == EXPECT_HIT_HIST, hh)
    chk("hitting_bad0_mask", L.cols_hit_count(cols) == 0, L.cols_hit_count(cols))

    key = tuple(tuple(r) for r in K)
    D_rref, wt = L.D_from_rref(key)
    D_brute, wt_b = L.D_bruteforce(cols)
    chk("D_enum_count47", D_rref.shape[0] == EXPECT_D, int(D_rref.shape[0]))
    chk("D_brute_count47", D_brute.shape[0] == EXPECT_D, int(D_brute.shape[0]))
    chk("D_sets_equal_brute_vs_enum",
        L.D_rows_set(D_rref) == L.D_rows_set(D_brute))
    hist = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
    chk("D_weight_hist", hist == EXPECT_HIST, hist)
    rows = sorted(bytes(int(x) & 0xFF for x in r) for r in D_rref.tolist())
    dd = hashlib.sha256(b"".join(rows) + str(D_rref.shape).encode()).hexdigest()
    chk("D_digest_lex_w5_e2ca", dd == EXPECT_DDIGEST, dd)
    dd2 = hashlib.sha256(b"".join(rows)).hexdigest()
    d_own = {"lex_w5": dd, "lex_noshape": dd2}

    rf = L.trie_stats(D_rref, wt)
    chk("float_D_size", rf["D_size"] == 47)
    chk("float_Rphi", abs(rf["R_phi"] - 0.4189652872167109784) < 5e-16,
        repr(rf["R_phi"]))
    chk("float_R2", abs(rf["R2"] - 0.14275656579235101056) < 5e-15,
        repr(rf["R2"]))
    chk("float_RJ", abs(rf["R_J"] - 0.0872094537130940782475) < 5e-15,
        repr(rf["R_J"]))
    chk("float_Rfull", abs(rf["R_full"] - (-0.12452324283567854874)) < 5e-15,
        repr(rf["R_full"]))
    chk("float_HminusL", abs(rf["HminusL"] - 0.8821039061113565732) < 5e-15,
        repr(rf["HminusL"]))

    base_state = L.canon_state(cols)
    r_can = L.eval_cols(base_state)
    chk("canon_state_same_float_Rphi",
        abs(r_can["R_phi"] - rf["R_phi"]) < 1e-15,
        {"canon": r_can["R_phi"], "raw": rf["R_phi"]})
    chk("canon_state_D47", r_can["D_size"] == 47, r_can["D_size"])

    # Exact Decimal metrics vs brief tokens
    dec100 = L.trie_decimal(D_rref, wt, prec=100)
    dec180 = L.trie_decimal(D_rref, wt, prec=180)
    dec220 = L.trie_decimal(D_rref, wt, prec=220)
    got180 = {
        "R_phi": L.dec_str(dec180["R_phi"], 180),
        "R2": L.dec_str(dec180["R2"], 180),
        "R_J": L.dec_str(dec180["R_J"], 180),
        "R_full": L.dec_str(dec180["R_full"], 180),
        "HminusL": L.dec_str(dec180["HminusL"], 180),
    }
    for nm, ref in BRIEF_DEC180.items():
        got = got180[nm]
        # Brief R_phi/R2/R_J/HminusL tokens are cut, not rounded; compare prefix.
        n = min(len(got), len(ref))
        same = got[:len(ref)] == ref or got[:n] == ref[:n]
        chk("decimal180_%s_matches_brief" % nm, same,
            {"got_prefix": got[:70], "ref_prefix": ref[:70]})
    got220 = {
        "R_phi": L.dec_str(dec220["R_phi"], 220),
        "R2": L.dec_str(dec220["R2"], 220),
        "R_J": L.dec_str(dec220["R_J"], 220),
        "R_full": L.dec_str(dec220["R_full"], 220),
        "HminusL": L.dec_str(dec220["HminusL"], 220),
    }
    chk("decimal180_Rphi_positive", dec180["R_phi"] > 0)
    chk("decimal180_R2_positive", dec180["R2"] > 0)
    chk("decimal180_RJ_positive", dec180["R_J"] > 0)
    chk("decimal180_Rfull_negative", dec180["R_full"] < 0)
    chk("decimal100_180_agree_Rphi",
        L.dec_str(dec100["R_phi"], 80) == L.dec_str(dec180["R_phi"], 80))

    # exact order DP all 9!
    odp = order_dp_with_count(D_rref, wt, tol=1e-10)
    chk("order_dp_identity_is_optimum",
        abs(odp["R_phi_opt"] - rf["R_phi"]) <= 1e-11,
        {"opt": odp["R_phi_opt"], "identity": rf["R_phi"],
         "n_opt_orders": odp["n_opt_orders"]})
    chk("order_dp_n_opt_120", odp["n_opt_orders"] == EXPECT_N_OPT_ORDERS,
        odp["n_opt_orders"])

    # additive n30 propagation baseline
    getcontext().prec = 280
    n21 = Decimal(N21_D7721_RPHI)
    n30_ref = Decimal(N30_RECORD_RPHI)
    n30_calc = n21 + dec180["R_phi"]
    diff30 = abs(n30_calc - n30_ref)
    chk("n30_baseline_additive_matches_record", diff30 < Decimal(10) ** (-180),
        {"n30_calc": L.dec_str(n30_calc, 180), "abs_diff": str(diff30)})

    out = {
        "label": "p89-w2 baseline exact verification (n9 K_ORDER, D47, rank3, piv [0,2,4])",
        "K": K, "rref_key_bits": key_str, "pivots": list(piv),
        "cols": list(cols), "canonical_state": [int(x) for x in base_state],
        "D": int(D_rref.shape[0]), "D_weight_hist": EXPECT_HIST,
        "D_digests": d_own, "hit_hist": hh,
        "float_metrics": {k: rf[k] for k in
                          ("D_size", "Z", "Ea", "target", "C_full", "R_phi",
                           "R2", "R_J", "R_full", "HminusL")},
        "decimal_180": got180,
        "decimal_220": got220,
        "order_dp": odp,
        "n30_baseline": {
            "n21_D7721_R_phi_ref": N21_D7721_RPHI,
            "n30_record_R_phi": N30_RECORD_RPHI,
            "n30_calc": L.dec_str(n30_calc, 180),
            "abs_diff": str(diff30),
        },
        "checks_total": len(checks),
        "checks_failed": sum(0 if c["pass"] else 1 for c in checks),
        "checks": checks,
        "seconds": round(time.time() - t0, 2),
        "status": "PASS" if all(c["pass"] for c in checks) else "FAIL",
    }
    (OUT / "01_verify_baseline.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in
                      ("status", "checks_total", "checks_failed", "seconds")},
                     indent=1))
    for c in checks:
        if not c["pass"]:
            print("FAILED:", c)
    print("order_dp:", odp)
    print("Rphi_180:", got180["R_phi"][:100])
    return 0 if out["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
