#!/usr/bin/env python3
"""p88-w2: independent exact verification of the NEW Phase87 n9 record baseline.

K = [[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]
(rank3, pivots [0,1,2], hitting bad 0/342, D=41).
Checks rank/pivots, direct 342-word hitting (both vectorized and bitmask),
D from RREF free-column enumeration vs direct all-3^9 signed-vector brute
force, weight histogram, digest, float metrics, converged Decimal 100/180
metrics against the w5-audited reference strings, alternate representatives,
and exact 2^9 Boolean-lattice order DP (all 9! coordinate orders).
"""
from __future__ import annotations
import json, math, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = HERE.parents[8]
REF_W5 = (ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/"
          "phase87/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase87_new_best_audit.json")
REF_PROP = (ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/"
            "phase87/pod_v_verify/c7-v-w5/outputs/independent_phase87_decimal_propagation.json")

K = [[1, 0, 0, 5, 5, 4, 4, 0, 4],
     [0, 1, 0, 0, 0, 2, 0, 0, 3],
     [0, 0, 1, 0, 4, 4, 0, 5, 2]]
EXPECT_HIST = {0: 1, 3: 2, 4: 4, 5: 4, 6: 6, 7: 14, 8: 8, 9: 2}
EXPECT_D = 41
EXPECT_RREF_KEY = "4d73b4b942934bd8"


def bit_concat_key(key):
    return "".join("".join(str(int(x)) for x in row) for row in key)


def hitting_direct_vec(M):
    """All 342 nonzero coefficient words c in F7^3; bad = no coordinate in {3,4}."""
    total = 0
    bad = 0
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if a == 0 and b == 0 and c == 0:
                    continue
                total += 1
                hit = False
                for j in range(9):
                    s = (a * M[0][j] + b * M[1][j] + c * M[2][j]) % 7
                    if s == 3 or s == 4:
                        hit = True
                        break
                if not hit:
                    bad += 1
    return total, bad


def order_dp_with_count(D, wt=None, tol=1e-10):
    """Exact min R_phi over all 9! orders + count of optimal orders."""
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

    # --- rank / RREF / pivots ---
    A, piv = L.rref_mod7(K)
    chk("rank3", len(piv) == 3, len(piv))
    chk("pivots_012", tuple(piv) == (0, 1, 2), list(piv))
    chk("K_is_rref", [[int(x) for x in row] for row in A] == K)
    import hashlib as _hl
    key_str = _hl.sha256(json.dumps(K).encode()).hexdigest()[:16]
    chk("rref_key_4d73", key_str == EXPECT_RREF_KEY, key_str)

    # --- hitting ---
    cols = L.mat_to_cols(K)
    total, bad = hitting_direct_vec(K)
    chk("hitting_total342", total == 342, total)
    chk("hitting_bad0_direct", bad == 0, bad)
    chk("hitting_bad0_mask", L.cols_hit_count(cols) == 0,
        L.cols_hit_count(cols))
    chk("hitting_mask_count342", L.NWORDS == 342)

    # --- D: RREF free-column enum vs direct 3^9 brute ---
    D_rref, wt = L.D_from_rref(tuple(tuple(r) for r in K))
    D_brute, wt_b = L.D_bruteforce(cols)
    chk("D_enum_count41", D_rref.shape[0] == EXPECT_D, int(D_rref.shape[0]))
    chk("D_brute_count41", D_brute.shape[0] == EXPECT_D, int(D_brute.shape[0]))
    chk("D_sets_equal_brute_vs_enum",
        L.D_rows_set(D_rref) == L.D_rows_set(D_brute))
    chk("D_weight_hist", {int(k): int(v) for k, v in
                          zip(*np.unique(wt, return_counts=True))} == EXPECT_HIST,
        {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))})
    rows = sorted(tuple(int(x) for x in r) for r in D_rref)
    import hashlib
    h_plus1 = hashlib.sha256(b"".join(bytes((x + 1) for x in r) for r in rows)).hexdigest()
    h_raw = hashlib.sha256(b"".join(bytes(x & 0xFF for x in r) for r in rows)).hexdigest()
    h_np = hashlib.sha256(D_rref.tobytes()).hexdigest()
    digests = {"lex_plus1": h_plus1, "lex_raw_int8": h_raw, "np_order": h_np}

    # --- float metrics ---
    rf = L.trie_stats(D_rref, wt, want_levels=False)
    chk("float_D_size", rf["D_size"] == 41)
    chk("float_Rphi", abs(rf["R_phi"] - 0.4270261299565181565) < 5e-16,
        repr(rf["R_phi"]))
    chk("float_R2", abs(rf["R2"] - 0.24943751747963279) < 5e-15, repr(rf["R2"]))
    chk("float_RJ", abs(rf["R_J"] - 0.19909195389280018) < 5e-15, repr(rf["R_J"]))
    chk("float_Rfull", abs(rf["R_full"] - (-0.026879713024961853)) < 5e-15,
        repr(rf["R_full"]))

    # --- canonical state baseline equals raw ---
    base_state = L.canon_state(cols)
    r_can = L.eval_cols(base_state)
    chk("canon_state_same_float_Rphi",
        abs(r_can["R_phi"] - rf["R_phi"]) < 1e-15,
        {"canon": r_can["R_phi"], "raw": rf["R_phi"]})
    chk("canon_state_D41", r_can["D_size"] == 41, r_can["D_size"])

    # --- alternate representatives ---
    alts = {}
    for nm, KM in (("w1", L.K9_ALT_W1), ("w2", L.K9_ALT_W2)):
        cc = L.mat_to_cols(KM)
        rr = L.eval_cols(cc)
        alts[nm] = {"R_phi": rr["R_phi"], "D": rr["D_size"],
                    "R2": rr["R2"], "same_as_base_float":
                    abs(rr["R_phi"] - rf["R_phi"]) < 1e-14 and rr["D_size"] == 41}
    chk("alts_same_float", all(a["same_as_base_float"] for a in alts.values()),
        alts)

    # --- exact Decimal 100 and 180 ---
    dec100 = L.trie_decimal(D_rref, wt, prec=100)
    dec180 = L.trie_decimal(D_rref, wt, prec=180)
    ref = None
    if REF_W5.exists():
        dj = json.loads(REF_W5.read_text())
        ref = dj["candidate"]
    exp = {}
    if ref is not None:
        dps = ref["decimal_precision_stability"]
        exp = {"R_phi": dps["Rphi_180"], "R2": dps["R2_180"],
               "RJ": dps["RJ_180"], "Rfull": dps["Rfull_180"],
               "HminusL": dps["HminusL_180"]}
    got180 = {
        "R_phi": L.dec_str(dec180["R_phi"], 180),
        "R2": L.dec_str(dec180["R2"], 180),
        "RJ": L.dec_str(dec180["R_J"], 180),
        "Rfull": L.dec_str(dec180["R_full"], 180),
        "HminusL": L.dec_str(dec180["HminusL"], 180),
    }
    # w5's stability strings were produced at ~180 significant digits and their
    # last 2 fractional digits are not converged; compare the stable 160-digit
    # prefix there.  REF_PROP is the higher-precision (219 frac digit) value.
    for nm in ("R_phi", "R2", "RJ", "Rfull", "HminusL"):
        if nm in exp:
            chk("decimal180_%s_w5_160digit_prefix" % nm,
                got180[nm][:162] == exp[nm][:162],
                {"got": got180[nm][:80], "expected": exp[nm][:80]})
    # brief hard-coded Rphi prefix (stable prefix, 160 digits checked)
    brief = ("0.4270261299565181565115956203554382495962722011936333328053721042167994303022618271319959511658910887294536149230296658977522311824256467372661078767730714278206")
    chk("decimal180_Rphi_matches_brief_prefix", got180["R_phi"].startswith(brief))
    # highest-precision reference (w5 independent propagation, 219 frac digits)
    if REF_PROP.exists():
        pj = json.loads(REF_PROP.read_text())["n9_winner_D41"]
        pmap = {"R_phi": ("Rphi", "R_phi"), "R2": ("R2", "R2"),
                "RJ": ("RJ", "R_J"), "Rfull": ("Rfull", "R_full"),
                "HminusL": ("HminusL", "HminusL")}
        getcontext().prec = 260
        hp = L.trie_decimal(D_rref, wt, prec=220)
        for nm, (pk, hk) in pmap.items():
            refv = Decimal(str(pj[pk]))
            got = hp[hk]
            chk("decimal220_%s_matches_w5_highprec" % nm,
                abs(got - refv) < Decimal(10) ** (-190),
                {"got": L.dec_str(got, 60), "ref": pj[pk][:64]})
        out_hp = {"R_phi": L.dec_str(hp["R_phi"], 219),
                  "R2": L.dec_str(hp["R2"], 219),
                  "RJ": L.dec_str(hp["R_J"], 219),
                  "Rfull": L.dec_str(hp["R_full"], 219),
                  "HminusL": L.dec_str(hp["HminusL"], 219)}
    else:
        out_hp = {}
    chk("decimal100_180_agree_Rphi",
        L.dec_str(dec100["R_phi"], 80) == L.dec_str(dec180["R_phi"], 80))
    chk("decimal180_Rphi_positive", dec180["R_phi"] > 0)
    chk("decimal180_R2_positive", dec180["R2"] > 0)

    # --- exact order DP over all 9! orders ---
    tdp = time.time()
    odp = order_dp_with_count(D_rref, wt, tol=1e-10)
    order_dp_seconds = time.time() - tdp
    ident_r = rf["R_phi"]
    chk("order_dp_opt_no_lower_than_identity",
        odp["R_phi_opt"] >= ident_r - 1e-12,
        {"opt": odp["R_phi_opt"], "identity": ident_r,
         "delta": odp["R_phi_opt"] - ident_r})
    chk("order_dp_identity_is_optimum",
        abs(odp["R_phi_opt"] - ident_r) <= 1e-11,
        {"opt": odp["R_phi_opt"], "identity": ident_r,
         "n_opt_orders": odp["n_opt_orders"]})

    out = {
        "label": "p88-w2 baseline exact verification (new Phase87 n9 record)",
        "K": K, "rref_key_bits": key_str, "pivots": list(piv),
        "cols": list(cols), "canonical_state": [int(x) for x in base_state],
        "D": int(D_rref.shape[0]),
        "D_weight_hist": EXPECT_HIST,
        "D_digests": digests,
        "float_metrics": {k: rf[k] for k in
                          ("D_size", "Z", "Ea", "target", "C_full", "R_phi",
                           "R2", "R_J", "R_full", "HminusL")},
        "decimal_180": {k: v for k, v in got180.items()},
        "decimal_220": out_hp,
        "w5_180_tail_note": "w5 stability strings end ...55020 (179 frac digits); higher-precision w5 propagation value ends ...550181818...; our prec-220 Decimal rounds at 180 frac digits to ...550182 and agrees with w5 high-precision reference to <1e-190 (both agree to 201 frac digits; embedded pi has 202 digits, so precision floor ~1e-201)",
        "decimal_100_80": {
            "R_phi": L.dec_str(dec100["R_phi"], 80),
            "R2": L.dec_str(dec100["R2"], 80),
            "RJ": L.dec_str(dec100["R_J"], 80),
            "Rfull": L.dec_str(dec100["R_full"], 80)},
        "order_dp": {**odp, "seconds": round(order_dp_seconds, 2)},
        "alternate_reps": alts,
        "checks_total": len(checks),
        "checks_failed": sum(0 if c["pass"] else 1 for c in checks),
        "checks": checks,
        "seconds": round(time.time() - t0, 2),
        "status": "PASS" if all(c["pass"] for c in checks) else "FAIL",
    }
    p = OUT / "01_verify_baseline.json"
    p.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in
                      ("status", "checks_total", "checks_failed", "seconds")},
                     indent=1))
    for c in checks:
        if not c["pass"]:
            print("FAILED:", c)
    print("D digests:", digests)
    print("order_dp:", odp)
    print("Rphi_180:", got180["R_phi"])
    return 0 if out["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
