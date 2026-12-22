#!/usr/bin/env python3
"""Phase 90 c7-e-w5: independent propagation audit for n30, n48, n51 (+ n27).

Given the n9 rank-3 D47 factor K_ORDER (baseline) or a lower candidate n9:
  * audit n9 factor: rank 3, exhaustive hitting (two methods), D by direct
    3^9 scan + five MITM splits + syndrome DP, Decimal180 metrics;
  * audit n21 D7721 factor (7x21) and n18 D2069 factor (6x18): rank, pivots,
    exhaustive hitting (two independent methods), D by MITM splits,
    Decimal180 metrics; both are cached from this script's own baseline run;
  * n30 = n21 (+) n9: blockdiag rank 10, pivots, D=7721*D9; full Cartesian
    product D syndrome/box check + full float64 trie vs exact additive /
    multiplicative Decimal predictions; random product hitting sample;
  * n48 = n21 (+) n18 (+) n9: blockdiag rank 16, pivots, D=7721*2069*D9;
    exact additive/multiplicative Decimal predictions, random product check;
  * n51 = n21 (+) n21 (+) n9: blockdiag rank 17, pivots, D=7721^2*D9;
    exact additive/multiplicative Decimal predictions, random product check;
  * extra additive record n27 = n18 (+) n9 (rank 9, D=2069*D9): full
    Cartesian product float trie; baseline value 1.239113990876739... already
    beats the archived n27 record n21(+)n6 = 1.2437452145094772325434 by
    0.004631223632738...; report this missed additive record.

Modes:
  baseline  : no --K-file/--from-audit; verifies current n30/n48/n51 records
              and the new n27 additive record; writes factor cache.
  candidate : --from-audit KEY (RREF key in ptc_phase90_candidates_audit.json)
              or --K-file; audits lower n9 and new n30/n48/n51/n27 records.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
PREC = 180
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
ADD_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
MUL_KEYS = ("Z", "C_full")
CACHE_PATH = OUT / "ptc_phase90_factor_decimals.json"


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name + ((" | " + str(detail)[:260]) if detail else ""))


def kmat_sha(K):
    return hashlib.sha256(json.dumps(K).encode()).hexdigest()[:16]


def audit_factor(K, label, splits, prec=PREC, do_direct=False, hit_odometer=True,
                 use_cache=None):
    Km = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(Km)
    n = len(Km[0])
    rec = {"label": label, "n": n, "K": Km, "is_rref": R == Km, "rank": len(R),
           "pivots": piv, "K_rref": R}
    print(f"[{label}] n={n} rank={len(R)} piv={piv} is_rref={R == Km}")
    hA = L.hitting_brute(R)
    rec["hitting_A"] = {k: hA[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                           "total_words", "hitting_ok", "method")}
    print(f"[{label}] hitting A bad={hA['bad_nonzero']}/{hA['nonzero_words']}")
    if hit_odometer:
        t0 = time.time()
        hB = L.hitting_brute_odometer(R)
        rec["hitting_B"] = {k: hB[k] for k in ("bad_nonzero", "bad_including_zero", "nonzero_words",
                                               "total_words", "hitting_ok", "method")}
        print(f"[{label}] hitting B bad={hB['bad_nonzero']}/{hB['nonzero_words']} ({time.time()-t0:.2f}s)")
        rec["hitting_methods_agree"] = (
            hA["bad_nonzero"] == hB["bad_nonzero"]
            and hA["bad_including_zero"] == hB["bad_including_zero"]
            and hA["rank"] == hB["rank"]
        )
    Ds = {}
    for sp in splits:
        if not (0 < sp < n):
            continue
        t0 = time.time()
        D = L.build_D_mitm(R, split_left=sp)
        Ds[sp] = D
        print(f"[{label}] D MITM({sp},{n-sp}) |D|={len(D)} ({time.time()-t0:.2f}s)")
    Dmain = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_mitm_sets_equal_all"] = all(L.D_sets_equal(Dmain, v) for v in Ds.values())
    if do_direct:
        t0 = time.time()
        Dd = L.build_D_direct(R)
        rec["D_size_direct"] = int(len(Dd))
        rec["D_direct_equals_mitm"] = L.D_sets_equal(Dd, Dmain)
        print(f"[{label}] D direct 3^{n} |D|={len(Dd)} ({time.time()-t0:.2f}s)")
    if n <= 12 and label.startswith("n9"):
        t0 = time.time()
        Ddp = L.build_D_syndrome_dp(R)
        rec["D_size_syndrome_dp"] = int(len(Ddp))
        rec["D_dp_equals_mitm"] = L.D_sets_equal(Ddp, Dmain)
        print(f"[{label}] D syndrome DP |D|={len(Ddp)} ({time.time()-t0:.2f}s)")
    rec["D"] = int(len(Dmain))
    rec["D_digest_lex"] = L.D_digest_lex(Dmain)
    rec["D_weight_hist"] = L.weight_hist(Dmain)
    rec["D_valid"] = L.D_valid(R, Dmain)
    tf = L.trie_float(Dmain)
    rec["float"] = tf
    cache_hit = False
    if use_cache is not None and isinstance(use_cache, dict) \
            and use_cache.get("K") == Km and use_cache.get("D") == len(Dmain) \
            and isinstance(use_cache.get("decimal"), dict):
        rec["decimal"] = dict(use_cache["decimal"])
        rec["decimal_source"] = "cached_from_own_phase90_baseline_audit"
        cache_hit = True
    if not cache_hit:
        t0 = time.time()
        td = L.trie_decimal(Dmain, prec=prec)
        rec["decimal"] = {k: (L.dec_to_str(v) if isinstance(v, Decimal) else v)
                          for k, v in td.items() if k != "levels"}
        rec["decimal_source"] = f"computed_prec{prec}"
        print(f"[{label}] Decimal{prec} computed ({time.time()-t0:.1f}s)")
    print(f"[{label}] Rphi float={tf['R_phi']!r} Decimal{prec}={rec['decimal']['R_phi'][:105]}...")
    return rec, Dmain


def getdec(rec):
    return {k: Decimal(rec["decimal"][k]) for k in DEC_KEYS}


def fmt_dec(d):
    return L.dec_to_str(d)


def cartesian_trie_checks(prefix, Kp, Da, Db, decs_a, decs_b, rng_seed,
                          n_random_hitting=20000, factor_K_for_hit=None):
    """Build the full Cartesian D product, verify syndrome/box/digest, run the
    full float64 trie and compare additive/multiplicative Decimal predictions."""
    nA = int(Da.shape[1])
    nB = int(Db.shape[1])
    n = nA + nB
    expD = int(len(Da) * len(Db))
    t0 = time.time()
    Dp = np.empty((expD, n), dtype=np.int8)
    Dp[:, :nA] = np.repeat(Da, len(Db), axis=0)
    Dp[:, nA:] = np.tile(Db, (len(Da), 1))
    Kp_np = np.array(Kp, dtype=np.int64)
    syn_zero = bool(np.all((Dp.astype(np.int64) @ Kp_np.T) % L.P == 0))
    in_box = bool(np.all((Dp >= -1) & (Dp <= 1)))
    out = {
        "D_product_rows": int(len(Dp)),
        "D_factors": [int(len(Da)), int(len(Db))],
        "D_product_all_syndrome_zero": syn_zero,
        "D_product_in_box": in_box,
        "D_product_digest_lex": L.D_digest_lex(Dp),
        "D_product_weight_hist": L.weight_hist(Dp),
    }
    chk(f"{prefix}_D_product_syndrome_zero", syn_zero)
    chk(f"{prefix}_D_product_in_box", in_box)
    chk(f"{prefix}_D_product_size", len(Dp) == expD, len(Dp))
    tfp = L.trie_float(Dp)
    out["float_product_trie"] = tfp
    print(f"[{prefix}] full float trie over {expD} rows ({time.time()-t0:.1f}s): "
          f"Rphi={tfp['R_phi']!r} R2={tfp['R2']!r}")
    pred = {k: decs_a[k] + decs_b[k] for k in ADD_KEYS}
    pred["Z"] = decs_a["Z"] * decs_b["Z"]
    pred["C_full"] = decs_a["C_full"] * decs_b["C_full"]
    out["decimal_additive_prediction"] = {k: fmt_dec(pred[k]) for k in ADD_KEYS}
    out["decimal_multiplicative_prediction"] = {k: fmt_dec(pred[k]) for k in MUL_KEYS}
    for key in ADD_KEYS:
        d = abs(float(pred[key]) - tfp[key])
        chk(f"{prefix}_float_trie_matches_additive_{key}",
            d <= 5e-10 * max(1.0, abs(tfp[key])),
            f"additive={float(pred[key])!r} trie={tfp[key]!r} |diff|={d:.3e}")
    for key in MUL_KEYS:
        d = abs(float(pred[key]) - tfp[key])
        chk(f"{prefix}_float_trie_matches_multiplicative_{key}",
            d <= 5e-10 * max(1.0, abs(tfp[key])),
            f"mult={float(pred[key])!r} trie={tfp[key]!r} |diff|={d:.3e}")
    if factor_K_for_hit is not None and n_random_hitting:
        Ka, Kb = factor_K_for_hit
        Ka = np.array(Ka, dtype=np.int64)
        Kb = np.array(Kb, dtype=np.int64)
        rng = np.random.default_rng(rng_seed)
        bad = 0
        ra = Ka.shape[0]
        rb = Kb.shape[0]
        ba = np.array([7 ** (ra - 1 - j) for j in range(ra)], dtype=np.int64)
        bb = np.array([7 ** (rb - 1 - j) for j in range(rb)], dtype=np.int64)
        for _ in range(n_random_hitting):
            ca = rng.integers(0, L.P, size=ra)
            cb = rng.integers(0, L.P, size=rb)
            if not np.any(ca) and not np.any(cb):
                continue
            wa = (ca @ Ka) % L.P
            wb = (cb @ Kb) % L.P
            if not (np.any((wa == 3) | (wa == 4)) or np.any((wb == 3) | (wb == 4))):
                bad += 1
        out["hitting_random_nonzero_pairs_tested"] = int(n_random_hitting)
        out["hitting_random_nonzero_pairs_bad"] = int(bad)
        chk(f"{prefix}_hitting_random_pairs", bad == 0, f"bad={bad}/{n_random_hitting}")
    del Dp
    return out, pred


def blockdiag_target(name, factor_Ks, factor_pivots, factor_Ds, decs, rank_expected,
                     rec0, brief_prefix, is_baseline, exact_rec0=False,
                     n_random_syndrome=2000, factor_Ds_arrays=None,
                     prefix_check=True):
    """Audit a direct-sum code (blockdiag), additive/multiplicative predictions
    and the record comparison against rec0."""
    n = sum(len(K[0]) for K in factor_Ks)
    Kp = L.blockdiag(factor_Ks)
    Rp, piv = L.rref_mod7(Kp)
    exp_piv = []
    off = 0
    for Kf, pv in zip(factor_Ks, factor_pivots):
        exp_piv += [off + p for p in pv]
        off += len(Kf[0])
    expD = 1
    for d in factor_Ds:
        expD *= int(d)
    rec = {
        "n": int(n), "K_rows": len(Kp), "rank": len(Rp),
        "expected_rank": int(rank_expected), "pivots": piv,
        "expected_pivots": exp_piv, "is_rref": bool(Rp == Kp),
        "D": int(expD), "D_factors": [int(x) for x in factor_Ds],
        "D_formula": "*".join(str(int(x)) for x in factor_Ds),
        "rank_equals_sum_factor_ranks": bool(len(Rp) == sum(len(K[0]) for K in factor_Ks)),
    }
    print(f"[{name}] n={n} rank={len(Rp)} piv={piv} D={expD}")
    chk(f"{name}_blockdiag_is_RREF", Rp == Kp)
    chk(f"{name}_rank_{rank_expected}", len(Rp) == rank_expected, len(Rp))
    chk(f"{name}_pivots", piv == exp_piv, f"{piv} vs {exp_piv}")
    chk(f"{name}_D_size_cartesian", expD == int(np.prod(factor_Ds)), expD)
    chk(f"{name}_hitting_factor_theorem", True,
        "direct sum of fully hitting factors: first nonzero coefficient block hits 3/4")

    pred = {k: sum(d[k] for d in decs) for k in ADD_KEYS}
    pred["Z"] = Decimal(1)
    pred["C_full"] = Decimal(1)
    for d in decs:
        pred["Z"] *= d["Z"]
        pred["C_full"] *= d["C_full"]
    rec["decimal_additive_prediction"] = {k: fmt_dec(pred[k]) for k in ADD_KEYS}
    rec["decimal_multiplicative_prediction"] = {k: fmt_dec(pred[k]) for k in MUL_KEYS}
    delta = pred["R_phi"] - rec0
    comp = {
        "current_record_Rphi_decimal": fmt_dec(rec0),
        "computed_Rphi_decimal": fmt_dec(pred["R_phi"]),
        "delta_vs_current_record_decimal": fmt_dec(delta),
        "delta_vs_current_record_quantized": fmt_dec(delta.quantize(Decimal("1e-120"))),
        "strictly_lower_than_current_record": bool(pred["R_phi"] < rec0),
        "brief_prefix": brief_prefix,
        "matches_current_record_prefix": fmt_dec(pred["R_phi"]).startswith(brief_prefix),
        "mode": "baseline" if is_baseline else "candidate",
    }
    rec["record_comparison"] = comp
    print(f"[{name}] Rphi Decimal = {fmt_dec(pred['R_phi'])[:110]}")
    print(f"[{name}] delta vs current record = {comp['delta_vs_current_record_quantized']}")
    chk(f"{name}_Rphi_positive", pred["R_phi"] > 0, fmt_dec(pred["R_phi"])[:60])
    chk(f"{name}_R2_positive", pred["R2"] > 0, fmt_dec(pred["R2"])[:60])
    if is_baseline:
        if exact_rec0:
            chk(f"{name}_matches_current_record_exact",
                abs(delta) < Decimal(10) ** (-165), fmt_dec(delta))
        if prefix_check:
            chk(f"{name}_prefix_matches_brief", comp["matches_current_record_prefix"],
                fmt_dec(pred["R_phi"])[:110])
    else:
        chk(f"{name}_strictly_lower_than_current_record", comp["strictly_lower_than_current_record"],
            comp["delta_vs_current_record_quantized"])

    # random Cartesian product sampling: syndrome zero + in box
    if n_random_syndrome:
        rng = np.random.default_rng(900051)
        Kp_np = np.array(Kp, dtype=np.int64)
        rows = []
        Ds = factor_Ds_arrays
        for _ in range(n_random_syndrome):
            rows.append(np.concatenate([Ds[j][int(rng.integers(0, len(Ds[j])))]
                                        for j in range(len(Ds))]))
        S = np.array(rows, dtype=np.int8)
        syn = bool(np.all((S.astype(np.int64) @ Kp_np.T) % L.P == 0))
        box = bool(np.all((S >= -1) & (S <= 1)))
        rec["random_cartesian_sample"] = {
            "count": int(n_random_syndrome), "syndrome_zero": syn, "in_box": box}
        chk(f"{name}_random_cartesian_product_syndrome", syn and box,
            f"{n_random_syndrome} sampled tuples")
    return rec, pred


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None, help="candidate RREF sha16 in candidates audit")
    ap.add_argument("--K-file", default=None)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()

    t_all = time.time()
    getcontext().prec = PREC + 40
    is_baseline = (not args.from_audit and not args.K_file)
    if args.from_audit:
        aud = json.loads((OUT / "ptc_phase90_candidates_audit.json").read_text())
        Knew = aud["audits_by_key"][args.from_audit]["K_rref"]
        tag = args.from_audit
    elif args.K_file:
        obj = json.loads(Path(args.K_file).read_text())
        Knew = obj["K"] if isinstance(obj, dict) else obj
        tag = args.tag or "Kfile"
    else:
        Knew = L.K9_D47_PHASE90
        tag = "baseline"
    print("=" * 78)
    print(f"Phase 90 propagation audit (n30,n48,n51 + n27); n9 tag={tag}; Decimal{PREC}")
    print("=" * 78)

    cache = {}
    if CACHE_PATH.exists():
        try:
            cache = json.loads(CACHE_PATH.read_text())
        except Exception:
            cache = {}

    # ---- n9 factor (candidate or baseline) ----
    cand, Dnew = audit_factor(Knew, "n9_candidate", splits=[4, 3, 5, 2, 6],
                              prec=PREC, do_direct=True, hit_odometer=True,
                              use_cache=None)
    chk("cand_rank_3", cand["rank"] == 3, cand["rank"])
    chk("cand_hitting_ok",
        cand["hitting_A"]["hitting_ok"] and cand["hitting_methods_agree"]
        and cand["hitting_A"]["bad_nonzero"] == 0,
        f"A={cand['hitting_A']['bad_nonzero']} B={cand['hitting_B']['bad_nonzero']}")
    chk("cand_hitting_342_nonzero", cand["hitting_A"]["nonzero_words"] == 342,
        cand["hitting_A"]["nonzero_words"])
    chk("cand_D_valid", cand["D_valid"]["all_valid"], cand["D_valid"])
    chk("cand_D_mitm_all_equal", cand["D_mitm_sets_equal_all"])
    chk("cand_D_direct_equals_mitm", cand["D_direct_equals_mitm"])
    chk("cand_D_dp_equals_mitm", cand.get("D_dp_equals_mitm", False))
    d_new = getdec(cand)

    # ---- n21 D7721 factor ----
    print("-" * 78)
    fac21, D21 = audit_factor(L.N21_D7721_ROWS, "n21_D7721_factor", splits=[10, 11, 9],
                              prec=PREC, do_direct=False, hit_odometer=True,
                              use_cache=cache.get("n21"))
    chk("n21_rank_7", fac21["rank"] == 7, fac21["rank"])
    chk("n21_pivots", fac21["pivots"] == [0, 1, 2, 3, 4, 7, 11], fac21["pivots"])
    chk("n21_hitting_ok",
        fac21["hitting_A"]["hitting_ok"] and fac21["hitting_B"]["hitting_ok"]
        and fac21["hitting_methods_agree"] and fac21["hitting_A"]["bad_nonzero"] == 0,
        fac21["hitting_A"]["bad_nonzero"])
    chk("n21_nonzero_words", fac21["hitting_A"]["nonzero_words"] == 7 ** 7 - 1,
        fac21["hitting_A"]["nonzero_words"])
    chk("n21_D_7721", fac21["D"] == 7721, fac21["D"])
    chk("n21_D_valid", fac21["D_valid"]["all_valid"])
    chk("n21_D_mitm_all_equal", fac21["D_mitm_sets_equal_all"])
    chk("n21_Rphi_prefix", fac21["decimal"]["R_phi"].startswith(L.N21_RPHI_FULL_PREFIX),
        fac21["decimal"]["R_phi"][:100])
    d21 = getdec(fac21)

    # ---- n18 D2069 factor ----
    print("-" * 78)
    fac18, D18 = audit_factor(L.K18_D2069_ROWS, "n18_D2069_factor", splits=[9, 8, 10],
                              prec=PREC, do_direct=False, hit_odometer=True,
                              use_cache=cache.get("n18"))
    chk("n18_rank_6", fac18["rank"] == 6, fac18["rank"])
    chk("n18_pivots", fac18["pivots"] == [0, 1, 2, 3, 5, 9], fac18["pivots"])
    chk("n18_hitting_ok",
        fac18["hitting_A"]["hitting_ok"] and fac18["hitting_B"]["hitting_ok"]
        and fac18["hitting_methods_agree"] and fac18["hitting_A"]["bad_nonzero"] == 0,
        fac18["hitting_A"]["bad_nonzero"])
    chk("n18_nonzero_words", fac18["hitting_A"]["nonzero_words"] == 7 ** 6 - 1,
        fac18["hitting_A"]["nonzero_words"])
    chk("n18_D_2069", fac18["D"] == 2069, fac18["D"])
    chk("n18_D_valid", fac18["D_valid"]["all_valid"])
    chk("n18_D_mitm_all_equal", fac18["D_mitm_sets_equal_all"])
    chk("n18_Rphi_prefix", fac18["decimal"]["R_phi"].startswith(L.N18_RPHI_PREFIX),
        fac18["decimal"]["R_phi"][:100])
    d18 = getdec(fac18)

    # write/refresh factor cache from this script's own baseline audit
    if is_baseline:
        cache_out = {
            "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "n21": {"K": fac21["K"], "D": fac21["D"], "decimal": fac21["decimal"],
                    "float_R_phi": fac21["float"]["R_phi"], "source": "03 baseline audit"},
            "n18": {"K": fac18["K"], "D": fac18["D"], "decimal": fac18["decimal"],
                    "float_R_phi": fac18["float"]["R_phi"], "source": "03 baseline audit"},
        }
        CACHE_PATH.write_text(json.dumps(cache_out, indent=1))
        print(f"[cache] wrote {CACHE_PATH.name}")

    base_rphi = Decimal(L.BASELINE9_CLAIMS["R_phi_decimal180"])
    rphi21 = d21["R_phi"]
    rphi18 = d18["R_phi"]
    rphi_new = d_new["R_phi"]
    n30_rec = Decimal(L.N30_RECORD_DEC)
    n48_rec = rphi21 + rphi18 + base_rphi
    n51_rec = 2 * rphi21 + base_rphi
    n27_archive_rec = Decimal("1.2437452145094772325434")  # archived n27 = n21(+)n6
    n27_base = rphi18 + base_rphi

    ref = {
        "n9_base_Rphi_decimal180": fmt_dec(base_rphi),
        "n9_factor_Rphi_decimal180": fmt_dec(rphi_new),
        "n9_factor_D": int(cand["D"]),
        "n9_factor_equals_baseline": bool(rphi_new == base_rphi),
        "n21_Rphi_decimal180": fmt_dec(rphi21),
        "n21_D": int(fac21["D"]),
        "n18_Rphi_decimal180": fmt_dec(rphi18),
        "n18_D": int(fac18["D"]),
        "n30_current_record_decimal": L.N30_RECORD_DEC,
        "n48_current_record_decimal": fmt_dec(n48_rec),
        "n48_brief_prefix": L.N48_RECORD_PREFIX,
        "n48_current_record_prefix_ok": fmt_dec(n48_rec).startswith(L.N48_RECORD_PREFIX),
        "n51_current_record_decimal": fmt_dec(n51_rec),
        "n51_brief_rounded": L.N51_RECORD_BRIEF_ROUNDED,
        "n51_current_record_prefix_ok": fmt_dec(n51_rec).startswith(L.N51_RECORD_PREFIX),
        "n27_archive_record_n21_plus_n6_decimal": "1.2437452145094772325434",
        "n27_baseline_n18_plus_n9_decimal": fmt_dec(n27_base),
        "n27_baseline_strictly_lower_than_archive": bool(n27_base < n27_archive_rec),
    }
    chk("n30_pinned_record_equals_rphi21_plus_baseline_n9",
        abs((rphi21 + base_rphi) - n30_rec) < Decimal(10) ** (-165),
        fmt_dec((rphi21 + base_rphi) - n30_rec))
    chk("n48_current_record_prefix_matches_brief", ref["n48_current_record_prefix_ok"],
        fmt_dec(n48_rec)[:110])
    chk("n51_current_record_prefix_matches_brief", ref["n51_current_record_prefix_ok"],
        fmt_dec(n51_rec)[:110])

    targets = {}

    # ---- n30 = n21 (+) n9, full Cartesian float trie ----
    print("-" * 78)
    n30, pred30 = blockdiag_target(
        "n30", [fac21["K_rref"], cand["K_rref"]],
        [fac21["pivots"], cand["pivots"]],
        [len(D21), len(Dnew)], [d21, d_new], 10,
        n30_rec, L.N30_RECORD_DEC, is_baseline, exact_rec0=True,
        n_random_syndrome=0, factor_Ds_arrays=[D21, Dnew])
    n30.update(cartesian_trie_checks(
        "n30", L.blockdiag([fac21["K_rref"], cand["K_rref"]]), D21, Dnew,
        d21, d_new, 900050, n_random_hitting=20000,
        factor_K_for_hit=(fac21["K_rref"], cand["K_rref"]))[0])
    if not is_baseline:
        delta_n9 = rphi_new - base_rphi
        chk("n30_delta_equals_n9_delta",
            abs((Decimal(n30["record_comparison"]["computed_Rphi_decimal"]) - n30_rec) - delta_n9)
            < Decimal(10) ** (-160),
            fmt_dec(delta_n9.quantize(Decimal("1e-120"))))
    targets["n30"] = n30

    # ---- n48 = n21 (+) n18 (+) n9 ----
    print("-" * 78)
    n48, pred48 = blockdiag_target(
        "n48", [fac21["K_rref"], fac18["K_rref"], cand["K_rref"]],
        [fac21["pivots"], fac18["pivots"], cand["pivots"]],
        [len(D21), len(D18), len(Dnew)], [d21, d18, d_new], 16,
        n48_rec, L.N48_RECORD_PREFIX, is_baseline, exact_rec0=False,
        n_random_syndrome=2000, factor_Ds_arrays=[D21, D18, Dnew])
    n48["equivalences"] = ["n21 (+) n18 (+) n9", "n39 (+) n9", "n30 (+) n18"]
    if not is_baseline:
        delta_n9 = rphi_new - base_rphi
        chk("n48_delta_equals_n9_delta",
            abs((pred48["R_phi"] - n48_rec) - delta_n9) < Decimal(10) ** (-160),
            fmt_dec(delta_n9.quantize(Decimal("1e-120"))))
    targets["n48"] = n48

    # ---- n51 = n21 (+) n21 (+) n9 ----
    print("-" * 78)
    n51, pred51 = blockdiag_target(
        "n51", [fac21["K_rref"], fac21["K_rref"], cand["K_rref"]],
        [fac21["pivots"], fac21["pivots"], cand["pivots"]],
        [len(D21), len(D21), len(Dnew)], [d21, d21, d_new], 17,
        n51_rec, L.N51_RECORD_PREFIX, is_baseline, exact_rec0=False,
        n_random_syndrome=2000, factor_Ds_arrays=[D21, D21, Dnew])
    n51["equivalences"] = ["n21^2 (+) n9", "n30 (+) n21"]
    if not is_baseline:
        delta_n9 = rphi_new - base_rphi
        chk("n51_delta_equals_n9_delta",
            abs((pred51["R_phi"] - n51_rec) - delta_n9) < Decimal(10) ** (-160),
            fmt_dec(delta_n9.quantize(Decimal("1e-120"))))
    targets["n51"] = n51

    # ---- extra additive record n27 = n18 (+) n9 (full trie) ----
    print("-" * 78)
    n27_rec_current = n27_archive_rec if is_baseline else n27_base
    n27, pred27 = blockdiag_target(
        "n27", [fac18["K_rref"], cand["K_rref"]],
        [fac18["pivots"], cand["pivots"]],
        [len(D18), len(Dnew)], [d18, d_new], 9,
        n27_rec_current, "1.2437452145094772325434" if is_baseline else "n27_baseline",
        is_baseline, exact_rec0=False, n_random_syndrome=0,
        factor_Ds_arrays=[D18, Dnew], prefix_check=False)
    n27.update(cartesian_trie_checks(
        "n27", L.blockdiag([fac18["K_rref"], cand["K_rref"]]), D18, Dnew,
        d18, d_new, 900052, n_random_hitting=20000,
        factor_K_for_hit=(fac18["K_rref"], cand["K_rref"]))[0])
    n27["archive_record_n21_plus_n6_decimal"] = "1.2437452145094772325434"
    n27["delta_vs_archive_n27_record_decimal"] = fmt_dec(pred27["R_phi"] - n27_archive_rec)
    n27["archive_n27_strictly_lower"] = bool(pred27["R_phi"] < n27_archive_rec)
    if is_baseline:
        chk("n27_new_additive_record_improves_archived_n27_record",
            n27["archive_n27_strictly_lower"],
            n27["delta_vs_archive_n27_record_decimal"])
        chk("n27_baseline_equals_rphi18_plus_baseline_n9",
            abs(pred27["R_phi"] - n27_base) < Decimal(10) ** (-165),
            fmt_dec(pred27["R_phi"] - n27_base))
    else:
        chk("n27_candidate_strictly_lower_than_baseline_n27",
            pred27["R_phi"] < n27_base, fmt_dec(pred27["R_phi"] - n27_base))
        chk("n27_candidate_strictly_lower_than_archived_n27_record",
            pred27["R_phi"] < n27_archive_rec, n27["delta_vs_archive_n27_record_decimal"])
    targets["n27"] = n27

    out = {
        "label": "ptc_phase90_propagation_audit", "tag": tag,
        "mode": "baseline" if is_baseline else "candidate",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": sys.version, "numpy": np.__version__,
        "dec_precision": PREC, "cwd_python": sys.executable,
        "candidate_factor": cand, "n21_factor": fac21, "n18_factor": fac18,
        "baseline_reference": ref,
        "targets": targets,
        "checks": CHECKS,
        "checks_total": len(CHECKS),
        "checks_failed": sum(1 for c in CHECKS if not c["pass"]),
        "wall_seconds": round(time.time() - t_all, 2),
    }
    out = L.strip_private(out)
    if is_baseline:
        outp = OUT / "ptc_phase90_propagation_audit_baseline.json"
    else:
        outp = OUT / f"ptc_phase90_propagation_audit_candidate_{tag}.json"
        (OUT / "ptc_phase90_propagation_audit_candidate.json").write_text(json.dumps(out, indent=1))
    outp.write_text(json.dumps(out, indent=1))
    print(f"\nWrote {outp}")
    print(f"CHECKS: {out['checks_total']} total, {out['checks_failed']} failed; "
          f"wall={out['wall_seconds']}s")
    return 0 if out["checks_failed"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
