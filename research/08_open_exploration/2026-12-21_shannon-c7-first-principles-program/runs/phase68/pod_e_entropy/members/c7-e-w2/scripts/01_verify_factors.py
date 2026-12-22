#!/usr/bin/env python3
"""Phase68 w2: independent verification of the four n15/n21/n24 factors
(N15 D563, K6_Rphimin, n9 C1, old n15 D153): rank/RREF, D via MITM,
weight histogram, brute hitting, float sequential trie and 70-digit Decimal trie."""
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_eval_w2 as ev
import lib_decimal_w2 as dec

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
t0 = time.time()

# --- factors exactly as printed in PHASE68_BRIEF.md (canonical RREF identity order) ---
N15_D563 = [[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
            [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
            [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
            [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3]]
K6MIN = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
N9C1 = [[1, 0, 4, 3, 5, 1, 0, 6, 0],
        [0, 1, 2, 0, 0, 4, 0, 5, 3],
        [0, 0, 0, 0, 0, 0, 1, 2, 3]]
D153 = [[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
        [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
        [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
        [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]]

FACTORS = {"n15_D563": N15_D563, "K6min": K6MIN, "n9C1": N9C1, "D153_old": D153}

# brief predictions (float; where a range is printed both endpoints are given)
BRIEF = {
    "n15_D563": {"rank": 5, "pivots": [0, 1, 2, 5, 9], "D": 563, "Z": 4.349988393135243,
                 "E_a": 5.228641366336081, "target": 3.0789513795739736,
                 "C_full": 0.0605687373390242, "R_phi": 0.6874849560509868,
                 "R2": 0.42503544806341464, "R_J": 0.30796384157479,
                 "R_full": -0.2749749750577495, "HminusL": 1.4701731768522612},
    "K6min": {"rank": 2, "D": 11, "Z": 1.8005087623960396,
              "R_phi": 0.29684740434135826, "R2": 0.17195478994956326,
              "R_J": 0.14589101945006488, "R_full": 0.04817111107854677,
              "HminusL": 0.5880692707409045},
    "n9C1": {"rank": 3, "D": 41, "Z": 2.4159773526158603,
             "R_phi_min": 0.42968279114913055, "R_phi_max": 0.429682791149131,
             "R2_min": 0.2614514876514813, "R2_max": 0.2614514876514815,
             "R_J_min": 0.20262957313767127, "R_J_max": 0.2026295731376715,
             "R_full": -0.047144442520557384, "HminusL": 0.8821039061113567},
    "D153_old": {"rank": 4, "D": 153},
}

res = {"phase": 68, "worker": "c7-pod-e/p68-w2", "task": "independent factor verification",
       "factors": {}}

for name, K in FACTORS.items():
    f = {"K": K, "n": len(K[0])}
    rr = ev.rref_mod7(K)
    assert rr is not None
    R, piv = rr
    f["rank"] = len(R)
    f["pivots"] = list(piv)
    f["rref_is_input"] = ([list(r) for r in R] == [list(r) for r in K])
    f["input_is_rref"] = f["rref_is_input"]
    # independent D (signed MITM)
    D = ev.signed_kernel_mitm(K)
    f["D_size"] = len(D)
    hist = {}
    for d, w in D:
        wt = sum(1 for x in d if x != 0)
        hist[wt] = hist.get(wt, 0) + 1
    f["D_weight_histogram"] = {str(k): v for k, v in sorted(hist.items())}
    # every D element really lies in signed kernel and weights match u^wt
    Kmod = [[int(x) % 7 for x in row] for row in K]
    maxres = 0
    for d, w in D:
        for row in Kmod:
            s = sum(int(di) * int(ri) for di, ri in zip(d, row)) % 7
            maxres = max(maxres, min(s, 7 - s))
    f["max_abs_mod7_residual_over_D"] = maxres
    f["max_abs_weight_minus_u_pow_wt"] = max(
        abs(w - ev.U ** sum(1 for x in d if x != 0)) for d, w in D)
    f["all_D_entries_in_-1_0_1"] = all(all(int(x) in (-1, 0, 1) for x in d) for d, _ in D)
    # brute hitting
    th = time.time()
    f["hitting_bad_brute_all_nonzero"] = ev.hitting_bad_brute(K)
    f["hitting_nonzero_total"] = 7 ** f["rank"] - 1
    f["hitting_brute_wall_s"] = time.time() - th
    # float sequential trie
    st = ev.sequential_stats(D, n=f["n"])
    f["float"] = {k: st[k] for k in ("D_size", "Z", "E_a", "target", "C_full",
                                     "R2", "R_phi", "R_J", "R_full", "HminusL")}
    f["float_levels"] = {k: st[k] for k in ("EC", "Elog", "Ephi", "EH")}
    # Decimal70 trie
    td = time.time()
    ds = dec.decimal_stats(D, n=f["n"], with_levels=False)
    f["decimal70"] = ds
    f["decimal70_wall_s"] = time.time() - td
    # brief comparisons
    br = BRIEF.get(name, {})
    chk = {}
    if "rank" in br:
        chk["rank"] = {"ours": f["rank"], "brief": br["rank"], "ok": f["rank"] == br["rank"]}
    if "pivots" in br:
        chk["pivots"] = {"ours": f["pivots"], "brief": br["pivots"], "ok": f["pivots"] == br["pivots"]}
    if "D" in br:
        chk["D"] = {"ours": f["D_size"], "brief": br["D"], "ok": f["D_size"] == br["D"]}
    for k_f, k_b in [("Z", "Z"), ("E_a", "E_a"), ("target", "target"), ("C_full", "C_full"),
                     ("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
                     ("R_full", "R_full"), ("HminusL", "HminusL")]:
        if k_b in br:
            g = f["float"][k_f]
            chk[k_f] = {"ours": g, "brief": br[k_b], "diff": g - br[k_b],
                        "ok": abs(g - br[k_b]) < 5e-12}
        elif k_b + "_min" in br:
            g = f["float"][k_f]
            lo, hi = br[k_b + "_min"], br[k_b + "_max"]
            chk[k_f] = {"ours": g, "brief_range": [lo, hi],
                        "within_range_padded_1e-12": lo - 1e-12 <= g <= hi + 1e-12}
    f["checks_vs_brief"] = chk
    f["all_checks_ok"] = (f["rref_is_input"] and f["max_abs_mod7_residual_over_D"] == 0
                          and f["all_D_entries_in_-1_0_1"]
                          and f["hitting_bad_brute_all_nonzero"] == 0
                          and all(c.get("ok", c.get("within_range_padded_1e-12", False))
                                  for c in chk.values()))
    res["factors"][name] = f
    print(f"{name}: n={f['n']} rank={f['rank']} pivots={f['pivots']} D={f['D_size']} "
          f"bad={f['hitting_bad_brute_all_nonzero']}/{f['hitting_nonzero_total']} "
          f"Rphi={f['float']['R_phi']!r} R2={f['float']['R2']!r} RJ={f['float']['R_J']!r} "
          f"Rfull={f['float']['R_full']!r} H-L={f['float']['HminusL']!r}", flush=True)
    print(f"   decimal70 Rphi={ds['R_phi_dec']}  R2={ds['R2_dec']}  RJ={ds['R_J_dec']}  "
          f"Rfull={ds['R_full_dec']}", flush=True)
    print(f"   checks_ok={f['all_checks_ok']} D_hist={f['D_weight_histogram']}", flush=True)

res["all_factors_ok"] = all(v["all_checks_ok"] for v in res["factors"].values())
res["wall_s"] = time.time() - t0
(OUT / "01_verify_factors.json").write_text(json.dumps(res, indent=2))
print("all_factors_ok", res["all_factors_ok"], "wall", round(res["wall_s"], 2))
