#!/usr/bin/env python3
"""Phase 66 w2: independently verify all factor records and n15new saved output."""
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_eval as ev

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
PROGRAM = next(p for p in MEMBER.parents if p.name.endswith("program"))

t0 = time.time()
factors = {
    "line123": (ev.LINE123, dict(rank=1, D=3, R_phi=0.1524906629536505,
                                 R2=0.081251211088653, RJ=0.08125121108865302,
                                 Rfull=0.08125121108865302)),
    "k6min": (ev.K6MIN, dict(rank=2, D=11, R_phi=0.2968474043413578,
                             R2=0.17195478994956348, RJ=0.14589101945006466,
                             Rfull=0.04817111107854677)),
    "n9C1": (ev.N9C1, dict(rank=3, D=41, R_phi=0.429682791149131,
                           R2=0.2614514876514813, RJ=0.20262957313767127,
                           Rfull=-0.047144442520557384)),
    "D153": (ev.D153, dict(rank=4, D=153, R_phi=0.559088280289615,
                           R2=0.3340663669789663, RJ=0.25179456745262874,
                           Rfull=-0.1444046802902026)),
    "n15new": (ev.N15NEW, dict(rank=5, D=539, R_phi=0.7019461729036891,
                               R2=0.429171462758733, RJ=0.31821269425234,
                               Rfull=-0.18767988723644, E_a=5.026707944855289,
                               target=2.960040338810423,
                               C_full=0.062514268545096, HminusL=1.47017317685226)),
}

saved = json.loads((PROGRAM / "runs/phase65/pod_s_spectral/w1_n15_anneal/outputs/03_validate_best_n15.json").read_text())
w5 = json.loads((PROGRAM / "runs/phase65/pod_s_spectral/w5_phase65_audit/outputs/phase65_w1_new_record_verification.json").read_text())

out = {"phase": 66, "worker": "c7-e-w2", "factors": {}, "saved_phase65_n15new": {}, "comparisons": {}}

for name, (K, expected) in factors.items():
    tk = time.time()
    rr = ev.rref_mod7(K)
    assert rr is not None
    R, piv = rr
    in_rref = (list(R) == [list(r) for r in K])
    bad = ev.hitting_bad_brute(R)
    n = len(R[0])
    d = len(R)
    D = ev.signed_kernel_mitm(R)
    # alternate split cross-check where cheap
    alt = None
    if n <= 15:
        n1 = (n // 2) + 1
        if n1 < n:
            D2 = ev.signed_kernel_mitm(R, split=n1)
            a = sorted((dd, round(w, 18)) for dd, w in D)
            b = sorted((dd, round(w, 18)) for dd, w in D2)
            alt = (len(D2), a == b)
            assert alt[1], (name, "MITM split mismatch")
    st = ev.sequential_stats(D, n=n)
    entry = {
        "K": K, "is_rref": in_rref, "rank": len(R), "pivots": list(piv),
        "hitting_bad": bad, "nonzero_codewords": 7 ** d - 1,
        "hitting_ok": bad == 0, "D_size": len(D), "alt_split_check": alt,
        "Z": st["Z"], "E_a": st["E_a"], "target": st["target"],
        "C_full": st["C_full"], "R2": st["R2"], "R_phi": st["R_phi"],
        "R_J": st["R_J"], "R_full": st["R_full"], "HminusL": st["HminusL"],
        "EC": st["EC"], "Elog": st["Elog"], "Ephi": st["Ephi"], "EH": st["EH"],
        "wall_s": time.time() - tk,
    }
    checks = {}
    kmap = {"rank": "rank", "D": "D_size", "RJ": "R_J", "Rfull": "R_full"}
    for key, exp in expected.items():
        okey = kmap.get(key, key)
        got = entry[okey]
        checks[key] = {"our": got, "expected": exp, "diff": (got - exp) if key not in ("rank", "D") else None,
                       "ok": (got == exp) if key in ("rank", "D") else abs(got - exp) < 5e-12}
    entry["checks"] = checks
    out["factors"][name] = entry
    print(name, "rank", entry["rank"], "D", entry["D_size"], "bad", bad,
          "Rphi", entry["R_phi"], "R2", entry["R2"], "RJ", entry["R_J"],
          "Rfull", entry["R_full"], "H-L", entry["HminusL"],
          "wall", round(entry["wall_s"], 2), flush=True)

# Direct comparison of n15new against saved Phase 65 outputs (w1 and w5)
n15 = out["factors"]["n15new"]
cmp = {}
for key_saved, key_our in [("rank_mod7", "rank"), ("D_split_7_8", "D_size"),
                           ("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
                           ("R_full", "R_full"), ("E_a", "E_a"), ("target", "target"),
                           ("C_full", "C_full"), ("hitting_bad", "hitting_bad")]:
    a = saved[key_saved]
    b = n15[key_our]
    cmp["w1_" + key_saved] = {"saved": a, "our": b,
                              "diff": (b - a) if not isinstance(a, int) else b - a}
for key_saved, key_our in [("rank", "rank"), ("D", "D_size"), ("hitting_bad", "hitting_bad")]:
    cmp["w5_" + key_saved] = {"saved": w5[key_saved], "our": n15[key_our],
                              "diff": n15[key_our] - w5[key_saved]}
for key_saved, key_our in [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full")]:
    cmp["w5_" + key_saved] = {"saved": w5["stats"][key_saved], "our": n15[key_our],
                              "diff": n15[key_our] - w5["stats"][key_saved]}
cmp["w5_stats_C_full"] = {"saved": w5["stats"]["C_full"], "our": n15["C_full"],
                          "diff": n15["C_full"] - w5["stats"]["C_full"]}
cmp["w5_Z_note"] = {"saved_Z": w5["Z"], "our_Z": n15["Z"],
                    "saved_Z_is_consistent_with_HminusL": abs(w5["Z"] - math.exp(n15["HminusL"])) < 1e-12}
cmp["w1_EC_max_abs_diff"] = max(abs(a - b) for a, b in zip(saved["EC"], n15["EC"]))
cmp["w1_K_equal"] = (saved["K15_best"] == ev.N15NEW)
out["saved_phase65_n15new"] = {"w1_validation_file": "runs/phase65/pod_s_spectral/w1_n15_anneal/outputs/03_validate_best_n15.json",
                               "w5_verification_file": "runs/phase65/pod_s_spectral/w5_phase65_audit/outputs/phase65_w1_new_record_verification.json",
                               "comparisons": cmp}
out["all_factor_checks_ok"] = all(c["ok"] for f in out["factors"].values() for c in f["checks"].values())
out["wall_s"] = time.time() - t0
(OUT / "01_verify_factors.json").write_text(json.dumps(out, indent=2))
print("all_factor_checks_ok", out["all_factor_checks_ok"])
for k, v in cmp.items():
    if isinstance(v, dict):
        print("cmp", k, "diff", v.get("diff", v))
    else:
        print("cmp", k, v)
print("wall", round(out["wall_s"], 2))
