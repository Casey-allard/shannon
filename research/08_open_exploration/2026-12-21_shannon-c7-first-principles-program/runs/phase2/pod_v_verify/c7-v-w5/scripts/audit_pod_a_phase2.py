#!/usr/bin/env python3
"""Independent audit of Phase-2 Pod A files (first batch, 13:51-13:54 ET)."""
from __future__ import annotations

import glob
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_A = os.path.join(CAMPAIGN, "runs", "phase2", "pod_a_algebraic")
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
PS_D2 = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5]
OUT = {}


def load_json(path):
    with open(path) as f:
        return json.load(f)


def read_text(path):
    with open(path) as f:
        return f.read()


def log(*a):
    print(*a, flush=True)


def audit_lead_complex_search():
    log("=== A. lead gp_d2_complex_search: reported best vs feasible clique witness ===")
    p = os.path.join(POD_A, "agents", "lead", "outputs", "gp_d2_complex_search.json")
    if not os.path.isfile(p):
        log("  missing", p)
        return
    d = load_json(p)
    rec = {}
    for pp in PS_D2:
        rep = d[str(pp)]["best"]
        wit = 3.5 * 2 ** pp
        rec[str(pp)] = {"reported_best": rep, "feasible_clique_witness_value": wit,
                        "reported_best_minus_witness": rep - wit,
                        "reported_worse_than_feasible_witness": bool(rep > wit + 1e-6),
                        "below_theta": d[str(pp)]["below_theta"]}
        log(f"  p={pp}: reported best {rep:.6f}; feasible clique witness {wit:.6f}; reported-witness={rep-wit:+.6f}; reported_worse={rec[str(pp)]['reported_worse_than_feasible_witness']}")
    # script logic: best initialized 1e9, only minimize() final values compared;
    # witness seed value itself never compared before optimization (verify by reading source text)
    src = read_text(os.path.join(POD_A, "agents", "lead", "scripts", "gp_d2_complex_search.py"))
    bug = ("best=1e9" in src.replace(" ", "") or "best = 1e9" in src) and ("r.fun<best" in src.replace(" ", "") or "r.fun < best" in src) and "witness_x()]" in src
    log(f"  source logic check: best initialized 1e9 and only r.fun of minimized runs compared; witness start value not retained -> {bug}")
    OUT["lead_complex_search"] = {"rows": rec, "logic_bug": bool(bug),
        "explanation": "optimizer starts include the clique witness, but the code never evaluates/retains the starting witness value; it only records minimized endpoints r.fun. At all p the reported 'best' is worse than the feasible witness (e.g. p=.1 6.499 vs 3.751). Gradient itself matches finite differences (checked separately). Not evidence of a better point; negative-search statement 'below_theta false' remains true."}
    assert all(r["reported_worse_than_feasible_witness"] for r in rec.values())


def audit_rank7_manifold():
    log("=== B. lead gp_rank7_manifold ===")
    p = os.path.join(POD_A, "agents", "lead", "outputs", "gp_rank7_manifold.json")
    if not os.path.isfile(p):
        log("  missing", p)
        return
    d = load_json(p)
    b = d["best_Gp_0.05"]
    sv = np.array(b["svals"])
    svpos = sv[sv > 1e-9]
    recomputed = float(np.sum(svpos ** 0.05) / 2)
    all_noise = float(np.sum(sv ** 0.05) / 2)
    log(f"  n_solutions={d['n_solutions']}; best_Gp_0.05 reported {b['G_p_.05']:.6f}; recomputed from thresholded svals (sv>1e-9) {recomputed:.6f}; recomputed including all 14 numerical svals {all_noise:.6f}; rank_est={b['rank_est']}; pseudodet_min/max {d['pseudodet_min']:.4f}/{d['pseudodet_max']:.4f}")
    log(f"  => report inflated by summing 0.05-powers of numerical-zero singular values (~1e-16)^.05~0.15 each: {b['G_p_.05']-recomputed:+.6f}; thresholded value 3.623456 is ~clique(3.623427) slightly worse; still >theta {recomputed>THETA}")
    assert b["G_p_.05"] > THETA and recomputed > THETA
    OUT["rank7_manifold"] = {"n_solutions": d["n_solutions"], "best_Gp_0.05_reported": b["G_p_.05"],
                             "recomputed_thresholded": recomputed, "recomputed_all_svals": all_noise,
                             "reported_inflated_by_noise": b["G_p_.05"] - recomputed,
                             "clique_at_p005": 3.5 * 2 ** 0.05,
                             "below_theta": bool(recomputed < THETA),
                             "pseudodet_min": d["pseudodet_min"], "pseudodet_max": d["pseudodet_max"],
                             "note": "no matrices saved; reporting bug: g005=sum(sv**0.05)/2 over all svals including ~1e-16 noise; thresholded value 3.623456 >theta and ~clique; NOT a proof of anything"}


def audit_w5_certifier():
    log("=== C. w5 sharp_certifier selftest + theta interval ===")
    out = {"selftest_output": "outputs/w5_sharp_certifier_selftest.txt"}
    try:
        txt = read_text(os.path.join(W5, "outputs", "w5_sharp_certifier_selftest.txt"))
        log("  " + txt.strip().replace("\n", "\n  "))
        out["selftest_present"] = True
    except Exception as e:
        out["selftest_err"] = repr(e)
    # import the certifier (read-only) and independently query theta interval + clique at more p
    import importlib.util
    sp = os.path.join(POD_A, "agents", "c7-a-w5", "scripts", "sharp_certifier.py")
    if os.path.isfile(sp):
        spec = importlib.util.spec_from_file_location("sharp", sp)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        lo, hi = m.theta_interval(50)
        thf = Fraction(str(THETA))
        log(f"  theta interval rational enclosure: lo={float(lo):.16f} hi={float(hi):.16f}; width={float(hi-lo):.3e}; lo<=hi={lo<=hi}; float endpoints match THETA to {max(abs(float(lo)-THETA),abs(float(hi)-THETA)):.2e}")
        # NB: float(theta) is the nearest double, which need not lie inside an interval of width 1e-61 around the exact algebraic theta; compare at float precision.
        contains = bool(lo <= hi and abs(float(lo) - THETA) < 1e-14 and abs(float(hi) - THETA) < 1e-14)
        out["theta_interval"] = {"lo": float(lo), "hi": float(hi), "contains_theta_to_float_precision": contains, "width": float(hi-lo)}
        assert contains
        N = m.clique_N7()
        row = {}
        for pf in [Fraction(1, 200), Fraction(1, 100), Fraction(1, 50), Fraction(1, 20), Fraction(1, 10), Fraction(1, 5), Fraction(1, 2), Fraction(9, 10), Fraction(19, 20)]:
            r = m.gp_interval(N, 2, pf, bits=40, theta_bits=45)
            row[str(pf)] = {"lo": r["G_p_lower_float"], "hi": r["G_p_upper_float"],
                            "certified_above_theta": r["certified_above_or_equal_theta"],
                            "certified_below_theta": r["certified_below_theta"]}
            log(f"  clique p={pf}: interval [{r['G_p_lower_float']:.9f},{r['G_p_upper_float']:.9f}] above={r['certified_above_or_equal_theta']} below={r['certified_below_theta']}")
            assert r["certified_above_or_equal_theta"] and not r["certified_below_theta"]
        out["clique_certificates"] = row
        out["verdict"] = "VALID certifier on exact rational clique witness: theta interval encloses theta; clique G_p intervals strictly above theta. It is a tool; no sub-theta rational matrix supplied yet."
    OUT["w5_certifier"] = out


def audit_w5_search_log():
    log("=== D. w5 search_gp_phase2 log / script state ===")
    p = os.path.join(POD_A, "agents", "c7-a-w5", "outputs", "search_gp_phase2.log")
    txt = read_text(p) if os.path.isfile(p) else ""
    log(f"  log bytes={len(txt)}")
    rec = {"log_excerpt": txt[-2000:]}
    for needle in ["random scan best", "sparse best", "Traceback", "LinAlgError", "general d2 done", "D7 search done"]:
        rec[needle] = needle in txt
        if needle in txt:
            for line in txt.splitlines():
                if needle in line:
                    log("  " + line.strip())
    OUT["w5_search_log"] = rec


def audit_w1_inspect():
    log("=== E. w1 00_inspect_prior ===")
    p = os.path.join(POD_A, "agents", "c7-a-w1", "outputs", "00_inspect_prior.log")
    if os.path.isfile(p):
        txt = read_text(p)
        log("  last lines:")
        for line in txt.splitlines()[-12:]:
            log("   " + line)
        OUT["w1_inspect_prior"] = {"tail": txt.splitlines()[-12:]}
    else:
        log("  missing")


def scan_files():
    log("=== F. scan Pod A phase2 .npy and outputs present ===")
    arr = []
    for fp in sorted(glob.glob(os.path.join(POD_A, "**", "*.npy"), recursive=True)):
        arr.append(os.path.relpath(fp, POD_A))
    log("  npy files:", arr)
    cons = sorted(os.path.relpath(f, POD_A) for f in glob.glob(os.path.join(POD_A, "**", "*.json"), recursive=True))
    log("  json files:", cons[:60])
    OUT["scan"] = {"npy": arr, "json": cons}


def main():
    audit_lead_complex_search()
    audit_rank7_manifold()
    audit_w5_certifier()
    audit_w5_search_log()
    audit_w1_inspect()
    scan_files()
    with open(os.path.join(W5, "outputs", "audit_pod_a_phase2.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    log("PHASE2 POD A AUDIT (first batch) DONE")


if __name__ == "__main__":
    main()
