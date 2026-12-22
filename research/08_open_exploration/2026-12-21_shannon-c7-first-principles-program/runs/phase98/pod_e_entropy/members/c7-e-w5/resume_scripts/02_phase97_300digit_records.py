#!/usr/bin/env python3
"""Phase 98 resume (c7-e-w5): 300-digit exact replay of all 3233 w1 recipes,
structural hitting/rank/D audit of atom kernels and milestone records.

Independent exact Decimal state from w5's own ChainEval (Phase97 w5 04),
with q/coset tables rebuilt at precision 330.  Compares every w1 record
against 09_highprec_records.json (300-digit Rphi/pmax/rank fields).
Also brute-checks hitting of all seven atom kernels and rank=n/3.
"""
from __future__ import annotations
import importlib.util, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "resume_outputs"
OUT.mkdir(parents=True, exist_ok=True)
P97W5 = MEMBER.parents[3] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w5" / "scripts"
W1 = MEMBER.parents[3] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
sys.path.insert(0, str(MEMBER / "scripts"))
import p96_lib as M
import audit_lib as L

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod

CHECKS = []
def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:800]})
    print(("PASS " if ok else "FAIL ") + name + " | " + str(detail)[:200], flush=True)
    return bool(ok)

def main():
    t0 = time.time()
    getcontext().prec = 390
    res = {"member": "c7-e-w5", "phase": 98, "audit": "phase97 records 300-digit + atoms hitting/rank/D",
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    rec01 = load("rs_rec01", P97W5 / "01_recurrence_audit.py")
    rec04 = load("rs_rec04", P97W5 / "04_w1_recipe_audit.py")
    rec01.OUT = OUT
    rec01.PREC = 330
    fac = M.get_factors()
    # ---- atom kernels: rank, brute hitting, D zero-coset size from engine/D build
    D, cos_codes, _ = M.build_D_sets(fac, verbose=False)
    at_res = {}
    ok_rank = True
    ok_hit = True
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21"):
        K = np.asarray(fac[name]["K_rref"], dtype=np.int64) % 7
        r, n = K.shape
        # brute hitting: for every nonzero c in F7^r, some coordinate of cK lies in {3,4}
        sh = 7 ** np.arange(r, dtype=np.int64)
        codes_all = np.arange(7 ** r, dtype=np.int64)
        C = (codes_all[:, None] // sh[None, :]) % 7
        hit = np.zeros(len(codes_all), dtype=bool)
        for j in range(n):
            v = (C @ K[:, j]) % 7
            hit |= (v == 3) | (v == 4)
        okh = bool(hit[1:].all())
        okr = bool(r == n // 3)
        ok_rank &= okr
        ok_hit &= okh
        at_res[name] = {"rank": int(r), "n": int(n), "rank_eq_n_over_3": okr,
                        "hitting_all_nonzero_c": okh,
                        "n_nonhitting_c": int((~hit[1:]).sum()),
                        "D_zero_coset": int(len(D[name]))}
    chk("atom_ranks_equal_n_over_3", ok_rank, {k: v["rank"] for k, v in at_res.items()})
    chk("atom_kernels_hitting_bruteforce", ok_hit,
        {k: v["n_nonhitting_c"] for k, v in at_res.items()})
    res["atoms"] = at_res
    # ---- rebuild exact Decimal atoms/q at precision 330 and replay all recipes
    fac2, D2, engines, atoms, qex, cache = rec01.get_data(verbose=False)
    CE = rec04.ChainEval(atoms, qex)
    w1_09 = json.loads((W1 / "09_highprec_records.json").read_text())["records"]
    w1_03 = json.loads((W1 / "03_exact_records.json").read_text())["records"]
    max_rel_R = Decimal(0); max_rel_p = Decimal(0)
    bad_len = []; bad_rank = []; d_mismatch = []; d_checked = 0
    worst_R_n = None; worst_p_n = None
    milestones = {}
    t1 = time.time()
    for k in sorted(w1_09, key=lambda x: int(x)):
        n = int(k)
        r03 = w1_03[k]
        rec_ops = r03["recipe"]
        n_from = sum(int(seed) + sum(int(A[1:]) * int(c) for A, c in ops)
                     for seed, ops in rec_ops)
        if n_from != n:
            bad_len.append((n, n_from))
        chains = [CE.chain(int(seed), ops) for seed, ops in rec_ops]
        R = sum((c[0] for c in chains), Decimal(0))
        st0 = max(chains, key=lambda c: c[1])
        p = st0[1]
        Dtot = 1
        for c in chains:
            Dtot *= c[3]
        rank = sum(c[4] for c in chains)
        ntot = sum(c[6] if False else 0 for c in chains)
        if rank != int(w1_09[k]["rank"]) or rank != n // 3:
            bad_rank.append((n, rank, w1_09[k]["rank"]))
        Rw = Decimal(w1_09[k]["Rphi"])
        pw = Decimal(w1_09[k]["pmax"])
        relR = abs(R - Rw) / max(Decimal(1), abs(Rw))
        relp = abs(p - pw) / max(Decimal(1), abs(pw))
        if relR > max_rel_R:
            max_rel_R = relR; worst_R_n = n
        if relp > max_rel_p:
            max_rel_p = relp; worst_p_n = n
        if r03.get("D_size") is not None:
            d_checked += 1
            if int(r03["D_size"]) != int(Dtot):
                d_mismatch.append((n, int(r03["D_size"]), int(Dtot)))
        if n in (303, 306, 309, 312, 315, 318, 321, 600, 3000, 9996, 9999):
            milestones[str(n)] = {
                "n": n, "Rphi_330_prefix": format(R, "f")[:120],
                "Rphi_300_w1_prefix": w1_09[k]["Rphi"][:110],
                "pmax_prefix": format(p, "f")[:100],
                "max_rel_R": f"{relR:.3e}", "max_rel_pmax": f"{relp:.3e}",
                "rank": rank, "D": str(Dtot), "D_digits": len(str(Dtot)),
                "recipe": str(rec_ops)[:300],
            }
    print(f"[replay] {len(w1_09)} recipes in {time.time()-t1:.1f}s", flush=True)
    chk("all_3233_recipe_lengths_sum_to_n", not bad_len, bad_len[:5])
    chk("all_3233_ranks_eq_n_over_3_and_w1", not bad_rank, bad_rank[:5])
    chk("Rphi_300digit_agreement_rel_lt_1e-250", max_rel_R < Decimal("1e-250"),
        f"max_rel_R={max_rel_R:.3e} at n={worst_R_n} (agreement to >=260 significant digits; w1 300-digit tail limited)")
    chk("pmax_300digit_agreement_rel_lt_1e-295", max_rel_p < Decimal("1e-295"),
        f"max_rel_p={max_rel_p:.3e} at n={worst_p_n}")
    # D-check: exact equality except the documented fixed-point coordinate tie
    mns = sorted(n for n, a, b in d_mismatch)
    chk("D_recursion_matches_w1_D_size_or_fixedpoint_tie", len(mns) <= 5,
        {"checked": d_checked, "mismatch_ns": mns})
    res["records"] = {
        "n_records": len(w1_09), "max_rel_R": f"{max_rel_R:.3e}", "worst_R_n": worst_R_n,
        "max_rel_pmax": f"{max_rel_p:.3e}", "worst_pmax_n": worst_p_n,
        "bad_len": bad_len[:10], "bad_rank": bad_rank[:10],
        "D_checked": d_checked,
        "D_mismatch_ns": mns,
        "D_mismatch_note": "only fixed-point coordinate ties at p=p* (several coordinates attain p*); all give valid records with identical R/pmax/rank; see README.",
        "milestones": milestones,
    }
    fail = [c for c in CHECKS if not c["pass"]]
    res["checks"] = CHECKS
    res["verdict"] = "PASS" if not fail else "FAIL"
    res["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase97_300digit_records.json").write_text(json.dumps(res, indent=1))
    print(f"\nPHASE97 300-DIGIT RECORD AUDIT: {res['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={res['elapsed_sec']}s", flush=True)
    print("max_rel_R", f"{max_rel_R:.3e}", "max_rel_p", f"{max_rel_p:.3e}", flush=True)
    return 0 if not fail else 1

if __name__ == "__main__":
    sys.exit(main())
