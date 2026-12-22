#!/usr/bin/env python3
"""Phase 98 resume (c7-e-w5): independent atom full-coset spectra audit.

Aims: verify the Phase97 baseline spectra used by the recurrence:
  * n3,n6,n9: full independent enumeration of 3^n box, group by syndrome,
    R_phi(s) from w5's own trie_float; n9 compared to stored Phase95 array.
  * n12: full independent recomputation (3^12 rows) of all 2401 R_phi values,
    compared to stored Phase95 array.
  * n15,n18: stored arrays summarised (n_below, min, argmin, loss_min);
    sampled cosets independently rebuilt by MITM and R_phi recomputed,
    including 0, the stored argmin-above cosets, and random cosets.
  * n21: stored array summarised (only +-t* below R0); 0,+-t* recomputed
    independently; stored argmin-above cosets + random cosets recomputed.
  * scalar table R_A(c t_A), c=0..6 for n21,n12 recomputed independently.
Honest scope: n15/n18/n21 full arrays are Phase95 stored artifacts; only
n3,n6,n9,n12 are fully recomputed here, plus MITM spot checks on n15/n18/n21.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "resume_outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(MEMBER / "scripts"))
import p96_lib as M
import audit_lib as L
import p95_lib as P95

P = 7
P95_OUT = MEMBER.parents[3] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
W1_97 = MEMBER.parents[3] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"

CHECKS = []
def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:800]})
    print(("PASS " if ok else "FAIL ") + name + " | " + str(detail)[:220], flush=True)
    return bool(ok)

def full_box_spectrum(name, K):
    r, n = K.shape
    T = P95.box_chunk(0, 3 ** n, n)
    S = (T.astype(np.int64) @ K.T) % P
    codes = np.zeros(len(T), dtype=np.int64)
    mul = 1
    for j in range(r):
        codes += S[:, j] * mul; mul *= P
    order = np.argsort(codes, kind="stable")
    uq, starts, cnts = np.unique(codes[order], return_index=True, return_counts=True)
    R = np.full(7 ** r, np.nan)
    for c, st, ct in zip(uq, starts, cnts):
        R[int(c)] = L.trie_float(T[order[st:st + ct]])["R_phi"]
    return R

def coset_R(K, code, r, split):
    target = np.array(M.decode7(int(code), r), dtype=np.int64)
    rows = P95.build_coset_mitm(K, target, split_left=split)
    syn = (rows.astype(np.int64) @ K.T) % P
    ok = bool(np.all(syn == target[None, :]))
    return L.trie_float(rows)["R_phi"], int(len(rows)), ok

def summary(R, R0, tol=1e-12):
    below = np.flatnonzero(R < R0 - tol)
    above = R[R > R0 + tol]
    return {"size": int(R.size), "R0": float(R0), "n_below": int(len(below)),
            "below": [(int(c), float(R[c])) for c in below[:10]],
            "loss_min": float(above.min() - R0) if len(above) else None,
            "n_above": int(len(above))}

def main():
    t0 = time.time()
    fac = M.get_factors()
    res = {"member": "c7-e-w5", "phase": 98, "audit": "atom coset spectra",
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    rng = np.random.default_rng(98123)
    # ---- n3,n6,n9 full independent recomputation
    # canonical atom kernels = Phase94/95 FACTOR_KERNELS used by w1/w2/w3
    # (lib96.M.FACTOR_KERNELS).  NOTE: w5's p96_lib K6 is a different kernel
    # with identical R0/pmax; the canonical lib95 K6 is used for the peer-
    # comparable n6 spectrum, and the p96_lib K6 spectrum is recorded too.
    import importlib.util as _ilu
    _spec = _ilu.spec_from_file_location("p97w1_lib96", str(W1_97.parent / "scripts" / "lib96.py"))
    L96 = _ilu.module_from_spec(_spec); _spec.loader.exec_module(L96)
    full = {}
    for name in ("n3", "n6", "n9"):
        K = np.asarray(L96.M.FACTOR_KERNELS[int(name[1:])], dtype=np.int64) % P
        t1 = time.time()
        R = full_box_spectrum(name, K)
        R0 = R[0]
        s = summary(R, R0)
        full[name] = (R, s)
        res[name] = {"full_independent": True, "summary": s,
                     "kernel_used": "Phase94/95 FACTOR_KERNELS (canonical w1/w2/w3)",
                     "R_values": [float(x) for x in R][:400] if name != "n9" else None,
                     "elapsed": round(time.time() - t1, 2)}
        print(f"[{name}] size={R.size} R0={R0:.15f} min={R.min():.15f} argmin={int(R.argmin())} n_below={s['n_below']} loss_min={s['loss_min']}", flush=True)
    # record alternative p96_lib K6 spectrum for transparency
    K6_alt = np.asarray(fac["n6"]["K_rref"], dtype=np.int64) % P
    R6alt = full_box_spectrum("n6alt", K6_alt)
    res["n6"]["w5_p96lib_alt_kernel_R0"] = float(R6alt[0])
    res["n6"]["w5_p96lib_alt_kernel_loss_min"] = float(summary(R6alt, float(R6alt[0]))["loss_min"])
    res["n6"]["alt_kernel_note"] = "w5 p96_lib K6 = [[1,0,3,4,6,2],[0,1,0,3,2,0]] differs from canonical lib95 K6; same R0/pmax but different coset spectrum (loss_min .0740646). Canonical numbers above used for peer comparison."
    # compare n9 to stored array
    R9s = np.load(P95_OUT / "spectrum_n9_Rphi.npy")
    d9 = float(np.max(np.abs(R9s - full["n9"][0])))
    chk("n9_full_independent_recompute_matches_stored", d9 < 1e-12, f"maxabs={d9:.3e}")
    res["n9"]["stored_maxabs_diff"] = d9
    # n3/n6 vs w1 new Phase98 output if present
    w1ex = MEMBER.parent / "c7-e-w1" / "outputs" / "00_explore.json"
    if w1ex.exists():
        e = json.loads(w1ex.read_text())
        for name in ("n3", "n6"):
            if name in e:
                Rv = [c["Rphi"] for c in e[name]["cosets"]]
                d = float(np.max(np.abs(np.array(Rv) - full[name][0])))
                res[name]["w1_phase98_maxabs_diff"] = d
                res[name]["w1_phase98_compared"] = True
                chk(f"{name}_matches_w1_phase98_00_explore", d < 1e-12, f"maxabs={d:.3e}")
    else:
        res["w1_phase98_00_explore"] = "NOT PRESENT at spectra audit time"
    # ---- n12 full independent recomputation vs stored
    K12 = np.asarray(fac["n12"]["K_rref"], dtype=np.int64) % P
    eng12 = M.N12CosetEngine(K12)
    t1 = time.time()
    R12 = np.full(7 ** 4, np.nan)
    for c in range(7 ** 4):
        rows, wt = eng12.coset_from_code(c)
        if len(rows):
            R12[c] = L.trie_float(rows)["R_phi"]
    R12s = np.load(P95_OUT / "spectrum_n12_Rphi.npy")
    d12 = float(np.max(np.abs(R12s - R12)))
    s12 = summary(R12, R12[0])
    res["n12"] = {"full_independent": True, "summary": s12,
                  "stored_maxabs_diff": d12, "elapsed": round(time.time() - t1, 1),
                  "below_codes": [[c, float(R12[c])] for c in range(len(R12)) if R12[c] < R12[0] - 1e-12]}
    chk("n12_full_independent_recompute_matches_stored", d12 < 1e-12, f"maxabs={d12:.3e}")
    chk("n12_only_pm_t_below_R0",
        sorted(c for c, v in s12["below"]) == [686, 1715], s12["below"])
    # ---- stored n15,n18,n21 arrays: summary + MITM spot checks
    stored_names = {"n15": (P95_OUT / "spectrum_n15_Rphi.npy", 7, 5),
                    "n18": (P95_OUT / "spectrum18_Rphi.npy", 9, 6),
                    "n21": (P95_OUT / "spectrum_n21_Rphi.npy", 10, 7)}
    w1_05 = json.loads((W1_97 / "05_alt_cosets_spectra.json").read_text())
    for name, (path, split, r) in stored_names.items():
        K = np.asarray(fac[name]["K_rref"], dtype=np.int64) % P
        Rs = np.load(path)
        R0 = float(Rs[0])
        s = summary(Rs, R0)
        # w1 05 summary agreement
        w1s = w1_05[str(int(name[1:]))]
        agree = (s["n_below"] == w1s["n_below"] and
                 abs(s["loss_min"] - w1s["loss_min"]) < 1e-12 and
                 sorted(c for c, v in s["below"]) == sorted(c for c, v in w1s["below"]))
        # choose sample codes: 0, below, first above_min codes, random
        sample = [0] + [c for c, v in s["below"]] + [c for c, v in w1s["above_min"][:4]]
        sample += [int(x) for x in rng.choice(len(Rs), size=8, replace=False)]
        sample = sorted(set(int(x) for x in sample))
        maxd = 0.0; allok = True; rows = []
        for c in sample:
            rc, sz, ok = coset_R(K, c, r, split)
            allok &= ok
            maxd = max(maxd, abs(rc - float(Rs[c])))
            rows.append({"code": c, "R_indep": float(rc), "R_stored": float(Rs[c]),
                         "size": sz})
        res[name] = {"full_independent": False, "stored_array_summary": s,
                     "w1_05_summary_agrees": bool(agree),
                     "w1_05_n_below": w1s["n_below"], "w1_05_loss_min": w1s["loss_min"],
                     "sample_codes": sample,
                     "sample_maxabs_diff_vs_stored": float(maxd),
                     "sample_syndrome_exact": bool(allok),
                     "sample_rows_head": rows[:6]}
        chk(f"{name}_stored_array_summary_matches_w1_05", agree,
            {"n_below": s["n_below"], "loss_min": s["loss_min"], "w1_n_below": w1s["n_below"]})
        chk(f"{name}_MITM_spotcheck_matches_stored", maxd < 1e-12 and allok,
            f"nsamples={len(sample)} maxabs={maxd:.3e} syn_ok={allok}")
        chk(f"{name}_no_coset_below_R0_claim", s["n_below"] == (2 if name == "n21" else 0), s["n_below"])
        print(f"[{name}] stored size={Rs.size} R0={R0:.15f} n_below={s['n_below']} loss_min={s['loss_min']:.9f} spot maxabs={maxd:.2e}", flush=True)
    # n21 below codes must be +-t*
    below21 = [c for c, v in res["n21"]["stored_array_summary"]["below"]]
    chk("n21_stored_below_are_plus_minus_tstar", sorted(below21) == [17003, 100989], below21)
    # ---- scalar tables c=0..6 for n21,n12 independently
    tstars = {"n21": np.array(P95.TSTAR), "n12": np.array([0, 0, 0, 5])}
    w1_asym = json.loads((W1_97 / "01_asymptotics.json").read_text())
    scres = {}
    ok_all = True
    for A in ("n21", "n12"):
        K = np.asarray(fac[A]["K_rref"], dtype=np.int64) % P
        r = K.shape[0]
        R = R12 if A == "n12" else np.load(P95_OUT / "spectrum_n21_Rphi.npy")
        tstar = tstars[A]
        vals = []
        diffs = []
        for c in range(7):
            vec = (c * tstar) % P
            code = int(M.encode7(vec.reshape(1, -1))[0])
            if A == "n12":
                rc = float(R[code])
            else:
                rc, sz, ok = coset_R(K, code, r, 10)
                diffs.append(abs(rc - float(R[code])))
            vals.append(rc)
        w1v = w1_asym["scalar_tables"][A]
        md = max(abs(vals[c] - w1v[c]) for c in range(7))
        scres[A] = {"c0_to_c6": vals, "w1_scalar_tables": w1v, "maxabs_vs_w1": md,
                    "n21_stored_spot_maxabs": diffs if diffs else None}
        ok_all &= md < 1e-12
        chk(f"{A}_scalar_table_c0_to_c6_matches_w1", md < 1e-12, f"maxabs={md:.3e}")
    res["scalar_tables"] = scres
    fail = [c for c in CHECKS if not c["pass"]]
    res["checks"] = CHECKS
    res["verdict"] = "PASS" if not fail else "FAIL"
    res["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase98_spectra_audit.json").write_text(json.dumps(res, indent=1, default=str))
    print(f"\nSPECTRA AUDIT: {res['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={res['elapsed_sec']}s", flush=True)
    return 0 if not fail else 1

if __name__ == "__main__":
    sys.exit(main())
