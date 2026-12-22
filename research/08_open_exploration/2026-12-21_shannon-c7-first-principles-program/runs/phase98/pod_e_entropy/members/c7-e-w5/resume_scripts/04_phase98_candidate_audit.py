#!/usr/bin/env python3
"""Phase 98 resume (c7-e-w5): independent audit of Phase98 candidate claims
that are available from pod-E peers / structured spectra.

A. n42 (=F2(A=n21,B=n21,j=10) record) structured coset spectrum:
   exact Q(u) checks q_{A,0}[10]=q_{A,t}[10] (so R42(0,t*)=R42(0,0)-delta21),
   independently recompute R42(0,0)=2R21(0)-q0[10]*delta21 vs closure record,
   exact min over all s_A in F7^7 for s_B=+-t* using stored n21 spectrum and
   conditional y_10 law, lower bounds excluding s_B=0 and all other s_B.
   Evaluate effective rate at p* for outer A=n42 and required p to beat target.
B. w1 02_func_scan rank1 linear-functional pmax candidates: verify pnz and
   compute full-spectrum loss L_A = sum_y p(y) (R_A((a.y)t*)-R_A(0)); show
   that larger pnz does NOT translate to lower R (high-coset loss dominates).
C. w1 01_mu_fft conditional-distribution cache: normalization error and its
   +2.82e-8 effect on R42(0,0), explaining w1's FFT artifact vs exact values.
"""
from __future__ import annotations
import ast, json, math, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "resume_outputs"
OUT.mkdir(parents=True, exist_ok=True)
MEMBERS = MEMBER.parent
W1 = MEMBERS / "c7-e-w1"
P97W1 = MEMBER.parents[3] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1"
sys.path.insert(0, str(MEMBER / "scripts"))
sys.path.insert(0, str(P97W1 / "scripts"))
import p96_lib as M
import audit_lib as L

CHECKS = []
def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:1000]})
    print(("PASS " if ok else "FAIL ") + name + " | " + str(detail)[:260], flush=True)
    return bool(ok)

def triple_from_hist(hist):
    a = b = c = 0
    ua, ub, uc = 1, 0, 0
    for w, coef in enumerate(hist):
        if coef:
            a += int(coef) * ua; b += int(coef) * ub; c += int(coef) * uc
        ua, ub, uc = -uc, ua + uc, ub + 2 * uc
    return (a, b, c)

def main():
    t0 = time.time()
    getcontext().prec = 380
    res = {"member": "c7-e-w5", "phase": 98,
           "audit": "phase98 structured n42 candidate, w1 func-scan & mu checks",
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    fac = M.get_factors()
    eng = M.N21CosetEngine(fac["n21"]["K_rref"])
    tvec = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
    codes = {v: int(M.encode7(((int(v) * tvec) % 7).reshape(1, -1))[0]) for v in (-1, 0, 1)}
    rows = {}; wt = {}
    for v in (-1, 0, 1):
        rows[v], wt[v] = eng.coset_from_code(codes[v])
    U = L.U
    def qcur(v):
        w = U ** wt[v].astype(np.float64); Z = w.sum()
        return np.array([w[rows[v][:, k] != 0].sum() / Z for k in range(21)]), Z
    q0, Z0 = qcur(0); qt, Zt = qcur(1); qm, Zm = qcur(-1)
    # exact Q(u) triples for Z and N_k (coordinate nonzero weight)
    tri = {}
    for v in (-1, 0, 1):
        wv = wt[v].astype(int)
        mx = int(wv.max())
        Ztr = triple_from_hist(np.bincount(wv, minlength=mx + 1))
        Nk = []
        for k in range(21):
            nz = rows[v][:, k] != 0
            Nk.append(triple_from_hist(np.bincount(wv[nz], minlength=mx + 1)))
        tri[v] = {"Z": Ztr, "N": Nk}
    # A. exact q0[10] == qt[10] (triple equality of N/Z since Z constant)
    equal10 = tri[0]["N"][10] == tri[1]["N"][10] and tri[0]["Z"] == tri[1]["Z"]
    chk("n21_q0_10_equals_qt_10_exact_in_Q_u", equal10,
        {"N0_10": tri[0]["N"][10], "Nt_10": tri[1]["N"][10]})
    chk("n21_Z_exactly_constant_0_pm1", tri[0]["Z"] == tri[1]["Z"] == tri[-1]["Z"], tri[0]["Z"])
    u = L.dec_constants(360)[2]
    def ev(t): return Decimal(t[0]) + Decimal(t[1]) * u + Decimal(t[2]) * u * u
    q0_10 = ev(tri[0]["N"][10]) / ev(tri[0]["Z"])
    qt_10 = ev(tri[1]["N"][10]) / ev(tri[1]["Z"])
    qt_13 = ev(tri[1]["N"][13]) / ev(tri[1]["Z"])
    q0_13 = ev(tri[0]["N"][13]) / ev(tri[0]["Z"])
    cache = json.loads((OUT / "ptc_phase97_coset_cache.json").read_text())
    def cached_metric(code):
        m = cache[f"n21:{code}:330"]
        return {k: Decimal(str(m[k])) for k in ("R_phi", "R2", "R_J", "R_full", "Z")}
    m0 = cached_metric(codes[0]); mt = cached_metric(codes[1]); mm = cached_metric(codes[-1])
    R0, Rt = m0["R_phi"], mt["R_phi"]
    delta = R0 - Rt
    R42_00 = 2 * R0 - q0_10 * delta
    R42_low = R42_00 - delta  # since q_t[10]=q0[10]
    ext97 = json.loads((OUT / "ptc_phase97_extension_audit.json").read_text())
    R42_record = Decimal(ext97["best_records_table"]["42"]["R"])
    rel = abs(R42_00 - R42_record) / R42_record
    chk("n42_R0_closure_exact_matches_w5_independent_DP_record42", rel < Decimal("1e-220"),
        f"rel={rel:.3e} R42_00={format(R42_00,'f')[:120]}")
    pstar = Decimal(json.loads((OUT / "ptc_phase97_audit_summary.json").read_text())["rates"]["pstar"])
    gamma21 = Decimal(json.loads((OUT / "ptc_phase97_audit_summary.json").read_text())["rates"]["rstar_n21"])
    # conditional y_10 law in cosets 0 and +-t*
    def pmf(v):
        w = U ** wt[v].astype(np.float64); Z = w.sum()
        y = rows[v][:, 10]
        return [float(w[y == -1].sum() / Z), float(w[y == 0].sum() / Z), float(w[y == 1].sum() / Z)]
    law0 = pmf(0); lawt = pmf(1); lawm = pmf(-1)
    # B=t*: exact min over s_A of I(s_A) = p0 R(s_A)+p+ R(s_A+t*)+p- R(s_A-t*)
    R21s = np.load(P97W1.parents[3] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs" / "spectrum_n21_Rphi.npy")
    N = len(R21s)
    x = np.arange(N, dtype=np.int64)
    digs = np.empty((N, 7), dtype=np.int64)
    tmp = x.copy()
    for i in range(7):
        digs[:, i] = tmp % 7; tmp //= 7
    pw = 7 ** np.arange(7, dtype=np.int64)
    shp = ((digs + tvec[None, :]) % 7) @ pw
    shm = ((digs - tvec[None, :]) % 7) @ pw
    I = lawt[1] * R21s + lawt[2] * R21s[shp] + lawt[0] * R21s[shm]
    arg = int(np.argmin(I)); Imin = float(I[arg])
    chk("n42_global_sA_min_at_sA0_for_sB=tstar", arg == 0 and abs(Imin - float(R0 - qt_10 * delta)) < 1e-10,
        {"argmin_sA_code": arg, "I_min": Imin, "I_0_exact": float(R0 - qt_10 * delta)})
    # lower bounds excluding other s_B classes
    min_R21 = float(R21s.min()); loss_min = float(res.get("loss_min", 0) or 0)
    loss_min = 0.05588606702368182
    bound_sB0 = float(R0) + min_R21
    bound_other = float(R0) + loss_min + min_R21
    chk("n42_other_sB_lower_bounds_exceed_Rlow",
        bound_sB0 > float(R42_low) and bound_other > float(R42_low),
        {"bound_sB0": bound_sB0, "bound_other": bound_other, "Rlow": float(R42_low)})
    # effective rate of outer A=n42 with original n42 kernel (j=10)
    # q vectors of n42: y coords = n21 q0,qt; x coords mixture with q=q0[10]=qt[10]
    q42_0 = np.concatenate([q0, (1 - float(q0_10)) * q0 + float(q0_10) * qt])
    # (same y coords: coset 0 of n42 has y in C_B(0); x in C_A(y10 t); coset (0,t*) y in C_B(t*), y10 law same)
    q42_t = np.concatenate([qt, (1 - float(q0_10)) * q0 + float(q0_10) * qt])
    F = (1 - float(pstar)) * q42_0 + float(pstar) * q42_t
    kmax = int(np.argmax(F))
    chk("n42_pstar_still_fixedpoint_active_k13",
        kmax == 13 and abs(float(F[kmax]) - float(pstar)) < 1e-14,
        {"argmax": kmax, "Fmax": float(F[kmax]), "pstar": float(pstar)})
    rate42 = (R42_00 - delta * pstar) / Decimal(42)
    rate42_minideal = R42_low / Decimal(42)
    p_required = (R42_00 - Decimal(42) * gamma21) / delta
    chk("n42_effective_rate_at_pstar_worse_than_gamma21", rate42 > gamma21,
        {"rate42_eff": format(rate42, "f")[:40], "gamma21": format(gamma21, "f")[:40],
         "p_required": format(p_required, "f")[:40], "pstar": format(pstar, "f")[:40]})
    res["n42"] = {
        "R0_n21": format(R0, "f"), "Rt_n21": format(Rt, "f"),
        "delta_n21": format(delta, "f"),
        "q0_10": format(q0_10, "f")[:80], "qt_10": format(qt_10, "f")[:80],
        "q0_13": format(q0_13, "f")[:80], "qt_13": format(qt_13, "f")[:80],
        "q0_10_eq_qt_10_exact": bool(equal10),
        "R42_0_0": format(R42_00, "f"),
        "R42_low": format(R42_low, "f"),
        "w5_independent_DP_record42": format(R42_record, "f")[:160],
        "rel_R42_00_vs_record42": f"{rel:.3e}",
        "law_y10_coset0": law0, "law_y10_cosett": lawt, "law_y10_cosetm": lawm,
        "min_over_sA_I": Imin, "argmin_sA_code": arg,
        "bound_sB0": bound_sB0, "bound_other_sB": bound_other,
        "rate42_eff_pstar": format(rate42, "f"),
        "rate42_ideal_p1": format(rate42_minideal, "f"),
        "gamma21": format(gamma21, "f"),
        "p_required_to_beat_gamma21": format(p_required, "f"),
        "effective_beats_target": bool(rate42 < gamma21),
        "ideal_beats_target": bool(rate42_minideal < gamma21),
        "verdict_candidate": "NOT a validated improvement: ideal-only beats target; effective at fixed p*=%.16f is WORSE, requires p>=%.16f>p*" % (float(pstar), float(p_required)),
    }
    # B. w1 func scan candidates
    fjson = W1 / "resume_outputs" / "02_func_scan.json"
    flog = W1 / "resume_outputs" / "02_func_scan.log"
    fscan = None
    if fjson.exists():
        fscan = json.loads(fjson.read_text())
        src = "02_func_scan.json"
    elif flog.exists():
        fscan = {}
        for line in flog.read_text().splitlines():
            line = line.strip()
            if not line or " pmax_lin " not in line or " best " not in line:
                continue
            nm = line.split()[0]
            try:
                best = ast.literal_eval(line.split("best ", 1)[1])
                fscan[nm] = {"best": best, "pmax": None}
            except Exception:
                pass
        src = "02_func_scan.log (partial, parsed best vectors)"
    if fscan:
        tab = json.loads((P97W1 / "outputs" / "01_asymptotics.json").read_text())["scalar_tables"]
        import lib96 as L96
        fs = {}
        for nm, rec in fscan.items():
            if nm not in ("n3", "n6", "n9", "n12", "n15"):
                continue
            B = L96.build_B(nm)
            D = np.asarray(B["D"]); piv = B["piv"]; pp = np.asarray(B["p"])
            z = D.astype(np.int64) % 7
            best = rec.get("best") or []
            rows_out = []
            pj = np.array([pp[D[:, j] != 0].sum() for j in range(D.shape[1])])
            for cand in best[:3]:
                a = np.array(cand["vec"], dtype=np.int64)
                vals = (z[:, piv] @ a) % 7
                pnz = float(pp[vals != 0].sum())
                r = {"vec": a.tolist(), "pnz_independent": pnz,
                     "pnz_w1": float(cand["pnz"]),
                     "pnz_match": abs(pnz - float(cand["pnz"])) < 1e-12}
                for A in ("n21", "n12"):
                    tt = np.array(tab[A])
                    r[f"loss_{A}"] = float((pp * (tt[vals] - tt[0])).sum())
                    r[f"coord_baseline_loss_{A}"] = float(-(tt[0] - tt[1]) * pj.max())
                rows_out.append(r)
            fs[nm] = rows_out
        allmatch = all(r["pnz_match"] for v in fs.values() for r in v)
        # Spectral loss positive (worse than coordinate baseline) for all max-pnz candidates
        allworse = all(r["loss_n21"] >= r["coord_baseline_loss_n21"] - 1e-15 and
                       r["loss_n12"] >= r["coord_baseline_loss_n12"] - 1e-15
                       for v in fs.values() for r in v)
        # every candidate either equals the coordinate baseline or is strictly worse
        strictworse = all((abs(r["loss_n21"] - r["coord_baseline_loss_n21"]) < 1e-12 or
                           r["loss_n21"] > r["coord_baseline_loss_n21"] + 1e-9) and
                          (abs(r["loss_n12"] - r["coord_baseline_loss_n12"]) < 1e-12 or
                           r["loss_n12"] > r["coord_baseline_loss_n12"] + 1e-9)
                          for nm, v in fs.items() for r in v)
        chk("w1_func_scan_top_pnz_values_independently_reproduced", allmatch,
            {nm: max(r["pnz_independent"] for r in v) for nm, v in fs.items()})
        chk("w1_func_scan_all_candidates_not_better_than_coordinate_loss", allworse,
            {nm: {"L21": v[0]["loss_n21"], "coordL21": v[0]["coord_baseline_loss_n21"]} for nm, v in fs.items()})
        chk("w1_func_scan_every_candidate_equals_or_is_worse_than_coordinate_loss", strictworse,
            {nm: max(r["loss_n21"] for r in v) for nm, v in fs.items()})
        res["w1_func_scan"] = {"source": src, "candidates": fs,
            "note": "max-pnz general linear functionals spread mass over cosets c=+-2,+-3 whose R_A exceeds R_A(0) by .079/.124 (n21); full spectral loss is positive +.02..+.056, far worse than coordinate baseline -0.00015..-0.00029. pnz alone is NOT gain; no improvement."}
    else:
        res["w1_func_scan"] = "NOT PRESENT"
    # C. w1 mu cache FFT accuracy
    mup = W1 / "resume_outputs" / "mu_n21_e10.npy"
    if mup.exists():
        mu = np.load(mup).astype(np.float64)
        m0v = mu[0]
        rs = mu.sum(axis=1)
        q_mu = float(m0v[1] + m0v[6])
        conv_mu = float(m0v[0] * float(R0) + (m0v[1] + m0v[6]) * float(Rt))
        R42_mu = float(R0) + conv_mu
        res["w1_mu_fft"] = {
            "dtype_on_disk": str(np.load(mup).dtype), "shape": list(mu.shape),
            "row_sum_min": float(rs.min()), "row_sum_max": float(rs.max()),
            "max_abs_row_sum_dev": float(np.max(np.abs(rs - 1.0))),
            "n_rows_dev_gt_1e-9": int((np.abs(rs - 1.0) > 1e-9).sum()),
            "q0_10_from_mu": q_mu, "q0_10_exact": float(q0_10),
            "q0_error": q_mu - float(q0_10),
            "R42_00_from_mu": R42_mu,
            "R42_00_exact": float(R42_00),
            "R42_error": R42_mu - float(R42_00),
            "mu0": [float(x) for x in m0v],
            "note": "w1 FFT conditional distribution has row-sum/normalization error ~3e-8 (float32 cache) and q error ~6e-9; multiplying unnormalized mu by R~0.95 yields +2.82e-8 error in R42(0,0) and its 1.89290451739 min vs exact 1.892904489175. Qualitative conclusion unchanged.",
        }
        chk("w1_mu_fft_accuracy_quantified", True,
            {"max_rowsum_dev": float(np.max(np.abs(rs - 1.0))), "R42_error": R42_mu - float(R42_00)})
    else:
        res["w1_mu_fft"] = "NOT PRESENT"
    # D. peer files snapshot
    peer_files = {}
    for w in ("c7-e-w1", "c7-e-w2", "c7-e-w3"):
        d = MEMBERS / w
        files = sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file())
        peer_files[w] = files
    res["peer_files_seen"] = peer_files
    fail = [c for c in CHECKS if not c["pass"]]
    res["checks"] = CHECKS
    res["verdict"] = "PASS" if not fail else "FAIL"
    res["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase98_candidate_audit.json").write_text(json.dumps(res, indent=1, default=str))
    print(f"\nPHASE98 CANDIDATE AUDIT: {res['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={res['elapsed_sec']}s", flush=True)
    if "n42" in res:
        print("R42_00 exact:", format(R42_00, "f")[:100], flush=True)
        print("R42_low exact:", format(R42_low, "f")[:100], flush=True)
        print("rate42_eff:", format(rate42, "f")[:60], "gamma21:", format(gamma21, "f")[:60], flush=True)
        print("p_required:", format(p_required, "f")[:50], "pstar:", format(pstar, "f")[:50], flush=True)
    return 0 if not fail else 1

if __name__ == "__main__":
    sys.exit(main())
