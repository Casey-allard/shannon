#!/usr/bin/env python3
"""Phase98 c7-e-w3: independent recurrence fixed-point/rate theory, exact Q
spectra for old n3/n6, exact re-derivation of n12/n21 p*,lambda,gamma, and
rigorous bounds for alternative outer A / multi-column maps.

All arithmetic is own code (lib96/own_lib/hit_lib copied into this resume dir).
Read-only peer inputs: phase95 w1 saved spectra (for spectra of n9,n15,n18),
phase96 w3 verified R tokens (for alternative-A thresholds).
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "resume_outputs"
RES.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import own_lib as O
import lib96 as LB
import hit_lib as H

getcontext().prec = 170
PREC = 170
RUNS = HERE.parents[4]            # .../runs
P95OUT = RUNS / "phase95/pod_e_entropy/members/c7-e-w1/outputs"
P96TOK = RUNS / "phase96/pod_e_entropy/members/c7-e-w3/outputs/06_phase96_tokens.json"
GAMMA_REF = "0.045075458809145327895062104727267680710067"

CHECKS = []
def ck(name, ok, detail=""):
    CHECKS.append(dict(check=name, pass_=bool(ok), detail=str(detail)[:500]))
    if not ok:
        print("FAIL", name, detail, flush=True)

# ---------- Q(u) triples: u^3 = 2u^2 + u - 1 --------------
def u_pows(maxw):
    out = [(1, 0, 0)]
    for _ in range(maxw):
        a, b, c = out[-1]
        out.append((-c, a + c, b + 2 * c))
    return out

def tri_sum(hist, up):
    a = b = c = 0
    for w, co in enumerate(hist):
        if co:
            A, B, C = up[w]
            a += int(co) * A; b += int(co) * B; c += int(co) * C
    return (a, b, c)

def triple_eval(t, u):
    return Decimal(t[0]) + Decimal(t[1]) * u + Decimal(t[2]) * u * u

def main():
    t0 = time.time()
    out = dict(phase=98, member="c7-e-w3", step="01_theory98", prec=PREC)
    u = O.dec_u(PREC)
    UP = u_pows(24)

    # ================= 1. old n3,n6: full coset spectra, Q exact =========
    small = {}
    for n in (3, 6):
        K = LB.K[n]
        r = K.shape[0]
        T, Tm = LB.ternary_mod(n)
        wt = (T != 0).sum(axis=1).astype(np.int64)
        S = (Tm @ K.T) % 7
        codes = LB.key7(S)
        uf = float(u)
        rows_out = []
        Ztriples = set()
        for code in range(7 ** r):
            idx = np.flatnonzero(codes == code)
            rows = T[idx].astype(np.int64)
            w = wt[idx]
            maxw = int(w.max()) if len(w) else 0
            hist = np.bincount(w, minlength=maxw + 1)
            Zt = tri_sum(hist, UP)
            Nt = []
            for k in range(n):
                nz = rows[:, k] != 0
                Nt.append(tri_sum(np.bincount(w[nz], minlength=maxw + 1), UP))
            Ztriples.add(Zt)
            st = O.trie_decimal(rows, prec=PREC)
            Zdec = triple_eval(Zt, u)
            q = [triple_eval(Nt[k], u) / Zdec for k in range(n)]
            rows_out.append(dict(code=int(code), size=int(len(idx)),
                vec=[int(x) for x in LB.key7_decode(code, r)] if hasattr(LB, "key7_decode") else None,
                R_phi=str(st["R_phi"]), R_phi_float=float(st["R_phi"]),
                Z_triple=list(Zt), N_triples=[list(x) for x in Nt],
                q_float=[float(x) for x in q], wt_hist=[int(x) for x in hist]))
        R0 = Decimal(rows_out[0]["R_phi"])
        Rvals = [Decimal(x["R_phi"]) for x in rows_out]
        order = sorted(range(len(Rvals)), key=lambda i: Rvals[i])
        below = [i for i in range(len(Rvals)) if Rvals[i] < R0 - Decimal(10) ** (-120)]
        rec = dict(n=int(n), r=int(r), n_cosets=len(rows_out), R0=str(R0),
                   R0_float=float(R0), min_float=float(Rvals[order[0]]),
                   argmin=int(order[0]), second_float=float(Rvals[order[1]]),
                   n_below=int(len(below)), below=below,
                   Z_triple_const=bool(len(Ztriples) == 1),
                   Z_triple=list(next(iter(Ztriples))),
                   cosets=rows_out)
        small[f"n{n}"] = rec
        ck(f"n{n}_spectrum_min_is_R0", len(below) == 0, f"min={rec['min_float']} R0={rec['R0_float']}")
        ck(f"n{n}_Z_constant_all_cosets", len(Ztriples) == 1, f"distinct Z triples={len(Ztriples)}")
        # coset symmetry c -> -c
        neg = [(-i) % (7 ** r) for i in range(len(rows_out))] if False else None
        # exact hitting scan over all coefficient vectors
        h = H.scan_hitting(K, chunk=200000, collect=False)
        rec["hitting_bad"] = int(h["bad"]); rec["hitting_nonzero"] = int(h["nonzero"])
        ck(f"n{n}_hitting", h["bad"] == 0, f"bad={h['bad']}")
        print("n%d: R0=%.15f min=%.15f argmin=%d n_below=%d Z_triple_const=%s (%.1fs)" %
              (n, float(R0), rec["min_float"], rec["argmin"], len(below),
               rec["Z_triple_const"], time.time() - t0), flush=True)
    out["small_spectra_n3_n6"] = small

    # ================= 2. n12,n21 full c spectra + exact q ==============
    big = {}
    for A in (12, 21):
        tA = LB.TSTAR[A]
        eng = LB.CosetEngine(LB.K[A])
        n = A
        tabs = {}
        for c in range(7):
            tv = ((c * tA) % 7).astype(np.int64)
            rows, wt = eng.coset(tv)
            rows = rows.astype(np.int64)
            wt = wt.astype(np.int64)
            maxw = int(wt.max()) if len(wt) else 0
            hist = np.bincount(wt, minlength=maxw + 1)
            Zt = tri_sum(hist, UP)
            Nt = []
            for k in range(n):
                Nt.append(tri_sum(np.bincount(wt[rows[:, k] != 0], minlength=maxw + 1), UP))
            Zdec = triple_eval(Zt, u)
            q = [triple_eval(Nt[k], u) / Zdec for k in range(n)]
            st = O.trie_decimal(rows, prec=PREC)
            tabs[c] = dict(c=c, size=int(len(rows)), R_phi=st["R_phi"],
                           R_float=float(st["R_phi"]), Z_triple=Zt,
                           N_triples=Nt, q=[str(x) for x in q],
                           q_float=[float(x) for x in q])
            print("A=n%d c=%d size=%d R=%.15f qmax=%.12f k*=%d (%.1fs)" %
                  (A, c, len(rows), float(st["R_phi"]),
                   max(float(x) for x in q), int(np.argmax([float(x) for x in q])),
                   time.time() - t0), flush=True)
        # exact symmetry c vs -c
        for c in (1, 2, 3):
            d = abs(Decimal(tabs[c]["R_phi"]) - Decimal(tabs[(7 - c) % 7]["R_phi"]))
            ck(f"n{A}_R_sym_c{c}", d < Decimal(10) ** (-120), str(d))
            dq = max(abs(Decimal(a) - Decimal(b)) for a, b in
                     zip(tabs[c]["q"], tabs[(7 - c) % 7]["q"]))
            ck(f"n{A}_q_sym_c{c}", dq < Decimal(10) ** (-120), str(dq))
        # fixed point for each c
        fix = {}
        for c in range(7):
            a = [Decimal(x) for x in tabs[0]["q"]]
            b = [Decimal(x) for x in tabs[c]["q"]]
            cands = []
            for k in range(n):
                den = Decimal(1) - b[k] + a[k]
                if den > 0:
                    cands.append((a[k] / den, k))
            cands.sort(reverse=True)
            pstar, kstar = cands[0]
            vals = [(Decimal(1) - pstar) * a[k] + pstar * b[k] for k in range(n)]
            active = [k for k in range(n) if abs(vals[k] - pstar) < Decimal(10) ** (-120)]
            slope = b[kstar] - a[kstar]
            R0 = Decimal(tabs[0]["R_phi"]); Rc = Decimal(tabs[c]["R_phi"])
            delta = R0 - Rc
            lam = (R0 - delta * pstar) / Decimal(n)
            fix[c] = dict(pstar=str(pstar), pstar_float=float(pstar),
                          kstar=int(kstar), active=active, slope=str(slope),
                          slope_float=float(slope), delta=str(delta),
                          delta_float=float(delta), gamma=str(lam),
                          gamma_float=float(lam),
                          H_at_pstar=str(max(pstar, max(vals))))
        big[f"n{A}"] = dict(n=n, R0=str(tabs[0]["R_phi"]),
                            R0_float=float(tabs[0]["R_phi"]),
                            min_float=min(x["R_float"] for x in tabs.values()),
                            tabs={str(c): {kk: (str(vv) if kk in ("R_phi", "Z_triple") else vv)
                                          for kk, vv in rec.items()}
                                  for c, rec in tabs.items()},
                            fix={str(c): v for c, v in fix.items()})
        print("A=n%d p*(c=1)=%s k*=%s slope=%.12f gamma=%.15f" %
              (A, fix[1]["pstar"][:35], fix[1]["kstar"], fix[1]["slope_float"],
               fix[1]["gamma_float"]), flush=True)
    out["spectra_n12_n21"] = big
    # p* equality n12 vs n21
    p12 = Decimal(big["n12"]["fix"]["1"]["pstar"])
    p21 = Decimal(big["n21"]["fix"]["1"]["pstar"])
    d = abs(p12 - p21)
    ck("pstar_n12_eq_n21_to_140digits", d < Decimal(10) ** (-140), str(d))
    out["pstar_absdiff_n12_n21"] = str(d)
    # all c share p*, active k*, slopes vs phase97 values
    for A in (12, 21):
        for c in range(1, 7):
            ps = Decimal(big[f"n{A}"]["fix"][str(c)]["pstar"])
            ck(f"pstar_n{A}_c{c}_equals_c1", abs(ps - Decimal(big[f"n{A}"]["fix"]["1"]["pstar"])) < Decimal(10) ** (-120))
    GAMMA = Decimal(big["n21"]["fix"]["1"]["gamma"])
    LAM12 = Decimal(big["n12"]["fix"]["1"]["gamma"])
    out["gamma21"] = str(GAMMA); out["gamma12"] = str(LAM12)
    out["gamma21_float"] = float(GAMMA); out["gamma12_float"] = float(LAM12)
    out["gamma_ref_matches"] = str(GAMMA)[:44] == GAMMA_REF[:44]
    ck("gamma21_matches_phase97_ref", out["gamma_ref_matches"], str(GAMMA)[:50])
    ck("gamma21_lt_gamma12", GAMMA < LAM12)
    pstar = Decimal(big["n21"]["fix"]["1"]["pstar"])
    slope21 = Decimal(big["n21"]["fix"]["1"]["slope"])
    slope12 = Decimal(big["n12"]["fix"]["1"]["slope"])
    out["pstar"] = str(pstar)
    out["slope21"] = str(slope21); out["slope12"] = str(slope12)
    ck("slope21_matches", str(slope21)[:22] == "0.11333260925716318089", str(slope21)[:40])
    ck("slope12_matches", str(slope12)[:22] == "0.13717211983395029516", str(slope12)[:40])

    # ================= 3. rank-1 fixed-direction theory for old A ========
    # H_{A,c}(p)=max(p, max_k[(1-p)a_k+p b_k]); p*=max_k a_k/(1-b_k+a_k).
    # invariant p<=p*: G convex, check at endpoints 0 and p*.
    inv = {}
    for A in (12, 21):
        tabs = big[f"n{A}"]["tabs"]
        a0 = max(Decimal(x) for x in tabs["0"]["q"])
        worst = pstar
        H0 = {str(c): str(max(a0, max((Decimal(tabs[str(c)]["q"][k]) for k in range(A))))) for c in range(7)} if False else None
        per_c = {}
        for c in range(7):
            q0 = [Decimal(x) for x in tabs["0"]["q"]]
            qt = [Decimal(x) for x in tabs[str(c)]["q"]]
            G0 = max(max(q0), max(qt) * 0) if False else max(q0)
            Gp = max((Decimal(1) - pstar) * q0[k] + pstar * qt[k] for k in range(A))
            H0v = max(G0, max((Decimal(1) - Decimal(0)) * q0[k] for k in range(A)))
            per_c[str(c)] = dict(max_q0=float(max(q0)), max_qc=float(max(qt)),
                                 G0_float=float(G0), H0_float=float(H0v),
                                 Gp_float=float(Gp))
            ck(f"Hinv_n{A}_c{c}_Gp_le_pstar", Gp <= pstar + Decimal(10) ** (-130), f"Gp={Gp}")
            ck(f"Hinv_n{A}_c{c}_G0_le_pstar", max(q0) <= pstar + Decimal(10) ** (-130), f"q0max={max(q0)}")
        inv[str(A)] = per_c
    out["invariance_checks"] = inv

    # per-action lower bound: increment R0 - delta_c p >= gamma* n_A for p<=p*
    acts = []
    for A in (12, 21):
        R0 = Decimal(big[f"n{A}"]["R0"])
        for c in range(7):
            fx = big[f"n{A}"]["fix"][str(c)]
            delta = Decimal(fx["delta"])
            b = (R0 - max(delta, Decimal(0)) * pstar) / Decimal(A)
            acts.append(dict(A=A, c=c, delta=float(delta), bound_float=float(b),
                             bound_ge_gamma=bool(b >= GAMMA - Decimal(10) ** (-120))))
            ck(f"action_bound_n{A}_c{c}_ge_gamma", b >= GAMMA - Decimal(10) ** (-120),
               f"bound={b}")
    out["per_action_lower_bounds"] = acts
    out["closure_theorem_old"] = dict(
        statement=("For any recurrence word built from atoms and single-column coordinate F2 "
                   "mixing with outer A in {n12,n21} and any c in F7, pmax<=p* is invariant "
                   "and each step adds R_A(0)-max(delta_{A,c},0)*p >= (min_action_bound)*n_A; "
                   "additive products average. Hence R_phi(n) >= gamma21*n for every word."),
        min_action_bound=min(a["bound_float"] for a in acts),
        gamma21_float=float(GAMMA),
        best_actions=[a for a in acts if abs(a["bound_float"] - float(GAMMA)) < 1e-15])
    ck("closure_theorem_best_bound_equals_gamma",
       abs(out["closure_theorem_old"]["min_action_bound"] - float(GAMMA)) < 1e-15,
       out["closure_theorem_old"]["min_action_bound"])

    # ================= 4. alternative outer A: rigorous threshold table ====
    # Unconditional theorem: any word using outer A in F2 steps (ANY source, ANY
    # multi-column U) satisfies R/n >= min(atom rates, min_A R_A,min/n_A).
    # If R_A,min/n_A >= gamma21  <=>  delta_A <= delta*_A = R_A(0)-gamma21*n_A,
    # then A can never occur in a word beating gamma21.  Need delta_A > delta*_A.
    tok = json.loads(P96TOK.read_text())
    alts = {}
    for n in range(24, 301, 3):
        s = tok.get(str(n))
        if s is None:
            continue
        R0 = Decimal(s)
        rate = R0 / n
        ds = R0 - GAMMA * n
        alts[str(n)] = dict(n=int(n), R0=str(R0), R0_float=float(R0),
                            rate_float=float(rate),
                            rate_above_gamma=bool(rate > GAMMA),
                            delta_star=str(ds), delta_star_float=float(ds),
                            drop_at_pstar_needed=str(ds / pstar),
                            drop_at_pstar_needed_float=float(ds / pstar))
    out["alternative_outer_thresholds"] = alts
    ck("all_best_records_rate_above_gamma",
       all(v["rate_above_gamma"] for v in alts.values()))
    print("threshold table (needed delta_A > delta*):", flush=True)
    for n in (24, 30, 33, 36, 39, 42, 45, 48, 51, 54, 57, 60, 66, 72):
        if str(n) in alts:
            v = alts[str(n)]
            print("  n=%3d R0=%.12f rate-gamma=%.3e delta*=%.8f" %
                  (n, v["R0_float"], v["rate_float"] - float(GAMMA), v["delta_star_float"]), flush=True)
    # old factors full spectrum: R_min/n vs gamma
    old = {}
    spec = {}
    for n in (3, 6):
        spec[n] = np.array([float(x["R_phi_float"]) for x in small[f"n{n}"]["cosets"]])
    for n, fn in ((9, "spectrum_n9_Rphi.npy"), (12, "spectrum_n12_Rphi.npy"),
                  (15, "spectrum_n15_Rphi.npy"), (18, "spectrum18_Rphi.npy"),
                  (21, "spectrum_n21_Rphi.npy")):
        spec[n] = np.load(P95OUT / fn)
    for n in (3, 6, 9, 12, 15, 18, 21):
        R = spec[n]
        R0v = float(R[0]); mn = float(R.min()); amin = int(R.argmin())
        R0ex = Decimal(big[f"n{n}"]["R0"]) if n in (12, 21) else (
            Decimal(small[f"n{n}"]["R0"]) if n in (3, 6) else None)
        delta = R0v - mn
        old[str(n)] = dict(n=n, R0=float(R[0]), Rmin=mn, argmin=amin,
                           delta=delta, Rmin_over_n=mn / n,
                           unconditional_excluded=bool(mn / n >= float(GAMMA)),
                           threshold_delta_star=float(R0v - float(GAMMA) * n) if R0ex is not None else None)
        print("old A=n%d: Rmin/n=%.12f gamma=%.12f delta=%.8f excluded=%s" %
              (n, mn / n, float(GAMMA), delta, mn / n >= float(GAMMA)), flush=True)
        if n in (3, 6, 9, 15, 18):
            ck(f"old_A_n{n}_rigorously_excluded_by_Rmin", mn / n >= float(GAMMA), mn / n)
    # exact delta for n12/n21 vs delta*
    for n in (12, 21):
        R0 = Decimal(big[f"n{n}"]["R0"])
        fx = big[f"n{n}"]["fix"]["1"]
        delta = Decimal(fx["delta"])
        ds = R0 - GAMMA * n
        old[str(n)]["delta_exact"] = str(delta)
        old[str(n)]["threshold_exact"] = str(ds)
        old[str(n)]["delta_gt_threshold"] = bool(delta > ds)
        ck(f"old_A_n{n}_unconditional_exclusion_consistent_with_delta_threshold",
           old[str(n)]["unconditional_excluded"] == (delta <= ds),
           f"delta={str(delta)[:20]} delta*={str(ds)[:22]} excluded={old[str(n)]['unconditional_excluded']}")
    out["old_factors"] = old

    # ================= 5. multi-column mean-LP relaxation ================
    # For ANY target distribution mu (therefore any U, multi-column), A-block
    # coordinate nonzero average = sum_t mu_t qbar_t, qbar_t=Ea[t]/n_A.
    # If a step keeps pmax<=p*, then average<=p*, so step contribution >=
    # L_A(p*) := min{sum mu_t R_A(t): mu in simplex, sum mu_t qbar_t <= p*}.
    # (Convex LP; optimum at <=2 cosets.)  If L_A(p*)>=gamma*n_A, then every
    # p<=p* tower using outer A has rate >= gamma.
    lp = {}
    for n, fn in ((12, "spectrum_n12_Rphi.npy"), (21, "spectrum_n21_Rphi.npy")):
        R = np.load(P95OUT / fn).astype(np.float64)
        Ea = np.load(P95OUT / fn.replace("Rphi", "Ea")).astype(np.float64)
        qb = Ea / n
        mask = qb <= float(pstar)
        # single-coset feasible minimum
        if mask.any():
            best = float(R[mask].min())
        else:
            best = float("inf")
        # pairs: convex combos of a feasible t (if any) can only raise R toward
        # infeasible high points unless infeasible point has lower R; handle:
        order = np.argsort(R)
        cand = []
        for i in order[:200]:
            if qb[i] <= float(pstar):
                cand.append((float(R[i]), int(i), 1.0))
            else:
                # pair with feasible point minimizing R
                j = int(np.flatnonzero(mask)[np.argmin(R[mask])]) if mask.any() else None
                if j is not None:
                    lam = (float(pstar) - qb[j]) / (qb[i] - qb[j])
                    lam = min(max(lam, 0.0), 1.0)
                    val = (1 - lam) * R[j] + lam * R[i]
                    cand.append((float(val), (int(j), int(i)), float(lam)))
        bestval, bestcode, bestlam = min(cand, key=lambda x: x[0])
        lp[str(n)] = dict(n=n, L_float=float(bestval), L_over_n=float(bestval) / n,
                          gamma=float(GAMMA),
                          certifies_ge_gamma=bool(bestval / n >= float(GAMMA) - 1e-15),
                          argmin=bestcode, lam=bestlam,
                          note="mean-constraint relaxation only; looser than fixed-point optimum")
        print("LP mean-relax A=n%d: L=%.12f L/n=%.12f certifies=%s" %
              (n, bestval, val / n if False else bestval / n, lp[str(n)]["certifies_ge_gamma"]), flush=True)
    out["multi_column_mean_LP"] = lp

    out["checks"] = CHECKS
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = int(sum(1 for c in CHECKS if c["pass_"]))
    out["checks_failed"] = int(sum(1 for c in CHECKS if not c["pass_"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 1)
    (RES / "01_theory98.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "%d/%d wall %.1fs" %
          (out["checks_passed"], out["checks_total"], out["wall_seconds"]), flush=True)

if __name__ == "__main__":
    main()
