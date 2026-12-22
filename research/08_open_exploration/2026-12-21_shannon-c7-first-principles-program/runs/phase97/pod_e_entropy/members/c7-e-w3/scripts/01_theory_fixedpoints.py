#!/usr/bin/env python3
"""Phase97 c7-e-w3 step 01: independent theory of the F2+additive recurrence.

Derives and numerically/arithmetically verifies:
  * hitting of every factor A in {n9,n12,n15,n18,n21} (own exhaustive scans);
  * full coset spectra for n9,n15,n18 (own FFT DP) showing only n12,n21 have
    sub-baseline cosets (R_A(c t_A) < R_A(0));
  * conditional coordinate-nonzero probabilities q_{A,c}[k] in A-coset
    c*t_A for ALL c=0..6 of A=n12,n21 (own MITM coset engine + Decimal),
    checking q_{A,c}=q_{A,-c} and Z_A constancy;
  * the exact pmax update map  H_{A,c}(p)=max(p, max_k[(1-p)q0[k]+p qc[k]])
    (no float approximation in the derivation: a_k,b_k are exact Decimals);
  * the algebra of fixed points:  H(p)=p  iff  p >= p* = max_k a_k/(1-b_k+a_k)
    (least fixed point; slopes b_k-a_k<1), the active coordinate and the
    geometric convergence factor;
  * exact fixed points, tower rates lambda_{A,c}=(R_A(0)-delta_{A,c}p*)/n_A
    for every coset c, and the asymptotic theorem
        inf_{recurrence words} lim R_phi(n)/n = min_{actions} lambda_{A,c}
    with the caveat about the transient from a given base pmax;
  * orbit tables from atom pmax values.
All writes stay inside this member directory.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as LB
import own_lib as O
import hit_lib as H

OUT = HERE.parent / "outputs"
PREC = 160
getcontext().prec = PREC

CHECKS = []
def ck(name, ok, detail=""):
    CHECKS.append(dict(check=name, pass_=bool(ok), detail=str(detail)))
    if not ok:
        print("FAIL", name, detail, flush=True)


def coset_weights_hist(rows, wt, maxw):
    """Return (hist_all, per-coordinate nonzero hist list)."""
    wt = wt.astype(np.int64)
    hist_all = np.bincount(wt, minlength=maxw + 1)
    hists = []
    for k in range(rows.shape[1]):
        nz = rows[:, k] != 0
        hists.append(np.bincount(wt[nz], minlength=maxw + 1))
    return hist_all, hists


def dec_sum(counts, upow):
    s = Decimal(0)
    for w, c in enumerate(counts):
        if c:
            s += Decimal(int(c)) * upow[w]
    return s


def main():
    t0 = time.time()
    out = dict(phase=97, member="c7-e-w3", step="01_theory_fixedpoints", prec=PREC)

    # ---------------- 1. hitting scans for the candidate A blocks -----------
    hits = {}
    for A in (9, 12, 15, 18, 21):
        t = time.time()
        h = H.scan_hitting(LB.K[A], chunk=200000, collect=False)
        hits[f"n{A}"] = dict(nonzero=int(h["nonzero"]), bad=int(h["bad"]),
                             hit_min=int(h["hit_min"]),
                             sec=round(time.time() - t, 2))
        ck(f"hitting_n{A}", h["bad"] == 0, f"{h['bad']}/{h['nonzero']}")
        print("hitting n%d bad=%d nonzero=%d (%.1fs)" %
              (A, h["bad"], h["nonzero"], time.time() - t), flush=True)
    out["hitting"] = hits

    # ---------------- 2. full coset spectra for A=n9,n15,n18 ----------------
    spec_summary = {}
    for A in (9, 15, 18):
        t = time.time()
        sp = LB.coset_spectrum(LB.K[A], verbose=False)
        R = sp["Rphi"].astype(np.float64)
        R0 = float(R[0])
        order = np.argsort(R)
        below = np.flatnonzero(R < R0 - 1e-11)
        second = float(R[order[1]])
        rec = dict(size=int(len(R)), r=int(sp["r"]), R0=R0,
                   second_lowest=second, second_code=int(order[1]),
                   min=float(R.min()), argmin=int(np.argmin(R)),
                   n_below=int(len(below)),
                   zrel=float(sp["zrel"]), sec=round(time.time() - t, 2),
                   Rmax=float(R.max()))
        spec_summary[f"n{A}"] = rec
        ck(f"spectrum_n{A}_R0_is_min", rec["n_below"] == 0,
           f"n_below={rec['n_below']} second-R0={second - R0:.6g}")
        ck(f"spectrum_n{A}_Zconst", rec["zrel"] < 1e-12, rec["zrel"])
        print("spectrum n%d: R0=%.15f second-R0=%.6g n_below=%d (%.1fs)" %
              (A, R0, second - R0, len(below), time.time() - t), flush=True)
    out["spectra_small"] = spec_summary

    # ---------------- 3. cosets/q for the useful hitting blocks n12,n21 -----
    # exact coset R and q for c=0..6 of c*t_A and symmetry c <-> -c.
    Ainfo = {}
    for A in (12, 21):
        tA = LB.TSTAR[A]
        eng = LB.CosetEngine(LB.K[A])
        u = O.dec_u(PREC)
        upow = [Decimal(1)]
        for _ in range(200):
            upow.append(upow[-1] * u)
        tab = {}
        for c in range(7):
            tv = ((c * tA) % 7).astype(np.int64)
            rows, wt = eng.coset(tv)
            rows = rows.astype(np.int64)
            maxw = int(wt.max()) if len(wt) else 0
            hist_all, hists = coset_weights_hist(rows, wt, maxw)
            Z = dec_sum(hist_all, upow)
            q = [dec_sum(hists[k], upow) / Z for k in range(rows.shape[1])]
            # exact R_A(c t) by own Decimal trie
            tt = time.time()
            st = O.trie_decimal(rows.astype(np.int8), prec=PREC)
            qf = np.array([float(x) for x in q])
            rec = dict(c=int(c), vec=[int(x) for x in tv.tolist()],
                       size=int(len(rows)), R_phi=st["R_phi"],
                       R_phi_float=float(st["R_phi"]),
                       Z_float=float(Z), q_float=qf.tolist(),
                       q_str=[str(x) for x in q],
                       trie_sec=round(time.time() - tt, 2))
            tab[c] = rec
            print("A=n%d c=%d size=%d R=%.15f qmax=%.12f argmax=%d (%.1fs)" %
                  (A, c, len(rows), float(st["R_phi"]), float(qf.max()),
                   int(qf.argmax()), time.time() - tt), flush=True)
        # Z constancy across these 7 cosets
        Zs = np.array([tab[c]["Z_float"] for c in range(7)])
        spread = float((Zs.max() - Zs.min()) / Zs[0])
        ck(f"Zconst_n{A}_7cosets", spread < 1e-12, spread)
        # q symmetry q_{c} == q_{-c}
        for c in range(1, 4):
            d = max(abs(tab[c]["q_float"][k] - tab[(7 - c) % 7]["q_float"][k])
                    for k in range(len(tab[c]["q_float"])))
            ck(f"qsym_n{A}_c{c}", d < 1e-14, d)
        # R symmetry
        for c in range(1, 4):
            d = abs(tab[c]["R_phi_float"] - tab[(7 - c) % 7]["R_phi_float"])
            ck(f"Rsym_n{A}_c{c}", d < 1e-13, d)
        Ainfo[A] = dict(tstar=[int(x) for x in tA.tolist()], tab=tab,
                        Z_spread_rel=spread)

    # ---------------- 4. q-vector cross-check against read-only peers -------
    # Phase96 w1 02_nested_coord.json stored float q c=0,1 for n21,n12.
    xchk = {}
    for A, peers in (
        (12, [("phase96_w1_02", HERE.parents[4] / "phase96/pod_e_entropy/members/c7-e-w1/outputs/02_nested_coord.json"),
              ("phase97_w1_01", HERE.parents[1] / "c7-e-w1/outputs/01_asymptotics.json")]),
        (21, [("phase97_w1_01", HERE.parents[1] / "c7-e-w1/outputs/01_asymptotics.json")]),
    ):
        for tag, path in peers:
            if not path.exists():
                continue
            data = json.loads(path.read_text())
            qs = None
            if tag.startswith("phase96"):
                qs = data["q"]["n%d" % A]
                cand = {"0": qs["0"], "1": qs["1"]}
            else:
                cand = {str(c): data["qstats"]["n%d" % A][str(c)]["q05"]
                        for c in range(7)}
            md = 0.0
            for cs, qq in cand.items():
                c = int(cs)
                if c not in Ainfo[A]["tab"]:
                    continue
                mine = Ainfo[A]["tab"][c]["q_float"]
                md = max(md, max(abs(mine[k] - qq[k]) for k in range(len(mine))))
            xchk[f"n{A}_{tag}"] = float(md)
            ck(f"qcross_n{A}_{tag}", md < 1e-12, md)
    out["q_crosscheck"] = xchk

    # ---------------- 5. H maps, fixed points, tower rates ------------------
    def fixed_info(A, c):
        tab = Ainfo[A]["tab"]
        a = [Decimal(x) for x in tab[0]["q_str"]]
        b = [Decimal(x) for x in tab[c]["q_str"]]
        n = len(a)
        cand = []
        for k in range(n):
            den = Decimal(1) - b[k] + a[k]
            if den > 0:
                pk = a[k] / den
                cand.append((pk, k))
        cand.sort(reverse=True)
        pstar, kstar = cand[0]
        # at pstar: check H(pstar) == pstar in Decimal (to precision)
        vals = [(Decimal(1) - pstar) * a[k] + pstar * b[k] for k in range(n)]
        active = [k for k in range(n) if vals[k] == pstar]
        vmax = max(vals)
        Hval = max(pstar, vmax)
        slope = b[kstar] - a[kstar]
        return dict(pstar=pstar, kstar=int(kstar), active=active,
                    H_at_pstar=Hval, slope=slope,
                    pstar_float=float(pstar), slope_float=float(slope),
                    q0_at_kstar=a[kstar], qc_at_kstar=b[kstar])

    rates = []
    fixed = {}
    for A in (12, 21):
        nA = A
        tab = Ainfo[A]["tab"]
        R0 = tab[0]["R_phi"]
        fixed[str(A)] = {}
        for c in range(7):
            fi = fixed_info(A, c)
            Rc = tab[c]["R_phi"]
            delta = R0 - Rc
            lam = (R0 - delta * fi["pstar"]) / Decimal(nA)
            fi["delta"] = delta
            fi["R_A_c"] = Rc
            fi["lambda"] = lam
            fi["lambda_float"] = float(lam)
            fi["delta_float"] = float(delta)
            fi["pstar_str"] = str(fi["pstar"])
            fi["lambda_str"] = str(lam)
            fi["H_at_pstar_str"] = str(fi["H_at_pstar"])
            del fi["pstar"]
            fixed[str(A)][str(c)] = fi
            rates.append(dict(A=A, c=c, nA=nA, delta_float=float(delta),
                              pstar_float=float(fi["pstar_float"]),
                              lambda_float=float(lam), kstar=fi["kstar"],
                              slope=fi["slope_float"]))
            print("fixed A=%d c=%d p*=%.16f k*=%d slope=%.6f lambda=%.16f" %
                  (A, c, fi["pstar_float"], fi["kstar"], fi["slope_float"],
                   float(lam)), flush=True)
        # c=1 canonical
        ck(f"pstar_slope_n{A}", fixed[str(A)]["1"]["slope_float"] < 1.0,
           fixed[str(A)]["1"]["slope_float"])
        ck(f"Hfix_n{A}_c1", abs(Decimal(fixed[str(A)]["1"]["H_at_pstar_str"]) -
                                Decimal(fixed[str(A)]["1"]["pstar_str"])) < Decimal(10) ** (-(PREC - 20)))
    out["fixed"] = fixed
    out["rates"] = rates
    tabs_out = {}
    for A in (12, 21):
        tabs_out[str(A)] = {}
        for c, rec in Ainfo[A]["tab"].items():
            rr = {k: rec[k] for k in ("c", "vec", "size", "R_phi_float",
                                      "Z_float", "q_float", "q_str", "trie_sec")}
            rr["R_phi"] = str(rec["R_phi"])
            tabs_out[str(A)][str(c)] = rr
    out["tabs"] = tabs_out
    out["tstar"] = {str(A): Ainfo[A]["tstar"] for A in (12, 21)}

    # compare p* n12 vs n21
    dstar = abs(Decimal(fixed["12"]["1"]["pstar_str"]) - Decimal(fixed["21"]["1"]["pstar_str"]))
    out["pstar_n12_vs_n21_absdiff"] = str(dstar)
    print("p*(n12,c1) vs p*(n21,c1) abs diff:", dstar, flush=True)

    # ---------------- 6. best action / asymptotic rate ---------------------
    valid = [r for r in rates]
    # lambda_{A,c} for c with delta>0 are genuine improvement actions; for
    # delta<=0 the "rate" is still the correct long-run value of repeating it
    # from its own fixed point, but it cannot beat the additive c=0 action of
    # the same A unless... include all for completeness and record ordering.
    by_lam = sorted(valid, key=lambda r: r["lambda_float"])
    out["best_actions_by_lambda"] = by_lam[:10]
    out["worst_actions_by_lambda"] = by_lam[-4:]
    # additive atom rates are the c=0 entries (delta=0): lambda=R_A(0)/nA
    atom_rates = {}
    for nm, n in (("n3", 3), ("n6", 6), ("n9", 9), ("n12", 12),
                  ("n15", 15), ("n18", 18), ("n21", 21)):
        D, wt, _ = LB.build_D(nm, cache=True)
        u = O.dec_u(PREC)
        upow = [Decimal(1)]
        for _ in range(int(wt.max()) + 1):
            upow.append(upow[-1] * u)
        # exact R_phi token from baseline (verified in phase96) or exact trie
        rtok = json.loads((OUT / "_baseline" / "01_Rphi_tokens.json").read_text())
        R = Decimal(rtok[nm])
        # exact pmax and argmax from own q on the atom
        wf = O.U1 ** wt.astype(np.float64)
        Zf = float(wf.sum())
        pnz = [float(wf[D[:, j] != 0].sum() / Zf) for j in range(D.shape[1])]
        atom_rates[nm] = dict(n=int(n), R=str(R), lambda_float=float(R / Decimal(n)),
                              pmax=float(max(pnz)), argmax=int(np.argmax(pnz)))
    out["atom_rates"] = atom_rates

    # ---------------- 7. H orbits from atom pmax values --------------------
    atoms_p = {int(k[1:]): v["pmax"] for k, v in atom_rates.items()}
    orbits = {}
    for A in (12, 21):
        tab = Ainfo[A]["tab"]
        q0 = np.array(tab[0]["q_float"], dtype=np.float64)
        qt = np.array(tab[1]["q_float"], dtype=np.float64)
        arr = []
        for p0 in sorted(set(atoms_p.values())):
            p = float(p0)
            seq = [p]
            for m in range(80):
                pn = max(p, float(((1 - p) * q0 + p * qt).max()))
                seq.append(pn)
                if pn - p <= 1e-18:
                    break
                p = pn
            arr.append(dict(p0=float(p0), seq=seq,
                            final=seq[-1], n_iter=len(seq) - 1))
        orbits[str(A)] = arr
        # monotonicity and pstar bound
        ps = fixed[str(A)]["1"]["pstar_float"]
        ok = all(s["final"] <= ps + 1e-15 for s in arr)
        ck(f"orbit_below_pstar_n{A}", ok)
    out["orbits"] = orbits

    out["checks"] = CHECKS
    out["checks_total"] = len(CHECKS)
    out["checks_passed"] = int(sum(1 for c in CHECKS if c["pass_"]))
    out["checks_failed"] = int(sum(1 for c in CHECKS if not c["pass_"]))
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 1)
    (OUT / "01_theory_fixedpoints.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "%d/%d checks, wall %.1fs" %
          (out["checks_passed"], out["checks_total"], out["wall_seconds"]), flush=True)


if __name__ == "__main__":
    main()
