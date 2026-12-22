#!/usr/bin/env python3
"""Phase97 c7-e-w3 step 06: alternate A cosets and multi-column bounds.

1. Own full coset spectra for n12,n21 (FFT DP) to obtain the scalar coset
   tables R_A(c t_A), delta_A, and loss_min = min_{t notin {0,+-t_A}}
   (R_A(t)-R_A(0)); checks the exact Decimal coset values of step 01.
2. Independent disjoint-spanning-basis hyperplane bound for the eight
   original Phase95 source blocks (n3,n12,n15,n18,n21,n24old,n27,n30new)
   toward A=n21 and A=n12:
      any rank>=2 linear map U with image meeting span(t_A):
        gain <= delta_A - (delta_A + loss_min) * L_B,
      where L_B = sum_i u^{w_i}/Z_B over disjoint spanning bases of D_B
      selected greedily in increasing weight order (rigorous lower bound on
      P(psi != 0) for any nonzero linear functional psi on span(D_B)).
   Compare with the coordinate gain delta_A * pmax_B.  Stop packing once the
   bound is strictly below the coordinate gain (further bases only lower it).
3. Alternate single-column cosets c=2..6 for A=n12,n21 on the original and
   nested sources: delta_{A,c} < 0 for all c!=0,1,6, so the candidate R is
   strictly larger than the additive c=0 candidate and hence cannot improve
   any source; c=6 is the same coset as c=1.  The asymptotic per-step lower
   bound of step 04 excludes them at every tower length as well.
4. A in {n9,n15,n18}: R_A(0) is the strict spectrum minimum (step 01), so
   all non-zero cosets are worse and no F2 mixing candidate can improve.
5. Nested sources: rank>=2 is NOT covered by the hyperplane bound here; we
   record this residual explicitly (only coordinate/rank-1 constructions were
   enumerated numerically by w1/w2/w5).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as LB
import own_lib as O
import reclib as RC

OUT = HERE.parent / "outputs"
BASE = OUT / "_baseline"
U = O.U1
INV7 = [0, 1, 4, 5, 2, 3, 6]


class Basis:
    def __init__(self, n):
        self.rows = []
        self.piv = []
        self.n = n

    def reduce(self, v):
        for row, p in zip(self.rows, self.piv):
            c = int(v[p])
            if c:
                v = (v - c * row) % 7
        return v

    def add(self, v):
        v = self.reduce(v)
        nz = np.nonzero(v)[0]
        if len(nz) == 0:
            return False
        p = int(nz[0])
        v = (v * INV7[int(v[p])]) % 7
        for i in range(len(self.rows)):
            c = int(self.rows[i][p])
            if c:
                self.rows[i] = (self.rows[i] - c * v) % 7
        self.rows.append(v)
        self.piv.append(p)
        return True


def greedy_packing(D, wt, delta, loss, gcoord, max_seconds=600.0):
    """Greedy disjoint spanning bases, scanning unused rows in weight order
    for each new basis (so previously skipped dependent rows can be reused)."""
    Dm = D.astype(np.int64) % 7
    M, n = Dm.shape
    d = O.rank_gf7(Dm)
    Z = float((U ** wt.astype(np.float64)).sum())
    order = np.argsort(wt, kind="stable")
    used = np.zeros(M, dtype=bool)
    bases = 0
    wmax_list = []
    Lsum = 0.0
    t0 = time.time()
    full = True
    while True:
        B = Basis(n)
        sel = []
        for idx in order.tolist():
            if used[idx]:
                continue
            if B.add(Dm[idx]):
                used[idx] = True
                sel.append(idx)
                if len(B.rows) == d:
                    break
        if len(sel) < d:
            break
        wm = int(max(wt[i] for i in sel))
        wmax_list.append(wm)
        Lsum += float(U ** wm / Z)
        bases += 1
        bound = delta - (delta + loss) * Lsum
        if bound < gcoord - 1e-15:
            full = False
            break
        if time.time() - t0 > max_seconds:
            full = False
            break
    return dict(M=int(M), d=int(d), n_bases=int(bases), full_packing=bool(full),
                L_lower=float(Lsum), bound=float(delta - (delta + loss) * Lsum),
                wmax_min=int(min(wmax_list)) if wmax_list else None,
                wmax_max=int(max(wmax_list)) if wmax_list else None,
                sec=round(time.time() - t0, 2))


def collision_max(K, verbose=False):
    """max_t C_full(t)=sum_{x in A_K(t)} (u^{wt(x)}/Z)^2 via syndrome DP."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    shape = (7,) * r
    axes = [r - 1 - i for i in range(r)]

    def shift(arr, k, u):
        out = arr
        for i, ki in enumerate(k):
            ki = int(ki) % 7
            if ki:
                out = out + 0  # placeholder
                out = np.roll(out, -ki, axis=axes[i])
        return out

    def dp(u):
        arr = np.zeros(shape, dtype=np.float64)
        arr[(0,) * r] = 1.0
        for j in range(n):
            k = K[:, j]
            sh = _sh(arr, k, axes)
            shm = _sh(arr, -k, axes)
            arr = arr + u * (sh + shm)
        return arr

    Z = dp(U)
    N2 = dp(U * U)
    C = N2 / (Z * Z)
    return dict(Cmax=float(C.max()), Cmean=float(C.mean()),
                Cmin=float(C.min()), Zmin=float(Z.min()), Zmax=float(Z.max()),
                C_at0=float(C.ravel()[0]),
                argmax=int(np.argmax(C)))


def _sh(arr, k, axes):
    out = arr
    for i, ki in enumerate(k):
        ki = int(ki) % 7
        if ki:
            out = np.roll(out, -ki, axis=axes[i])
    return out


def main():
    t0 = time.time()
    out = dict(phase=97, member="c7-e-w3", step="06_multicol_and_cosets")
    CH = []

    def ck(name, ok, detail=""):
        CH.append(dict(check=name, pass_=bool(ok), detail=str(detail)))
        if not ok:
            print("FAIL", name, detail, flush=True)

    th = json.loads((OUT / "01_theory_fixedpoints.json").read_text())

    # ---------- 1. own full spectra n12,n21 ----------
    spec = {}
    for A in (12, 21):
        t = time.time()
        sp = LB.coset_spectrum(LB.K[A], verbose=False)
        R = sp["Rphi"].astype(np.float64)
        R0 = float(R[0])
        tA = LB.TSTAR[A]
        ctab = []
        for c in range(7):
            code = int(LB.key7(((c * tA) % 7)[None, :])[0])
            ctab.append(float(R[code]))
        mask = np.ones(len(R), dtype=bool)
        for c in (0, 1, 6):
            code = int(LB.key7(((c * tA) % 7)[None, :])[0])
            mask[code] = False
        loss_min = float(R[mask].min() - R0)
        delta = ctab[0] - ctab[1]
        spec[f"n{A}"] = dict(size=int(len(R)), r=int(sp["r"]),
                             R0=R0, ctab=ctab, delta=float(delta),
                             loss_min=loss_min,
                             min_R=float(R.min()), n_below=int((R < R0 - 1e-11).sum()),
                             zrel=float(sp["zrel"]),
                             sec=round(time.time() - t, 2))
        # compare with exact Decimal table
        for c in range(7):
            ex = th["tabs"][str(A)][str(c)]["R_phi_float"]
            if abs(ex - ctab[c]) > 2e-13:
                ck(f"spectrum_vs_exact_n{A}_c{c}", False,
                   f"{ex} vs {ctab[c]}")
        ck(f"spectrum_n{A}_Zconst", sp["zrel"] < 1e-12, sp["zrel"])
        print("spectrum n%d: R0=%.15f delta=%.12g loss_min=%.12g n_below=%d (%.1fs)" %
              (A, R0, delta, loss_min, int((R < R0 - 1e-11).sum()),
               time.time() - t), flush=True)
    out["spectra"] = spec

    # ---------- 2. collision max for A cosets ----------
    coll = {}
    for A in (12, 21):
        coll[f"n{A}"] = collision_max(LB.K[A])
        print("collision n%d: Cmax=%.8g Cmin=%.8g Cmean=%.8g" %
              (A, coll[f"n{A}"]["Cmax"], coll[f"n{A}"]["Cmin"],
               coll[f"n{A}"]["Cmean"]), flush=True)
    out["collision_max"] = coll

    # ---------- 3. disjoint-basis packings for atoms + original sources ----
    SOURCES = [("n3", "n3"), ("n12", "n12"), ("n15", "n15"),
               ("n18", "n18"), ("n21", "n21"), ("n24old", "n24"),
               ("n27", "n27"), ("n30new", "n30new")]
    pack = {}
    for tag, dname in SOURCES:
        D, wt, _ = LB.build_D(dname, cache=True)
        pack[tag] = dict(D=D, wt=wt)
    # atom lower bounds L are the A=n21 packings (A-independent)
    out["bounds"] = {}
    for A in (21, 12):
        delta = spec[f"n{A}"]["delta"]
        loss = spec[f"n{A}"]["loss_min"]
        for tag, dname in SOURCES:
            D, wt = pack[tag]["D"], pack[tag]["wt"]
            # coordinate pmax of source
            w = U ** wt.astype(np.float64)
            Z = float(w.sum())
            pnzs = [float(w[D[:, j] != 0].sum() / Z) for j in range(D.shape[1])]
            pmax = max(pnzs)
            gcoord = delta * pmax
            res = greedy_packing(D, wt, delta, loss, gcoord)
            res.update(A=A, source=tag, delta=delta, loss_min=loss,
                       pmax=pmax, coord_gain=gcoord,
                       excluded_vs_coord=bool(res["bound"] < gcoord - 1e-15),
                       excluded_vs_zero=bool(res["bound"] < 0.0))
            out["bounds"][f"A{A}_{tag}"] = res
            ck(f"bound_excluded_A{A}_{tag}", res["excluded_vs_coord"],
               f"bound={res['bound']:.6g} gcoord={gcoord:.6g} L={res['L_lower']:.6g} bases={res['n_bases']}")
            print("A=%d B=%-7s d=%2d bases=%4d L=%.6f bound=%+.6e gcoord=%.6e %s" %
                  (A, tag, res["d"], res["n_bases"], res["L_lower"],
                   res["bound"], gcoord,
                   "EXCLUDED" if res["excluded_vs_coord"] else "NOT-EXCLUDED"),
                  flush=True)
    # cross-check against w2's 04_bounds where tags match (their L is with
    # 60 bases or until bound<-0.001; ours stops once bound<coord gain)
    w2b = HERE.parents[1] / "c7-e-w2" / "outputs" / "04_bounds.json"
    xc = {}
    if w2b.exists():
        w2j = json.loads(w2b.read_text())
        w2m = {r["tag"]: r for r in w2j}
        for tag in ("n3", "n12", "n15", "n18", "n21", "n24old", "n27"):
            key = f"A21_{tag}"
            if key in out["bounds"] and tag in w2m:
                xc[tag] = dict(our_L=out["bounds"][key]["L_lower"],
                               w2_L=w2m[tag]["L_lower"],
                               our_bound=out["bounds"][key]["bound"],
                               w2_bound=w2m[tag]["rank2plus_gain_upper"])
        out["w2_bounds_crosscheck"] = xc
        print("w2 bounds cross-check:", json.dumps(xc, indent=0)[:500], flush=True)

    # ---------- 4. alternate cosets table ----------
    alt = {}
    for A in (12, 21):
        R0 = th["tabs"][str(A)]["0"]["R_phi_float"]
        rows = []
        for c in range(7):
            Rc = th["tabs"][str(A)][str(c)]["R_phi_float"]
            rows.append(dict(c=c, delta=float(R0 - Rc),
                             candidate_extra_over_c0_if_p=0.5,
                             note=("additive c=0" if c == 0 else
                                   ("same as c=1 by symmetry" if c == 6 else
                                    "delta>0 improving coset" if R0 - Rc > 0
                                    else "delta<0 worse than additive"))))
        alt[f"n{A}"] = rows
        for r in rows:
            if r["c"] in (2, 3, 4, 5):
                ck(f"alt_coset_negative_n{A}_c{r['c']}", r["delta"] < 0, r["delta"])
    out["alternate_cosets"] = alt

    # A in {9,15,18}: from step 01 spectra, no below-baseline cosets
    small = {}
    for A in (9, 15, 18):
        sp = th["spectra_small"][f"n{A}"]
        small[f"n{A}"] = dict(R0=sp["R0"], second_lowest=sp["second_lowest"],
                              n_below=sp["n_below"],
                              loss_min=sp["second_lowest"] - sp["R0"])
        ck(f"small_A_no_sub_baseline_n{A}", sp["n_below"] == 0, sp["n_below"])
    out["A_n9_n15_n18"] = small

    out["checks"] = CH
    out["checks_total"] = len(CH)
    out["checks_passed"] = int(sum(1 for c in CH if c["pass_"]))
    out["checks_failed"] = int(sum(1 for c in CH if not c["pass_"]))
    out["nested_source_rank2_note"] = (
        "Rigorous hyperplane exclusion is established only for the eight "
        "original Phase95 source blocks. For nested sources the required "
        "lower bound on P(psi != 0) for all nonzero functionals is not "
        "supplied here (a slice-probability bound is needed); no claim.")
    out["verdict"] = "PASS" if out["checks_failed"] == 0 else "FAIL"
    out["wall_seconds"] = round(time.time() - t0, 1)
    (OUT / "06_multicol_and_cosets.json").write_text(json.dumps(out, indent=1, default=str))
    print("VERDICT", out["verdict"], "%d/%d checks, wall %.1fs" %
          (out["checks_passed"], out["checks_total"], out["wall_seconds"]), flush=True)


if __name__ == "__main__":
    main()
