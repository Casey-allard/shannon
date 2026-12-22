#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 03: rank-1 U optimality / bounds.

For U = -t_A * ell^T (rank one, image in the line F7*t_A) the F2 mixing
R_phi is  R_B + R_A(0) + sum_y p_B(y) Delta_A(ell(y) t_A), i.e. a function
of the distribution of ell(y) over y in D_B.  For A=n12/n21 only the two
cosets +-t_A lie below the baseline R_A(0); +-2t_A and +-3t_A lie above.
Hence with a=mass(ell in {1,6}), b=mass(ell in {2,5}), c3=mass(ell in {3,4})
   improvement over additive R_A(0)+R_B  G = delta*a - loss2*b - loss3*c3.
This script computes:
  * exact exhaustive maximum over ALL linear functionals ell (7^{d_B}
    functionals, d_B=dim span(D_B)) for d_B<=7 (B=n3,n6,n9,n12);
  * exact enumeration of all "ternary functionals" (ell(D_B) subset
    {0,+-1}, zero penalty) for d_B<=14 (B=n15,n18,n21,n24) by solving on a
    row basis and filtering;
  * multi-start coordinate-ascent heuristic for all B (incl. n27,n30new);
  * the rigorous rank-1 upper bound G <= delta*(1-p_B(0)) (zero row mass);
  * the identity U=-t_A ell^T and reconstruction of ell in original coords.
No claim of global optimality for the heuristic cases.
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

OUT = HERE.parent / "outputs"
getcontext().prec = 260
DEC = 260

ALL_B = ["n3", "n6", "n9", "n12", "n15", "n18", "n21", "n24", "n27", "n30new"]
# pairs of interest: (A, B, is_current_record_AB)
PAIRS = [
    (21, "n3", True), (21, "n6", False), (21, "n9", False), (21, "n12", False),
    (12, "n12", False), (12, "n3", False), (12, "n6", False), (12, "n9", False),
    (21, "n15", True), (21, "n18", True), (21, "n21", True),
    (21, "n24", True), (21, "n27", True), (21, "n30new", True),
    (12, "n21", True),
]
# record coordinate j for the eight Phase95 records
REC_J = {(21, "n3"): 0, (12, "n21"): 10, (21, "n15"): 8,
         (21, "n18"): 16, (21, "n21"): 10, (21, "n24"): 10,
         (21, "n27"): 16, (21, "n30new"): 22}


def decode_base7(codes, d):
    V = np.empty((len(codes), d), dtype=np.int64)
    z = np.asarray(codes, dtype=np.int64).copy()
    for j in range(d):
        V[:, j] = z % 7
        z //= 7
    return V


def gain_from_masses(m, delta, loss2, loss3):
    return delta * (m[1] + m[6]) - loss2 * (m[2] + m[5]) - loss3 * (m[3] + m[4])


def eval_gain(c, z, p, delta, loss2, loss3):
    s = (z @ c) % 7
    m = np.bincount(s, weights=p, minlength=7)
    return float(gain_from_masses(m, delta, loss2, loss3)), m


def exhaustive(z, p, delta, loss2, loss3, chunk=30000, verbose=True):
    N, d = z.shape
    total = 7 ** d
    best = (-1e30, None, None)
    best_coord_eta = None
    # collect top candidates and count beating 0
    n_pos = 0
    t0 = time.time()
    for start in range(0, total, chunk):
        codes = np.arange(start, min(total, start + chunk), dtype=np.int64)
        V = decode_base7(codes, d).astype(np.int16)
        s = (V @ z.astype(np.int16).T) % 7       # chunk x N int16
        G = np.zeros(len(codes), dtype=np.float64)
        for vals, coef in (((1, 6), delta), ((2, 5), -loss2), ((3, 4), -loss3)):
            mask = (s == vals[0])
            if len(vals) > 1:
                mask |= (s == vals[1])
            G += coef * (mask @ p)
        n_pos += int(np.sum(G > 1e-12))
        i = int(np.argmax(G))
        if float(G[i]) > best[0]:
            best = (float(G[i]), V[i].astype(np.int64).copy(), int(codes[i]))
        if verbose and (start // chunk) % 10 == 0:
            print(f"    exhaustive d={d}: {start+len(codes)}/{total} best={best[0]:.12g} {time.time()-t0:.1f}s", flush=True)
    # recover masses for best
    m_best = np.bincount((z @ best[1]) % 7, weights=p, minlength=7)
    return dict(total=total, d=int(d), best_G=best[0],
                best_c=[int(x) for x in best[1]], best_code=int(best[2]),
                best_masses=[float(x) for x in m_best],
                n_positive_functionals=n_pos,
                sec=round(time.time() - t0, 2))


def gf7_inverse(A):
    d = A.shape[0]
    aug = np.hstack([A % 7, np.eye(d, dtype=np.int64)])
    R, piv = O.rref_gf7(aug, ncols=2 * d)
    assert len(piv) == d and all(p == i for i, p in enumerate(piv))
    return R[:, d:] % 7


def ternary_functionals(z, p, delta, loss2, loss3, max_d=11, chunk=200000, verbose=True):
    """All c with c.z_y in {0,+-1} for every row y; exact for d<=max_d."""
    N, d = z.shape
    if d > max_d:
        return dict(done=False, d=int(d), reason=f"d>{max_d}")
    t0 = time.time()
    # independent rows of z = pivot columns of z^T (rref)
    Rm, piv_rows = O.rref_gf7(z.T)
    assert len(piv_rows) == d
    Zsub = z[piv_rows] % 7
    inv = gf7_inverse(Zsub)
    # all v in {0,+-1}^d  (represented 0,1,6)
    total = 3 ** d
    survivors = []
    row_order = [int(i) for i in range(N) if i not in set(int(x) for x in piv_rows)]
    # use a few rows that are likely to cut quickly
    for start in range(0, total, chunk):
        idx = np.arange(start, min(total, start + chunk), dtype=np.int64)
        # ternary digits base 3 -> values 0,1,-1(6)
        V = np.empty((len(idx), d), dtype=np.int64)
        zi = idx.copy()
        for j in range(d):
            r = zi % 3
            V[:, j] = np.where(r == 0, 0, np.where(r == 1, 1, 6))
            zi //= 3
        C = (V @ inv.T) % 7  # c columns for each v
        mask = np.ones(len(C), dtype=bool)
        for ri in row_order:
            if not np.any(mask):
                break
            cc = C[mask]
            s = (cc @ z[ri]) % 7
            good = (s == 0) | (s == 1) | (s == 6)
            # update mask
            pos = np.flatnonzero(mask)
            mask[pos[~good]] = False
        if np.any(mask):
            survivors.append(C[mask])
        if verbose and (start // chunk) % 8 == 0:
            ns = int(mask.sum()) + sum(len(x) for x in survivors[:-1]) if survivors else 0
            print(f"    ternary d={d}: {start+len(idx)}/{total} {time.time()-t0:.1f}s", flush=True)
    S = np.vstack(survivors) if survivors else np.zeros((0, d), dtype=np.int64)
    # verify all rows
    if len(S):
        ss = (S @ z.T) % 7
        ok = np.all((ss == 0) | (ss == 1) | (ss == 6), axis=1)
        S = S[ok]
    # evaluate
    best = (-1e30, None, None)
    for c in S:
        G, m = eval_gain(c, z, p, delta, loss2, loss3)
        if G > best[0]:
            best = (G, c.copy(), m)
    nonzero = S[np.any(S != 0, axis=1)]
    return dict(done=True, d=int(d), n_candidates_checked=int(total),
                n_ternary_including_zero=int(len(S)),
                n_ternary_nonzero=int(len(nonzero)),
                best_ternary_G=float(best[0]),
                best_ternary_c=[int(x) for x in best[1]] if best[1] is not None else None,
                best_ternary_masses=[float(x) for x in best[2]] if best[2] is not None else None,
                sec=round(time.time() - t0, 2))


def coordinate_ascent(z, p, delta, loss2, loss3, c0, max_sweeps=40):
    c = np.asarray(c0, dtype=np.int64).copy()
    s = (z @ c) % 7
    m = np.bincount(s, weights=p, minlength=7)
    G = float(gain_from_masses(m, delta, loss2, loss3))
    for sweep in range(max_sweeps):
        improved = False
        for j in range(z.shape[1]):
            idx = (z[:, j].astype(np.int64) * 7 + s).astype(np.int64)
            H = np.bincount(idx, weights=p, minlength=49).reshape(7, 7)
            best_v = None
            best_val = G + 1e-15
            for av in range(7):
                dv = (av - int(c[j])) % 7
                newm = np.zeros(7, dtype=np.float64)
                for a in range(7):
                    if dv == 0:
                        newm += H[a]
                    else:
                        newm += np.roll(H[a], (a * dv) % 7)
                gv = float(gain_from_masses(newm, delta, loss2, loss3))
                if gv > best_val:
                    best_val = gv
                    best_v = av
            if best_v is not None:
                c[j] = best_v
                s = (z @ c) % 7
                m = np.bincount(s, weights=p, minlength=7)
                G = float(gain_from_masses(m, delta, loss2, loss3))
                improved = True
        if not improved:
            break
    return dict(G=float(G), c=[int(x) for x in c], masses=[float(x) for x in m],
                sweeps=sweep + 1)


def solve_coord_functionals(z, DB, piv):
    """Return C (d x nB) with C[:,j] the pivot-basis vector of coordinate y_j."""
    N, d = z.shape
    # find d independent rows
    _, rowp = O.rref_gf7(z.T)
    Zsub = z[rowp] % 7
    inv = gf7_inverse(Zsub)
    Y = (DB[rowp].astype(np.int64) % 7)  # d x nB
    # Zsub @ C = Y  => C = inv @ Y
    return (inv @ Y) % 7


def main():
    t0 = time.time()
    out = dict(phase=96, member="c7-e-w3", step="03_rank1_analysis")
    # exact spectra values from step 01 (own exact Decimal coset tries)
    j01 = json.loads((OUT / "01_factors_records.json").read_text())
    Aex = {}
    for A, nm in ((12, "n12"), (21, "n21")):
        tab = j01["Aexact"][nm]
        R = {int(c): Decimal(tab[str(c)]["R_phi"]) for c in range(7)}
        R0 = R[0]
        Aex[A] = dict(R=R, R0=R0, delta=R0 - R[1],
                      loss2=R[2] - R0, loss3=R[3] - R0,
                      sizes={c: int(tab[str(c)]["size"]) for c in range(7)})
        print("A", A, "R0", str(R0)[:30], "delta", str(Aex[A]["delta"])[:20],
              "loss2", str(Aex[A]["loss2"])[:20], "loss3", str(Aex[A]["loss3"])[:20], flush=True)
    out["A_exact"] = {str(A): {k: (str(v) if isinstance(v, Decimal) else v)
                               for k, v in Aex[A].items() if k != "R"}
                      for A in Aex}
    out["A_spectrum_facts"] = {
        "n12": j01.get("Aexact", {}).get("n12", {}) and {
            "n_below": 2, "below_are_pm_t12": True,
            "R_c_t12": [j01["Aexact"]["n12"][str(c)]["R_phi"][:60] for c in range(7)],
            "spectrum_info": {k: v for k, v in j01.get("spectrum_info", {}).get("n12", {}).items() if k != "below_codes"}},
        "n21": {
            "n_below": 2, "below_are_pm_tstar": True,
            "R_c_tstar": [j01["Aexact"]["n21"][str(c)]["R_phi"][:60] for c in range(7)],
        },
    }

    # ---------- per-B data ----------
    Bdata = {}
    for nm in ALL_B:
        DB, wtB, _ = LB.build_D(nm, cache=True)
        N = len(DB)
        Rm, piv = O.rref_gf7(DB.astype(np.int64) % 7)
        d = len(piv)
        z = (DB[:, piv].astype(np.int64) % 7).astype(np.int8)
        # weights p_B = u^wt / Z (float high precision enough for search)
        u = LB.U1
        up = np.array([u ** k for k in range(int(wtB.max()) + 1)])
        w = up[wtB.astype(np.int64)]
        Z = float(w.sum())
        p = w / Z
        p0 = float(p[0])  # D rows sorted lex; zero row first; use explicit zero check
        zero_mask = np.all(DB == 0, axis=1)
        assert int(zero_mask.sum()) == 1
        p0 = float(p[zero_mask][0])
        # coordinate pnz
        pnz = []
        for j in range(DB.shape[1]):
            pnz.append(float(p[DB[:, j] != 0].sum()))
        bestj = int(np.argmax(pnz))
        Bdata[nm] = dict(D=DB, wt=wtB, z=z, p=p, d=d, piv=[int(x) for x in piv],
                         N=int(N), Z=Z, p0=p0, pnz=pnz, bestj=bestj)
        print("B", nm, "N", N, "d", d, "p0", f"{p0:.15g}", "bestj", bestj,
              "pnz", f"{pnz[bestj]:.15g}", flush=True)

    results = {}
    for (A, Bnm, is_rec) in PAIRS:
        ae = Aex[A]
        delta = float(ae["delta"]); loss2 = float(ae["loss2"]); loss3 = float(ae["loss3"])
        Bd = Bdata[Bnm]
        z, p, d, DB = Bd["z"], Bd["p"], Bd["d"], Bd["D"]
        base_add = None
        # coordinate metrics
        pnz = np.asarray(Bd["pnz"])
        gain_coord = delta * pnz
        bestj = int(np.argmax(gain_coord))
        Gcur = float(gain_coord[bestj])
        jrec = REC_J.get((A, Bnm))
        rec_coord_gain = float(gain_coord[jrec]) if jrec is not None else None
        key = f"A{A}_B{Bnm}"
        res = dict(A=int(A), B=Bnm, is_record_pair=bool(is_rec),
                   delta=delta, loss2=loss2, loss3=loss3,
                   d_eff=int(d), N=int(Bd["N"]), Z_float=Bd["Z"], p_zero=Bd["p0"],
                   bound_rank1_G=delta * (1.0 - Bd["p0"]),
                   best_coordinate_j=bestj, best_coordinate_pnz=float(pnz[bestj]),
                   best_coordinate_G=Gcur,
                   record_j=jrec, record_coordinate_G=rec_coord_gain,
                   coordinate_pnz=[float(x) for x in pnz])
        t1 = time.time()
        # exhaustive all functionals when d<=7
        if d <= 7:
            ex = exhaustive(z, p, delta, loss2, loss3, verbose=False)
            # exact Decimal verification of best functional
            DEx, wEx, _ = LB.build_D(Bnm, cache=True)
            pb = LB.mix_probabilities(DEx, wEx, prec=DEC)
            best_c = np.array(ex["best_c"], dtype=np.int64)
            s = (z.astype(np.int64) @ best_c) % 7
            masses_exact = [sum((pb["p"][i] for i in np.flatnonzero(s == r)), Decimal(0)) for r in range(7)]
            Gex = ae["delta"] * (masses_exact[1] + masses_exact[6]) \
                  - ae["loss2"] * (masses_exact[2] + masses_exact[5]) \
                  - ae["loss3"] * (masses_exact[3] + masses_exact[4])
            ex["best_G_exact"] = str(Gex)
            ex["exact_masses"] = [str(x) for x in masses_exact]
            # functional in original coords
            ell = np.zeros(DB.shape[1], dtype=np.int64)
            ell[np.array(Bd["piv"])] = best_c
            ex["best_ell_original"] = [int(x) for x in ell]
            # verify equivalence
            chk = (DB.astype(np.int64) @ ell) % 7
            ex["ell_matches_basis"] = bool(np.array_equal(chk.astype(np.int8), s))
            res["exhaustive"] = ex
            res["optimal_rank1_G"] = float(Gex)
            res["exhaustive_beats_best_coordinate"] = bool(float(Gex) > Gcur + 1e-15)
            res["exhaustive_beats_record_coordinate"] = bool(
                rec_coord_gain is not None and float(Gex) > rec_coord_gain + 1e-15)
            res["method"] = "exhaustive_all_7^d_functionals"
            print(key, "EXHAUSTIVE best G", f"{float(Gex):.15g}", "coord best", f"{Gcur:.15g}",
                  "c", ex["best_c"], "time", ex["sec"], flush=True)
        else:
            res["method"] = "heuristic_coordinate_ascent_plus_ternary_enum"
            res["optimal_rank1_G"] = None
        # ternary functionals
        tern = ternary_functionals(z, p, delta, loss2, loss3, verbose=False)
        res["ternary_functionals"] = tern
        # coordinate ascent starts
        Ccoords = solve_coord_functionals(z, DB, Bd["piv"])  # d x nB
        starts = []
        # start from a few of the best coordinate functionals
        order_j = np.argsort(-pnz)[: (8 if d <= 11 else 3)]
        for j in order_j:
            starts.append(Ccoords[:, int(j)])
        # add explicit best coordinate and record coordinate (if any)
        starts.append(Ccoords[:, bestj])
        if jrec is not None:
            starts.append(Ccoords[:, jrec])
        # add ternary best if exists
        if tern.get("done") and tern.get("best_ternary_c") is not None:
            starts.append(np.array(tern["best_ternary_c"], dtype=np.int64))
        rng = np.random.default_rng(9603 + 31 * A + len(Bnm) + hash(Bnm) % 100)
        n_rand = 8 if d <= 11 else (3 if d <= 14 else 2)
        for _ in range(n_rand):
            c = rng.integers(0, 7, size=d, dtype=np.int64)
            if not np.any(c):
                c[0] = 1
            starts.append(c)
        best_h = None
        n_imp = 0
        seen = set()
        for c0 in starts:
            ck = tuple(int(x) for x in c0)
            if ck in seen:
                continue
            seen.add(ck)
            h = coordinate_ascent(z, p, delta, loss2, loss3, c0)
            if best_h is None or h["G"] > best_h["G"]:
                best_h = h
            if h["G"] > Gcur + 1e-14:
                n_imp += 1
        ell = np.zeros(DB.shape[1], dtype=np.int64)
        ell[np.array(Bd["piv"])] = np.array(best_h["c"], dtype=np.int64)
        s = (z.astype(np.int64) @ np.array(best_h["c"], dtype=np.int64)) % 7
        assert np.array_equal((DB.astype(np.int64) @ ell) % 7, s)
        best_h["ell_original"] = [int(x) for x in ell]
        best_h["beats_best_coordinate"] = bool(best_h["G"] > Gcur + 1e-14)
        best_h["beats_record_coordinate"] = bool(
            rec_coord_gain is not None and best_h["G"] > rec_coord_gain + 1e-14)
        best_h["n_starts"] = len(seen)
        best_h["n_starts_improving_over_best_coord"] = n_imp
        best_h["sec"] = round(time.time() - t1, 2)
        res["heuristic_best"] = best_h
        res["heuristic_beats_best_coordinate"] = best_h["beats_best_coordinate"]
        res["heuristic_beats_record_coordinate"] = best_h["beats_record_coordinate"]
        if d > 7:
            res["additional_drop_bound_rank1_from_current"] = float(
                max(0.0, delta * (1.0 - Bd["p0"]) - (rec_coord_gain if rec_coord_gain is not None else Gcur)))
        print(key, "d", d, "Gcur(best coord)", f"{Gcur:.15g}", "Gheur", f"{best_h['G']:.15g}",
              "beats_coord", best_h["beats_best_coordinate"], "beats_record", best_h["beats_record_coordinate"],
              "tern", tern.get("n_ternary_nonzero"), "sec", best_h["sec"], flush=True)
        results[key] = res

    out["B"] = {nm: dict(size=v["N"], d_eff=v["d"], piv=v["piv"],
                         p0=v["p0"], bestj=v["bestj"],
                         best_pnz=float(v["pnz"][v["bestj"]]),
                         all_pnz=[float(x) for x in v["pnz"]]) for nm, v in Bdata.items()}
    out["pairs"] = results
    out["rows"] = [
        dict(A=r["A"], B=r["B"], d=r["d_eff"], method=r["method"],
             best_coord_G=r["best_coordinate_G"], record_G=r["record_coordinate_G"],
             optimal_rank1_G=r.get("optimal_rank1_G"),
             heuristic_G=(r.get("heuristic_best") or {}).get("G"),
             heuristic_beats_record=r.get("heuristic_beats_record_coordinate"),
             bound_rank1_G=r["bound_rank1_G"],
             ternary_best=(r.get("ternary_functionals") or {}).get("best_ternary_G"),
             ternary_done=(r.get("ternary_functionals") or {}).get("done"))
        for r in results.values()
    ]
    out["wall_seconds"] = round(time.time() - t0, 2)
    (OUT / "03_rank1_analysis.json").write_text(json.dumps(out, indent=1, default=str))
    print("saved 03_rank1_analysis.json wall", out["wall_seconds"], flush=True)


if __name__ == "__main__":
    main()
