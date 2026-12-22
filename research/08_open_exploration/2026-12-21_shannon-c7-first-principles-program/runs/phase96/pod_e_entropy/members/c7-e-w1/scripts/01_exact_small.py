#!/usr/bin/env python3
"""Phase96 c7-e-w1: exact exhaustive rank1 functional optimization for sources
B whose D_B row span has small rank d_eff (FFT over F7^d_eff).

For each A in {n21, n12} we tabulate the exact gain
  gain(a) = sum_y p_B(y) [ R_A(0) - R_A((a.y) t_A) ]
over ALL functionals a in F7^{d_eff}.  Also computes the pure good-coset mass
  M1(B) = max_a P(a.y in {+1,-1})
which upper-bounds the gain achievable by ANY rank>=2 or multi-column U
(because for A=n21 / n12 the only targets below baseline are +/-t_A).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"


def good_mass(Btab):
    """Exact M1(B)=max_a P(a.y in {+1,-1}) over all a via F7 Fourier transform."""
    d = Btab["d_eff"]
    z = L.quantize_z(Btab).astype(np.int64)
    N = 7 ** d
    p = Btab["p"]
    codes = np.zeros(len(z), dtype=np.int64)
    for i in range(d):
        codes += (z[:, i] % 7) * (7 ** i)
    h = np.zeros(N, dtype=np.float64)
    np.add.at(h, codes, p)
    H = np.fft.fftn(h.reshape((7,) * d)).ravel()
    # g(v)=1[v=+-1]; G(c)=sum_v g(v) exp(+2pi i c v/7)=2 cos(2pi c/7)
    G = np.array([2.0 * np.cos(2.0 * np.pi * c / 7.0) for c in range(7)])
    allc = np.arange(N, dtype=np.int64)
    dig = np.empty((N, d), dtype=np.int8)
    tmp = allc.copy()
    for i in range(d):
        dig[:, i] = (tmp % 7).astype(np.int8)
        tmp //= 7
    F = np.zeros(N, dtype=np.complex128)
    for c in range(7):
        cc = np.zeros(N, dtype=np.int64)
        for i in range(d):
            cc += ((c * dig[:, i]) % 7).astype(np.int64) * (7 ** i)
        F += G[c] * H[cc]
    F = F.real / 7.0
    F[0] = -1.0
    am = int(np.argmax(F))
    return dict(M1=float(F[am]), argmax_code=am,
                argmax_vec=L.code_to_vec(am, d).tolist(),
                argmax_full=L.lift_functional(L.code_to_vec(am, d), Btab).tolist())


def objective_exact(Btab, tab, d):
    """All-a exact gain F(a)=sum p (tab[0]-tab[(a.y)])."""
    wvec = -(tab - tab[0])  # good: +(tab[0]-tab[v]); F=gain
    # careful: fourier_objective_all computes sum p * wvec'[a.y]
    return L.fourier_objective_all(Btab, wvec)


def main():
    t0 = time.time()
    report = dict(A=L.coset_summary("n21"), A12=L.coset_summary("n12"),
                  results={}, elapsed_sec=None)
    print("A n21 summary:", {k: v for k, v in report["A"].items() if k != "below"},
          flush=True)
    print("A n12 summary:", {k: v for k, v in report["A12"].items() if k != "below"},
          flush=True)
    # --- small sources exhaustive ---
    for Bname, dmax in [("n3", 1), ("n6", 3), ("n9", 6), ("n12", 7), ("n15", 9)]:
        Btab = L.build_B(Bname, verbose=True)
        d = Btab["d_eff"]
        rec = dict(n=Btab["n"], size=len(Btab["D"]), d_eff=d,
                   Rphi_B=Btab["R_phi"])
        best_col, allcol = L.max_coordinate_pnz(Btab)
        rec["best_coord"] = best_col
        for Aname in ("n21", "n12"):
            tab = L.scalar_coset_table(Aname)
            t1 = time.time()
            F = objective_exact(Btab, tab, d)
            am = int(np.argmax(F))
            a_small = L.code_to_vec(am, d)
            a_full = L.lift_functional(a_small, Btab)
            Fmax = float(F[am])
            # verify by direct eval
            Rdir, cdir = L.eval_rank1(Btab, tab, a_full)
            Rform = float(Btab["R_phi"] + tab[0] - Fmax)
            # mass at each value for argmax
            mass = L.rank1_mass(Btab, a_full)
            rec[Aname] = dict(
                gain_max=Fmax, Rmin=Rform, Rmin_direct=float(Rdir),
                diff_form_direct=float(Rform - Rdir),
                argmax_small=a_small.tolist(), argmax_full=a_full.tolist(),
                argmax_code=am, mass=[float(x) for x in mass],
                tab=[float(x) for x in tab],
                sec=round(time.time() - t1, 2),
            )
            print(f"B={Bname} d={d} A={Aname}: gain_max={Fmax:.15g} "
                  f"Rmin={Rform:.15f} (B={Btab['R_phi']:.15f}) argmax={a_full} "
                  f"mass={np.round(mass,6).tolist()} diff={Rform-Rdir:+.2e} "
                  f"sec={rec[Aname]['sec']}", flush=True)
        # pure good-coset mass bound
        gm = good_mass(Btab)
        rec["good_mass"] = gm
        print(f"B={Bname}: M1={gm['M1']:.12f} at vec={gm['argmax_full']} "
              f"(best coord pnz={best_col['pnz']:.12f})", flush=True)
        report["results"][Bname] = rec
        (OUT / "01_exact_small.json").write_text(json.dumps(report, indent=1))
    report["elapsed_sec"] = round(time.time() - t0, 2)
    (OUT / "01_exact_small.json").write_text(json.dumps(report, indent=1))
    print("done sec", report["elapsed_sec"], flush=True)


if __name__ == "__main__":
    main()
