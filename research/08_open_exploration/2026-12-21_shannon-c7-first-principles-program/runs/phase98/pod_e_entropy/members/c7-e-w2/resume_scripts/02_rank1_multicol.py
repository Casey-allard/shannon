#!/usr/bin/env python3
"""p98r-w2: independent rank-1 / multi-coset / multi-column checks.
* exhaustive rank1 functionals for atom sources n3,n6,n9,n12 (outer A=21,12)
* exact sparse 1- and 2-coordinate functional scans for n15,n18,n21
* dense coordinate-ascent ILS on n21
* Hmax (max hyperplane zero mass) exact for d_eff<=7, hill-climb for 15/18/21
* random / targeted rank>=2 U direct trials against full R_A spectra
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
P97 = HERE.parents[4] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1" / "scripts"
sys.path.insert(0, str(P97))
import lib96 as L

M = L.M; L94 = L.L
OUT = HERE.parent / "resume_outputs"
OUT.mkdir(parents=True, exist_ok=True)
P95OUT = L.P95_W1_OUT


def load_spec(n):
    if n in (3, 6):
        return np.asarray(M.spectrum_generic(M.FACTOR_KERNELS[n])["Rphi"], dtype=np.float64)
    if n == 18:
        return np.load(P95OUT / "spectrum18_Rphi.npy").astype(np.float64)
    return np.load(P95OUT / f"spectrum_n{n}_Rphi.npy").astype(np.float64)


def tab_of(A, RA):
    tA = L.TSTAR["n%d" % A]
    codes = [int(L94.encode_mod7(((c * tA) % 7)[None, :])[0]) for c in range(7)]
    return np.array([float(RA[c]) for c in codes]), tA


def exhaustive_rank1():
    res = {}
    for Bn in ("n3", "n6", "n9", "n12"):
        B = L.build_B(Bn)
        R_B = float(B["R_phi"])
        d = int(B["d_eff"])
        rec = dict(B=Bn, d=d, N_rows=int(len(B["D"])), by_A={})
        C = L.coordinate_restrictions(B)
        for A in (21, 12):
            RA = load_spec(A)
            tab, tA = tab_of(A, RA)
            wvec = (-(tab - tab[0])).astype(np.float64)
            F = np.real(L.fourier_objective_all(B, wvec))
            # F(a)=sum p w[a.z] = gain (since w=tab0-tab)
            F = F.copy()
            F[0] = -np.inf
            best_flat = int(np.argmax(F))
            best_gain = float(F[best_flat])
            best_a = L.code_to_vec(best_flat, d).tolist()
            # coordinate gains via lift (also direct eval check)
            coord_gains = []
            for j in range(B["n"]):
                a = L.lift_functional(C[j] % 7, B)
                R, _ = L.eval_rank1(B, tab, a)
                coord_gains.append(float(R_B + tab[0] - R))
            best_coord = float(max(coord_gains))
            # verify exhaustive best objective matches direct eval
            a_full = L.lift_functional(L.code_to_vec(best_flat, d), B)
            R_, _ = L.eval_rank1(B, tab, a_full)
            gain_direct = float(R_B + tab[0] - R_)
            rec["by_A"][str(A)] = dict(
                best_gain_exhaustive=best_gain, best_a_small=best_a,
                best_gain_direct=gain_direct,
                best_coordinate_gain=best_coord,
                best_coordinate_j=int(np.argmax(coord_gains)),
                exhaustive_beats_coordinate=bool(best_gain > best_coord + 1e-12),
                margin=float(best_gain - best_coord))
            print(f"exhaustive rank1 B={Bn} A={A}: d={d} best={best_gain:.12g} "
                  f"coord={best_coord:.12g} beats={best_gain > best_coord + 1e-12}", flush=True)
        res[Bn] = rec
    return res


def sparse_pairs():
    res = {}
    for Bn in (15, 18, 21):
        B = L.build_B(f"n{Bn}")
        R_B = float(B["R_phi"]); z = L.quantize_z(B).astype(np.int64); p = B["p"]
        nB = B["n"]
        rec = dict(B=Bn, n=nB, d=int(B["d_eff"]), by_A={})
        for A in (21, 12):
            RA = load_spec(A); tab, tA = tab_of(A, RA)
            g = (tab[0] - tab)  # gain per unit mass at coset value
            # coordinate values on D
            vals = [(z @ (L.coordinate_restrictions(B)[j] % 7)) % 7 for j in range(nB)]
            single = np.array([float(p @ g[v]) for v in vals])
            best_single_j = int(np.argmax(single)); best_single = float(single[best_single_j])
            best_pair = -1e9; best_desc = None
            # unordered coordinate pairs, both coefficients nonzero (single handled)
            for j in range(nB):
                vj = vals[j]
                for k in range(j + 1, nB):
                    vk = vals[k]
                    for a in range(1, 7):
                        av = (a * vj) % 7
                        for b in range(1, 7):
                            c = (av + b * vk) % 7
                            val = float(p @ g[c])
                            if val > best_pair:
                                best_pair = val
                                best_desc = dict(j=j, k=k, a=a, b=b)
            rec["by_A"][str(A)] = dict(
                best_single_gain=best_single, best_single_j=best_single_j,
                best_pair_gain=best_pair, best_pair=best_desc,
                pair_beats_single=bool(best_pair > best_single + 1e-12),
                margin=float(best_pair - best_single), single_all=single.round(12).tolist())
            print(f"sparse pairs B={Bn} A={A}: single={best_single:.12g} pair={best_pair:.12g} "
                  f"beats={best_pair > best_single + 1e-12}", flush=True)
        res[Bn] = rec
    return res


def dense_ils():
    """Dense rank1 coordinate ascent from many random starts on B=n21,n15,n18."""
    res = {}
    for Bn in (15, 18, 21):
        B = L.build_B(f"n{Bn}")
        rec = dict(B=Bn, by_A={})
        for A in (21, 12):
            RA = load_spec(A); tab, tA = tab_of(A, RA)
            wvec = (-(tab - tab[0])).astype(np.float64)
            srch = L.Rank1Search(B, wvec)
            out = srch.ils(nrandom=20, nperturb=2, n_ils=60, seed=98201 + A * 100 + Bn)
            gain = float(out["F"])
            rec["by_A"][str(A)] = dict(best_gain_ils=gain, a_full=out["a_full"])
            print(f"dense ILS B={Bn} A={A}: best gain={gain:.12g}", flush=True)
        res[Bn] = rec
    return res


def hmax_all():
    res = {}
    rng = np.random.default_rng(98250)
    for Bn in ("n3", "n6", "n9", "n12", "n15", "n18", "n21"):
        B = L.build_B(Bn); d = int(B["d_eff"])
        rec = dict(B=Bn, d=d)
        if d <= 7:
            wvec = np.zeros(7); wvec[0] = 1.0
            F = np.real(L.fourier_objective_all(B, wvec)).copy()
            F[0] = -np.inf
            i = int(np.argmax(F))
            rec.update(method="exhaustive_fft", hmax=float(F[i]),
                       argmax_vec=L.code_to_vec(i, d).tolist())
        else:
            z = L.quantize_z(B).astype(np.int64); p = B["p"]
            best = -1.0; bestw = None
            for st in range(120):
                if st == 0:
                    w = np.zeros(d, dtype=np.int64)
                    w[int(np.argmax((z == 0).astype(float).T @ p))] = 1
                elif st < 40:
                    w = np.zeros(d, dtype=np.int64)
                    supp = rng.choice(d, size=int(min(d, 2 + st % 4)), replace=False)
                    w[supp] = rng.integers(1, 7, size=len(supp))
                else:
                    w = rng.integers(0, 7, size=d)
                    if not w.any():
                        w[0] = 1
                c = (z @ w) % 7
                score = float(p[c == 0].sum())
                for _ in range(6):
                    imp = False
                    for j in range(d):
                        col = z[:, j]; old = int(w[j])
                        nz = int((w != 0).sum())
                        bs, bv, bc = score, old, c
                        for v in range(7):
                            if v == old or (v == 0 and nz == 1):
                                continue
                            cn = (c + (v - old) * col) % 7
                            sn = float(p[cn == 0].sum())
                            if sn > bs + 1e-16:
                                bs, bv, bc = sn, v, cn
                        if bv != old:
                            w[j] = bv; c = bc; score = bs; imp = True
                    if not imp:
                        break
                if score > best:
                    best = score; bestw = w.tolist()
            rec.update(method="hillclimb_120starts", hmax=float(best), argmax_vec=bestw)
        res[Bn] = rec
        print(f"Hmax B={Bn} d={d}: {rec['hmax']:.12f} ({rec['method']})", flush=True)
    return res


def rank2_trials():
    """Direct random/targeted rank>=2 U trials on atom sources against full RA."""
    res = {}
    rng = np.random.default_rng(98300)
    for Bn in ("n12", "n21"):
        B = L.build_B(Bn); D = B["D"].astype(np.int64) % 7; p = B["p"]
        nB = B["n"]
        rec = dict(B=Bn, by_A={})
        for A in (21, 12):
            RA = load_spec(A); tab, tA = tab_of(A, RA)
            RA0 = float(RA[0]); rA = int(M.FACTOR_KERNELS[A].shape[0])
            def gain_of(U):
                tgt = (-(D @ U.T)) % 7
                codes = L94.encode_mod7(tgt)
                return float(p @ (RA0 - RA[codes]))
            # coordinate baseline
            Ubest = np.zeros((rA, nB), dtype=np.int64)
            best_coord = -1e9
            for j in range(nB):
                U = np.zeros((rA, nB), dtype=np.int64)
                U[:, j] = (-tA) % 7
                gg = gain_of(U)
                if gg > best_coord:
                    best_coord = gg
            best = -1e9; kind = None
            # random full-rank maps (U entries uniform)
            for it in range(400):
                U = rng.integers(0, 7, size=(rA, nB), dtype=np.int64)
                g = gain_of(U)
                if g > best:
                    best = g; kind = "random_full"
            # targeted rank2: U = alpha (x) tA + beta (x) s, s random
            for it in range(400):
                alpha = rng.integers(0, 7, size=nB, dtype=np.int64)
                beta = rng.integers(0, 7, size=nB, dtype=np.int64)
                s = rng.integers(0, 7, size=rA, dtype=np.int64)
                U = (alpha[None, :] * tA[:, None] + beta[None, :] * s[:, None]) % 7
                g = gain_of(U)
                if g > best:
                    best = g; kind = "targeted_rank2"
            rec["by_A"][str(A)] = dict(best_coordinate_gain=float(best_coord),
                                       best_trial_gain=float(best), trial_kind=kind,
                                       beats_coordinate=bool(best > best_coord + 1e-12))
            print(f"rank2 trials B={Bn} A={A}: coord={best_coord:.8g} best={best:.8g} ({kind})", flush=True)
        res[Bn] = rec
    return res


def main():
    t0 = time.time()
    out = dict(exhaustive_rank1=exhaustive_rank1(),
               sparse_pairs=sparse_pairs(),
               dense_ils=dense_ils(),
               hmax=hmax_all(),
               rank2_trials=rank2_trials(),
               elapsed=None)
    out["elapsed"] = round(time.time() - t0, 2)
    (OUT / "02_rank1_multicol.json").write_text(json.dumps(out, indent=1))
    print("elapsed", out["elapsed"], "saved")


if __name__ == "__main__":
    main()
