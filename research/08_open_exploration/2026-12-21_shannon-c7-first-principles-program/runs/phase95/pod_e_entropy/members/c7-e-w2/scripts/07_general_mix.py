#!/usr/bin/env python3
"""p95-w2: independent general F2 single-column scan over all (target A, source B)
pairs using our own spectra + fresh D_B coordinate statistics.

Construction (B-first): for codes A (rA x nA, coset target) and B (rB x nB,
source), K_new = [[U, K_A],[K_B, 0]] is (rA+rB) x (nB+nA) and
    D_new = {(y, x): y in D_B, x in A_A(-U y)}.
R_phi = R_B(0) + sum_y p_B(y) R_A(-U y).  A single column U[:,j] = -t_A maps
y -> y_j t_A, giving R = R_B + p0*R_A(0) + pnz*R_A(t_A).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib95 as L

OUT = HERE.parent / "outputs"
WORK = HERE.parent / "work"

K3 = np.array([[1, 2, 3]], dtype=np.int64)
# current records before this scan (from Phase94/95 brief + w1 04 scan)
CURRENT = {
    3: 0.152490662953650, 6: 0.29684740434135826, 9: 0.41896528721671098,
    12: 0.55908828028961521, 15: 0.68748495605098632, 18: 0.82014870366002817,
    21: 0.94689781016811920848, 24: 1.0993884731217695325,
    27: 1.23911399087673914426, 30: 1.36563321956745005411,
    33: 1.5059860904577344141, 36: 1.6343827662191206,
    39: 1.7670465138281628, 42: 1.8937956203362614,
    45: 2.0462862832899127, 48: 2.18578192322747821997,
    51: 2.31253102973556926260, 54: 2.4528839006258536,
    57: 2.58128057638722473636, 60: 2.71394432399626658283,
    63: 2.8406934305043576,
}


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7
    B = np.asarray(B, dtype=np.int64) % 7
    out = np.zeros((A.shape[0] + B.shape[0], A.shape[1] + B.shape[1]), dtype=np.int64)
    out[:A.shape[0], :A.shape[1]] = A
    out[A.shape[0]:, A.shape[1]:] = B
    return out


def rank_rows(D):
    """Row-space rank and pivot columns of D (M x n) over F7, fast numpy."""
    A = (np.asarray(D, dtype=np.int64) % 7).copy()
    M, n = A.shape
    r = 0
    piv = []
    for c in range(n):
        if r >= M:
            break
        idx = np.nonzero(A[r:, c])[0]
        if len(idx) == 0:
            continue
        pr = r + int(idx[0])
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = L.BASE.INV7[int(A[r, c])]
        if inv != 1:
            A[r] = (A[r] * inv) % 7
        rows = np.nonzero(A[r + 1:, c])[0] + r + 1
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(c)
        r += 1
    return r, piv


def product_D(A, B):
    DA, wA, _ = A
    DB, wB, _ = B
    nA, nB = DA.shape[1], DB.shape[1]
    D = np.empty((len(DA) * len(DB), nA + nB), dtype=np.int8)
    D[:, :nA] = np.repeat(DA, len(DB), axis=0)
    D[:, nA:] = np.tile(DB, (len(DA), 1))
    wt = (np.repeat(wA.astype(np.int32), len(DB)) +
          np.tile(wB.astype(np.int32), len(DA))).astype(np.int16)
    return D, wt


def build_all_D():
    D = {}
    D[3] = L.build_D(K3)
    for nm in (6, 9, 12, 15, 18, 21):
        D[nm] = L.baseline_D(str(nm))
    D[24] = (*product_D(D[21], D[3]), None)
    D[27] = (*product_D(D[18], D[9]), None)
    # n30new explicit D (Phase94 F2 record) rebuilt from our validated construction
    tstar = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
    U = np.zeros((7, 9), dtype=np.int64); U[:, 5] = (-tstar) % 7
    D9, wt9, _ = D[9]
    tgt = (-(D9.astype(np.int64) @ U.T)) % 7
    codes = [int(sum(int(v) * (7 ** i) for i, v in enumerate(row))) for row in tgt]
    eng = L.CosetEngine(L.K21)
    uniq = {}
    for i, c in enumerate(codes):
        uniq.setdefault(c, []).append(i)
    parts, wts = [], []
    for c, ys in uniq.items():
        tv = L.decode_mod7(np.array([c]), 7)[0]
        rows, wtX = eng.coset(tv)
        for yi in ys:
            blk = np.empty((len(rows), 30), dtype=np.int8)
            blk[:, :9] = D9[yi]
            blk[:, 9:] = rows
            parts.append(blk)
            wts.append(wtX.astype(np.int32) + int(wt9[yi]))
    D[30] = (np.concatenate(parts), np.concatenate(wts).astype(np.int16), None)
    return D


def coord_stats(D, wt):
    w = L.U1 ** wt.astype(np.float64)
    Z = float(w.sum())
    n = D.shape[1]
    out = []
    for j in range(n):
        yj = D[:, j]
        out.append(dict(j=j, pnz=float(w[yj != 0].sum() / Z),
                        p0=float(w[yj == 0].sum() / Z),
                        pp=float(w[yj == 1].sum() / Z),
                        pm=float(w[yj == -1].sum() / Z),
                        n0=int((yj == 0).sum()), np=int((yj == 1).sum()),
                        nm=int((yj == -1).sum())))
    return out


def fft_hmax(D, wt, d):
    """Exact max hyperplane mass over all nonzero functionals, when 7^d fits.

    Uses Hmax = max_{phi!=0} (1/7)(1 + sum_{c=1}^6 phat(c phi)), where
    phat = FFT of the mass distribution on F7^d (coordinates = independent
    coordinate columns of D).  If d is not the rank of D, caller handles.
    """
    w = L.U1 ** wt.astype(np.float64)
    p = w / w.sum()
    # choose pivot coordinate columns of D (rows as vectors) so projection injective
    Dm = (D.astype(np.int64)) % 7
    rr, piv = rank_rows(Dm)
    cols = list(piv[:d])
    z = Dm[:, cols]
    N = 7 ** d
    P = np.zeros(N, dtype=np.complex128)
    codes = np.zeros(len(D), dtype=np.int64)
    for i in range(d):
        codes += z[:, i] * (7 ** i)
    np.add.at(P, codes, p)
    F = np.fft.fftn(P.reshape((7,) * d)).ravel()
    # digits of every phi
    allc = np.arange(N, dtype=np.int64)
    dig = np.empty((N, d), dtype=np.int8)
    k = allc.copy()
    for i in range(d):
        dig[:, i] = (k % 7).astype(np.int8); k //= 7
    tot = np.zeros(N, dtype=np.complex128)
    for c in range(1, 7):
        cc = np.zeros(N, dtype=np.int64)
        for i in range(d):
            cc += ((c * dig[:, i]) % 7).astype(np.int64) * (7 ** i)
        tot += F[cc]
    M = (1.0 + tot.real) / 7.0
    M[0] = 0.0
    return float(M.max()), int(M.argmax())


def main():
    t0 = time.time()
    # ---- n3 full coset spectrum ----
    if not (WORK / "spec_3.npz").exists():
        res3 = L.coset_spectrum(K3, verbose=True)
        np.savez_compressed(WORK / "spec_3.npz", Rphi=res3["Rphi"], R2=res3["R2"],
                            RJ=res3["RJ"], Rfull=res3["Rfull"], Ea=res3["Ea"],
                            sizes=res3["sizes"])
        print("n3 spectrum Rphi:", res3["Rphi"].tolist(), "sizes:", res3["sizes"].tolist(), flush=True)
    R = {nm: np.load(WORK / f"spec_{nm}.npz")["Rphi"].astype(np.float64)
         for nm in (3, 6, 9, 12, 15, 18, 21)}
    sizes = {nm: np.load(WORK / f"spec_{nm}.npz")["sizes"].astype(np.int64)
             for nm in (3, 6, 9, 12, 15, 18, 21)}

    # target A data: lowest coset(s) below baseline
    Ainfo = {}
    for nm in (3, 12, 21):
        Rv = R[nm]; r = int(round(np.log(len(Rv)) / np.log(7)))
        R0 = float(Rv[0]); order = np.argsort(Rv)
        cmin = int(order[0]); vmin = L.decode_mod7(np.array([cmin]), r)[0]
        below = np.nonzero(Rv < R0 - 1e-9)[0]
        Ainfo[nm] = dict(r=r, R0=R0, min=float(Rv[cmin]), code=cmin,
                         vec=vmin.tolist(), n_below=int(len(below)),
                         below_codes=[int(x) for x in below],
                         tvals=[float(Rv[int(x)]) for x in below],
                         sizes_t=[int(sizes[nm][int(x)]) for x in below],
                         size0=int(sizes[nm][0]))
        print(f"A=n{nm}: R0={R0:.15f} min={Rv[cmin]:.15f} code={cmin} vec={vmin.tolist()} "
              f"n_below={len(below)} codes={below.tolist()} sizes0={Ainfo[nm]['size0']} "
              f"sizes_t={Ainfo[nm]['sizes_t']}", flush=True)

    Ds = build_all_D()
    Bin = {}
    for nm, (D, wt, _) in Ds.items():
        cs = coord_stats(D, wt)
        d_eff, piv = rank_rows(D)
        Bin[nm] = dict(D=D, wt=wt, coord=cs, size=int(len(D)), d_eff=int(d_eff),
                       best_pnz=float(max(c["pnz"] for c in cs)),
                       argbest=int(max(range(len(cs)), key=lambda j: cs[j]["pnz"])))
        print(f"B=n{nm}: size={len(D)} d_eff={d_eff} best_pnz={Bin[nm]['best_pnz']:.15f} "
              f"argbest={Bin[nm]['argbest']}", flush=True)

    # ---- all A-B single-column predictions ----
    preds = []
    best_by_len = {}
    for Anm in (21, 12, 3):
        Ai = Ainfo[Anm]
        if Ai["n_below"] == 0:
            continue
        # only use the global minimum coset as the target (both +- if pair)
        tA = np.array(Ai["vec"], dtype=np.int64)
        code_t = Ai["code"]
        R_t = float(R[Anm][code_t])
        delta = Ai["R0"] - R_t
        for Bnm, Bi in Bin.items():
            nout = Anm + Bnm
            R_B0 = float(CURRENT[Bnm])
            rows = []
            negcode = int(sum(int(v) * (7 ** i) for i, v in enumerate((-tA) % 7)))
            for c in Bi["coord"]:
                j = c["j"]
                # targets: y_j=0 -> 0; +1 -> -U y = tA; -1 -> -tA
                Rcand = R_B0 + c["p0"] * Ai["R0"] + c["pp"] * R[Anm][code_t] + c["pm"] * R[Anm][negcode]
                rows.append(dict(j=j, R=float(Rcand), pnz=c["pnz"],
                                 Dsize=int(c["n0"] * Ai["size0"] + c["np"] * Ai["sizes_t"][0]
                                           + c["nm"] * Ai["sizes_t"][0])))
            best = min(rows, key=lambda r: r["R"])
            cur = CURRENT.get(nout)
            rec = dict(A=int(Anm), B=int(Bnm), n=nout, best=best,
                       R=best["R"], current=cur,
                       gain=float(R_B0 + Ai["R0"] - best["R"]),
                       baseline=float(R_B0 + Ai["R0"]),
                       improves=bool(cur is not None and best["R"] < cur - 1e-12),
                       gap=float(best["R"] - cur) if cur is not None else None,
                       all_columns=[dict(j=r["j"], R=r["R"]) for r in rows])
            preds.append(rec)
            if rec["improves"] and (str(nout) not in best_by_len or best["R"] < best_by_len[str(nout)]["R"]):
                best_by_len[str(nout)] = rec
            if cur is not None:
                print(f"A=n{Anm} B=n{Bnm} n={nout}: best j={best['j']} R={best['R']:.15f} "
                      f"gain={rec['gain']:.9f} cur={cur:.12f} improves={rec['improves']} "
                      f"gap={rec['gap']:+.3e} D={best['Dsize']}", flush=True)

    # ---- Hmax / rank>=2 bound per source B (exact when feasible) ----
    for Bnm, Bi in Bin.items():
        d = Bi["d_eff"]
        R_B0 = float(CURRENT[Bnm])
        H = None
        method = None
        if d <= 6:
            # enumerate all nonzero functionals on z coords (pivot columns)
            Dm = Ds[Bnm][0].astype(np.int64) % 7
            rr, piv = rank_rows(Dm)
            z = Dm[:, list(piv[:d])]
            w = L.U1 ** Ds[Bnm][1].astype(np.float64)
            p = w / w.sum()
            N = 7 ** d
            codes = np.zeros(len(z), dtype=np.int64)
            for i in range(d):
                codes += z[:, i] * (7 ** i)
            hm = np.zeros(N)
            ell = np.arange(N, dtype=np.int64)
            digs = np.empty((N, d), dtype=np.int64); kk = ell.copy()
            for i in range(d):
                digs[:, i] = kk % 7; kk //= 7
            V = (digs @ z.T) % 7
            hm = np.where(V == 0, p[None, :], 0).sum(axis=1); hm[0] = 0
            H = float(hm.max()); method = f"exhaustive_d{d}"
        elif d <= 8:
            H, argm = fft_hmax(Ds[Bnm][0], Ds[Bnm][1], d)
            method = f"fft_exact_d{d}"
        Bi["Hmax"] = H; Bi["Hmax_method"] = method
        print(f"B=n{Bnm} d_eff={d}: Hmax={H} method={method}", flush=True)

    out = dict(Ainfo=Ainfo,
               Binfo={str(k): {kk: vv for kk, vv in v.items() if kk not in ("D", "wt")}
                      for k, v in Bin.items()},
               predictions=preds, best_by_length=best_by_len,
               current=CURRENT, sec=time.time() - t0)
    (OUT / "07_general_mix.json").write_text(json.dumps(out, indent=1))
    print("saved outputs/07_general_mix.json sec", round(time.time() - t0, 1), flush=True)
    print("best_by_length keys", list(best_by_len.keys()), flush=True)
    for k, v in best_by_len.items():
        print(" NEW?", k, v["A"], v["B"], v["best"]["j"], v["R"], "cur", v["current"], "D", v["best"]["Dsize"], flush=True)


if __name__ == "__main__":
    main()
