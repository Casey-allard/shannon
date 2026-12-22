#!/usr/bin/env python3
"""p95-w2: heuristic max hyperplane mass Hmax for larger sources B and
rank>=2 multi-column exclusion assessment.

For a source distribution p on D_B (rank d = dim span D_B), any map
W: span(D_B) -> F7^{rA} with rank>=2 has image not inside span(t_A)
(1-dim); L = W^{-1}(span t_A) is at most a hyperplane, so its mass
mL <= Hmax_B.  Outside L all targets are bad: R_A(t)-R_A(0) >= loss_A.
Inside L at most all mass can gain delta_A.  Therefore
    improvement <= delta_A*Hmax_B - loss_A*(1-Hmax_B).
If RHS < 0 no rank>=2 map can even beat the baseline (hence no record).

We compute Hmax exactly for d<=8 (in 07) and here by multi-start coordinate
ascent for d>=9 (lower bounds; if even these stay below the threshold the
evidence is strong, though not a proof for d>=9).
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
INV7 = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7; B = np.asarray(B, dtype=np.int64) % 7
    out = np.zeros((A.shape[0] + B.shape[0], A.shape[1] + B.shape[1]), dtype=np.int64)
    out[:A.shape[0], :A.shape[1]] = A; out[A.shape[0]:, A.shape[1]:] = B
    return out


def rank_rows(D):
    A = (np.asarray(D, dtype=np.int64) % 7).copy()
    M, n = A.shape; r = 0; piv = []
    for c in range(n):
        if r >= M: break
        idx = np.nonzero(A[r:, c])[0]
        if len(idx) == 0: continue
        pr = r + int(idx[0])
        if pr != r: A[[r, pr]] = A[[pr, r]]
        inv = L.BASE.INV7[int(A[r, c])]
        if inv != 1: A[r] = (A[r] * inv) % 7
        rows = np.nonzero(A[r + 1:, c])[0] + r + 1
        if len(rows): A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(c); r += 1
    return r, piv


def product_D(DA, wA, DB, wB):
    nA, nB = DA.shape[1], DB.shape[1]
    D = np.empty((len(DA) * len(DB), nA + nB), dtype=np.int8)
    D[:, :nA] = np.repeat(DA, len(DB), axis=0); D[:, nA:] = np.tile(DB, (len(DA), 1))
    wt = (np.repeat(wA.astype(np.int32), len(DB)) + np.tile(wB.astype(np.int32), len(DA))).astype(np.int16)
    return D, wt


def build_DB(name):
    if name == 3: return L.build_D(K3)[:2]
    if name in (9, 12, 15, 18, 21): return L.baseline_D(str(name))[:2]
    if name == 24:
        D21, w21 = L.baseline_D("21")[:2]; D3, w3 = L.build_D(K3)[:2]
        return product_D(D21, w21, D3, w3)
    if name == 27:
        D18, w18 = L.baseline_D("18")[:2]; D9, w9 = L.baseline_D("9")[:2]
        return product_D(D18, w18, D9, w9)
    if name == 30:
        # reuse D30new from 08-like build via cosets
        tstar = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
        U = np.zeros((7, 9), dtype=np.int64); U[:, 5] = (-tstar) % 7
        D9, wt9 = L.baseline_D("9")[:2]
        eng = L.CosetEngine(L.K21)
        parts, wts = [], []
        for i in range(len(D9)):
            tv = (-(U @ D9[i].astype(np.int64))) % 7
            rows, wtX = eng.coset(tv)
            blk = np.empty((len(rows), 30), dtype=np.int8)
            blk[:, :9] = D9[i]; blk[:, 9:] = rows
            parts.append(blk); wts.append(wtX.astype(np.int32) + int(wt9[i]))
        return np.concatenate(parts), np.concatenate(wts).astype(np.int16)
    raise KeyError(name)


def maximize_h(D, wt, nstarts=16, seed=9509, verbose=False):
    zraw = D.astype(np.int64) % 7
    d, piv = rank_rows(zraw)
    z = zraw[:, piv]                                 # N x d, full span F7^d
    p = L.U1 ** wt.astype(np.float64)
    p = p / p.sum()
    N = len(p)
    rng = np.random.default_rng(seed)
    best_m = -1.0; best_c = None
    iters_total = 0
    for st in range(nstarts):
        if st == 0:
            # coordinate-like start: try standard basis vectors
            c = np.zeros(d, dtype=np.int64); c[int(rng.integers(0, d))] = 1
        else:
            c = rng.integers(0, 7, size=d, dtype=np.int64)
            if not c.any():
                c[0] = 1
        s = (z @ c) % 7
        m = float(p[s == 0].sum())
        for it in range(60):
            zmask = z != 0
            invz = np.zeros_like(z); invz[zmask] = INV7[z[zmask]]
            V = (c[None, :] - s[:, None] * invz) % 7
            wmat = np.where(zmask, p[:, None], 0.0)
            flat = (np.arange(d, dtype=np.int64)[None, :] * 7 + V).ravel()
            W = np.bincount(flat, weights=wmat.ravel(), minlength=7 * d).reshape(d, 7)
            base0 = np.where((~zmask) & (s[:, None] == 0), p[:, None], 0.0).sum(axis=0)
            newM = base0[:, None] + W
            # forbid the zero functional (trivial max mass 1)
            if int((c != 0).sum()) == 1:
                jonly = int(np.nonzero(c)[0][0])
                newM[jonly, 0] = -1.0
            jm, vm = np.unravel_index(int(np.argmax(newM)), newM.shape)
            val = float(newM[jm, vm])
            if val > m + 1e-15:
                c[jm] = vm
                s = (z @ c) % 7
                m = val; iters_total += 1
            else:
                break
        if m > best_m:
            best_m = m; best_c = c.copy()
        if verbose:
            print(f"   start {st}: m={m:.9f} best={best_m:.9f}", flush=True)
    return dict(Hmax_heuristic=float(best_m), c=best_c.tolist(), d=int(d),
                n=int(N), starts=int(nstarts), iters=int(iters_total))


def main():
    t0 = time.time()
    o2 = json.loads((OUT / "02_optimize_n30.json").read_text())
    o7 = json.loads((OUT / "07_general_mix.json").read_text())
    # thresholds from exact A spectra
    def A_params(nm):
        R = np.load(WORK / f"spec_{nm}.npz")["Rphi"].astype(np.float64)
        R0 = float(R[0])
        cmin = int(np.argmin(R))
        delta = R0 - float(R[cmin])
        # loss: min over targets not equal to 0 or +-t* (in the pair) above R0
        # approximate by min R strictly above R0+tol among targets excluding the pair
        # For n12,n21 only the two minimum codes are below baseline.
        above = R[R > R0 + 1e-9]
        loss = float(above.min() - R0)
        return R0, delta, loss, float(R[cmin])
    params = {nm: A_params(nm) for nm in (12, 21)}
    print("A params (R0,delta,loss):", {k: (round(v[0], 15), round(v[1], 9), round(v[2], 12)) for k, v in params.items()}, flush=True)
    out = dict(A_params={str(k): v for k, v in params.items()},
               exact_Hmax_from07={k: v.get("Hmax") for k, v in o7["Binfo"].items()},
               heuristic={}, exclusion={})
    # exact H for small B already in 07 (Binfo keys are strings '3','6','9','12','15',...)
    Bin = o7["Binfo"]
    for nm in ("3", "6", "9", "12"):
        out["heuristic"][nm] = dict(Hmax_heuristic=Bin[nm].get("Hmax"), method="exact07")
    for nm in (15, 18, 21, 24, 27, 30):
        t1 = time.time()
        D, wt = build_DB(nm)
        N = len(D)
        ns = 24 if N < 5000 else (16 if N < 50000 else 8)
        h = maximize_h(D, wt, nstarts=ns, seed=9509 + nm)
        h["sec"] = round(time.time() - t1, 1)
        out["heuristic"][str(nm)] = h
        print(f"B=n{nm}: d={h['d']} N={N} Hmax_heur={h['Hmax_heuristic']:.12f} sec {h['sec']}", flush=True)
    # exclusion bounds for every (A,B) pairing of interest
    Hcrit = {}
    for anm, (R0, delta, loss, _) in params.items():
        Hcrit[anm] = loss / (delta + loss) if (delta + loss) > 0 else float('inf')
    out["Hcrit_rank2"] = {str(k): v for k, v in Hcrit.items()}
    print("Hcrit for rank>=2 to possibly beat baseline:", out["Hcrit_rank2"], flush=True)
    for anm, (R0, delta, loss, _) in params.items():
        for bnm in ("3", "6", "9", "12", "15", "18", "21", "24", "27", "30"):
            H = out["heuristic"].get(bnm, {}).get("Hmax_heuristic")
            if H is None:
                H = Bin.get(bnm, {}).get("Hmax")
            if H is None:
                continue
            bound = delta * H - loss * (1 - H)
            out["exclusion"][f"{anm}x{bnm}"] = dict(Hmax=float(H), bound=float(bound),
                                                     excluded=bool(bound < 0))
            if bnm in ("15", "18", "21", "24", "27", "30") or anm == 12:
                print(f" A={anm} B={bnm}: H={H:.9f} bound={bound:+.6e} excluded={bound<0}", flush=True)
    out["sec"] = time.time() - t0
    (OUT / "09_hmax_multi.json").write_text(json.dumps(out, indent=1))
    print("saved outputs/09_hmax_multi.json sec", round(out["sec"], 1), flush=True)


if __name__ == "__main__":
    main()
