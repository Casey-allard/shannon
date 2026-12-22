#!/usr/bin/env python3
"""p95-w2: exhaustive rank-1 + rigorous rank>=2 bound + SA for n30 F2 mixing.

Objective (B-first y-then-x): R(U) = R9 + sum_{y in D9} p9(y) R21(-U y).
Writing z = free coords of y (bijection D9 <-> Z subset F7^6), the effective
target map is W in F7^{7x6}, target = W z (the sign is irrelevant because
R21 is even).  Every U in F7^{7x9} induces W = U*M6; conversely every W lifts
to some U, so optimizing over W equals optimizing over all U.
"""
from __future__ import annotations
import json, sys, time, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib95 as L

OUT = HERE.parent / "outputs"
WORK = HERE.parent / "work"
FREE = [1, 3, 5, 6, 7, 8]


def enc_rows(V):
    """V (m, r) int -> base-7 key."""
    V = np.asarray(V, dtype=np.int64) % 7
    key = np.zeros(V.shape[0], dtype=np.int64)
    p = 1
    for i in range(V.shape[1]):
        key += V[:, i] * p
        p *= 7
    return key


class Obj21:
    def __init__(self):
        z = np.load(WORK / "spec_21.npz")
        self.R = z["Rphi"].astype(np.float64)
        self.sizes = z["sizes"]
        self.r = 7
        D9, wt9, _ = L.baseline_D("9")
        self.D9, self.wt9 = D9, wt9
        self.z = (D9[:, FREE].astype(np.int64)) % 7       # 47 x 6
        self.zsigned = D9[:, FREE].astype(np.int64)       # 47 x 6 in -1,0,1
        u = L.U1
        pw = u ** wt9.astype(np.float64)
        self.Z9 = float(pw.sum())
        self.p = pw / self.Z9
        z9 = np.load(WORK / "spec_9.npz")
        self.R9 = float(z9["Rphi"][0])
        self.R0 = float(self.R[0])
        # target line multiples of t*
        tstar = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
        self.tstar = tstar
        self.Rline = np.zeros(7)
        self.linevecs = np.zeros((7, 7), dtype=np.int64)
        for m in range(7):
            v = (m * tstar) % 7
            self.linevecs[m] = v
            code = int(enc_rows(v[None, :])[0])
            self.Rline[m] = self.R[code]
        self.negt = None
        # full evenness check
        nk = L.BASE.neg_key(np.arange(7 ** 7, dtype=np.int64), 7)
        self.even_maxdiff = float(np.abs(self.R - self.R[nk]).max())
        # distinct R values / low structure
        above = self.R[self.R > self.R[0] + 1e-9]
        self.next_above_base = float(above.min()) if len(above) else float("inf")
        self.gain = float(self.R[0] - self.Rline[1])
        self.loss_min = float(self.next_above_base - self.R[0])

    def objective(self, W):
        """W (7x6) target map; returns R9 + weighted R21."""
        tgt = (self.z @ np.asarray(W, dtype=np.int64).T) % 7   # 47 x 7
        codes = enc_rows(tgt)
        return float(self.R9 + self.p @ self.R[codes]), codes



def main():
    t0 = time.time()
    O = Obj21()
    print("R21 evenness max|R(t)-R(-t)| =", O.even_maxdiff, flush=True)
    print("R9", O.R9, "R21(0)", O.R0, "Z9", O.Z9, "p sum", float(O.p.sum()), flush=True)
    print("Rline[m]=R21(m t*):", [float(x) for x in O.Rline], flush=True)
    print("gain R(0)-R(t*) =", O.gain, "next_above_base", O.next_above_base,
          "loss_min", O.loss_min, flush=True)
    # coordinate single-column objectives
    coord_res = []
    for j in range(6):
        W = np.zeros((7, 6), dtype=np.int64)
        W[:, j] = O.tstar
        val, _ = O.objective(W)
        mass = float(O.p[O.zsigned[:, j] != 0].sum())
        coord_res.append(dict(free_index=FREE[j], objective=val, mass_nonzero=mass,
                              delta=val - (O.R9 + O.R0)))
        print(f" coord z_{FREE[j]}: obj {val:.15f} mass_nonzero {mass:.12f} delta {val-(O.R9+O.R0):.3e}", flush=True)
    best_coord = min(coord_res, key=lambda d: d["objective"])

    # ---- exhaustive over all linear functionals ell in F7^6 and c in 1..6 ----
    print("exhaustive rank-1 (all 117648 functionals x 6 image scalars)...", flush=True)
    nfun = 7 ** 6 - 1
    ells = np.arange(1, 7 ** 6, dtype=np.int64)
    digs = np.empty((len(ells), 6), dtype=np.int64)
    k = ells.copy()
    for i in range(6):
        digs[:, i] = k % 7
        k //= 7
    ZmT = O.z.T.copy()                  # 6 x 47
    best = dict(obj=1e9)
    best_per_c = [dict(obj=1e9) for _ in range(7)]
    n_below_baseline = 0
    n_better_than_record = 0
    baseline = O.R9 + O.R0
    rec_float = L.R30_NEW
    objs_all = []
    hmass = np.empty(nfun, dtype=np.float64)
    chunk = 8000
    for s in range(0, len(ells), chunk):
        e = min(len(ells), s + chunk)
        V = (digs[s:e] @ ZmT) % 7        # (c,47)
        # hyperplane mass: V==0
        h = np.where(V == 0, O.p[None, :], 0.0).sum(axis=1)
        hmass[s:e] = h
        for c in range(1, 7):
            idx = (c * V) % 7
            obj = O.R9 + (O.Rline[idx] @ O.p)
            objs_all.append(obj.copy())
            j = int(np.argmin(obj))
            o = float(obj[j])
            if o < best_per_c[c]["obj"]:
                best_per_c[c] = dict(obj=o, ell=[int(x) for x in digs[s + j]],
                                     c=c, delta=o - baseline)
            if o < best["obj"]:
                best = dict(obj=o, ell=[int(x) for x in digs[s + j]],
                            c=c, delta=o - baseline)
        n_below_baseline += int((obj < baseline - 1e-12).sum())
        n_better_than_record += int((obj < rec_float - 1e-12).sum())
    print("exhaustive rank1 done sec", round(time.time() - t0, 1), flush=True)
    objs_all = np.concatenate(objs_all)
    second_rank1 = float(objs_all[objs_all > best["obj"] + 1e-9].min())
    n_rank1_within_1e12_best = int((objs_all <= best["obj"] + 1e-12).sum())
    n_rank1_unique_within_1e12_best = n_rank1_within_1e12_best // 6
    print("best rank1:", best, "second distinct rank1 obj", second_rank1,
          "n_pairs within 1e-12 best", n_rank1_within_1e12_best,
          "unique W approx", n_rank1_unique_within_1e12_best, flush=True)
    print("best per c:", [(c, best_per_c[c]["obj"], best_per_c[c]["delta"]) for c in range(1, 7)], flush=True)
    print("count (ell,c) below baseline:", n_below_baseline, "below phase94 record:", n_better_than_record, flush=True)
    # hyperplane max mass
    jmax = int(np.argmax(hmass))
    Hmax = float(hmass[jmax])
    ellmax = digs[jmax].tolist()
    bound_impr = O.gain * Hmax - O.loss_min * (1.0 - Hmax)
    print(f"max linear hyperplane mass Hmax={Hmax:.15f} at ell={ellmax}", flush=True)
    print(f"rank>=2 bound: gain*Hmax - loss_min*(1-Hmax) = {bound_impr:.6e} "
          f"(gain={O.gain:.6e}, loss_min={O.loss_min:.6e})", flush=True)
    # top-10 hyperplanes
    top = np.argsort(hmass)[-10:][::-1]
    topH = [(float(hmass[i]), digs[i].tolist()) for i in top]

    # ---- local/SA search over general W in F7^{7x6} as an independent check ----
    print("general-W local/SA search (fresh seed 950211)...", flush=True)
    rng = np.random.default_rng(950211)
    def obj_W(W):
        tgt = (O.z @ W.T) % 7
        return float(O.R9 + O.p @ O.R[enc_rows(tgt)])
    sa_runs = []
    # seed 0: best single-column W; other seeds: random rank-1 W in the span(t*) line
    Wbest = np.zeros((7, 6), dtype=np.int64)
    Wbest[:, 2] = O.tstar
    for run in range(10):
        if run == 0:
            W = Wbest.copy()
        elif run < 6:
            W = np.zeros((7, 6), dtype=np.int64)
            W[:, int(rng.integers(0, 6))] = (int(rng.integers(1, 7)) * O.tstar) % 7
        else:
            W = rng.integers(0, 7, size=(7, 6), dtype=np.int64)
        cur = obj_W(W)
        bestrun = cur
        for it in range(3000):
            T = 2e-5 * (1 - it / 3000.0) + 1e-9
            # mostly single-entry moves; occasionally replace a whole column
            if rng.random() < 0.05:
                j = int(rng.integers(0, 6)); col = rng.integers(0, 7, size=7, dtype=np.int64)
                Wold = W[:, j].copy(); W[:, j] = col
                val = obj_W(W)
                if val <= cur or rng.random() < math.exp((cur - val) / T):
                    cur = val; bestrun = min(bestrun, val)
                else:
                    W[:, j] = Wold
            else:
                i, j = int(rng.integers(0, 7)), int(rng.integers(0, 6))
                old = int(W[i, j]); new = int(rng.integers(0, 7))
                if new == old:
                    continue
                W[i, j] = new
                val = obj_W(W)
                if val <= cur or rng.random() < math.exp((cur - val) / T):
                    cur = val; bestrun = min(bestrun, val)
                else:
                    W[i, j] = old
        sa_runs.append(dict(best=float(bestrun), final=float(cur), W=W.tolist()))
        print(f"  SA run {run}: best {bestrun:.15f} delta_vs_record {bestrun - rec_float:.3e}", flush=True)
    sa_best = min(r["best"] for r in sa_runs)
    print("SA best:", sa_best, "vs rank1 best", best["obj"], flush=True)

    out = dict(
        R9=O.R9, R21_0=O.R0, Z9=O.Z9, Rline=[float(x) for x in O.Rline],
        gain=O.gain, next_above_base=O.next_above_base, loss_min=O.loss_min,
        even_maxdiff=O.even_maxdiff,
        baseline_float=baseline, phase94_record_float=rec_float,
        coord_single_columns=coord_res, best_coord=best_coord,
        rank1_best=best, rank1_best_per_c=[dict(best_per_c[c], c=c) for c in range(1, 7)],
        rank1_n_below_baseline=n_below_baseline,
        rank1_n_below_phase94_record=n_better_than_record,
        rank1_second_distinct_obj=second_rank1,
        rank1_n_pairs_within_1e12_best=n_rank1_within_1e12_best,
        rank1_n_unique_W_within_1e12_best=n_rank1_unique_within_1e12_best,
        rank1_n_pairs=len(ells) * 6,
        hyperplane_max_mass=Hmax, hyperplane_argmax_ell=ellmax,
        rank2plus_improvement_upper_bound=bound_impr,
        rank2plus_excluded=bool(bound_impr < 0),
        top_hyperplanes=topH,
        sa_runs=sa_runs, sa_best=sa_best,
        sec=time.time() - t0,
    )
    (OUT / "02_optimize_n30.json").write_text(json.dumps(out, indent=1))
    print("saved outputs/02_optimize_n30.json sec", round(time.time() - t0, 1), flush=True)


if __name__ == "__main__":
    main()
