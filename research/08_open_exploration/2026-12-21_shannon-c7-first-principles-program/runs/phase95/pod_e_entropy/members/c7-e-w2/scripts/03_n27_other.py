#!/usr/bin/env python3
"""p95-w2: n27 F2 no-go (n18 min at 0); other feasible m x n9 pairs.

m=18 -> n27: R18(t)>=R18(0) for all t => F2 y-first can never beat baseline.
m=12 -> n21 alternative: only +-t12 below baseline; exhaustive rank1 +
    rigorous rank>=2 hyperplane bound (same bound formula as n30).
m=15 -> n24 alternative: R15 unique min at 0, baseline already > n24 record.
m=9/m=6 -> n18/n15 alternatives: min at 0 and worse than records.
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
FREE = [1, 3, 5, 6, 7, 8]


def enc_rows(V):
    V = np.asarray(V, dtype=np.int64) % 7
    key = np.zeros(V.shape[0], dtype=np.int64)
    p = 1
    for i in range(V.shape[1]):
        key += V[:, i] * p
        p *= 7
    return key


def z_data():
    D9, wt9, _ = L.baseline_D("9")
    z = (D9[:, FREE].astype(np.int64)) % 7
    pw = L.U1 ** wt9.astype(np.float64)
    Z9 = float(pw.sum())
    return z, pw / Z9, Z9, D9, wt9


def hyperplane_bound(R, R0, gain, loss, z, p):
    """Enumerate all 7^6-1 nonzero ell in F7^6; return Hmax and bound."""
    ells = np.arange(1, 7 ** 6, dtype=np.int64)
    digs = np.empty((len(ells), 6), dtype=np.int64)
    k = ells.copy()
    for i in range(6):
        digs[:, i] = k % 7
        k //= 7
    ZmT = z.T.copy()
    hmass = np.empty(len(ells), dtype=np.float64)
    chunk = 8000
    for s in range(0, len(ells), chunk):
        e = min(len(ells), s + chunk)
        V = (digs[s:e] @ ZmT) % 7
        hmass[s:e] = np.where(V == 0, p[None, :], 0.0).sum(axis=1)
    jm = int(np.argmax(hmass))
    H = float(hmass[jm])
    return dict(Hmax=H, argmax_ell=digs[jm].tolist(),
                bound=gain * H - loss * (1.0 - H))


def rank1_exhaustive(R, R0, vec, z, p, R9):
    """All rank-1 W=a*ell^T with a on the line F7*vec (vec = low coset)."""
    vec = np.asarray(vec, dtype=np.int64) % 7
    Rline = np.zeros(7)
    for m in range(7):
        v = (m * vec) % 7
        Rline[m] = R[int(enc_rows(v[None, :])[0])]
    ells = np.arange(1, 7 ** 6, dtype=np.int64)
    digs = np.empty((len(ells), 6), dtype=np.int64)
    k = ells.copy()
    for i in range(6):
        digs[:, i] = k % 7
        k //= 7
    ZmT = z.T.copy()
    best = dict(obj=1e9)
    per_c = [dict(obj=1e9) for _ in range(7)]
    baseline = R9 + R0
    nbel = 0
    chunk = 8000
    for s in range(0, len(ells), chunk):
        e = min(len(ells), s + chunk)
        V = (digs[s:e] @ ZmT) % 7
        for c in range(1, 7):
            idx = (c * V) % 7
            obj = R9 + (Rline[idx] @ p)
            j = int(np.argmin(obj)); o = float(obj[j])
            if o < per_c[c]["obj"]:
                per_c[c] = dict(obj=o, ell=digs[s + j].tolist(), c=c, delta=o - baseline)
            if o < best["obj"]:
                best = dict(obj=o, ell=digs[s + j].tolist(), c=c, delta=o - baseline)
        nbel += int((obj < baseline - 1e-12).sum())
    return dict(best=best, per_c=[per_c[c] for c in range(1, 7)],
                n_pairs=len(ells) * 6, n_below_baseline=int(nbel),
                Rline=[float(x) for x in Rline])


def main():
    t0 = time.time()
    z, p, Z9, D9, wt9 = z_data()
    spec = {nm: np.load(WORK / f"spec_{nm}.npz") for nm in ("6", "9", "12", "15", "18", "21")}
    R = {nm: s["Rphi"].astype(np.float64) for nm, s in spec.items()}
    R9 = float(R["9"][0])
    out = {"R9": R9, "Z9": Z9, "sec_start": 0}

    # ---- n27: n18 x n9 ----
    R18 = R["18"]
    R18_0 = float(R18[0])
    above = R18[R18 > R18_0 + 1e-9]
    second = float(above.min())
    n_below = int((R18 < R18_0 - 1e-9).sum())
    n_le = int((R18 <= R18_0 + 1e-12).sum())
    print(f"n18: R(0)={R18_0:.15f} unique_min={n_below==0 and n_le==1} "
          f"n_below={n_below} n_le={n_le} second={second:.15f}", flush=True)
    # any W: objective >= R9 + min_t R18 = R9 + R18(0)
    n27 = dict(n18_R0=R18_0, second=second, n_below_tol1e9=n_below, n_le_tol1e12=n_le,
               unique_global_min=bool(n_below == 0 and n_le == 1),
               min_objective_bound=R9 + R18_0,
               baseline_float=R9 + R18_0,
               baseline_record_brief=1.2391139908767391442627418413599329,
               conclusion=("Every U has R9+sum p R18(Wz) >= R9+R18(0); equality iff Wz=0 "
                           "for all z in D9 (Z spans F7^6), i.e. W=0/U gauge. No n27 "
                           "F2 improvement possible with current K18 and n9."))
    print("n27:", n27["conclusion"], " bound", n27["baseline_float"], flush=True)
    out["n27_n18_n9"] = n27
    # verify Z spans F7^6
    rkZ = int(L.rank_mod7(np.array(z.T, dtype=np.int64))[0])
    out["Z_rank_mod7"] = rkZ
    print("rank_mod7(Z) =", rkZ, flush=True)

    # ---- m=12 -> n21 alternative ----
    R12 = R["12"]
    c12 = int(np.argmin(R12)); vec12 = L.decode_mod7(np.array([c12]), 4)[0]
    R12_0 = float(R12[0])
    t12_val = float(R12[c12])
    # verify only +-t* below baseline
    below12 = np.nonzero(R12 < R12_0 - 1e-9)[0]
    print(f"n12: R(0)={R12_0:.15f} min={t12_val:.15f} at code {c12} vec {vec12.tolist()} "
          f"n_below_base={len(below12)} codes={below12[:10].tolist()}", flush=True)
    above12 = R12[R12 > R12_0 + 1e-9]
    next12 = float(above12.min())
    gain12 = R12_0 - t12_val
    loss12 = next12 - R12_0
    hb12 = hyperplane_bound(R12, R12_0, gain12, loss12, z, p)
    r1_12 = rank1_exhaustive(R12, R12_0, vec12, z, p, R9)
    print(f"n12 hyperplane Hmax={hb12['Hmax']:.12f} bound={hb12['bound']:.3e} "
          f"excluded={hb12['bound']<0}", flush=True)
    print(f"n12 F2 best rank1 obj={r1_12['best']['obj']:.15f} delta_baseline={r1_12['best']['delta']:.6e} "
          f"n_below_baseline={r1_12['n_below_baseline']}", flush=True)
    lower_bound12 = R9 + t12_val
    n21rec = 0.9468978101681192
    m12 = dict(R12_0=R12_0, min=t12_val, min_code=c12, min_vec=vec12.tolist(),
               n_below_base=int(len(below12)), second=next12,
               gain=gain12, loss_min=loss12, hyperplane=hb12,
               rank1=r1_12, rank2plus_excluded=bool(hb12["bound"] < 0),
               absolute_improvement_possible=bool(hb12["bound"] > 0),
               trivial_lower_bound_f2=R9 + t12_val,
               n21_record=n21rec,
               cannot_beat_n21_record=bool(R9 + t12_val > n21rec),
               best_f2_objective_global=bool(hb12["bound"] < 0),
               conclusion=("Best F2 mixing of K12 x n9 has Rphi >= R9+min R12 = "
                           f"{R9+t12_val:.12f} > n21 record {n21rec:.12f}; cannot lower n21."))
    print("m12:", m12["conclusion"], flush=True)
    out["m12_n21_alt"] = m12

    # ---- m=15 -> n24 alternative ----
    R15 = R["15"]; R15_0 = float(R15[0])
    n15_below = int((R15 < R15_0 - 1e-9).sum())
    n24rec = 1.0993884731217695
    base15 = R9 + R15_0
    m15 = dict(R15_0=R15_0, n_below_base=n15_below,
               second=float(R15[R15 > R15_0 + 1e-9].min()),
               baseline_float=base15, n24_record_float=n24rec,
               cannot_improve_own_baseline=bool(n15_below == 0),
               worse_than_n24_record=bool(base15 > n24rec),
               conclusion=("R15 has unique min at 0, so every W gives >= R9+R15(0)="
                           f"{base15:.12f} > n24 record {n24rec:.12f}. No n24 gain."))
    print("m15:", m15["conclusion"], flush=True)
    out["m15_n24_alt"] = m15

    # ---- m=9 -> n18 alternative (n9 x n9) ----
    R9_0 = float(R["9"][0])
    n9_below = int((R["9"] < R9_0 - 1e-9).sum())
    out["m9_n18_alt"] = dict(R9_0=R9_0, n_below_base=n9_below,
                             baseline_float=2 * R9_0, n18_record_float=R18_0,
                             worse_than_n18_record=bool(2 * R9_0 > R18_0),
                             no_improve=bool(n9_below == 0),
                             conclusion="n9 unique min at 0 => best F2 is blockdiag 2R9=%.12f > n18 record %.12f." % (2 * R9_0, R18_0))
    print("m9:", out["m9_n18_alt"]["conclusion"], flush=True)

    # ---- m=6 -> n15 alternative ----
    R6 = R["6"]; R6_0 = float(R6[0]); n6_below = int((R6 < R6_0 - 1e-9).sum())
    out["m6_n15_alt"] = dict(R6_0=R6_0, n_below_base=n6_below,
                             baseline_float=R9 + R6_0,
                             n15_record_float=float(R15_0),
                             worse_than_n15_record=bool(R9 + R6_0 > R15_0),
                             no_improve=bool(n6_below == 0),
                             conclusion="n6 unique min at 0 => best F2 is baseline %.12f > n15 record %.12f." % (R9 + R6_0, R15_0))
    print("m6:", out["m6_n15_alt"]["conclusion"], flush=True)

    out["sec"] = time.time() - t0
    (OUT / "03_n27_other.json").write_text(json.dumps(out, indent=1))
    print("saved outputs/03_n27_other.json sec", round(out["sec"], 1), flush=True)


if __name__ == "__main__":
    main()
