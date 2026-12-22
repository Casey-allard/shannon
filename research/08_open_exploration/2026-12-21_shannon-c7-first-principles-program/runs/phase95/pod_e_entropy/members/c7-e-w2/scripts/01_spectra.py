#!/usr/bin/env python3
"""p95-w2: full coset R_phi/R2/RJ/Rfull spectra for factor codes via FFT.

Usage: 01_spectra.py <name> [<name> ...]   names in {6,9,12,15,18,21}
Saves work/spec_<name>.npz and outputs/01_spectrum_<name>.json, with direct
MITM-independent validation at t=0, the minimum, and random targets.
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
CODES = {"6": L.K6, "9": L.K9, "12": L.K12, "15": L.K15, "18": L.K18, "21": L.K21}
BASEFLOAT = {"6": 0.29684740434135826, "9": L.R9_BASE_FLOAT,
             "12": 0.5590882802896195, "15": 0.6874849560509863,
             "18": L.R18_BASE_FLOAT, "21": L.R21_BASE_FLOAT}


def run(name):
    K = CODES[name]
    r, n = K.shape
    print(f"=== spectrum n{name} K {r}x{n} ===", flush=True)
    res = L.coset_spectrum(K, verbose=True)
    R = res["Rphi"]
    order = np.argsort(R)
    base = float(R[0])
    idx = int(order[0])
    # distinct groups by value
    vals = R[order]
    minv = float(vals[0])
    n_min_tol = int((np.abs(R - minv) <= 1e-9).sum())
    below_base = int((R[1:] < base - 1e-8).sum())
    below_base_list = np.nonzero(R < base - 1e-8)[0]
    # sorted low list (top 25)
    low = [(int(order[i]), float(R[order[i]])) for i in range(min(25, len(order)))]
    print(f" n{name}: min {minv:.15f} at code {idx} vec {L.decode_mod7(np.array([idx]), r)[0].tolist()}"
          f"  n_min(tol1e-9)={n_min_tol}", flush=True)
    print(f" base R(0)={base:.15f} Zrel={res['zrel']:.3e} sizes min/max={int(res['sizes'].min())}/{int(res['sizes'].max())}", flush=True)
    print(f" below_base={below_base} n_codes_below={len(below_base_list)}", flush=True)
    print(" low25:", low[:10], flush=True)

    # direct validation via MITM coset engine
    eng = L.CosetEngine(K)
    rng = np.random.default_rng(9501 + int(name))
    targets = [0, idx]
    for t in rng.integers(0, 7 ** r, size=3):
        targets.append(int(t))
    val = []
    ok = True
    for tc in targets:
        tvec = L.decode_mod7(np.array([tc]), r)[0]
        t0 = time.time()
        rows, wt = eng.coset(tvec)
        st = L.BASE.trie_stats(rows, wt)
        d = dict(code=int(tc), size=int(len(rows)),
                 spec_Rphi=float(R[tc]), direct_Rphi=float(st["R_phi"]),
                 diff_Rphi=float(R[tc] - st["R_phi"]),
                 spec_R2=float(res["R2"][tc]), direct_R2=float(st["R2"]),
                 diff_R2=float(res["R2"][tc] - st["R2"]),
                 spec_Ea=float(res["Ea"][tc]), direct_Ea=float(st["Ea"]),
                 spec_Rfull=float(res["Rfull"][tc]), direct_Rfull=float(st["R_full"]),
                 size_match=bool(int(len(rows)) == int(res["sizes"][tc])),
                 sec=round(time.time() - t0, 3))
        val.append(d)
        good = (abs(d["diff_Rphi"]) < 2e-9 and abs(d["diff_R2"]) < 2e-8
                and abs(d["spec_Ea"] - d["direct_Ea"]) < 1e-10
                and abs(d["spec_Rfull"] - d["direct_Rfull"]) < 2e-8
                and d["size_match"])
        ok = ok and good
        print(f"  val t={tc}: Rphi spec {d['spec_Rphi']:.12f} direct {d['direct_Rphi']:.12f} "
              f"diff {d['diff_Rphi']:.2e} size {len(rows)}=={int(res['sizes'][tc])} {'OK' if good else 'FAIL'}", flush=True)

    # save arrays
    np.savez_compressed(WORK / f"spec_{name}.npz",
                        Rphi=R.astype(np.float64), R2=res["R2"].astype(np.float64),
                        RJ=res["RJ"].astype(np.float64), Rfull=res["Rfull"].astype(np.float64),
                        Ea=res["Ea"].astype(np.float64), Cfull=res["Cfull"].astype(np.float64),
                        sizes=res["sizes"].astype(np.int64), Z=res["Z"].astype(np.float64))
    summary = dict(name=name, r=r, n=n, K=K.tolist(), z0=res["z0"], zrel=res["zrel"],
                   rphi0=base, r2_0=float(res["R2"][0]),
                   min_Rphi=minv, min_code=idx, min_vec=L.decode_mod7(np.array([idx]), r)[0].tolist(),
                   n_min_tol1e9=n_min_tol, second_distinct=float(np.partition(R, 1)[1]),
                   max_Rphi=float(R.max()), max_code=int(R.argmax()),
                   n_below_base_1e8=below_base,
                   below_base_codes=[int(x) for x in below_base_list[:200]],
                   low25=low, sizes_min=int(res["sizes"].min()), sizes_max=int(res["sizes"].max()),
                   validation=val, validation_all_pass=ok, sec=res["sec"])
    (OUT / f"01_spectrum_{name}.json").write_text(json.dumps(summary, indent=1))
    print(f"n{name}: saved, validation_all_pass={ok} sec={res['sec']:.1f}", flush=True)
    return summary


if __name__ == "__main__":
    names = sys.argv[1:] or ["18"]
    for nm in names:
        run(nm)
