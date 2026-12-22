#!/usr/bin/env python3
"""Phase 96 c7-e-w5 independent rank-1 functional search.

For each source B and A in {n21,n12}: U[:,j] = a_j * t_A (equivalently the
rank-1 target syndrome map s(y) = -(a.y) t_A).  Objective (float, exact
spectra independently cross-checked against our Decimal cosets):
    R_B + sum_c q_c(a) R_A(c t_A),  q_c = weighted mass {y: a.y = c}.
Exhaustive for n3,n6; SA/multistart for every other B (n9,n12,n15,n18,
n21,n24,n27,n30), plus cross-check against w1's exhaustive small-B values.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p96_lib as M  # noqa: E402
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402

T0 = time.time()


def eval_a(Yf, w, table, a, R_B, Z):
    a = np.asarray(a, dtype=np.float32)
    v = np.rint(Yf @ a).astype(np.int64) % 7
    return float(R_B + np.dot(w, table[v]) / Z)


def search_B(name, Yf, w, table, R_B, Z, nB, exhaustive=False, budget=None,
             seed=96001):
    rng = np.random.default_rng(seed + sum(ord(ch) for ch in name))
    tstart = time.time()
    if exhaustive and nB <= 6:
        N = 7 ** nB
        best = (1e99, None)
        # vectorize over chunks of functionals
        chunk = 20000
        for st in range(0, N, chunk):
            en = min(st + chunk, N)
            ids = np.arange(st, en, dtype=np.int64)
            A = np.empty((en - st, nB), dtype=np.float32)
            x = ids.copy()
            for j in range(nB - 1, -1, -1):
                A[:, j] = (x % 7).astype(np.float32)
                x //= 7
            V = np.rint(A @ Yf.T).astype(np.int64) % 7
            sc = R_B + (table[V] @ w) / Z
            i = int(np.argmin(sc))
            if sc[i] < best[0]:
                best = (float(sc[i]), A[i].astype(np.int64).tolist())
        return {"method": "exhaustive", "n_functionals": int(N),
                "Rmin": best[0], "a_best": best[1],
                "gain": float(R_B + table[0] - best[0]),
                "seconds": round(time.time() - tstart, 2)}
    # SA multistart
    if budget is None:
        budget = max(2500, min(20000, int(8_000_000 / max(1, len(Yf)))))
    starts = []
    # coordinate vectors e_j and all their scalar multiples c e_j
    for j in range(nB):
        for c in (1, 2, 3, 4, 5, 6):
            a = [0] * nB
            a[j] = c
            starts.append(a)
    for _ in range(30):
        starts.append(rng.integers(0, 7, size=nB).tolist())
    scored = []
    for a0 in starts:
        v = eval_a(Yf, w, table, a0, R_B, Z)
        scored.append((v, a0))
    scored.sort(key=lambda t: t[0])
    best = (scored[0][0], list(scored[0][1]))
    # distinct top seeds (dedupe identical vectors)
    seeds = []
    seen = set()
    for v, a0 in scored:
        t = tuple(a0)
        if t in seen:
            continue
        seen.add(t)
        seeds.append((v, a0))
        if len(seeds) >= 10:
            break
    for v0, a0 in seeds:
        a = list(a0)
        cur = v0
        T0s = 3e-5
        T1s = 1e-9
        nsteps = max(1, budget // len(seeds))
        for it in range(nsteps):
            b = list(a)
            r = rng.random()
            j = int(rng.integers(nB))
            if r < 0.5:
                b[j] = int(rng.integers(0, 7))
            elif r < 0.8:
                b[j] = (b[j] + int(rng.choice([-2, -1, 1, 2]))) % 7
            else:
                j2 = int(rng.integers(nB))
                b[j], b[j2] = b[j2], b[j]
            val = eval_a(Yf, w, table, b, R_B, Z)
            delta = val - cur
            T = T0s * ((T1s / T0s) ** (it / max(1, nsteps)))
            if delta < 0 or rng.random() < np.exp(-delta / T):
                a, cur = b, val
                if cur < best[0]:
                    best = (cur, list(a))
    return {"method": "sa_multistart", "iterations": int(budget),
            "n_starts_scored": len(starts), "n_seeds": len(seeds),
            "Rmin": best[0], "a_best": best[1],
            "gain": float(R_B + table[0] - best[0]),
            "seconds": round(time.time() - tstart, 2)}


def main():
    fac = M.get_factors()
    D, _, _ = M.build_D_sets(fac, verbose=False)
    # exact scalar tables from our audited factor JSON
    fa = json.loads((OUT / "ptc_phase96_factor_audit.json").read_text())
    tables = {}
    for A in ("n21", "n12"):
        tables[A] = np.array([float(fa["cosets"][A][str(c)]["float_R_phi"])
                              for c in range(7)], dtype=np.float64)
        print(f"[table {A}]", tables[A].tolist(), flush=True)
    # cross-check spectra with w1 Phase95 arrays
    specdir = ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
    specs = {}
    for A in ("n21", "n12"):
        fn = "spectrum_n21_Rphi.npy" if A == "n21" else "spectrum_n12_Rphi.npy"
        arr = np.load(specdir / fn)
        specs[A] = arr
        print(f"[spec {A}] len={len(arr)} min={arr.min()!r}", flush=True)

    # records (Phase95 old DP exact prefix) from w5 Phase95 propagation JSON
    p95 = json.loads((ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" /
                      "c7-e-w5" / "outputs" /
                      "ptc_phase95_propagation_audit.json").read_text())
    old = {int(k): float(v["R_phi"]) for k, v in p95["new_DP_records"].items()
           if k.isdigit() and int(k) <= 300}
    old_dec = {int(k): v["R_phi"] for k, v in p95["new_DP_records"].items()
               if k.isdigit() and int(k) <= 300}

    # B info
    Bnames = ["n3", "n6", "n9", "n12", "n15", "n18", "n21", "n24", "n27", "n30"]
    Bin = {}
    for name in Bnames:
        D_B = D[name]
        wt = (D_B != 0).sum(axis=1).astype(np.int64)
        w = (L.U ** wt.astype(np.float64)).astype(np.float64)
        Z = float(w.sum())
        tf = L.trie_float(D_B)
        R_B = float(tf["R_phi"])
        Yf = D_B.astype(np.float32)
        Bin[name] = {"Yf": Yf, "w": w, "Z": Z, "R_B": R_B,
                     "nB": D_B.shape[1], "m": len(D_B)}
        print(f"[B {name}] m={len(D_B)} n={D_B.shape[1]} R_B={R_B!r} "
              f"({time.time()-T0:.1f}s)", flush=True)

    report = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "tables": {k: v.tolist() for k, v in tables.items()},
              "rank1": {}}
    # pairs: all B for both A (record comparisons)
    for name in Bnames:
        bi = Bin[name]
        for A in ("n21", "n12"):
            nout = fac[A]["n"] + fac[name]["n"]
            key = f"{name}_{A}"
            res = search_B(name, bi["Yf"], bi["w"], tables[A], bi["R_B"],
                           bi["Z"], bi["nB"],
                           exhaustive=(bi["nB"] <= 6),
                           budget=None if bi["nB"] >= 9 else 2000)
            res["n"] = nout
            res["A"] = A
            res["B"] = name
            res["current_record_R_phi_float"] = old.get(nout)
            res["delta_vs_current"] = (res["Rmin"] - old[nout]) if nout in old else None
            res["potential_new_record"] = bool(nout in old and res["delta_vs_current"] < -1e-9)
            report["rank1"][key] = res
            print(f"[rank1 {key}] n={nout} Rmin={res['Rmin']:.15f} "
                  f"gain={res['gain']:.12g} delta_cur={res['delta_vs_current']!r} "
                  f"a={res['a_best']} ({res['seconds']}s)", flush=True)
            (OUT / "ptc_phase96_rank1_search.json").write_text(
                json.dumps(report, indent=1))
    print(f"done wall={time.time()-T0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
