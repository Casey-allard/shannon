#!/usr/bin/env python3
"""Phase 96 c7-e-w5 independent multi-column U SA search.

Uses the independently verified full R_phi spectra of A=n21 (823543 codes)
and A=n12 (2401 codes) in the floating mixture identity
    R_phi(K_new) = R_phi_B + sum_y p_B(y) R_phi_A(-U y)
to probe arbitrary rank / multi-column U on the plausible pairs.  For
A=n21 only +/-t* are below baseline; for A=n12 only +/-t12, so pairs
excluded by the theoretical max-gain bound
    R_phi_new >= R_phi_B + R_A(0) - delta_A
are not searched.

Writes outputs/ptc_phase96_multicol_search.json.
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
MEMBERS = ROOT.parent
sys.path.insert(0, str(HERE))
import p96_lib as M  # noqa: E402
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402

T0 = time.time()


def main():
    fac = M.get_factors()
    D, _, _ = M.build_D_sets(fac, verbose=False)
    fa = json.loads((OUT / "ptc_phase96_factor_audit.json").read_text())
    p95 = json.loads((ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" /
                      "c7-e-w5" / "outputs" /
                      "ptc_phase95_propagation_audit.json").read_text())
    old = {int(k): float(v["R_phi"]) for k, v in p95["new_DP_records"].items()
           if k.isdigit() and int(k) <= 300}
    rank1 = json.loads((OUT / "ptc_phase96_rank1_search.json").read_text())
    spec = {}
    w3dir = MEMBERS / "c7-e-w3" / "outputs"
    p95dir = ROOT.parents[3] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"
    for A in ("n21", "n12"):
        a1 = np.load(p95dir / f"spectrum_{A}_Rphi.npy")
        a3 = np.load(w3dir / f"spectrum_{A}_Rphi_own.npy")
        md = float(np.max(np.abs(a1 - a3)))
        print(f"[spec {A}] len={len(a1)} w1-vs-w3 maxdiff={md:.3e}", flush=True)
        assert md < 1e-9
        spec[A] = a1.astype(np.float64)

    def encode_cols(S, r):
        # little-endian base-7 code for each row of S (int64)
        out = np.zeros(S.shape[0], dtype=np.int64)
        mul = 1
        for j in range(r):
            out += S[:, j] * mul
            mul *= 7
        return out

    # pairs to search (A, B) -> n
    pairs = [("n21", "n9"), ("n21", "n15"), ("n21", "n18"), ("n21", "n21"),
             ("n21", "n24"), ("n21", "n27"), ("n21", "n30"),
             ("n12", "n21")]
    Bcache = {}
    report = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "spectrum_maxdiff_w1_w3": {}, "pairs": {}}

    def getB(B):
        if B not in Bcache:
            D_B = D[B]
            wt = (D_B != 0).sum(axis=1).astype(np.float64)
            w = L.U ** wt
            Z = float(w.sum())
            tf = L.trie_float(D_B)
            Bcache[B] = {
                "Yf": D_B.astype(np.float32),
                "p": (w / Z).astype(np.float64),
                "w": w, "Z": Z, "R_B": float(tf["R_phi"]),
                "m": len(D_B), "nB": D_B.shape[1],
            }
        return Bcache[B]

    for A, B in pairs:
        An, Bn = fac[A]["n"], fac[B]["n"]
        nout = An + Bn
        rA = fac[A]["rank"]
        bi = getB(B)
        Yf, p, RB, m, nB = bi["Yf"], bi["p"], bi["R_B"], bi["m"], bi["nB"]
        arr = spec[A]
        pow7 = np.array([7 ** j for j in range(rA)], dtype=np.int64)

        def evalU(U):
            U = np.asarray(U, dtype=np.float32)
            S = -(Yf @ U.T)
            S = np.rint(S).astype(np.int64) % 7
            codes = encode_cols(S, rA)
            return float(RB + p @ arr[codes])

        # initial seeds: best rank1 a from our search, w1-style coordinate,
        # plus random sparse matrices
        rk = rank1["rank1"][f"{B}_{A}"]
        a_best = np.array(rk["a_best"], dtype=np.int64) % 7
        tvec = np.array(P95.TSTAR if A == "n21" else [0, 0, 0, 5], dtype=np.int64)
        U_rank1 = np.outer(tvec % 7, a_best) % 7
        rng = np.random.default_rng(96000 + An * 100 + Bn)
        seeds = []
        val0 = evalU(U_rank1)
        seeds.append((val0, U_rank1.copy(), "rank1_best"))
        # also plain coordinate vectors t* e_j (top few by rank1 eval)
        # random rank-2/3 seeds
        for k in range(6):
            U = np.zeros((rA, nB), dtype=np.int64)
            ncol = int(rng.integers(2, min(nB, 8) + 1))
            cols = rng.choice(nB, size=ncol, replace=False)
            for c in cols:
                U[:, c] = rng.integers(0, 7, size=rA)
            seeds.append((evalU(U), U, f"random_{k}"))
        # rank-2 structured: t* (x) a + v (x) b
        for k in range(4):
            v = rng.integers(0, 7, size=rA)
            b = rng.integers(0, 7, size=nB)
            U = (np.outer(tvec % 7, a_best) + np.outer(v, b)) % 7
            seeds.append((evalU(U), U, f"rank2_struct_{k}"))
        seeds.sort(key=lambda t: t[0])
        # budgets
        if m <= 300:
            budget = 30000
        elif m <= 8000:
            budget = 16000
        elif m <= 25000:
            budget = 8000
        elif m <= 100000:
            budget = 2500
        else:
            budget = 1000
        n_seeds = 6
        best = (seeds[0][0], seeds[0][1].copy(), seeds[0][2])
        history = []
        for sv, U0, tag in seeds[:n_seeds]:
            U = U0.copy().astype(np.int64)
            cur = float(sv)
            nsteps = max(10, budget // n_seeds)
            for it in range(nsteps):
                V = U.copy()
                r = rng.random()
                if r < 0.5:
                    i = int(rng.integers(rA))
                    j = int(rng.integers(nB))
                    V[i, j] = int(rng.integers(0, 7))
                elif r < 0.65:
                    j = int(rng.integers(nB))
                    V[:, j] = rng.integers(0, 7, size=rA)
                elif r < 0.78:
                    j = int(rng.integers(nB))
                    k = int(rng.integers(nB))
                    V[:, j] = V[:, k]
                elif r < 0.9:
                    j = int(rng.integers(nB))
                    k = int(rng.integers(nB))
                    c = int(rng.integers(1, 7))
                    V[:, j] = (V[:, j] + c * V[:, k]) % 7
                else:
                    j1 = int(rng.integers(nB))
                    j2 = int(rng.integers(nB))
                    V[:, [j1, j2]] = V[:, [j2, j1]]
                val = evalU(V)
                delta = val - cur
                T = 2e-5 * ((1e-9 / 2e-5) ** (it / max(1, nsteps)))
                if delta < 0 or rng.random() < np.exp(-delta / max(T, 1e-15)):
                    U, cur = V, val
                    if cur < best[0] - 1e-13:
                        best = (cur, U.copy(), f"{tag}_it{it}")
                        history.append({"R": cur, "tag": best[2],
                                        "U": U.tolist()})
        delta_cur = best[0] - old[nout]
        report["pairs"][f"{A}_{B}"] = {
            "A": A, "B": B, "n": nout,
            "m": m, "budget": budget,
            "R_phi_float": float(best[0]),
            "gain_below_additive": float(RB + float(arr[0]) - best[0]),
            "current_record_R_phi_float": old[nout],
            "delta_vs_current": float(delta_cur),
            "potential_new_record": bool(delta_cur < -1e-9),
            "best_tag": best[2],
            "U_best": best[1].tolist(),
            "top_history": history[-10:],
            "seconds": round(time.time() - T0, 1),
        }
        print(f"[multi {A}_{B}] n={nout} m={m} R={best[0]:.15f} "
              f"delta_cur={delta_cur:.6e} tag={best[2]} "
              f"U_rank={np.linalg.matrix_rank(best[1].astype(float))} "
              f"({time.time()-T0:.1f}s)", flush=True)
        (OUT / "ptc_phase96_multicol_search.json").write_text(
            json.dumps(report, indent=1))

    for A in ("n21", "n12"):
        report["spectrum_maxdiff_w1_w3"][A] = float(np.max(np.abs(
            np.load(p95dir / f"spectrum_{A}_Rphi.npy") -
            np.load(w3dir / f"spectrum_{A}_Rphi_own.npy"))))
    report["elapsed_sec"] = round(time.time() - T0, 1)
    (OUT / "ptc_phase96_multicol_search.json").write_text(
        json.dumps(report, indent=1))
    print(f"done wall={time.time()-T0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
