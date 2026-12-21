#!/usr/bin/env python3
"""Full-vs-reduced compression check at m=2 (fast structural sanity test).

For a random active parameter vector satisfying the degree-3 equalities, build
the *full* moment matrices (degree-2 M2, degree-3 localizer L_{a0}, degree-4
clique localizer K_0(Q0)) directly from the moment definitions and verify
that compressing each full block by our rational symmetry-adapted basis
reproduces exactly the corresponding reduced block coefficient evaluation.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/small_m_check.py [--m 2] [--out outputs/small_m_check_m2.json]
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import reduced_core as rc  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=2)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--out", default=str(HERE.parent / "outputs" / "small_m_check_m2.json"))
    args = ap.parse_args()
    m = args.m
    rng = np.random.default_rng(args.seed)
    t0 = time.perf_counter()
    site = rc.build_site_data(m)
    layout = rc.build_layout(m, site)
    M = site["M"]; D = 1 + M
    noldA = layout["n_old_active"]; nold_full = layout["nold_full"]
    off = layout["offsets"]; nact = layout["n_active"]
    par = layout["par_old"]
    old = rc.get_old()
    N_old = np.load(HERE.parent / "outputs" / "reduced_model.npz")["N_old"] if m == 11 else None
    if N_old is None:
        # recompute old nullspace
        E, _ = old.build_sum_constraints(m, par)
        E = np.rint(E.real).astype(np.int64)[:, layout["old_active_cols"]]
        basis, _ = rc.integer_nullspace_rref([list(map(int, r)) for r in E], noldA)
        N_old = np.stack([np.array(v, dtype=np.int64) for v in basis], axis=1)
    n_old_free = N_old.shape[1]
    z_old = rng.integers(-3, 4, size=n_old_free).astype(np.int64)
    x_old_active = N_old @ z_old
    x_old_full = np.zeros(nold_full, dtype=np.int64)
    x_old_full[layout["old_active_cols"]] = x_old_active
    x = np.zeros(nact, dtype=np.int64)
    x[:noldA] = x_old_active
    for o in layout["X_active_orbit_ids"]:
        x[off["X"] + layout["X_param"][o]] = int(rng.integers(-4, 5))
    for o, plist in layout["E_param"].items():
        for pidx, coef in plist:
            x[off["E"] + pidx] = int(rng.integers(-4, 5))
    for o, plist in layout["T_param"].items():
        for pidx, coef in plist:
            x[off["T"] + pidx] = int(rng.integers(-4, 5))

    # ---- moment evaluators from x ----
    t_re, t_im = layout["t_re"], layout["t_im"]
    def tval(messages, verts):
        fam, o = old.t_orbit_of(messages, verts)
        if o is None:
            return 0.0 + 0.0j
        return complex(t_re[fam][o] @ x_old_full, t_im[fam][o] @ x_old_full)

    idx_p = par["idx_p"]
    p = float(x_old_full[idx_p])
    def m2val(i, u, j, v):
        dx = (rc.VERTICES[v][0] - rc.VERTICES[u][0]) % 7
        dy = (rc.VERTICES[v][1] - rc.VERTICES[u][1]) % 7
        d = rc.OIDX[rc.vertex_orbit(dx, dy)]
        if i == j:
            return float(x_old_full[par["idx_a"][d]])
        if d in rc.CLOSED_ORBITS:
            return 0.0
        return float(x_old_full[par["idx_b"][d]])

    # X / T / E values at sites from active params
    xX = np.zeros(20, dtype=float)
    for o in layout["X_active_orbit_ids"]:
        xX[o] = x[off["X"] + layout["X_param"][o]]
    Xmat = xX[site["orbX"]]
    e_val = np.zeros(site["nte"], dtype=complex)
    t_val_orb = np.zeros(site["nte"], dtype=complex)
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[off["E"] + pidx]
        e_val[o] = v
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[off["T"] + pidx]
        t_val_orb[o] = v
    Emat = e_val[site["orbTE"]]
    Tmat = t_val_orb[site["orbTE"]]

    # ---- full blocks ----
    # M2 on {1} U sites (D x D)
    M2 = np.zeros((D, D), dtype=float)
    M2[0, 0] = 1.0
    for i in range(m):
        for u in range(rc.N):
            s = 1 + i * rc.N + u
            M2[0, s] = p
            M2[s, 0] = p
    for i in range(m):
        for u in range(rc.N):
            s = 1 + i * rc.N + u
            for j in range(m):
                for v in range(rc.N):
                    M2[s, 1 + j * rc.N + v] = m2val(i, u, j, v)
    # full localizer L_{a0} at site a0=(0, vertex 0)
    L = np.zeros((D, D), dtype=complex)
    L[0, 0] = p
    for i in range(m):
        for u in range(rc.N):
            L[0, 1 + i * rc.N + u] = m2val(0, 0, i, u)
            L[1 + i * rc.N + u, 0] = m2val(i, u, 0, 0)
    for i in range(m):
        for u in range(rc.N):
            s = 1 + i * rc.N + u
            for j in range(m):
                for v in range(rc.N):
                    t = 1 + j * rc.N + v
                    L[s, t] = tval((i, 0, j), (u, 0, v))
    herm_L = float(np.max(np.abs(L - L.conj().T)))
    L = 0.5 * (L + L.conj().T)
    # full K_0(Q0)
    K = np.zeros((2 * D, 2 * D), dtype=complex)
    HH = np.zeros((D, D), dtype=complex)
    HA = np.zeros((D, D), dtype=complex)
    AA = np.zeros((D, D), dtype=complex)
    qidx = rc.Q0_IDX
    HH[0, 0] = sum(m2val(0, u, 0, v) for u in range(rc.N) for v in range(rc.N))
    HA[0, 0] = sum(m2val(0, u, 0, v) for u in range(rc.N) for v in qidx)
    AA[0, 0] = sum(m2val(0, u, 0, v) for u in qidx for v in qidx)
    for i in range(m):
        for u in range(rc.N):
            s = 1 + i * rc.N + u
            HH[0, s] = sum(tval((0, 0, i), (a, b, u)) for a in range(rc.N) for b in range(rc.N))
            HH[s, 0] = np.conj(HH[0, s])
            HA[0, s] = sum(tval((0, 0, i), (a, b, u)) for a in range(rc.N) for b in qidx)
            HA[s, 0] = sum(tval((i, 0, 0), (u, a, b)) for a in range(rc.N) for b in qidx)
            AA[0, s] = sum(tval((0, 0, i), (a, b, u)) for a in qidx for b in qidx)
            AA[s, 0] = np.conj(AA[0, s])
    for i in range(m):
        for u in range(rc.N):
            s = 1 + i * rc.N + u
            for j in range(m):
                for v in range(rc.N):
                    t = 1 + j * rc.N + v
                    HH[s, t] = Xmat[i * rc.N + u, j * rc.N + v]
                    HA[s, t] = Tmat[i * rc.N + u, j * rc.N + v]
                    AA[s, t] = Emat[i * rc.N + u, j * rc.N + v]
    K[:D, :D] = HH; K[:D, D:] = HA; K[D:, :D] = HA.conj().T; K[D:, D:] = AA
    herm_K = float(np.max(np.abs(K - K.conj().T)))
    K = 0.5 * (K + K.conj().T)

    # ---- build reduced blocks and compose with full matrices ----
    blocks = rc.build_old_blocks(m, layout) + rc.build_K_blocks(m, site, layout, rc.build_old_functionals_active(layout, site))
    # restrict old blocks to active old columns
    out = {"m": m, "D": D, "seed": args.seed, "herm_L": herm_L, "herm_K": herm_K, "checks": {}}
    maxerr = 0.0
    for b in blocks:
        C = b["coef"]
        if C.shape[2] == nold_full:
            C = C[:, :, layout["old_active_cols"]]
            # pad to nact
            Cp = np.zeros((b["b_comp"], b["b_comp"], nact), dtype=np.complex128)
            Cp[:, :, :noldA] = C
            C = Cp
        R = np.tensordot(C, x, axes=([2], [0]))
        if "const" in b:
            R = R + b["const"]
        kind = b["kind"]
        if kind == "K":
            name = b["name"].split(":")[1]
            nm, sec = name.rsplit("_", 1)
            V = rc.BASES_D4_Q0[nm]["V"][0]; c = rc.BASES_D4_Q0[nm]["c"]
            Qs, q0 = rc.build_K_Q(m, nm, sec, V, c)
            bsite = Qs.shape[1]
            QL = np.zeros((D, bsite), dtype=float)
            QL[0, :] = q0
            for i in range(m):
                for u in range(rc.N):
                    QL[1 + i * rc.N + u, :] = Qs[i * rc.N + u, :]
            QK = np.zeros((2 * D, 2 * bsite), dtype=float)
            QK[:D, :bsite] = QL
            QK[D:, bsite:] = QL
            Rfull = QK.T @ K @ QK
            err = float(np.max(np.abs(Rfull - R)))
        elif kind == "old_L":
            name = b["name"].split(":")[1]
            nm, sec = name.rsplit("_", 1)
            V = rc.BASES_D4_0[nm]["V"][0]; c = rc.BASES_D4_0[nm]["c"]
            bsize = (1 if (nm == "A1" and sec == "triv") else 0) + 2 * c if sec == "triv" else c
            QL = np.zeros((D, bsize), dtype=float)
            if sec == "triv":
                offc = 1 if nm == "A1" else 0
                if nm == "A1":
                    QL[0, 0] = 1.0
                for u in range(rc.N):
                    QL[1 + 0 * rc.N + u, offc:offc + c] = V[u]
                    for i in range(1, m):
                        QL[1 + i * rc.N + u, offc + c:offc + 2 * c] = V[u]
            else:
                for u in range(rc.N):
                    QL[1 + 1 * rc.N + u, 0:c] = V[u]
                    QL[1 + 2 * rc.N + u, 0:c] = -V[u]
            Rfull = QL.T @ L @ QL
            err = float(np.max(np.abs(Rfull - R)))
        else:  # old_M2
            if b["name"] == "old_M2:triv":
                Q = np.zeros((D, rc.N + 1), dtype=float)
                Q[0, 0] = 1.0
                for v in range(rc.N):
                    for i in range(m):
                        Q[1 + i * rc.N + v, 1 + v] = 1.0
            else:
                Q = np.zeros((D, rc.N), dtype=float)
                i1, i2 = (0, 1) if m == 2 else (1, 2)
                for v in range(rc.N):
                    Q[1 + i1 * rc.N + v, v] = 1.0
                    Q[1 + i2 * rc.N + v, v] = -1.0
            Rfull = Q.T @ M2 @ Q
            R = np.rint(R.real).astype(np.int64).astype(np.float64) if np.max(np.abs(R.imag)) == 0 else R
            err = float(np.max(np.abs(Rfull - R)))
        out["checks"][b["name"]] = err
        maxerr = max(maxerr, err)
    out["max_abs_error"] = maxerr
    out["pass"] = bool(maxerr < 1e-7 and herm_L < 1e-9 and herm_K < 1e-9)
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    outp = Path(args.out); outp.parent.mkdir(parents=True, exist_ok=True)
    with open(outp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({"out": str(outp), "pass": out["pass"], "max_abs_error": maxerr,
                      "elapsed_s": out["elapsed_s"]}, indent=1))


if __name__ == "__main__":
    main()
