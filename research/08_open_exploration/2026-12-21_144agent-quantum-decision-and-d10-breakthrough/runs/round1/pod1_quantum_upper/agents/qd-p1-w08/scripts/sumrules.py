#!/usr/bin/env python3
"""Generate the missing degree-4 sum-rule (equality) identities of the m=11 K-lift.

Valid operator identities from sum_u A_{i,u} = H (for every message i):
  X[b,c] = tau(A_b H^2 A_c):   sum_{c: msg=j} X[b,c] independent of j;  same for sums over b.
  T[b,c] = tau(A_b H B_0 A_c): sum_{c: msg=j} T[b,c] independent of j;  same for sums over b.
  E[b,c] = tau(A_b B_0^2 A_c): sum_{c: msg=j} E[b,c] independent of j;  same for sums over b.

Rows are generated as formal orbit-symbol differences "sum over msg j=1 minus sum over msg 0",
then mapped to active parameter linear forms (zero-product orbits are identically zero and
dropped). Validation:
  * random POVM tuples (sum A = H, no zero products): full message sums equal (numerically).
  * m=10 classical Hales code (satisfies sum rule AND zero products): every generated m=10
    row evaluates to ~0 on the exact moment vector (end-to-end parameter-map check).
"""
from __future__ import annotations

import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np


def find_root(start: Path) -> Path:
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / "research").is_dir() and (cand / "scripts").is_dir():
            return cand
    raise RuntimeError("root not found")


HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
ROOT = find_root(HERE)
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2"
CL_PATH = PRIOR / "agents/lq-p4u-w06/scripts/clique_localizers.py"


def load_CL():
    spec = importlib.util.spec_from_file_location("cl_prior", str(CL_PATH))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["cl_prior"] = mod
    spec.loader.exec_module(mod)
    return mod


def add_to(d, src, scale=1.0):
    for k, v in src.items():
        nv = d.get(k, 0j) + scale * v
        if nv != 0:
            d[k] = nv
        elif k in d:
            del d[k]


def generate_rows(orb, layout, m, CL):
    """Return list of (kind, dict over original params) for all sum-rule differences."""
    N = 49
    nte = orb["nte"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    orbX, orbTE = orb["orbX"], orb["orbTE"]
    E_param, T_param = layout["E_param"], layout["T_param"]

    def sym(kind, s, t):
        if kind == "X":
            return {("X", int(orbX[s, t])): 1.0}
        return {(kind, int(orbTE[s, t])): 1.0}

    def orbit_to_param(form):
        out = {}
        for (kind, o), coef in form.items():
            if kind == "X":
                out[offX + o] = out.get(offX + o, 0j) + coef
            elif kind == "E":
                for idx, c2 in E_param.get(o, []):
                    out[idx] = out.get(idx, 0j) + coef * c2
            else:
                for idx, c2 in T_param.get(o, []):
                    out[idx] = out.get(idx, 0j) + coef * c2
        return {k: v for k, v in out.items() if v != 0}

    rows = []
    kinds = []
    for kind in ("X", "T", "E"):
        for axis in (1, 0):
            for base in range(49 * m):
                L = []
                for j in (0, 1):
                    dct = {}
                    for other in range(j * 49, (j + 1) * 49):
                        s, t = (base, other) if axis == 1 else (other, base)
                        add_to(dct, sym(kind, s, t), 1.0)
                    L.append(dct)
                diff = dict(L[1])
                add_to(diff, L[0], -1.0)
                pdiff = orbit_to_param(diff)
                if pdiff:
                    rows.append((f"{kind}_sum_axis{'c' if axis == 1 else 'b'}_base{base}", pdiff))
    return rows


def hales_m10_moments(CL, orb, layout):
    """Symmetrized moment vector (new params) for the deterministic Hales 10-code.

    Hilbert dim d=1, H=1, A_i^{u}=1 if u == u_i(code) else 0.  Sum_u A_i^u = 1 = H and
    A_i^u A_j^v=0 for confusable u~v (the Hales code is an independent set).  The raw
    moment vector is not S_m x Aut invariant, so every SDP orbit value is the average of
    the raw moment over the orbit (orbit-uniform parameterization).  Old params are not
    needed: the sum-rule rows only involve X/E/T parameters.
    """
    N = 49
    m = 10
    CODE = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    VI = CL.VERT_INDEX
    u_of = [VI[v] for v in CODE]
    for i in range(m):
        for j in range(i + 1, m):
            dx = min((CODE[i][0] - CODE[j][0]) % 7, (CODE[j][0] - CODE[i][0]) % 7)
            dy = min((CODE[i][1] - CODE[j][1]) % 7, (CODE[j][1] - CODE[i][1]) % 7)
            assert not (dx <= 1 and dy <= 1), (CODE[i], CODE[j])
    diag = np.zeros((m, N))
    for i in range(m):
        diag[i, u_of[i]] = 1.0
    B0 = 1.0 if int(u_of[0]) in set(int(q) for q in CL.QIDX) else 0.0
    Hv = 1.0
    H2v = 1.0
    B02 = B0 * B0

    def val(s, t, kind):
        sd = diag[s // N, s % N]
        td = diag[t // N, t % N]
        if kind == "X":
            return sd * H2v * td
        if kind == "T":
            return sd * Hv * B0 * td
        return sd * B02 * td

    x = np.zeros(layout["npar"], dtype=complex)
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    orbX, orbTE = orb["orbX"], orb["orbTE"]
    # X orbits (real)
    pairX = orb["pairX"]
    for o in range(20):
        ws, wt = pairX[o]
        vals = [val(int(s), int(t), "X") for s, t in zip(ws, wt)]
        x[offX + o] = float(np.mean(vals))
    Evals = np.zeros(orb["nte"], dtype=complex)
    Tvals = np.zeros(orb["nte"], dtype=complex)
    pairTE = orb["pairTE"]
    for o in range(orb["nte"]):
        ws, wt = pairTE[o]
        Evals[o] = float(np.mean([val(int(s), int(t), "E") for s, t in zip(ws, wt)]))
        Tvals[o] = float(np.mean([val(int(s), int(t), "T") for s, t in zip(ws, wt)]))

    def set_params(pmap, vals):
        for o, plist in pmap.items():
            v = vals[o]
            if len(plist) == 1:
                idx, coef = plist[0]
                x[idx] = v / coef
            elif len(plist) == 2:
                (i0, c0), (i1, c1) = plist[0], plist[1]
                x[i0] = (v / c0).real
                x[i1] = (v / c1).real
            else:
                raise RuntimeError("unexpected pattern")

    set_params(layout["E_param"], Evals)
    set_params(layout["T_param"], Tvals)
    return x


def main():
    t0 = time.perf_counter()
    CL = load_CL()
    N = 49
    m = 11
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    npar = layout["npar"]
    print(f"import+build {time.perf_counter()-t0:.1f}s npar={npar}", flush=True)

    # ------------- numeric validation with random POVMs -------------
    rng = np.random.default_rng(20261221)
    d = 3
    G = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Hmat = G @ G.conj().T
    Hmat /= np.trace(Hmat)
    Ahalf = np.linalg.cholesky(Hmat)
    A = {}
    for i in range(m):
        M = rng.normal(size=(d, 49 * d)) + 1j * rng.normal(size=(d, 49 * d))
        Es = []
        Ssum = np.zeros((d, d), dtype=complex)
        for u in range(49):
            B = M[:, u * d:(u + 1) * d]
            Eiu = B @ B.conj().T
            Es.append(Eiu); Ssum += Eiu
        # whiten so that sum_u Eiu = I
        w, V = np.linalg.eigh(Ssum)
        Sinv = V @ np.diag(1.0 / np.sqrt(w)) @ V.conj().T
        for u in range(49):
            Eiu = Sinv @ Es[u] @ Sinv
            A[(i, u)] = Ahalf @ Eiu @ Ahalf.conj().T
    err_sum = max(np.max(np.abs(sum(A[(i, u)] for u in range(49)) - Hmat)) for i in range(m))
    print("numeric sum_u A_i^u - H err:", f"{err_sum:.2e}", flush=True)

    def tau(M):
        return np.trace(M) / d

    B0 = sum(A[(0, u)] for u in CL.QIDX)
    H2 = Hmat @ Hmat
    B02 = B0 @ B0
    Xn = np.zeros((49 * m, 49 * m), dtype=complex)
    Tn = np.zeros_like(Xn)
    En = np.zeros_like(Xn)
    for s in range(49 * m):
        Ab = A[(s // 49, s % 49)]
        for t in range(49 * m):
            Ac = A[(t // 49, t % 49)]
            Xn[s, t] = tau(Ab @ H2 @ Ac)
            Tn[s, t] = tau(Ab @ Hmat @ B0 @ Ac)
            En[s, t] = tau(Ab @ B02 @ Ac)
    msg = orb["msg"]

    def check_indep(name, Mmat, axis):
        worst = 0.0
        for s in range(49 * m):
            vals = []
            for j in range(m):
                idx = np.nonzero(msg == j)[0]
                vals.append(Mmat[s, idx].sum() if axis == 1 else Mmat[idx, s].sum())
            vals = np.array(vals)
            worst = max(worst, float(np.max(np.abs(vals - vals[0]))))
        print(f"check {name}: max spread across message sums = {worst:.3e}", flush=True)

    for nm, Mmat in (("X", Xn), ("T", Tn), ("E", En)):
        check_indep(nm + " sum over c", Mmat, 1)
        check_indep(nm + " sum over b", Mmat, 0)

    # ------------- generate rows for m=11 -------------
    rows_with_kind = generate_rows(orb, layout, m, CL)
    rows = [r for _, r in rows_with_kind]
    kinds = [k for k, _ in rows_with_kind]
    print(f"parameter rows: {len(rows)} t={time.perf_counter()-t0:.1f}s", flush=True)

    # ------------- end-to-end validation on m=10 Hales classical protocol -------------
    t1 = time.perf_counter()
    orb10 = CL.build_orbits(10)
    layout10 = CL.build_layout(10, orb10)
    rows10 = generate_rows(orb10, layout10, 10, CL)
    x10 = hales_m10_moments(CL, orb10, layout10)
    worst10 = 0.0
    for knd, dd in rows10:
        val = sum(v * x10[idx] for idx, v in dd.items())
        worst10 = max(worst10, float(abs(val)))
    print(f"Hales m=10 end-to-end validation: {len(rows10)} rows, max |row.x| = {worst10:.3e} (t={time.perf_counter()-t1:.1f}s)", flush=True)
    assert worst10 < 1e-12, worst10

    # save raw complex rows over original params for m=11
    allr, allc, allv = [], [], []
    for i, dd in enumerate(rows):
        for c, v in dd.items():
            allr.append(i); allc.append(c); allv.append(v)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        OUT / "sumrule_rows_raw.npz",
        row=np.array(allr, dtype=np.int32),
        col=np.array(allc, dtype=np.int32),
        data=np.array(allv, dtype=np.complex128),
        nrows=np.array(len(rows)),
        ncols=np.array(npar),
    )
    (OUT / "sumrule_kinds.json").write_text(json.dumps(kinds))
    print("saved sumrule_rows_raw.npz rows=", len(rows), "nnz=", len(allr), flush=True)
    print("total time", time.perf_counter() - t0)


if __name__ == "__main__":
    main()
