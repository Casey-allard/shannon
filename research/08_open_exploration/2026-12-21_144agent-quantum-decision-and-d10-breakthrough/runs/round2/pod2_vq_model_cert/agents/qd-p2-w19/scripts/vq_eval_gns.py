#!/usr/bin/env python3
"""Round-2 qd-p2-w19: evaluate the Pod-1 V_Q Gram localizer blocks K_V on the
available Pod-1 pseudo-moment points (Round-1 SCS points), and test GNS
extraction from the near-K_V-feasible VQ-SCS point.

No solver is run here; this is bounded post-processing of read-only Pod-1
artifacts.  Diagnostics only, no certificate claim.
"""
from __future__ import annotations

import importlib.util
import json
import os
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = HERE.parents[5]
REPO = CAMPAIGN.parents[2]
ROOT = REPO
POD1_R1 = (CAMPAIGN / "runs" / "round1" / "pod1_quantum_upper" / "agents" /
           "qd-pod1" / "outputs")
POD1_R2 = CAMPAIGN / "runs" / "round2" / "pod1_quantum_upper_vq"
MODEL = POD1_R2 / "model"
NPA2_PATH = (ROOT / "research" / "08_open_exploration" /
             "2026-12-20_alpha-star-c7-sq-close" / "checks" / "npa2_sdp.py")
R1_W19_SCRIPTS = (CAMPAIGN / "runs" / "round1" / "pod2_quantum_lower" /
                  "agents" / "qd-p2-w19" / "scripts")
OUT = AGENT / "outputs"
ARRAYS = AGENT / "arrays"
OUT.mkdir(parents=True, exist_ok=True)
ARRAYS.mkdir(parents=True, exist_ok=True)


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S = load_mod("searchlib_r1_w19", R1_W19_SCRIPTS / "searchlib.py")
# make sure no accidental writes go to the round-1 directory
S.OUT = OUT
S.ARRAYS = ARRAYS
S.LOGS = AGENT / "logs"
c7sq = S.c7sq


def svec_to_sym(vec, n):
    """Inverse of row-major sqrt2 realified svec (upper triangle i<=j)."""
    vec = np.asarray(vec, dtype=np.float64)
    assert vec.shape == (n * (n + 1) // 2,), (vec.shape, n)
    M = np.zeros((n, n), dtype=np.float64)
    idx = 0
    for i in range(n):
        for j in range(i, n):
            v = float(vec[idx])
            idx += 1
            if i == j:
                M[i, i] = v
            else:
                M[i, j] = M[j, i] = v / np.sqrt(2.0)
    return M


def eval_vq_blocks(x, R_blocks, meta_blocks):
    x = np.asarray(x, dtype=np.float64)
    recs = []
    union_min = np.inf
    for k, (Rk, blk) in enumerate(zip(R_blocks, meta_blocks)):
        nreal = int(blk["nreal"])
        s = Rk @ x
        M = svec_to_sym(s, nreal)
        ev = np.linalg.eigvalsh(M)
        mn = float(ev[0])
        mx = float(ev[-1])
        union_min = min(union_min, mn)
        recs.append({
            "block": int(k), "name": str(blk["name"]),
            "nreal": nreal, "svec_rows": int(Rk.shape[0]),
            "min_eig": mn, "max_eig": mx,
            "trace": float(np.trace(M)),
            "fro_norm": float(np.linalg.norm(M, "fro")),
        })
    return {"blocks": recs, "union_min_eig": float(union_min)}


def reconstruct_probe_x():
    """scs_probe_x.npz stores the reduced x (4378) of the old K-lift; rebuild
    the full 4957 x via the exported sparse T from reduction_map.npz."""
    import scipy.sparse as sp
    z = np.load(POD1_R1 / "scs_probe_x.npz")["x"]
    rm = np.load(POD1_R1 / "reduction_map.npz")
    shape = tuple(int(v) for v in rm["T_shape"])
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                      shape=shape)
    if shape == (4957, 4378):
        xfull = T @ z
    elif shape == (4378, 4957):
        xfull = T.T @ z
    else:
        raise RuntimeError("unexpected T_shape " + str(shape))
    return np.asarray(xfull, dtype=np.float64), shape


def gns_from_old_x(old_x, r, npa2, par, c7sq_mod):
    """Prior W08/W06 GNS multiplication-operator extraction from the degree-2
    moment M2 and L0 built from the old 392 variables."""
    M2 = npa2.build_full_M2(11, par, old_x)
    L0 = npa2.build_full_L(11, par, old_x, 0, 0)
    evM = np.linalg.eigvalsh(0.5 * (M2 + M2.conj().T))
    pos = np.clip(evM, 0.0, None)
    pos_sorted = np.sort(pos)[::-1]
    lam = pos_sorted[:r].copy()
    lam[lam <= 0] = 1e-300
    Efull = np.linalg.eigh(0.5 * (M2 + M2.conj().T))[1]
    order = np.argsort(np.linalg.eigvalsh(0.5 * (M2 + M2.conj().T)))[::-1]
    Efull = Efull[:, order]
    E = Efull[:, :r]
    Bmat = L0 @ E
    inv_sqrt = 1.0 / np.sqrt(lam)
    VERT = c7sq_mod.VERT
    NV = 49

    def G_at(itarget, utarget):
        newidx = np.zeros(1 + 11 * NV, dtype=int)
        newidx[0] = 0
        pi = list(range(11))
        if itarget != 0:
            pi[0], pi[itarget] = itarget, 0
        ux, uy = VERT[utarget]
        for i2 in range(11):
            for u2, (a, b) in enumerate(VERT):
                vv = ((a + ux) % 7, (b + uy) % 7)
                newidx[1 + i2 * NV + u2] = 1 + pi[i2] * NV + c7sq_mod.VERT.index(vv)
        return (E[newidx].T @ Bmat[newidx]) * inv_sqrt[:, None] * inv_sqrt[None, :]

    Gs = np.zeros((11, 49, r, r), dtype=np.complex128)
    for i in range(11):
        for u in range(49):
            Gs[i, u] = G_at(i, u)
    herm = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
    evG = np.linalg.eigvalsh(0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2)))))
    mineig = float(np.min(evG))
    Hs = Gs.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    TrH = float(np.trace(H0).real)
    if not np.isfinite(TrH) or TrH <= 0:
        return {"r": r, "error": "nonpositive TrH", "TrH": TrH}
    rho = H0 / TrH
    betas = Gs / TrH
    out = {
        "r": int(r),
        "M2_min_eig": float(evM[-1]),
        "L0_min_eig": float(np.linalg.eigvalsh(0.5 * (L0 + L0.conj().T))[0]),
        "lam_top": [float(lam[0]), float(lam[min(r - 1, len(lam) - 1)])],
        "G_hermiticity_max": herm,
        "G_min_eig": mineig,
        "rho_min_eig": float(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))[0]),
        "beta_min_eig": float(np.min(np.linalg.eigvalsh(
            0.5 * (betas + np.conj(np.transpose(betas, (0, 1, 3, 2))))))),
        "TrH": TrH,
    }
    # official verify_ensemble for moderate ranks (bounded CPU cost)
    if r <= 36:
        v = c7sq_mod.verify_ensemble(rho, betas)
        out["official"] = {k: v[k] for k in (
            "residual_metric", "cross_product_fro_max", "sum_residual",
            "min_eig_rho", "min_eig_beta", "feasible_numeric_1e-12")}
    # fast vectorised cross residual only for small/moderate ranks
    if r <= 25:
        maxfro = 0.0
        for si in range(9):
            idx = S.SHIDX[si]
            for i in range(11):
                for j in range(i + 1, 11):
                    P = np.matmul(betas[i], betas[j][idx])     # (49,r,r)
                    mx = float(np.max(np.linalg.norm(P.reshape(49, -1), axis=1)))
                    if mx > maxfro:
                        maxfro = mx
        out["fast_cross_fro_max"] = maxfro
    else:
        out["fast_cross_fro_max"] = None
    out["fast_residual_proxy"] = max(
        out["fast_cross_fro_max"] or 0.0,
        out["official"]["sum_residual"] if "official" in out else 0.0)
    return out, rho, betas


def main():
    t0 = time.time()
    R_blocks = []
    with np.load(MODEL / "VQ_blocks_rowmajor.npz") as z:
        for k in range(10):
            R_blocks.append(np.asarray(z[f"R{k}"], dtype=np.float64))
    meta = json.load(open(MODEL / "VQ_blocks_meta.json"))
    meta_blocks = meta["blocks"]
    assert len(R_blocks) == 10 == len(meta_blocks)

    points = {}
    xvq = np.load(POD1_R1 / "scs_vq_x.npz")["x"].astype(np.float64)
    points["scs_vq_x"] = xvq
    xaug = np.load(POD1_R1 / "scs_aug_x.npz")["x"].astype(np.float64)
    points["scs_aug_x"] = xaug
    try:
        xprobe, tshape = reconstruct_probe_x()
        points["scs_probe_x_full"] = xprobe
    except Exception as exc:  # noqa: BLE001
        print("probe reconstruction failed:", exc)
        tshape = None

    evals = {}
    for name, x in points.items():
        e = eval_vq_blocks(x, R_blocks, meta_blocks)
        e["p"] = float(x[0])
        e["x_l2"] = float(np.linalg.norm(x))
        e["x_len"] = int(len(x))
        evals[name] = e
        print(f"{name}: p={e['p']:.8e} x_l2={e['x_l2']:.6e} "
              f"VQ_union_min_eig={e['union_min_eig']:.6e}", flush=True)
        for b in e["blocks"]:
            print(f"   VQ:{b['name']:8s} min_eig={b['min_eig']:.6e} "
                  f"max_eig={b['max_eig']:.6e}", flush=True)

    # GNS extraction from the VQ-SCS point and the old augmented point (control)
    npa2 = load_mod("npa2_sdp_round2_w19", NPA2_PATH)
    par = npa2.build_parameterization(11)
    gns = {}
    for pname in ("scs_vq_x", "scs_aug_x"):
        if pname not in points:
            continue
        old_x = points[pname][:392]
        gns[pname] = {}
        for r in ((11, 16, 25, 36) if pname == 'scs_vq_x' else (36,)):
            tt = time.time()
            try:
                res = gns_from_old_x(old_x, r, npa2, par, c7sq)
                if isinstance(res, tuple):
                    rec, rho, betas = res
                    if True:
                        np.savez(ARRAYS / f"gns_{pname}_r{r}.npz",
                                 rho=rho.astype(np.complex128),
                                 betas=betas.astype(np.complex128))
                    rec["seconds"] = time.time() - tt
                    gns[pname][str(r)] = rec
                    fv = rec.get("fast_cross_fro_max")
                    fv = float("nan") if fv is None else float(fv)
                    rv = rec.get("official", {}).get("residual_metric", fv)
                    gm = rec.get("G_min_eig")
                    rm = rec.get("rho_min_eig")
                    gm = float("nan") if gm is None else float(gm)
                    rm = float("nan") if rm is None else float(rm)
                    print(f"GNS {pname} r={r}: G_min_eig={gm:.3e} "
                          f"rho_min={rm:.3e} resid={fv:.3e} "
                          f"fastmax={fv:.3e} ({rec['seconds']:.2f}s)",
                          flush=True)
                else:
                    gns[pname][str(r)] = res
            except Exception as exc:  # noqa: BLE001
                import traceback
                traceback.print_exc()
                gns[pname][str(r)] = {"r": r, "error": type(exc).__name__ + ": " + str(exc)}

    out = {
        "agent": "qd-p2-w19", "pod": "pod2_vq_model_cert",
        "task": "evaluate K_V blocks on Pod1 pseudo-moment points + GNS extraction",
        "status": "diagnostic_only",
        "vq_blocks_meta": {"n_blocks": 10, "total_rows": int(sum(B.shape[0] for B in R_blocks))},
        "T_shape": tshape,
        "pod1_reported_reference": {
            "vq_blocks_at_scs_union_min_eig": -0.042622297525739636,
            "scs_probe_p": 0.020405447160986193,
            "scs_vq_p": 0.00016973879645575465,
            "scs_vq_min_psd_eig": -1.2767528853957488e-05,
        },
        "vq_block_eval": evals,
        "gns_extraction": gns,
        "seconds": time.time() - t0,
        "no_certificate_note": ("SCS points are inaccurate diagnostics; no point is exactly "
                                "K_V-feasible; GNS arrays are numerical near-candidates only."),
    }
    S.write_json(OUT / "vq_eval_gns.json", out)
    print("wrote", OUT / "vq_eval_gns.json", "in", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
