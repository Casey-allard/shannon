#!/usr/bin/env python3
"""Round-2 w12 (4): sanity-check the exported VQ blocks and reduction.

1. Verify the corrected model files (hashes vs VQ_MODEL_SHA256.json) and that the
   VQ rows of VQ_full_Apsd_rowmajor.npz are -R (so slack b-Ax = +svec(K_V) >=0).
2. Independently evaluate the FULL 1080x1080 K_V(x) from the moment definitions at
   random x in R^4957 and compare its spectrum with the weighted union of the 10
   symmetry-reduced VQ blocks (row-major svec reconstruction).
3. Check Hermiticity and min eigen of the full K_V(x); check that the reduction is
   an exact isotypic block diagonalization (max sorted-eigenvalue error).

Writes only outputs/check_vq_reduction.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
VQ = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq"
MODEL = VQ / "model"
PRIOR_W06 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/scripts"
sys.path.insert(0, str(PRIOR_W06))
import clique_localizers as CL  # noqa: E402


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def svec_to_mat_rowmajor(v, d):
    M = np.zeros((d, d))
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def full_kv_from_x(m, x, orb, layout, funcs):
    """Build full 2D x 2D K_V(x) from a reduced parameter vector x (dim 1+mN)."""
    nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    x = np.asarray(x, dtype=float)
    xold = x[:nold]
    M = m * 49
    D = 1 + M
    scal = {k: complex(np.asarray(funcs[k]) @ xold) for k in
            ("cH2", "cHA", "cA2", "cH2A")}
    cHA1V_v = funcs["cHA1_rel"][0] + (m - 1.0) * funcs["cHA1_rel"][1]  # (49,nold)
    cAH1V_v = funcs["cAH1_rel"][0] + (m - 1.0) * funcs["cAH1_rel"][1]
    cAA1V_v = funcs["cAA1_rel"][0] + (m - 1.0) * funcs["cAA1_rel"][1]
    vert = orb["vert"]
    cHA1V_site = (cHA1V_v @ xold)[vert]
    cAH1V_site = (cAH1V_v @ xold)[vert]
    cAA1V_site = (cAA1V_v @ xold)[vert]

    # new variable values per orbit
    xX = x[offX:offX + nX]
    Xmat = xX[orb["orbX"]].astype(float)
    nte = orb["nte"]
    tvals = np.zeros(nte, dtype=complex)
    evals = np.zeros(nte, dtype=complex)
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        tvals[o] = v
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        evals[o] = v
    msg = orb["msg"]
    vpair = orb["vpair"]
    vsite = vert
    # T_V/E_V per site pair via the interface category formula
    vp_pairs = vpair[np.ix_(vsite, vsite)]  # (M,M) in 0..324
    same = (msg[:, None] == msg[None, :])
    t0 = tvals[0 * 325:1 * 325]; t1 = tvals[1 * 325:2 * 325]
    t2 = tvals[2 * 325:3 * 325]; t3 = tvals[3 * 325:4 * 325]; t4 = tvals[4 * 325:5 * 325]
    e0 = evals[0 * 325:1 * 325]; e1 = evals[1 * 325:2 * 325]
    e2 = evals[2 * 325:3 * 325]; e3 = evals[3 * 325:4 * 325]; e4 = evals[4 * 325:5 * 325]
    s_val = (t0[vp_pairs] + (m - 1) * t3[vp_pairs])
    d_val = (t1[vp_pairs] + t2[vp_pairs] + (m - 2) * t4[vp_pairs])
    T_V = np.where(same, s_val, d_val)
    s_e = (e0[vp_pairs] + (m - 1) * e3[vp_pairs])
    d_e = (e1[vp_pairs] + e2[vp_pairs] + (m - 2) * e4[vp_pairs])
    E_V = np.where(same, s_e, d_e)

    HH = np.zeros((D, D), dtype=complex)
    HA = np.zeros((D, D), dtype=complex)
    AA = np.zeros((D, D), dtype=complex)
    HH[0, 0] = scal["cH2"]
    HA[0, 0] = m * scal["cHA"]
    AA[0, 0] = m * scal["cA2"]
    HH[0, 1:] = scal["cH2A"]
    HH[1:, 0] = np.conj(scal["cH2A"])
    HH[1:, 1:] = Xmat
    HA[0, 1:] = cHA1V_site
    HA[1:, 0] = cAH1V_site
    HA[1:, 1:] = T_V
    AA[0, 1:] = cAA1V_site
    AA[1:, 0] = np.conj(cAA1V_site)
    AA[1:, 1:] = E_V
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    herm = float(np.max(np.abs(K - K.conj().T)))
    return K, {"hermiticity_err": herm, "D": D}


def main():
    t0 = time.time()
    res = {"agent": "qd-p1-w12", "check": "VQ model sign + full-vs-reduced K_V validation"}

    # ---- 1. hashes & sign of VQ rows ----
    manifest = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    hashes = {}
    for fn in ["VQ_full_Apsd_rowmajor.npz", "VQ_red4208_Apsd_rowmajor.npz",
               "VQ_full_Apsd_colmajor.npz", "VQ_red4208_Apsd_colmajor.npz",
               "VQ_full_Aeq749.npz", "VQ_full_Aineq44.npz", "VQ_T_4208_float.npz",
               "VQ_blocks_rowmajor.npz"]:
        actual = sha_file(MODEL / fn)
        expected = manifest["files"].get(fn, manifest.get("extra_files", {}).get(fn, {})).get("sha256")
        hashes[fn] = {"actual": actual, "expected": expected, "match": actual == expected}
    res["file_hashes"] = hashes

    A = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    V = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    Vcat = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    A_vq = A[19496:,:]
    rng_sign = np.random.default_rng(7)
    probes = []
    for _ in range(3):
        u = rng_sign.normal(size=A.shape[1])
        num = float(np.max(np.abs((A_vq @ u) + (Vcat @ u))))
        den = float(np.max(np.abs(Vcat @ u))) + 1e-300
        probes.append({"abs_err_minus_R": num, "rel_err": num / den})
    res["vq_rows_sign_check"] = {
        "A_vq_shape": list(A_vq.shape), "Vcat_shape": list(Vcat.shape),
        "probes": probes,
        "conclusion": ("A_vq = -R_V (VQ rows negative of R) so slack b - A x = +svec(K_V(x)) >= 0"
                       if all(p["rel_err"] < 1e-12 for p in probes) else "SIGN MISMATCH"),
    }
    print("[sign]", res["vq_rows_sign_check"]["conclusion"], probes[0]["rel_err"], flush=True)

    # ---- 2. full vs reduced K_V at random x ----
    m = 11
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    npar = layout["npar"]
    meta_files = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    dims = meta_files["dims"][22:]  # last 10 are VQ
    copies = []
    for g in groups:
        cop = g["dimrho"] * (1 if g["sector"] == "triv" else (m - 2))
        copies.append(int(cop))
    res["reduced_block_info"] = {
        "dims_vq": dims, "copies_vq": copies,
        "weighted_dim_sum": int(sum(d * c for d, c in zip(dims, copies))),
    }
    trials = []
    rng = np.random.default_rng(123456)
    for trial in range(2):
        x = rng.normal(size=npar) * 0.5
        K, info = full_kv_from_x(m, x, orb, layout, funcs)
        ev_full = np.linalg.eigvalsh(0.5 * (K + K.conj().T))
        # reduced blocks
        ev_red = []
        block_mins = {}
        for k in range(10):
            Rk = V[f"R{k}"].astype(np.float64)
            v = Rk @ x
            Mk = svec_to_mat_rowmajor(v, dims[k])
            evk = np.linalg.eigvalsh(0.5 * (Mk + Mk.T))
            block_mins[k] = float(evk[0])
            ev_red.extend(list(evk) * copies[k])
        ev_red = np.sort(np.array(ev_red))
        full_dup = np.sort(np.repeat(ev_full, 2))  # realified spectrum doubles complex eigs
        assert len(ev_red) == len(full_dup), (len(ev_red), len(full_dup))
        spec_err = float(np.max(np.abs(ev_red - full_dup)))
        trials.append({
            "trial": trial,
            "K_dim_complex": int(K.shape[0]),
            "hermiticity_err": info["hermiticity_err"],
            "full_min_eig": float(ev_full[0]),
            "full_max_eig": float(ev_full[-1]),
            "union_reduced_min_eig": float(ev_red[0]),
            "union_reduced_max_eig": float(ev_red[-1]),
            "n_eig_red": int(len(ev_red)),
            "spectrum_max_abs_err": spec_err,
            "block_min_eigs": block_mins,
        })
        print(f"[trial {trial}] full min {ev_full[0]:.6g} red min {ev_red[0]:.6g} spec_err {spec_err:.3e}", flush=True)
    res["reduction_trials_random_x"] = trials
    res["elapsed_s"] = time.time() - t0
    (OUT / "check_vq_reduction.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("wrote", OUT / "check_vq_reduction.json")


if __name__ == "__main__":
    main()
