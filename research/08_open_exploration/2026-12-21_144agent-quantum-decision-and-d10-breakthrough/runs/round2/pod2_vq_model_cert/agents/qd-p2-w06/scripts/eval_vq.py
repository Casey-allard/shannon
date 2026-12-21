#!/usr/bin/env python3
"""Independent evaluation of the V_Q Gram localizer K_V on the Round-1 SCS points.

Inputs (all read-only):
  * runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/scs_probe_x.npz
        (reduced x, 4378) + reduction_map.npz (T: 4957x4378) -> x_full
  * runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/scs_vq_x.npz (full x, 4957)
  * runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks.npz
        (Round-1 published R0..R9 with R_k x = svec(K_V block_k(x)))
  * prior w06 m11 SDP export (old 22 PSD blocks, equalities, inequalities)
  * runs/round2/pod1_quantum_upper_vq/model/ (checked for sign/hashes; may be
        mid-rewrite by Pod1 while this script runs)
  * prior w06 clique_localizers.py (definitions, orbit/layout helpers only)

Independent full-space construction (1080x1080 complex Hermitian):
  K_0 = [[L_H2, L_{H A_0(Q0)}], [L_{A_0(Q0) H}, L_{A_0(Q0)^2}]]
  K_V = [[L_H2, L_{H V_Q}],     [L_{V_Q H},     L_{V_Q^2}]],
        V_Q = sum_i B_i(Q0), B_i(Q0)=sum_{u in Q0} A_i^u.

All output files are written under this agent's outputs/ only.
"""
from __future__ import annotations

import os
import sys
import json
import time
import hashlib
from pathlib import Path

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_k, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
R1POD1 = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
R2MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
PRIOR_UPPER = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
PRIOR_EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"

sys.path.insert(0, str(PRIOR_UPPER))
import clique_localizers as CL  # noqa: E402


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_array(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.tobytes()).hexdigest()


def build_all():
    t0 = time.time()
    m = 11
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    print("setup orbits/layout/funcs/groups %.1fs npar=%d nold=%d" %
          (time.time() - t0, layout["npar"], layout["nold"]), flush=True)
    return m, orb, layout, funcs, groups


def eval_old_vals(x, layout, funcs):
    nold = layout["nold"]
    xold = np.asarray(x[:nold], dtype=np.float64)
    return {
        "cH2": complex(funcs["cH2"] @ xold),
        "cHA": complex(funcs["cHA"] @ xold),
        "cA2": complex(funcs["cA2"] @ xold),
        "cH2A": complex(funcs["cH2A"] @ xold),
        "cAA1": funcs["cAA1_site"] @ xold,
        "cHA1": funcs["cHA1_site"] @ xold,
        "cAH1": funcs["cAH1_site"] @ xold,
    }


def matrix_vals(x, layout, orb):
    offX = layout["offset_X"]
    xX = np.asarray(x[offX:offX + layout["nX"]], dtype=np.float64)
    Xmat = xX[orb["orbX"]]
    evals = np.zeros(orb["nte"], dtype=complex)
    tvals = np.zeros(orb["nte"], dtype=complex)
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        evals[o] = v
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        tvals[o] = v
    return Xmat, evals[orb["orbTE"]], tvals[orb["orbTE"]], evals, tvals


def build_K_full(vals, Xmat, Emat, Tmat, m, orb, layout):
    """Full K_0 (representative message 0) from generic K_i formula."""
    D = 1 + orb["M"]
    HH = np.empty((D, D), dtype=complex)
    HA = np.empty((D, D), dtype=complex)
    AA = np.empty((D, D), dtype=complex)
    HH[0, 0] = vals["cH2"]
    HA[0, 0] = vals["cHA"]
    AA[0, 0] = vals["cA2"]
    HH[0, 1:] = vals["cH2A"]
    HH[1:, 0] = np.conj(vals["cH2A"])
    HH[1:, 1:] = Xmat
    HA[0, 1:] = vals["cHA1"]
    HA[1:, 0] = vals["cAH1"]
    HA[1:, 1:] = Tmat
    AA[0, 1:] = vals["cAA1"]
    AA[1:, 0] = np.conj(vals["cAA1"])
    AA[1:, 1:] = Emat
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    return K, HH, HA, AA


def build_KV_full(x, m, orb, layout, funcs, Xmat, Emat, Tmat, vals):
    """Full 1080x1080 K_V from V_Q = sum_i B_i(Q0) definitions."""
    M = orb["M"]  # 539 sites
    D = 1 + M    # 540 words
    nold = layout["nold"]
    xold = np.asarray(x[:nold], dtype=np.float64)
    vert = orb["vert"]
    msg = orb["msg"]
    vpair = orb["vpair"]
    cHA_v = m * vals["cHA"]
    cA2_v = m * vals["cA2"]
    vHA1 = (funcs["cHA1_rel"][0] + (m - 1) * funcs["cHA1_rel"][1]) @ xold
    vAH1 = (funcs["cAH1_rel"][0] + (m - 1) * funcs["cAH1_rel"][1]) @ xold
    vAA1 = (funcs["cAA1_rel"][0] + (m - 1) * funcs["cAA1_rel"][1]) @ xold
    HA1 = vHA1[vert]
    AH1 = vAH1[vert]
    AA1 = vAA1[vert]
    et = np.zeros(orb["nte"], dtype=complex)
    ee = np.zeros(orb["nte"], dtype=complex)
    for o, plist in layout["T_param"].items():
        et[o] = sum(coef * x[pidx] for pidx, coef in plist)
    for o, plist in layout["E_param"].items():
        ee[o] = sum(coef * x[pidx] for pidx, coef in plist)
    ms = msg[:, None] * np.ones((1, M), dtype=int)
    mt = np.ones((M, 1), dtype=int) * msg[None, :]
    vp = vpair[np.ix_(vert, vert)]
    same = (ms == mt)
    cat = [c * 325 + vp for c in range(5)]
    t_rel = np.where(same, et[cat[0]] + (m - 1) * et[cat[3]],
                     et[cat[1]] + et[cat[2]] + (m - 2) * et[cat[4]])
    e_rel = np.where(same, ee[cat[0]] + (m - 1) * ee[cat[3]],
                     ee[cat[1]] + ee[cat[2]] + (m - 2) * ee[cat[4]])
    HH = np.empty((D, D), dtype=complex)
    HAV = np.empty((D, D), dtype=complex)
    AAV = np.empty((D, D), dtype=complex)
    HH[0, 0] = vals["cH2"]
    HH[0, 1:] = vals["cH2A"]
    HH[1:, 0] = np.conj(vals["cH2A"])
    HH[1:, 1:] = Xmat
    HAV[0, 0] = cHA_v
    HAV[0, 1:] = HA1
    HAV[1:, 0] = AH1
    HAV[1:, 1:] = t_rel
    AAV[0, 0] = cA2_v
    AAV[0, 1:] = AA1
    AAV[1:, 0] = np.conj(AA1)
    AAV[1:, 1:] = e_rel
    KV = np.block([[HH, HAV], [HAV.conj().T, AAV]])
    return KV, HH, HAV, AAV, {
        "t_rel_herm_err": float(np.max(np.abs(t_rel - t_rel.conj().T))),
        "e_rel_herm_err": float(np.max(np.abs(e_rel - e_rel.conj().T))),
        "HAV_herm_err": float(np.max(np.abs(HAV - HAV.conj().T))),
        "AAV_herm_err": float(np.max(np.abs(AAV - AAV.conj().T))),
    }


def svec_to_real_sym(v, d):
    Mr = np.zeros((d, d), dtype=np.float64)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            Mr[i, j] = val
            Mr[j, i] = val
            r += 1
    return Mr


def realified_to_complex(Mr):
    d = Mr.shape[0]
    nc = d // 2
    B = Mr[:nc, :nc] + 1j * Mr[nc:, :nc]
    return B, float(np.max(np.abs(B - B.conj().T)))


def block_record(index, label, dim_realified, Mr, is_complex_realified):
    rec = {"index": int(index), "label": label, "dim_realified": int(dim_realified)}
    if is_complex_realified:
        B, herr = realified_to_complex(Mr)
        ev = np.linalg.eigvalsh(0.5 * (B + B.conj().T))
        rec.update({"complex_dim": int(B.shape[0]), "complex_matrix": B,
                    "hermiticity_err": herr, "eigvals": ev,
                    "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                    "n_neg_1e-6": int(np.sum(ev < -1e-6)),
                    "n_neg_1e-8": int(np.sum(ev < -1e-8)),
                    "n_neg_1e-10": int(np.sum(ev < -1e-10)),
                    "n_neg_0": int(np.sum(ev < 0.0))})
    else:
        ev = np.linalg.eigvalsh(0.5 * (Mr + Mr.T))
        rec.update({"complex_dim": None, "complex_matrix": Mr,
                    "hermiticity_err": float(np.max(np.abs(Mr - Mr.T))),
                    "eigvals": ev, "min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                    "n_neg_1e-6": int(np.sum(ev < -1e-6)),
                    "n_neg_1e-8": int(np.sum(ev < -1e-8)),
                    "n_neg_1e-10": int(np.sum(ev < -1e-10)),
                    "n_neg_0": int(np.sum(ev < 0.0))})
    return rec


def load_round1_vq():
    """Round-1 published VQ blocks: R_k x = svec(K_V block k(x)), row-major sqrt2."""
    meta = json.loads((R1POD1 / "outputs/vq_blocks_meta.json").read_text())
    blocks = meta["blocks"]
    z = np.load(R1POD1 / "outputs/vq_blocks.npz")
    Rs = [np.asarray(z["R%d" % k], dtype=np.float64) for k in range(len(blocks))]
    for k, bl in enumerate(blocks):
        assert Rs[k].shape == (bl["rows"], 4957), (k, Rs[k].shape, bl)
    return blocks, Rs


def reconstruct_vq_round1(x, vmeta, Rs):
    recs = []
    for k, bl in enumerate(vmeta):
        d = int(bl["nreal"])
        v = Rs[k] @ x
        Mr = svec_to_real_sym(v, d)
        rec = block_record(22 + k, "VQ:" + bl["name"], d, Mr, True)
        rec["nreal"] = d
        rec["rows"] = int(bl["rows"])
        recs.append(rec)
    return recs


def _sparse_from_npz(path):
    with np.load(path, allow_pickle=False) as z:
        fmt = z["format"].item() if z["format"].ndim == 0 else str(z["format"])
        if isinstance(fmt, bytes):
            fmt = fmt.decode()
        shape = tuple(int(v) for v in z["shape"])
        cls = sp.csc_matrix if fmt == "csc" else sp.csr_matrix
        return cls((z["data"], z["indices"], z["indptr"]), shape=shape)


def load_old_model():
    """Prior w06 m11 export: 22 old PSD blocks + 53 eq + 44 ineq rows."""
    with open(PRIOR_EXP / "block_metadata.json") as f:
        meta = json.load(f)
    A = _sparse_from_npz(PRIOR_EXP / "A.npz")
    b = np.load(PRIOR_EXP / "b.npy")
    q = np.load(PRIOR_EXP / "q.npy")
    psd = meta["psd_meta"]
    psd_end = sum(int(p["row_count"]) for p in psd)
    neq = int(meta["n_zero_rows"])
    nineq = int(meta["n_nonneg_rows"])
    return meta, A, b, q, psd, psd_end, neq, nineq


def reconstruct_old_blocks(x, meta, A, b, psd, psd_end):
    # svec(B_k(x)) = b_psd - A_psd x  (A stores -R, b constant part)
    bpsd = b[:psd_end]
    v = bpsd - A[:psd_end] @ x
    recs = []
    off = 0
    for k, p in enumerate(psd):
        d = int(p["nreal"])
        cnt = int(p["row_count"])
        Mr = svec_to_real_sym(v[off:off + cnt], d)
        label = p["label"]
        is_cplx = label.startswith("clique_K:")
        recs.append(block_record(k, label, d, Mr, is_cplx))
        off += cnt
    assert off == psd_end
    return recs


def spectrum_compare(full_eigs, canonical_blocks, group_meta):
    all_eigs = []
    details = []
    for rec, g in zip(canonical_blocks, group_meta):
        copies = int(g["copies"])
        ev = np.asarray(rec["eigvals"], dtype=float)
        all_eigs.append(np.repeat(ev, copies))
        details.append({
            "label": rec["label"], "complex_dim": int(len(ev)),
            "copies": copies, "min_eig": rec["min_eig"],
            "n_neg_1e-6": rec["n_neg_1e-6"],
            "n_neg_1e-8": rec["n_neg_1e-8"],
            "n_neg_1e-10": rec["n_neg_1e-10"],
            "n_neg_0": rec["n_neg_0"],
        })
    cat = np.sort(np.concatenate(all_eigs))
    full = np.sort(np.asarray(full_eigs, dtype=float))
    out = {"full_dim": int(len(full)), "canonical_dim": int(len(cat)),
           "max_abs_eig_diff": float(np.max(np.abs(full - cat))) if len(full) == len(cat) else None,
           "full_min_eig": float(full[0]), "canonical_min_eig": float(cat[0]),
           "blocks": details}
    return out, cat


def main():
    t_start = time.time()
    m, orb, layout, funcs, groups = build_all()
    # check new-model files (Pod1 may be mid-rewrite)
    model_info = {
        "model_dir": str(R2MODEL),
        "files": {},
        "sha_manifest_present": (R2MODEL / "VQ_MODEL_SHA256.json").exists(),
    }
    try:
        with open(R2MODEL / "VQ_MODEL_SHA256.json") as f:
            man = json.load(f)
        model_info["manifest_exported_utc"] = man.get("exported_utc")
        model_info["manifest_declared_psd_dims"] = man.get("psd_dims")
        for fn, decl in man.get("files", {}).items():
            p = R2MODEL / fn
            if p.exists():
                h = sha256_file(p)
                model_info["files"][fn] = {
                    "sha256_on_disk": h, "sha256_declared": decl.get("sha256"),
                    "bytes": p.stat().st_size,
                    "matches_manifest": (h == decl.get("sha256")),
                }
    except Exception as e:
        model_info["manifest_error"] = repr(e)

    vmeta, Rs = load_round1_vq()
    old_meta, Aold, bold, qold, old_psd, psd_end, old_neq, old_nineq = load_old_model()

    # load the two points
    rm = np.load(R1POD1 / "outputs/reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                      shape=tuple(int(v) for v in rm["T_shape"]))
    with np.load(R1POD1 / "outputs/scs_probe_x.npz") as z:
        xr = np.asarray(z["x"], dtype=np.float64)
    x_probe = np.asarray(T @ xr).ravel()
    with np.load(R1POD1 / "outputs/scs_vq_x.npz") as z:
        x_vq = np.asarray(z["x"], dtype=np.float64)
    assert x_probe.shape == (4957,) and x_vq.shape == (4957,)
    print("x_probe[p=%.12g] x_vq[p=%.12g]" % (x_probe[0], x_vq[0]), flush=True)

    probe_ref = json.loads((R1POD1 / "outputs/scs_probe.json").read_text())
    vq_ref = json.loads((R1POD1 / "outputs/scs_vq_probe.json").read_text())
    vq_blocks_at_ref = json.loads((R1POD1 / "outputs/vq_blocks_at_scs.json").read_text())
    vq_probe_ref = json.loads((R1POD1 / "outputs/vq_block_probe.json").read_text())

    # group metadata aligned to VQ block order
    group_meta = []
    for g in groups:
        group_meta.append({
            "label": g["name"] + "_" + g["sector"],
            "dimrho": int(g["dimrho"]), "sector": g["sector"],
            "copies": int(g["dimrho"] * (1 if g["sector"] == "triv" else (m - 2))),
            "b": int(g["b"])})
    assert [bl["name"] for bl in vmeta] == [g["label"] for g in group_meta], \
        ([bl["name"] for bl in vmeta], group_meta)

    # optional: load new model equalities / inequalities / VQ rows for sign check
    def opt_load(name):
        p = R2MODEL / name
        try:
            return _sparse_from_npz(p)
        except Exception as e:
            return {"error": repr(e)}
    Aeq749 = opt_load("VQ_full_Aeq749.npz")
    Aeq793 = opt_load("VQ_full_Aeq793_all.npz")
    Aineq_new = opt_load("VQ_full_Aineq44.npz")
    bineq_new = np.load(R2MODEL / "VQ_full_bineq.npy") if (R2MODEL / "VQ_full_bineq.npy").exists() else None

    # sign determination for new model VQ rows vs round1 R_k, using x_probe
    model_sign = {"tested_on": "scs_probe_x", "blocks": []}
    if not isinstance(Aeq749, dict) and "VQ_full_Apsd_rowmajor.npz" in model_info.get("files", {}):
        try:
            Apsd_new = _sparse_from_npz(R2MODEL / "VQ_full_Apsd_rowmajor.npz")
            # rows of 32 blocks: identify VQ rows as the last 13552 rows
            total = Apsd_new.shape[0]
            vq_start = total - 13552
            off = vq_start
            for k, bl in enumerate(vmeta):
                cnt = int(bl["rows"])
                arows = Apsd_new[off:off + cnt] @ x_probe
                rk = Rs[k] @ x_probe
                model_sign["blocks"].append({
                    "k": k, "name": bl["name"],
                    "maxabs_Ax_minus_Rx": float(np.max(np.abs(arows - rk))),
                    "maxabs_Ax_plus_Rx": float(np.max(np.abs(arows + rk))),
                    "sign": ("A=+R (slack=-K_V -> enforces K_V<=0)" if
                             np.max(np.abs(arows - rk)) < np.max(np.abs(arows + rk)) else
                             "A=-R (slack=+K_V -> correct)"),
                })
                off += cnt
        except Exception as e:
            model_sign["error"] = repr(e)
    model_info["vq_row_sign_check"] = model_sign

    results = {
        "agent": "qd-p2-w06", "pod": "pod2_vq_model_cert",
        "assignment": "Independent evaluation of K_V on round-1 SCS candidates",
        "generated_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "inputs": {
            "scs_probe_x": {"path": str(R1POD1 / "outputs/scs_probe_x.npz"),
                            "sha256": sha256_file(R1POD1 / "outputs/scs_probe_x.npz"),
                            "x_reduced_shape": list(xr.shape),
                            "reconstructed_x_full_sha256": sha256_array(x_probe)},
            "reduction_map": {"path": str(R1POD1 / "outputs/reduction_map.npz"),
                              "sha256": sha256_file(R1POD1 / "outputs/reduction_map.npz"),
                              "T_shape": [int(T.shape[0]), int(T.shape[1])]},
            "scs_vq_x": {"path": str(R1POD1 / "outputs/scs_vq_x.npz"),
                         "sha256": sha256_file(R1POD1 / "outputs/scs_vq_x.npz"),
                         "x_shape": list(x_vq.shape),
                         "x_full_sha256": sha256_array(x_vq)},
            "round1_vq_blocks": {"path": str(R1POD1 / "outputs/vq_blocks.npz"),
                                 "sha256": sha256_file(R1POD1 / "outputs/vq_blocks.npz")},
            "prior_old_export": {"path": str(PRIOR_EXP / "A.npz"),
                                 "sha256": sha256_file(PRIOR_EXP / "A.npz")},
            "new_model": model_info,
        },
        "reported_round1": {
            "scs_probe_p": float(probe_ref.get("p", x_probe[0])),
            "vq_block_probe": vq_probe_ref,
            "vq_blocks_at_scs": vq_blocks_at_ref,
            "scs_probe_summary": {k: probe_ref.get(k) for k in
                                  ["p", "pobj", "dobj", "eq_resid", "ineq_viol",
                                   "min_psd_eig", "iters", "status"]},
            "scs_vq_probe": {k: vq_ref.get(k) for k in
                             ["p", "pobj", "dobj", "aug_eq_max", "ineq_viol",
                              "min_psd_eig", "iters", "status"]},
        },
        "points": {},
    }

    for tag, x in [("scs_probe_x", x_probe), ("scs_vq_x", x_vq)]:
        print("\n=== evaluating", tag, "===", flush=True)
        t0 = time.time()
        p = float(x[0])
        vals = eval_old_vals(x, layout, funcs)
        Xmat, Emat, Tmat, evals, tvals = matrix_vals(x, layout, orb)
        K0, HH0, HA0, AA0 = build_K_full(vals, Xmat, Emat, Tmat, m, orb, layout)
        KV, HHv, HAV, AAV, vmeta_chk = build_KV_full(
            x, m, orb, layout, funcs, Xmat, Emat, Tmat, vals)
        K0h = 0.5 * (K0 + K0.conj().T)
        KVh = 0.5 * (KV + KV.conj().T)
        herm0 = float(np.max(np.abs(K0 - K0.conj().T)))
        hermV = float(np.max(np.abs(KV - KV.conj().T)))
        ev0, v0 = np.linalg.eigh(K0h)
        evV, vV = np.linalg.eigh(KVh)
        lamV_min = float(evV[0])
        vecV = vV[:, 0]
        resV = float(np.linalg.norm(KVh @ vecV - lamV_min * vecV))
        D = 1 + orb["M"]
        vH = vecV[:D]
        vVpart = vecV[D:]
        nH = float(np.linalg.norm(vH) ** 2)
        nV = float(np.linalg.norm(vVpart) ** 2)
        rqH = float(np.real(np.vdot(vH, HHv @ vH)))
        rqV = float(np.real(np.vdot(vVpart, AAV @ vVpart)))
        cross = float(np.real(2 * np.vdot(vH, HAV @ vVpart)))
        negV = evV[evV < 0]
        spec = {
            "p": p,
            "K0": {
                "shape": list(K0.shape), "hermiticity_err": herm0,
                "min_eig": float(ev0[0]),
                "eigs_first5": [float(z) for z in ev0[:5]],
                "max_eig": float(ev0[-1]),
                "n_neg_1e-12": int(np.sum(ev0 < -1e-12)),
                "n_neg_1e-10": int(np.sum(ev0 < -1e-10)),
                "n_neg_1e-8": int(np.sum(ev0 < -1e-8)),
                "n_neg_1e-6": int(np.sum(ev0 < -1e-6)),
                "min_eigvec_residual": float(np.linalg.norm(K0h @ v0[:, 0] - ev0[0] * v0[:, 0])),
            },
            "KV": {
                "shape": list(KV.shape), "hermiticity_err": hermV,
                "min_eig": lamV_min, "max_eig": float(evV[-1]),
                "eig_next5": [float(z) for z in evV[1:6]],
                "n_neg_1e-12": int(np.sum(evV < -1e-12)),
                "n_neg_1e-10": int(np.sum(evV < -1e-10)),
                "n_neg_1e-8": int(np.sum(evV < -1e-8)),
                "n_neg_1e-6": int(np.sum(evV < -1e-6)),
                "n_neg_0": int(len(negV)),
                "sum_negative_eigs": float(np.sum(negV)),
                "most_negative_20": [float(z) for z in evV[:20]],
                "most_positive_10": [float(z) for z in evV[-10:]],
                "neg_eigs_below_1e-8": [float(z) for z in negV if z < -1e-8],
                "min_eigvec_residual": resV,
                "min_eigvec_H_norm2": nH,
                "min_eigvec_V_norm2": nV,
                "min_eigvec_Rayleigh_H_block": rqH,
                "min_eigvec_Rayleigh_V_block": rqV,
                "min_eigvec_Rayleigh_cross_term": cross,
                "min_eigvec_Rayleigh_sum_check": rqH + rqV + cross,
            },
            "KV_builder_checks": vmeta_chk,
            "KV_HH_equals_K0_HH_max_abs": float(np.max(np.abs(HHv - HH0))),
            "K_V_L_H2_min_eig": float(np.linalg.eigvalsh(0.5 * (HHv + HHv.conj().T))[0]),
            "K_V_L_VQ2_min_eig": float(np.linalg.eigvalsh(0.5 * (AAV + AAV.conj().T))[0]),
            "seconds_spectra": float(time.time() - t0),
        }
        # canonical blocks: old 22 from prior export; VQ 10 from round1 blocks
        old_recs = reconstruct_old_blocks(x, old_meta, Aold, bold, old_psd, psd_end)
        vq_recs = reconstruct_vq_round1(x, vmeta, Rs)
        all_recs = old_recs + vq_recs
        ck_blocks = old_recs[12:22]
        spec["clique_K_blocks_vs_full_K0"], _ = spectrum_compare(ev0, ck_blocks, group_meta)
        spec["VQ_blocks_vs_full_KV"], _ = spectrum_compare(evV, vq_recs, group_meta)
        block_summary = []
        for rec in all_recs:
            block_summary.append({k: rec[k] for k in [
                "index", "label", "dim_realified", "complex_dim",
                "hermiticity_err", "min_eig", "max_eig",
                "n_neg_1e-6", "n_neg_1e-8", "n_neg_1e-10", "n_neg_0"]})
        spec["all_32_blocks"] = block_summary
        # old model equalities/inequalities
        bpsd_old = bold[:psd_end]
        beq_old = bold[psd_end:psd_end + old_neq]
        bineq_old = bold[psd_end + old_neq:psd_end + old_neq + old_nineq]
        Aeq_old = Aold[psd_end:psd_end + old_neq]
        Aineq_old = Aold[psd_end + old_neq:psd_end + old_neq + old_nineq]
        old_eq_res = Aeq_old @ x - beq_old
        old_ineq_viol = np.maximum(Aineq_old @ x - bineq_old, 0.0)
        # tightened round1 augmented equalities
        augpath = R1POD1 / "outputs/A_aug_rows.npz"
        aug_info = {"path": str(augpath), "sha256": sha256_file(augpath)}
        if augpath.exists():
            try:
                Aaug = _sparse_from_npz(augpath)
                aug_info["shape"] = [int(Aaug.shape[0]), int(Aaug.shape[1])]
                aug_info["max_abs"] = float(np.max(np.abs(Aaug @ x)))
            except Exception as e:
                aug_info["error"] = repr(e)
        else:
            aug_info["error"] = "missing"
        psd_min = min(b["min_eig"] for b in block_summary)
        old_first12 = min(b["min_eig"] for b in block_summary[:12])
        old22_min = min(b["min_eig"] for b in block_summary[:22])
        ck_min = min(b["min_eig"] for b in block_summary[12:22])
        vq_min = min(b["min_eig"] for b in block_summary[22:32])
        mr = {
            "p": p,
            "old_model_Aeq53_max_abs": float(np.max(np.abs(old_eq_res))),
            "old_model_Aineq44_max_violation": float(np.max(old_ineq_viol)),
            "old_model_Aineq44_min_slack": float(np.min(bineq_old - Aineq_old @ x)),
            "round1_Aaug_rows_max_abs": aug_info,
            "min_psd_eig_all_32_blocks": float(psd_min),
            "min_psd_eig_old_12_blocks": float(old_first12),
            "min_psd_eig_old_22_blocks": float(old22_min),
            "min_psd_eig_clique_K_10_blocks": float(ck_min),
            "min_psd_eig_VQ_10_blocks": float(vq_min),
            "min_eig_full_K0": float(ev0[0]),
            "min_eig_full_KV": float(evV[0]),
            "max_eig_full_KV": float(evV[-1]),
            "p_from_q_objective": float(-np.dot(qold, x)),
            "p_cap_1_over_49": float(1.0 / 49.0),
            "x_l2": float(np.linalg.norm(x)),
        }
        # new model equalities/inequalities if readable
        if not isinstance(Aeq749, dict):
            mr["new_model_Aeq749_max_abs"] = float(np.max(np.abs(Aeq749 @ x)))
        else:
            mr["new_model_Aeq749_error"] = Aeq749["error"]
        if not isinstance(Aeq793, dict):
            mr["new_model_Aeq793_all_max_abs"] = float(np.max(np.abs(Aeq793 @ x)))
        else:
            mr["new_model_Aeq793_error"] = Aeq793["error"]
        if not isinstance(Aineq_new, dict) and bineq_new is not None:
            axineq = Aineq_new @ x
            mr["new_model_Aineq44_max_violation"] = float(np.max(np.maximum(axineq - bineq_new, 0.0)))
            mr["new_model_Aineq44_min_slack"] = float(np.min(bineq_new - axineq))
        spec["model_residuals"] = mr
        spec["VQ_block_negative_breakdown"] = [
            {k: b[k] for k in ["index", "label", "complex_dim", "min_eig",
                               "max_eig", "n_neg_1e-6", "n_neg_1e-8",
                               "n_neg_1e-10", "n_neg_0"]}
            for b in block_summary[22:32]]
        spec["clique_K_block_negative_breakdown"] = [
            {k: b[k] for k in ["index", "label", "complex_dim", "min_eig",
                               "max_eig", "n_neg_1e-6", "n_neg_1e-8",
                               "n_neg_1e-10", "n_neg_0"]}
            for b in block_summary[12:22]]
        spec["old_block_negative_breakdown"] = [
            {k: b[k] for k in ["index", "label", "min_eig", "max_eig",
                               "n_neg_1e-6", "n_neg_1e-8", "n_neg_0"]}
            for b in block_summary[:22]]
        results["points"][tag] = spec
        print("p=%.12g" % p)
        print("  full K0 min eig %.12e  n<-1e-8 %d" %
              (ev0[0], int(np.sum(ev0 < -1e-8))))
        print("  full KV min eig %.12e  max %.12e  n<-1e-8 %d  sumneg %.6e" %
              (lamV_min, evV[-1], int(np.sum(evV < -1e-8)), float(np.sum(negV))))
        print("  KV vs canonical VQ blocks maxdiff %.3e (full dim %d vs cat %d)" %
              (spec["VQ_blocks_vs_full_KV"]["max_abs_eig_diff"],
               spec["VQ_blocks_vs_full_KV"]["full_dim"],
               spec["VQ_blocks_vs_full_KV"]["canonical_dim"]))
        print("  K0 vs canonical clique_K blocks maxdiff %.3e" %
              spec["clique_K_blocks_vs_full_K0"]["max_abs_eig_diff"])
        print("  old-model residuals: eq53 %.3e ineqviol %.3e minPSDold22 %.3e old12 %.3e cliqueK %.3e VQ %.3e" %
              (mr["old_model_Aeq53_max_abs"], mr["old_model_Aineq44_max_violation"],
               mr["min_psd_eig_old_22_blocks"], mr["min_psd_eig_old_12_blocks"],
               mr["min_psd_eig_clique_K_10_blocks"], mr["min_psd_eig_VQ_10_blocks"]))
        print("  VQ block min eigs:", [(b["label"], round(b["min_eig"], 10),
              b["n_neg_1e-6"]) for b in spec["VQ_block_negative_breakdown"]])
        print("  sec %.1f" % (time.time() - t0), flush=True)
        np.savez_compressed(OUT / ("full_spectra_%s.npz" % tag),
                            KV=KV, K0=K0, eigvals_KV=evV, eigvec_min_KV=vecV,
                            eigvals_K0=ev0, eigvec_min_K0=v0[:, 0],
                            x_full=x, p=np.array([p]))
        bsave = {}
        for rec in all_recs:
            safe = rec["label"].replace(":", "_")
            bsave[safe] = rec["complex_matrix"]
        np.savez_compressed(OUT / ("canonical_blocks_%s.npz" % tag), **bsave)

    results["summary"] = {}
    for tag in ["scs_probe_x", "scs_vq_x"]:
        s = results["points"][tag]
        results["summary"][tag] = {
            "p": s["p"],
            "full_K0_min_eig": s["K0"]["min_eig"],
            "full_KV_min_eig": s["KV"]["min_eig"],
            "full_KV_max_eig": s["KV"]["max_eig"],
            "KV_min_eigvec_H_norm2": s["KV"]["min_eigvec_H_norm2"],
            "KV_min_eigvec_V_norm2": s["KV"]["min_eigvec_V_norm2"],
            "KV_n_neg_1e-8": s["KV"]["n_neg_1e-8"],
            "KV_sum_negative_eigs": s["KV"]["sum_negative_eigs"],
            "min_psd_eig_all_32_blocks": s["model_residuals"]["min_psd_eig_all_32_blocks"],
            "min_psd_eig_VQ_10_blocks": s["model_residuals"]["min_psd_eig_VQ_10_blocks"],
            "old_model_Aeq53_max_abs": s["model_residuals"]["old_model_Aeq53_max_abs"],
            "old_model_Aineq44_max_violation": s["model_residuals"]["old_model_Aineq44_max_violation"],
            "full_KV_vs_canonical_max_eig_diff": s["VQ_blocks_vs_full_KV"]["max_abs_eig_diff"],
            "full_K0_vs_canonical_max_eig_diff": s["clique_K_blocks_vs_full_K0"]["max_abs_eig_diff"],
        }
    rep = results["reported_round1"]
    results["comparison_with_reported"] = {
        "reported_probe_KV_min_eig_vq_block_probe": rep["vq_block_probe"].get("KV_min_eig"),
        "our_probe_KV_min_eig": results["points"]["scs_probe_x"]["KV"]["min_eig"],
        "diff_probe_KV_min_eig": results["points"]["scs_probe_x"]["KV"]["min_eig"] - rep["vq_block_probe"].get("KV_min_eig", float("nan")),
        "reported_union_min_eig": rep["vq_blocks_at_scs"].get("union_min_eig"),
        "our_canonical_union_VQ_min_eig_probe": results["points"]["scs_probe_x"]["VQ_blocks_vs_full_KV"]["canonical_min_eig"],
        "reported_probe_p": rep["scs_probe_p"],
        "our_probe_p": results["points"]["scs_probe_x"]["p"],
        "reported_vq_p": rep["scs_vq_probe"].get("p"),
        "our_vq_p": results["points"]["scs_vq_x"]["p"],
        "reported_probe_K0_min_eig": rep["vq_block_probe"].get("K0_min_eig"),
        "our_probe_K0_min_eig": results["points"]["scs_probe_x"]["K0"]["min_eig"],
        "reported_scs_vq_min_psd_eig": rep["scs_vq_probe"].get("min_psd_eig"),
        "our_vq_min_psd_all_32": results["points"]["scs_vq_x"]["model_residuals"]["min_psd_eig_all_32_blocks"],
        "new_model_vq_row_sign": model_info.get("vq_row_sign_check"),
    }
    with open(OUT / "results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nwrote", OUT / "results.json", "total %.1fs" % (time.time() - t_start))
    print(json.dumps(results["summary"], indent=1))
    print("model sign:", [{k: b[k] for k in ["k", "name", "sign"]}
                          for b in model_info.get("vq_row_sign_check", {}).get("blocks", [])])


if __name__ == "__main__":
    main()
