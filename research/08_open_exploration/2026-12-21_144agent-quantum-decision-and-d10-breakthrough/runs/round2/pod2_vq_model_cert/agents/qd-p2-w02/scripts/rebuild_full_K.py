#!/usr/bin/env python3
"""Independent FULL-SPACE rebuild of K_V and K_0 on C7⊠C7 at m=11.

Assignment (round2 pod2, qd-p2-w02):
  - reconstruct x_full (4957) from round-1 qd-pod1 outputs/reduction_map.npz @ scs_probe_x.npz;
  - assemble the 1080x1080 full-space Hermitian matrices

      K_V = [[L_{H^2},   L_{H V_Q}],
             [L_{V_Q H}, L_{V_Q^2}]]          (V_Q = sum_i B_i(Q0))

      K_0 = [[L_{H^2},     L_{H B_0(Q0)}],
             [L_{B_0(Q0) H}, L_{B_0(Q0)^2}]],

    directly from the moment variables x_full and the word basis
    W = span{1} U {A_{j,v}} (dim 540), where B_i(Q0)=sum_{u in Q0} A_i^u and
    Q0={(0,0),(0,1),(1,0),(1,1)};
  - compute full spectrum, min eig and min eigenvector;
  - compare to Pod1's reduced-block union min eig and to the new canonical
    model files.

We do NOT call qd-pod1's build_vq_blocks.py and do NOT use its reduced blocks
to build K_V.  We only import the read-only prior w06 orbit/layout/old-moment
definitions (clique_localizers.build_orbits/build_layout/
build_old_functionals) to decode the exported x_full parameter convention;
all 1080x1080 full-space blocks are assembled here from explicit moment
definitions:
  X[s,t]   = tau(A_s H^2 A_t),
  T[s,t]   = tau(A_s H B_0(Q0) A_t),
  E[s,t]   = tau(A_s B_0(Q0)^2 A_t),
  T_V[s,t] = sum_i tau(A_s H B_i(Q0) A_t),
  E_V[s,t] = sum_i tau(A_s B_i(Q0)^2 A_t),
with i=0..m-1.  Message counting for V_Q (derived by relabeling i->0):
  msg(s)=msg(t): T_V = T[cat0,vp] + (m-1) T[cat3,vp]
  msg(s)!=msg(t): T_V = T[cat1,vp]+T[cat2,vp]+(m-2)T[cat4,vp]
(same for E_V), where categories are (both center, center/other, other/center,
other/other same, other/other different) and vp is the D4(Q0) vertex-pair
orbit.  Old (degree<=3) pieces use the prior linear moment functionals at
x_old=x_full[:392]; all new degree-4 pieces are read directly from
x_full[392+...] via the T/E/X parameter maps.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = AGENT.parents[4]
ROOT = CAMPAIGN.parents[2]
P1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
P1_MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
PRIOR_W06 = (ROOT / "research/08_open_exploration/"
             "2026-12-21_144agent-lower-and-quantum-breakthrough/"
             "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
sys.path.insert(0, str(PRIOR_W06))
import clique_localizers as CL  # noqa: E402  (prior orbit/layout/old-moment definitions)


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def orbit_values(param_map, x, nte):
    vals = np.zeros(nte, dtype=np.complex128)
    for o, plist in param_map.items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        vals[o] = v
    return vals


def eval_reduced_block_svec(R, x):
    """Reconstruct the realified Hermitian matrix from a row-major sqrt2 svec
    coefficient matrix R (rows x npar) evaluated at x."""
    v = np.asarray(R, dtype=np.float64) @ x
    d = int(round((-1 + np.sqrt(1 + 8 * v.size)) / 2))
    assert d * (d + 1) // 2 == v.size
    Mat = np.zeros((d, d), dtype=np.float64)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            Mat[i, j] = val
            Mat[j, i] = val
            r += 1
    return Mat


def main():
    t0 = time.time()
    m = 11
    N = 49
    M = m * N
    D = 1 + M
    assert D == 540

    # ---------- 1. reconstruct x_full from round-1 Pod1 outputs ----------
    with np.load(P1 / "outputs/reduction_map.npz") as rm:
        Tsp = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                            shape=tuple(int(v) for v in rm["T_shape"]))
    with np.load(P1 / "outputs/scs_probe_x.npz") as z:
        xr = np.asarray(z["x"], dtype=np.float64)
    x = np.asarray(Tsp @ xr).ravel()
    assert x.shape == (4957,), x.shape
    p_full = float(x[0])

    # prior orbit/layout/old moment definitions
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    assert layout["npar"] == 4957
    nold = int(layout["nold"])
    nX = int(layout["nX"])
    nE = int(layout["nE_real"])
    nT = int(layout["nT_real"])
    offX, offE, offT = (int(layout["offset_X"]), int(layout["offset_E"]),
                        int(layout["offset_T"]))
    assert (nold, nX, offX, offE, offT, nE, nT) == (392, 20, 392, 412, 1875, 1463, 3082)
    xold = x[:nold]
    msg = orb["msg"]
    vert = orb["vert"]
    orbTE = orb["orbTE"]
    orbX = orb["orbX"]
    vpair_vertex = orb["vpair"]
    nte = int(orb["nte"])
    assert nte == 5 * 325

    print(f"x_full reconstructed: shape {x.shape}, p={p_full:.16g}, "
          f"norm={np.linalg.norm(x):.6g}, elapsed={time.time()-t0:.1f}s", flush=True)

    # ---------- 2. old (degree<=3) moment values from x[:392] ----------
    cH2 = complex(funcs["cH2"] @ xold)        # tau(H^2)
    cHA = complex(funcs["cHA"] @ xold)        # tau(H B_0)
    cA2 = complex(funcs["cA2"] @ xold)        # tau(B_0^2)
    cH2A = complex(funcs["cH2A"] @ xold)      # tau(H^2 A_s), s-independent
    cHA1_site = funcs["cHA1_site"] @ xold     # tau(H B_0 A_s), length M
    cAH1_site = funcs["cAH1_site"] @ xold     # tau(A_s H B_0)
    cAA1_site = funcs["cAA1_site"] @ xold     # tau(B_0^2 A_s)
    assert cHA1_site.shape == (M,)

    # V_Q old parts (sum over i of message-relabeled moments)
    cHA1_rel = funcs["cHA1_rel"]              # (2,N,nold): tau(H B_0 A_{j,v}), j=0 or other
    cAH1_rel = funcs["cAH1_rel"]              # (2,N,nold): tau(A_{j,v} H B_0)
    cAA1_rel = funcs["cAA1_rel"]              # (2,N,nold): tau(B_0^2 A_{j,v})
    vHA1 = (cHA1_rel[0] + (m - 1) * cHA1_rel[1]) @ xold  # length N
    vAH1 = (cAH1_rel[0] + (m - 1) * cAH1_rel[1]) @ xold
    vAA1 = (cAA1_rel[0] + (m - 1) * cAA1_rel[1]) @ xold
    assert vHA1.shape == (N,)
    cHA1_V = vHA1[vert]                       # length M
    cAH1_V = vAH1[vert]
    cAA1_V = vAA1[vert]
    cHA_V = m * cHA                           # tau(H V_Q) = m tau(H B_0)
    cA2_V = m * cA2                           # tau(V_Q^2) = m tau(B_0^2)

    # ---------- 3. degree-4 moments X, T, E directly from x_full ----------
    xX = np.asarray(x[offX:offX + nX], dtype=np.float64)
    Xmat = np.asarray(xX[orbX], dtype=np.complex128)          # M x M
    et = orbit_values(layout["T_param"], x, nte)               # T orbit values
    ee = orbit_values(layout["E_param"], x, nte)               # E orbit values
    Tmat = et[orbTE]                                          # M x M : tau(A_s H B_0 A_t)
    Emat = ee[orbTE]                                          # M x M : tau(A_s B_0^2 A_t)
    # V_Q message-counted degree-4 matrices
    vp = vpair_vertex[vert[:, None], vert[None, :]]            # (M,M) in 0..324
    same_msg = (msg[:, None] == msg[None, :])
    t_same = et[0 * 325 + vp] + (m - 1) * et[3 * 325 + vp]
    t_diff = et[1 * 325 + vp] + et[2 * 325 + vp] + (m - 2) * et[4 * 325 + vp]
    e_same = ee[0 * 325 + vp] + (m - 1) * ee[3 * 325 + vp]
    e_diff = ee[1 * 325 + vp] + ee[2 * 325 + vp] + (m - 2) * ee[4 * 325 + vp]
    T_V = np.where(same_msg, t_same, t_diff)
    E_V = np.where(same_msg, e_same, e_diff)

    # quick algebraic sanity checks on the reconstructed moments
    herm_T0 = float(np.max(np.abs(Tmat + Tmat.T.conj() - 0) ))  # diagnostic only
    checks = {
        "Xmax_abs": float(np.max(np.abs(Xmat.imag))),
        "T_hermiticity_vs_bottomleft_note": "HA is not Hermitian; K uses HA^dag",
        "E_hermiticity_err": float(np.max(np.abs(Emat - Emat.conj().T))),
        "E_V_hermiticity_err": float(np.max(np.abs(E_V - E_V.conj().T))),
        "T_V_transpose_conj_minus_EV_note": "no assumed relation; both kept",
    }

    # ---------- 4. assemble the 1080x1080 full matrices ----------
    def assemble(HB, HB1, AH1, A2, AA1, HAm, A2m):
        HH = np.zeros((D, D), dtype=np.complex128)
        HH[0, 0] = cH2
        HH[0, 1:] = cH2A
        HH[1:, 0] = np.conj(cH2A)
        HH[1:, 1:] = Xmat
        HA = np.zeros((D, D), dtype=np.complex128)
        HA[0, 0] = HB
        HA[0, 1:] = HB1
        HA[1:, 0] = AH1
        HA[1:, 1:] = HAm
        AA = np.zeros((D, D), dtype=np.complex128)
        AA[0, 0] = A2
        AA[0, 1:] = AA1
        AA[1:, 0] = np.conj(AA1)
        AA[1:, 1:] = A2m
        K = np.block([[HH, HA], [HA.conj().T, AA]])
        return K, HH, HA, AA

    K0_raw, HH0, HA0, AA0 = assemble(cHA, cHA1_site, cAH1_site, cA2, cAA1_site,
                                     Tmat, Emat)
    KV_raw, HHV, HAV, AAV = assemble(cHA_V, cHA1_V, cAH1_V, cA2_V, cAA1_V,
                                     T_V, E_V)

    receipt = {
        "agent": "qd-p2-w02",
        "assignment": "Independent FULL-SPACE rebuild of K_V (1080x1080) and K_0 at round-1 SCS candidate",
        "sources": {
            "reduction_map": str((P1 / "outputs/reduction_map.npz").relative_to(ROOT)),
            "reduction_map_sha256": sha_file(P1 / "outputs/reduction_map.npz"),
            "scs_probe_x": str((P1 / "outputs/scs_probe_x.npz").relative_to(ROOT)),
            "scs_probe_x_sha256": sha_file(P1 / "outputs/scs_probe_x.npz"),
            "prior_w06_clique_localizers": str((PRIOR_W06 / "clique_localizers.py").relative_to(ROOT)),
            "prior_w06_clique_localizers_sha256": sha_file(PRIOR_W06 / "clique_localizers.py"),
            "interface": str((CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md").relative_to(ROOT)),
        },
        "x_full": {
            "shape": list(x.shape),
            "p_x0": p_full,
            "norm_l2": float(np.linalg.norm(x)),
            "xr_shape": list(xr.shape),
            "T_shape": list(Tsp.shape),
            "offsets": {"nold": nold, "nX": nX, "offX": offX, "offE": offE,
                        "offT": offT, "nE": nE, "nT": nT},
        },
        "old_moment_values": {
            "format": "[real, imag]",
            "tau_H2": [float(cH2.real), float(cH2.imag)],
            "tau_HB0": [float(cHA.real), float(cHA.imag)],
            "tau_B02": [float(cA2.real), float(cA2.imag)],
            "tau_H2As": [float(cH2A.real), float(cH2A.imag)],
        },
        "moment_checks": checks,
        "matrices": {},
        "timing_s": {},
    }

    for name, K_raw in (("K_0", K0_raw), ("K_V", KV_raw)):
        td = time.time()
        herm_raw = float(np.max(np.abs(K_raw - K_raw.conj().T)))
        K = 0.5 * (K_raw + K_raw.conj().T)
        # full spectrum and min eigenvector
        ev, evec = np.linalg.eigh(K)
        vmin = evec[:, 0]
        lam_min = float(ev[0])
        lam_max = float(ev[-1])
        res_vec = float(np.linalg.norm(K @ vmin - lam_min * vmin))
        nneg1e6 = int(np.sum(ev < -1e-6))
        nneg1e10 = int(np.sum(ev < -1e-10))
        # component norms of the eigenvector in top/bottom 540 halves
        vtop = float(np.linalg.norm(vmin[:D]))
        vbot = float(np.linalg.norm(vmin[D:]))
        # also record first 30 eigenvalues and 10 smallest
        rec = {
            "shape": list(K.shape),
            "hermiticity_err_before_sym": herm_raw,
            "hermiticity_err_after_sym": float(np.max(np.abs(K - K.conj().T))),
            "min_eig": lam_min,
            "max_eig": lam_max,
            "trace": float(np.trace(K).real),
            "n_eig_below_-1e-6": nneg1e6,
            "n_eig_below_-1e-10": nneg1e10,
            "smallest_10_eigs": [float(v) for v in ev[:10]],
            "largest_5_eigs": [float(v) for v in ev[-5:]],
            "min_eigenvector_residual_fro": res_vec,
            "min_eigenvector_norm": float(np.linalg.norm(vmin)),
            "min_eigenvector_top540_norm": vtop,
            "min_eigenvector_bottom540_norm": vbot,
            "min_eigenvector_top540_fraction": vtop * vtop / max(vtop * vtop + vbot * vbot, 1e-300),
            "matrix_sha256": None,
            "eigvals_sha256": None,
        }
        rec["matrix_sha256"] = hashlib.sha256(np.ascontiguousarray(K).tobytes()).hexdigest()
        rec["eigvals_sha256"] = hashlib.sha256(np.ascontiguousarray(ev).tobytes()).hexdigest()
        receipt["matrices"][name] = rec
        # save full matrix + spectrum + min eigenvector
        np.savez_compressed(
            OUT / f"full_{name}.npz",
            K=K, eigvals=ev, min_eigvec=vmin,
            HH=(HH0 if name == "K_0" else HHV),
            HA=(HA0 if name == "K_0" else HAV),
            AA=(AA0 if name == "K_0" else AAV),
        )
        receipt["timing_s"][name] = round(time.time() - td, 2)
        print(f"{name}: shape={K.shape} herm_raw={herm_raw:.3e} "
              f"min_eig={lam_min:.16g} max_eig={lam_max:.6g} "
              f"nneg(-1e-6)={nneg1e6} eigvec_res={res_vec:.2e} "
              f"top_frac={rec['min_eigenvector_top540_fraction']:.4f}", flush=True)

    # ---------- 5. compare to Pod1 round-1 reduced blocks ----------
    with open(P1 / "outputs/vq_blocks_meta.json") as f:
        meta_r1 = json.load(f)
    with np.load(P1 / "outputs/vq_blocks.npz") as zr1:
        red_r1 = {k: np.asarray(zr1[k]) for k in zr1.files}
    with open(P1_MODEL / "VQ_blocks_meta.json") as f:
        meta_new = json.load(f)
    with np.load(P1_MODEL / "VQ_blocks_rowmajor.npz") as zn:
        red_new = {k: np.asarray(zn[k]) for k in zn.files}
    groups = CL.build_group_bases(m)
    b_prefix = {"A1": "A1", "A2": "A2", "B1": "B1", "B2": "B2", "E": "E"}
    # copies for realified blocks: dimrho * (1 for triv else m-2=9)
    dimrho = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}
    red_cmp = {"round1_vq_blocks": {}, "new_model_VQ_blocks": {}}
    for src_name, meta, red in (("round1_vq_blocks", meta_r1, red_r1),
                                ("new_model_VQ_blocks", meta_new, red_new)):
        ev_full_list = []
        block_recs = []
        for k, blk in enumerate(meta["blocks"]):
            Mat = eval_reduced_block_svec(red[f"R{k}"], x)
            evr = np.linalg.eigvalsh(Mat)
            nm = blk["name"]
            irrep = nm.split("_")[0]
            sector = nm.split("_")[1]
            copies = dimrho[irrep] * (1 if sector == "triv" else (m - 2))
            ev_full_list.extend(evr.tolist() * copies)
            block_recs.append({
                "k": k, "name": nm, "nreal": int(Mat.shape[0]),
                "min_eig": float(evr[0]), "max_eig": float(evr[-1]),
                "copies": int(copies),
                "n_eig_below_-1e-6": int(np.sum(evr < -1e-6)),
            })
        ev_union = np.sort(np.array(ev_full_list))
        # realified blocks give each complex eigenvalue twice -> compare pairs
        pair_err = float(np.max(np.abs(ev_union[0::2] - ev_union[1::2])))
        # our full spectrum (from complex K_V) repeated twice
        ev_full = receipt["matrices"]["K_V"]["smallest_10_eigs"]  # placeholder
        # recompute full K_V eigenvalues from saved matrix for comparison
        with np.load(OUT / "full_K_V.npz") as zk:
            evKV = np.asarray(zk["eigvals"])
        # expected: sorted(concat(evKV,evKV)) vs ev_union
        spec_err = float(np.max(np.abs(np.sort(np.concatenate([evKV, evKV])) - ev_union)))
        red_cmp[src_name] = {
            "union_min_eig": float(ev_union[0]),
            "union_max_eig": float(ev_union[-1]),
            "union_dim_realified": int(ev_union.size),
            "pair_repeat_err_for_complex_eig": pair_err,
            "spectrum_max_abs_err_vs_full_KV_double": spec_err,
            "blocks": block_recs,
        }
        receipt["reduced_block_union"] = red_cmp
        print(f"{src_name}: union_min_eig={ev_union[0]:.16g} "
              f"pair_err={pair_err:.2e} spec_err_vs_full_KV={spec_err:.2e}", flush=True)

    # ---------- 6. compare projections of our full K_V to reduced blocks ----------
    block_proj = []
    ev_proj_union = []
    with np.load(OUT / "full_K_V.npz") as zk:
        Kfull = np.asarray(zk["K"])
        evKV = np.asarray(zk["eigvals"])
    for g in groups:
        Q = np.asarray(g["Q"], dtype=np.float64)
        b = Q.shape[1]
        Qext = np.zeros((2 * D, 2 * b), dtype=np.float64)
        Qext[:D, :b] = Q
        Qext[D:, b:] = Q
        Rproj = Qext.T @ Kfull @ Qext
        evp = np.linalg.eigvalsh(0.5 * (Rproj + Rproj.conj().T))
        copies = dimrho[g["irrep"]] * (1 if g["sector"] == "triv" else (m - 2))
        ev_proj_union.extend(evp.tolist() * copies)
        nm = g["name"] + "_" + g["sector"]
        # compare spectrum with the corresponding new-model realified block
        idx = next(i for i, blk in enumerate(meta_new["blocks"]) if blk["name"] == nm)
        Matn = eval_reduced_block_svec(red_new[f"R{idx}"], x)
        evn = np.linalg.eigvalsh(Matn)
        proj_double = np.sort(np.concatenate([evp, evp]))
        spec_diff = float(np.max(np.abs(proj_double - evn)))
        block_proj.append({
            "name": nm, "b": int(b), "complex_proj_size": int(2 * b),
            "copies": int(copies),
            "proj_min_eig": float(evp[0]), "proj_max_eig": float(evp[-1]),
            "new_model_block_min_eig": float(evn[0]),
            "spectrum_max_abs_diff_vs_new_model_realified": spec_diff,
        })
        print(f"  projection {nm}: b={b} min_eig={evp[0]:.12g} "
              f"spectrum_diff_new_model={spec_diff:.2e}", flush=True)
    ev_proj_union = np.sort(np.array(ev_proj_union))
    assert ev_proj_union.size == evKV.size == 1080
    proj_spec_err = float(np.max(np.abs(ev_proj_union - np.sort(evKV))))
    receipt["our_projection_vs_reduced"] = {
        "blocks": block_proj,
        "union_min_eig_from_our_projections": float(ev_proj_union[0]),
        "spectrum_max_abs_err_vs_full_KV_complex": proj_spec_err,
    }
    print(f"own projections union_min={ev_proj_union[0]:.16g} spec_err={proj_spec_err:.2e}", flush=True)

    # ---------- 7. compare new canonical full row-major PSD export ----------
    try:
        Apsd = sp.load_npz(P1_MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
        svec_model = np.asarray(Apsd[19496:19496 + 13552, :] @ x).ravel()
        svec_blocks = np.concatenate([
            (np.asarray(red_new[f"R{k}"], dtype=np.float64) @ x).ravel()
            for k in range(10)
        ])
        rowdiff = float(np.max(np.abs(svec_model - svec_blocks))) if svec_model.size == svec_blocks.size else None
        rowdiff_neg = float(np.max(np.abs(svec_model + svec_blocks))) if svec_model.size == svec_blocks.size else None
        receipt["new_model_full_Apsd_tail_check"] = {
            "shape": list(Apsd.shape), "tail_rows": 13552,
            "svec_tail_len": int(svec_model.size),
            "max_abs_diff_tailA_x_minus_plus_Rx": rowdiff,
            "max_abs_diff_tailA_x_minus_minus_Rx": rowdiff_neg,
            "nnz": int(Apsd.nnz),
            "sign_note": ("CURRENT corrected export (VQ_MODEL_SHA256.json exported "
                          "2026-12-21T16:23:35Z; VQ_full_Apsd_rowmajor.npz sha256 "
                          "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad): "
                          "VQ tail rows A equal -R_k (R x=svec(K_V)), max abs diff 2.22e-16; "
                          "the old initial export had +R_k (diff 2.54). Conic form Ax+s=b "
                          "with s in K requires A=-R, so the corrected tail enforces valid "
                          "K_V>=0. K_V itself (full-space [[L_H2,L_HVQ],[L_VQH,L_VQ2]], "
                          "min eig -0.04262229747729354) is unchanged by the export sign fix. "
                          "Diagnostic only."),
        }
        print(f"new model Apsd tail vs stacked blocks: diff(+R)={rowdiff}, "
              f"diff(-R)={rowdiff_neg}", flush=True)
    except Exception as exc:  # keep diagnostic if file layout differs
        receipt["new_model_full_Apsd_tail_check"] = {"error": repr(exc)}
        print("Apsd tail check failed:", repr(exc), flush=True)

    # ---------- 8. verdict flags ----------
    kv_min = receipt["matrices"]["K_V"]["min_eig"]
    k0_min = receipt["matrices"]["K_0"]["min_eig"]
    receipt["comparison"] = {
        "K_V_full_min_eig": kv_min,
        "K_0_full_min_eig": k0_min,
        "pod1_reported_round1_union_min_eig_vq_blocks_at_scs":
            -0.042622297525739636,
        "pod1_reported_vq_block_probe_KV_min_eig": -0.042622297477293514,
        "pod1_reported_K0_min_eig": -1.6185921796222306e-17,
        "diff_KV_vs_round1_union": kv_min - (-0.042622297525739636),
        "diff_K0_vs_reported": k0_min - (-1.6185921796222306e-17),
        "round1_json_union_min_eig": None,
        "full_KV_PSD": bool(kv_min >= -1e-12),
        "full_K0_PSD": bool(k0_min >= -1e-12),
        "note": "Diagnostic moment point only; min eig<0 means SCS point violates valid K_V. Not a certificate.",
    }
    try:
        with open(P1 / "outputs/vq_blocks_at_scs.json") as f:
            r1json = json.load(f)
        receipt["comparison"]["round1_json_union_min_eig"] = r1json.get("union_min_eig")
    except Exception:
        pass
    receipt["elapsed_s"] = round(time.time() - t0, 2)
    with open(OUT / "full_K_receipt.json", "w") as f:
        json.dump(receipt, f, indent=2)
    print("wrote outputs/full_K_receipt.json, full_K_V.npz, full_K_0.npz; elapsed",
          receipt["elapsed_s"], "s", flush=True)


if __name__ == "__main__":
    main()
