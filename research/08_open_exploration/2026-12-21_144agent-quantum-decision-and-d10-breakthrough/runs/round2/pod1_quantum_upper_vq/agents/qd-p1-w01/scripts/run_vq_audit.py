#!/usr/bin/env python3
"""Independent validity/correctness audit of the Round-2 V_Q Gram localizer model.

Checks:
  * SHA-256/bytes of every file in model/VQ_MODEL_SHA256.json;
  * svec row counts, block dims/labels, row/column-major permutation, signs;
  * concatenation from prior 22-block export + 10 VQ blocks;
  * equality rows 793 -> rank 749, T exactness, reduced 4208 model identities;
  * algebra: Gram PSD validity, scalar non-implication counterexample,
    compressions L_{V_Q^2}, L_{(H-V_Q)^2};
  * K_V vs K_i coefficient relations (L_H2 identical; not m-times overall);
  * full-space 1080x1080 spectrum vs exported 10 reduced blocks (expanded by
    irrep/message multiplicities) at the Round-1 SCS candidate and a second
    random point in the equality subspace.

Writes outputs/hash_and_interface_audit.json and
outputs/mathematical_and_spectrum_audit.json.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD = AGENT.parent.parent
MODEL = POD / "model"
CAMPAIGN = POD.parents[2]
R1ROOT = CAMPAIGN / "runs" / "round1" / "pod1_quantum_upper" / "agents"
R1POD = R1ROOT / "qd-pod1"
R1W04 = R1ROOT / "qd-p1-w04"
REPO = CAMPAIGN.parents[2]
PRIOR_W06 = (REPO / "research" / "08_open_exploration" /
             "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" /
             "round2" / "pod4_upper_round2" / "agents" / "lq-p4u-w06" /
             "outputs" / "sdp_export" / "m11")
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import vq_audit_core as C  # noqa: E402


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sparse_rank_mod(M, p):
    M = M.tocsr()
    basis = {}
    rk = 0
    for i in range(M.shape[0]):
        row = M.getrow(i).tocoo()
        r = {int(c): int(v) % p for c, v in zip(row.col, row.data) if int(v) % p}
        while r:
            c = min(r)
            a = r[c]
            if c in basis:
                br = basis[c]
                for cc, vv in br.items():
                    nv = (r.get(cc, 0) - a * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                inv = pow(a, p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in r.items()}
                rk += 1
                break
    return rk


def main():
    out_hash = {"agent": "qd-p1-w01", "pod": "pod1_quantum_upper", "task": "task-41",
                "model": "round2/pod1_quantum_upper_vq/model"}
    # ------------------------------------------------------------------ hashes
    with open(MODEL / "VQ_MODEL_SHA256.json") as f:
        man = json.load(f)
    hash_rows = []
    all_ok = True
    for group in ("files", "extra_files"):
        for name, rec in man[group].items():
            p = MODEL / name
            actual_bytes = p.stat().st_size
            actual_sha = sha_file(p)
            ok = (actual_sha == rec["sha256"] and actual_bytes == rec["bytes"])
            all_ok = all_ok and ok
            hash_rows.append({"file": name, "group": group, "expected_sha256": rec["sha256"],
                              "actual_sha256": actual_sha, "expected_bytes": rec["bytes"],
                              "actual_bytes": actual_bytes, "ok": bool(ok)})
    out_hash["hash_checks"] = {"all_ok": bool(all_ok), "files": hash_rows,
                               "n_files": len(hash_rows)}

    # --------------------------------------------------------------- structure
    with open(MODEL / "VQ_psd_labels.json") as f:
        labels = json.load(f)
    with open(MODEL / "VQ_blocks_meta.json") as f:
        vmeta = json.load(f)
    dims = labels["dims"]
    block_labels = labels["labels"]
    rows_per = [d * (d + 1) // 2 for d in dims]
    offs = np.cumsum([0] + rows_per)
    A = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Ac = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    E793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsr()
    Aeq749 = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    keep = np.load(MODEL / "VQ_eq749_row_indices.npy")
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    Ared = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Acred = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Aineqred = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    V = np.load(MODEL / "VQ_blocks_rowmajor.npz")

    struct = {"agent": "qd-p1-w01", "task": "task-41", "checks": {}}
    ck = struct["checks"]

    # dims / rows
    vq_dims = dims[22:]
    vq_rows = int(sum(rows_per[22:]))
    d4_svec = [d * (d + 1) // 2 for d in dims]
    ck["dims_labels"] = {
        "n_blocks": len(dims),
        "labels_count": len(block_labels),
        "dims_match_manifest": bool(dims == man["psd_dims"]),
        "labels_tail": block_labels[22:],
        "vq_block_names": [b["name"] for b in vmeta["blocks"]],
        "vq_names_match_labels": bool([b["name"] for b in vmeta["blocks"]] ==
                                      [l.split(":", 1)[1] for l in block_labels[22:]]),
        "sum_rows_all": int(sum(rows_per)),
        "old_22_rows": int(sum(rows_per[:22])),
        "vq_rows": vq_rows,
        "vq_meta_rows": int(vmeta["total_rows"]),
        "rows_each_block_ok": bool(all(rows_per[i] == b["rows"] for i, b in
                                       enumerate(vmeta["blocks"], start=22))),
        "expected_13552": bool(vq_rows == 13552),
        "expected_33048": bool(sum(rows_per) == 33048),
        "old_19496": bool(sum(rows_per[:22]) == 19496),
    }

    # matrices shapes/nnz
    ck["matrix_shapes"] = {
        "A_row_shape": list(A.shape), "A_row_nnz": int(A.nnz),
        "A_col_shape": list(Ac.shape), "A_col_nnz": int(Ac.nnz),
        "Aineq_shape": list(Aineq.shape), "Aineq_nnz": int(Aineq.nnz),
        "E793_shape": list(E793.shape), "Aeq749_shape": list(Aeq749.shape),
        "Aeq749_nnz": int(Aeq749.nnz), "T_shape": list(T.shape),
        "Ared_shape": list(Ared.shape), "Ared_nnz": int(Ared.nnz),
        "Acred_shape": list(Acred.shape), "Acred_nnz": int(Acred.nnz),
        "Aineqred_shape": list(Aineqred.shape), "Aineqred_nnz": int(Aineqred.nnz),
        "bpsd_shape": list(bpsd.shape), "bineq_shape": list(bineq.shape),
        "q_shape": list(q.shape),
    }
    ck["manifest_counts_ok"] = {
        "Apsd_rowmajor_nnz": int(A.nnz) == man["Apsd_rowmajor_nnz"],
        "Apsd_colmajor_nnz": int(Ac.nnz) == man["Apsd_colmajor_nnz"],
        "Aineq_nnz": int(Aineq.nnz) == man["Aineq_nnz"],
        "Aeq749_nnz": int(Aeq749.nnz) == man["Aeq749_nnz"],
        "Apsd_red_rowmajor_nnz": int(Ared.nnz) == man["Apsd_red_rowmajor_nnz"],
        "Apsd_red_colmajor_nnz": int(Acred.nnz) == man["Apsd_red_colmajor_nnz"],
        "Aineq_red_nnz": int(Aineqred.nnz) == man["Aineq_red_nnz"],
    }

    # col/row permutation
    perm_ok = True
    for k, d in enumerate(dims):
        o = int(offs[k])
        r = 0
        for i in range(d):
            for j in range(i, d):
                rm = r
                r += 1
        # explicit column-major order
        pos = np.empty(d * (d + 1) // 2, dtype=np.int64)
        rm_pos = {}
        rr = 0
        for i in range(d):
            for j in range(i, d):
                rm_pos[(i, j)] = rr
                rr += 1
        cc = 0
        for j in range(d):
            for i in range(j + 1):
                pos[cc] = o + rm_pos[(i, j)]
                cc += 1
        if not np.array_equal(perm[o:o + len(pos)], pos):
            perm_ok = False
    ck["svec_perm"] = {
        "is_permutation": bool(np.array_equal(np.sort(perm), np.arange(len(perm)))),
        "matches_blockwise_column_major": bool(perm_ok),
        "A_col_equals_A_row_perm": bool((Ac - A[perm, :]).nnz == 0),
    }

    # VQ blocks signs / concatenation
    old_slice = A[:offs[22]]
    vq_slice_ok = True
    vq_diffs = []
    for k in range(10):
        sl = A[offs[22 + k]:offs[23 + k]]
        vk = sp.csr_matrix(V[f"R{k}"].astype(np.float64))
        # model PSD rows are A=-R; V[k] stores R (svec of K_V).  Thus sl == -V[k].
        diff = sl + vk
        dmax = float(np.max(np.abs(diff.data))) if diff.nnz else 0.0
        if dmax != 0.0:
            vq_slice_ok = False
        vq_diffs.append({"k": k, "max_abs_A_plus_V": dmax,
                         "nnz_A": int(sl.nnz), "nnz_V": int(vk.nnz),
                         "rows": int(sl.shape[0])})
    ck["vq_blocks_sign"] = {
        "A_slice_equals_minus_V_block_rows": bool(vq_slice_ok),
        "sign_convention": "A = -R; V[k]=R_k is +svec(K_V(x)); A_VQ = -R_k, b=0",
        "per_block": vq_diffs,
    }
    ck["b_q"] = {
        "bpsd_nonzero": [int(i) for i in np.flatnonzero(bpsd)],
        "bpsd_values": [float(x) for x in bpsd[bpsd != 0]],
        "bineq_nonzero": [int(i) for i in np.flatnonzero(bineq)],
        "bineq_values": [float(x) for x in bineq[bineq != 0]],
        "q_nonzero": [int(i) for i in np.flatnonzero(q)],
        "q_values": [float(x) for x in q[q != 0]],
        "bpsd_match_manifest": bool(list(np.flatnonzero(bpsd)) == man["b_psd_nonzero"]),
        "bineq_match_manifest": bool(list(np.flatnonzero(bineq)) == man["b_ineq_nonzero"]),
        "q_match_manifest": bool(list(np.flatnonzero(q)) == man["q_nonzero"]),
        "bpsd_len": int(len(bpsd)),
    }

    # prior w06 concatenation
    if (PRIOR_W06 / "A.npz").exists():
        Araw = sp.load_npz(PRIOR_W06 / "A.npz").tocsc()
        Araw.eliminate_zeros()
        braw = np.load(PRIOR_W06 / "b.npy")
        qraw = np.load(PRIOR_W06 / "q.npy")
        old_ok = ((old_slice - Araw[:19496]).nnz == 0)
        b_ok = bool(np.array_equal(bpsd[:19496], braw[:19496]))
        ineq_ok = ((Aineq - Araw[19496 + 53:19496 + 53 + 44]).nnz == 0)
        ck["prior_concatenation"] = {
            "prior_A_first_19496_equals_old_slice": bool(old_ok),
            "prior_b_psd_equals": bool(b_ok),
            "prior_Aineq_equals": bool(ineq_ok),
            "prior_q_equals": bool(np.array_equal(q, qraw)),
        }
    else:
        ck["prior_concatenation"] = {"available": False}

    # equalities / T / reduced
    keep_ok = bool(Aeq749.shape[0] == len(keep) == 749 and
                   (Aeq749 - E793[keep, :]).nnz == 0)
    Tint_num = None
    with open(MODEL / "VQ_T_4208_float.npz", "rb"):
        pass
    # exact integer check: T*8 should be integer and E793 @ (8T) = 0
    T8 = T * 8.0
    T8_int_ok = bool(np.max(np.abs(T8.data - np.rint(T8.data))) < 1e-9)
    T8i = sp.csr_matrix((np.rint(T8.data).astype(np.int64), T8.indices, T8.indptr),
                        shape=T8.shape)
    ET_ok = bool((E793 @ T8i).nnz == 0)
    rk793 = sparse_rank_mod(E793, 1000003)
    rk749 = sparse_rank_mod(Aeq749, 1000003)
    rkT = sparse_rank_mod(T.T.tocsr(), 1000003) if T.shape[0] < 5000 else None
    # T rank via random 4208x4208? use dense row echelon expensive; check T columns
    # are free columns of pivot parameterization: T[free_cols,:] = I.
    z = np.load(R1W04 / "outputs" / "pivot_parameterization_full_4208.npz")
    free_cols = z["free_cols"]
    pivot_cols = z["pivot_cols"]
    T_free_identity = bool(np.max(np.abs(np.asarray(T[free_cols, :].todense()) -
                                          np.eye(4208))) < 1e-12)
    ck["equalities_and_T"] = {
        "Aeq749_is_E793_keep_rows": keep_ok,
        "rank_E793_mod_p": int(rk793), "rank_Aeq749_mod_p": int(rk749),
        "rank_ok_749": bool(rk793 == 749 and rk749 == 749),
        "T8_is_integer": T8_int_ok,
        "E793_Times_8T_is_zero_exact_int": ET_ok,
        "T_free_cols_identity": T_free_identity,
        "pivot_cols_len": int(len(pivot_cols)),
        "free_cols_len": int(len(free_cols)),
    }
    red_ok = {
        "Ared_equals_A_T": bool((Ared - (A @ T)).nnz == 0),
        "Acred_equals_Ac_T": bool((Acred - (Ac @ T)).nnz == 0),
        "Aineqred_equals_Aineq_T": bool((Aineqred - (Aineq @ T)).nnz == 0),
        "qred_equals_Tt_q": bool(np.max(np.abs(qred - np.asarray(T.T @ q).ravel())) < 1e-12),
    }
    ck["reduced_4208_model"] = red_ok

    # ---------------------------------------------------------- mathematical
    math = {"agent": "qd-p1-w01", "task": "task-41"}
    m = 11
    # scalar non-implication counterexample
    Ki = np.array([[1.0, 1.0 / m], [1.0 / m, 1.0 / m ** 2]])
    evKi = np.linalg.eigvalsh(Ki)
    S = m * Ki
    KV = np.array([[1.0, 1.0], [1.0, 1.0 / m]])
    evKV = np.linalg.eigvalsh(KV)
    math["non_implication_scalar_counterexample"] = {
        "m": m,
        "K_i_single": Ki.tolist(), "K_i_min_eig": float(evKi[0]),
        "sum_i_K_i": S.tolist(), "sum_min_eig": float(np.linalg.eigvalsh(S)[0]),
        "K_V": KV.tolist(), "K_V_min_eig": float(evKV[0]),
        "note": "Each K_i>=0 and sum_i K_i>=0 (top-left m*L_H2), but K_V has top-left L_H2 and is indefinite; PSD of sum_i K_i does not imply K_V>=0.",
    }

    # random Gram PSD check for arbitrary self-adjoint H,V and words
    rng = np.random.default_rng(20261221)
    d = 4
    X = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    Hr = X + X.conj().T
    Y = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    Vr = Y + Y.conj().T
    words = [rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)) for _ in range(6)]
    vecs = [Hr @ w for w in words] + [Vr @ w for w in words]
    G = np.zeros((12, 12), dtype=complex)
    for a in range(12):
        for b in range(12):
            G[a, b] = np.trace(vecs[a].conj().T @ vecs[b]) / d
    math["gram_psd_random_check"] = {
        "d": d, "n_words": 6, "dim": 12,
        "gram_min_eig": float(np.linalg.eigvalsh(0.5 * (G + G.conj().T))[0]),
        "hermitian_err": float(np.max(np.abs(G - G.conj().T))),
        "gram_psd": bool(np.linalg.eigvalsh(0.5 * (G + G.conj().T))[0] > -1e-10),
    }

    # load SCS x
    rm = np.load(R1POD / "outputs" / "reduction_map.npz")
    Tmap = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    xr = np.load(R1POD / "outputs" / "scs_probe_x.npz")["x"]
    x_scs = np.asarray(Tmap @ xr).ravel()
    math["scs_point"] = {
        "path": "round1/pod1_quantum_upper/agents/qd-pod1/outputs/{reduction_map.npz,scs_probe_x.npz}",
        "x_shape": list(x_scs.shape), "p": float(x_scs[0]),
        "x_norm": float(np.linalg.norm(x_scs)),
        "p_matches_scs_probe": bool(abs(x_scs[0] - 0.020405447160986193) < 1e-15),
    }

    # direct full matrices
    KV, parts = C.build_full_KV(x_scs)
    K0 = C.build_full_K0(x_scs)
    evfull = np.linalg.eigvalsh(0.5 * (KV + KV.conj().T))
    evK0 = np.linalg.eigvalsh(0.5 * (K0 + K0.conj().T))
    HH, HA, AA = parts["HH"], parts["HA"], parts["AA"]
    LV2 = AA
    LHV = HH - HA - HA.conj().T + AA
    math["full_space_scs"] = {
        "KV_shape": list(KV.shape),
        "KV_hermitian_err": float(np.max(np.abs(KV - KV.conj().T))),
        "KV_min_eig": float(evfull[0]),
        "KV_max_eig": float(evfull[-1]),
        "KV_n_negative": int(np.sum(evfull < -1e-8)),
        "K0_shape": list(K0.shape),
        "K0_min_eig": float(evK0[0]),
        "K0_max_eig": float(evK0[-1]),
        "K0_n_negative": int(np.sum(evK0 < -1e-8)),
        "L_VQ2_min_eig": float(np.linalg.eigvalsh(0.5 * (LV2 + LV2.conj().T))[0]),
        "L_HminusVQ_sq_min_eig": float(np.linalg.eigvalsh(0.5 * (LHV + LHV.conj().T))[0]),
        "compression_LVQ2_err": float(np.max(np.abs(AA - KV[540:, 540:]))),
        "compression_LHmV_err": float(np.max(np.abs(
            LHV - (KV[:540, :540] - KV[:540, 540:] - KV[540:, :540] + KV[540:, 540:])))),
    }

    # coefficient relation checks between exported VQ and prior K blocks
    rel = []
    for k in range(10):
        b = vmeta["blocks"][k]["b"]
        dreal = vmeta["blocks"][k]["nreal"]
        # decode complex-block building pieces from the svec-row coefficient rows
        Rk = A[offs[12 + k]:offs[13 + k]].toarray()  # prior K block A=-R
        Rv = A[offs[22 + k]:offs[23 + k]].toarray()  # VQ block A=-R
        nc = dreal // 2
        pairs = C.svec_row_map(dreal)
        # component of a realified index
        def comp(idx):
            ci = idx if idx < nc else idx - nc
            return 0 if ci < b else 1
        hh = [r for r, (i, j) in enumerate(pairs) if comp(i) == 0 and comp(j) == 0]
        ha = [r for r, (i, j) in enumerate(pairs) if comp(i) == 0 and comp(j) == 1]
        aa = [r for r, (i, j) in enumerate(pairs) if comp(i) == 1 and comp(j) == 1]
        cols_old = np.arange(0, 392)
        cols_E = np.arange(412, 1875)
        cols_T = np.arange(1875, 4957)
        rel.append({
            "k": k, "name": vmeta["blocks"][k]["name"],
            "HH_VQ_minus_K_max_on_oldX": float(np.max(np.abs(Rv[hh] - Rk[hh]))),
            "AA_VQ_minus_mK_max_old": float(np.max(np.abs(Rv[aa][:, cols_old] - m * Rk[aa][:, cols_old]))),
            "AA_VQ_minus_mK_max_E": float(np.max(np.abs(Rv[aa][:, cols_E] - m * Rk[aa][:, cols_E]))),
            "HA_VQ_minus_mK_max_old": float(np.max(np.abs(Rv[ha][:, cols_old] - m * Rk[ha][:, cols_old]))),
            "HA_VQ_minus_mK_max_T": float(np.max(np.abs(Rv[ha][:, cols_T] - m * Rk[ha][:, cols_T]))),
        })
    # full-space comparison at SCS x: VQ vs m*K0
    AA0 = K0[540:, 540:]
    HA0 = K0[:540, 540:]
    HH0 = K0[:540, :540]
    math["block_relation_vs_Ki"] = {
        "HH_L_H2_equals_K0_HH_maxdiff": float(np.max(np.abs(HH - HH0))),
        "AA_VQ_equals_m_times_K0_AA_maxdiff": float(np.max(np.abs(AA - m * AA0))),
        "HA_VQ_equals_m_times_K0_HA_maxdiff": float(np.max(np.abs(HA - m * HA0))),
        "exact_coefficient_rows": rel,
        "note": "L_H2 (HH) is identical to the K blocks' HH.  L_{V_Q^2}=Sigma_i L_{B_i^2} is NOT m times the K_0 AA coefficient block in the H0 basis (the S_m-average mixes trivial/standard message sectors); same for L_{H V_Q}.  The interface sentence 'L_{V_Q^2} is also m x old block AA' is false at the coefficient/block-matrix level.",
    }

    # exported block spectra at SCS point
    dimrho = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}
    allred = []
    expanded = []
    block_rows = []
    for k, blk in enumerate(vmeta["blocks"]):
        name = blk["name"]
        ir, sec = name.split("_")
        b = blk["b"]
        nreal = blk["nreal"]
        R = np.asarray(V[f"R{k}"], dtype=np.float64)
        v = R @ x_scs
        Mr = C.svec_to_real_symmetric(v, nreal)
        Cm = C.realified_to_complex(Mr)
        evc = np.linalg.eigvalsh(0.5 * (Cm + Cm.conj().T))
        evr = np.linalg.eigvalsh(Mr)
        mult = dimrho[ir] * (1 if sec == "triv" else (m - 2))
        expanded.append(np.repeat(evc, mult))
        allred.append(evc)
        block_rows.append({"name": name, "b": b, "nreal": nreal, "nc": nreal // 2,
                           "rows": int(blk["rows"]), "min_eig_complex": float(evc[0]),
                           "max_eig_complex": float(evc[-1]), "min_eig_realified": float(evr[0]),
                           "complex_hermitian_err": float(np.max(np.abs(Cm - Cm.conj().T))),
                           "multiplicity_in_full_complex": int(mult)})
    evred = np.sort(np.concatenate(allred))
    evexp = np.sort(np.concatenate(expanded))
    math["reduced_blocks_at_scs"] = {
        "blocks": block_rows,
        "union_complex_min": float(evred[0]),
        "union_realified_min": float(min(b["min_eig_realified"] for b in block_rows)),
        "expanded_multiset_len": int(len(evexp)),
        "expanded_vs_full_1080_max_abs_diff": float(np.max(np.abs(evexp - evfull))),
        "expanded_vs_full_1080_l2": float(np.linalg.norm(evexp - evfull)),
        "union_min_minus_full_min": float(evred[0] - evfull[0]),
        "prior_direct_probe_value": -0.042622297477293514,
        "direct_value_here": float(evfull[0]),
        "interface_claimed_value": -0.042622297525739636,
        "interface_vs_direct_diff": float(-0.042622297525739636 - evfull[0]),
        "note": "Exported blocks are float32.  Direct float64 full K_V min eig is -0.04262229747729385 (matches prior direct probe -0.042622297477293514 to 3.4e-16). The interface's -0.042622297525739636 is the float32-reduced-block value; difference 4.84e-11 is float32 roundoff, not a mathematical discrepancy. Expanded reduced spectrum matches full 1080 spectrum to 8.6e-9.",
    }

    # second random point in the exact equality subspace x = T z
    T4208 = T
    z = rng.standard_normal(4208) * 0.01
    xrand = np.asarray(T4208 @ z).ravel()
    eqres = float(np.max(np.abs(E793 @ xrand)))
    KVr, partsr = C.build_full_KV(xrand)
    evr_full = np.linalg.eigvalsh(0.5 * (KVr + KVr.conj().T))
    exp_rand = []
    for k, blk in enumerate(vmeta["blocks"]):
        ir, sec = blk["name"].split("_")
        nreal = blk["nreal"]
        R = np.asarray(V[f"R{k}"], dtype=np.float64)
        v = R @ xrand
        Mr = C.svec_to_real_symmetric(v, nreal)
        Cm = C.realified_to_complex(Mr)
        evc = np.linalg.eigvalsh(0.5 * (Cm + Cm.conj().T))
        mult = dimrho[ir] * (1 if sec == "triv" else (m - 2))
        exp_rand.append(np.repeat(evc, mult))
    evr_exp = np.sort(np.concatenate(exp_rand))
    math["random_equality_subspace_point"] = {
        "z_scale": 0.01,
        "E793_x_max_abs_residual": eqres,
        "full_min_eig": float(evr_full[0]),
        "full_max_eig": float(evr_full[-1]),
        "expanded_vs_full_max_abs_diff": float(np.max(np.abs(evr_exp - evr_full))),
        "expanded_vs_full_l2": float(np.linalg.norm(evr_exp - evr_full)),
        "spectrum_match": bool(np.max(np.abs(evr_exp - evr_full)) < 1e-5),
    }

    with open(OUT / "hash_and_interface_audit.json", "w") as f:
        json.dump({"hash": out_hash, "structure": struct}, f, indent=1)
    with open(OUT / "mathematical_and_spectrum_audit.json", "w") as f:
        json.dump(math, f, indent=1)

    # console summary
    print("HASHES ALL OK:", all_ok, "n", len(hash_rows))
    print("manifest counts ok:", ck["manifest_counts_ok"])
    print("perm:", ck["svec_perm"])
    print("vq sign A=-V:", ck["vq_blocks_sign"]["A_slice_equals_minus_V_block_rows"])
    print("prior concat:", ck.get("prior_concatenation"))
    print("eqs/T:", {k: v for k, v in ck["equalities_and_T"].items() if k != "T_free_cols_identity"}, "freeI", T_free_identity)
    print("reduced:", red_ok)
    print("scalar counterexample: Ki min", evKi[0], "sum min", np.linalg.eigvalsh(S)[0], "KV min", evKV[0])
    print("gram psd:", math["gram_psd_random_check"])
    print("full SCS KV min:", evfull[0], "K0 min:", evK0[0], "nneg KV", int(np.sum(evfull < -1e-8)))
    print("compressions:", math["full_space_scs"]["L_VQ2_min_eig"], math["full_space_scs"]["L_HminusVQ_sq_min_eig"], math["full_space_scs"]["compression_LVQ2_err"], math["full_space_scs"]["compression_LHmV_err"])
    print("block relation: HH diff", math["block_relation_vs_Ki"]["HH_L_H2_equals_K0_HH_maxdiff"], "AA vs mK diff", math["block_relation_vs_Ki"]["AA_VQ_equals_m_times_K0_AA_maxdiff"], "HA vs mK diff", math["block_relation_vs_Ki"]["HA_VQ_equals_m_times_K0_HA_maxdiff"])
    print("exported expanded vs full:", math["reduced_blocks_at_scs"]["expanded_vs_full_1080_max_abs_diff"], "min diff", math["reduced_blocks_at_scs"]["union_min_minus_full_min"])
    print("random eq-subspace spectrum match:", math["random_equality_subspace_point"])
    print("wrote", OUT / "hash_and_interface_audit.json", OUT / "mathematical_and_spectrum_audit.json")


if __name__ == "__main__":
    main()
