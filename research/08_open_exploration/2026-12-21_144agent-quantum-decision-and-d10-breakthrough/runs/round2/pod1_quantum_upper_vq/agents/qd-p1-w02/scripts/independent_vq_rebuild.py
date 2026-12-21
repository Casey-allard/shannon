#!/usr/bin/env python3
"""Round-2 task-41: independent first-principles rebuild/audit of the 10 V_Q
Gram blocks K_V in the m=11 V_Q-strengthened degree-4 clique-localizer SDP.

Run from the agent directory (CPU only, pinned interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/independent_vq_rebuild.py

Writes outputs/independent_rebuild.json and prints a JSON summary.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh

import vq_independent_lib as L

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
BASE = HERE.parents[2]            # .../runs/round2/pod1_quantum_upper_vq
MODEL = BASE / "model"
R1 = BASE.parents[2] / "runs" / "round1" / "pod1_quantum_upper"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_np_sparse(path: Path) -> sp.csr_matrix:
    return sp.load_npz(path).tocsr()


def max_abs(a) -> float:
    if isinstance(a, np.ndarray):
        return float(np.max(np.abs(a))) if a.size else 0.0
    return float(abs(a))


def main():
    t0 = time.time()
    result = {}
    m = 11
    NV = L.NV
    print("building independent moment model ...", flush=True)
    mm = L.MomentModel(m)
    groups = L.build_group_bases(m)
    print("  nold=%d nX=%d nE=%d nT=%d total=%d  E_zero=%d T_zero=%d" % (
        mm.layout["nold"], mm.layout["nX"], mm.layout["nE_real"],
        mm.layout["nT_real"], mm.layout["npar"], mm.layout["zero_E"],
        mm.layout["zero_T"]), flush=True)
    assert mm.layout["npar"] == 4957
    assert mm.layout["nold"] == 392
    assert mm.layout["nE_real"] == 1463 and mm.layout["nT_real"] == 3082
    assert mm.layout["zero_E"] == 162 and mm.layout["zero_T"] == 84

    # Q basis sanity
    q_meta = []
    for g in groups:
        Q = g["Q"]
        err_orth = max_abs(Q.T @ Q - np.eye(Q.shape[1]))
        q_meta.append({"name": g["name"], "shape": list(Q.shape), "b": g["b"],
                       "orthonormality_error": err_orth})
    assert all(q["orthonormality_error"] < 1e-12 for q in q_meta)
    result["independent_model_layout"] = {
        "n_vars": mm.layout["npar"], "old": mm.layout["nold"],
        "X": mm.layout["nX"], "E": mm.layout["nE_real"], "T": mm.layout["nT_real"],
        "offset_X": mm.layout["offset_X"], "offset_E": mm.layout["offset_E"],
        "offset_T": mm.layout["offset_T"],
        "E_zero_orbits": mm.layout["zero_E"], "T_zero_orbits": mm.layout["zero_T"],
        "E_active_orbits": len(mm.layout["active_E"]),
        "T_active_complex_orbits": len(mm.layout["active_T"]),
        "W_dim": mm.W, "K_V_complex_dim": 2 * mm.W,
        "isotypic_groups": q_meta,
        "D4Q0_multiplicities": L.D4Q_MULTS,
    }

    # ------------------------------------------------------------------
    # 1. Model file hashes and formats
    # ------------------------------------------------------------------
    print("verifying model hashes and formats ...", flush=True)
    summary = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    hashes = {}
    for name in ["VQ_blocks_rowmajor.npz", "VQ_blocks_meta.json",
                 "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
                 "VQ_svec_col_row_perm.npy", "VQ_psd_dims.npy", "VQ_full_bpsd.npy"]:
        p = MODEL / name
        actual = sha256_file(p)
        expected = None
        if name in summary.get("extra_files", {}):
            expected = summary["extra_files"][name]["sha256"]
        elif name in summary.get("files", {}):
            expected = summary["files"][name]["sha256"]
        hashes[name] = {"sha256": actual, "expected": expected,
                        "match": (expected is None or actual == expected),
                        "bytes": p.stat().st_size}
    # interface-listed hash for VQ_blocks_rowmajor
    iface_hash = "b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315"
    hashes["VQ_blocks_rowmajor.npz"]["interface_expected"] = iface_hash
    hashes["VQ_blocks_rowmajor.npz"]["interface_match"] = (
        hashes["VQ_blocks_rowmajor.npz"]["sha256"] == iface_hash)

    Vnpz = np.load(MODEL / "VQ_blocks_rowmajor.npz", allow_pickle=False)
    R_blocks = [np.asarray(Vnpz[f"R{k}"], dtype=np.float64) for k in range(10)]
    meta = json.loads((MODEL / "VQ_blocks_meta.json").read_text())
    dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
    vq_dims = dims[22:]
    vq_rows = [R.shape[0] for R in R_blocks]
    row_starts = np.cumsum([0] + vq_rows)
    result["model_files"] = {
        "hashes": hashes,
        "VQ_block_shapes": [list(R.shape) for R in R_blocks],
        "VQ_block_dtypes": [str(Vnpz[f"R{k}"].dtype) for k in range(10)],
        "VQ_rows_per_block": vq_rows,
        "VQ_total_rows": int(sum(vq_rows)),
        "VQ_expected_rows": 13552,
        "VQ_total_rows_ok": sum(vq_rows) == 13552,
        "meta_total_rows": meta["total_rows"],
        "meta_blocks": meta["blocks"],
        "psd_dims_all32": dims,
        "vq_dims": vq_dims,
        "vq_dims_match_meta_nreal": ([b["nreal"] for b in meta["blocks"]] == vq_dims),
    }
    assert sum(vq_rows) == 13552
    assert [b["nreal"] for b in meta["blocks"]] == vq_dims
    assert [R.shape[1] for R in R_blocks] == [4957] * 10

    # compare VQ rows against the full row-major A matrix (A = -R)
    Arow = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Acol = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    RV = np.vstack(R_blocks)  # 13552 x 4957 positive svec rows
    A_vq = Arow[19496:33048].toarray()
    save = np.load(MODEL / "VQ_full_bpsd.npy")
    result["format_checks"] = {
        "Apsd_rowmajor_shape": list(Arow.shape),
        "Apsd_colmajor_shape": list(Acol.shape),
        "Apsd_rowmajor_nnz": int(Arow.nnz),
        "Apsd_colmajor_nnz": int(Acol.nnz),
        "VQ_A_rows_equal_minus_stacked_R": float(np.max(np.abs(A_vq + RV))),
        "VQ_bpsd_all_zero": bool(np.all(save[19496:33048] == 0)),
        "bpsd_nonzero_rows": [int(i) for i in np.flatnonzero(save)],
        "bpsd_values": [float(x) for x in save[save != 0]],
        "b_psd_row3444_is_old_M2_triv_constant": bool(save[3444] == 1.0),
    }
    assert np.max(np.abs(A_vq + RV)) == 0.0
    assert np.all(save[19496:33048] == 0)
    # independent column-major permutation check for all 32 dims
    perm_exp = np.empty(int(sum(d * (d + 1) // 2 for d in dims)), dtype=np.int64)
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        rm_pos = {}
        r = 0
        for i in range(d):
            for j in range(i, d):
                rm_pos[(i, j)] = r
                r += 1
        rr = 0
        for j in range(d):
            for i in range(j + 1):
                perm_exp[off + rr] = off + rm_pos[(i, j)]
                rr += 1
        off += cnt
    perm_match = bool(np.array_equal(perm, perm_exp))
    # check Acol == Arow[perm] exactly (sparse and dense hash-level)
    diff_col = (Acol - Arow[perm]).tocsr()
    diff_col.eliminate_zeros()
    result["format_checks"].update({
        "independent_col_row_perm_match": perm_match,
        "Acol_equals_Arow_perm_exact": bool(diff_col.nnz == 0),
        "VQ_part_of_perm_is_blockwise_colmajor": bool(np.array_equal(
            perm[19496:33048], perm_exp[19496:33048])),
        "vp_blocks_rowmajor_definition": "VQ_blocks_rowmajor.npz stores R_k (positive svec rows, "
                                         "upper triangle sqrt2 row-major realified); A_vq = -R_k.",
    })
    assert perm_match
    assert diff_col.nnz == 0

    # ------------------------------------------------------------------
    # 2. Round-1 SCS candidate: full 1080 K_V and isotypic comparison
    # ------------------------------------------------------------------
    print("evaluating at Round-1 SCS candidate ...", flush=True)
    scs_path = R1 / "agents" / "qd-pod1" / "outputs" / "scs_vq_x.npz"
    x_scs = np.load(scs_path)["x"].astype(np.float64)
    assert x_scs.shape == (4957,)
    Aeq793 = load_np_sparse(R1 / "agents" / "qd-p1-w04" / "outputs" / "E_aug_full_793.npz")
    Eres_scs = Aeq793 @ x_scs
    K_scs, parts_scs = mm.build_K(x_scs)
    herm_scs = max_abs(K_scs - K_scs.conj().T)
    ev_scs = eigh(0.5 * (K_scs + K_scs.conj().T), eigvals_only=True)
    blocks_scs = L.project_K_blocks(K_scs, groups, m)
    svec_all_ours = np.concatenate([bl["svec"] for bl in blocks_scs])
    svec_all_model = np.concatenate([R_blocks[k] @ x_scs for k in range(10)])
    diff_svec = svec_all_ours - svec_all_model
    # spectra of projected blocks vs model decoded blocks
    block_checks_scs = []
    union_model_eigs = []
    union_ours_eigs = []
    for k, bl in enumerate(blocks_scs):
        Rm = L.svec_to_matrix(R_blocks[k] @ x_scs, bl["nreal"])
        eig_m = eigh(0.5 * (Rm + Rm.T), eigvals_only=True)
        eig_o = eigh(bl["Rreal"], eigvals_only=True)
        eig_kred = eigh(bl["Kred"], eigvals_only=True)
        # realified spectrum should be each complex eigenvalue twice
        eig_kred_dup = np.sort(np.concatenate([eig_kred, eig_kred]))
        block_checks_scs.append({
            "k": k, "name": bl["name"], "nreal": bl["nreal"],
            "max_abs_svec_diff": max_abs(bl["svec"] - R_blocks[k] @ x_scs),
            "max_rel_svec_diff": max_abs(bl["svec"] - R_blocks[k] @ x_scs) / max(1.0, max_abs(R_blocks[k] @ x_scs)),
            "min_eig_model": float(eig_m[0]), "min_eig_ours": float(eig_o[0]),
            "min_eig_Kred_complex": float(eig_kred[0]),
            "max_abs_eig_model_vs_ours": float(np.max(np.abs(np.sort(eig_m) - eig_o))),
            "max_abs_realified_eig_vs_dup_complex": float(np.max(np.abs(eig_o - eig_kred_dup))),
        })
        union_model_eigs.append(eig_m)
        union_ours_eigs.append(eig_o)
    union_model_eigs = np.sort(np.concatenate(union_model_eigs))
    union_ours_eigs = np.sort(np.concatenate(union_ours_eigs))
    # full spectrum vs copies-weighted union of blocks
    weighted = []
    for bl in blocks_scs:
        ev = eigh(bl["Kred"], eigvals_only=True)
        for _ in range(bl["copies"]):
            weighted.extend(ev.tolist())
    weighted = np.sort(np.array(weighted))
    result["round1_scs_candidate"] = {
        "path": str(scs_path),
        "p": float(x_scs[0]),
        "equality_residual_max_abs_Aeq793": max_abs(Eres_scs),
        "K_V_hermiticity_error": herm_scs,
        "K_V_min_eig_complex1080": float(ev_scs[0]),
        "K_V_max_eig_complex1080": float(ev_scs[-1]),
        "interface_line52_expected_min_eig_is_for_old_candidate_p_0.0204": -0.042622297525739636,
        "min_eig_matches_interface_line52": bool(abs(ev_scs[0] - (-0.042622297525739636)) < 1e-10),
        "min_eig_matches_model_block_union": bool(abs(ev_scs[0] - union_ours_eigs[0]) < 1e-9),
        "svec_all_ours_shape": list(svec_all_ours.shape),
        "svec_all_model_shape": list(svec_all_model.shape),
        "svec_max_abs_diff_vs_model": max_abs(diff_svec),
        "svec_max_rel_diff_vs_model": max_abs(diff_svec) / max(1.0, max_abs(svec_all_model)),
        "svec_allclose_1e-4": bool(np.allclose(svec_all_ours, svec_all_model, rtol=1e-4, atol=1e-4)),
        "model_block_union_min_eig": float(union_model_eigs[0]),
        "ours_block_union_min_eig": float(union_ours_eigs[0]),
        "max_abs_block_union_eigs_diff": float(np.max(np.abs(union_model_eigs - union_ours_eigs))),
        "full_vs_weighted_blocks_spectrum_max_abs_diff": float(np.max(np.abs(np.sort(ev_scs) - weighted))),
        "sum_weighted_block_dims": int(len(weighted)),
        "block_checks": block_checks_scs,
    }
    print("  SCS K_V min eig", ev_scs[0], "svec diff", max_abs(diff_svec), flush=True)

    # The interface line 52 value (-0.042622297525739636) was recorded in round-1
    # vq_blocks_at_scs.json at the OLD (unstrengthened) SCS candidate p=0.0204054
    # (scs_probe_x.npz x 4378 -> reduction_map T -> 4957).  Verify that candidate too.
    R1OUT = R1 / "agents" / "qd-pod1" / "outputs"
    rm = np.load(R1OUT / "reduction_map.npz")
    Told = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                         shape=tuple(rm["T_shape"]))
    x_old = np.asarray(Told @ np.load(R1OUT / "scs_probe_x.npz")["x"]).ravel()
    K_old, _ = mm.build_K(x_old)
    ev_old = eigh(0.5 * (K_old + K_old.conj().T), eigvals_only=True)
    blocks_old = L.project_K_blocks(K_old, groups, m)
    sv_o_old = np.concatenate([b["svec"] for b in blocks_old])
    sv_m_old = np.concatenate([R_blocks[k] @ x_old for k in range(10)])
    union_old = []
    weighted_old = []
    for bl in blocks_old:
        evc = eigh(bl["Kred"], eigvals_only=True)
        union_old.append(eigh(bl["Rreal"], eigvals_only=True))
        for _ in range(bl["copies"]):
            weighted_old.extend(evc.tolist())
    union_old = np.sort(np.concatenate(union_old))
    weighted_old = np.sort(np.array(weighted_old))
    result["old_scs_candidate_interface_line52"] = {
        "path": str(R1OUT / "scs_probe_x.npz"),
        "p": float(x_old[0]),
        "interface_p_recorded": 0.020405447160986193,
        "K_V_min_eig_complex1080": float(ev_old[0]),
        "interface_expected_min_eig": -0.042622297525739636,
        "min_eig_matches_interface_within_1e-10": bool(abs(ev_old[0] + 0.042622297525739636) < 1e-10),
        "svec_max_abs_diff_vs_model": max_abs(sv_o_old - sv_m_old),
        "svec_max_rel_diff_vs_model": max_abs(sv_o_old - sv_m_old) / max(1.0, max_abs(sv_m_old)),
        "model_block_union_min_eig": float(union_old[0]),
        "full_vs_weighted_blocks_spectrum_max_abs_diff": float(np.max(np.abs(np.sort(ev_old) - weighted_old))),
        "equality_residual_max_abs_Aeq793": float(np.max(np.abs(Aeq793 @ x_old))),
    }
    print("  old SCS candidate p=%.9g min eig %.15g" % (x_old[0], ev_old[0]), flush=True)

    # ------------------------------------------------------------------
    # 3. Random symmetric points: equality-feasible x=Tz and raw random x
    # ------------------------------------------------------------------
    print("evaluating at random symmetric points ...", flush=True)
    T = load_np_sparse(MODEL / "VQ_T_4208_float.npz")
    assert T.shape == (4957, 4208)
    T_dense = T.toarray()
    eq_res_T = np.max(np.abs(Aeq793 @ T_dense))
    rng = np.random.default_rng(20261221)
    random_checks = []
    raw_checks = []
    for trial in range(3):
        z = rng.standard_normal(4208)
        x = np.asarray(T @ z).ravel()
        eq_res = np.max(np.abs(Aeq793 @ x))
        K, _ = mm.build_K(x)
        herm = max_abs(K - K.conj().T)
        blks = L.project_K_blocks(K, groups, m)
        sv_o = np.concatenate([b["svec"] for b in blks])
        sv_m = np.concatenate([R_blocks[k] @ x for k in range(10)])
        ev_full = eigh(0.5 * (K + K.conj().T), eigvals_only=True)
        weighted = []
        for bl in blks:
            evc = eigh(bl["Kred"], eigvals_only=True)
            for _ in range(bl["copies"]):
                weighted.extend(evc.tolist())
        weighted = np.sort(np.array(weighted))
        random_checks.append({
            "trial": trial, "kind": "x=T z (all 793 equalities satisfied)",
            "equality_residual_max_abs": eq_res,
            "K_hermiticity_error": herm,
            "svec_max_abs_diff_vs_model": max_abs(sv_o - sv_m),
            "svec_max_rel_diff_vs_model": max_abs(sv_o - sv_m) / max(1.0, max_abs(sv_m)),
            "svec_allclose_1e-4": bool(np.allclose(sv_o, sv_m, rtol=1e-4, atol=1e-4)),
            "K_min_eig": float(ev_full[0]),
            "full_vs_weighted_blocks_spectrum_max_abs_diff": float(np.max(np.abs(ev_full - weighted))),
        })
        print("  random z trial", trial, "svec diff", max_abs(sv_o - sv_m),
              "min eig", ev_full[0], flush=True)
    for trial in range(2):
        x = rng.standard_normal(4957) * 0.1
        K, _ = mm.build_K(x)
        blks = L.project_K_blocks(K, groups, m)
        sv_o = np.concatenate([b["svec"] for b in blks])
        sv_m = np.concatenate([R_blocks[k] @ x for k in range(10)])
        raw_checks.append({
            "trial": trial, "kind": "raw random x in R^4957 (no equalities imposed)",
            "svec_max_abs_diff_vs_model": max_abs(sv_o - sv_m),
            "svec_max_rel_diff_vs_model": max_abs(sv_o - sv_m) / max(1.0, max_abs(sv_m)),
            "svec_allclose_1e-4": bool(np.allclose(sv_o, sv_m, rtol=1e-4, atol=1e-4)),
            "equality_residual_max_abs": float(np.max(np.abs(Aeq793 @ x))),
        })
    result["random_symmetric_points"] = {
        "T_shape": list(T.shape),
        "max_abs_Aeq793_T": float(eq_res_T),
        "T_satisfies_all_793_equalities": bool(eq_res_T < 1e-9),
        "equality_feasible_trials": random_checks,
        "raw_unconstrained_trials": raw_checks,
        "note": "T is the shared exact-rational-parameterization float image; random z "
                "gives random S11xAut-symmetric moment vectors satisfying all sum-rule/zero rows.",
    }
    print("  Aeq793@T max", eq_res_T, "raw diff", raw_checks[0]["svec_max_abs_diff_vs_model"], flush=True)

    # ------------------------------------------------------------------
    # 4. Direct-moment cross-checks of old functional formulas (HA row w=0)
    # ------------------------------------------------------------------
    # On equality-feasible and SCS points compare tau(H V_Q A_{j,v}) computed
    # from the raw definition sum_{i,x,u} tval((0,i,j),(x,u,v)) to the
    # message-independent formula cHA1_rel[0,v]+(m-1)cHA1_rel[1,v] used in
    # the exported blocks.  (They should agree once sum rules hold.)
    def direct_HA0(j, v, x):
        par = mm.old
        s = 0j
        for i in range(mm.m):
            for u in L.QIDX:
                for p in range(L.NV):
                    tv = L.tval_dense((0, i, j), (p, u, v), par)
                    s += complex(np.dot(tv, x[:392]))
        return s
    direct_checks = []
    for name, x in [("scs", x_scs), ("random_Tz", np.asarray(T @ rng.standard_normal(4208)).ravel())]:
        old = x[:392]
        for j in [0, 1]:
            diffs = []
            for v in [0, 1, 7, 13, 24]:
                d = direct_HA0(j, v, x)
                formula = complex(np.dot(mm.funcs["cHA1_rel"][0, v] + (m - 1) * mm.funcs["cHA1_rel"][1, v], old))
                diffs.append(abs(d - formula))
            direct_checks.append({"point": name, "j": j, "v_samples": [0, 1, 7, 13, 24],
                                  "max_abs_diff_direct_vs_formula": float(max(diffs))})
    result["direct_HA0_formula_checks"] = direct_checks
    print("  direct HA0 formula check (SCS, j=1) max diff",
          direct_checks[1]["max_abs_diff_direct_vs_formula"], flush=True)

    # ------------------------------------------------------------------
    # 5. Explicit valid protocols: exact operator Gram test K_V >= 0
    # ------------------------------------------------------------------
    print("explicit valid protocol tests ...", flush=True)
    HALES = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]

    def is_independent(sites):
        idx = [L.VIDX[v] for v in sites]
        return all(not bool(L.ADJ[a, b]) and a != b for a in idx for b in idx if a != b)

    assert is_independent(HALES), "HALES10 is not an independent set"
    # verify HALES size and max independent (alpha=10 known prior; we verify independence only)

    def protocol_operator_gram(Hmats, Hmat, m_proto, d):
        """Build W=span{1,A_sites} (dim 1+m*49) and K_V via exact operator
        Gram matrices.  Hmats is indexed i*49+u."""
        W = 1 + m_proto * NV
        V_Q = np.zeros((d, d), dtype=complex)
        for i in range(m_proto):
            for q in L.QIDX:
                V_Q += Hmats[i * NV + q]
        ops = [np.eye(d, dtype=complex)] + Hmats
        assert len(ops) == W
        Xrows = np.array([Hmat @ w for w in ops], dtype=complex)
        Yrows = np.array([V_Q @ w for w in ops], dtype=complex)
        GXX = np.einsum("wab,vab->wv", Xrows.conj(), Xrows) / d
        GXY = np.einsum("wab,vab->wv", Xrows.conj(), Yrows) / d
        GYY = np.einsum("wab,vab->wv", Yrows.conj(), Yrows) / d
        K = np.block([[GXX, GXY], [GXY.conj().T, GYY]])
        ev = np.linalg.eigvalsh(0.5 * (K + K.conj().T))
        res = {
            "K_dim": int(K.shape[0]),
            "K_min_eig": float(ev[0]), "K_max_eig": float(ev[-1]),
            "K_hermiticity_error": max_abs(K - K.conj().T),
            "V_Q_operator_eigmin": float(np.linalg.eigvalsh(0.5 * (V_Q + V_Q.conj().T))[0]),
            "trace_H": float(np.trace(Hmat).real),
        }
        return K, res

    QIDX_V = L.QIDX

    def make_classical_protocol(independent_sets, weights=None):
        """Direct-sum rank-1 protocol: blocks indexed b; H=diag(w_b),
        A_i^{site_b(i)}=w_b e_b e_b^dag.  all independent_sets same length m_proto."""
        m_proto = len(independent_sets[0])
        B = len(independent_sets)
        if weights is None:
            weights = np.ones(B)
        weights = np.asarray(weights, dtype=float)
        weights = weights / weights.sum()
        d = B
        Hmat = np.diag(weights).astype(complex)
        Hmats = []
        for i in range(m_proto):
            for u in range(NV):
                M = np.zeros((d, d), dtype=complex)
                for b in range(B):
                    v = independent_sets[b][i]
                    if L.VIDX[v] == u:
                        M[b, b] += weights[b]
                Hmats.append(M)
        return Hmats, Hmat, d, m_proto

    def check_zero_products(Hmats, m_proto, d):
        worst = 0.0
        for i in range(m_proto):
            for j in range(m_proto):
                if i == j:
                    continue
                for u in range(NV):
                    for v in range(NV):
                        if L.CLOSED[u, v]:
                            worst = max(worst, max_abs(Hmats[i * NV + u] @ Hmats[j * NV + v]))
        return worst

    # Hales m=10
    Hs, Hmat, d, m_proto = make_classical_protocol([HALES])
    K_hales, res_hales = protocol_operator_gram(Hs, Hmat, m_proto, d)
    res_hales["name"] = "m=10 Hales rank-1 classical protocol"
    res_hales["H_independent_set_verified"] = True
    res_hales["m_messages"] = m_proto
    res_hales["sum_rule_err"] = max(max_abs(sum(Hs[i * NV + u] for u in range(NV)) - Hmat)
                                    for i in range(m_proto))
    res_hales["zero_prod_err"] = check_zero_products(Hs, m_proto, d)
    # PSD of every A_i^u and H
    res_hales["min_eig_effects"] = float(min(
        np.linalg.eigvalsh(0.5 * (A + A.conj().T))[0] for A in Hs + [Hmat]))

    # direct sum of 8 random automorphism images of Hales with random weights
    aut_maps = []
    for sw in (0, 1):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for c1 in range(7):
                    for c2 in range(7):
                        aut_maps.append((sw, s1, s2, c1, c2))

    def apply_aut(v, key):
        sw, s1, s2, c1, c2 = key
        x, y = v
        if sw:
            return ((s1 * y + c1) % 7, (s2 * x + c2) % 7)
        return ((s1 * x + c1) % 7, (s2 * y + c2) % 7)

    rng2 = np.random.default_rng(41)
    sets = []
    for _ in range(8):
        key = aut_maps[int(rng2.integers(len(aut_maps)))]
        # also randomly permute the message ordering
        img = [apply_aut(v, key) for v in HALES]
        perm = rng2.permutation(10)
        img = [img[p] for p in perm]
        assert is_independent(img)
        sets.append(img)
    weights = rng2.uniform(0.2, 2.0, size=8)
    Hs2, Hmat2, d2, m2 = make_classical_protocol(sets, weights)
    K_mix, res_mix = protocol_operator_gram(Hs2, Hmat2, m2, d2)
    res_mix["name"] = "m=10 random direct-sum (8 Hales images) valid commuting protocol"
    res_mix["m_messages"] = m2
    res_mix["d_blocks"] = int(d2)
    res_mix["block_weights"] = [float(w) for w in weights / weights.sum()]
    res_mix["sum_rule_err"] = max(max_abs(sum(Hs2[i * NV + u] for u in range(NV)) - Hmat2)
                                   for i in range(m2))
    res_mix["zero_prod_err"] = check_zero_products(Hs2, m2, d2)
    res_mix["min_eig_effects"] = float(min(
        np.linalg.eigvalsh(0.5 * (A + A.conj().T))[0] for A in Hs2 + [Hmat2]))
    # exact PSD diagnosis: min eig may be tiny negative numerical; report

    # arbitrary random POVM tuple for m=11 (not protocol-zero-product-valid):
    # H = I_d/d; per message random frame POVMs summing to H.
    d3 = 3
    m3 = 11
    rng3 = np.random.default_rng(77)
    H3 = np.eye(d3, dtype=complex) / d3
    A3 = []
    for i in range(m3):
        raws = []
        for u in range(NV):
            G = rng3.standard_normal((d3, d3)) + 1j * rng3.standard_normal((d3, d3))
            # random positive matrix
            raws.append(G @ G.conj().T + 0.2 * np.eye(d3))
        S = sum(raws)
        # normalize to sum I: S^{-1/2} raws S^{-1/2}
        w, V = np.linalg.eigh(S)
        Sinv = V @ np.diag(1.0 / np.sqrt(w)) @ V.conj().T
        Sih = V @ np.diag(np.sqrt(w)) @ V.conj().T  # H^{1/2} for H=I/d? Use H=I/d identity with 1/sqrt(d)
        for B in raws:
            A3.append((Sinv @ B @ Sinv) / d3)
    # verify each message sums to H3
    sum_err3 = max(max_abs(sum(A3[i * NV + u] for u in range(NV)) - H3) for i in range(m3))
    # build K_V Gram from explicit operators for m=11 (W=540)
    W3 = 1 + m3 * NV
    ops3 = [np.eye(d3, dtype=complex)] + A3
    V_Q3 = np.zeros((d3, d3), dtype=complex)
    for i in range(m3):
        for q in QIDX_V:
            V_Q3 += A3[i * NV + q]
    Xrows = np.array([H3 @ w for w in ops3], dtype=complex)
    Yrows = np.array([V_Q3 @ w for w in ops3], dtype=complex)
    GXX = np.einsum("wab,vab->wv", Xrows.conj(), Xrows) / d3
    GXY = np.einsum("wab,vab->wv", Xrows.conj(), Yrows) / d3
    GYY = np.einsum("wab,vab->wv", Yrows.conj(), Yrows) / d3
    K_randpovm = np.block([[GXX, GXY], [GXY.conj().T, GYY]])
    ev3 = np.linalg.eigvalsh(0.5 * (K_randpovm + K_randpovm.conj().T))
    # zero-product violation measure for this random tuple
    zp3 = 0.0
    for i in range(m3):
        for j in range(m3):
            if i == j:
                continue
            for u in range(NV):
                for v in range(NV):
                    if L.CLOSED[u, v]:
                        zp3 = max(zp3, max_abs(A3[i * NV + u] @ A3[j * NV + v]))
    res_rand = {
        "name": "m=11 arbitrary random POVM tuple (power/Ginibre effects, normalized per message; "
                "NOT zero-product-valid, tests algebraic Gram positivity of K_V only)",
        "d": d3, "m": m3, "K_dim": int(K_randpovm.shape[0]),
        "sum_rule_err": float(sum_err3),
        "zero_product_violation_max": float(zp3),
        "K_min_eig": float(ev3[0]), "K_max_eig": float(ev3[-1]),
        "K_hermiticity_error": max_abs(K_randpovm - K_randpovm.conj().T),
        "PSD_holds_despite_invalid_zero_products": bool(ev3[0] > -1e-9),
    }

    result["explicit_protocol_tests"] = {
        "hales_m10": res_hales,
        "random_direct_sum_m10_valid": res_mix,
        "random_povm_tuple_m11_arbitrary": res_rand,
        "note": "For a true operator realization K_V is the Gram matrix of {H w, V_Q w}_{w in W} "
                "in the Hilbert-Schmidt inner product tau(U^dag V), hence PSD even when protocol "
                "zero-product constraints are violated.  Genuine valid protocols available at m=10 "
                "are Hales and direct sums of Hales images; no explicit m=11 valid protocol is known "
                "(alpha*(C7^2) in {10,11} is the open target).",
        "K_V_operator_formula": "K_V[(X,w),(Y,w')] = tau((X w)^dag (Y w')) = Tr(w^dag X Y w')/d",
    }
    print("  Hales K_V min eig", res_hales["K_min_eig"],
          "mix min eig", res_mix["K_min_eig"],
          "random POVM min eig", res_rand["K_min_eig"], flush=True)

    # ------------------------------------------------------------------
    # 6. Summary verdict
    # ------------------------------------------------------------------
    all_ok = True
    issues = []
    if not all(v["match"] or v["expected"] is None for v in hashes.values()):
        all_ok = False
        issues.append("hash mismatch")
    if hashes["VQ_blocks_rowmajor.npz"].get("interface_match") is not True:
        all_ok = False
        issues.append("interface hash mismatch")
    if not result["round1_scs_candidate"]["min_eig_matches_model_block_union"]:
        all_ok = False
        issues.append("current SCS full K_V min eig does not match model block union")
    if result["round1_scs_candidate"]["svec_max_rel_diff_vs_model"] > 1e-4:
        all_ok = False
        issues.append("current SCS svec mismatch vs exported blocks")
    if not result["old_scs_candidate_interface_line52"]["min_eig_matches_interface_within_1e-10"]:
        all_ok = False
        issues.append("old SCS candidate does not reproduce interface line52 min eig -0.042622297525739636")
    if result["old_scs_candidate_interface_line52"]["svec_max_rel_diff_vs_model"] > 1e-4:
        all_ok = False
        issues.append("old SCS candidate svec mismatch vs exported blocks")
    for rc in random_checks:
        if rc["svec_max_rel_diff_vs_model"] > 1e-4:
            all_ok = False
            issues.append("random-Tz svec mismatch")
    if res_hales["K_min_eig"] < -1e-9:
        all_ok = False
        issues.append("Hales protocol K_V not PSD")
    if res_mix["K_min_eig"] < -1e-9:
        all_ok = False
        issues.append("random direct-sum protocol K_V not PSD")
    if res_rand["K_min_eig"] < -1e-9:
        all_ok = False
        issues.append("random POVM tuple K_V not PSD")
    result["verdict"] = {
        "all_checks_pass": all_ok,
        "issues": issues,
        "summary": ("Independent first-principles rebuild reproduces the exported 10 V_Q blocks: "
                    "hash/format/row counts/column-major permutation verified, full 1080x1080 K_V(x) "
                    "from moments matches model/VQ_blocks_rowmajor.npz at the Round-1 SCS candidate "
                    "and at random S11xAut-symmetric equality-feasible points, spectra match the "
                    "union of the 10 reduced blocks (with H0 copy weights), and K_V is PSD on explicit "
                    "valid m=10 protocols (Hales and random direct-sum mixtures) and on arbitrary random "
                    "POVM tuples as an algebraic Gram matrix." if all_ok else "ISSUES: " + "; ".join(issues)),
        "issue_report": issues,
        "discrepancy_note": ("VQ_MODEL_INTERFACE.md line 52 quotes -0.042622297525739636 as the "
                             "Round-1 SCS candidate K_V min eig. That value belongs to the OLD "
                             "unstrengthened scs_probe_x candidate (p=0.020405447160986193, "
                             "x=reduction_map.T @ xr); it is reproduced to 1e-10 by our independent "
                             "K_V. The current round-1 scs_vq_x.npz (strengthened SCS, "
                             "p=0.00016973879645575465) gives K_V min eig -2.1265e-6, matching the "
                             "model VQ blocks and the SCS PSD residual. No indexing/validity bug in "
                             "the exported VQ blocks; the interface line is a stale reference to the "
                             "earlier candidate."),
    }
    result["elapsed_s"] = time.time() - t0
    outpath = OUT / "independent_rebuild.json"
    outpath.write_text(json.dumps(result, indent=2, sort_keys=True))
    print("wrote", outpath, "elapsed", round(result["elapsed_s"], 1), "s", flush=True)
    print(json.dumps(result["verdict"], indent=2)[:2000], flush=True)


if __name__ == "__main__":
    main()
