#!/usr/bin/env python3
"""Independent reduced-vs-full spectrum verification for the V_Q Gram
localizer K_V of the Round-2 VQ-strengthened degree-4 clique-localizer model.

What is checked
---------------
For a parameter point x in R^4957 we build the FULL complex Hermitian
1080x1080 matrix K_V(x) in two ways:
  ROUTE A (direct): full-space moments assembled from the model's orbit /
      Hermiticity parametrization (old degree-3 functionals, X, E, T and the
      V_Q message-count formulas of the VQ_MODEL_INTERFACE).
  ROUTE B (permutation): prior w06 full K_0(Q0) matrix from
      clique_localizers.full_K_matrices, conjugated by the m=11 message
      permutations and summed: HA_V = sum_i P_i HA_0 P_i^T,
      AA_V = sum_i P_i AA_0 P_i^T (using V_Q^2 = sum_i B_i^2).
Then the 10 exported reduced blocks are reconstructed from the canonical
VQ_blocks_rowmajor.npz rows R_k (each row-major upper-triangle sqrt2
realified svec of a complex Hermitian master block repeated `copies` times).
The union of the reconstructed master-block spectra, with the H0-copy
multiplicities, is compared with the full 1080 eigenvalues.

Inputs are read-only. Writes only inside this agent directory.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR_W06 = (ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
             / "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
R1VQ = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
sys.path.insert(0, str(PRIOR_W06))
import clique_localizers as CL  # noqa: E402

M_DIM = 11
N = 49


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t_all = time.time()
    print("loading model...", flush=True)
    meta = json.loads((MODEL / "VQ_blocks_meta.json").read_text())
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    sha_manifest = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    hashes = {
        "canonical_VQ_blocks_sha256": sha256(MODEL / "VQ_blocks_rowmajor.npz"),
        "round1_vq_blocks_sha256": sha256(R1VQ / "vq_blocks.npz"),
        "published_VQ_blocks_sha256": sha_manifest["extra_files"]["VQ_blocks_rowmajor.npz"]["sha256"],
        "canonical_VQ_blocks_meta_sha256": sha256(MODEL / "VQ_blocks_meta.json"),
        "published_VQ_blocks_meta_sha256": sha_manifest["extra_files"]["VQ_blocks_meta.json"]["sha256"],
        "canonical_VQ_psd_labels_sha256": sha256(MODEL / "VQ_psd_labels.json"),
        "published_VQ_psd_labels_sha256": sha_manifest["extra_files"]["VQ_psd_labels.json"]["sha256"],
    }
    hashes["canonical_equals_round1"] = (hashes["canonical_VQ_blocks_sha256"]
                                         == hashes["round1_vq_blocks_sha256"])
    hashes["canonical_matches_published"] = (hashes["canonical_VQ_blocks_sha256"]
                                             == hashes["published_VQ_blocks_sha256"])
    print("hashes:", json.dumps(hashes, indent=2), flush=True)

    z = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    R = [z[f"R{k}"].astype(np.float64) for k in range(10)]
    R32 = [z[f"R{k}"] for k in range(10)]
    print("loaded R shapes:", [(r.shape, str(r32.dtype)) for r, r32 in zip(R, R32)], flush=True)

    print("building orbits/layout/functionals/groups...", flush=True)
    m, Nn = M_DIM, N
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    n = layout["npar"]
    nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    D = 1 + m * Nn
    M = orb["M"]
    msg, vert, vpair, orbTE, nte = orb["msg"], orb["vert"], orb["vpair"], orb["orbTE"], orb["nte"]
    assert n == 4957 and D == 540 and M == 539 and nE == 1463 and nT == 3082

    # --- independent bookkeeping of the 10 master blocks from group bases ---
    expected_names = [g["name"] + "_" + g["sector"] for g in groups]
    meta_names = [b["name"] for b in meta["blocks"]]
    assert expected_names == meta_names
    # group bases order: A1_triv,A1_std,A2_triv,A2_std,B1_triv,B1_std,B2_triv,B2_std,E_triv,E_std
    copies = [g["dimrho"] * (1 if g["sector"] == "triv" else (m - 2)) for g in groups]
    master_dims = [4 * g["b"] // 2 for g in groups]  # realified = 2*nc, nc=2b -> realified=4b, master nc=2b
    # note: _svec_rows_complex_psd on KV (nc=2b) returns nreal=2*nc=4b realified rows;
    # the complex master block has dimension nc=2b.
    master_dims = [2 * g["b"] for g in groups]
    nreal_dims = [4 * g["b"] for g in groups]
    print("expected names:", expected_names, flush=True)
    print("copies:", copies, "master_dims:", master_dims, "nreal:", nreal_dims, flush=True)
    assert sum(master_dims) == 224
    assert sum(d * c for d, c in zip(master_dims, copies)) == 1080
    assert sum(d * c for d, c in zip(nreal_dims, copies)) == 2160
    for k, g in enumerate(groups):
        b = g["b"]
        assert meta["blocks"][k]["b"] == b
        assert meta["blocks"][k]["nreal"] == 4 * b
        assert meta["blocks"][k]["rows"] == 4 * b * (4 * b + 1) // 2
        assert R32[k].shape == (meta["blocks"][k]["rows"], n)

    # vpair indexing helper (325 D4 vertex-pair orbits); same as model layout
    vp = vpair[np.ix_(vert, vert)]
    same_msg = (msg[:, None] == msg[None, :])

    def orbit_vals(param_map, x):
        vals = np.zeros(nte, dtype=complex)
        for o, plist in param_map.items():
            v = 0j
            for pidx, coef in plist:
                v += coef * x[pidx]
            vals[o] = v
        return vals

    def eval_full_direct(x):
        """Full 1080x1080 K_V(x) directly from the orbit/Hermiticity model."""
        x = np.asarray(x, dtype=float)
        assert x.shape == (n,)
        xold = x[:nold]
        cH2 = complex(funcs["cH2"] @ xold)
        cHA = complex(funcs["cHA"] @ xold)
        cA2 = complex(funcs["cA2"] @ xold)
        cH2A = complex(funcs["cH2A"] @ xold)
        cHA1_rel, cAH1_rel, cAA1_rel = funcs["cHA1_rel"], funcs["cAH1_rel"], funcs["cAA1_rel"]
        cHA1_v = ((cHA1_rel[0] + (m - 1) * cHA1_rel[1]) @ xold)[vert]
        cAH1_v = ((cAH1_rel[0] + (m - 1) * cAH1_rel[1]) @ xold)[vert]
        cAA1_v = ((cAA1_rel[0] + (m - 1) * cAA1_rel[1]) @ xold)[vert]
        Xmat = x[offX:offX + nX][orb["orbX"]]  # (M,M) real symmetric orbit values
        evals = orbit_vals(layout["E_param"], x)
        tvals = orbit_vals(layout["T_param"], x)
        # E_V and T_V pair values from the message-category formulas
        e_rel = np.where(
            same_msg,
            evals[0 * 325 + vp] + (m - 1) * evals[3 * 325 + vp],
            evals[1 * 325 + vp] + evals[2 * 325 + vp] + (m - 2) * evals[4 * 325 + vp],
        )
        t_rel = np.where(
            same_msg,
            tvals[0 * 325 + vp] + (m - 1) * tvals[3 * 325 + vp],
            tvals[1 * 325 + vp] + tvals[2 * 325 + vp] + (m - 2) * tvals[4 * 325 + vp],
        )
        HH = np.zeros((D, D), dtype=complex)
        HA = np.zeros((D, D), dtype=complex)
        AA = np.zeros((D, D), dtype=complex)
        HH[0, 0] = cH2
        HH[0, 1:] = cH2A
        HH[1:, 0] = np.conj(cH2A)
        HH[1:, 1:] = Xmat
        HA[0, 0] = m * cHA
        HA[0, 1:] = cHA1_v
        HA[1:, 0] = cAH1_v
        HA[1:, 1:] = t_rel
        AA[0, 0] = m * cA2
        AA[0, 1:] = cAA1_v
        AA[1:, 0] = np.conj(cAA1_v)
        AA[1:, 1:] = e_rel
        K = np.block([[HH, HA], [HA.conj().T, AA]])
        return K, {"HH": HH, "HA": HA, "AA": AA}

    def eval_full_permuted(x):
        """Alternative full K_V from prior full K_0 and message permutations."""
        K0 = CL.full_K_matrices(m, layout, orb, funcs, x)
        assert K0.shape == (2 * D, 2 * D)
        HH = K0[:D, :D]
        # message-swap permutations on word space: 0 fixed; sites (j,v) -> (swap(0,i)(j),v)
        HA_sum = np.zeros((D, D), dtype=complex)
        AA_sum = np.zeros((D, D), dtype=complex)
        HH_err = 0.0
        for i in range(m):
            perm = np.arange(D)
            for j in range(m):
                jj = i if j == 0 else (0 if j == i else j)
                perm[1 + j * Nn:1 + (j + 1) * Nn] = np.arange(1 + jj * Nn, 1 + (jj + 1) * Nn)
            fperm = np.concatenate([perm, D + perm])
            Ki = K0[np.ix_(fperm, fperm)]
            HH_err = max(HH_err, float(np.max(np.abs(Ki[:D, :D] - HH))))
            HA_sum += Ki[:D, D:]
            AA_sum += Ki[D:, D:]
        K = np.block([[HH, HA_sum], [HA_sum.conj().T, AA_sum]])
        return K, HH_err

    def reconstruct_block(k, x):
        """Reconstruct the realified symmetric matrix and its complex master."""
        b = groups[k]["b"]
        nc = 2 * b
        nreal = 2 * nc  # 4b
        rows = nreal * (nreal + 1) // 2
        v = R[k] @ x
        assert v.shape == (rows,)
        Mat = np.zeros((nreal, nreal), dtype=float)
        r = 0
        for i in range(nreal):
            for j in range(i, nreal):
                val = v[r] / np.sqrt(2.0) if i != j else v[r]
                Mat[i, j] = val
                Mat[j, i] = val
                r += 1
        # realified complex Hermitian form: [[Re,-Im],[Im,Re]]
        real_err = float(np.max(np.abs(Mat[:nc, :nc] - Mat[nc:, nc:])))
        # For K = Re + i Im (Im antisymmetric) the realification is
        # [[Re,-Im],[Im,Re]]; hence bottom-left == top-right.T.
        cross_err = float(np.max(np.abs(Mat[nc:, :nc] - Mat[:nc, nc:].T)))
        Kc = Mat[:nc, :nc] - 1j * Mat[:nc, nc:]
        herm_err = float(np.max(np.abs(Kc - Kc.conj().T)))
        ev_c = np.linalg.eigvalsh(0.5 * (Kc + Kc.conj().T))
        ev_r = np.linalg.eigvalsh(0.5 * (Mat + Mat.T))
        # sorted realified eigenvalues duplicate each master eigenvalue
        ev_c_from_r = 0.5 * (ev_r[::2] + ev_r[1::2])
        pair_err = float(np.max(np.abs(ev_r[::2] - ev_r[1::2])))
        pair_spec_err = float(np.max(np.abs(np.sort(ev_c) - np.sort(ev_c_from_r))))
        return {
            "Kc": Kc, "Mat": Mat, "ev_c": ev_c, "ev_r": ev_r,
            "real_err": real_err, "cross_err": cross_err,
            "herm_err": herm_err, "pair_err": pair_err,
            "pair_spec_err": pair_spec_err,
        }

    def evaluate_point(name, x, do_perm=True):
        t0 = time.time()
        x = np.asarray(x, dtype=float)
        K, mats = eval_full_direct(x)
        herm_err = float(np.max(np.abs(K - K.conj().T)))
        Ks = 0.5 * (K + K.conj().T)
        full_eigs = np.linalg.eigvalsh(Ks)
        res = {
            "name": name, "x_norm": float(np.linalg.norm(x)),
            "x_max_abs": float(np.max(np.abs(x))),
            "K_herm_err": herm_err,
            "full_min_eig": float(full_eigs[0]),
            "full_max_eig": float(full_eigs[-1]),
            "full_n_eigs": int(len(full_eigs)),
            "block_details": [],
        }
        if do_perm:
            Kp, hh_err = eval_full_permuted(x)
            res["perm_direct_max_abs_diff"] = float(np.max(np.abs(K - Kp)))
            res["perm_HH_perm_err"] = hh_err
        master_all = []
        real_all = []
        for k in range(10):
            rb = reconstruct_block(k, x)
            ev_c = rb["ev_c"]
            assert len(ev_c) == master_dims[k]
            master_all.append(ev_c)
            real_all.append(rb["ev_r"])
            res["block_details"].append({
                "k": k, "name": expected_names[k],
                "master_dim": int(master_dims[k]),
                "nreal": int(nreal_dims[k]),
                "rows": int(R32[k].shape[0]),
                "min_eig_master": float(ev_c[0]),
                "max_eig_master": float(ev_c[-1]),
                "realified_min_eig": float(rb["ev_r"][0]),
                "realified_max_eig": float(rb["ev_r"][-1]),
                "realification_real_err": rb["real_err"],
                "realification_cross_err": rb["cross_err"],
                "master_herm_err": rb["herm_err"],
                "pair_err": rb["pair_err"],
                "pair_spec_err": rb["pair_spec_err"],
            })
        # union over copies of master complex block eigenvalues
        union = np.concatenate([np.repeat(ev, c) for ev, c in zip(master_all, copies)])
        assert len(union) == 1080
        union_sorted = np.sort(union)
        full_sorted = full_eigs  # already sorted
        res["union_n_eigs"] = int(len(union_sorted))
        res["spectrum_max_abs_err"] = float(np.max(np.abs(union_sorted - full_sorted)))
        res["spectrum_max_rel_err"] = float(np.max(np.abs(union_sorted - full_sorted))
                                             / max(1.0, float(np.max(np.abs(full_sorted)))))
        res["spectrum_l2_err"] = float(np.linalg.norm(union_sorted - full_sorted))
        res["union_min_eig"] = float(union_sorted[0])
        res["union_max_eig"] = float(union_sorted[-1])
        res["min_eig_abs_err"] = float(abs(union_sorted[0] - full_sorted[0]))
        res["max_eig_abs_err"] = float(abs(union_sorted[-1] - full_sorted[-1]))
        # doubled comparison (full spectrum twice vs all realified block eigvals with copies)
        union_doubled = np.concatenate([np.repeat(ev_r, c) for ev_r, c in zip(real_all, copies)])
        full_doubled = np.sort(np.concatenate([full_eigs, full_eigs]))
        res["doubled_n_eigs"] = int(len(union_doubled))
        res["doubled_spectrum_max_abs_err"] = float(np.max(np.abs(np.sort(union_doubled) - full_doubled)))
        res["block_max_pair_err"] = float(max(b["pair_err"] for b in res["block_details"]))
        res["block_max_pair_spec_err"] = float(max(b["pair_spec_err"] for b in res["block_details"]))
        res["block_max_master_herm_err"] = float(max(b["master_herm_err"] for b in res["block_details"]))
        res["block_max_realification_real_err"] = float(max(b["realification_real_err"] for b in res["block_details"]))
        res["block_max_realification_cross_err"] = float(max(b["realification_cross_err"] for b in res["block_details"]))
        res["time_s"] = time.time() - t0
        print("%-22s full_min=% .6e union_min=% .6e spec_err=%.3e doubled_err=%.3e perm_diff=%.2e herm=%.1e t=%.1fs"
              % (name, res["full_min_eig"], res["union_min_eig"],
                 res["spectrum_max_abs_err"], res["doubled_spectrum_max_abs_err"],
                 res.get("perm_direct_max_abs_diff", float("nan")), herm_err, res["time_s"]),
              flush=True)
        return res

    points = []
    # 1. known round-1 SCS candidate (old reduced 4378 -> full via reduction_map)
    rm = np.load(R1VQ / "reduction_map.npz")
    # The old reduction_map stores T in CSC (indptr length = ncols+1 = 4379).
    T_old = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    x_scs_old = np.asarray(T_old @ np.load(R1VQ / "scs_probe_x.npz")["x"]).ravel()
    points.append(("scs_probe_round1", x_scs_old))
    points.append(("scs_vq_full_x", np.load(R1VQ / "scs_vq_x.npz")["x"]))
    points.append(("zero_x", np.zeros(n)))
    rng = np.random.default_rng(20261221)
    # random full parameter points (layout enforces Hermiticity conjugates)
    for k in range(5):
        points.append((f"rand_full_gauss_{k}", rng.normal(size=n)))
    points.append(("rand_full_small_1e-3", 1e-3 * rng.normal(size=n)))
    points.append(("rand_full_large_1e2", 1e2 * rng.normal(size=n)))
    points.append(("rand_full_rademacher", rng.choice([-1.0, 1.0], size=n)))
    # equality-consistent points x = T z from the canonical 4208-parameter map
    zt = np.load(MODEL / "VQ_T_4208_float.npz")
    fmt = zt["format"].item() if hasattr(zt["format"], "item") else zt["format"]
    if isinstance(fmt, bytes):
        fmt = fmt.decode()
    assert fmt == "csr"
    T4208 = sp.csr_matrix((zt["data"], zt["indices"], zt["indptr"]), shape=tuple(zt["shape"]))
    for k in range(3):
        zz = rng.normal(size=T4208.shape[1])
        points.append((f"rand_eq_consistent_{k}", np.asarray(T4208 @ zz).ravel()))
    # selected unit basis vectors (catch block/column mapping errors)
    basis_idx = [0, 1, 50, 391, 392, 400, 411, 412, 500, 1874, 1875, 2000, 3000, 4000, 4956]
    for j in basis_idx:
        e = np.zeros(n)
        e[j] = 1.0
        points.append((f"unit_e{j}", e))

    results = []
    for name, x in points:
        results.append(evaluate_point(name, x, do_perm=(name in (
            "scs_probe_round1", "scs_vq_full_x", "rand_full_gauss_0", "rand_full_gauss_1",
            "rand_eq_consistent_0", "zero_x"))))

    # aggregate
    key_names = ["scs_probe_round1", "scs_vq_full_x", "rand_full_gauss_0", "rand_full_gauss_1",
                 "rand_full_gauss_2", "rand_full_gauss_3", "rand_full_gauss_4",
                 "rand_full_small_1e-3", "rand_full_large_1e2", "rand_full_rademacher",
                 "rand_eq_consistent_0", "rand_eq_consistent_1", "rand_eq_consistent_2"]
    main_res = [r for r in results if r["name"] in key_names]
    agg = {
        "n_points_total": len(results),
        "n_main_random_model_points": len(main_res),
        "worst_spectrum_max_abs_err_over_main": float(max(r["spectrum_max_abs_err"] for r in main_res)),
        "worst_doubled_spectrum_max_abs_err_over_main": float(max(r["doubled_spectrum_max_abs_err"] for r in main_res)),
        "worst_spectrum_max_abs_err_over_all": float(max(r["spectrum_max_abs_err"] for r in results)),
        "worst_spectrum_max_rel_err_over_main": float(max(r["spectrum_max_rel_err"] for r in main_res)),
        "worst_spectrum_max_rel_err_over_all": float(max(r["spectrum_max_rel_err"] for r in results)),
        "worst_doubled_spectrum_max_abs_err_over_all": float(max(r["doubled_spectrum_max_abs_err"] for r in results)),
        "worst_perm_direct_max_abs_diff": float(max(r.get("perm_direct_max_abs_diff", 0.0) for r in results)),
        "worst_K_herm_err": float(max(r["K_herm_err"] for r in results)),
        "worst_block_pair_err": float(max(r["block_max_pair_err"] for r in results)),
        "worst_block_master_herm_err": float(max(r["block_max_master_herm_err"] for r in results)),
        "worst_block_realification_real_err": float(max(r["block_max_realification_real_err"] for r in results)),
        "worst_block_realification_cross_err": float(max(r["block_max_realification_cross_err"] for r in results)),
        "all_spectra_finite": bool(all(np.all(np.isfinite(r["full_min_eig"])) and
                                        np.isfinite(r["union_min_eig"]) for r in results)),
    }
    scs = next(r for r in results if r["name"] == "scs_probe_round1")
    agg["scs_probe_round1_full_min_eig"] = scs["full_min_eig"]
    agg["scs_probe_round1_union_min_eig"] = scs["union_min_eig"]
    agg["scs_probe_round1_published_full_min_eig"] = -0.042622297525739636
    agg["scs_probe_round1_published_full_min_eig_alt"] = -0.042622297477293514
    agg["scs_probe_round1_full_min_minus_published"] = float(
        scs["full_min_eig"] - (-0.042622297477293514))

    out = {
        "agent": "qd-p2-w15",
        "task": "task-42 round-2 independent VQ reduced-vs-full spectrum verification",
        "environment": {
            "python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
            "CUDA_VISIBLE_DEVICES": "",
            "numpy": str(np.__version__),
        },
        "model_paths": {
            "canonical_blocks": str(MODEL / "VQ_blocks_rowmajor.npz"),
            "meta": str(MODEL / "VQ_blocks_meta.json"),
            "labels": str(MODEL / "VQ_psd_labels.json"),
            "interface": str(CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md"),
        },
        "hashes": hashes,
        "block_bookkeeping": {
            "names": expected_names,
            "groups_b": [int(g["b"]) for g in groups],
            "master_complex_dims": [int(x) for x in master_dims],
            "nreal_dims": [int(x) for x in nreal_dims],
            "copies": [int(c) for c in copies],
            "sum_master_dim": int(sum(master_dims)),
            "sum_master_dim_times_copies": int(sum(d * c for d, c in zip(master_dims, copies))),
            "sum_nreal": int(sum(nreal_dims)),
            "sum_nreal_times_copies": int(sum(d * c for d, c in zip(nreal_dims, copies))),
            "full_K_dimension": 2 * D,
            "svec_convention": "row-major upper triangle, off-diagonal sqrt2; complex Hermitian nc=2b realified as [[Re,-Im],[Im,Re]] dimension 2*nc=4b",
            "copies_interpretation": "H0=S_{m-1} x D4(Q0) isotypic copies: dimrho*(1 if triv else m-2)",
        },
        "aggregate": agg,
        "points": results,
        "total_time_s": time.time() - t_all,
    }
    with open(OUT / "reduced_full_spectrum_check.json", "w") as f:
        json.dump(out, f, indent=2)
    print("aggregate:", json.dumps(agg, indent=2), flush=True)
    print("written", OUT / "reduced_full_spectrum_check.json", flush=True)


if __name__ == "__main__":
    main()
