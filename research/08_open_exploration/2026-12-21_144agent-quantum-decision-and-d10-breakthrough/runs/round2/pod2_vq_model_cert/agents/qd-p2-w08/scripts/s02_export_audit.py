#!/usr/bin/env python3
"""s02: independent audit of the sign-corrected Pod1 VQ export.

Checks:
  1. on-disk SHA-256 of every model file against current VQ_MODEL_SHA256.json;
  2. sign convention: bottom 13,552 rows of VQ_full_Apsd_rowmajor.npz equal
     -vstack(R0..R9) of VQ_blocks_rowmajor.npz (A=-R conic convention);
  3. reconstruct the 10 VQ reduced blocks at the Round-1 SCS pseudo-moment x
     (via reduction_map.npz) and at random symmetric x; rebuild the FULL
     1080x1080 K_V(x) from the moment formulas; compare realified spectra with
     multiplicity copies. This tests index/orbit/svec consistency (not protocol
     validity; SCS x is NOT a genuine protocol).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigvalsh

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = (ROOT / "research/08_open_exploration/"
            "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
AGENT = CAMPAIGN / "runs/round2/pod2_vq_model_cert/agents/qd-p2-w08"
OUT = AGENT / "outputs"
R2POD1 = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
R1POD1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
PRIOR_UPPER = (ROOT / "research/08_open_exploration/"
               "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/"
               "pod4_quantum_alpha/upper/agents/lq-p4u-w06")
sys.path.insert(0, str(PRIOR_UPPER))
import clique_localizers as CL  # noqa: E402

SQRT2 = np.sqrt(2.0)


def sha256_file(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def svec_to_real_sym(v, n):
    """Inverse of row-major upper-triangle sqrt2 svec -> n x n real symmetric."""
    M = np.zeros((n, n), dtype=np.float64)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / SQRT2 if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    assert r == len(v)
    return M


def build_vq_full(m, layout, orb, funcs, x):
    """Rebuild full 1080x1080 K_V(x) from the moment formulas."""
    nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nT, nE = layout["nT_real"], layout["nE_real"]
    x = np.asarray(x, dtype=np.float64)
    xold = x[:nold]
    msg, vert, vpair = orb["msg"], orb["vert"], orb["vpair"]
    M = orb["M"]
    nte = orb["nte"]
    cH2 = complex(funcs["cH2"] @ xold)
    cHA = complex(funcs["cHA"] @ xold)
    cA2 = complex(funcs["cA2"] @ xold)
    cH2A = funcs["cH2A"] @ xold
    cHA1_rel, cAH1_rel, cAA1_rel = (funcs["cHA1_rel"], funcs["cAH1_rel"],
                                    funcs["cAA1_rel"])
    cHA1_v = ((cHA1_rel[0] + (m - 1) * cHA1_rel[1]) @ xold)[vert]
    cAH1_v = ((cAH1_rel[0] + (m - 1) * cAH1_rel[1]) @ xold)[vert]
    cAA1_v = ((cAA1_rel[0] + (m - 1) * cAA1_rel[1]) @ xold)[vert]
    nX = layout["nX"]
    xX = x[offX:offX + nX]
    Xmat = xX[orb["orbX"]].astype(float)
    et = np.zeros(nte, dtype=complex)
    for o, plist in layout["T_param"].items():
        val = 0j
        for pidx, coef in plist:
            val += coef * x[pidx]
        et[o] = val
    ee = np.zeros(nte, dtype=complex)
    for o, plist in layout["E_param"].items():
        val = 0j
        for pidx, coef in plist:
            val += coef * x[pidx]
        ee[o] = val
    ms = msg[:, None] * np.ones((1, M), dtype=int)
    mt = np.ones((M, 1), dtype=int) * msg[None, :]
    vp = vpair[np.ix_(vert, vert)]
    same = ms == mt
    cat0, cat1, cat2, cat3, cat4 = (0 * 325 + vp, 1 * 325 + vp,
                                    2 * 325 + vp, 3 * 325 + vp, 4 * 325 + vp)
    t_rel = np.where(same, et[cat0] + (m - 1) * et[cat3],
                     et[cat1] + et[cat2] + (m - 2) * et[cat4])
    e_rel = np.where(same, ee[cat0] + (m - 1) * ee[cat3],
                     ee[cat1] + ee[cat2] + (m - 2) * ee[cat4])
    D = 1 + m * 49
    HH = np.empty((D, D), dtype=complex)
    HA = np.empty((D, D), dtype=complex)
    AA = np.empty((D, D), dtype=complex)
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
    KV = np.block([[HH, HA], [HA.conj().T, AA]])
    return KV


def main():
    t0 = time.time()
    out = {"description": "Independent audit of sign-corrected Pod1 VQ export "
                          "(hashes, A=-R convention, reduced/full spectrum identity)"}
    # ---- 1. hashes ----
    with open(R2POD1 / "VQ_MODEL_SHA256.json") as f:
        shasum = json.load(f)
    hash_rows = []
    ok_all = True
    entries = dict(shasum.get("files", {}))
    entries.update(shasum.get("extra_files", {}))
    for name, meta in entries.items():
        p = R2POD1 / name
        if not p.exists():
            hash_rows.append({"file": name, "exists": False})
            ok_all = False
            continue
        actual = sha256_file(p)
        match = (actual == meta["sha256"])
        ok_all = ok_all and match
        hash_rows.append({"file": name, "exists": True,
                          "expected": meta["sha256"], "actual": actual,
                          "bytes": p.stat().st_size, "match": bool(match)})
    out["hash_audit"] = {
        "manifest_exported_utc": shasum.get("exported_utc"),
        "sign_convention_manifest": shasum.get("sign_convention"),
        "n_files": len(hash_rows),
        "all_match_current_manifest": bool(ok_all),
        "rows": hash_rows,
    }
    print("hash audit: all match =", ok_all, "n =", len(hash_rows), flush=True)

    # ---- 2. sign convention ----
    with np.load(R2POD1 / "VQ_blocks_rowmajor.npz") as z:
        Rk = [np.asarray(z["R%d" % k], dtype=np.float64) for k in range(10)]
    Vstack = np.vstack(Rk)
    Apsd = sp.load_npz(R2POD1 / "VQ_full_Apsd_rowmajor.npz").tocsr()
    assert Apsd.shape == (33048, 4957)
    tail = Apsd[19496:, :].toarray()
    sign_diff = float(np.max(np.abs(tail + Vstack)))
    # total VQ row count / dims
    with open(R2POD1 / "VQ_blocks_meta.json") as f:
        vmeta = json.load(f)
    with open(R2POD1 / "VQ_psd_labels.json") as f:
        labels = json.load(f)
    out["sign_convention_audit"] = {
        "Apsd_shape": list(Apsd.shape),
        "vq_row_count": int(Vstack.shape[0]),
        "vq_expected_rows": int(sum(b["rows"] for b in vmeta["blocks"])),
        "max_abs_tail_plus_vstackR": sign_diff,
        "tail_equals_minus_R": bool(sign_diff < 1e-12),
        "full_psd_dims": [int(x) for x in labels["dims"]],
        "psd_rows_total": int(sum(d * (d + 1) // 2 for d in labels["dims"])),
    }
    print("sign audit: max|tail + R| =", sign_diff, flush=True)

    # ---- 3. build layout/functions for m=11 ----
    m = 11
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    n = layout["npar"]
    assert n == 4957, n
    groups = CL.build_group_bases(m)
    dimrho = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}
    copies = []
    for g in groups:
        name = g["name"] + "_" + g["sector"]
        c = dimrho[g["name"]] * (1 if g["sector"] == "triv" else (m - 2))
        copies.append({"block": name, "copies": int(c),
                       "nreal": int(4 * g["b"])})
    # match group order to vmeta order
    block_meta = vmeta["blocks"]
    assert len(block_meta) == len(copies) == 10
    for bm, cp in zip(block_meta, copies):
        assert bm["name"] == cp["block"], (bm["name"], cp["block"])
        assert bm["nreal"] == cp["nreal"]
    # verify weighted dimension
    dim_total = sum(cp["copies"] * cp["nreal"] for cp in copies)
    nreal_all = [bm["nreal"] for bm in block_meta]

    # ---- load SCS x ----
    rm = np.load(R1POD1 / "outputs/reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                      shape=tuple(rm["T_shape"]))
    with np.load(R1POD1 / "outputs/scs_probe_x.npz") as z:
        xr = np.asarray(z["x"], dtype=np.float64)
    x_scs = np.asarray(T @ xr, dtype=np.float64).ravel()
    assert x_scs.shape == (4957,)
    out["scs_x"] = {
        "reduced_dim": int(xr.shape[0]), "full_dim": int(x_scs.shape[0]),
        "p": float(x_scs[0]),
        "T_shape": list(T.shape),
    }

    def eval_reduced(x):
        mats = []
        for k, bm in enumerate(block_meta):
            nreal = bm["nreal"]
            v = Rk[k] @ x
            M = svec_to_real_sym(v, nreal)
            ev = eigvalsh(0.5 * (M + M.T), check_finite=False)
            mats.append(ev)
        return mats

    def compare_at(x, tag):
        red = eval_reduced(x)
        full = build_vq_full(m, layout, orb, funcs, x)
        herm = float(np.max(np.abs(full - full.conj().T)))
        full = 0.5 * (full + full.conj().T)
        evf = eigvalsh(full, check_finite=False)
        # realified complex Hermitian: each complex eigenvalue appears twice
        evf2 = np.sort(np.concatenate([evf, evf]))
        red_rep = []
        for ev, cp in zip(red, copies):
            red_rep.extend(list(ev) * cp["copies"])
        red_rep = np.sort(np.array(red_rep))
        assert len(red_rep) == len(evf2) == 2160, (len(red_rep), len(evf2))
        diff = float(np.max(np.abs(red_rep - evf2)))
        rec = {
            "tag": tag,
            "full_dim_complex": 1080,
            "full_min_eig": float(evf[0]),
            "reduced_realified_min_eig": float(red_rep[0]),
            "reduced_realified_max_eig": float(red_rep[-1]),
            "full_hermiticity_err": herm,
            "spectrum_max_abs_diff_reduced_vs_full": diff,
            "spectrum_max_rel_diff_reduced_vs_full": float(
                diff / max(1.0, abs(evf[0]), abs(evf[-1]))),
            "block_min_eigs": {bm["name"]: float(ev[0])
                               for bm, ev in zip(block_meta, red)},
            "block_n_below_-1e-9": {bm["name"]: int(np.sum(ev < -1e-9))
                                    for bm, ev in zip(block_meta, red)},
            "weighted_dim": int(sum(cp["copies"] * cp["nreal"]
                                    for cp in copies)),
        }
        print(tag, "full min eig", evf[0], "reduced min eig", red_rep[0],
              "spectrum diff", diff, flush=True)
        return rec

    out["copies"] = copies
    out["weighted_realified_dim"] = int(dim_total)
    out["evaluation_at_scs_x"] = compare_at(x_scs, "scs_x")
    rng = np.random.default_rng(20261221)
    rand_checks = []
    for t in range(2):
        xr_rand = rng.normal(size=n)
        rand_checks.append(compare_at(xr_rand, "random_x_%d" % t))
    out["evaluation_at_random_x"] = rand_checks
    out["summary"] = {
        "hashes_current_manifest_all_match": bool(ok_all),
        "sign_A_equals_minus_R": bool(sign_diff < 1e-12),
        "scs_min_eig_reported_by_pod1": -0.042622297525739636,
        "scs_min_eig_reproduced": out["evaluation_at_scs_x"][
            "reduced_realified_min_eig"],
        "spectrum_relative_tolerance": 1e-6,
        "float32_note": "VQ_blocks_rowmajor.npz stores R blocks as float32; "
                        "relative spectral agreement ~1e-8 is expected.",
        "scs_spectrum_matches_full_rel_tol_1e-6": bool(
            out["evaluation_at_scs_x"][
                "spectrum_max_rel_diff_reduced_vs_full"] < 1e-6),
        "all_random_spectra_match_full_rel_tol_1e-6": all(
            r["spectrum_max_rel_diff_reduced_vs_full"] < 1e-6
            for r in rand_checks),
        "note": "SCS x is a pseudo-moment, not a genuine protocol; this checks "
                "coefficient/index/symmetry-reduction consistency, while s01 "
                "checks the localizer validity on genuine exact protocols.",
    }
    out["runtime_sec"] = round(time.time() - t0, 2)
    with open(OUT / "s02_export_audit.json", "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("SUMMARY", out["summary"], flush=True)


if __name__ == "__main__":
    main()
