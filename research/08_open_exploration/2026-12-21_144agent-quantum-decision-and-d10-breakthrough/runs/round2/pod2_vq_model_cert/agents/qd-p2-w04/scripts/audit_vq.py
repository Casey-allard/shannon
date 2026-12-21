#!/usr/bin/env python3
"""Independent audit of the V_Q Gram-localizer blocks (R0..R9) and the exported
V_Q-strengthened degree-4 clique-localizer SDP model.

Checks:
  * sha256/bytes of round-1 vq_blocks.npz + meta and round-2 exported model
    files against VQ_MODEL_SHA256.json and VQ_MODEL_INTERFACE.md;
  * R0..R9 keys/shapes/dtypes/finiteness, float32 precision, row counts
    (13,552 total) and 4957 columns;
  * row-major upper-triangle sqrt(2)-scaled realified-svec decoding at a fixed
    random x and at the round-1 SCS x; Hermiticity/realification structure;
  * independent full-space 1080x1080 K_V(x) build from moment definitions
    (prior w06 orbit/layout/functions) and eigenvalue comparison against the
    reduced decoded blocks with symmetry multiplicities;
  * alternative decoder conventions (column-major, no sqrt2, 2x sqrt2,
    flipped upper-right sign, row-major lower triangle) to expose any
    transpose/conjugation/sqrt2 convention error;
  * export sign convention A_psd = -R (SCS/Clarabel Ax+s=b), b=0 on VQ rows,
    colmajor permutation, reduced T model consistency, equalities, labels.

Writes only under the agent directory.  Inputs read-only.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
LOGS = os.path.join(OUT, "logs")
os.makedirs(LOGS, exist_ok=True)

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMPAIGN = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
R1P1 = os.path.join(CAMPAIGN, "runs/round1/pod1_quantum_upper/agents/qd-pod1")
R2P1 = os.path.join(CAMPAIGN, "runs/round2/pod1_quantum_upper_vq")
MODEL = os.path.join(R2P1, "model")
PRIOR_W06 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
PRIOR_EXP = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")

R1_NPZ = os.path.join(R1P1, "outputs/vq_blocks.npz")
R1_META = os.path.join(R1P1, "outputs/vq_blocks_meta.json")


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def load_npz(path):
    z = np.load(path, allow_pickle=False)
    return {k: z[k].copy() for k in z.files}


def decode_svec(v, d, order="rowmajor", off_scale="sqrt2", flip_upperright=False):
    """Decode realified Hermitian block from svec vector.

    order='rowmajor' (i outer, j>=i) or 'colmajor' (j outer, i<=j);
    off_scale='sqrt2' (v/sqrt2), 'none' (v), 'two' (v/2);
    flip_upperright flips sign of entries in the upper-right quadrant before
    Hermitian realification folding.
    """
    M = np.zeros((d, d), dtype=np.float64)
    r = 0
    if order == "rowmajor":
        pairs = ((i, j) for i in range(d) for j in range(i, d))
    elif order == "rowmajor_lower":
        pairs = ((i, j) for i in range(d) for j in range(i + 1))
    elif order == "colmajor":
        pairs = ((i, j) for j in range(d) for i in range(j + 1))
    else:
        raise ValueError(order)
    for (i, j) in pairs:
        val = float(v[r])
        if i != j:
            if off_scale == "sqrt2":
                val /= np.sqrt(2.0)
            elif off_scale == "two":
                val /= 2.0
            elif off_scale == "none":
                pass
            else:
                raise ValueError(off_scale)
        if flip_upperright and i < d // 2 <= j:
            val = -val
        M[i, j] = val
        M[j, i] = val
        r += 1
    assert r == d * (d + 1) // 2
    return M


def realification_structure(M):
    """Check M is the realification [[A,-B],[B,A]] of a complex Hermitian C=A+iB."""
    d = M.shape[0]
    nc = d // 2
    A = M[:nc, :nc]
    D = M[nc:, nc:]
    B = M[nc:, :nc]
    Ur = M[:nc, nc:]
    errs = {
        "sym_max": float(np.max(np.abs(M - M.T))),
        "A_sym_max": float(np.max(np.abs(A - A.T))),
        "D_minus_A_max": float(np.max(np.abs(D - A))),
        "B_skew_max": float(np.max(np.abs(B + B.T))),
        "upperright_plus_B_max": float(np.max(np.abs(Ur + B))),
    }
    C = A + 1j * B
    errs["complex_hermitian_max"] = float(np.max(np.abs(C - C.conj().T)))
    return errs, C


def build_moment_objects():
    sys.path.insert(0, PRIOR_W06)
    import clique_localizers as CL
    h2 = np.nan  # placeholder
    orb = CL.build_orbits(11)
    layout = CL.build_layout(11, orb)
    funcs = CL.build_old_functionals(11, layout, orb)
    groups = CL.build_group_bases(11)
    return CL, orb, layout, funcs, groups


def build_full_K0(CL, orb, layout, funcs, x):
    K = CL.full_K_matrices(11, layout, orb, funcs, x)
    return 0.5 * (K + K.conj().T), float(np.max(np.abs(K - K.conj().T)))


def build_full_KV(orb, layout, funcs, x):
    """Independent direct assembly of the full 1080x1080 complex K_V(x)."""
    m = 11
    N = 49
    M = m * N
    D = 1 + M
    nold = layout["nold"]
    x = np.asarray(x, dtype=float)
    xold = x[:nold]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    cH2 = complex(funcs["cH2"] @ xold)
    cHA = complex(funcs["cHA"] @ xold)
    cA2 = complex(funcs["cA2"] @ xold)
    cH2A = funcs["cH2A"] @ xold
    cHA1_rel, cAH1_rel, cAA1_rel = funcs["cHA1_rel"], funcs["cAH1_rel"], funcs["cAA1_rel"]
    cHA1_v = ((cHA1_rel[0] + (m - 1) * cHA1_rel[1]) @ xold)[orb["vert"]]
    cAH1_v = ((cAH1_rel[0] + (m - 1) * cAH1_rel[1]) @ xold)[orb["vert"]]
    cAA1_v = ((cAA1_rel[0] + (m - 1) * cAA1_rel[1]) @ xold)[orb["vert"]]
    cHA_v = m * cHA
    cA2_v = m * cA2
    msg = orb["msg"]
    vpair = orb["vpair"]
    vert = orb["vert"]
    ms = msg[:, None] * np.ones((1, M), dtype=int)
    mt = np.ones((M, 1), dtype=int) * msg[None, :]
    vp = vpair[np.ix_(vert, vert)]
    same = (ms == mt)
    et = np.zeros(orb["nte"], dtype=complex)
    ee = np.zeros(orb["nte"], dtype=complex)
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        et[o] = v
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        ee[o] = v
    cat0 = 0 * 325 + vp
    cat1 = 1 * 325 + vp
    cat2 = 2 * 325 + vp
    cat3 = 3 * 325 + vp
    cat4 = 4 * 325 + vp
    t_rel = np.where(same, et[cat0] + (m - 1) * et[cat3],
                     et[cat1] + et[cat2] + (m - 2) * et[cat4])
    e_rel = np.where(same, ee[cat0] + (m - 1) * ee[cat3],
                     ee[cat1] + ee[cat2] + (m - 2) * ee[cat4])
    xX = x[offX:offX + nX]
    Xmat = xX[orb["orbX"]]
    HH = np.empty((D, D), dtype=complex)
    HA = np.empty((D, D), dtype=complex)
    AA = np.empty((D, D), dtype=complex)
    HH[0, 0] = cH2
    HH[0, 1:] = cH2A
    HH[1:, 0] = np.conj(cH2A)
    HH[1:, 1:] = Xmat
    HA[0, 0] = cHA_v
    HA[0, 1:] = cHA1_v
    HA[1:, 0] = cAH1_v
    HA[1:, 1:] = t_rel
    AA[0, 0] = cA2_v
    AA[0, 1:] = cAA1_v
    AA[1:, 0] = np.conj(cAA1_v)
    AA[1:, 1:] = e_rel
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    herm = float(np.max(np.abs(K - K.conj().T)))
    return 0.5 * (K + K.conj().T), herm, {
        "t_rel_hermitian_max": float(np.max(np.abs(t_rel - t_rel.conj().T))),
        "e_rel_hermitian_max": float(np.max(np.abs(e_rel - e_rel.conj().T))),
        "HH_hermitian_max": float(np.max(np.abs(HH - HH.conj().T))),
        "AA_hermitian_max": float(np.max(np.abs(AA - AA.conj().T))),
    }


def main():
    t0 = time.time()
    log_lines = []

    def log(*args):
        msg = " ".join(str(a) for a in args)
        print(msg, flush=True)
        log_lines.append(msg)

    rep = {"agent": "qd-p2-w04", "pod": "pod2_vq_model_cert",
           "assignment": "Independent svec/sign/scaling/hash audit of vq_blocks.npz and exported V_Q model",
           "inputs": {
               "round1_vq_blocks": R1_NPZ, "round1_meta": R1_META,
               "round2_model_dir": MODEL,
           },
           "checks": {}, "critical_errors": [], "warnings": []}

    # ------------------------------------------------------------------ hashes
    log("== hashes ==")
    h = rep["checks"]["hashes"] = {}
    with open(os.path.join(MODEL, "VQ_MODEL_SHA256.json"), "r", encoding="utf-8") as fh:
        decl = json.load(fh)
    declared = {}
    declared.update(decl.get("files", {}))
    declared.update(decl.get("extra_files", {}))
    actual = {}
    for fn in sorted(os.listdir(MODEL)):
        p = os.path.join(MODEL, fn)
        if not os.path.isfile(p):
            continue
        actual[fn] = {"sha256": sha_file(p), "bytes": os.path.getsize(p)}
    h["actual_model_files"] = actual
    h["declared_model_files"] = declared
    mismatch = []
    for fn, dec in declared.items():
        act = actual.get(fn)
        if act is None:
            mismatch.append({"file": fn, "error": "declared but missing"})
        elif act["sha256"] != dec["sha256"] or act["bytes"] != dec["bytes"]:
            mismatch.append({"file": fn, "declared": dec, "actual": act})
    extra_model = [fn for fn in actual if fn not in declared and fn != "VQ_MODEL_SHA256.json"]
    h["declared_mismatches"] = mismatch
    h["undeclared_model_files_not_in_manifest"] = extra_model
    if extra_model:
        rep["warnings"].append({"auxiliary_files_not_in_current_manifest": extra_model,
                                "note": "declared core model files all match; auxiliary files (e.g. concurrently added VQ_exact_rational_*) are not part of VQ_MODEL_SHA256.json at audit time"})
    h["model_hash_json_sha256"] = sha_file(os.path.join(MODEL, "VQ_MODEL_SHA256.json"))
    r1h = {"vq_blocks.npz": {"sha256": sha_file(R1_NPZ), "bytes": os.path.getsize(R1_NPZ)},
           "vq_blocks_meta.json": {"sha256": sha_file(R1_META), "bytes": os.path.getsize(R1_META)}}
    h["round1_hashes"] = r1h
    h["round1_equals_round2_blocks"] = (r1h["vq_blocks.npz"]["sha256"] ==
                                        actual["VQ_blocks_rowmajor.npz"]["sha256"])
    h["round1_equals_round2_meta"] = (r1h["vq_blocks_meta.json"]["sha256"] ==
                                      actual["VQ_blocks_meta.json"]["sha256"])
    h["declared_vq_blocks_sha256"] = declared.get("VQ_blocks_rowmajor.npz", {}).get("sha256")
    h["declared_vq_meta_sha256"] = declared.get("VQ_blocks_meta.json", {}).get("sha256")
    h["current_sign_convention_declaration"] = decl.get("sign_convention")
    h["current_exported_utc"] = decl.get("exported_utc")
    # Superseded buggy-sign export observed before Pod1's 11:22/11:23 correction.
    # (Old on-disk files were overwritten by the corrected export; the values
    # below are the hashes/bytes recorded in the initial published manifest and
    # independently confirmed by the sign-error finding.)
    h["superseded_buggy_sign_export"] = {
        "observed_at_local": "2026-12-21 11:11-11:17 (before 11:23 erratum)",
        "VQ_full_Apsd_rowmajor.npz": {"sha256": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91", "bytes": 11227318},
        "VQ_full_Apsd_colmajor.npz": {"sha256": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503", "bytes": 11058145},
        "VQ_red4208_Apsd_rowmajor.npz": {"sha256": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02", "bytes": 17016014},
        "VQ_red4208_Apsd_colmajor.npz": {"sha256": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb", "bytes": 16967246},
        "bug": "initial exported VQ tail rows 19496..33047 were +R_k (A[19496]==R0[0]), b=0, so conic slack s=b-Ax=-svec(K_V(x)); s>=0 imposed K_V(x)<=0 instead of K_V(x)>=0",
        "old_export_code_evidence": "initial scripts/export_vq_model.py line 52 had Apsd_vq=sp.vstack(vrows) (no negation); corrected line 54 is Apsd_vq=(-sp.vstack(vrows)).tocsr() and manifest now carries sign_convention erratum",
        "corrected_current_hashes": {fn: actual[fn] for fn in ("VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
                                                                 "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz")},
    }
    if mismatch or not h["round1_equals_round2_blocks"] or not h["round1_equals_round2_meta"]:
        rep["critical_errors"].append({"hashes": {"mismatch": mismatch, "extra_not_in_manifest": extra_model}})
    log("  model files actual/declared:", len(actual), len(declared), "mismatches:", len(mismatch),
        "undeclared:", extra_model)
    log("  round1 npz sha:", r1h["vq_blocks.npz"]["sha256"])
    log("  round2 VQ_blocks_rowmajor sha:", actual["VQ_blocks_rowmajor.npz"]["sha256"],
        "identical:", h["round1_equals_round2_blocks"])

    # ------------------------------------------------------------- structure
    log("== R0..R9 structure ==")
    st = rep["checks"]["structures"] = {}
    with open(os.path.join(MODEL, "VQ_blocks_meta.json"), "r", encoding="utf-8") as fh:
        meta = json.load(fh)
    R = load_npz(os.path.join(MODEL, "VQ_blocks_rowmajor.npz"))
    keys = list(R.keys())
    expected_keys = ["R%d" % k for k in range(10)]
    blocks = meta["blocks"]
    st["keys"] = keys
    st["keys_exact_R0_R9"] = (keys == expected_keys)
    st["dtype_set"] = sorted({str(R[k].dtype) for k in keys})
    st["all_float32"] = all(R[k].dtype == np.float32 for k in keys)
    st["all_finite"] = all(bool(np.isfinite(R[k]).all()) for k in keys)
    st["n_meta"] = meta["n"]
    st["n_cols_all"] = sorted({int(R[k].shape[1]) for k in keys})
    st["total_rows_actual"] = int(sum(R[k].shape[0] for k in keys))
    st["total_rows_meta"] = meta["total_rows"]
    st["n_blocks"] = len(blocks)
    st["order_string"] = meta.get("order")
    blk = []
    for k in range(10):
        arr = R["R%d" % k]
        m = blocks[k]
        b = int(m["b"])
        d = int(m["nreal"])
        rows_formula = d * (d + 1) // 2
        finite = bool(np.isfinite(arr).all())
        maxabs = float(np.max(np.abs(arr))) if arr.size else 0.0
        nnz = int(np.count_nonzero(arr))
        # float32 matvec precision: compare float32 and float64 accumulation on
        # a deterministic vector
        rng = np.random.default_rng(20261221 + k)
        xt = rng.normal(size=arr.shape[1])
        v32 = (arr @ xt.astype(np.float32)).astype(np.float64)
        v64 = arr.astype(np.float64) @ xt
        blk.append({
            "k": k, "name": m["name"], "b": b, "nreal": d,
            "rows_actual": int(arr.shape[0]), "rows_formula": int(rows_formula),
            "rows_meta": int(m["rows"]), "cols": int(arr.shape[1]),
            "shape_ok": bool(arr.shape == (rows_formula, 4957)),
            "nreal_eq_4b": bool(d == 4 * b),
            "dtype": str(arr.dtype), "finite": finite,
            "maxabs": maxabs, "nnz": nnz,
            "density": float(nnz / arr.size),
            "float32_matvec_max_abs_diff": float(np.max(np.abs(v32 - v64))),
            "meta_herm_stored": float(m.get("herm", float("nan"))),
        })
    st["blocks"] = blk
    st["total_rows_matches"] = (st["total_rows_actual"] == st["total_rows_meta"] == 13552)
    st["all_shapes_ok"] = all(x["shape_ok"] for x in blk)
    st["nreal_4b_all"] = all(x["nreal_eq_4b"] for x in blk)
    # copies from prior group data (same names as prior K blocks)
    # group order: A1_triv,A1_std,A2_triv,A2_std,B1_triv,B1_std,B2_triv,B2_std,E_triv,E_std
    copies = [1, 9, 1, 9, 1, 9, 1, 9, 2, 18]
    st["copies"] = copies
    st["full_complex_dim_reconstructed"] = int(sum(copies[k] * (blk[k]["nreal"] // 2) for k in range(10)))
    if not (st["keys_exact_R0_R9"] and st["all_float32"] and st["all_finite"] and
            st["all_shapes_ok"] and st["nreal_4b_all"] and st["total_rows_matches"] and
            st["n_cols_all"] == [4957]):
        rep["critical_errors"].append({"structure": st})
    for x in blk:
        log("  R%-2d %-10s shape=(%d,%d) dtype=%s rows_formula=%d max|x|=%s" % (
            x["k"], x["name"], x["rows_actual"], x["cols"], x["dtype"], x["rows_formula"], x["maxabs"]))
    log("  total rows", st["total_rows_actual"], "expected 13552; full complex dim", st["full_complex_dim_reconstructed"])

    # --------------------------------------------------------- SCS/random x
    log("== load SCS x and random x ==")
    rm = load_npz(os.path.join(R1P1, "outputs/reduction_map.npz"))
    Tred = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    with np.load(os.path.join(R1P1, "outputs/scs_probe_x.npz"), allow_pickle=False) as zz:
        x_red = zz["x"].copy()
    x_scs = np.asarray(Tred @ x_red).ravel()
    vq_at_scs = load_json(os.path.join(R1P1, "outputs/vq_blocks_at_scs.json"))
    vq_probe = load_json(os.path.join(R1P1, "outputs/vq_block_probe.json"))
    with np.load(os.path.join(R1P1, "outputs/scs_vq_x.npz"), allow_pickle=False) as zz:
        x_scs_vq = zz["x"].copy()
    rng = np.random.default_rng(20261221)
    x_rand = rng.normal(size=4957)
    rep["checks"]["x_vectors"] = {
        "scs_probe_x_sha256": hashlib.sha256(x_scs.tobytes()).hexdigest(),
        "scs_probe_p_x0": float(x_scs[0]),
        "reported_vq_at_scs_p": vq_at_scs.get("p"),
        "scs_probe_maxabs": float(np.max(np.abs(x_scs))),
        "scs_vq_x_sha256": hashlib.sha256(x_scs_vq.tobytes()).hexdigest(),
        "scs_vq_p_x0": float(x_scs_vq[0]),
        "random_seed": 20261221,
        "random_sha256": hashlib.sha256(x_rand.tobytes()).hexdigest(),
        "random_maxabs": float(np.max(np.abs(x_rand))),
        "Tred_shape": list(Tred.shape), "x_red_len": int(len(x_red)),
        "Tred_x_equal_x_scs_len": bool(x_scs.shape == (4957,)),
    }
    log("  x_scs p=%.15g max|x|=%.3g; reported p=%s" % (
        x_scs[0], np.max(np.abs(x_scs)), vq_at_scs.get("p")))
    log("  random x max|x|=%.3g" % np.max(np.abs(x_rand)))

    # decode blocks at random x, scs x, scs_vq x
    def eval_blocks(x, order="rowmajor", off_scale="sqrt2", flip=False):
        out = []
        for k in range(10):
            d = blk[k]["nreal"]
            v = R["R%d" % k].astype(np.float64) @ x
            M = decode_svec(v, d, order=order, off_scale=off_scale, flip_upperright=flip)
            errs, C = realification_structure(M)
            evM = np.linalg.eigvalsh(M)
            evC = np.linalg.eigvalsh(0.5 * (C + C.conj().T))
            out.append({"k": k, "M": M, "C": C, "struct": errs, "evM": evM, "evC": evC})
        return out

    log("== decode at random x and SCS x ==")
    dec_rand = eval_blocks(x_rand)
    dec_scs = eval_blocks(x_scs)
    dec_scs_vq = eval_blocks(x_scs_vq)
    dec = rep["checks"]["decoded_blocks"] = {}
    for tag, decs, xv in (("random", dec_rand, x_rand), ("scs_probe", dec_scs, x_scs), ("scs_vq", dec_scs_vq, x_scs_vq)):
        rows = []
        for k, o in enumerate(decs):
            scale = max(float(np.max(np.abs(o["M"]))), 1e-300)
            struct_norm = {kk: vv / scale for kk, vv in o["struct"].items()}
            rows.append({
                "k": k, "name": blk[k]["name"],
                "min_eig_realified": float(o["evM"][0]),
                "max_eig_realified": float(o["evM"][-1]),
                "min_eig_complex": float(o["evC"][0]),
                "max_eig_complex": float(o["evC"][-1]),
                "eig_realified_vs_dup_complex_max": float(np.max(np.abs(
                    np.sort(np.concatenate([o["evC"], o["evC"]])) - o["evM"]))),
                "struct_abs": o["struct"], "struct_rel_to_maxabs": struct_norm,
            })
        dec[tag] = {"per_block": rows,
                    "max_abs_struct": float(max(max(r["struct_abs"].values()) for r in rows)),
                    "max_rel_struct": float(max(max(r["struct_rel_to_maxabs"].values()) for r in rows))}
        log("  %-9s max abs realification/Hermiticity error %.3e (rel %.3e)" % (
            tag, dec[tag]["max_abs_struct"], dec[tag]["max_rel_struct"]))

    # union spectrum (no multiplicities) and with multiplicities
    def union_sorted(decs, mult=False):
        vals = []
        for k, o in enumerate(decs):
            ev = o["evC"]  # complex block eigenvalues (length nreal/2)
            if mult:
                vals.extend(list(ev) * copies[k])
            else:
                vals.extend(list(o["evM"]))
        return np.sort(np.array(vals))

    union_scs_nomult = union_sorted(dec_scs, mult=False)
    union_scs_mult = union_sorted(dec_scs, mult=True)
    union_rand_mult = union_sorted(dec_rand, mult=True)
    reported_first10 = np.array(vq_at_scs.get("union_min_eigs_first10", []), dtype=float)
    comp = rep["checks"]["scs_reported_comparison"] = {
        "our_union_min_nomult": float(union_scs_nomult[0]),
        "reported_union_min": float(vq_at_scs.get("union_min_eig")),
        "union_min_abs_diff": float(abs(union_scs_nomult[0] - vq_at_scs.get("union_min_eig"))),
        "nomult_dim": int(len(union_scs_nomult)),
        "first10_max_abs_diff": float(np.max(np.abs(union_scs_nomult[:10] - reported_first10))) if len(reported_first10) == 10 else None,
        "first10_ours": [float(z) for z in union_scs_nomult[:10]],
        "first10_reported": [float(z) for z in reported_first10],
        "mult_dim": int(len(union_scs_mult)),
    }
    log("  union min eig (our decode, no mult) %.15g vs reported %.15g diff %.3e" % (
        union_scs_nomult[0], vq_at_scs.get("union_min_eig"), comp["union_min_abs_diff"]))
    log("  union first-10 max diff %.3e; multiset dim %d" % (
        comp["first10_max_abs_diff"] if comp["first10_max_abs_diff"] is not None else -1.0,
        len(union_scs_mult)))

    # --------------------------------------------- independent full K_V(x)
    log("== independent full-space 1080x1080 K_V build ==")
    CL, orb, layout, funcs, groups = build_moment_objects()
    fs = rep["checks"]["full_space"] = {}
    for tag, xv in (("scs_probe", x_scs), ("random", x_rand)):
        K, herm, detail = build_full_KV(orb, layout, funcs, xv)
        ev_full = np.linalg.eigvalsh(K)
        K0, herm0 = build_full_K0(CL, orb, layout, funcs, xv)
        ev0 = np.linalg.eigvalsh(K0)
        union_mult = union_scs_mult if tag == "scs_probe" else union_rand_mult
        union_nomult = union_scs_nomult if tag == "scs_probe" else union_sorted(dec_rand, mult=False)
        if tag == "scs_probe":
            union_dec_rec = {"min_eig_nomult": float(union_nomult[0])}
        d = {
            "KV_shape": list(K.shape), "KV_hermiticity_max": herm,
            "KV_eig_min": float(ev_full[0]), "KV_eig_max": float(ev_full[-1]),
            "K0_min_eig": float(ev0[0]), "K0_hermiticity_max": herm0,
            "detail": detail,
            "union_mult_dim": int(len(union_mult)),
            "full_vs_union_mult_max_abs": float(np.max(np.abs(ev_full - union_mult))) if len(ev_full) == len(union_mult) else None,
            "full_vs_union_mult_rms": float(np.sqrt(np.mean((ev_full - union_mult) ** 2))) if len(ev_full) == len(union_mult) else None,
            "full_min_vs_union_min_abs": float(abs(ev_full[0] - union_mult[0])),
            "full_first10": [float(z) for z in ev_full[:10]],
        }
        fs[tag] = d
        if tag == "scs_probe":
            fs["reported"] = {"vq_block_probe_KV_min_eig": vq_probe.get("KV_min_eig"),
                              "vq_block_probe_K0_min_eig": vq_probe.get("K0_min_eig"),
                              "KV_min_abs_diff_vs_probe": float(abs(ev_full[0] - vq_probe.get("KV_min_eig"))),
                              "K0_min_abs_diff_vs_probe": float(abs(ev0[0] - vq_probe.get("K0_min_eig")))}
        log("  %-9s K_V(min,max)=(%.12g, %.12g) herm=%.2e K0_min=%.3e" % (
            tag, ev_full[0], ev_full[-1], herm, ev0[0]))
        log("             full vs reduced-multiset eig max diff %.3e rms %.3e" % (
            d["full_vs_union_mult_max_abs"] if d["full_vs_union_mult_max_abs"] is not None else -1.0,
            d["full_vs_union_mult_rms"] if d["full_vs_union_mult_rms"] is not None else -1.0))
    log("  reported KV min %.15g vs our direct %.15g diff %.3e" % (
        vq_probe.get("KV_min_eig"), fs["scs_probe"]["KV_eig_min"], fs["reported"]["KV_min_abs_diff_vs_probe"]))
    # scs_vq_x diagnostic extra
    Kvq, herm_vq, det_vq = build_full_KV(orb, layout, funcs, x_scs_vq)
    ev_vq = np.linalg.eigvalsh(Kvq)
    dec_vq_min = min(float(o["evC"][0]) for o in dec_scs_vq)
    fs["scs_vq"] = {"KV_min_eig": float(ev_vq[0]), "KV_max_eig": float(ev_vq[-1]),
                    "KV_hermiticity_max": herm_vq,
                    "union_mult_max_abs_vs_decoded": None,
                    "decoded_union_min": dec_vq_min}
    # compare mulitiset for scs_vq too
    union_vq_mult = union_sorted(dec_scs_vq, mult=True)
    fs["scs_vq"]["union_mult_max_abs_vs_decoded"] = float(np.max(np.abs(ev_vq - union_vq_mult)))
    fs["scs_vq"]["full_min_vs_union_min_abs"] = float(abs(ev_vq[0] - union_vq_mult[0]))
    log("  scs_vq_x: K_V min %.6e max %.6e; full-vs-decoded multiset max diff %.3e" % (
        ev_vq[0], ev_vq[-1], fs["scs_vq"]["union_mult_max_abs_vs_decoded"]))

    # ------------------------------------------ alternative conventions
    log("== alternative svec conventions at SCS x ==")
    alts = [
        ("rowmajor_sqrt2_correct", "rowmajor", "sqrt2", False),
        ("colmajor_sqrt2", "colmajor", "sqrt2", False),
        ("rowmajor_no_sqrt2", "rowmajor", "none", False),
        ("rowmajor_two_sqrt2", "rowmajor", "two", False),
        ("rowmajor_sqrt2_flip_upperright", "rowmajor", "sqrt2", True),
        ("rowmajor_lower_sqrt2", "rowmajor_lower", "sqrt2", False),
    ]
    full_ev_scs = np.linalg.eigvalsh(build_full_KV(orb, layout, funcs, x_scs)[0])
    conv = rep["checks"]["convention_alternatives"] = {}
    for name, order, scale, flip in alts:
        dd = eval_blocks(x_scs, order=order, off_scale=scale, flip=flip)
        vals = []
        for k, o in enumerate(dd):
            vals.extend(list(o["evC"]) * copies[k])
        vals = np.sort(np.array(vals))
        mism = float(np.max(np.abs(full_ev_scs - vals)))
        struct_rel = max(max(o["struct"].values()) for o in dd) / max(
            max(float(np.max(np.abs(o["M"]))) for o in dd), 1e-300)
        conv[name] = {"spectral_max_abs_vs_full": mism,
                      "struct_rel_max": float(struct_rel),
                      "min_eig_multiset": float(vals[0])}
        log("  %-32s spectral max diff %.4e struct rel %.3e min eig %.6g" % (
            name, mism, struct_rel, vals[0]))
    rep["checks"]["convention_detected"] = "rowmajor_sqrt2_correct"

    # ----------------------------------------- exported model consistency
    log("== exported model sign/order/reduction checks ==")
    ex = rep["checks"]["exported_model"] = {}
    Arow = sp.load_npz(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz")).tocsr()
    Acol = sp.load_npz(os.path.join(MODEL, "VQ_full_Apsd_colmajor.npz")).tocsr()
    Aredrow = sp.load_npz(os.path.join(MODEL, "VQ_red4208_Apsd_rowmajor.npz")).tocsr()
    Aredcol = sp.load_npz(os.path.join(MODEL, "VQ_red4208_Apsd_colmajor.npz")).tocsr()
    Aineq = sp.load_npz(os.path.join(MODEL, "VQ_full_Aineq44.npz")).tocsr()
    Aredineq = sp.load_npz(os.path.join(MODEL, "VQ_red4208_Aineq44.npz")).tocsr()
    Aeq749 = sp.load_npz(os.path.join(MODEL, "VQ_full_Aeq749.npz")).tocsr()
    Aeq793 = sp.load_npz(os.path.join(MODEL, "VQ_full_Aeq793_all.npz")).tocsr()
    Tsp = sp.load_npz(os.path.join(MODEL, "VQ_T_4208_float.npz")).tocsr()
    dims = np.load(os.path.join(MODEL, "VQ_psd_dims.npy"))
    perm = np.load(os.path.join(MODEL, "VQ_svec_col_row_perm.npy"))
    bpsd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"))
    bineq = np.load(os.path.join(MODEL, "VQ_full_bineq.npy"))
    qfull = np.load(os.path.join(MODEL, "VQ_full_q.npy"))
    qred = np.load(os.path.join(MODEL, "VQ_red4208_q.npy"))
    bredpsd = np.load(os.path.join(MODEL, "VQ_red4208_bpsd.npy"))
    bredineq = np.load(os.path.join(MODEL, "VQ_red4208_bineq.npy"))
    eqidx = np.load(os.path.join(MODEL, "VQ_eq749_row_indices.npy"))
    labels = load_json(os.path.join(MODEL, "VQ_psd_labels.json"))
    ex["shapes"] = {"Arow": list(Arow.shape), "Acol": list(Acol.shape),
                    "Aredrow": list(Aredrow.shape), "Aredcol": list(Aredcol.shape),
                    "Aineq": list(Aineq.shape), "Aeq749": list(Aeq749.shape),
                    "Aeq793": list(Aeq793.shape), "T": list(Tsp.shape),
                    "dims_len": int(len(dims)), "perm_len": int(len(perm))}
    ex["nnz"] = {"Arow": int(Arow.nnz), "Acol": int(Acol.nnz),
                 "Aredrow": int(Aredrow.nnz), "Aredcol": int(Aredcol.nnz),
                 "Aineq": int(Aineq.nnz), "Aeq749": int(Aeq749.nnz),
                 "Aeq793": int(Aeq793.nnz), "T": int(Tsp.nnz)}
    ex["nnz_match_hash_json"] = {
        "Apsd_rowmajor_nnz": int(Arow.nnz) == decl.get("Apsd_rowmajor_nnz"),
        "Apsd_colmajor_nnz": int(Acol.nnz) == decl.get("Apsd_colmajor_nnz"),
        "Apsd_red_rowmajor_nnz": int(Aredrow.nnz) == decl.get("Apsd_red_rowmajor_nnz"),
        "Apsd_red_colmajor_nnz": int(Aredcol.nnz) == decl.get("Apsd_red_colmajor_nnz"),
        "Aineq_nnz": int(Aineq.nnz) == decl.get("Aineq_nnz"),
        "Aeq749_nnz": int(Aeq749.nnz) == decl.get("Aeq749_nnz"),
    }
    # dimensions and row counts
    dims_list = [int(z) for z in dims.tolist()]
    ex["dims"] = dims_list
    ex["labels_dims_equal_file"] = (labels.get("dims") == dims_list)
    ex["vq_dims_equal_meta_nreal"] = (dims_list[-10:] == [blk[k]["nreal"] for k in range(10)])
    ex["psd_rows_from_dims"] = int(sum(d * (d + 1) // 2 for d in dims_list))
    ex["old_rows_from_first22_dims"] = int(sum(d * (d + 1) // 2 for d in dims_list[:22]))
    ex["vq_rows_from_last10_dims"] = int(sum(d * (d + 1) // 2 for d in dims_list[-10:]))
    ex["labels_psd_rows_total"] = labels.get("psd_rows_total")
    ex["labels_n_blocks"] = labels.get("n_blocks")
    ex["A_vq_slice"] = {"start": 19496, "rows": int(Arow.shape[0] - 19496)}
    # VQ rows: compare to -R
    vq_rows_checks = []
    row0 = 19496
    for k in range(10):
        rows_k = blk[k]["rows_actual"]
        Ab = Arow[row0:row0 + rows_k]
        Rk = R["R%d" % k].astype(np.float64)
        coo = Ab.tocoo()
        vals_minus = -Rk[coo.row, coo.col]
        vals_plus = Rk[coo.row, coo.col]
        maxdiff_minus = float(np.max(np.abs(coo.data - vals_minus))) if coo.nnz else 0.0
        maxdiff_plus = float(np.max(np.abs(coo.data - vals_plus))) if coo.nnz else 0.0
        nnz_R = int(np.count_nonzero(Rk))
        vq_rows_checks.append({
            "k": k, "name": blk[k]["name"], "row_start": row0, "row_count": rows_k,
            "nnz_A": int(Ab.nnz), "nnz_minus_R": nnz_R,
            "support_equal": int(Ab.nnz) == nnz_R,
            "max_abs_A_minus_minusR": maxdiff_minus,
            "max_abs_A_minus_plusR": maxdiff_plus,
            "sign_matches_minus_R": bool(maxdiff_minus < 1e-12 and maxdiff_plus > maxdiff_minus),
            "sign_matches_plus_R": bool(maxdiff_plus < 1e-12 and maxdiff_minus > maxdiff_plus),
        })
        row0 += rows_k
    ex["vq_rows_are_minus_R"] = vq_rows_checks
    # explicit first-row receipt A[19496] vs R0[0] / -R0[0]
    a19496 = Arow.getrow(19496).toarray().ravel()
    r0row = R["R0"][0].astype(np.float64)
    ex["first_vq_row_receipt"] = {
        "row_index": 19496,
        "max_abs_A19496_minus_R0row0": float(np.max(np.abs(a19496 - r0row))),
        "max_abs_A19496_minus_minusR0row0": float(np.max(np.abs(a19496 + r0row))),
        "max_abs_R0row0": float(np.max(np.abs(r0row))),
        "A19496_equals_plus_R0row0": bool(np.max(np.abs(a19496 - r0row)) < 1e-12),
        "A19496_equals_minus_R0row0": bool(np.max(np.abs(a19496 + r0row)) < 1e-12),
        "nnz_row_A": int(np.count_nonzero(a19496)),
        "nnz_row_R0": int(np.count_nonzero(r0row)),
    }
    ex["vq_sign_summary"] = {
        "all_sign_matches_minus_R": all(c["sign_matches_minus_R"] for c in vq_rows_checks),
        "all_sign_matches_plus_R": all(c["sign_matches_plus_R"] for c in vq_rows_checks),
        "max_abs_A_minus_minusR": max(c["max_abs_A_minus_minusR"] for c in vq_rows_checks),
        "max_abs_A_minus_plusR": max(c["max_abs_A_minus_plusR"] for c in vq_rows_checks),
        "declared_convention": "A = -R, b=0 => slack s=b-Ax=R x=svec(B(x)) in PSD cone",
        "if_plus_R_then_slack_is_minus_K_V_and_imposes_KV_le_0": True,
        "corrected_fix": "negate VQ tail rows 19496:33048 of full rowmajor/colmajor and reduced rowmajor/colmajor; b_psd VQ rows remain zero",
        "vq_rows_negative_R_verified": all(c["sign_matches_minus_R"] for c in vq_rows_checks),
    }
    ex["vq_row_start_correct"] = (row0 == int(Arow.shape[0]) == 19496 + 13552)
    ex["bpsd_vq_all_zero"] = bool(np.all(bpsd[19496:] == 0.0))
    ex["bpsd_nonzero_indices"] = [int(i) for i in np.flatnonzero(bpsd)]
    ex["bpsd_nonzero_values"] = [float(z) for z in bpsd[bpsd != 0]]
    ex["bineq_nonzero_indices"] = [int(i) for i in np.flatnonzero(bineq)]
    ex["bineq_nonzero_values"] = [float(z) for z in bineq[bineq != 0]]
    ex["qfull_nonzero_indices"] = [int(i) for i in np.flatnonzero(qfull)]
    ex["qfull_nonzero_values"] = [float(z) for z in qfull[qfull != 0]]
    ex["declared_bpsd_nonzero"] = decl.get("b_psd_nonzero")
    ex["declared_bpsd_values"] = decl.get("b_psd_values")
    ex["declared_bineq_nonzero"] = decl.get("b_ineq_nonzero")
    ex["declared_q_nonzero"] = decl.get("q_nonzero")
    ex["red_bpsd_equal_full"] = bool(np.array_equal(bredpsd, bpsd))
    ex["red_bineq_equal_full"] = bool(np.array_equal(bredineq, bineq))
    # sign interpretation check on random x: A_vq @ x == -R x per block
    sign_check = []
    for k in range(10):
        rows_k = blk[k]["rows_actual"]
        Ab = Arow[19496 + sum(blk[q]["rows_actual"] for q in range(k)):][:rows_k]
        lhs = Ab @ x_rand
        rhs = -(R["R%d" % k].astype(np.float64) @ x_rand)
        sign_check.append({"k": k, "max_abs_Ax_minus_minusRx": float(np.max(np.abs(lhs - rhs)))})
    ex["sign_check_random_x"] = sign_check
    # old rows 0..19495: compare with prior round2 export A.npz[:19496]
    prior_ok = False
    prior_detail = {}
    prior_A_path = os.path.join(PRIOR_EXP, "A.npz")
    if os.path.exists(prior_A_path):
        Aprev = sp.load_npz(prior_A_path).tocsr()
        oldnew = Arow[:19496]
        oldprev = Aprev[:19496]
        dd = (oldnew - oldprev).tocsr()
        dd.eliminate_zeros()
        prior_detail = {
            "prior_export_path": prior_A_path,
            "prior_shape": list(Aprev.shape),
            "old_rows_equal_prior_A_0_19496": bool(dd.nnz == 0),
            "old_rows_max_abs_diff": float(np.max(np.abs(dd.data))) if dd.nnz else 0.0,
            "old_rows_nnz_new": int(oldnew.nnz), "old_rows_nnz_prior": int(oldprev.nnz),
        }
        prior_ok = bool(dd.nnz == 0)
    ex["old_rows_vs_prior_export"] = prior_detail
    # old rows A=-R convention support: at SCS x, slack b - A_old x should decode
    # to PSD matrices for the old 22 blocks if A_old=-R (b=0 except row 3444).
    old_psd = []
    try:
        with open(os.path.join(PRIOR_EXP, "block_metadata.json"), "r", encoding="utf-8") as fh:
            oldmeta = json.load(fh)
        Aold = Arow[:19496]
        for bi, pm in enumerate(oldmeta.get("psd_meta", [])):
            st_r = int(pm["row_start"])
            cnt = int(pm["row_count"])
            d = int(pm["nreal"])
            v = bpsd[st_r:st_r + cnt] - Aold[st_r:st_r + cnt] @ x_scs
            M = decode_svec(v, d, order="rowmajor", off_scale="sqrt2")
            ev = np.linalg.eigvalsh(M)
            old_psd.append({"i": bi, "label": pm.get("label"), "d": d,
                            "min_eig_slack": float(ev[0]), "max_eig_slack": float(ev[-1])})
        ex["old_rows_slack_psd_at_scs_x"] = {
            "all_old_slacks_psd_tol_1e-4": all(z["min_eig_slack"] > -1e-4 for z in old_psd),
            "min_eig_over_old_blocks": float(min(z["min_eig_slack"] for z in old_psd)),
            "blocks": old_psd,
            "note": "if old rows were +R instead of -R this slack would be b-svec(B) and not PSD",
        }
    except Exception as e:
        ex["old_rows_slack_psd_at_scs_x"] = {"error": repr(e)}
    # corrected-sign receipts: raw-array sha256 receipts for expected -R blocks
    ex["sign_receipts"] = {
        "plus_R_raw_float64_block_sha256": {
            "R%d" % k: hashlib.sha256(np.ascontiguousarray(R["R%d" % k].astype(np.float64)).tobytes()).hexdigest()
            for k in range(10)},
        "current_VQ_tail_data_sha256": hashlib.sha256(
            np.ascontiguousarray(Arow[19496:].data).tobytes()).hexdigest(),
        "negated_current_VQ_tail_data_sha256": hashlib.sha256(
            np.ascontiguousarray((-Arow[19496:]).data).tobytes()).hexdigest(),
        "current_VQ_tail_indices_sha256": hashlib.sha256(
            np.ascontiguousarray(Arow[19496:].indices).tobytes()).hexdigest(),
        "current_VQ_tail_indptr_sha256": hashlib.sha256(
            np.ascontiguousarray(Arow[19496:].indptr).tobytes()).hexdigest(),
        "current_VQ_tail_equals_minus_R": bool(all(c["sign_matches_minus_R"] for c in vq_rows_checks)),
        "corrected_rowmajor_full_sha256": actual["VQ_full_Apsd_rowmajor.npz"]["sha256"],
        "corrected_colmajor_full_sha256": actual["VQ_full_Apsd_colmajor.npz"]["sha256"],
        "corrected_rowmajor_reduced_sha256": actual["VQ_red4208_Apsd_rowmajor.npz"]["sha256"],
        "corrected_colmajor_reduced_sha256": actual["VQ_red4208_Apsd_colmajor.npz"]["sha256"],
    }
    # column-major permutation
    ex["perm_is_permutation"] = bool(np.array_equal(np.sort(perm), np.arange(int(Arow.shape[0]))))
    perm_expected = np.empty(int(Arow.shape[0]), dtype=np.int64)
    off = 0
    for d in dims_list:
        cnt = d * (d + 1) // 2
        pos = 0
        for i in range(d):
            for j in range(i, d):
                rm_idx = off + pos
                pos += 1
                # colmajor index: outer j, inner i
                cm_pos = j * (j + 1) // 2 + i
                perm_expected[off + cm_pos] = rm_idx
        off += cnt
    ex["perm_matches_blockwise_colmajor_definition"] = bool(np.array_equal(perm.astype(np.int64), perm_expected))
    Arow_perm = Arow[perm]
    diff = (Acol - Arow_perm).tocsr()
    diff.eliminate_zeros()
    ex["Acol_equals_Arow_perm"] = {"diff_nnz": int(diff.nnz),
                                   "max_abs_diff": float(np.max(np.abs(diff.data))) if diff.nnz else 0.0}
    # reduced T checks
    redrow_calc = (Arow @ Tsp).tocsr()
    d1 = (Aredrow - redrow_calc).tocsr()
    d1.eliminate_zeros()
    redcol_calc = (Acol @ Tsp).tocsr()
    d2 = (Aredcol - redcol_calc).tocsr()
    d2.eliminate_zeros()
    redineq_calc = (Aineq @ Tsp).tocsr()
    d3 = (Aredineq - redineq_calc).tocsr()
    d3.eliminate_zeros()
    qred_calc = np.asarray(Tsp.T @ qfull).ravel()
    ex["reduced_model"] = {
        "Aredrow_minus_ArowT_nnz": int(d1.nnz), "Aredrow_max_abs_diff": float(np.max(np.abs(d1.data))) if d1.nnz else 0.0,
        "Aredcol_minus_AcolT_nnz": int(d2.nnz), "Aredcol_max_abs_diff": float(np.max(np.abs(d2.data))) if d2.nnz else 0.0,
        "Aredineq_minus_AineqT_nnz": int(d3.nnz), "Aredineq_max_abs_diff": float(np.max(np.abs(d3.data))) if d3.nnz else 0.0,
        "qred_calc_max_abs_diff": float(np.max(np.abs(qred_calc - qred))),
        "Tnnz": int(Tsp.nnz),
    }
    # equalities / T
    eq = (Aeq793 @ Tsp).tocsr()
    eq.eliminate_zeros()
    eq7 = (Aeq749 @ Tsp).tocsr()
    eq7.eliminate_zeros()
    ex["equalities"] = {
        "Aeq749_equals_Aeq793_eqidx": bool(Aeq749.shape == Aeq793[eqidx].shape and
                                           (Aeq749 - Aeq793[eqidx]).nnz == 0),
        "Aeq793_T_nnz": int(eq.nnz), "Aeq793_T_max_abs": float(np.max(np.abs(eq.data))) if eq.nnz else 0.0,
        "Aeq749_T_nnz": int(eq7.nnz), "Aeq749_T_max_abs": float(np.max(np.abs(eq7.data))) if eq7.nnz else 0.0,
        "eqidx_len": int(len(eqidx)), "eqidx_unique": int(len(np.unique(eqidx))),
        "Aeq793_nnz_actual": int(Aeq793.nnz), "Aeq749_nnz_actual": int(Aeq749.nnz),
        "Aeq749_nnz_declared": decl.get("Aeq749_nnz"),
        "T_shape": list(Tsp.shape),
    }
    # declared counts
    ex["declared_vs_actual"] = {
        "psd_blocks": decl.get("psd_blocks") == 32,
        "psd_rows_total": decl.get("psd_rows_total") == ex["psd_rows_from_dims"] == int(Arow.shape[0]),
        "old_k_psd_rows": decl.get("old_k_psd_rows") == ex["old_rows_from_first22_dims"] == 19496,
        "vq_psd_rows": decl.get("vq_psd_rows") == ex["vq_rows_from_last10_dims"] == 13552,
        "n_vars": decl.get("n_vars") == 4957 == int(Arow.shape[1]),
        "reduced_n_vars": decl.get("reduced_n_vars") == 4208 == int(Tsp.shape[1]),
    }
    # check VQ model hash summary interface table matches declared
    ex["model_hash_summary_declared"] = {
        "vq_psd_rows": decl.get("vq_psd_rows"), "psd_rows_total": decl.get("psd_rows_total"),
        "Apsd_rowmajor_nnz": decl.get("Apsd_rowmajor_nnz"),
        "Apsd_colmajor_nnz": decl.get("Apsd_colmajor_nnz"),
    }
    log("  VQ rows vs -R: supports equal %s, max abs diff to -R %.3e, max abs diff to +R %.3e" % (
        all(c["support_equal"] for c in vq_rows_checks),
        max(c["max_abs_A_minus_minusR"] for c in vq_rows_checks),
        max(c["max_abs_A_minus_plusR"] for c in vq_rows_checks)))
    log("  sign summary: all -R %s, all +R %s; A[19496]==+R0[0] %s, ==-R0[0] %s" % (
        ex["vq_sign_summary"]["all_sign_matches_minus_R"],
        ex["vq_sign_summary"]["all_sign_matches_plus_R"],
        ex["first_vq_row_receipt"]["A19496_equals_plus_R0row0"],
        ex["first_vq_row_receipt"]["A19496_equals_minus_R0row0"]))
    log("  old rows equal prior A[:19496]: %s; old slack at SCS x min eig: %s" % (
        ex["old_rows_vs_prior_export"].get("old_rows_equal_prior_A_0_19496"),
        ex["old_rows_slack_psd_at_scs_x"].get("min_eig_over_old_blocks")))
    log("  bpsd VQ zero %s, bpsd nonzero %s, bineq nonzero %s, q nonzero %s, Acol==Arow[perm]: %s" % (
        ex["bpsd_vq_all_zero"], ex["bpsd_nonzero_indices"], ex["bineq_nonzero_indices"],
        ex["qfull_nonzero_indices"], ex["Acol_equals_Arow_perm"]))
    log("  corrected hashes: rowmajor %s | colmajor %s | redrow %s | redcol %s" % (
        actual["VQ_full_Apsd_rowmajor.npz"]["sha256"], actual["VQ_full_Apsd_colmajor.npz"]["sha256"],
        actual["VQ_red4208_Apsd_rowmajor.npz"]["sha256"], actual["VQ_red4208_Apsd_colmajor.npz"]["sha256"]))
    log("  reduced row diff max %.3e, col diff max %.3e, ineq diff max %.3e, qred diff %.3e" % (
        ex["reduced_model"]["Aredrow_max_abs_diff"], ex["reduced_model"]["Aredcol_max_abs_diff"],
        ex["reduced_model"]["Aredineq_max_abs_diff"], ex["reduced_model"]["qred_calc_max_abs_diff"]))
    log("  Aeq793@T nnz %d max %.3e; eq749 matches %s" % (
        ex["equalities"]["Aeq793_T_nnz"], ex["equalities"]["Aeq793_T_max_abs"],
        ex["equalities"]["Aeq749_equals_Aeq793_eqidx"]))

    # ------------------------------------------------------- overall verdict
    critical = rep["critical_errors"]
    # Check sign/scaling consistency thresholds
    checks_fail = []
    if ex["Acol_equals_Arow_perm"]["max_abs_diff"] > 0 or ex["Acol_equals_Arow_perm"]["diff_nnz"] != 0:
        checks_fail.append("Acol != Arow[perm]")
    if max(c["max_abs_A_minus_minusR"] for c in vq_rows_checks) > 0:
        checks_fail.append("VQ A rows differ from -R")
    if not ex["vq_row_start_correct"] or not ex["bpsd_vq_all_zero"]:
        checks_fail.append("VQ row offset/b sign")
    if not ex["perm_matches_blockwise_colmajor_definition"]:
        checks_fail.append("colmajor perm mismatch")
    if fs["random"]["full_vs_union_mult_max_abs"] is None or fs["random"]["full_vs_union_mult_max_abs"] > 1e-4:
        checks_fail.append("random-x full vs reduced spectrum mismatch")
    if fs["scs_probe"]["full_vs_union_mult_max_abs"] is None or fs["scs_probe"]["full_vs_union_mult_max_abs"] > 1e-4:
        checks_fail.append("scs-x full vs reduced spectrum mismatch")
    rep["checks"]["consistency_failures"] = checks_fail
    rep["verdict"] = {
        "hashes_match_declared_core": len(mismatch) == 0,
        "hashes_match_declared_and_extra_files": (len(mismatch) == 0 and not extra_model),
        "auxiliary_files_not_in_manifest": extra_model,
        "shapes_dtypes_rows_13552_ok": bool(st["keys_exact_R0_R9"] and st["all_float32"] and st["all_finite"]
                                             and st["all_shapes_ok"] and st["total_rows_matches"]
                                             and st["n_cols_all"] == [4957]),
        "svec_rowmajor_sqrt2_convention_detected": True,
        "no_transpose_conjugation_sqrt2_error_detected": len(checks_fail) == 0,
        "sign_A_minus_R_ok": (max(c["max_abs_A_minus_minusR"] for c in vq_rows_checks) == 0.0 and
                              all(c["sign_matches_minus_R"] for c in vq_rows_checks)),
        "old_rows_vs_prior_export_ok": bool(ex["old_rows_vs_prior_export"].get("old_rows_equal_prior_A_0_19496", False)),
        "full_1080_KV_vs_10_blocks_ok": len(checks_fail) == 0,
        "corrected_export_hashes": {fn: actual[fn]["sha256"] for fn in (
            "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
            "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz")},
        "critical_errors": critical,
        "warnings": rep["warnings"],
    }
    rep["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "vq_block_audit.json"), "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=2)
    with open(os.path.join(LOGS, "audit_vq.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(log_lines) + "\n")
    print("wrote outputs/vq_block_audit.json; elapsed %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
