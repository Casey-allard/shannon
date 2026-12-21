#!/usr/bin/env python3
"""qd-p2-w07 / Round-2: build the symmetry-reduced moment vector x (4957)
from an explicit Round-1 Pod-2 beta-ensemble and evaluate the exported Pod-1
VQ-strengthened reduced blocks on it.

This is the *reduced-model* cross-check of 01_direct_vq_eval.py:
  x[0..391]   old degree-3 moments (p, a_d, b_d, T3)
  x[392..411] X  (20 real orbits of tau(A_b H^2 A_c))
  x[412..1874] E (active E orbits, tau(A_b B_0(Q0)^2 A_c))
  x[1875..4956] T (active T orbits, tau(A_b H B_0(Q0) A_c))
built from representative orbit pairs/triples of the explicit matrices using
the read-only prior definitions in
lq-p4u-w06/scripts/clique_localizers.py and npa2_sdp.py.

For a non-symmetric near-candidate, representative values are a projection of
the explicit moments onto the symmetry-reduced coordinates (so equality rows
need not vanish exactly); for a symmetric candidate the map should reproduce
the direct full-space K_V spectrum.  Honest residual/asymmetry is recorded.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
R1 = os.path.join(CAMP, "runs/round1/pod2_quantum_lower/agents")
PRIOR_W06 = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/scripts",
)
MODEL = os.path.join(CAMP, "runs/round2/pod1_quantum_upper_vq/model")

# reuse candidate table from script 01
spec = importlib.util.spec_from_file_location("d01", os.path.join(HERE, "01_direct_vq_eval.py"))
D01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D01)

# load prior clique_localizers (read-only; imports old npa2_sdp)
spec2 = importlib.util.spec_from_file_location("clique_localizers", os.path.join(PRIOR_W06, "clique_localizers.py"))
CL = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(CL)
OLD = CL.OLD
M = 11
N = 49

print("building orbits/layout ...", flush=True)
ORB = CL.build_orbits(M)
LAY = CL.build_layout(M, ORB)
PAR_OLD = LAY["par_old"]
assert LAY["npar"] == 4957, LAY["npar"]
assert (LAY["offset_X"], LAY["offset_E"], LAY["offset_T"]) == (392, 412, 1875), (
    LAY["offset_X"], LAY["offset_E"], LAY["offset_T"])
print("orbit/layout ok: npar", LAY["npar"], "nE", LAY["nE_real"], "nT", LAY["nT_real"], flush=True)

# maps orbX_key -> orbit index
XKEY_TO_O = {tuple(k): o for o, k in enumerate(ORB["orbX_key"])}
# OLD orbit tuple (a,b) -> old orbit index
OLD_OIDX = {tuple(o): i for i, o in enumerate(OLD.ORBITS)}


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def rep_triples():
    """Representative vertex triple (u,v,w) for every active T3 orbit."""
    msgs = {"same": (0, 0, 0), "two": (0, 0, 1), "dist": (0, 1, 2)}
    reps = {}
    need = set()
    for fam in OLD.FAMILIES:
        codes = PAR_OLD["tcode"][fam]
        for o, code in enumerate(codes):
            if code is not None:
                need.add((fam, o))
    for u in range(N):
        for v in range(N):
            for w in range(N):
                for fam in OLD.FAMILIES:
                    fam2, o = OLD.t_orbit_of(msgs[fam], (u, v, w))
                    if o is not None and (fam, o) in need and (fam, o) not in reps:
                        # t_orbit_of may rotate for two-message family (not here
                        # since singleton is already last for (0,0,1))
                        assert fam2 == fam
                        reps[(fam, o)] = (u, v, w)
    missing = need - set(reps.keys())
    if missing:
        raise RuntimeError(f"missing triple reps: {len(missing)}")
    return reps


print("building T3 orbit representative triples ...", flush=True)
T3_REPS = rep_triples()
print("T3 orbit reps:", len(T3_REPS), flush=True)


def build_x(H, A, d):
    r = H.shape[0]
    Aflat = A.reshape(M * N, r, r)
    x = np.zeros(LAY["npar"], dtype=np.float64)
    # --- level 1 ---
    p = float(np.trace(Aflat[0]).real / d)
    x[PAR_OLD["idx_p"]] = p
    # a_d (same msg), b_d (different msg) from pairX orbit reps.
    # The exported model treats b_d on CLOSED_ORBITS as identically zero
    # (zero-product relations); an explicit near-candidate has nonzero closed
    # cross moments ~ residual. We record those actual values separately and
    # set the model variables to 0 (model convention), rather than feeding a
    # nonzero value to variables whose coefficients are absent.
    b_closed_actual = {}
    for d_orb, orb_tuple in enumerate(OLD.ORBITS):
        a, b = orb_tuple
        o_same = XKEY_TO_O[(1, a, b)]
        ws, wt = ORB["pairX"][o_same]
        val = np.trace(Aflat[int(ws[0])] @ Aflat[int(wt[0])]) / d
        x[PAR_OLD["idx_a"][d_orb]] = float(val.real)
        o_diff = XKEY_TO_O[(0, a, b)]
        ws2, wt2 = ORB["pairX"][o_diff]
        val2 = np.trace(Aflat[int(ws2[0])] @ Aflat[int(wt2[0])]) / d
        if d_orb in OLD.CLOSED_ORBITS:
            b_closed_actual[str(orb_tuple)] = float(val2.real)
            x[PAR_OLD["idx_b"][d_orb]] = 0.0
        else:
            x[PAR_OLD["idx_b"][d_orb]] = float(val2.real)
    # --- T3 ---
    t3_resid = 0.0
    msgs_map = {"same": (0, 0, 0), "two": (0, 0, 1), "dist": (0, 1, 2)}
    for fam in OLD.FAMILIES:
        codes = PAR_OLD["tcode"][fam]
        ms = msgs_map[fam]
        for o, code in enumerate(codes):
            if code is None:
                continue
            u, v, w = T3_REPS[(fam, o)]
            val = np.trace(A[ms[0], u] @ A[ms[1], v] @ A[ms[2], w]) / d
            ir, sr, ii, si = code
            x[ir] = float(val.real) * sr
            if ii >= 0:
                x[ii] = float(val.imag) * si
            # for real self-conjugate orbit imag should be ~0
            else:
                t3_resid = max(t3_resid, abs(float(val.imag)))
    # --- X ---
    H2 = H @ H
    x_imag_max = 0.0
    for o in range(20):
        ws, wt = ORB["pairX"][o]
        s, t = int(ws[0]), int(wt[0])
        val = np.trace(Aflat[s] @ H2 @ Aflat[t]) / d
        x[LAY["idxX"][o]] = float(val.real)
        x_imag_max = max(x_imag_max, abs(float(val.imag)))
    # --- E and T ---
    QIDX = D01.QIDX
    B0 = A[0, QIDX].sum(axis=0)
    B0sq = B0 @ B0
    pairTE = ORB["pairTE"]
    e_mismatch = 0.0
    e_imag_self = 0.0
    for o, plist in LAY["E_param"].items():
        ws, wt = pairTE[o]
        s, t = int(ws[0]), int(wt[0])
        val = np.trace(Aflat[s] @ B0sq @ Aflat[t]) / d
        # determine intended representation
        if len(plist) == 1:
            # self-conjugate real orbit
            x[plist[0][0]] = float(val.real)
            e_imag_self = max(e_imag_self, abs(float(val.imag)))
        else:
            # plist = [(re,1.0),(im, coef)] where coef is +/-1j
            re_idx = plist[0][0]
            im_idx, coef = plist[1]
            # only fill/assign when coef == +1j (first of pair); for -1j
            # check consistency rather than overwrite
            if abs(coef - 1j) < 1e-12:
                x[re_idx] = float(val.real)
                x[im_idx] = float(val.imag)
            else:
                # val = x_re - 1j x_im
                e_mismatch = max(e_mismatch, abs(float(val.real) - x[re_idx]),
                                 abs(float(val.imag) + x[im_idx]))
    T_vals = []
    for o, plist in LAY["T_param"].items():
        ws, wt = pairTE[o]
        s, t = int(ws[0]), int(wt[0])
        val = np.trace(Aflat[s] @ H @ B0 @ Aflat[t]) / d
        # plist = [(re,1.0),(im,1j)]
        re_idx = plist[0][0]
        im_idx, coef = plist[1]
        assert abs(coef - 1j) < 1e-12
        x[re_idx] = float(val.real)
        x[im_idx] = float(val.imag)
        T_vals.append(val)
    info = {
        "t3_self_real_imag_max": float(t3_resid),
        "X_imag_max": float(x_imag_max),
        "E_self_imag_max": float(e_imag_self),
        "E_partner_mismatch_max": float(e_mismatch),
        "p": p,
        "b_closed_actual_model_set_zero": b_closed_actual,
        "x_l2": float(np.linalg.norm(x)),
    }
    return x, info


def load_model():
    Apsd = sp.load_npz(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz")).tocsr()
    bpsd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"))
    dims = np.load(os.path.join(MODEL, "VQ_psd_dims.npy"))
    labels = json.load(open(os.path.join(MODEL, "VQ_psd_labels.json")))["labels"]
    E793 = sp.load_npz(os.path.join(MODEL, "VQ_full_Aeq793_all.npz")).tocsr()
    Aineq = sp.load_npz(os.path.join(MODEL, "VQ_full_Aineq44.npz")).tocsr()
    bineq = np.load(os.path.join(MODEL, "VQ_full_bineq.npy"))
    return Apsd, bpsd, dims, labels, E793, Aineq, bineq


MODEL_CACHE = None


def reconstruct_block_min_eigs(svec, dims, labels, which=None):
    """Reconstruct realified symmetric matrices from upper-triangle svec."""
    out = {}
    off = 0
    for lab, d in zip(labels, dims):
        d = int(d)
        cnt = d * (d + 1) // 2
        if which is not None and lab not in which:
            off += cnt
            continue
        v = svec[off:off + cnt]
        M = np.zeros((d, d), dtype=np.float64)
        k = 0
        for i in range(d):
            M[i, i] = v[k]
            k += 1
            for j in range(i + 1, d):
                M[i, j] = M[j, i] = v[k] / np.sqrt(2.0)
                k += 1
        ev = np.linalg.eigvalsh(M)
        out[lab] = {"min_eig": float(ev[0]), "max_eig": float(ev[-1]),
                    "n_neg_below_-1e-9": int(np.sum(ev < -1e-9))}
        off += cnt
    return out


def analyze_mapping(name, relpath, note, r_expect):
    global MODEL_CACHE
    t0 = time.time()
    path = os.path.join(R1, relpath)
    z = np.load(path, allow_pickle=True)
    H = np.asarray(z["rho"], dtype=np.complex128)
    A = np.asarray(z["betas"], dtype=np.complex128)
    r = r_expect
    assert H.shape == (r, r) and A.shape == (M, N, r, r)
    # keep Hermitian parts for moment traces (arrays are Hermitian to ~1e-16)
    x, info = build_x(H, A, r)
    np.save(os.path.join(AGENT, "arrays", f"x_reduced_{name}.npy"), x)
    print(f"[{name}] x built dt={time.time()-t0:.1f}s info={info}", flush=True)
    if MODEL_CACHE is None:
        MODEL_CACHE = load_model()
    Apsd, bpsd, dims, labels, E793, Aineq, bineq = MODEL_CACHE
    # equality/inequality residual on candidate moment vector
    e_res = E793 @ x
    # conic form A x + s = b, s>=0 -> feasible iff A x <= b; violation is
    # max(0, max(A x - b)).
    ineq_res = Aineq @ x - bineq
    # svec = b - A x  (conic form A x + s = b)
    svec = bpsd - Apsd @ x
    # VQ blocks
    vq_labels = [l for l in labels if l.startswith("VQ:")]
    vq_res = reconstruct_block_min_eigs(svec, dims, labels, which=set(vq_labels))
    all_res = reconstruct_block_min_eigs(svec, dims, labels)
    vq_min = min(v["min_eig"] for v in vq_res.values())
    all_min = min(v["min_eig"] for v in all_res.values())
    # compare with direct full-space K_V from output 01 json if exists
    direct = None
    p01 = os.path.join(OUT, f"candidate_{name}.json")
    if os.path.exists(p01):
        direct = json.load(open(p01))
    rec = {
        "name": name, "path": relpath, "note": note, "r": r,
        "sha256_file": sha_file(path),
        "moment_info": info,
        "equality_793_maxabs": float(np.max(np.abs(e_res))),
        "equality_793_l2": float(np.linalg.norm(e_res)),
        "ineq44_max_violation": float(max(0.0, np.max(ineq_res))),
        "vq_reduced_min_eig": float(vq_min),
        "all_blocks_min_eig": float(all_min),
        "vq_blocks": vq_res,
        "old_k_blocks_min_eig": {l: v["min_eig"] for l, v in all_res.items() if l not in vq_res},
        "direct_K_V_min_eig_if_available": (direct["K_V"]["min_eig"] if direct else None),
        "direct_K_0_min_eig_if_available": (direct["K_0"]["min_eig"] if direct else None),
        "elapsed_s": time.time() - t0,
    }
    with open(os.path.join(OUT, f"reduced_{name}.json"), "w") as f:
        json.dump(rec, f, indent=2)
    print(f"[{name}] VQ_reduced_min={vq_min:.6e} all_blocks_min={all_min:.6e} "
          f"eq793_max={rec['equality_793_maxabs']:.3e} dt={time.time()-t0:.1f}s", flush=True)
    return rec


def main():
    only = sys.argv[1:] if len(sys.argv) > 1 else [
        "w01_canonical_Gc_r16", "w09_K8_r8_best", "w02_rlbfgs_d7_r49_best",
        "w03_lbfgs_gc_d6_cont", "w01_pgd_gc_d6", "w02_rlbfgs_d6_best",
        "w02_rlbfgs_d4_uniform_artifact",
    ]
    out = {"agent": "qd-p2-w07", "module": "02_symmetry_reduced_compare", "candidates": []}
    for name, relpath, note, r_exp in D01.CANDIDATES:
        if name not in only:
            continue
        rec = analyze_mapping(name, relpath, note, r_exp)
        out["candidates"].append(rec)
        with open(os.path.join(OUT, "02_symmetry_reduced_compare.json"), "w") as f:
            json.dump(out, f, indent=2)
    print("done", flush=True)


if __name__ == "__main__":
    main()
