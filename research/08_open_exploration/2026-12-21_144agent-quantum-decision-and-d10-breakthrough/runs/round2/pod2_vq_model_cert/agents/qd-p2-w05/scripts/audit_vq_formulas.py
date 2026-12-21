#!/usr/bin/env python3
"""Independent formula audit of round-1 qd-pod1 build_vq_blocks.py against the
direct full-space V_Q Gram localizer definitions, plus round-2 exported-model
sign/convention comparison.

Agent qd-p2-w05, Round-2 task-42.  Read-only inputs; writes only under
runs/round2/pod2_vq_model_cert/agents/qd-p2-w05/.

Direct definitions (H, A_s self-adjoint, V_Q = sum_i B_i(Q0),
B_i(Q0)=sum_{u in Q0} A_i^u, tau(X)=Tr(X)/d, tau(1)=1, m=11, D=1+m*49=540):
  L_{X Y}[w,w'] = tau(w^dagger X Y w'),  w,w' in {1} U {A_s}
  K_V = [[ L_{H^2}, L_{H V_Q} ], [ L_{V_Q H}, L_{V_Q^2} ]]  (1080x1080).
All old-degree terms are independently re-summed from OLD.tval_dense / the
degree-2 orbit values; T/E orbit values are read from x and combined by brute
force sum over the actual message index i, then compared with the closed-form
same/diff formulas with factors 1,m-1,m-2.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

# ---------------------------------------------------------------- paths
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMPAIGN = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
)
PRIOR = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough",
)
R1_CL = os.path.join(
    PRIOR,
    "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06",
)
R1_OUT = os.path.join(
    CAMPAIGN, "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
)
R2_MODEL = os.path.join(
    CAMPAIGN, "runs/round2/pod1_quantum_upper_vq/model"
)
AGENT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)

sys.path.insert(0, R1_CL)
import clique_localizers as CL  # noqa: E402

OLD = CL.OLD
N = CL.N
m = 11
M = m * N
QIDX = list(CL.QIDX)
VERT = CL.VERTICES
Q0 = set(QIDX)
C325 = 325


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def maxabs(a):
    return float(np.max(np.abs(a))) if np.size(a) else 0.0


def svec_inverse(vec, nreal):
    """Inverse of row-major upper-triangle sqrt2 realified svec -> complex nc x nc."""
    nc = nreal // 2
    S = np.zeros((nreal, nreal), dtype=np.float64)
    r = 0
    sq2 = np.sqrt(2.0)
    for i in range(nreal):
        for j in range(i, nreal):
            val = vec[r] / sq2 if i != j else vec[r]
            S[i, j] = val
            S[j, i] = val
            r += 1
    assert r == len(vec)
    return S[:nc, :nc] - 1j * S[:nc, nc:]


def category(ms, mt, i):
    """Canonical orbit category of triple (message of s, message of t, B_i):
    0 both center (=i); 1 s center, t other; 2 s other, t center;
    3 both other same message; 4 other distinct."""
    if ms == mt == i:
        return 0
    if ms == i and mt != i:
        return 1
    if mt == i and ms != i:
        return 2
    if ms == mt and i != ms:
        return 3
    return 4


def main():
    t0 = time.time()
    rep = {"agent": "qd-p2-w05", "task": "formula audit of build_vq_blocks.py and exported VQ model"}
    print("building CL orbit/layout/func/groups ...", flush=True)
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    par = layout["par_old"]
    nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    n = layout["npar"]
    D = 1 + m * N
    msg = orb["msg"]
    vert = orb["vert"]
    vpair = orb["vpair"]
    orbTE = orb["orbTE"]
    nte = orb["nte"]
    assert nte == 5 * 325 and n == 4957
    rep["setup"] = {"n": n, "nold": nold, "D": D, "nte": nte,
                    "setup_seconds": round(time.time() - t0, 2)}

    # ------------------------------------------------------------ x vectors
    with np.load(os.path.join(R1_OUT, "reduction_map.npz")) as rm:
        T1 = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                           shape=tuple(rm["T_shape"]))
    with np.load(os.path.join(R1_OUT, "scs_probe_x.npz")) as zf:
        xr1 = np.asarray(zf["x"], dtype=np.float64).ravel()
    x_scs = np.asarray(T1 @ xr1).ravel()
    T2 = sp.load_npz(os.path.join(R2_MODEL, "VQ_T_4208_float.npz")).tocsr()
    rng = np.random.default_rng(20261221)
    z_r1 = rng.normal(size=T2.shape[1])
    z_r2 = rng.normal(size=T2.shape[1])
    x_rand1 = np.asarray(T2 @ z_r1).ravel()
    x_rand2 = np.asarray(T2 @ z_r2).ravel()
    x_list = [("scs_probe_x", x_scs), ("random_T4208_seed20261221_a", x_rand1),
              ("random_T4208_seed20261221_b", x_rand2)]
    rep["x_vectors"] = {}
    for tag, x in x_list:
        rep["x_vectors"][tag] = {
            "shape": list(x.shape), "p=x[0]": float(x[0]),
            "norm": float(np.linalg.norm(x)),
            "xold_equals_first_nold": True,
        }
    # verify round2 T lies in equality nullspace for Aeq749/Aeq793
    Aeq793 = sp.load_npz(os.path.join(R2_MODEL, "VQ_full_Aeq793_all.npz")).tocsr()
    rep["T_consistency"] = {
        "max|Aeq793 @ x_rand1|": float(np.max(np.abs(Aeq793 @ x_rand1))),
        "max|Aeq793 @ x_rand2|": float(np.max(np.abs(Aeq793 @ x_rand2))),
        "max|Aeq793 @ x_scs|": float(np.max(np.abs(Aeq793 @ x_scs))),
        "n_eq793": int(Aeq793.shape[0]), "nnz": int(Aeq793.nnz),
    }
    print("x vectors loaded; max |Aeq793 x_rand1| =",
          rep["T_consistency"]["max|Aeq793 @ x_rand1|"], flush=True)

    # ---------------------------------------------- raw (independent) old sums
    # Degree-2 coefficient helper: tau(A_{ma}^va A_{mb}^vb)
    idx_a = par["idx_a"]
    idx_b = par["idx_b"]

    def quad_coeff(ma, mb, va, vb):
        c = np.zeros(nold, dtype=np.complex128)
        dx = VERT[vb][0] - VERT[va][0]
        dy = VERT[vb][1] - VERT[va][1]
        d = OLD.OIDX[OLD.vertex_orbit(dx, dy)]
        if ma == mb:
            c[idx_a[d]] += 1.0
        else:
            if d not in OLD.CLOSED_ORBITS:
                c[idx_b[d]] += 1.0
        return c

    print("raw quadratic sums ...", flush=True)
    c_HVQ = np.zeros(nold, dtype=np.complex128)  # tau(H V_Q)=sum_i,p,u tau(A_0^p A_i^u)
    for i in range(m):
        for p in range(N):
            for u in QIDX:
                c_HVQ += quad_coeff(0, i, p, u)
    c_VQ2 = np.zeros(nold, dtype=np.complex128)  # tau(V_Q^2)=sum_{i,k,u,w} tau(A_i^u A_k^w)
    for i in range(m):
        for k in range(m):
            for u in QIDX:
                for w in QIDX:
                    c_VQ2 += quad_coeff(i, k, u, w)
    # Direct coefficient sums for cubic terms
    print("raw cubic sums tau(H V_Q A), tau(A H V_Q), tau(V_Q^2 A) ...", flush=True)
    raw_HVA = {}
    raw_AHV = {}
    raw_VQ2A = {}
    for j in (0, 1, 2):
        A = np.zeros((N, nold), dtype=np.complex128)
        B = np.zeros((N, nold), dtype=np.complex128)
        C = np.zeros((N, nold), dtype=np.complex128)
        for v in range(N):
            accA = np.zeros(nold, dtype=np.complex128)
            accB = np.zeros(nold, dtype=np.complex128)
            for i in range(m):
                for p in range(N):
                    for u in QIDX:
                        accA += OLD.tval_dense((0, i, j), (p, u, v), par)
                        accB += OLD.tval_dense((j, 0, i), (v, p, u), par)
            accC = np.zeros(nold, dtype=np.complex128)
            for i in range(m):
                for k in range(m):
                    for u in QIDX:
                        for w in QIDX:
                            accC += OLD.tval_dense((i, k, j), (u, w, v), par)
            A[v] = accA
            B[v] = accB
            C[v] = accC
        raw_HVA[j] = A
        raw_AHV[j] = B
        raw_VQ2A[j] = C
        print(f"  j={j} done ({round(time.time()-t0,1)}s)", flush=True)

    fHVA = np.asarray(funcs["cHA1_rel"][0] + (m - 1) * funcs["cHA1_rel"][1])
    fAHV = np.asarray(funcs["cAH1_rel"][0] + (m - 1) * funcs["cAH1_rel"][1])
    fAA1V = np.asarray(funcs["cAA1_rel"][0] + (m - 1) * funcs["cAA1_rel"][1])
    rep["coefficient_identities"] = {
        "max|cAH1_rel - conj(cHA1_rel)|": maxabs(np.asarray(funcs["cAH1_rel"]) - np.conj(np.asarray(funcs["cHA1_rel"]))),
        "max|cHA1_rel|": maxabs(np.asarray(funcs["cHA1_rel"])),
    }

    # term-level raw-vs-formula checks on all x
    term_checks = {}
    for tag, x in x_list:
        xold = x[:nold]
        e = {}
        hvq_raw = complex(c_HVQ @ xold)
        hvq_form = complex(m * (funcs["cHA"] @ xold))
        e["tau_HVQ"] = {"raw_quad": hvq_raw.real, "formula_m_cHA": hvq_form.real,
                        "abs_diff": float(abs(hvq_raw - hvq_form)),
                        "rel_diff": float(abs(hvq_raw - hvq_form) / max(abs(hvq_raw), 1e-300))}
        vq2_raw = complex(c_VQ2 @ xold)
        vq2_form = complex(m * (funcs["cA2"] @ xold))
        e["tau_VQ2"] = {"raw_quad": vq2_raw.real, "formula_m_cA2": vq2_form.real,
                        "abs_diff": float(abs(vq2_raw - vq2_form)),
                        "rel_diff": float(abs(vq2_raw - vq2_form) / max(abs(vq2_raw), 1e-300))}
        for nm, rawd, formd in (("tau_HVA", raw_HVA, fHVA),
                                ("tau_AHV", raw_AHV, fAHV),
                                ("tau_VQ2A", raw_VQ2A, fAA1V)):
            vals = {j: rawd[j] @ xold for j in (0, 1, 2)}
            form_v = formd @ xold
            # message-independence residual among j=0,1,2
            indep = max(float(np.max(np.abs(vals[0] - vals[1]))),
                        float(np.max(np.abs(vals[0] - vals[2]))),
                        float(np.max(np.abs(vals[1] - vals[2]))))
            diffs = {j: float(np.max(np.abs(vals[j] - form_v))) for j in (0, 1, 2)}
            rels = {j: float(np.max(np.abs(vals[j] - form_v)) / max(np.max(np.abs(form_v)), 1e-300)) for j in (0, 1, 2)}
            e[nm] = {"max_abs_diff_raw_vs_formula_j0_j1_j2": diffs,
                     "max_rel_diff": rels,
                     "message_j_independence_max_abs": indep,
                     "max|formula|": float(np.max(np.abs(form_v)))}
        term_checks[tag] = e
        print(f"term checks {tag}: HVQ diff {e['tau_HVQ']['abs_diff']:.2e}, "
              f"VQ2 diff {e['tau_VQ2']['abs_diff']:.2e}, "
              f"HVA maxdiff {max(e['tau_HVA']['max_abs_diff_raw_vs_formula_j0_j1_j2'].values()):.2e}, "
              f"AHV {max(e['tau_AHV']['max_abs_diff_raw_vs_formula_j0_j1_j2'].values()):.2e}, "
              f"AA1V {max(e['tau_VQ2A']['max_abs_diff_raw_vs_formula_j0_j1_j2'].values()):.2e}", flush=True)
    rep["term_level_checks"] = term_checks

    # ---------------------------------------------------------- orbit values
    def orbit_values(x, parammap):
        vals = np.zeros(nte, dtype=np.complex128)
        for o, plist in parammap.items():
            v = 0j
            for pidx, coef in plist:
                v += coef * x[pidx]
            vals[o] = v
        return vals

    # ------------------------------------------------ direct full K_V builder
    def build_direct(x):
        xold = x[:nold]
        tv = orbit_values(x, layout["T_param"])
        ev = orbit_values(x, layout["E_param"])
        # precomputed raw evaluations at this x for j=0 and j=1 (j>=1 equivalent)
        HVA0 = raw_HVA[0] @ xold
        HVA1 = raw_HVA[1] @ xold
        AHV0 = raw_AHV[0] @ xold
        AHV1 = raw_AHV[1] @ xold
        VQ2A0 = raw_VQ2A[0] @ xold
        VQ2A1 = raw_VQ2A[1] @ xold
        cH2 = complex(funcs["cH2"] @ xold)
        cHA = complex(funcs["cHA"] @ xold)
        cA2 = complex(funcs["cA2"] @ xold)
        cH2A = complex(funcs["cH2A"] @ xold)
        xX = np.asarray(x[offX:offX + nX], dtype=float)
        Xmat = xX[orb["orbX"]]
        HH = np.empty((D, D), dtype=np.complex128)
        HH[0, 0] = cH2
        HH[0, 1:] = cH2A
        HH[1:, 0] = np.conj(cH2A)
        HH[1:, 1:] = Xmat
        HA = np.empty((D, D), dtype=np.complex128)
        HA[0, 0] = complex(c_HVQ @ xold)
        # per site: raw value for its message j; j=0 -> HVA0, else HVA1
        HA[0, 1:] = np.where(msg == 0, HVA0[vert], HVA1[vert])
        HA[1:, 0] = np.where(msg == 0, AHV0[vert], AHV1[vert])
        AA = np.empty((D, D), dtype=np.complex128)
        AA[0, 0] = complex(c_VQ2 @ xold)
        AA[0, 1:] = np.where(msg == 0, VQ2A0[vert], VQ2A1[vert])
        AA[1:, 0] = np.conj(AA[0, 1:])
        # brute force T_V[s,t] = sum_i tau(A_s H B_i A_t) and E_V analog
        TV = np.empty((M, M), dtype=np.complex128)
        EV = np.empty((M, M), dtype=np.complex128)
        # precompute category combos per message-pair relation for speed
        ms_arr = msg
        for s in range(M):
            ms = int(ms_arr[s])
            vs = int(vert[s])
            for t in range(M):
                mt = int(ms_arr[t])
                vp = int(vpair[vs, int(vert[t])])
                accT = 0j
                accE = 0j
                for i in range(m):
                    c = category(ms, mt, i)
                    idx = c * C325 + vp
                    accT += tv[idx]
                    accE += ev[idx]
                TV[s, t] = accT
                EV[s, t] = accE
        HA[1:, 1:] = TV
        AA[1:, 1:] = EV
        KV = np.block([[HH, HA], [HA.conj().T, AA]])
        return {"KV": KV, "HH": HH, "HA": HA, "AA": AA, "TV": TV, "EV": EV,
                "tv": tv, "ev": ev, "Xmat": Xmat}

    def formula_pair_matrix(tv, kind):
        # closed-form per-pair combination based on message equality relative
        # to fixed centre 0, as used by build_vq_blocks (T/E orbit values)
        out = np.empty((M, M), dtype=np.complex128)
        for s in range(M):
            for t in range(M):
                vp = int(vpair[int(vert[s]), int(vert[t])])
                if msg[s] == msg[t]:
                    out[s, t] = tv[0 * C325 + vp] + (m - 1) * tv[3 * C325 + vp]
                else:
                    out[s, t] = (tv[1 * C325 + vp] + tv[2 * C325 + vp]
                                 + (m - 2) * tv[4 * C325 + vp])
        return out

    # group basis checks
    rep["group_basis"] = []
    for g in groups:
        Q = g["Q"]
        rep["group_basis"].append({
            "name": g["name"] + "_" + g["sector"], "b": int(g["b"]),
            "dimrho": int(g["dimrho"]),
            "max|Q^T Q - I|": float(np.max(np.abs(Q.T @ Q - np.eye(Q.shape[1])))),
            "Q_imag_max": float(np.max(np.abs(Q.imag))) if np.iscomplexobj(Q) else 0.0,
        })

    # --------------------------------------------------------- per-x K_V compare
    with np.load(os.path.join(R1_OUT, "vq_blocks.npz")) as vz:
        Vblocks = {k: np.asarray(vz[k]) for k in vz.files}
    with open(os.path.join(R1_OUT, "vq_blocks_meta.json")) as fh:
        vmeta = json.load(fh)
    bmeta = vmeta["blocks"]
    gmap = {g["name"] + "_" + g["sector"]: g for g in groups}

    results = {}
    for tag, x in x_list:
        print(f"building direct full K_V for {tag} ...", flush=True)
        bd = build_direct(x)
        KV = bd["KV"]
        KVs = 0.5 * (KV + KV.conj().T)
        eig_full = np.linalg.eigvalsh(KVs)
        e = {
            "KV_shape": list(KV.shape),
            "KV_hermiticity_err": float(np.max(np.abs(KV - KV.conj().T))),
            "KV_min_eig": float(eig_full[0]),
            "KV_max_eig": float(eig_full[-1]),
            "KV_n_neg_lt_-1e-6": int(np.sum(eig_full < -1e-6)),
            "HH_hermiticity_err": float(np.max(np.abs(bd["HH"] - bd["HH"].conj().T))),
            "HA_hermiticity_err": float(np.max(np.abs(bd["HA"] - bd["HA"].conj().T))),
            "AA_hermiticity_err": float(np.max(np.abs(bd["AA"] - bd["AA"].conj().T))),
            "HA_1n0_vs_conj_HA_0n1_max_abs": float(np.max(np.abs(bd["HA"][1:, 0] - np.conj(bd["HA"][0, 1:])))),
            "HA_1n0_vs_conj_HA_0n1_rel": float(np.max(np.abs(bd["HA"][1:, 0] - np.conj(bd["HA"][0, 1:]))) /
                                                   max(float(np.max(np.abs(bd["HA"][0, 1:]))), 1e-300)),
            "T_V_bruteforce_vs_pairformula_max_abs": float(np.max(np.abs(
                bd["TV"] - formula_pair_matrix(bd["tv"], "T")))),
            "E_V_bruteforce_vs_pairformula_max_abs": float(np.max(np.abs(
                bd["EV"] - formula_pair_matrix(bd["ev"], "E")))),
            "T_V_hermiticity_err": float(np.max(np.abs(bd["TV"] - bd["TV"].conj().T))),
            "E_V_hermiticity_err": float(np.max(np.abs(bd["EV"] - bd["EV"].conj().T))),
            "blocks": [],
        }
        # compare each round1 block R_k x with symmetry projection of direct KV
        union_eigs = []
        for k, bm in enumerate(bmeta):
            b = int(bm["b"])
            nc = 2 * b
            nreal = 2 * nc
            g = gmap[bm["name"]]
            Q = g["Q"]
            P = np.zeros((2 * D, nc), dtype=np.float64)
            P[:D, :b] = Q
            P[D:, b:] = Q
            C_proj = P.T @ KV @ P
            vec = Vblocks[f"R{k}"].astype(np.float64) @ x
            C_R = svec_inverse(vec, nreal)
            diff = C_R - C_proj
            ev_R = np.linalg.eigvalsh(0.5 * (C_R + C_R.conj().T))
            copies = int(g["dimrho"]) * (1 if g["sector"] == "triv" else (m - 2))
            union_eigs.extend(list(ev_R) * copies)
            e["blocks"].append({
                "k": k, "name": bm["name"], "b": b, "nreal": nreal,
                "copies": copies,
                "max_abs_Rx_minus_Kproj": float(np.max(np.abs(diff))),
                "fro_rel_Rx_minus_Kproj": float(np.linalg.norm(diff) /
                                                  max(np.linalg.norm(C_proj), 1e-300)),
                "max_abs_Kproj": float(np.max(np.abs(C_proj))),
                "C_R_min_eig": float(ev_R[0]), "C_R_max_eig": float(ev_R[-1]),
                "C_R_hermiticity_err": float(np.max(np.abs(C_R - C_R.conj().T))),
            })
        union_eigs = np.sort(np.asarray(union_eigs))
        e["union_eigs_len"] = int(len(union_eigs))
        e["union_equals_full_spec_max_abs"] = float(np.max(np.abs(union_eigs - eig_full))) if len(union_eigs) == len(eig_full) else None
        e["union_min_eig"] = float(union_eigs[0])
        e["max_block_Rx_minus_Kproj"] = float(max(b["max_abs_Rx_minus_Kproj"] for b in e["blocks"]))
        results[tag] = e
        print(f"  {tag}: full KV min eig {eig_full[0]:.12e}; max block |Rx-Kproj| "
              f"{e['max_block_Rx_minus_Kproj']:.3e}; union=full err {e['union_equals_full_spec_max_abs']}", flush=True)
        # per-block details printed once for SCS
        if tag == "scs_probe_x":
            for b in e["blocks"]:
                print(f"    {b['name']}: min eig {b['C_R_min_eig']:.9e} maxdiff "
                      f"{b['max_abs_Rx_minus_Kproj']:.2e} frorel {b['fro_rel_Rx_minus_Kproj']:.2e}", flush=True)
        # save direct KV summary/arrays for SCS only (large, keep compressed)
        if tag == "scs_probe_x":
            np.savez_compressed(os.path.join(OUT, "direct_KV_at_scs.npz"),
                                KV=KV, HH=bd["HH"], HA=bd["HA"], AA=bd["AA"])
    rep["x_results"] = results

    # ---------------------------------------------- model/export sign checks
    print("checking corrected exported model ...", flush=True)
    label_file = os.path.join(R2_MODEL, "VQ_psd_labels.json")
    with open(label_file) as fh:
        lab = json.load(fh)
    dims_all = [int(d) for d in lab["dims"]]
    labels = lab["labels"]
    rows_all = [d * (d + 1) // 2 for d in dims_all]
    offs = np.concatenate([[0], np.cumsum(rows_all)])
    off_vq = int(offs[22])
    assert sum(rows_all[:22]) == 19496 and sum(rows_all[22:]) == 13552
    Arow = sp.load_npz(os.path.join(R2_MODEL, "VQ_full_Apsd_rowmajor.npz")).tocsr()
    Acol = sp.load_npz(os.path.join(R2_MODEL, "VQ_full_Apsd_colmajor.npz")).tocsr()
    Ared_row = sp.load_npz(os.path.join(R2_MODEL, "VQ_red4208_Apsd_rowmajor.npz")).tocsr()
    Ared_col = sp.load_npz(os.path.join(R2_MODEL, "VQ_red4208_Apsd_colmajor.npz")).tocsr()
    perm = np.load(os.path.join(R2_MODEL, "VQ_svec_col_row_perm.npy"))
    with open(os.path.join(R2_MODEL, "VQ_MODEL_SHA256.json")) as fh:
        man = json.load(fh)
    rep["model_files"] = {
        "hashes_measured": {
            "VQ_full_Apsd_rowmajor.npz": sha_file(os.path.join(R2_MODEL, "VQ_full_Apsd_rowmajor.npz")),
            "VQ_full_Apsd_colmajor.npz": sha_file(os.path.join(R2_MODEL, "VQ_full_Apsd_colmajor.npz")),
            "VQ_red4208_Apsd_rowmajor.npz": sha_file(os.path.join(R2_MODEL, "VQ_red4208_Apsd_rowmajor.npz")),
            "VQ_red4208_Apsd_colmajor.npz": sha_file(os.path.join(R2_MODEL, "VQ_red4208_Apsd_colmajor.npz")),
            "VQ_blocks_rowmajor.npz": sha_file(os.path.join(R2_MODEL, "VQ_blocks_rowmajor.npz")),
            "VQ_MODEL_SHA256.json": sha_file(os.path.join(R2_MODEL, "VQ_MODEL_SHA256.json")),
        },
        "manifest_exported_utc": man.get("exported_utc"),
        "manifest_rowmajor_sha": man.get("files", {}).get("VQ_full_Apsd_rowmajor.npz", {}).get("sha256"),
    }
    # round1 R_k unchanged in round2 VQ_blocks_rowmajor
    with np.load(os.path.join(R2_MODEL, "VQ_blocks_rowmajor.npz")) as vz2:
        r2_unchanged = {}
        for k in range(10):
            r2_unchanged[f"R{k}"] = {
                "max_abs_diff": float(np.max(np.abs(Vblocks[f"R{k}"] - np.asarray(vz2[f"R{k}"])))),
                "shapes": [list(Vblocks[f"R{k}"].shape), list(np.asarray(vz2[f"R{k}"]).shape)],
            }
    rep["round2_blocks_identical_to_round1"] = all(v["max_abs_diff"] == 0.0 for v in r2_unchanged.values())
    rep["round2_blocks_max_diff"] = float(max(v["max_abs_diff"] for v in r2_unchanged.values()))

    # tail rows of full rowmajor/colmajor compared to round1 R_k
    tail = {"rowmajor": {}, "colmajor": {}}
    # stacked R_k @ x for SCS x and a random x
    perm_seg = perm[off_vq:off_vq + 13552] - off_vq
    assert perm_seg.min() >= 0 and perm_seg.max() < 13552, (perm_seg.min(), perm_seg.max())
    for tag_x, x in (("scs_probe_x", x_scs), ("random_T4208_a", x_rand1)):
        off = off_vq
        Rstack = np.concatenate([Vblocks[f"R{k}"].astype(np.float64) @ x for k in range(10)])
        yrow = Arow[off:off + 13552, :] @ x
        ycol = Acol[off:off + 13552, :] @ x
        tail["rowmajor"][tag_x] = {
            "max|A_tail_x + Rstack|": float(np.max(np.abs(yrow + Rstack))),
            "max|A_tail_x - Rstack|": float(np.max(np.abs(yrow - Rstack))),
        }
        tail["colmajor"][tag_x] = {
            "max|A_tail_x + Rstack|": float(np.max(np.abs(ycol + Rstack))),
            "max|A_tail_x - Rstack|": float(np.max(np.abs(ycol - Rstack))),
            "max|Acol - Arow[perm]|": float(np.max(np.abs(ycol - yrow[perm_seg]))),
        }
    # direct matrix-level diff for rowmajor tail (no x) against -R
    d_row = 0.0
    d_plus = 0.0
    d_neg = 0.0
    offfull = off_vq
    for k, bm in enumerate(bmeta):
        rows = int(bm["rows"])
        Ablk = Arow[offfull:offfull + rows]
        Rblk = sp.csr_matrix(Vblocks[f"R{k}"].astype(np.float64))
        d_plus = max(d_plus, float(np.max(np.abs((Ablk - Rblk).data))) if (Ablk - Rblk).nnz else 0.0)
        d_neg = max(d_neg, float(np.max(np.abs((Ablk + Rblk).data))) if (Ablk + Rblk).nnz else 0.0)
        offfull += rows
    tail["matrix_level_rowmajor_tail"] = {
        "max|A_tail - R|=0_means_uncorrected": d_plus,
        "max|A_tail + R|=0_means_corrected_minus_R": d_neg,
    }
    rep["export_model_tail_checks"] = tail

    # slack-matrix sign check at SCS x: b-Ax should be svec(K) for corrected model
    bpsd = np.load(os.path.join(R2_MODEL, "VQ_full_bpsd.npy"))
    slack_vq = bpsd[off_vq:off_vq + 13552] - Arow[off_vq:off_vq + 13552, :] @ x_scs
    C_slack = []
    off = 0
    for k, bm in enumerate(bmeta):
        rows = int(bm["rows"])
        C = svec_inverse(slack_vq[off:off + rows], int(bm["nreal"]))
        ev = np.linalg.eigvalsh(0.5 * (C + C.conj().T))
        C_slack.append({"k": k, "name": bm["name"], "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
        off += rows
    rep["slack_as_psd_at_scs"] = {
        "blocks": C_slack,
        "union_min_eig": float(min(x["min_eig"] for x in C_slack)),
        "note": "Corrected model A_tail=-R, b=0 => slack=b-Ax=+R x=svec(K_V) PSD sign; min eig should be -0.042622...",
    }

    # old K-block sign check: exported A=-R for old rows? Compare slack to projected full K0
    print("checking old K-block exported sign ...", flush=True)
    K0_full = CL.full_K_matrices(m, layout, orb, funcs, x_scs)
    oldK = []
    for k, g in enumerate(groups):
        name = g["name"] + "_" + g["sector"]
        idx_label = labels.index("clique_K:" + name)
        off = int(offs[idx_label])
        rows = int(rows_all[idx_label])
        b = int(g["b"])
        nreal = rows_to_nreal = int(round((np.sqrt(8 * rows + 1) - 1) / 2))
        Q = g["Q"]
        P = np.zeros((2 * D, nreal // 2), dtype=np.float64)
        P[:D, :b] = Q
        P[D:, b:] = Q
        C_proj = P.T @ K0_full @ P
        slack = bpsd[off:off + rows] - Arow[off:off + rows, :] @ x_scs
        C_exp = svec_inverse(slack, nreal)
        # also negative-R convention would give -C_proj
        oldK.append({
            "name": name, "rows": rows,
            "max|C_slack - K0_proj|": float(np.max(np.abs(C_exp - C_proj))),
            "max|C_slack + K0_proj|": float(np.max(np.abs(C_exp + C_proj))),
            "min_eig_slack": float(np.linalg.eigvalsh(0.5 * (C_exp + C_exp.conj().T))[0]),
        })
    rep["old_K_block_sign_check"] = oldK

    # reduced / colmajor inheritance: evaluate at random z for x=T z
    off = off_vq
    Rstack_r = np.concatenate([Vblocks[f"R{k}"].astype(np.float64) @ x_rand1 for k in range(10)])
    yred_row = Ared_row[off:off + 13552, :] @ z_r1
    yred_col = Ared_col[off:off + 13552, :] @ z_r1
    yfull_row = Arow[off:off + 13552, :] @ x_rand1
    yfull_col = Acol[off:off + 13552, :] @ x_rand1
    rep["reduced_and_colmajor_checks"] = {
        "max|Ared_row_tail z - Afull_row_tail x|": float(np.max(np.abs(yred_row - yfull_row))),
        "max|Ared_col_tail z - Afull_col_tail x|": float(np.max(np.abs(yred_col - yfull_col))),
        "max|Afull_row_tail x + Rstack x|": float(np.max(np.abs(yfull_row + Rstack_r))),
        "max|Afull_col_tail x + Rstack x|": float(np.max(np.abs(yfull_col + Rstack_r))),
        "max|Ared_row_tail z + Rstack x|": float(np.max(np.abs(yred_row + Rstack_r))),
        "max|Ared_col_tail z + Rstack x|": float(np.max(np.abs(yred_col + Rstack_r))),
        "max|Afull_col_tail x - Afull_row_tail x[perm]|": float(np.max(np.abs(yfull_col - yfull_row[perm_seg]))),
        "max|Ared_col_tail z - Ared_row_tail z[perm_vq]|": float(np.max(np.abs(yred_col - yred_row[perm_seg]))),
        "interpretation": "Tails of full rowmajor, full colmajor, reduced rowmajor, reduced colmajor all equal -R(x) = -svec(K_V(x)) in the corrected model (wrong sign was +R in the pre-correction export).",
    }

    # record pre-correction observation from the earlier read of model
    rep["pre_correction_observation"] = {
        "when_observed": "before Pod1 correction ~11:22-11:23 local (16:17Z export)",
        "old_rowmajor_sha_from_interface": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
        "observed_tail_relation": "A_tail == +R_k exactly (max|A-R|=0.0 for all 10 blocks; max|A+R|=1400.82 for A1_triv); b=0 => conic slack = -R x = -svec(K_V) => enforced K_V <= 0.",
        "consequence": "Round-2 original exported model and round-1 scs_vq_probe.py (which stacked +R rows) had the wrong PSD sign for all 10 VQ blocks; round-1 vq_blocks.npz R itself is correct and unchanged.",
        "round1_scs_vq_probe_sign": "verified from scripts/scs_vq_probe.py: Vrows=[csr(V[Rk])...]; A=sp.vstack([...]+Vrows) (no minus).",
    }

    rep["seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "audit_vq_formulas.json"), "w") as f:
        json.dump(rep, f, indent=2)
    print("wrote", os.path.join(OUT, "audit_vq_formulas.json"), "in", rep["seconds"], "s", flush=True)

    # short printed summary
    print("SUMMARY")
    for tag, x in x_list:
        r = results[tag]
        print(f" {tag}: KV min eig {r['KV_min_eig']:.12e}; max block diff {r['max_block_Rx_minus_Kproj']:.3e}; "
              f"union-full spec err {r['union_equals_full_spec_max_abs']}; "
              f"HA offdiag sym {r['HA_1n0_vs_conj_HA_0n1_max_abs']:.2e}; TVcombo {r['T_V_bruteforce_vs_pairformula_max_abs']:.2e}")
    print(" tail rowmajor max|A+R|", tail["rowmajor"]["scs_probe_x"]["max|A_tail_x + Rstack|"],
          "max|A-R|", tail["rowmajor"]["scs_probe_x"]["max|A_tail_x - Rstack|"])
    print(" slack PSD union min eig", rep["slack_as_psd_at_scs"]["union_min_eig"])
    print(" reduced/colmajor", rep["reduced_and_colmajor_checks"])


if __name__ == "__main__":
    main()
