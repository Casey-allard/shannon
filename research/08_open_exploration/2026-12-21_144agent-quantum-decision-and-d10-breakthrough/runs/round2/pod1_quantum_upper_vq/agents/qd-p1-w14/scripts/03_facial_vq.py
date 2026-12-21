#!/usr/bin/env python3
"""Round-2 qd-p1-w14: common kernels / facial reduction of all 32 PSD blocks of the
VQ-strengthened m=11 model over the 4208-dimensional affine hull null(Aeq749).

For complex Hermitian blocks (30 of 32) work with the complex s x s matrix
(s = nreal/2); real blocks old:M2_triv (50) / old:M2_std (49) processed real.
G = G_full - sum_{m,n} C_{mn} U_m^* U_n,  C = (A A^T)^{-1},  U_m = sum_j A_{mj} H_j.
Kernel over affine hull = ker G intersect ker(const) (const only old:M2_triv).
Writes outputs/common_kernel_vq.{json,npz}.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
AG = HERE.parent
MODEL = AG.parent.parent / "model"
OUT = AG / "outputs"; OUT.mkdir(exist_ok=True)

with open(MODEL / "VQ_psd_labels.json") as f:
    labels = json.load(f)["labels"]
dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
n = Apsd.shape[1]
m_eq = Aeq.shape[0]
assert n == 4957 and m_eq == 749
# projector data
t0 = time.time()
G = (Aeq @ Aeq.T).toarray()
print("gram", G.shape, "cond", np.linalg.cond(G), "time", round(time.time() - t0, 1), flush=True)
C = np.linalg.inv(G)
Aeq_csc = Aeq.tocsc()
col_rows = []
for j in range(n):
    s, e = Aeq_csc.indptr[j], Aeq_csc.indptr[j + 1]
    col_rows.append(list(zip(Aeq_csc.indices[s:e].tolist(), Aeq_csc.data[s:e].tolist())))
# test-vector projector for verification: x = z - Aeq^T G^{-1} Aeq z
def proj_null(z):
    return z - Aeq.T @ (C @ (Aeq @ z))

res = {"m_eq": m_eq, "n": n, "free_dim": n - m_eq, "blocks": {}}
bases = {}
r0 = 0
for bi, (lab, d) in enumerate(zip(labels, dims)):
    t0 = time.time()
    rc = d * (d + 1) // 2
    Ablk = Apsd[r0:r0 + rc]
    r0 += rc
    real_block = lab in ("old:M2_triv", "old:M2_std")
    ii_all, jj_all = np.triu_indices(d)
    if not real_block:
        s = d // 2
        mask = ii_all < s
        ii = ii_all[mask]; jj = jj_all[mask]
        Aused = Ablk[mask]
        Aus_csc = Aused.tocsc()
        col_entries = []
        for j in range(n):
            st, en = Aus_csc.indptr[j], Aus_csc.indptr[j + 1]
            col_entries.append((Aus_csc.indices[st:en], Aus_csc.data[st:en]))
        d2 = s * s
        G_full = np.zeros((s, s), dtype=np.complex128)
        U = np.zeros((m_eq, s, s), dtype=np.complex128)
        SQ2 = np.sqrt(2.0)
        s2 = s
        for j in range(n):
            idx, vals = col_entries[j]
            H = np.zeros((s, s), dtype=np.complex128)
            if idx.size:
                a = ii[idx]; b = jj[idx]; v = vals.astype(float)
                m1 = b < s
                if np.any(m1):
                    a1 = a[m1]; b1 = b[m1]; v1 = v[m1]
                    diag = a1 == b1
                    H[a1[diag], b1[diag]] += v1[diag]
                    od = ~diag
                    if np.any(od):
                        vo = v1[od] / SQ2
                        H[a1[od], b1[od]] += vo
                        H[b1[od], a1[od]] += vo
                m2 = ~m1
                if np.any(m2):
                    a2 = a[m2]; b2 = b[m2] - s; v2 = v[m2] / SQ2
                    H[a2, b2] += -1j * v2
                    H[b2, a2] += 1j * v2
            G_full += H.conj().T @ H
            for (mi, coef) in col_rows[j]:
                U[mi] += coef * H
        Uf = U.reshape(m_eq, d2)
        Cf = C @ Uf
        Cf3 = Cf.reshape(m_eq, s, s)
        corr = np.zeros((s, s), dtype=np.complex128)
        for mi in range(m_eq):
            corr += Cf3[mi].conj().T @ U[mi]
        G_aug = G_full - corr
        G_aug = 0.5 * (G_aug + G_aug.conj().T)
        G_full_s = 0.5 * (G_full + G_full.conj().T)
        wf, Vf = np.linalg.eigh(G_full_s)
        wa, Va = np.linalg.eigh(G_aug)
        scale_f = max(1.0, float(np.max(np.abs(wf))))
        scale_a = max(1.0, float(np.max(np.abs(wa))))
        ker_f = [t for t in range(len(wf)) if wf[t] <= 1e-8 * scale_f]
        ker_a = [t for t in range(len(wa)) if wa[t] <= 1e-8 * scale_a]
        bf = Vf[:, ker_f] if ker_f else np.zeros((s, 0), dtype=np.complex128)
        ba = Va[:, ker_a] if ker_a else np.zeros((s, 0), dtype=np.complex128)
        kfull_real = 2 * bf.shape[1]
        kaug_real = 2 * ba.shape[1]
        entry = {"dim": int(d), "complex": True, "complex_size": int(s),
                 "kernel_full_complex": int(bf.shape[1]), "kernel_full_real": int(kfull_real),
                 "kernel_aug_complex": int(ba.shape[1]), "kernel_aug_real": int(kaug_real),
                 "eigmin_full": float(wf[0]), "eigmax_full": float(wf[-1]),
                 "eigmin_aug": float(wa[0]), "eigmax_aug": float(wa[-1]),
                 "reduced_dim_full": int(d - kfull_real), "reduced_dim_aug": int(d - kaug_real),
                 "svec_rows_before": int(rc),
                 "svec_rows_after_full": int((d - kfull_real) * (d - kfull_real + 1) // 2),
                 "svec_rows_after_aug": int((d - kaug_real) * (d - kaug_real + 1) // 2)}
        bases[lab + "|full"] = bf
        bases[lab + "|aug"] = ba
        # verification on random nullspace vectors
        if ba.shape[1] > 0:
            rng = np.random.default_rng(700 + bi)
            z = rng.standard_normal((n, 2))
            X = proj_null(z)
            # compute B(x) @ ba for each of 2 samples by re-looping columns
            Y = np.zeros((s, ba.shape[1], 2), dtype=np.complex128)
            for j in range(n):
                idx, vals = col_entries[j]
                if idx.size == 0: continue
                H = np.zeros((s, s), dtype=np.complex128)
                a = ii[idx]; b = jj[idx]; v = vals.astype(float)
                m1 = b < s
                if np.any(m1):
                    a1 = a[m1]; b1 = b[m1]; v1 = v[m1]
                    diag = a1 == b1
                    H[a1[diag], b1[diag]] += v1[diag]
                    od = ~diag
                    if np.any(od):
                        vo = v1[od] / SQ2
                        H[a1[od], b1[od]] += vo
                        H[b1[od], a1[od]] += vo
                m2 = ~m1
                if np.any(m2):
                    a2 = a[m2]; b2 = b[m2] - s; v2 = v[m2] / SQ2
                    H[a2, b2] += -1j * v2
                    H[b2, a2] += 1j * v2
                HQ = H @ ba
                Y += HQ[:, :, None] * X[j][None, None, :]
            entry["verify_random_null_residual"] = float(np.max(np.abs(Y)))
        print(f"{lab:16s} d {d:3d} kfull {kfull_real:2d} kaug {kaug_real:2d} red {d-kaug_real:3d} rows {rc}->{entry['svec_rows_after_aug']} ({time.time()-t0:.1f}s)", flush=True)
    else:
        # real block
        Ab = Ablk.tocsc()
        col_entries = []
        for j in range(n):
            st, en = Ab.indptr[j], Ab.indptr[j + 1]
            col_entries.append((Ab.indices[st:en], Ab.data[st:en]))
        G_full = np.zeros((d, d))
        U = np.zeros((m_eq, d, d))
        SQ2 = np.sqrt(2.0)
        for j in range(n):
            idx, vals = col_entries[j]
            M = np.zeros((d, d))
            if idx.size:
                a = ii_all[idx]; b = jj_all[idx]; v = vals.astype(float)
                diag = a == b
                M[a[diag], b[diag]] += v[diag]
                od = ~diag
                if np.any(od):
                    vo = v[od] / SQ2
                    M[a[od], b[od]] += vo
                    M[b[od], a[od]] += vo
            G_full += M @ M
            for (mi, coef) in col_rows[j]:
                U[mi] += coef * M
        Uf = U.reshape(m_eq, d * d)
        Cf = (C @ Uf).reshape(m_eq, d, d)
        corr = np.zeros((d, d))
        for mi in range(m_eq):
            corr += Cf[mi].T @ U[mi]
        G_aug = G_full - corr
        G_aug = 0.5 * (G_aug + G_aug.T)
        G_full_s = 0.5 * (G_full + G_full.T)
        wf, Vf = np.linalg.eigh(G_full_s)
        wa, Va = np.linalg.eigh(G_aug)
        scale_f = max(1.0, float(np.max(np.abs(wf))))
        scale_a = max(1.0, float(np.max(np.abs(wa))))
        kf = [t for t in range(d) if wf[t] <= 1e-8 * scale_f]
        ka = [t for t in range(len(wa)) if wa[t] <= 1e-8 * scale_a]
        ba = Va[:, ka] if ka else np.zeros((d, 0))
        # constant term: bpsd block -> C0 matrix
        bblock = bpsd[r0 - rc:r0]
        entry = {"dim": int(d), "complex": False, "kernel_full_real": len(kf),
                 "kernel_aug_real": None, "eigmin_full": float(wf[0]), "eigmax_full": float(wf[-1]),
                 "eigmin_aug": float(wa[0]), "eigmax_aug": float(wa[-1]),
                 "const_nonzero": bool(np.any(bblock != 0))}
        if entry["const_nonzero"]:
            # build C0 matrix from bpsd block (positive sign: svec(C0)=bpsd block)
            C0 = np.zeros((d, d))
            idxb = np.nonzero(bblock)[0]
            a = ii_all[idxb]; b = jj_all[idxb]; v = bblock[idxb]
            diag = a == b
            C0[a[diag], b[diag]] += v[diag]
            od = ~diag
            if np.any(od):
                vo = v[od] / SQ2
                C0[a[od], b[od]] += vo
                C0[b[od], a[od]] += vo
            # intersect ker(G_aug) with ker(C0)
            if ba.shape[1] > 0:
                M0 = C0 @ ba
                _, sv, vt = np.linalg.svd(M0, full_matrices=True)
                rM = int(np.sum(sv > 1e-9 * max(1.0, sv[0] if sv.size else 1.0)))
                kd = ba.shape[1] - rM
                if kd:
                    ba = ba @ vt[rM:].T
                else:
                    ba = np.zeros((d, 0))
                entry["const_kernel_intersection_dim"] = int(kd)
            entry["kernel_aug_real"] = int(ba.shape[1])
        else:
            if ba.shape[1] and False:
                pass
            entry["kernel_aug_real"] = int(ba.shape[1])
            ba = ba
        kf_real = len(kf); ka_real = entry["kernel_aug_real"]
        entry["kernel_full_complex"] = None
        entry["reduced_dim_full"] = int(d - kf_real); entry["reduced_dim_aug"] = int(d - ka_real)
        entry["svec_rows_before"] = int(rc)
        entry["svec_rows_after_full"] = int((d - kf_real) * (d - kf_real + 1) // 2)
        entry["svec_rows_after_aug"] = int((d - ka_real) * (d - ka_real + 1) // 2)
        bases[lab + "|full"] = Vf[:, kf] if kf else np.zeros((d, 0))
        bases[lab + "|aug"] = ba
        if ba.shape[1] > 0:
            rng = np.random.default_rng(701 + bi)
            z = rng.standard_normal((n, 2)); X = proj_null(z)
            Y = np.zeros((d, ba.shape[1], 2))
            for j in range(n):
                idx, vals = col_entries[j]
                if idx.size == 0: continue
                M = np.zeros((d, d))
                a = ii_all[idx]; b = jj_all[idx]; v = vals.astype(float)
                diag = a == b
                M[a[diag], b[diag]] += v[diag]
                od = ~diag
                if np.any(od):
                    vo = v[od] / SQ2
                    M[a[od], b[od]] += vo; M[b[od], a[od]] += vo
                Y += (M @ ba)[:, :, None] * X[j][None, None, :]
            entry["verify_random_null_residual"] = float(np.max(np.abs(Y)))
        print(f"{lab:16s} d {d:3d} (real) kfull {kf_real:2d} kaug {ka_real:2d} ({time.time()-t0:.1f}s)", flush=True)
    res["blocks"][lab] = entry

# totals (realified)
tot_d = sum(dims)
tot_kf = sum(v["kernel_full_real"] for v in res["blocks"].values())
tot_ka = sum(v["kernel_aug_real"] for v in res["blocks"].values())
rows_before = sum(v["svec_rows_before"] for v in res["blocks"].values())
rows_af = sum(v["svec_rows_after_full"] for v in res["blocks"].values())
rows_aa = sum(v["svec_rows_after_aug"] for v in res["blocks"].values())
res["totals"] = {"real_block_dims_before": tot_d, "kernel_full_real_dims": tot_kf, "kernel_aug_real_dims": tot_ka,
                 "real_block_dims_after_full": tot_d - tot_kf, "real_block_dims_after_aug": tot_d - tot_ka,
                 "svec_rows_before": rows_before, "svec_rows_after_full": rows_af, "svec_rows_after_aug": rows_aa,
                 "svec_rows_saved_full": rows_before - rows_af, "svec_rows_saved_aug": rows_before - rows_aa,
                 "blocks_with_nonzero_kernel_full": sum(1 for v in res["blocks"].values() if v["kernel_full_real"] > 0),
                 "blocks_with_nonzero_kernel_aug": sum(1 for v in res["blocks"].values() if v["kernel_aug_real"] > 0)}
np.savez_compressed(OUT / "common_kernel_vq.npz", **{k: v for k, v in bases.items() if v.size})
with open(OUT / "common_kernel_vq.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res["totals"], indent=1), flush=True)
