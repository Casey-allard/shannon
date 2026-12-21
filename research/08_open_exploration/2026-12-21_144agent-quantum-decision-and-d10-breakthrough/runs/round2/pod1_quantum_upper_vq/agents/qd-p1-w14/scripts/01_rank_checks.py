#!/usr/bin/env python3
"""Round-2 seat qd-p1-w14: exact/exact-modular rank and consistency checks of the
VQ-strengthened m=11 model; hash verification of model files."""
from __future__ import annotations
import hashlib, json, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
AG = HERE.parent
R2 = AG.parent.parent
MODEL = R2 / "model"
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

with open(MODEL / "VQ_MODEL_SHA256.json") as f:
    hashm = json.load(f)
# expected hashes: collect nested dictionaries
exp = {}
for k, v in hashm.items():
    if isinstance(v, dict):
        for kk, vv in v.items():
            if isinstance(vv, dict) and "sha256" in vv:
                exp[kk] = vv["sha256"]
hash_ok = {}
for name, h in exp.items():
    p = MODEL / name
    if p.exists():
        hash_ok[name] = (sha(p) == h)
print("hash check:", sum(hash_ok.values()), "/", len(hash_ok), "all ok:", all(hash_ok.values()))

def load(name):
    p = MODEL / name
    if p.suffix == ".npz":
        return sp.load_npz(p)
    return np.load(p)

Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
Aeq749 = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
Aeq793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsr()
Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
q = np.load(MODEL / "VQ_full_q.npy"); bpsd = np.load(MODEL / "VQ_full_bpsd.npy"); bineq = np.load(MODEL / "VQ_full_bineq.npy")
T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
with open(MODEL / "VQ_psd_labels.json") as f:
    labels = json.load(f)["labels"]
dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
print("Apsd", Apsd.shape, Apsd.nnz, "Aeq749", Aeq749.shape, Aeq749.nnz, "Aeq793", Aeq793.shape, Aeq793.nnz,
      "Aineq", Aineq.shape, Aineq.nnz, "T", T.shape, T.nnz)
print("q nnz", np.nonzero(q)[0], q[np.nonzero(q)[0]], "bpsd nnz", np.nonzero(bpsd)[0], bpsd[np.nonzero(bpsd)[0]],
      "bineq nnz", np.nonzero(bineq)[0], bineq[np.nonzero(bineq)[0]])
# integrality check of eq / ineq / T data
def intcheck(M, name):
    d = M.data
    err = float(np.max(np.abs(d - np.round(d)))) if d.size else 0.0
    print(name, "dtype", d.dtype, "max|int err|", err, "range", (float(d.min()), float(d.max())) if d.size else None)
    return err
intcheck(Aeq793, "Aeq793"); intcheck(Aeq749, "Aeq749"); intcheck(Aineq, "Aineq"); intcheck(T, "T")

# ---- modular rank over GF(p) for integer matrices ----
def gf_rank(M, p, rows=None):
    M = M.tocsr()
    idx = range(M.shape[0]) if rows is None else rows
    basis = {}
    rk = 0
    pivrows = []
    for i in idx:
        s, e = M.indptr[i], M.indptr[i + 1]
        row = {}
        for c, v in zip(M.indices[s:e].tolist(), M.data[s:e].tolist()):
            vv = int(round(float(v))) % p
            if vv:
                row[int(c)] = vv
        while row:
            c = min(row); a = row[c]
            if c in basis:
                br = basis[c]
                for cc, vv in br.items():
                    nv = (row.get(cc, 0) - a * vv) % p
                    if nv: row[cc] = nv
                    elif cc in row: del row[cc]
            else:
                inv = pow(a, p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in row.items()}
                rk += 1; pivrows.append(i); break
    return rk, pivrows

res = {"hashes_ok": hash_ok, "all_hashes_ok": bool(all(hash_ok.values())), "shapes": {
    "Apsd": list(Apsd.shape), "Apsd_nnz": int(Apsd.nnz), "Aeq749": list(Aeq749.shape), "Aeq749_nnz": int(Aeq749.nnz),
    "Aeq793": list(Aeq793.shape), "Aeq793_nnz": int(Aeq793.nnz), "Aineq44": list(Aineq.shape), "Aineq_nnz": int(Aineq.nnz),
    "T": list(T.shape), "T_nnz": int(T.nnz), "q_nnz": int(np.count_nonzero(q)), "bpsd_nnz_rows": [int(x) for x in np.nonzero(bpsd)[0]],
    "bineq_nz": [[int(i), float(bineq[i])] for i in np.nonzero(bineq)[0]]}}
ranks = {}
for p in (1000003, 998244353):
    r749, piv749 = gf_rank(Aeq749, p)
    r793, piv793 = gf_rank(Aeq793, p)
    rineq, pivineq = gf_rank(Aineq, p)
    comb = sp.vstack([Aeq749, Aineq], format="csr")
    rcomb, _ = gf_rank(comb, p)
    r793ineq, _ = gf_rank(sp.vstack([Aeq793, Aineq], format="csr"), p)
    ranks[str(p)] = {"rank_Aeq749": r749, "rank_Aeq793": r793, "pivot_rows_749_kept": int(sum(1 for i in piv749 if i in set(piv749))),
                     "rank_Aineq44": rineq, "rank_combined_749_ineq": rcomb, "rank_combined_793_ineq": r793ineq,
                     "n_eq_pivots": len(piv749)}
    print(p, ranks[str(p)], flush=True)
res["ranks_mod_p"] = ranks
# ---- direct nullspace / T checks ----
eqT = Aeq793 @ T
eqT749 = Aeq749 @ T
res["max_abs_Aeq793_T"] = float(np.max(np.abs(eqT.data))) if eqT.nnz else 0.0
res["max_abs_Aeq749_T"] = float(np.max(np.abs(eqT749.data))) if eqT749.nnz else 0.0
# rank of T: check nnz per column and independence via column identity? check rank mod p
rT, _ = gf_rank(T.T.tocsr(), 1000003)
res["rank_T_mod_p"] = rT
# verify reduced model files equal full @ T
Ared = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
Ared_cm = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
qred = np.load(MODEL / "VQ_red4208_q.npy")
prod = (Apsd @ T).tocsr()
d1 = (prod - Ared); d1.eliminate_zeros()
res["max_abs_ApsdT_minus_Ared_rowmajor"] = float(np.max(np.abs(d1.data))) if d1.nnz else 0.0
res["prod_nnz"] = int(prod.nnz); res["Ared_nnz"] = int(Ared.nnz)
res["max_abs_Ttq_minus_qred"] = float(np.max(np.abs(np.asarray(T.T @ q).ravel() - qred)))
# check colmajor / perm consistency: colmajor row k = rowmajor row perm[k] for reduced? interface: perm on full rows
perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
# verify perm is a permutation
res["perm_is_permutation"] = bool(len(set(perm.tolist())) == len(perm) and int(perm.min()) == 0 and int(perm.max()) == len(perm) - 1)
# check A_ineq row 1 is 49 e_0
row1 = Aineq.getrow(1)
res["ineq_row1"] = {"nnz": int(row1.nnz), "cols": [int(x) for x in row1.indices[:10]], "vals": [float(x) for x in row1.data[:10]]}
# inequality labels are not in model dir? use interface text labels list
ineq_labels = ['p>=0','Np<=1','S<=p','a0<=S','a0<=S','b0<=S','a0>=0','b0>=0','a1<=S','b1<=S','a1>=0','b1>=0','a2<=S','b2<=S','a2>=0','b2>=0','a3<=S','b3<=S','a3>=0','b3>=0','a4<=S','b4<=S','a4>=0','b4>=0','a5<=S','b5<=S','a5>=0','b5>=0','a6<=S','b6<=S','a6>=0','b6>=0','a7<=S','b7<=S','a7>=0','b7>=0','a8<=S','b8<=S','a8>=0','b8>=0','a9<=S','b9<=S','a9>=0','b9>=0']
res["ineq_row1_label"] = ineq_labels[1]
with open(OUT / "rank_checks.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ("hashes_ok",)}, indent=1))
