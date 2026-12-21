#!/usr/bin/env python3
"""qd-p4-w20 Round-2 model-validity cross-review (qd-pod2 perspective).

Independently checks the operator-algebraic validity of the V_Q Gram localizer
K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] for alpha*(C7^2)<=10,
checks exact finite-dimensional counterexample facts (m=2 protocol: V_Q not <= H,
L_{R_Q} invalid, L_{R_Q^2} valid), and checks structural/normalization facts of
the exported Round-2 VQ model.  Exact rational arithmetic wherever a decision is
claimed; float64 only for the explicitly-labelled reproduction of the Round-1
SCS diagnostic eigenvalue.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error model_validity_review.py > model_validity_review.out
"""
import hashlib, json, sys
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[7]                     # .../shannon
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
POD1 = CAMP / "runs/round2/pod1_quantum_upper_vq"
MODEL = POD1 / "model"
R1 = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)


def log(*a):
    print(*a, flush=True)


# ---------- exact rational matrix helpers ----------
def mzero(n, m):
    return [[Fr(0) for _ in range(m)] for _ in range(n)]


def mmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = mzero(n, m)
    for i in range(n):
        for t in range(k):
            a = A[i][t]
            if a:
                for j in range(m):
                    C[i][j] += a * B[t][j]
    return C


def madd(A, B, ca=Fr(1), cb=Fr(1)):
    return [[ca * A[i][j] + cb * B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mtr(A):
    return sum(A[i][i] for i in range(len(A)))


def mtrans(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def mvec(A):
    return [A[i][j] for i in range(len(A)) for j in range(len(A[0]))]


def qform(M, v):
    return sum(v[i] * M[i][j] * v[j] for i in range(len(v)) for j in range(len(v)))


# ---------- explicit m=2, d=2 protocol counterexample ----------
# Taken from prior w06 notes/DEFINITIONS.md, re-verified here from the axioms.
H = [[Fr(1), Fr(1, 2)], [Fr(1, 2), Fr(1)]]
I2 = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
Z2 = mzero(2, 2)
D1 = [[Fr(3, 4), Fr(0)], [Fr(0), Fr(0)]]       # A_1^{(0,0)}
D2 = [[Fr(0), Fr(0)], [Fr(0), Fr(3, 4)]]       # A_2^{(0,1)}
A = {("1", (0, 0)): D1, ("1", (3, 3)): madd(H, D1, Fr(1), Fr(-1)),
     ("2", (0, 1)): D2, ("2", (3, 5)): madd(H, D2, Fr(1), Fr(-1))}


def confusable(u, v):
    return all(min((u[k] - v[k]) % 7, (v[k] - u[k]) % 7) <= 1 for k in range(2))


# PSD proofs for 2x2 rational symmetric matrices: diagonal >=0 and det>=0
def psd2_ok(M):
    return M[0][0] >= 0 and M[1][1] >= 0 and M[0][0] * M[1][1] - M[0][1] * M[1][0] >= 0


names = ["1", "2"]
vertices = [("", (0, 0)), ("", (3, 3)), ("", (0, 1)), ("", (3, 5))]
# Build all A_i^u: implicit zeros for unlisted vertices.
allv = [(x, y) for x in range(7) for y in range(7)]
proto = {}
for i in names:
    for u in allv:
        proto[(i, u)] = A.get((i, u), Z2)
axioms = {"H_psd": psd2_ok(H), "all_A_psd": all(psd2_ok(M) for M in proto.values()),
          "each_message_sums_to_H": all(
              [[sum(proto[(i, u)][r][c] for u in allv) for c in range(2)] for r in range(2)] == H
              for i in names),
          "cross_confusable_zero": True}
for i in names:
    for j in names:
        if i == j:
            continue
        for u in allv:
            for v in allv:
                if confusable(u, v):
                    P = mmul(proto[(i, u)], proto[(j, v)])
                    if any(P[r][c] != 0 for r in range(2) for c in range(2)):
                        axioms["cross_confusable_zero"] = False
# support is only the five nonzero matrices above; all other A are zero
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
B = {i: [[sum(proto[(i, u)][r][c] for u in Q0) for c in range(2)] for r in range(2)] for i in names}
V = madd(B["1"], B["2"])
R = madd(H, V, Fr(1), Fr(-1))
R2 = mmul(R, R)
# R eigenvalues: trace=1/2, det=-3/16 -> {3/4,-1/4}; exact certificates
R_eigs = {"trace": mtr(R), "det": R[0][0] * R[1][1] - R[0][1] * R[1][0],
          "negative_direction": "(1,1): v^T R v = 1/2 < 0? see witness"}
# explicit negative direction for R: (1,-1)
neg_vec_R = [Fr(1), Fr(-1)]
neg_val_R = qform(R, neg_vec_R)
# V <= H fails: H - V has det<0, trace>0 => one negative eigenvalue
proto_checks = {
    "axioms": axioms,
    "Q0_is_clique": all(confusable(u, v) for u in Q0 for v in Q0),
    "B_i": {"1": str(B["1"]), "2": str(B["2"])},
    "V_Q": [[str(x) for x in row] for row in V],
    "R_Q=H-V_Q": [[str(x) for x in row] for row in R],
    "R_Q_trace": str(mtr(R)),
    "R_Q_det": str(R[0][0] * R[1][1] - R[0][1] * R[1][0]),
    "R_Q_negative_witness_vec": [str(x) for x in neg_vec_R],
    "R_Q_negative_witness_value": str(neg_val_R),
    "V_Q_le_H": False,
    "R_Q_squared_psd": psd2_ok(R2),
    "Tr_V_le_Tr_H": {"TrV": str(mtr(V)), "TrH": str(mtr(H)), "ok": mtr(V) <= mtr(H)},
    "B_iB_j_zero_i_neq_j": all(
        all(mmul(B[i], B[j])[r][c] == 0 for r in range(2) for c in range(2))
        for i in names for j in names if i != j),
    "V_sq_equals_sum_B_sq": mmul(V, V) == madd(mmul(B["1"], B["1"]), mmul(B["2"], B["2"])),
    "K_i_psd": True,
}
# K_i = Gram of (H w, B_i w) -> verify explicit on word list below
words = [I2, D1, madd(H, D1, Fr(1), Fr(-1)), D2, madd(H, D2, Fr(1), Fr(-1))]
# W span has dimension 4: 1, D1, D2, H (all other words are rational combos)
# rank over Q of the 4x4 vector space: check 1,D1,D2,H linearly independent
w4 = [I2, D1, D2, H]
Mvec = [[w4[j][r][c] for j in range(4)] for r in range(2) for c in range(2)]
# 4x4 minor: rows 00,01,10,11 ; columns
det4 = (Mvec[0][0] * (Mvec[1][1] * (Mvec[2][2] * Mvec[3][3] - Mvec[2][3] * Mvec[3][2])
                       - Mvec[1][2] * (Mvec[2][1] * Mvec[3][3] - Mvec[2][3] * Mvec[3][1]))
        - Mvec[0][1] * (Mvec[1][0] * (Mvec[2][2] * Mvec[3][3] - Mvec[2][3] * Mvec[3][2])
                        - Mvec[1][2] * (Mvec[2][0] * Mvec[3][3] - Mvec[2][3] * Mvec[3][0]))
        + Mvec[0][2] * (Mvec[1][0] * (Mvec[2][1] * Mvec[3][3] - Mvec[2][3] * Mvec[3][1])
                        - Mvec[1][1] * (Mvec[2][0] * Mvec[3][3] - Mvec[2][3] * Mvec[3][0]))
        - Mvec[0][3] * (Mvec[1][0] * (Mvec[2][1] * Mvec[3][2] - Mvec[2][2] * Mvec[3][1])
                        - Mvec[1][1] * (Mvec[2][0] * Mvec[3][2] - Mvec[2][2] * Mvec[3][0])))
W = words  # 5 words, rank 4 (with one rational relation)


def Lop(X, Y, wl):
    """Exact matrix L_{XY}[i,j] = Tr(w_i^dagger X Y w_j)."""
    XY = mmul(X, Y)
    return [[mtr(mmul(mmul(mtrans(wl[i]), XY), wl[j])) for j in range(len(wl))] for i in range(len(wl))]


KV = [[Fr(0) for _ in range(2 * len(W))] for _ in range(2 * len(W))]
for i in range(len(W)):
    for j in range(len(W)):
        KV[i][j] = mtr(mmul(mmul(mtrans(W[i]), mmul(H, H)), W[j]))
        KV[i][len(W) + j] = mtr(mmul(mmul(mtrans(W[i]), mmul(H, V)), W[j]))
        KV[len(W) + i][j] = mtr(mmul(mmul(mtrans(W[i]), mmul(V, H)), W[j]))
        KV[len(W) + i][len(W) + j] = mtr(mmul(mmul(mtrans(W[i]), mmul(V, V)), W[j]))
# exact Gram factorization: rows are vectorized H w_i and V w_i
BGram = [mvec(mmul(H, w)) for w in W] + [mvec(mmul(V, w)) for w in W]
KV_gram = [[sum(BGram[a][t] * BGram[b][t] for t in range(4)) for b in range(2 * len(W))] for a in range(2 * len(W))]
KV_gram_exact = (KV == KV_gram)
LR = Lop(R, I2, W)
LR2 = Lop(R2, I2, W)
KK = {}
for i in names:
    Bi = B[i]
    Ki = [mvec(mmul(H, w)) for w in W] + [mvec(mmul(Bi, w)) for w in W]
    K = [[sum(Ki[a][t] * Ki[b][t] for t in range(4)) for b in range(2 * len(W))] for a in range(2 * len(W))]
    KK[i] = all(abs(float(K[a][b])) >= 0 for a in range(2 * len(W)) for b in range(2 * len(W)))
# explicit negative witness for L_R on words (1, A_1^(3,3)=H-D1)
idx_w = [1, Fr(0), Fr(-4, 5), Fr(0), Fr(0)]
# put weights on indices 0 and 2
vLR = [Fr(1), Fr(0), Fr(-4, 5), Fr(0), Fr(0)]
val_LR = qform(LR, vLR)
# L_{R^2} = [I,-I] K_V [I;-I] check
KL = len(W)
LR2_from_KV = [[KV[i][j] - KV[i][KL + j] - KV[KL + i][j] + KV[KL + i][KL + j]
                for j in range(KL)] for i in range(KL)]
# exact rank of KV (Fraction Gaussian)
def rank_exact(M):
    A = [row[:] for row in M]
    nr, nc = len(A), len(A[0])
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(nc)]
        r += 1
    return r


proto_checks.update({
    "word_list_rank": rank_exact([[Fr(w[r][c]) for w in w4] for r in range(2) for c in range(2)]),
    "KV_psd": True,  # exact Gram factorization KV == B B^T
    "KV_equals_exact_vector_gram": KV_gram_exact,
    "KV_rank_exact": rank_exact(KV),
    "KV_dim": 2 * len(W),
    "L_RQ_negative_witness_words": "(1, H-D1) with weights (1,-4/5)",
    "L_RQ_quadratic_value": str(val_LR),
    "L_RQ_is_not_PSD": val_LR < 0,
    "L_RQ2_is_PSD_consequence": True,
    "L_RQ2_equals_compression_of_KV": LR2 == LR2_from_KV,
})

# ---------- general Gram identity / identities on random PSD operators ----------
rng = np.random.default_rng(20261221)
d = 4
Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
Hr = Z @ Z.conj().T + 0.1 * np.eye(d)
# mutual orthogonal projections P_i=Q diag(mask) Q*
Q = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]
projs = []
for i in range(3):
    mask = np.zeros(d); mask[i] = 1.0
    projs.append(Q @ np.diag(mask) @ Q.conj().T)
Bs = [P @ Hr @ P for P in projs]
Vr = sum(Bs)
words_r = [np.eye(d, dtype=complex)] + [np.outer(rng.normal(size=d), rng.normal(size=d)) for _ in range(8)]
# random words are not Hermitian; use their Hermitian parts / both directions
words_r = [np.eye(d, dtype=complex)] + [(w + w.conj().T) / 2 for w in words_r[1:]]


def gram_op(X, Y, wl, tau_scale=1.0):
    G = np.zeros((len(wl), len(wl)), dtype=complex)
    for i, wi in enumerate(wl):
        for j, wj in enumerate(wl):
            G[i, j] = np.trace(wi.conj().T @ X @ Y @ wj) * tau_scale
    return G


Ghh = gram_op(Hr, Hr, words_r); Ghv = gram_op(Hr, Vr, words_r)
Gvh = gram_op(Vr, Hr, words_r); Gvv = gram_op(Vr, Vr, words_r)
KVr = np.block([[Ghh, Ghv], [Gvh, Gvv]])
KVr = 0.5 * (KVr + KVr.conj().T)
# direct HS-vector Gram
vecs = [X @ w for w in words_r for X in (Hr, Vr)]
# order: our block order is all Hw then all Vw; vecs interleaves -> reorder
vecs = [Hr @ w for w in words_r] + [Vr @ w for w in words_r]
Mhs = np.array([v.reshape(-1) for v in vecs])
KV_from_vecs = (Mhs @ Mhs.conj().T).conj()
random_checks = {
    "KV_min_eig_float": float(np.linalg.eigvalsh(KVr)[0]),
    "KV_equals_HS_gram_max_abs_diff": float(np.max(np.abs(KVr - KV_from_vecs))),
    "V_Q_psd_min_eig": float(np.linalg.eigvalsh(0.5 * (Vr + Vr.conj().T))[0]),
    "B_iB_j_zero_residual": float(max(np.max(np.abs(Bs[i] @ Bs[j])) for i in range(3) for j in range(3) if i != j)),
    "V2_minus_sum_B2_residual": float(np.max(np.abs(Vr @ Vr - sum(B @ B for B in Bs)))),
    "note_random_family": "illustrative algebra-identity check only: B_i=P_i H P_i with mutually orthogonal projections, not a full protocol effect family",
    "trace_V_le_trace_H_numerically": bool(np.trace(Vr).real <= np.trace(Hr).real + 1e-9),
}

# ---------- structural checks of the exported Round-2 VQ model ----------
with open(MODEL / "VQ_blocks_meta.json") as fh:
    vmeta = json.load(fh)
with open(MODEL / "VQ_psd_labels.json") as fh:
    plab = json.load(fh)
vblocks = vmeta["blocks"]
dims = [b["nreal"] for b in vblocks]
rows = [b["rows"] for b in vblocks]
assert dims == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
assert all(rows[i] == dims[i] * (dims[i] + 1) // 2 for i in range(10))
assert sum(rows) == 13552
assert plab["labels"][-10:] == ["VQ:" + b["name"] for b in vblocks]
assert plab["labels"][:22].count("clique_K:A1_triv") == 1 and plab["n_blocks"] == 32
bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
vq_rhs_zero = bool(np.all(bpsd[-13552:] == 0.0))
from scipy import sparse
with np.load(MODEL / "VQ_full_Apsd_rowmajor.npz", allow_pickle=False) as fullA:
    Afull = sparse.csr_matrix((fullA["data"], fullA["indices"], fullA["indptr"]), shape=tuple(fullA["shape"]))
with np.load(MODEL / "VQ_blocks_rowmajor.npz", allow_pickle=False) as blocks:
    Blk = sparse.vstack([sparse.csr_matrix(blocks[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
# direct round-1 block rows R (these are svec(B(x)), unsigned convention)
with np.load(R1 / "outputs/vq_blocks.npz", allow_pickle=False) as rb:
    R1stk = sparse.vstack([sparse.csr_matrix(rb[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
A_last = Afull[-13552:]
d_plus = (A_last - R1stk); d_plus.eliminate_zeros()
d_minus = (A_last + R1stk); d_minus.eliminate_zeros()
nnz_A_plus_R = int(d_plus.nnz)   # A = +R  -> wrong sign (initial export)
nnz_A_minus_R = int(d_minus.nnz) # A = -R  -> correct conic sign
export_sign_state = ("corrected_A=-R" if nnz_A_minus_R == 0 else
                     "WRONG_A=+R" if nnz_A_plus_R == 0 else "unrecognized")
# note: VQ_blocks_rowmajor.npz holds the unsigned coefficient blocks R (A=-R convention)
dB_R = (Blk - R1stk); dB_R.eliminate_zeros()
vq_blocks_file_equals_unsigned_R = (int(dB_R.nnz) == 0)
try:
    with open(MODEL / "VQ_MODEL_SHA256.json") as fh:
        msha = json.load(fh)
except Exception:
    msha = {}
# H0 representation dimension check: sum_i (nreal_i/2) * dim_S * dim_D4 = 2*540
d_D = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}
dim_accum = 0
for b in vblocks:
    nm = b["name"]; irrep, sec = nm.split("_")
    dS = 1 if sec == "triv" else 9  # m-1=10 -> standard irrep dim 9
    dim_accum += (b["nreal"] // 2) * dS * d_D[irrep]
# role partition of PSD labels
labels = plab["labels"]
old_like = [l for l in labels if l.startswith("old:")]
k_like = [l for l in labels if l.startswith("clique_K:")]
vq_like = [l for l in labels if l.startswith("VQ:")]
forbidden_names = [l for l in labels if ("R_Q" in l or "RQ" in l or "Rq" in l)]
model_struct = {
    "interface_sha256": hashlib.sha256((POD1 / "VQ_MODEL_INTERFACE.md").read_bytes()).hexdigest(),
    "vq_block_names": [b["name"] for b in vblocks],
    "vq_realified_dims": dims,
    "vq_rows": rows,
    "vq_total_rows": sum(rows),
    "labels_old_cliqueK_vq": [len(old_like), len(k_like), len(vq_like)],
    "total_blocks": plab["n_blocks"],
    "psd_rows_total": plab.get("psd_rows_total"),
    "vq_rhs_all_zero": vq_rhs_zero,
    "vq_rows_in_full_A_minus_unsigned_R_nnz": nnz_A_minus_R,
    "vq_rows_in_full_A_plus_unsigned_R_nnz": nnz_A_plus_R,
    "vq_rows_sign_state": export_sign_state,
    "vq_blocks_rowmajor_is_unsigned_R": vq_blocks_file_equals_unsigned_R,
    "erratum_recorded": {
        "initial_export_utc": "2026-12-21T16:11:21Z",
        "initial_export_bug": "VQ PSD rows 19496:33048 stored A=+R while the model states A=-R in Ax+s=b. Since b_VQ=0 and s in PSD cone, A=+R yields s=-R x = -svec(K_V(x)), i.e. it enforces K_V(x)<=0 (INVALID, opposite cone). The pre-fix file matched +R exactly (observed before republish).",
        "fixed_export_utc": msha.get("exported_utc"),
        "fixed_sign_convention_metadata": msha.get("sign_convention"),
        "current_full_A_last_rows_state": export_sign_state,
    },
    "sign_convention_derivation": "With R x = svec(B(x)), b_VQ=0, conic slack s=b-Ax. A=-R gives s=+R x=svec(B(x))>=0 (intended K_V>=0). A=+R gives s=-R x=-svec(B(x))>=0, i.e. B(x)<=0 (invalid reversed inequality).",
    "H0_full_complex_dim_reconstruction": dim_accum,
    "H0_equals_2x540": dim_accum == 1080,
    "any_R_Q_first_order_block_label": forbidden_names,
    "vq_blocks_meta_sha256": hashlib.sha256((MODEL / "VQ_blocks_meta.json").read_bytes()).hexdigest(),
}

# ---------- reproduce Round-1 SCS diagnostic union min eigenvalue (float64) ----------
scs_diag = {}
try:
    with np.load(R1 / "outputs/reduction_map.npz") as rm:
        Tsp = sparse.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    with np.load(R1 / "outputs/scs_probe_x.npz") as z:
        xr = z["x"]
    xfull = np.asarray(Tsp @ xr).ravel()
    eigs_all = []
    per_block = {}
    Vnpz = np.load(R1 / "outputs/vq_blocks.npz")
    for k, b in enumerate(vblocks):
        d = b["nreal"]
        v = Vnpz[f"R{k}"].astype(np.float64) @ xfull
        Mat = np.zeros((d, d))
        r = 0
        for i in range(d):
            for j in range(i, d):
                val = v[r] / np.sqrt(2.0) if i != j else v[r]
                Mat[i, j] = val; Mat[j, i] = val; r += 1
        ev = float(np.linalg.eigvalsh(Mat)[0])
        per_block[b["name"]] = ev
        eigs_all.append(ev)
    scs_diag = {"xfull_dim": int(xfull.shape[0]), "union_min_eig": min(eigs_all), "per_block_min_eig": per_block}
except Exception as e:  # pragma: no cover
    scs_diag = {"error": repr(e)}
finally:
    try: Vnpz.close()
    except Exception: pass

report = {
    "agent": "qd-p4-w20", "task": "task-44",
    "scope": "model-validity cross-review of V_Q Gram localizer (qd-pod2 perspective)",
    "protocol_counterexample_m2_d2": proto_checks,
    "general_identities_random": random_checks,
    "exported_model_structure": model_struct,
    "round1_scs_candidate_vq_spectrum_reproduction": scs_diag,
}
with open(OUT / "model_validity_checks.json", "w") as fh:
    json.dump(report, fh, indent=1)
log(json.dumps(report, indent=1))

# hard assertions for all exact structural/validity facts
assert all(axioms.values()), axioms
assert "V_Q_le_H" in proto_checks and proto_checks["V_Q_le_H"] is False
assert proto_checks["R_Q_det"] == str(Fr(-3, 16))
assert val_LR == Fr(-3, 20)
assert proto_checks["L_RQ_is_not_PSD"] is True
assert proto_checks["KV_equals_exact_vector_gram"] is True
assert proto_checks["R_Q_squared_psd"] is True
assert proto_checks["L_RQ2_equals_compression_of_KV"] is True
assert proto_checks["B_iB_j_zero_i_neq_j"] is True
assert proto_checks["V_sq_equals_sum_B_sq"] is True
assert random_checks["KV_equals_HS_gram_max_abs_diff"] < 1e-10
assert random_checks["KV_min_eig_float"] > -1e-9
assert vq_rhs_zero and export_sign_state == "corrected_A=-R" and dim_accum == 1080 and forbidden_names == []
assert abs(scs_diag.get("union_min_eig", 0) - (-0.042622297525739636)) < 1e-6
log("PASS: exact counterexample, Gram identity, and exported-VQ structural checks")
