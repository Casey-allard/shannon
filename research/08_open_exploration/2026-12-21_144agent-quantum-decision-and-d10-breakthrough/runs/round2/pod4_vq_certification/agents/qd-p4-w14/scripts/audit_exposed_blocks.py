#!/usr/bin/env python3
"""
qd-p4-w14 Round 2: exact rational PSD/Cholesky verification of exposed blocks
in the V_Q-strengthened degree-4 clique-localizer model.

What it does
------------
1. Verifies the on-disk SHA-256 hashes of Pod1's V_Q model export against
   model/VQ_MODEL_SHA256.json.
2. Verifies the block layout: 32 PSD blocks = 22 prior (12 old + 10 clique_K)
   + 10 VQ blocks; dims [42,...,96,48]; 33048 row-major svec rows
   (19496 old + 13552 VQ); A = -R convention; column-major permutation is a
   blockwise bijection; VQ rows of the full export equal -R of VQ_blocks_rowmajor.
3. Exact-arithmetic structure audit: Pod1's exported coefficient arrays are
   float32/float64 (VQ_blocks_* from float32 R; interface sec.6 states the
   coefficients are algebraic: sqrt2 and sqrt(10) from the D4/S_m-adapted
   basis).  We check whether any exact rational export (VQ_exact_rational_*)
   exists; if absent, we quantify nearest-rational fit and denormal noise.
4. Exact rational slice check on REAL exposed blocks: for each of the 10 VQ
   blocks we search for a variable column (after un-scaling the svec sqrt2
   convention: off-diagonal matrix entry = svec_row/sqrt2) whose matrix
   entries are all consistent with small rationals at float32 precision; snap
   to exact Fraction, verify the snap residual, and run the Pod5 exact
   Fraction LDL^T PSD test (rational_verifier_ref.exact_ldl_psd) on the
   resulting exact rational matrix.  This is an exact PSD/Cholesky statement
   about the *rational snap* (documented as such); it is NOT a certificate
   about the exact algebraic model until Pod1's exact rational export lands.
5. Writes outputs/audit_exposed_blocks.json.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_exposed_blocks.py
"""
from __future__ import annotations
import hashlib, json, os, sys, time
from fractions import Fraction
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
MODEL = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/model")
POD5_W23 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod5_lean/agents/qd-p5-w23")
sys.path.insert(0, POD5_W23)
from rational_verifier_ref import exact_ldl_psd  # exact Fraction LDL^T PSD test

def jload(path):
    with open(path) as f:
        return json.load(f)

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

result = {"agent": "qd-p4-w14", "script": "audit_exposed_blocks.py",
          "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          "model_dir": MODEL}

# ---------------------------------------------------------------------------
# 1. hash verification
# ---------------------------------------------------------------------------
sha_manifest = jload(os.path.join(MODEL, "VQ_MODEL_SHA256.json"))
hash_report = {"checked": 0, "mismatches": [], "missing": [], "files": {}}
for section in ("files", "extra_files"):
    for name, meta in sha_manifest.get(section, {}).items():
        p = os.path.join(MODEL, name)
        if not os.path.exists(p):
            hash_report["missing"].append(name)
            continue
        actual = sha256_file(p)
        size = os.path.getsize(p)
        ok = (actual == meta["sha256"] and size == meta["bytes"])
        hash_report["checked"] += 1
        hash_report["files"][name] = {"ok": ok, "sha256": actual, "bytes": size}
        if not ok:
            hash_report["mismatches"].append(name)
result["hash_verification"] = hash_report
print("hash check: checked", hash_report["checked"], "mismatches", hash_report["mismatches"],
      "missing", hash_report["missing"], flush=True)

# ---------------------------------------------------------------------------
# 2. block layout / svec convention checks
# ---------------------------------------------------------------------------
labels = jload(os.path.join(MODEL, "VQ_psd_labels.json"))
dims = list(labels["dims"]); names = labels["labels"]
nblocks = labels["n_blocks"]
assert nblocks == 32 and len(dims) == 32
assert dims[:22] == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
assert dims[22:] == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
svec_rows = [d * (d + 1) // 2 for d in dims]
row_starts = np.concatenate([[0], np.cumsum(svec_rows)])
assert row_starts[-1] == 33048
assert sum(svec_rows[:22]) == 19496 and sum(svec_rows[22:]) == 13552

A = sp.load_npz(os.path.join(MODEL, "VQ_full_Apsd_rowmajor.npz")).tocsr()
Ac = sp.load_npz(os.path.join(MODEL, "VQ_full_Apsd_colmajor.npz")).tocsr()
perm = np.load(os.path.join(MODEL, "VQ_svec_col_row_perm.npy"))
b_psd = np.load(os.path.join(MODEL, "VQ_full_bpsd.npy"))
assert A.shape == (33048, 4957) and Ac.shape == (33048, 4957)
assert perm.shape == (33048,) and np.array_equal(np.sort(perm), np.arange(33048))
# colmajor == rowmajor[perm]  (verify on sparse rows via dense comparison in chunks)
col_eq = True
for lo in range(0, 33048, 2048):
    hi = min(33048, lo + 2048)
    block = (Ac[lo:hi].toarray() == A[perm[lo:hi]].toarray())
    if not block.all():
        col_eq = False; break
# VQ rows of A equal -R of VQ_blocks_rowmajor (float equality)
Rz = np.load(os.path.join(MODEL, "VQ_blocks_rowmajor.npz"))
vq_meta = jload(os.path.join(MODEL, "VQ_blocks_meta.json"))
Rfull = np.vstack([Rz[f"R{k}"].astype(np.float64) for k in range(10)])
Avq = A[row_starts[22]:].toarray()
Rfull = np.vstack([Rz[f"R{k}"].astype(np.float32).astype(np.float64) for k in range(10)])
vq_rows_eq = bool(np.array_equal(Avq, -Rfull))
vq_rows_plus_eq = bool(np.array_equal(Avq, Rfull))
vq_sign_relation = ("-R (matches interface convention)" if vq_rows_eq
                    else "+R (SIGN CONVENTION VIOLATION: enforces K_V<=0, invalid)" if vq_rows_plus_eq
                    else "neither +R nor -R exactly")
max_abs_Avq_plus_R = float(np.abs(Avq - Rfull).max())
max_abs_Avq_minus_negR = float(np.abs(Avq + Rfull).max())
# VQ dims from meta
vq_dims_meta = [m["nreal"] for m in vq_meta["blocks"]]
assert vq_dims_meta == dims[22:]
# b_psd nonzero(s)
bpsd_nz = np.flatnonzero(b_psd)
result["layout"] = {
    "n_blocks": nblocks, "dims": dims,
    "n_vq_blocks": 10, "vq_dims": dims[22:],
    "svec_rows_total": int(row_starts[-1]),
    "svec_rows_old22": int(row_starts[22]), "svec_rows_vq10": int(row_starts[-1] - row_starts[22]),
    "A_shape": list(A.shape), "A_nnz": int(A.nnz),
    "colmajor_equals_rowmajor_permuted": bool(col_eq),
    "vq_rows_equal_minus_R_float32": vq_rows_eq,
    "vq_rows_equal_plus_R_float32": vq_rows_plus_eq,
    "vq_rows_sign_relation": vq_sign_relation,
    "max_abs_Avq_minus_R": max_abs_Avq_plus_R,
    "max_abs_Avq_plus_R": max_abs_Avq_minus_negR,
    "b_psd_nonzero_indices": bpsd_nz.tolist(),
    "b_psd_nonzero_values": b_psd[bpsd_nz].tolist(),
    "labels_old22": names[:22], "labels_vq10": names[22:],
}
print("layout: col_eq", col_eq, "vq_rows_eq(-R)", vq_rows_eq, "vq_rows_eq(+R)", vq_rows_plus_eq, "sign:", vq_sign_relation, "b_psd nz", bpsd_nz.tolist(), flush=True)

# ---------------------------------------------------------------------------
# 3. exact-export presence + arithmetic structure of exported float coefficients
# ---------------------------------------------------------------------------
exact_files = sorted(f for f in os.listdir(MODEL) if ("exact" in f.lower() or "rational" in f.lower()))
all_round2 = []
for base, _dirs, files in os.walk(os.path.dirname(MODEL)):
    for f in files:
        if "exact" in f.lower() or "rational" in f.lower():
            all_round2.append(os.path.relpath(os.path.join(base, f), os.path.join(ROOT,
                "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq")))
result["sign_convention_finding"] = {
    "expected_by_interface_sec4": "PSD rows store A = -R where R x = svec(B(x))",
    "observed_vq_rows": vq_sign_relation,
    "consequence": "if +R, conic form A x + s = b gives s = b - A x = -svec(K_V(x)) i.e. K_V(x)<=0 (invalid strengthened model); this was independently confirmed by qd-pod4 lead / w12 / w08 during Round 2",
    "status": "ANOMALY (published export)" if vq_rows_plus_eq else "OK",
}
result["exact_rational_export"] = {
    "present_in_model_dir": exact_files,
    "any_exact_rational_files_in_pod1_round2": sorted(all_round2),
    "status": "PRESENT" if exact_files else "ABSENT at audit time (interface sec.6 says pending)",
}

def rat_fit(x, maxden=64, tol=3e-5):
    fr = Fraction(float(x)).limit_denominator(maxden)
    return fr if abs(float(fr) - float(x)) < tol else None

# per-block statistics: fraction of nonzero svec entries whose unscaled matrix entry
# is nearest-rational (den<=64, tol 3e-5); count of denormal/noise entries
# (|v|<1e-25, an artifact of float32 storage of exact zeros); snr.
rowinfo = []
for bi, d in enumerate(dims):
    for i in range(d):
        for j in range(i, d):
            rowinfo.append((bi, i, j))
rowinfo = np.array(rowinfo)
block_stats = []
for bi in range(nblocks):
    rs, re = int(row_starts[bi]), int(row_starts[bi + 1])
    sub = A[rs:re]
    coo = sub.tocoo()
    vals = coo.data.astype(np.float64)
    noise = int(np.sum(np.abs(vals) < 1e-25))
    nz = vals[np.abs(vals) >= 1e-25]
    if nz.size:
        # unscale: off-diagonal matrix entry = svec/sqrt2; diagonal = svec
        rows = coo.row[np.abs(vals) >= 1e-25]
        ii = rowinfo[rs + rows][:, 1]; jj = rowinfo[rs + rows][:, 2]
        w = np.where(ii < jj, nz / np.sqrt(2.0), nz)
        # test rational fit and simple algebraic fits
        nrat = 0
        for x in w[:20000]:
            if rat_fit(x) is not None:
                nrat += 1
        tested = min(len(w), 20000)
        frac_rat = nrat / tested if tested else 0.0
    else:
        frac_rat = 0.0; tested = 0
    block_stats.append({
        "block_index": bi, "label": names[bi], "dim": int(dims[bi]),
        "svec_rows": int(re - rs), "nnz": int(coo.nnz),
        "denormal_noise_nnz_lt_1e-25": noise,
        "nnz_signal_ge_1e-25": int(int(coo.nnz) - noise),
        "fraction_nearest_rational_den64_tol3e-5_sampled": round(float(frac_rat), 4),
        "sampled": int(tested),
    })
result["arithmetic_structure"] = {
    "note": "exports are float32(VQ R)/float64(assembled); exact algebraic factors sqrt2 and sqrt(10) from D4/S_m basis; tiny denormal entries are float32 underflow noise of exact zeros",
    "model_value_dtype": "float64 (from float32 VQ blocks)",
    "per_block": block_stats,
}
print("exact export present:", result["exact_rational_export"]["status"], flush=True)

# ---------------------------------------------------------------------------
# 4. exact rational slice verification on REAL exposed VQ blocks
#    Search each VQ block for a variable column whose unscaled matrix entries
#    are all nearest-rational (den<=64, tol 1e-4), non-trivial norm; snap to
#    Fractions; run Pod5 exact_ldl_psd.
# ---------------------------------------------------------------------------
slice_results = []
for bi in range(22, 32):
    rs, re = int(row_starts[bi]), int(row_starts[bi + 1])
    d = dims[bi]
    sub = A[rs:re].tocoo()
    cols = {}
    for r, c, v in zip(sub.row, sub.col, sub.data):
        cols.setdefault(int(c), []).append((int(r), float(v)))
    chosen = None
    for prefer in (402, 403, 404, 412, 413):  # X-region variables first
        if prefer in cols:
            cand = prefer
            m = np.zeros((d, d)); ok = True; maxerr = 0.0
            for r, v in cols[cand]:
                _, i, j = rowinfo[rs + r]
                w = v / np.sqrt(2.0) if i < j else v
                fr = rat_fit(w, maxden=64, tol=1e-4)
                if fr is None:
                    ok = False; break
                maxerr = max(maxerr, abs(float(fr) - w))
                m[i, j] = float(fr); m[j, i] = float(fr)
            if ok and np.linalg.norm(m) > 1e-8:
                chosen = (cand, m, maxerr); break
    if chosen is None:
        # fall back: scan for first non-trivial all-rational column
        for cand, lst in cols.items():
            m = np.zeros((d, d)); ok = True; maxerr = 0.0
            for r, v in lst:
                _, i, j = rowinfo[rs + r]
                w = v / np.sqrt(2.0) if i < j else v
                if abs(w) < 1e-25: continue
                fr = rat_fit(w, maxden=64, tol=1e-4)
                if fr is None: ok = False; break
                maxerr = max(maxerr, abs(float(fr) - w))
                m[i, j] = float(fr); m[j, i] = float(fr)
            if ok and np.linalg.norm(m) > 1e-8:
                chosen = (cand, m, maxerr); break
    if chosen is None:
        slice_results.append({"block_index": bi, "label": names[bi], "dim": d,
                              "status": "no all-rational non-trivial column found"})
        continue
    cand, m, maxerr = chosen
    # exact Fraction matrix from snapped values
    M = [[Fraction(0) for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(d):
            if abs(m[i, j]) > 1e-12:
                fr = Fraction(float(m[i, j])).limit_denominator(64)
                M[i][j] = fr
    t0 = time.time()
    ev = exact_ldl_psd(M)
    dt = time.time() - t0
    # K-side coefficient = -(A column) = R column (since corrected export stores A=-R).
    # For the corrected export this is the actual block-pencil coefficient matrix
    # of K_b(x) multiplying variable x_cand.
    Mk = [[-M[i][j] for j in range(d)] for i in range(d)]
    t1 = time.time()
    evk = exact_ldl_psd(Mk)
    dtk = time.time() - t1
    eigs = np.linalg.eigvalsh(m)
    eigs_k = np.linalg.eigvalsh(-m)
    slice_results.append({
        "block_index": bi, "label": names[bi], "dim": d,
        "chosen_variable_column": int(cand),
        "snap_max_abs_error_vs_float32": float(maxerr),
        "rational_denominator_bound": 64,
        "exact_ldl_psd_of_A_column": bool(ev["psd"]),
        "exact_ldl_positive_definite_of_A_column": bool(ev.get("positive_definite", False)),
        "exact_ldl_reason_of_A_column": ev.get("reason"),
        "exact_pivots_of_A_column": ev.get("pivots"),
        "exact_ldl_psd_of_K_side_minus_A_column": bool(evk["psd"]),
        "exact_ldl_positive_definite_of_K_side": bool(evk.get("positive_definite", False)),
        "exact_ldl_reason_of_K_side": evk.get("reason"),
        "exact_pivots_of_K_side": evk.get("pivots"),
        "float_min_eig_A_column": float(eigs[0]), "float_max_eig_A_column": float(eigs[-1]),
        "float_min_eig_K_side": float(eigs_k[0]), "float_max_eig_K_side": float(eigs_k[-1]),
        "float_rank_K_side_gt_1e-8": int(np.sum(eigs_k > 1e-8)),
        "exact_seconds_A_column": round(dt, 3), "exact_seconds_K_side": round(dtk, 3),
        "caveat": "exact PSD statements apply to the rational snap (max error above vs exported float32/64); authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export (PENDING at audit time)",
    })
    print("slice", names[bi], "col", cand, "A-col exact_psd", ev["psd"],
          "| K-side(-A col) exact_psd", evk["psd"], "snap_err", maxerr,
          "min_eig A-col", float(eigs[0]), "min_eig K-side", float(eigs_k[0]), flush=True)

result["real_block_exact_rational_slices"] = slice_results
with open(os.path.join(OUT, "audit_exposed_blocks.json"), "w") as fh:
    json.dump(result, fh, indent=2)
print("saved", os.path.join(OUT, "audit_exposed_blocks.json"))
