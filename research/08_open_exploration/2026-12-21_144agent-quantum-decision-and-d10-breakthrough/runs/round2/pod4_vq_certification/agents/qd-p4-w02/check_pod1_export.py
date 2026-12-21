#!/usr/bin/env python3
"""Compare independent VQ reconstruction with Pod1 Round-2 corrected export."""
import hashlib, json, pathlib
import numpy as np
import scipy.sparse as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE
while not (ROOT / "research").exists():
    ROOT = ROOT.parent
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
P1 = CAMP / "runs/round2/pod1_quantum_upper_vq"
MODEL = P1 / "model"
P1_R1 = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

out = {}
manifest_path = MODEL / "VQ_MODEL_SHA256.json"
man = json.loads(manifest_path.read_text())
out["manifest_sha256"] = sha(manifest_path)
out["manifest_sha_matches_ab7f1a54"] = out["manifest_sha256"].startswith("ab7f1a54")
# verify every hash listed in the manifest
bad_hashes = []
nchecked = 0
for section in ("files", "extra_files"):
    for fn, info in man.get(section, {}).items():
        p = MODEL / fn
        if not p.exists():
            bad_hashes.append([fn, "missing"])
            continue
        h = sha(p)
        nchecked += 1
        if h != info["sha256"]:
            bad_hashes.append([fn, h, info["sha256"]])
out["manifest_hash_check"] = {"files_checked": nchecked, "mismatches": bad_hashes,
                              "all_match": len(bad_hashes) == 0}
out["sign_convention_manifest"] = man.get("sign_convention")

# our reconstructed block arrays vs Pod1 block export
A = np.load(HERE / "VQ_blocks_reconstructed.npz")
B = np.load(MODEL / "VQ_blocks_rowmajor.npz")
cmp = []
for k in range(10):
    a = A[f"R{k}"].astype(np.float64)
    b = B[f"R{k}"].astype(np.float64)
    d = np.abs(a - b)
    big = np.abs(b) > 1e-6
    cmp.append({"k": k, "shape": list(a.shape), "max_abs_diff": float(d.max()),
                "max_abs_diff_on_entries_abs_gt_1e-6": float(d[big].max()) if big.any() else 0.0,
                "num_diff_gt_1e-6": int((d > 1e-6).sum()),
                "fraction_bitwise_equal": float(np.mean(a == b))})
out["vs_pod1_blocks"] = cmp
out["vs_pod1_blocks_maxdiff"] = float(max(c["max_abs_diff"] for c in cmp))

# corrected sign check: last 13552 rows of VQ_full_Apsd_rowmajor = -Rstack
Z = np.load(MODEL / "VQ_full_Apsd_rowmajor.npz")
Arow = sp.csr_matrix((Z["data"], Z["indices"], Z["indptr"]), shape=tuple(Z["shape"]))
dims = json.loads((MODEL / "VQ_psd_labels.json").read_text())
out["psd_dims_last10"] = list(dims["dims"][-10:])
out["psd_labels_last10"] = dims["labels"][-10:]
rows_counts = [d * (d + 1) // 2 for d in dims["dims"]]
out["vq_rows_sum"] = int(sum(rows_counts[-10:]))
out["all_rows_sum"] = int(sum(rows_counts))
assert Arow.shape == (33048, 4957)
off = int(sum(rows_counts[:-10]))
assert off == 19496
sign_rows = []
Rstack = np.vstack([A[f"R{k}"].astype(np.float64) for k in range(10)])
assert Rstack.shape == (13552, 4957)
rowi = off
for k in range(10):
    r = rows_counts[-10 + k]
    S = Arow[rowi:rowi + r].toarray()
    Rk = Rstack[:r] if k == 0 else None
    start = sum(rows_counts[-10:-10 + k])
    Rk = Rstack[start:start + r]
    dneg = float(np.max(np.abs(S - (-Rk))))
    dpos = float(np.max(np.abs(S - Rk)))
    sign_rows.append({"block": k, "rows": r, "maxdiff_A_minus_minusR": dneg,
                      "maxdiff_A_minus_plusR": dpos})
    rowi += r
out["sign_check_full_apsd_rowmajor_tail"] = sign_rows
out["corrected_sign_holds"] = all(x["maxdiff_A_minus_minusR"] < 1e-6 and x["maxdiff_A_minus_plusR"] > 1e-3
                                  for x in sign_rows)

# colmajor rows = rowmajor rows[perm]
Zc = np.load(MODEL / "VQ_full_Apsd_colmajor.npz")
Ac = sp.csr_matrix((Zc["data"], Zc["indices"], Zc["indptr"]), shape=tuple(Zc["shape"]))
perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
# compare last 13552 rows: Arow[off:][perm_tail] vs Ac[off:]
p_tail = (perm[off:] if perm.shape == (33048,) else perm[-13552:]) - off
assert p_tail.min() >= 0 and p_tail.max() < 13552
M1 = Arow[off:].toarray()
M2 = Ac[off:].toarray()
out["colmajor_perm_check"] = {
    "perm_shape": list(perm.shape),
    "maxdiff_colmajor_minus_rowmajor_tail_permuted": float(np.max(np.abs(M1[p_tail] - M2))),
    "maxdiff_without_perm": float(np.max(np.abs(M1 - M2))),
}
(HERE / "export_check_summary.json").write_text(json.dumps(out, indent=1))
print(json.dumps({k: out[k] for k in ("manifest_sha_matches_ab7f1a54", "manifest_hash_check",
                                       "vs_pod1_blocks_maxdiff", "corrected_sign_holds",
                                       "vq_rows_sum", "all_rows_sum",
                                       "colmajor_perm_check")}, indent=1))
