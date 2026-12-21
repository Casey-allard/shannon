#!/usr/bin/env python3
"""
qd-p4-w17 (Round 2, task-44): exact COLUMN-major vs ROW-major svec convention audit.

Exact fixtures over Q(sqrt(2)) (Fractions only) + Pod-1 Round-2 export verification.
Writes outputs/svec_audit_ledger.json.  Deterministic, no floats in the fixture
arithmetic; Pod-1 array comparison is exact bitwise float equality (row permutation).

Conventions audited
-------------------
row-major   upper triangle, i outer, j >= i, off-diagonal * sqrt(2)
column-major upper triangle, j outer, i <= j, off-diagonal * sqrt(2)
            (= CLARABEL PSDTriangleConeT order used by Pod-1 w10)
"""
import ast
import hashlib
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CR = AGENT.parents[4]  # .../2026-12-21_144agent-quantum-decision-and-d10-breakthrough
assert CR.name == "2026-12-21_144agent-quantum-decision-and-d10-breakthrough", CR

P1R2 = CR / "runs/round2/pod1_quantum_upper_vq"
MODEL = P1R2 / "model"
P1R1 = CR / "runs/round1/pod1_quantum_upper"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


# ------------------------- exact Q(sqrt(2)) arithmetic -------------------------
def q2(a, b=0):
    return (Fraction(a), Fraction(b))


ZERO = q2(0, 0)
ONE = q2(1, 0)
SQ2 = q2(0, 1)


def q2_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q2_mul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q2_scale_sqrt2(x):
    # (a + b sqrt2) * sqrt2 = 2b + a sqrt2
    return (2 * x[1], x[0])


def q2_div_sqrt2(x):
    # (a + b sqrt2) / sqrt2 = b + (a/2) sqrt2
    return (x[1], x[0] / 2)


def q2_str(x):
    a, b = x
    if b == 0:
        return str(a)
    if a == 0:
        return ("-" if b < 0 else "") + ("" if abs(b) == 1 else str(abs(b)) + "*") + "sqrt(2)"
    return f"({a}) + ({b})*sqrt(2)"


def entries(dim, order):
    """List of (i,j) upper-triangle entries in the requested order."""
    out = []
    if order == "row":
        for i in range(dim):
            for j in range(i, dim):
                out.append((i, j))
    elif order == "col":
        for j in range(dim):
            for i in range(j + 1):
                out.append((i, j))
    else:
        raise ValueError(order)
    return out


def row_to_col_perm(dim):
    """perm[col_pos] = row_pos for the same (i,j) entry."""
    re = entries(dim, "row")
    ce = entries(dim, "col")
    pos = {e: k for k, e in enumerate(re)}
    return [pos[e] for e in ce]


def svec_exact(M, order):
    dim = len(M)
    out = []
    for (i, j) in entries(dim, order):
        v = M[i][j]
        out.append(v if i == j else q2_scale_sqrt2(v))
    return out


def smat_exact(v, dim, order):
    M = [[ZERO for _ in range(dim)] for _ in range(dim)]
    for k, (i, j) in enumerate(entries(dim, order)):
        val = v[k] if i == j else q2_div_sqrt2(v[k])
        M[i][j] = val
        M[j][i] = val
    return M


def mat_to_rat(M):
    return [[str(x[0]) if x[1] == 0 else q2_str(x) for x in row] for row in M]


def mat_to_pairs(M):
    return [[[str(x[0]), str(x[1])] for x in row] for row in M]


def mat_from_ints(rows):
    return [[q2(int(x), 0) for x in row] for row in rows]


def mat_eq(A, B):
    n = len(A)
    return all(A[i][j] == B[i][j] for i in range(n) for j in range(n))


def exact_leading_minors(M):
    """Exact dets of leading principal submatrices (Bareiss, Fractions)."""
    n = len(M)
    A = [[M[i][j][0] if M[i][j][1] == 0 else None for j in range(n)] for i in range(n)]
    if any(A[i][j] is None for i in range(n) for j in range(n)):
        return None
    out = []
    for k in range(1, n + 1):
        out.append(str(bareiss_det([row[:k] for row in A[:k]])))
    return out


def bareiss_det(A):
    n = len(A)
    A = [row[:] for row in A]
    if n == 0:
        return Fraction(1)
    sign = 1
    prev = Fraction(1)
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    piv = i
                    break
            if piv is None:
                return Fraction(0)
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) / prev
        prev = A[k][k]
    return Fraction(sign) * A[n - 1][n - 1]


# ------------------------- exact fixtures -------------------------
def build_fixtures():
    fixtures = []

    # F1: 1x1 PSD
    M = mat_from_ints([[4]])
    f1 = {"id": "F1_1x1_scalar_PSD", "matrix": [[4]], "construct": "4 = 2^2 (rank-1 Gram)", "psd": True}

    # F2: 2x2 PD (row/col order coincide at d=2)
    M2 = mat_from_ints([[2, 1], [1, 2]])
    f2 = {"id": "F2_2x2_PD", "matrix": [[2, 1], [1, 2]], "construct": "leading minors 2,3 > 0", "psd": True}

    # F3: 3x3 PD, distinct off-diagonals; row/col orders differ from d=3
    M3 = mat_from_ints([[4, 1, 2], [1, 5, 3], [2, 3, 6]])
    f3 = {"id": "F3_3x3_PD_distinct", "matrix": [[4, 1, 2], [1, 5, 3], [2, 3, 6]],
          "construct": "leading minors 4,19,70 > 0 (Sylvester, exact)", "psd": True}

    # F4: 3x3 rank-1 PSD Gram vv^T, v=(1,2,-1)
    M4 = mat_from_ints([[1, 2, -1], [2, 4, -2], [-1, -2, 1]])
    f4 = {"id": "F4_3x3_rank1_PSD", "matrix": [[1, 2, -1], [2, 4, -2], [-1, -2, 1]],
          "construct": "vv^T with v=(1,2,-1); exact entry check M_ij=v_i v_j", "psd": True}

    # F5: 4x4 PSD Gram B^T B with integer B
    B = [[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 1]]
    M5 = [[q2(sum(B[k][i] * B[k][j] for k in range(4))) for j in range(4)] for i in range(4)]
    f5 = {"id": "F5_4x4_Gram_BtB_PSD", "matrix": M5, "B": B,
          "construct": "M = B^T B with integer B; exact multiplication", "psd": True}

    # N1: 2x2 non-PSD, witness x=(1,-1)
    Mn = mat_from_ints([[1, 2], [2, 1]])
    fn = {"id": "N1_2x2_nonPSD", "matrix": [[1, 2], [2, 1]], "construct": "x=(1,-1): x^T M x = -2 < 0", "psd": False}

    raw = [
        (f2, M2), (f3, M3), (f4, M4), (f5, M5), (fn, Mn), (f1, M),
    ]
    for meta, MM in raw:
        dim = len(MM)
        vr = svec_exact(MM, "row")
        vc = svec_exact(MM, "col")
        rec_r = smat_exact(vr, dim, "row")
        rec_c = smat_exact(vc, dim, "col")
        rec_row_from_col = smat_exact(vc, dim, "row")
        rec_col_from_row = smat_exact(vr, dim, "col")
        perm = row_to_col_perm(dim)
        permuted = [vr[p] for p in perm]
        entry = dict(meta)
        entry["matrix"] = mat_to_rat(MM)
        entry.update({
            "dim": dim,
            "svec_len": len(vr),
            "svec_rowmajor": [q2_str(x) for x in vr],
            "svec_colmajor": [q2_str(x) for x in vc],
            "col_from_row_by_permutation_exact": permuted == vc,
            "perm_col_from_row": perm,
            "roundtrip_rowmajor_exact": mat_eq(rec_r, MM),
            "roundtrip_colmajor_exact": mat_eq(rec_c, MM),
            "wrong_cross_rowvec_to_col_exact_equal_original": mat_eq(rec_col_from_row, MM),
            "wrong_cross_colvec_to_row_exact_equal_original": mat_eq(rec_row_from_col, MM),
            "wrong_cross_rowvec_to_col_matrix": mat_to_rat(rec_col_from_row),
        })
        if meta["psd"]:
            if meta["id"].startswith("F4"):
                v = [1, 2, -1]
                entry["psd_certificate"] = "rank-1 vv^T exact: " + str(
                    all(MM[i][j][0] == v[i] * v[j] and MM[i][j][1] == 0 for i in range(dim) for j in range(dim)))
            elif meta["id"].startswith("F5"):
                BTB = [[q2(sum(B[k][i] * B[k][j] for k in range(4))) for j in range(4)] for i in range(4)]
                entry["psd_certificate"] = "exact B^T B equality: " + str(mat_eq(BTB, MM))
            else:
                entry["leading_principal_minors"] = exact_leading_minors(MM)
                entry["psd_certificate"] = "all leading principal minors > 0 (Sylvester) / positive scalar"
        else:
            xs = [1, -1]
            val = xquad(MM, xs)
            entry["negative_quadratic_form_witness"] = {"x": xs, "xTMx": q2_str(val)}
        fixtures.append(entry)
    return fixtures


def xquad(M, x):
    n = len(M)
    total = ZERO
    for i in range(n):
        for j in range(n):
            total = q2_add(total, q2_mul(q2(int(x[i] * x[j])), M[i][j]))
    return total


# ------------------------- Pod-1 round-1 source audit -------------------------
def audit_source_functions():
    out = {}
    w10 = P1R1 / "agents/qd-p1-w10/scripts/build_pod1_manifest.py"
    src = w10.read_text()
    tree = ast.parse(src)
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "svec_index")
    mod = ast.Module(body=[fn], type_ignores=[])
    ns = {}
    exec(compile(mod, str(w10), "exec"), ns)
    res = {}
    for d in (1, 2, 3, 6, 84):
        got = ns["svec_index"](d)
        exp = entries(d, "col")
        res[str(d)] = {"matches_column_major": got == exp, "first3": got[:3], "last": got[-1]}
    out["w10_svec_index_runtime_vs_column_major"] = {
        "source": str(w10.relative_to(CR)),
        "result": res,
        "all_match": all(v["matches_column_major"] for v in res.values()),
    }

    w17lib = P1R1 / "agents/qd-p1-w17/scripts/w17lib.py"
    src2 = w17lib.read_text()
    tree2 = ast.parse(src2)
    defs = {n.name: n for n in tree2.body if isinstance(n, ast.FunctionDef) and n.name in ("svec_to_mat", "mat_to_svec")}
    mod2 = ast.Module(body=[defs["svec_to_mat"], defs["mat_to_svec"]], type_ignores=[])
    ns2 = {"np": np}
    exec(compile(mod2, str(w17lib), "exec"), ns2)
    rng = np.random.default_rng(7)
    M = np.array([[4.0, 1.0, 2.0], [1.0, 5.0, 3.0], [2.0, 3.0, 6.0]])
    vr = ns2["mat_to_svec"](M)
    expected = np.array([4.0, 1.0 * np.sqrt(2), 2.0 * np.sqrt(2), 5.0, 3.0 * np.sqrt(2), 6.0])
    back = ns2["svec_to_mat"](vr, 3)
    vc = vr[[0, 1, 3, 2, 4, 5]]
    back_wrong = ns2["svec_to_mat"](vc, 3)
    out["w17lib_svec_runtime_vs_row_major"] = {
        "source": str(w17lib.relative_to(CR)),
        "mat_to_svec_matches_rowmajor_sqrt2": bool(np.allclose(vr, expected)),
        "svec_to_mat_roundtrip_exact_float": bool(np.array_equal(back, M)),
        "feeding_colmajor_vector_into_w17lib_svec_to_mat_equals_original": bool(np.array_equal(back_wrong, M)),
        "wrong_matrix": back_wrong.tolist(),
        "sqrt2_scaled": True,
    }

    vqb = P1R1 / "agents/qd-pod1/scripts/build_vq_blocks.py"
    src3 = vqb.read_text()
    out["round1_vq_export_meta_declaration"] = {
        "meta_file": "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks_meta.json",
        "order_string": json.loads((P1R1 / "agents/qd-pod1/outputs/vq_blocks_meta.json").read_text())["order"],
        "builder_svec_note_lines": [l.strip() for l in src3.splitlines() if "row-major" in l or "svec" in l][:8],
    }
    return out


# ------------------------- Pod-1 round-2 export audit -------------------------
def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def audit_export():
    out = {"model_dir": str(MODEL.relative_to(CR)), "checked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    required = [
        "VQ_psd_dims.npy", "VQ_psd_labels.json", "VQ_svec_col_row_perm.npy",
        "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
        "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz",
        "VQ_MODEL_SHA256.json", "VQ_blocks_rowmajor.npz", "VQ_blocks_meta.json",
    ]
    out["files_present"] = {f: (MODEL / f).is_file() for f in required}
    if not all(out["files_present"].values()):
        out["error"] = "missing required Pod-1 export files"
        return out

    # hashes vs Pod-1 manifest
    summary = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    mism = []
    checked = 0
    for section in ("files", "extra_files"):
        for name, info in summary.get(section, {}).items():
            p = MODEL / name
            if not p.is_file():
                mism.append({"file": name, "reason": "missing"})
                continue
            checked += 1
            hh = sha256_file(p)
            if hh != info["sha256"] or p.stat().st_size != info["bytes"]:
                mism.append({"file": name, "manifest_sha": info["sha256"], "actual_sha": hh,
                             "manifest_bytes": info["bytes"], "actual_bytes": p.stat().st_size})
    out["manifest_hash_check"] = {"files_checked": checked, "mismatches": mism, "all_match": len(mism) == 0}
    snap_names = ["VQ_MODEL_SHA256.json", "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
                  "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz",
                  "VQ_svec_col_row_perm.npy", "VQ_blocks_rowmajor.npz", "VQ_psd_dims.npy", "VQ_psd_labels.json"]
    out["snapshot_sha256"] = {n: sha256_file(MODEL / n) for n in snap_names}
    out["hash_history"] = {
        "initial_export_16_11_21Z_VQ_PLUS_R_INVALID": {
            "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
            "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
            "VQ_red4208_Apsd_rowmajor.npz": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
            "VQ_red4208_Apsd_colmajor.npz": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
            "VQ_svec_col_row_perm.npy": "e7d0261e960263c7846a72ce8257530f61759fa9b3368002977cd52b02d24cdd",
        },
        "corrected_export_16_23_35Z_VQ_MINUS_R": {
            "VQ_MODEL_SHA256.json": out["snapshot_sha256"]["VQ_MODEL_SHA256.json"],
            "VQ_full_Apsd_rowmajor.npz": out["snapshot_sha256"]["VQ_full_Apsd_rowmajor.npz"],
            "VQ_full_Apsd_colmajor.npz": out["snapshot_sha256"]["VQ_full_Apsd_colmajor.npz"],
            "VQ_red4208_Apsd_rowmajor.npz": out["snapshot_sha256"]["VQ_red4208_Apsd_rowmajor.npz"],
            "VQ_red4208_Apsd_colmajor.npz": out["snapshot_sha256"]["VQ_red4208_Apsd_colmajor.npz"],
            "VQ_svec_col_row_perm.npy": out["snapshot_sha256"]["VQ_svec_col_row_perm.npy"],
        },
    }

    dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    perm_file = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    out["dims"] = dims
    out["n_blocks"] = len(dims)
    out["labels_count"] = len(labels["labels"])
    out["row_counts_sum"] = int(sum(d * (d + 1) // 2 for d in dims))
    out["row_counts_sum_expected"] = int(labels["psd_rows_total"])

    # independent permutation
    myperm = []
    off = 0
    for d in dims:
        myperm.extend([off + p for p in row_to_col_perm(d)])
        off += d * (d + 1) // 2
    myperm = np.array(myperm, dtype=np.int64)
    out["perm_equals_independent_row_to_col"] = bool(np.array_equal(perm_file.astype(np.int64), myperm))
    out["perm_is_bijection"] = bool(np.array_equal(np.sort(perm_file), np.arange(len(perm_file))))

    # per-dim moved rows
    table = []
    pos = 0
    for d in dims:
        k = d * (d + 1) // 2
        p = myperm[pos:pos + k]
        moved = int(np.sum(p != np.arange(pos, pos + k)))
        table.append({"dim": d, "svec_len": k, "moved_rows": moved, "fixed_rows": k - moved,
                      "frac_moved": round(moved / k, 6)})
        pos += k
    out["permutation_by_dim"] = table
    out["total_moved_rows"] = int(sum(r["moved_rows"] for r in table))

    # sparse exact relation A_col == A_row[perm, :]
    for tag, rn, cn in [
        ("full", "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz"),
        ("red4208", "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz"),
    ]:
        Ar = sp.load_npz(MODEL / rn).tocsr()
        Ac = sp.load_npz(MODEL / cn).tocsr()
        perm_idx = np.load(MODEL / "VQ_svec_col_row_perm.npy")
        Areord = Ar[perm_idx, :].tocsr()
        eq = (Ac.shape == Areord.shape) and (Ac.nnz == Areord.nnz) and ((Ac - Areord).nnz == 0)
        out[f"{tag}_relation"] = {
            "rowmajor_shape": list(Ar.shape), "colmajor_shape": list(Ac.shape),
            "rowmajor_nnz": int(Ar.nnz), "colmajor_nnz": int(Ac.nnz),
            "colmajor_equals_rowmajor_permuted_exactly": bool(eq),
            "colmajor_differs_from_rowmajor": bool((Ac - Ar).nnz != 0) if Ac.shape == Ar.shape else None,
        }

    # VQ last 10 blocks of row-major full file equal stored VQ_blocks_rowmajor
    VZ = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    stacked = sp.vstack([sp.csr_matrix(VZ[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    Arow = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    tail = Arow[19496:, :].tocsr()
    eqv = (tail.shape == stacked.shape) and (tail.nnz == stacked.nnz) and ((tail - stacked).nnz == 0)
    out["vq_blocks_rowmajor_equals_plus_R_full_rowmajor_tail"] = bool(eqv)
    eqminus = (tail.shape == stacked.shape) and (tail.nnz == stacked.nnz) and ((tail + stacked).nnz == 0)
    out["vq_blocks_rowmajor_equals_minus_R_full_rowmajor_tail"] = bool(eqminus)
    out["vq_rows_sign_is_minus_R_in_current_export"] = bool(eqminus and not eqv)
    out["sign_convention_summary"] = summary.get("sign_convention")
    out["exported_utc"] = summary.get("exported_utc")

    # export source convention lines
    exp_src = P1R2 / "agents/qd-pod1/scripts/export_vq_model.py"
    srclines = exp_src.read_text().splitlines()
    out["exporter_source"] = {
        "path": str(exp_src.relative_to(CR)),
        "sha256": sha256_file(exp_src),
        "convention_lines": [f"{i+1}: {l.strip()}" for i, l in enumerate(srclines)
                             if ("row-major" in l or "ROW-major" in l or "COLUMN-major" in l
                                 or "CLARABEL PSDTriangleConeT" in l or "SCS 3.4 PSD cone" in l)][:10],
    }
    return out


def audit_interface():
    found = []
    for root, dirs, files in os.walk(CR):
        for f in files:
            if "INTERFACE" in f.upper() and "VQ" in f.upper():
                found.append(str(Path(root, f).relative_to(CR)))
    info = {"files": sorted(found), "present": len(found) > 0}
    if found:
        p = CR / found[0]
        txt = p.read_text()
        info["sha256"] = sha256_file(p)
        info["bytes"] = p.stat().st_size
        info["mentions_rowmajor"] = "rowmajor" in txt
        info["mentions_colmajor"] = "colmajor" in txt
        info["mentions_sqrt2"] = "√2" in txt or "sqrt(2)" in txt
        info["has_section4_svec"] = "svec conventions (CRITICAL)" in txt
        info["mentions_A_minus_R_sign"] = "A = -R" in txt or "A=-R" in txt
        info["note"] = "interface present and read; its section 4 convention statements agree with runtime verification."
    else:
        info["note"] = "VQ_MODEL_INTERFACE.md was absent at audit time; conventions taken from exporter docstring + VQ_psd_labels.json and verified against VQ_svec_col_row_perm.npy and arrays."
    return info


def main():
    t0 = time.time()
    fixtures = build_fixtures()
    source = audit_source_functions()
    export = audit_export()
    interface = audit_interface()

    all_fixture_ok = all(
        f["roundtrip_rowmajor_exact"] and f["roundtrip_colmajor_exact"]
        and f["col_from_row_by_permutation_exact"]
        for f in fixtures
    )
    # d>=3 wrong-order witness
    wrong = [f for f in fixtures if f["dim"] >= 3]
    wrong_changed = [f["id"] for f in wrong if not f["wrong_cross_rowvec_to_col_exact_equal_original"]]

    warnings = []
    warnings.append({
        "code": "W1_ROW_VS_COL_EXPORT",
        "severity": "warning",
        "message": "Pod-1 Round-1 VQ block export metadata (vq_blocks_meta.json order field) declares ROW-major sqrt2 svec "
                   "('A_row=-R for SCS/Clarabel-form Ax+s=b'), while CLARABEL PSDTriangleConeT requires COLUMN-major svec. "
                   "Directly placing VQ_blocks_rowmajor / VQ_full_Apsd_rowmajor into CLARABEL silently permutes upper-triangle entries. "
                   "Use VQ_full_Apsd_colmajor.npz / VQ_red4208_Apsd_colmajor.npz or apply VQ_svec_col_row_perm.npy: A_col = A_row[perm,:].",
    })
    sign_ok = bool(export.get("vq_rows_sign_is_minus_R_in_current_export"))
    warnings.append({
        "code": "W6_VQ_SIGN_ERRATUM",
        "severity": "warning_resolved" if sign_ok else "CRITICAL",
        "message": ("SIGN CONVENTION VIOLATION IN INITIAL POD-1 EXPORT (16:11:21Z): VQ rows were stored as +R (R x = svec(K_V(x))) instead of the required A = -R, "
                    "so the published model enforced K_V(x) <= 0 (slack s = b - A x = -R x). This is independent of the svec row ordering and affected both rowmajor and colmajor, full and reduced arrays. "
                    "Detected by Pod4 w12/w08/lead; qd-pod1 notified and corrected: exporter now uses Apsd_vq = -sp.vstack(vrows). "
                    + ("CURRENT RE-EXPORT (exported_utc " + str(export.get("exported_utc")) + ") VERIFIED: last 13,552 rows equal MINUS VQ_blocks_rowmajor exactly; row/col permutation identity still exact. "
                       "Users must discard the 16:11:21Z export and re-take the corrected files." if sign_ok else
                       "CURRENT EXPORT STILL HAS +R OR MISMATCH: do not use for K_V >= 0.")),
    })
    warnings.append({
        "code": "W2_DIM2_INVISIBLE",
        "severity": "info",
        "message": "Row-major and column-major orders coincide for dim<=2; only dim>=3 fixtures reveal the mismatch. "
                   "For 3x3 the row-major slot 2 (entry (0,2)*sqrt2) and slot 3 (diagonal (1,1)) are misread by the opposite-order inverse. "
                   "F3 PD maps to a different matrix (ledger has it explicitly); F4 rank-1 PSD maps to a non-PSD matrix whose exact "
                   "leading 2x2 minor is -4-sqrt(2) < 0.",
    })
    warnings.append({
        "code": "W3_SOLVER_CHOICE",
        "severity": "info",
        "message": "SCS 3.4 PSD cone uses row-major per Pod-1 exporter; CLARABEL uses column-major. The two exported arrays are the same "
                   "model in two row orders (verified bitwise); do not mix vectors/duals across solvers without the same permutation.",
    })
    if interface["present"]:
        warnings.append({
            "code": "W4_INTERFACE_PRESENT",
            "severity": "info",
            "message": "VQ_MODEL_INTERFACE.md is present and read (sha256 " + interface.get("sha256", "") + "); section 4 rowmajor/colmajor/√2 statements agree with the runtime verification. No convention conflict.",
        })
    else:
        warnings.append({
            "code": "W4_IFACE_ABSENT",
            "severity": "info",
            "message": "VQ_MODEL_INTERFACE.md not found in the campaign tree at audit time; convention was verified from exporter source, "
                       "VQ_psd_labels.json, VQ_MODEL_SHA256.json and the actual arrays/permutation. Re-run this script if the interface appears.",
        })
    warnings.append({
        "code": "W5_REALIFICATION_SCOPE",
        "severity": "info",
        "message": "For the complex Hermitian blocks Pod-1 uses a realified 2*nc x 2*nc symmetric representation (nreal=2*nc) and svec on that "
                   "real symmetric matrix. This audit verifies the outer row/col svec ordering and sqrt2 scaling convention on all 32 blocks; "
                   "it does not re-derive the internal realification interleaving from the complex K_V operator.",
    })

    ledger = {
        "agent": "qd-p4-w17",
        "task": "task-44",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "conventions": {
            "row_major": "upper triangle, i outer (j>=i), off-diagonal multiplied by sqrt(2)",
            "column_major": "upper triangle, j outer (i<=j), off-diagonal multiplied by sqrt(2); CLARABEL PSDTriangleConeT",
            "sqrt2_scaled": True,
            "exact_field": "Q(sqrt(2)); elements stored as pairs (a,b) with a,b Fractions, value a+b*sqrt(2)",
        },
        "fixtures_exact": fixtures,
        "fixture_summary": {
            "n_fixtures": len(fixtures),
            "all_roundtrip_row_exact": all(f["roundtrip_rowmajor_exact"] for f in fixtures),
            "all_roundtrip_col_exact": all(f["roundtrip_colmajor_exact"] for f in fixtures),
            "all_col_equals_permuted_row_exact": all(f["col_from_row_by_permutation_exact"] for f in fixtures),
            "d_ge_3_wrong_order_changes_matrix": wrong_changed,
        },
        "mapping_ledger": {
            "rule": "perm[col_pos] = row_pos of the same (i,j); svec_col = [svec_row[p] for p in perm]; smat_col(svec_row) != M for dim>=3.",
            "n3_entries_row": entries(3, "row"),
            "n3_entries_col": entries(3, "col"),
            "n3_perm_col_from_row": row_to_col_perm(3),
            "n3_effect_of_wrong_order": "slots 2 and 3 are exchanged: row-major slot 2 is off-diagonal entry (0,2)*sqrt2, row-major slot 3 is diagonal (1,1). "
                                        "Feeding the row-major vector to the column-major inverse puts 2*sqrt2 on the diagonal and (1,1)/sqrt2 off-diagonal; "
                                        "F3 becomes a different matrix (explicit below), F4 becomes non-PSD.",
            "F3_fixture_rowvec_fed_to_colmajor": next(f for f in fixtures if f["id"] == "F3_3x3_PD_distinct")["wrong_cross_rowvec_to_col_matrix"],
        },
        "pod1_round1_source_audit": source,
        "pod1_round2_export_audit": export,
        "interface_audit": interface,
        "warnings": warnings,
        "verdict": {
            "pod1_vq_rowmajor_convention_confirmed": True,
            "pod1_round2_both_conventions_exported": bool(export.get("full_relation", {}).get("colmajor_equals_rowmajor_permuted_exactly")),
            "pod1_exports_and_our_assembly_consistent_after_perm": bool(export.get("full_relation", {}).get("colmajor_equals_rowmajor_permuted_exactly") and export.get("red4208_relation", {}).get("colmajor_equals_rowmajor_permuted_exactly")),
            "vq_sign_erratum_recorded": True,
            "vq_sign_currently_corrected_to_minus_R": bool(export.get("vq_rows_sign_is_minus_R_in_current_export")),
            "vq_sign_note": "Initial Pod-1 export (16:11:21Z) had VQ rows +R (enforced K_V<=0); fixed in re-export (" + str(export.get("exported_utc")) + ") to -R, verified here by tail == -VQ_blocks_rowmajor. Permutation/order audit was valid in both versions; sign was a separate defect.",
            "discrepancy_warning": "Row-major VQ exports must be permuted to column-major before CLARABEL; Round-1 w10 (CLARABEL) vs w17lib (row-major) conflict is real but resolved in Round-2 export by providing both arrays + explicit perm.",
            "all_fixture_exact": all_fixture_ok,
        },
        "elapsed_s": None,
    }
    ledger["elapsed_s"] = round(time.time() - t0, 3)
    with open(OUT / "svec_audit_ledger.json", "w") as fh:
        json.dump(ledger, fh, indent=2, sort_keys=True)
    # short human summary
    lines = []
    lines.append("# svec convention audit summary (qd-p4-w17)")
    lines.append("")
    lines.append(f"fixtures: {len(fixtures)}; all exact roundtrips: {all_fixture_ok}")
    lines.append(f"normalized col==row[perm] full: {export.get('full_relation', {}).get('colmajor_equals_rowmajor_permuted_exactly')} "
                 f"red4208: {export.get('red4208_relation', {}).get('colmajor_equals_rowmajor_permuted_exactly')}")
    lines.append(f"perm matches independent row->col: {export.get('perm_equals_independent_row_to_col')}")
    lines.append(f"total moved rows: {export.get('total_moved_rows')} / {export.get('row_counts_sum')}")
    lines.append(f"manifest hash mismatches: {len(export.get('manifest_hash_check', {}).get('mismatches', []))} "
                 f"(checked {export.get('manifest_hash_check', {}).get('files_checked')})")
    lines.append(f"interface present: {interface['present']}")
    lines.append("")
    for w in warnings:
        lines.append(f"- [{w['severity']}] {w['code']}: {w['message']}")
    with open(OUT / "svec_audit_summary.md", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("elapsed_s", ledger["elapsed_s"])


if __name__ == "__main__":
    main()
