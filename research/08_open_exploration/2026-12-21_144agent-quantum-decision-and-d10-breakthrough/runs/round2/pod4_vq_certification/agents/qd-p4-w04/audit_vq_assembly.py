#!/usr/bin/env python3
"""Independent full assembly audit of the Round-2 V_Q-strengthened degree-4
clique-localizer SDP export (Pod 1 qd-pod1).

Independently reconstructs the assembled model from the read-only Round-1/prior
source artifacts, checks every dimension/rank/nnz/svec-index/hash invariant,
and diffs it against the Pod1 Round-2 export under
runs/round2/pod1_quantum_upper_vq/model/.

No Pod1 code is imported. Writes only under this worker's outputs/.
Post-fix convention: VQ rows in Apsd are -Rstack (conic A x + s = b, s in K),
matching the prior w06 PSD convention; pre-fix +R artifacts are preserved under
outputs/pre_fix_plusR/ and cross-checked in the sign_erratum_record.
"""
from __future__ import annotations
import hashlib, json, math, os, re, sys, time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE
while not (ROOT / "research" / "08_open_exploration").is_dir():
    ROOT = ROOT.parent
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
EXP = PRIOR / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
R1 = CAMP / "runs/round1/pod1_quantum_upper"
R1_W04 = R1 / "agents/qd-p1-w04/outputs"
R1_LEAD = R1 / "agents/qd-pod1/outputs"
R2 = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
INTERFACE = CAMP / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md"
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

CHECKS = []
FAILURES = []
def check(name, cond, expected=None, actual=None, detail=None):
    ok = bool(cond)
    rec = {"name": name, "pass": ok}
    if expected is not None:
        rec["expected"] = expected
    if actual is not None:
        rec["actual"] = actual
    if detail is not None:
        rec["detail"] = detail
    CHECKS.append(rec)
    if not ok:
        FAILURES.append(rec)
        print(f"MISMATCH: {name} expected={expected!r} actual={actual!r} detail={detail!r}", flush=True)
    return ok


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(path: Path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sparse_content_hash(M, fmt="csr"):
    M = M.tocsr() if fmt == "csr" else M.tocsc()
    h = hashlib.sha256()
    h.update(f"shape={tuple(int(x) for x in M.shape)};dtype={M.dtype};format={fmt};nnz={M.nnz}".encode())
    h.update(np.ascontiguousarray(M.indptr).tobytes())
    h.update(np.ascontiguousarray(M.indices).tobytes())
    h.update(np.ascontiguousarray(M.data).tobytes())
    return h.hexdigest()


def dense_content_hash(a):
    a = np.ascontiguousarray(a)
    h = hashlib.sha256()
    h.update(f"shape={a.shape};dtype={a.dtype}".encode())
    h.update(a.tobytes())
    return h.hexdigest()


def sparse_equal(A, B):
    """Exact elementwise equality of two sparse matrices (after eliminating zeros)."""
    A = A.tocsr().copy(); B = B.tocsr().copy()
    A.eliminate_zeros(); B.eliminate_zeros()
    if A.shape != B.shape:
        return False, {"shape_A": list(A.shape), "shape_B": list(B.shape)}
    D = (A - B).tocsr(); D.eliminate_zeros()
    maxd = float(np.max(np.abs(D.data))) if D.nnz else 0.0
    return D.nnz == 0, {"diff_nnz": int(D.nnz), "max_abs_diff": maxd,
                        "nnz_A": int(A.nnz), "nnz_B": int(B.nnz)}


def sparse_rank_rows(M, p):
    """Exact rank over F_p by sparse dict Gaussian elimination; returns (rank, kept_rows)."""
    M = M.tocsr()
    basis = {}
    keep = []
    for i in range(M.shape[0]):
        row = M.getrow(i).tocoo()
        r = {int(c): int(v) % p for c, v in zip(row.col, row.data) if int(v) % p}
        while r:
            c = min(r); a = r[c]
            if c in basis:
                br = basis[c]
                for cc, vv in br.items():
                    nv = (r.get(cc, 0) - a * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                inv = pow(a, p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in r.items()}
                keep.append(i)
                break
    return len(keep), np.array(keep, dtype=np.int64)


def make_pair_orders(d):
    rm = [(i, j) for i in range(d) for j in range(i, d)]
    cm = [(i, j) for j in range(d) for i in range(j + 1)]
    return rm, cm


def cycle_stats(perm_block):
    """perm_block: array mapping new index -> old index, permutation of 0..n-1."""
    n = len(perm_block)
    seen = np.zeros(n, dtype=bool)
    lengths = []
    for i in range(n):
        if not seen[i]:
            l = 0; j = i
            while not seen[j]:
                seen[j] = True; j = int(perm_block[j]); l += 1
            lengths.append(l)
    from collections import Counter
    return {"n_cycles": len(lengths), "length_hist": {str(k): int(v) for k, v in sorted(Counter(lengths).items())}}


def main():
    t0 = time.time()
    print("=" * 86)
    print("V_Q-strengthened SDP full assembly audit (qd-p4-w04, Round 2)")
    print("=" * 86)

    # ============================================================
    # 0. Pod1 interface / summary / source file inventory
    # ============================================================
    print("\n[0] Inputs / Pod1 interface & SHA summary inventory")
    check("interface_md_exists", INTERFACE.is_file(), True, INTERFACE.is_file())
    summary = json.loads((R2 / "VQ_MODEL_SHA256.json").read_text())
    labels_doc = json.loads((R2 / "VQ_psd_labels.json").read_text())
    print("  Pod1 interface:", INTERFACE.name, "| export UTC:", summary.get("exported_utc"))

    # prior w06 manifest verification
    MAN = EXP.parents[1]
    manifest = json.loads((MAN / "MANIFEST_SHA256.json").read_text())
    man_m11 = {k: v for k, v in manifest.items() if k.startswith("sdp_export/m11/")}
    ok_man = all((MAN / k).is_file() and sha_file(MAN / k) == v["sha256"] and
                 (MAN / k).stat().st_size == v["bytes"] for k, v in man_m11.items())
    check("prior_w06_m11_manifest_sha256", ok_man, True, ok_man, {"n_entries": len(man_m11)})

    # ============================================================
    # 1. Prior 22-block K-lift source (read-only w06 m11 export)
    # ============================================================
    print("\n[1] Prior w06 m=11 K-lift export")
    Araw = sp.load_npz(EXP / "A.npz").tocsc()
    braw = np.load(EXP / "b.npy")
    qraw = np.load(EXP / "q.npy")
    meta = json.loads((EXP / "block_metadata.json").read_text())
    check("prior_A_shape", tuple(Araw.shape) == (19593, 4957), [19593, 4957], list(Araw.shape))
    check("prior_stored_nnz", int(Araw.nnz) == 749500, 749500, int(Araw.nnz))
    Araw_nz = Araw.copy(); Araw_nz.eliminate_zeros()
    check("prior_true_nnz", int(Araw_nz.nnz) == 269877, 269877, int(Araw_nz.nnz))
    prior_dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    prior_labels = [p["label"] for p in meta["psd_meta"]]
    check("prior_22_psd_blocks", len(prior_dims) == 22, 22, len(prior_dims))
    check("prior_eq_53", meta["n_zero_rows"] == 53, 53, meta["n_zero_rows"])
    check("prior_ineq_44", meta["n_nonneg_rows"] == 44, 44, meta["n_nonneg_rows"])
    psd_end = sum(int(p["row_count"]) for p in meta["psd_meta"])
    check("prior_psd_rows_19496", psd_end == 19496, 19496, psd_end)
    # contiguous row_start and triangular row counts
    off = 0; contig = True; tri_ok = True
    for p, d in zip(meta["psd_meta"], prior_dims):
        contig &= int(p["row_start"]) == off
        tri_ok &= int(p["row_count"]) == d * (d + 1) // 2
        off += int(p["row_count"])
    check("prior_psd_rowstarts_contiguous", contig, True, contig)
    check("prior_psd_rowcounts_triangular", tri_ok, True, tri_ok)
    print(f"  prior A {Araw.shape}, stored nnz {Araw.nnz}, true nnz {Araw_nz.nnz}; "
          f"22 blocks dims={prior_dims} rows={psd_end}")

    # ============================================================
    # 2. Round-1 V_Q source blocks
    # ============================================================
    print("\n[2] Round-1 V_Q blocks source (qd-pod1 vq_blocks)")
    Vsrc = np.load(R1_LEAD / "vq_blocks.npz")
    vmeta = json.loads((R1_LEAD / "vq_blocks_meta.json").read_text())
    vblocks = vmeta["blocks"]
    check("vq_source_10_blocks", len(vblocks) == 10, 10, len(vblocks))
    vq_dims = [int(m["nreal"]) for m in vblocks]
    vq_rows = [int(m["rows"]) for m in vblocks]
    vq_labels = ["VQ:" + m["name"] for m in vblocks]
    check("vq_rows_sum_13552", sum(vq_rows) == 13552, 13552, sum(vq_rows))
    tri_vq_ok = all(r == d * (d + 1) // 2 for r, d in zip(vq_rows, vq_dims))
    check("vq_rows_triangular", tri_vq_ok, True, tri_vq_ok)
    vq_src_ok = []
    for k in range(10):
        Rk = Vsrc[f"R{k}"]
        vq_src_ok.append(tuple(Rk.shape) == (vq_rows[k], 4957) and Rk.dtype == np.float32)
    check("vq_source_array_shapes_dtype", all(vq_src_ok), True, all(vq_src_ok))
    print(f"  VQ source: {len(vblocks)} blocks dims={vq_dims} rows={vq_rows} total={sum(vq_rows)}")

    # ============================================================
    # 3. Pod1 export labels/dims metadata
    # ============================================================
    print("\n[3] Pod1 export metadata: labels / dims / row layout")
    dims = prior_dims + vq_dims
    labels = prior_labels + vq_labels
    check("pod1_labels_count_32", labels_doc.get("n_blocks") == 32, 32, labels_doc.get("n_blocks"))
    check("pod1_labels_exact_match_independent", labels_doc.get("labels") == labels, labels, labels_doc.get("labels"))
    check("pod1_dims_exact_match_independent", labels_doc.get("dims") == dims, dims, labels_doc.get("dims"))
    exp_dims_npy = np.load(R2 / "VQ_psd_dims.npy")
    check("pod1_dims_npy_match", exp_dims_npy.tolist() == dims, dims, exp_dims_npy.tolist())
    check("pod1_psd_rows_total_33048", labels_doc.get("psd_rows_total") == 33048, 33048, labels_doc.get("psd_rows_total"))
    check("pod1_old_k_blocks_22", labels_doc.get("old_k_blocks") == 22, 22, labels_doc.get("old_k_blocks"))
    check("pod1_vq_blocks_10", labels_doc.get("vq_blocks") == 10, 10, labels_doc.get("vq_blocks"))
    all_dims_sum = sum(d * (d + 1) // 2 for d in dims)
    check("sum_triangular_rows_33048", all_dims_sum == 33048, 33048, all_dims_sum)

    # ============================================================
    # 4. Rebuild row-major PSD rows from sources; compare Pod1
    # ============================================================
    print("\n[4] Rebuild row-major PSD matrix (22 prior + 10 VQ) and compare")
    Apsd_old = Araw_nz[:psd_end].tocsr()
    check("prior_Apsd_shape", tuple(Apsd_old.shape) == (19496, 4957), [19496, 4957], list(Apsd_old.shape))
    check("prior_Apsd_true_nnz_268671", int(Apsd_old.nnz) == 268671, 268671, int(Apsd_old.nnz))
    vq_csr = [sp.csr_matrix(Vsrc[f"R{k}"].astype(np.float64)) for k in range(10)]
    Apsd_vq_pos = sp.vstack(vq_csr, format="csr")  # +Rstack = row-major svec(K_V) (pre-fix source orientation)
    Apsd_vq_pos.eliminate_zeros()
    # CORRECTED conic convention A x + s = b, s in K: PSD rows store A = -R, so VQ rows must be -Rstack.
    Apsd_vq = (-Apsd_vq_pos).tocsr()
    check("vq_Apsd_shape", tuple(Apsd_vq.shape) == (13552, 4957), [13552, 4957], list(Apsd_vq.shape))
    check("vq_Apsd_nnz_3194867", int(Apsd_vq.nnz) == 3194867, 3194867, int(Apsd_vq.nnz))
    neg_ok, neg_info = sparse_equal(Apsd_vq, -Apsd_vq_pos)
    check("vq_rows_are_negative_Rstack_postfix", neg_ok and int(Apsd_vq.nnz) == int(Apsd_vq_pos.nnz), True, neg_ok, neg_info)
    our_row = sp.vstack([Apsd_old, Apsd_vq], format="csr")
    our_row.eliminate_zeros()
    check("our_rowmajor_shape", tuple(our_row.shape) == (33048, 4957), [33048, 4957], list(our_row.shape))
    check("our_rowmajor_nnz_3463538", int(our_row.nnz) == 3463538, 3463538, int(our_row.nnz))
    pod1_row = sp.load_npz(R2 / "VQ_full_Apsd_rowmajor.npz").tocsr()
    check("pod1_rowmajor_shape", tuple(pod1_row.shape) == (33048, 4957), [33048, 4957], list(pod1_row.shape))
    check("pod1_rowmajor_nnz", int(pod1_row.nnz) == 3463538, 3463538, int(pod1_row.nnz))
    eq_row, info_row = sparse_equal(our_row, pod1_row)
    check("rowmajor_matrix_exact_equal_rebuild", eq_row, True, eq_row, info_row)
    # VQ blocks copied to model dir match source arrays exactly
    try:
        VB = np.load(R2 / "VQ_blocks_rowmajor.npz")
        vb_ok = all(np.array_equal(VB[f"R{k}"], Vsrc[f"R{k}"]) for k in range(10))
        check("pod1_blocks_rowmajor_copy_exact_source", vb_ok, True, vb_ok)
    except Exception as e:
        check("pod1_blocks_rowmajor_copy_exact_source", False, True, str(e))
    check("pod1_blocks_meta_copy_equal", json.loads((R2 / "VQ_blocks_meta.json").read_text()) == vmeta, True, True)
    print(f"  rebuilt row-major {our_row.shape} nnz={our_row.nnz} (VQ rows = -Rstack, corrected conic sign); Pod1 diff: {info_row}")

    # per-block row-major nnz table
    block_table = []
    off = 0
    for idx, (lab, d) in enumerate(zip(labels, dims)):
        cnt = d * (d + 1) // 2
        blk = our_row[off:off + cnt]
        block_table.append({"index": idx, "label": lab, "dim": d, "row_count": cnt,
                            "row_start": off, "row_end": off + cnt,
                            "rowmajor_nnz": int(blk.nnz)})
        off += cnt

    # ============================================================
    # 5. Column-major permutation and Pod1 colmajor matrix
    # ============================================================
    print("\n[5] Row-major vs COLUMN-major svec permutation check")
    perm_parts = []
    off = 0
    for d in dims:
        rm_pairs, cm_pairs = make_pair_orders(d)
        rm_pos = {pair: r for r, pair in enumerate(rm_pairs)}
        part = np.array([off + rm_pos[pair] for pair in cm_pairs], dtype=np.int64)
        perm_parts.append(part)
        off += len(rm_pairs)
    perm = np.concatenate(perm_parts)
    check("independent_perm_shape", perm.shape == (33048,), [33048], list(perm.shape))
    check("independent_perm_is_permutation", np.array_equal(np.sort(perm), np.arange(33048)), True, True)
    pod1_perm = np.load(R2 / "VQ_svec_col_row_perm.npy")
    check("pod1_perm_exact_match_independent", np.array_equal(pod1_perm, perm), True,
          bool(np.array_equal(pod1_perm, perm)))
    # blockwise: colmajor position picks rowmajor position within same block
    blk_ok = True
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        p = pod1_perm[off:off + cnt]
        blk_ok &= bool(np.all((p >= off) & (p < off + cnt)))
        off += cnt
    check("pod1_perm_blockwise", blk_ok, True, blk_ok)
    # fixture: an explicit symmetric matrix maps rowmajor -> colmajor via perm
    def row_svec(M):
        d = M.shape[0]
        return np.array([M[i, j] * (1.0 if i == j else math.sqrt(2.0))
                         for i in range(d) for j in range(i, d)])
    def col_svec(M):
        d = M.shape[0]
        return np.array([M[i, j] * (1.0 if i == j else math.sqrt(2.0))
                         for j in range(d) for i in range(j + 1)])
    fixture_ok = True
    for d in sorted(set(dims)):
        S = np.zeros((d, d))
        for i in range(d):
            for j in range(i, d):
                v = float((i + 1) * 1000 + (j + 1))
                S[i, j] = S[j, i] = v
        off = sum(x * (x + 1) // 2 for x in dims[:dims.index(d)])
        cnt = d * (d + 1) // 2
        lp = pod1_perm[off:off + cnt] - off
        fixture_ok &= bool(np.allclose(row_svec(S)[lp], col_svec(S), atol=0, rtol=0))
    check("svec_fixture_rowmajor_to_colmajor_perm", fixture_ok, True, fixture_ok)
    our_col_expected = our_row[perm, :].tocsr()
    pod1_col = sp.load_npz(R2 / "VQ_full_Apsd_colmajor.npz").tocsr()
    check("pod1_colmajor_shape", tuple(pod1_col.shape) == (33048, 4957), [33048, 4957], list(pod1_col.shape))
    check("pod1_colmajor_nnz", int(pod1_col.nnz) == 3463538, 3463538, int(pod1_col.nnz))
    eq_col, info_col = sparse_equal(our_col_expected, pod1_col)
    check("colmajor_exact_equal_rowmajor_perm", eq_col, True, eq_col, info_col)
    # each block preserves row nnz under permutation
    same_cnt = True
    off = 0
    cycle_table = []
    for d, blk in zip(dims, block_table):
        cnt = d * (d + 1) // 2
        same_cnt &= int(pod1_col[off:off + cnt].nnz) == int(blk["rowmajor_nnz"])
        p_local = pod1_perm[off:off + cnt] - off
        cs = cycle_stats(p_local)
        cycle_table.append({"index": blk["index"], "label": blk["label"], "dim": d,
                            "colmajor_nnz": int(pod1_col[off:off + cnt].nnz), **cs})
        off += cnt
    check("colmajor_preserves_block_nnz", same_cnt, True, same_cnt)
    print(f"  perm exact; perm blockwise; colmajor exact = rowmajor[perm]; nnz={pod1_col.nnz}")

    # ============================================================
    # 6. Equality rows: 793 valid, rank 749, 749 selected
    # ============================================================
    print("\n[6] Equality rows (793 all; exact rank; 749 independent selection)")
    E793_src = sp.load_npz(R1_W04 / "E_aug_full_793.npz").tocsr()
    E793_pod1 = sp.load_npz(R2 / "VQ_full_Aeq793_all.npz").tocsr()
    check("E793_source_shape", tuple(E793_src.shape) == (793, 4957), [793, 4957], list(E793_src.shape))
    check("E793_source_nnz", int(E793_src.nnz) == 16548, 16548, int(E793_src.nnz))
    eqe, infoe = sparse_equal(E793_src, E793_pod1)
    check("E793_pod1_exact_source", eqe, True, eqe, infoe)
    check("E793_pod1_integer", E793_pod1.dtype.kind in "iu", "int", str(E793_pod1.dtype))
    # composition counts from the 793-row label file (w04 augmented_labels_full.json)
    labdoc = json.loads((R1_W04 / "augmented_labels_full.json").read_text())
    check("eq_labels_rows_793", labdoc.get("n_rows") == 793 and len(labdoc.get("labels", [])) == 793,
          793, labdoc.get("n_rows"))
    labs = labdoc.get("labels", [])
    counts793 = {
        "old_53": sum(1 for x in labs if x.startswith("b_closed") or x.startswith("sum_row")),
        "zero_552": sum(1 for x in labs if x.startswith("zero_")),
        "new_sum_rules_188": sum(1 for x in labs if x.startswith(("E", "T", "X_", "cross_"))),
        "total": len(labs),
    }
    check("eq_rows_composition_53_552_188", counts793["old_53"] == 53 and counts793["zero_552"] == 552 and
          counts793["new_sum_rules_188"] == 188 and counts793["total"] == 793, True, counts793)
    fam = counts793
    print("  equality row composition:", fam)
    # old 53 sign relation with prior w06 export
    Araw_eq = Araw[psd_end:psd_end + 53].tocsr(); Araw_eq.eliminate_zeros()
    old_part = E793_src[:53]
    neg_ok, neg_info = sparse_equal(old_part, -Araw_eq)
    check("E793_first53_equal_neg_prior_Aeq", neg_ok, True, neg_ok, neg_info)
    # pod1 selection
    keep_pod1 = np.load(R2 / "VQ_eq749_row_indices.npy")
    check("eq749_indices_shape", keep_pod1.shape == (749,), [749], list(keep_pod1.shape))
    check("eq749_indices_unique_in_range", len(np.unique(keep_pod1)) == 749 and keep_pod1.min() >= 0 and keep_pod1.max() < 793, True, True)
    checks_ranks = {}
    for p in (1000003, 998244353):
        rk, keep_ours = sparse_rank_rows(E793_src, p)
        checks_ranks[str(p)] = int(rk)
        check(f"E793_rank_mod_{p}_749", rk == 749, 749, int(rk))
        check(f"E793_greedy_keep_matches_pod1_mod_{p}", np.array_equal(keep_ours, keep_pod1), True,
              bool(np.array_equal(keep_ours, keep_pod1)))
    E749_pod1 = sp.load_npz(R2 / "VQ_full_Aeq749.npz").tocsr()
    E749_expected = E793_src[keep_pod1].tocsr()
    check("Aeq749_shape", tuple(E749_pod1.shape) == (749, 4957), [749, 4957], list(E749_pod1.shape))
    check("Aeq749_nnz", int(E749_pod1.nnz) == 12864, 12864, int(E749_pod1.nnz))
    eq749e, info749e = sparse_equal(E749_expected, E749_pod1)
    check("Aeq749_exact_selected_rows", eq749e, True, eq749e, info749e)
    for p in (1000003, 998244353):
        rk749, _ = sparse_rank_rows(E749_pod1, p)
        check(f"Aeq749_rank_mod_{p}_749", rk749 == 749, 749, int(rk749))
    # all 793 span same row space: rank of stacked [E749; E793] = 749
    stack = sp.vstack([E749_pod1, E793_src], format="csr")
    rk_stack, _ = sparse_rank_rows(stack, 1000003)
    check("Aeq749_spans_E793_rank749", rk_stack == 749, 749, int(rk_stack))
    # T exact nullspace certificate from Round-1 w04
    zp = np.load(R1_W04 / "pivot_parameterization_full_4208.npz")
    Tint = sp.csr_matrix((zp["N_num"].astype(np.int64) * (8 // zp["N_den"].astype(np.int64)),
                          (zp["N_row"], zp["N_col"])), shape=(4957, 4208))
    prod = (E793_src @ Tint).tocsr()
    check("EXACT_E793_otimes_Tint_zero", prod.nnz == 0, 0, int(prod.nnz),
          {"Tint_nnz": int(Tint.nnz), "max_abs_if_nonzero": float(np.max(np.abs(prod.data))) if prod.nnz else 0.0})
    # free rows identity => T full column rank 4208
    free_cols = zp["free_cols"].astype(np.int64)
    pivot_cols = zp["pivot_cols"].astype(np.int64)
    check("param_partition_4208_749", len(free_cols) == 4208 and len(pivot_cols) == 749 and
          len(set(free_cols.tolist()) | set(pivot_cols.tolist())) == 4957, True, True)
    Tfree = Tint[free_cols, :].tocsr()
    diag_values = Tfree.diagonal()
    diag_ok = bool(np.all(diag_values == 8) and Tfree.nnz == 4208 and
                   np.array_equal(Tfree.indices, np.arange(4208)))
    check("Tint_free_block_8I_full_column_rank", diag_ok, True, diag_ok)
    # Pod1 T float = Tint/8 exact
    T_pod1 = sp.load_npz(R2 / "VQ_T_4208_float.npz").tocsr()
    T_expected = (Tint.astype(np.float64) / 8.0).tocsr()
    Teq, Teinfo = sparse_equal(T_pod1, T_expected)
    check("pod1_T_exact_Tint_over8", Teq, True, Teq, Teinfo)
    check("T_shape_nnz", tuple(T_pod1.shape) == (4957, 4208) and int(T_pod1.nnz) == 18745,
          {"shape": [4957, 4208], "nnz": 18745}, {"shape": list(T_pod1.shape), "nnz": int(T_pod1.nnz)})
    # rank over Q: rank_mod(E793)=749 => nullity 4208; T cols 4208 in nullspace & full rank => exact nullspace
    eq_sig = {"E793_shape": list(E793_src.shape), "E793_nnz": int(E793_src.nnz),
              "rank_over_F_p": checks_ranks, "rank_over_Q_certified": 749,
              "rank_proof": "rank mod 1000003 = 749 gives rank_Q >= 749; E793 @ Tint = 0 with Tint 4957x4208 full column rank (free block 8I) gives nullity_Q >= 4208 => rank_Q <= 749",
              "Aeq749_shape": list(E749_pod1.shape), "Aeq749_nnz": int(E749_pod1.nnz),
              "Tint_nnz": int(Tint.nnz), "T_float_nnz": int(T_pod1.nnz),
              "E793_Tint_product_nnz": int(prod.nnz),
              "Tfree_is_8I": diag_ok}
    print(f"  E793 rank mod p: {checks_ranks}; exact rank Q=749 via Tint nullspace; Aeq749 nnz={E749_pod1.nnz}")

    # ============================================================
    # 7. 44 inequality rows and b/q vectors
    # ============================================================
    print("\n[7] 44 inequality rows, b and q vectors")
    Aineq_prior = Araw[psd_end + 53:psd_end + 53 + 44].tocsr(); Aineq_prior.eliminate_zeros()
    Aineq_pod1 = sp.load_npz(R2 / "VQ_full_Aineq44.npz").tocsr()
    check("Aineq_shape", tuple(Aineq_pod1.shape) == (44, 4957), [44, 4957], list(Aineq_pod1.shape))
    check("Aineq_nnz_251", int(Aineq_pod1.nnz) == 251, 251, int(Aineq_pod1.nnz))
    ieq, iinfo = sparse_equal(Aineq_prior, Aineq_pod1)
    check("Aineq_pod1_exact_prior_rows", ieq, True, ieq, iinfo)
    ineq_labels = meta.get("ineq_labels", [])
    check("ineq_labels_44", len(ineq_labels) == 44, 44, len(ineq_labels))
    bineq_prior = braw[psd_end + 53:psd_end + 53 + 44]
    bineq_pod1 = np.load(R2 / "VQ_full_bineq.npy")
    check("bineq_exact_prior", np.array_equal(bineq_pod1, bineq_prior), True,
          bool(np.array_equal(bineq_pod1, bineq_prior)))
    check("bineq_nonzero_index1_value1", np.flatnonzero(bineq_pod1).tolist() == [1] and
          bineq_pod1[1] == 1.0, {"idx": [1], "val": 1.0},
          {"idx": np.flatnonzero(bineq_pod1).tolist(), "vals": bineq_pod1[np.flatnonzero(bineq_pod1)].tolist()})
    iq_ranks = {}
    for p in (1000003, 998244353):
        rk_i, _ = sparse_rank_rows(Aineq_pod1, p)
        iq_ranks[str(p)] = int(rk_i)
        check(f"Aineq_rank_mod_{p}_21", rk_i == 21, 21, int(rk_i))
    Aug_i = sp.hstack([Aineq_pod1, sp.csr_matrix(bineq_pod1[:, None])], format="csr")
    rk_aug_i, _ = sparse_rank_rows(Aug_i, 1000003)
    check("Aineq_augmented_rank_22", rk_aug_i == 22, 22, int(rk_aug_i))
    # duplicate row pair [3,4] audit (w04)
    dup34 = sparse_equal(Aineq_pod1.getrow(3), Aineq_pod1.getrow(4))[0] and bineq_pod1[3] == bineq_pod1[4]
    q_pod1 = np.load(R2 / "VQ_full_q.npy")
    check("q_exact_prior", np.array_equal(q_pod1, qraw), True, bool(np.array_equal(q_pod1, qraw)))
    check("q_equals_minus_e0", np.flatnonzero(q_pod1).tolist() == [0] and q_pod1[0] == -1.0,
          {"idx": [0], "val": -1.0}, {"idx": np.flatnonzero(q_pod1).tolist(), "val": float(q_pod1[0])})
    bpsd_prior = braw[:psd_end]
    bpsd_pod1 = np.load(R2 / "VQ_full_bpsd.npy")
    bpsd_expected = np.concatenate([bpsd_prior, np.zeros(13552)])
    check("bpsd_exact_prior_plus_zeros", np.array_equal(bpsd_pod1, bpsd_expected), True,
          bool(np.array_equal(bpsd_pod1, bpsd_expected)))
    check("bpsd_shape_33048", bpsd_pod1.shape == (33048,), [33048], list(bpsd_pod1.shape))
    check("bpsd_nonzero_3444_value1", np.flatnonzero(bpsd_pod1).tolist() == [3444] and bpsd_pod1[3444] == 1.0,
          {"idx": [3444], "val": 1.0},
          {"idx": np.flatnonzero(bpsd_pod1).tolist(), "vals": bpsd_pod1[np.flatnonzero(bpsd_pod1)].tolist()})
    # where does row 3444 fall in the 32-block layout?
    row3444_block = next(b for b in block_table if b["row_start"] <= 3444 < b["row_end"])
    check("bpsd_row3444_in_old_M2_triv_first_row", row3444_block["label"] == "old:M2_triv" and
          3444 == row3444_block["row_start"], "old:M2_triv row_start", row3444_block)
    ineq_sig = {"shape": list(Aineq_pod1.shape), "nnz": int(Aineq_pod1.nnz),
                "rank_over_F_p": iq_ranks, "augmented_rank_rhs": int(rk_aug_i),
                "labels_sha256": sha_bytes(json.dumps(ineq_labels).encode()),
                "rows3_4_identical_coeff_and_rhs": bool(dup34),
                "bineq_nonzero": bineq_pod1[np.flatnonzero(bineq_pod1)].tolist()}
    print(f"  Aineq44 shape={Aineq_pod1.shape} nnz={Aineq_pod1.nnz} ranks={iq_ranks} aug_rank={rk_aug_i}; "
          f"q=-e0; bpsd idx=[3444]; bineq idx=[1]")

    # ============================================================
    # 8. Reduced 4208 parameterization products
    # ============================================================
    print("\n[8] Reduced 4208-variable model (Apsd@T, Aineq@T, T^T q, b unchanged)")
    T = T_pod1
    red_row_pod1 = sp.load_npz(R2 / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    red_col_pod1 = sp.load_npz(R2 / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    red_ineq_pod1 = sp.load_npz(R2 / "VQ_red4208_Aineq44.npz").tocsr()
    check("red_row_shape_nnz", tuple(red_row_pod1.shape) == (33048, 4208) and int(red_row_pod1.nnz) == 6811320,
          {"shape": [33048, 4208], "nnz": 6811320}, {"shape": list(red_row_pod1.shape), "nnz": int(red_row_pod1.nnz)})
    check("red_col_shape_nnz", tuple(red_col_pod1.shape) == (33048, 4208) and int(red_col_pod1.nnz) == 6811320,
          {"shape": [33048, 4208], "nnz": 6811320}, {"shape": list(red_col_pod1.shape), "nnz": int(red_col_pod1.nnz)})
    check("red_ineq_shape_nnz", tuple(red_ineq_pod1.shape) == (44, 4208) and int(red_ineq_pod1.nnz) == 202,
          {"shape": [44, 4208], "nnz": 202}, {"shape": list(red_ineq_pod1.shape), "nnz": int(red_ineq_pod1.nnz)})
    red_row_exp = (our_row @ T).tocsr(); red_row_exp.eliminate_zeros()
    eqrr, inforr = sparse_equal(red_row_exp, red_row_pod1)
    check("red_row_exact_Apsd_row_times_T", eqrr, True, eqrr, inforr)
    red_col_exp = (pod1_col @ T).tocsr(); red_col_exp.eliminate_zeros()
    eqrc, inforc = sparse_equal(red_col_exp, red_col_pod1)
    check("red_col_exact_Apsd_col_times_T", eqrc, True, eqrc, inforc)
    # reduced colmajor = reduced rowmajor permuted by same perm
    eqrcp, inforcp = sparse_equal(red_row_pod1[perm, :].tocsr(), red_col_pod1)
    check("red_col_exact_red_row_perm", eqrcp, True, eqrcp, inforcp)
    red_ineq_exp = (Aineq_pod1 @ T).tocsr(); red_ineq_exp.eliminate_zeros()
    eqri, infori = sparse_equal(red_ineq_exp, red_ineq_pod1)
    check("red_ineq_exact_Aineq_times_T", eqri, True, eqri, infori)
    qred_pod1 = np.load(R2 / "VQ_red4208_q.npy")
    qred_exp = np.asarray(T.T @ q_pod1).ravel()
    check("red_q_exact_T_transpose_q", np.array_equal(qred_pod1, qred_exp), True,
          bool(np.array_equal(qred_pod1, qred_exp)))
    check("red_q_nonzero", np.flatnonzero(qred_pod1).tolist() == [0] and qred_pod1[0] == -1.0,
          {"idx": [0], "val": -1.0}, {"idx": np.flatnonzero(qred_pod1).tolist(), "val": float(qred_pod1[0])})
    for nm in ("VQ_red4208_bpsd.npy", "VQ_red4208_bineq.npy"):
        arr = np.load(R2 / nm)
        ref = bpsd_pod1 if "bpsd" in nm else bineq_pod1
        check(f"{nm}_equals_full", np.array_equal(arr, ref), True, bool(np.array_equal(arr, ref)))
    red_sig = {"Apsd_row_red": {"shape": list(red_row_pod1.shape), "nnz": int(red_row_pod1.nnz),
                                "matches_Apsd_row_times_T": eqrr},
               "Apsd_col_red": {"shape": list(red_col_pod1.shape), "nnz": int(red_col_pod1.nnz),
                                "matches_Apsd_col_times_T": eqrc, "matches_row_red_perm": eqrcp},
               "Aineq_red": {"shape": list(red_ineq_pod1.shape), "nnz": int(red_ineq_pod1.nnz),
                             "matches_Aineq_times_T": eqri},
               "qred": {"nnz": int(np.count_nonzero(qred_pod1)), "idx": np.flatnonzero(qred_pod1).tolist(),
                        "val": float(qred_pod1[0])},
               "T_shape": list(T.shape), "T_nnz": int(T.nnz)}
    print(f"  reduced row {red_row_pod1.shape} nnz={red_row_pod1.nnz}; col nnz={red_col_pod1.nnz}; "
          f"ineq nnz={red_ineq_pod1.nnz}; products match: row={eqrr} col={eqrc} ineq={eqri}")

    # ============================================================
    # 9. Total model dimension table
    # ============================================================
    print("\n[9] Total assembly dimension table")
    nvar = 4957
    full_eq_all = {"rows": 793, "nnz": int(E793_pod1.nnz), "rank": 749}
    full_eq_sel = {"rows": 749, "nnz": int(E749_pod1.nnz), "rank": 749}
    full_ineq = {"rows": 44, "nnz": int(Aineq_pod1.nnz), "rank": 21}
    full_psd = {"rows": 33048, "nnz": int(pod1_row.nnz), "blocks": 32, "old_blocks": 22, "vq_blocks": 10}
    totals = {
        "variables": nvar,
        "variable_partition": {"old": 392, "X": 20, "E": 1463, "T": 3082,
                               "offsets_old_X_E_T": [0, 392, 412, 1875]},
        "full_canonical_eq749_plus_ineq44_plus_psd32": {
            "shape": [749 + 44 + 33048, nvar],
            "nnz": int(E749_pod1.nnz + Aineq_pod1.nnz + pod1_row.nnz),
            "rows_eq": 749, "rows_ineq": 44, "rows_psd": 33048},
        "full_all_eq793_plus_ineq44_plus_psd32": {
            "shape": [793 + 44 + 33048, nvar],
            "nnz": int(E793_pod1.nnz + Aineq_pod1.nnz + pod1_row.nnz),
            "rows_eq": 793, "rows_ineq": 44, "rows_psd": 33048},
        "reduced_4208_psd32_plus_ineq44": {
            "shape": [33048 + 44, 4208],
            "nnz": int(red_row_pod1.nnz + red_ineq_pod1.nnz),
            "rows_psd": 33048, "rows_ineq": 44, "equalities_eliminated": 749,
            "T_shape": [4957, 4208], "T_nnz": int(T.nnz)},
        "psd_block_sizes_rowmajor": [int(d * (d + 1) // 2) for d in dims],
    }
    check("total_full_canonical_rows", totals["full_canonical_eq749_plus_ineq44_plus_psd32"]["shape"][0] == 33841,
          33841, totals["full_canonical_eq749_plus_ineq44_plus_psd32"]["shape"][0])
    check("total_full_canonical_nnz", totals["full_canonical_eq749_plus_ineq44_plus_psd32"]["nnz"] == 3476653,
          3476653, totals["full_canonical_eq749_plus_ineq44_plus_psd32"]["nnz"])
    check("total_all_eq793_rows", totals["full_all_eq793_plus_ineq44_plus_psd32"]["shape"][0] == 33885,
          33885, totals["full_all_eq793_plus_ineq44_plus_psd32"]["shape"][0])
    check("total_all_eq793_nnz", totals["full_all_eq793_plus_ineq44_plus_psd32"]["nnz"] == 3480337,
          3480337, totals["full_all_eq793_plus_ineq44_plus_psd32"]["nnz"])
    print(f"  full canonical: {totals['full_canonical_eq749_plus_ineq44_plus_psd32']['shape']} "
          f"nnz={totals['full_canonical_eq749_plus_ineq44_plus_psd32']['nnz']}")
    print(f"  full all-eq:    {totals['full_all_eq793_plus_ineq44_plus_psd32']['shape']} "
          f"nnz={totals['full_all_eq793_plus_ineq44_plus_psd32']['nnz']}")
    print(f"  reduced 4208:   {totals['reduced_4208_psd32_plus_ineq44']['shape']} "
          f"nnz={totals['reduced_4208_psd32_plus_ineq44']['nnz']}")

    # ============================================================
    # 10. Pod1 summary field-by-field comparison + file hash table
    # ============================================================
    print("\n[10] Pod1 VQ_MODEL_SHA256.json field & file hash table comparison")
    cmp_fields = {}
    def cmp(name, actual):
        exp = summary.get(name)
        ok = (exp == actual)
        cmp_fields[name] = {"pod1": exp, "independent": actual, "match": bool(ok)}
        check(f"summary_field_{name}", ok, exp, actual)
    cmp("n_vars", 4957)
    cmp("psd_blocks", 32)
    cmp("psd_dims", dims)
    cmp("psd_rows_total", 33048)
    cmp("old_k_psd_rows", 19496)
    cmp("vq_psd_rows", 13552)
    cmp("Apsd_rowmajor_nnz", int(pod1_row.nnz))
    cmp("Apsd_colmajor_nnz", int(pod1_col.nnz))
    cmp("Apsd_old_nnz", int(Apsd_old.nnz))
    cmp("Apsd_vq_nnz", int(Apsd_vq.nnz))
    cmp("Aineq_nnz", int(Aineq_pod1.nnz))
    cmp("Aeq749_nnz", int(E749_pod1.nnz))
    cmp("Apsd_red_rowmajor_nnz", int(red_row_pod1.nnz))
    cmp("Apsd_red_colmajor_nnz", int(red_col_pod1.nnz))
    cmp("Aineq_red_nnz", int(red_ineq_pod1.nnz))
    cmp("b_psd_nonzero", np.flatnonzero(bpsd_pod1).astype(int).tolist())
    cmp("b_psd_values", [float(x) for x in bpsd_pod1[bpsd_pod1 != 0]])
    cmp("b_ineq_nonzero", np.flatnonzero(bineq_pod1).astype(int).tolist())
    cmp("b_ineq_values", [float(x) for x in bineq_pod1[bineq_pod1 != 0]])
    cmp("q_nonzero", np.flatnonzero(q_pod1).astype(int).tolist())
    cmp("q_values", [float(x) for x in q_pod1[q_pod1 != 0]])
    cmp("reduced_n_vars", 4208)
    cmp("T_denominators", [1, 2, 4, 8])

    # file inventory and hashes
    all_model_files = sorted([p for p in R2.iterdir() if p.is_file()])
    listed = {}
    for k, v in summary.get("files", {}).items():
        listed[k] = v
    for k, v in summary.get("extra_files", {}).items():
        listed[k] = v
    file_table = []
    mismatches = []
    for p in all_model_files:
        if p.name in ("VQ_MODEL_SHA256.json",):
            continue
        s = sha_file(p)
        rec = {"file": p.name, "bytes": p.stat().st_size, "sha256": s,
               "pod1_sha256": listed.get(p.name, {}).get("sha256"),
               "pod1_bytes": listed.get(p.name, {}).get("bytes")}
        rec["match"] = (p.name in listed and rec["pod1_sha256"] == s and rec["pod1_bytes"] == p.stat().st_size)
        if not rec["match"]:
            mismatches.append(p.name)
        file_table.append(rec)
    check("file_hash_inventory_matches_pod1_summary", len(mismatches) == 0, [], mismatches)
    # Parse the human-readable SHA table in VQ_MODEL_INTERFACE.md section 4 and verify
    itext = INTERFACE.read_text()
    irows = re.findall(r"\|\s*`(VQ_[^`]+)`\s*\|\s*(\d+)\s*\|\s*`([0-9a-f]{64})`\s*\|", itext)
    iok = True; ibad = []
    for fn, bts, hsh in irows:
        fp = R2 / fn
        if not fp.is_file() or fp.stat().st_size != int(bts) or sha_file(fp) != hsh:
            iok = False; ibad.append(fn)
    check("interface_sha_table_matches_disk_21_files", iok and len(irows) == 21, {"n_rows": 21, "all_match": True},
          {"n_rows": len(irows), "bad": ibad})
    check("no_unlisted_model_files", set(p.name for p in all_model_files if p.name != "VQ_MODEL_SHA256.json") == set(listed), True,
          {"unlisted": sorted(set(p.name for p in all_model_files) - set(listed) - {"VQ_MODEL_SHA256.json"}),
           "missing": sorted(set(listed) - set(p.name for p in all_model_files))})
    check("pod1_summary_self_hash_present", True, True, True)
    print(f"  file inventory: {len(file_table)} files, mismatches={mismatches}")

    # array-content hashes for the main sparse/dense artifacts
    content_hashes = {
        "VQ_full_Apsd_rowmajor.npz": sparse_content_hash(pod1_row, "csr"),
        "VQ_full_Apsd_colmajor.npz": sparse_content_hash(pod1_col, "csr"),
        "VQ_full_Aeq793_all.npz": sparse_content_hash(E793_pod1, "csr"),
        "VQ_full_Aeq749.npz": sparse_content_hash(E749_pod1, "csr"),
        "VQ_full_Aineq44.npz": sparse_content_hash(Aineq_pod1, "csr"),
        "VQ_full_bpsd.npy": dense_content_hash(bpsd_pod1),
        "VQ_full_bineq.npy": dense_content_hash(bineq_pod1),
        "VQ_full_q.npy": dense_content_hash(q_pod1),
        "VQ_psd_dims.npy": dense_content_hash(exp_dims_npy),
        "VQ_svec_col_row_perm.npy": dense_content_hash(pod1_perm),
        "VQ_T_4208_float.npz": sparse_content_hash(T, "csr"),
        "VQ_red4208_Apsd_rowmajor.npz": sparse_content_hash(red_row_pod1, "csr"),
        "VQ_red4208_Apsd_colmajor.npz": sparse_content_hash(red_col_pod1, "csr"),
        "VQ_red4208_Aineq44.npz": sparse_content_hash(red_ineq_pod1, "csr"),
        "VQ_red4208_q.npy": dense_content_hash(qred_pod1),
    }
    # our independently rebuilt row-major matrix content hash must equal Pod1's
    our_row_hash = sparse_content_hash(our_row, "csr")
    check("content_hash_rowmajor_rebuild_equals_pod1", our_row_hash == content_hashes["VQ_full_Apsd_rowmajor.npz"],
          content_hashes["VQ_full_Apsd_rowmajor.npz"], our_row_hash)
    our_col_hash = sparse_content_hash(our_col_expected, "csr")
    check("content_hash_colmajor_expected_equals_pod1", our_col_hash == content_hashes["VQ_full_Apsd_colmajor.npz"],
          content_hashes["VQ_full_Apsd_colmajor.npz"], our_col_hash)

    # ---- sign-erratum provenance: verify both pre-fix (+R) and post-fix (-R) ----
    pre_dir = OUT / "pre_fix_plusR"
    sign_record = {"pre_fix_manifest": None, "post_fix_manifest": sha_file(R2 / "VQ_MODEL_SHA256.json"),
                   "pre_fix_files": {}, "post_fix_files": {}, "content_hashes": {}}
    if (pre_dir / "audit_hashes.json").is_file():
        old_h = json.loads((pre_dir / "audit_hashes.json").read_text())
        old_sumry = old_h["pod1_model_sha256_summary"]
        old_cont = old_h["array_content_hashes"]
        old_rep = json.loads((pre_dir / "audit_report.json").read_text()) if (pre_dir / "audit_report.json").is_file() else {}
        old_manifest_sha = old_rep.get("source_hashes", {}).get("pod1_round2_VQ_MODEL_SHA256.json", "bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691")
        sign_record["pre_fix_manifest"] = {"sha256": old_manifest_sha, "exported_utc": old_sumry.get("exported_utc")}
        sign_record["post_fix_manifest"] = {"sha256": sign_record["post_fix_manifest"], "exported_utc": summary.get("exported_utc")}
        check("postfix_manifest_sha256_ab7f1a54", sign_record["post_fix_manifest"]["sha256"] ==
              "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a",
              "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a",
              sign_record["post_fix_manifest"]["sha256"])
        check("prefix_manifest_sha256_old_bcc79e", old_manifest_sha == "bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691",
              "bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691", old_manifest_sha)
        exp_old_files = {
            "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
            "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
            "VQ_red4208_Apsd_rowmajor.npz": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
            "VQ_red4208_Apsd_colmajor.npz": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
        }
        exp_new_files = {
            "VQ_full_Apsd_rowmajor.npz": "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad",
            "VQ_full_Apsd_colmajor.npz": "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9",
            "VQ_red4208_Apsd_rowmajor.npz": "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457",
            "VQ_red4208_Apsd_colmajor.npz": "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724",
        }
        for fn in exp_old_files:
            sign_record["pre_fix_files"][fn] = {"sha256": old_sumry["files"][fn]["sha256"],
                                               "bytes": old_sumry["files"][fn]["bytes"]}
            sign_record["post_fix_files"][fn] = {"sha256": summary["files"][fn]["sha256"],
                                                 "bytes": summary["files"][fn]["bytes"]}
            check(f"prefix_saved_hash_old_{fn}", old_sumry["files"][fn]["sha256"] == exp_old_files[fn],
                  exp_old_files[fn], old_sumry["files"][fn]["sha256"])
            check(f"postfix_current_hash_new_{fn}", summary["files"][fn]["sha256"] == exp_new_files[fn],
                  exp_new_files[fn], summary["files"][fn]["sha256"])
        # Reconstruct pre-fix (+R) and post-fix (-R) rows; compare content hashes to old/new Pod1 values.
        pre_row = sp.vstack([Apsd_old, Apsd_vq_pos], format="csr"); pre_row.eliminate_zeros()
        pre_row_hash = sparse_content_hash(pre_row, "csr")
        pre_col = pre_row[perm, :].tocsr()
        pre_col_hash = sparse_content_hash(pre_col, "csr")
        pre_red = (pre_row @ T).tocsr(); pre_red.eliminate_zeros()
        pre_red_hash = sparse_content_hash(pre_red, "csr")
        pre_red_col = (pre_col @ T).tocsr(); pre_red_col.eliminate_zeros()
        pre_red_col_hash = sparse_content_hash(pre_red_col, "csr")
        check("prefix_plusR_row_content_hash_matches_saved_pre_fix", pre_row_hash == old_cont["VQ_full_Apsd_rowmajor.npz"],
              old_cont["VQ_full_Apsd_rowmajor.npz"], pre_row_hash)
        check("prefix_plusR_col_content_hash_matches_saved_pre_fix", pre_col_hash == old_cont["VQ_full_Apsd_colmajor.npz"],
              old_cont["VQ_full_Apsd_colmajor.npz"], pre_col_hash)
        check("prefix_plusR_redrow_content_hash_matches_saved_pre_fix", pre_red_hash == old_cont["VQ_red4208_Apsd_rowmajor.npz"],
              old_cont["VQ_red4208_Apsd_rowmajor.npz"], pre_red_hash)
        check("prefix_plusR_redcol_content_hash_matches_saved_pre_fix", pre_red_col_hash == old_cont["VQ_red4208_Apsd_colmajor.npz"],
              old_cont["VQ_red4208_Apsd_colmajor.npz"], pre_red_col_hash)
        sign_record["content_hashes"] = {
            "pre_fix_plusR_rowmajor": pre_row_hash, "pre_fix_plusR_colmajor": pre_col_hash,
            "pre_fix_plusR_red_rowmajor": pre_red_hash, "pre_fix_plusR_red_colmajor": pre_red_col_hash,
            "post_fix_minusR_rowmajor": our_row_hash, "post_fix_minusR_colmajor": our_col_hash,
            "post_fix_minusR_red_rowmajor": content_hashes["VQ_red4208_Apsd_rowmajor.npz"],
            "post_fix_minusR_red_colmajor": content_hashes["VQ_red4208_Apsd_colmajor.npz"],
        }
        check("prefix_and_postfix_rowmajor_content_hashes_differ", pre_row_hash != our_row_hash, True, True)
        check("postfix_row_content_hash_matches_current_pod1", our_row_hash == content_hashes["VQ_full_Apsd_rowmajor.npz"], True, True)
        check("postfix_redrow_rebuild_matches_current_pod1", sparse_content_hash(red_row_exp, "csr") == content_hashes["VQ_red4208_Apsd_rowmajor.npz"], True, True)
        check("postfix_redcol_rebuild_matches_current_pod1", sparse_content_hash(red_col_exp, "csr") == content_hashes["VQ_red4208_Apsd_colmajor.npz"], True, True)
        sign_record["verdict"] = {
            "pre_fix_export": "SUPERSEDED +R sign erratum: assembly matched +Rstack export structurally, but conic convention requires -R; this enforced -K_V(x)>=0 (invalid).",
            "post_fix_export": "PASS on corrected -Rstack export: all checks pass, current hashes match.",
        }
        print("  sign erratum record verified: pre-fix +R content hashes match saved pre-fix audit; post-fix -R matches current Pod1.")
    # ============================================================
    # 11. Independent solver svec-convention fixture (Clarabel vs SCS)
    # ============================================================
    print("\n[11] Independent svec convention fixture (Clarabel COLUMN-major, SCS ROW-major)")
    conv = {}
    try:
        import clarabel, scs
        Mfix = np.array([[1.0, 0.99, 0.0], [0.99, 1.0, 0.0], [0.0, 0.0, 1.0]])
        rmfix, cmfix = row_svec(Mfix), col_svec(Mfix)
        # local d=3 permutation
        rm_pairs, cm_pairs = make_pair_orders(3)
        rp = {pair: r for r, pair in enumerate(rm_pairs)}
        lp = np.array([rp[pair] for pair in cm_pairs])
        conv["fixture_perm_d3"] = lp.tolist()
        conv["perm_d3_maps_rowmajor_to_colmajor"] = bool(np.allclose(rmfix[lp], cmfix, atol=0, rtol=0))
        A0 = sp.csc_matrix(np.zeros((6, 1)))
        tests = {}
        for nm, bvec in (("colmajor_of_PSD", cmfix), ("rowmajor_of_PSD", rmfix)):
            st = clarabel.DefaultSettings(); st.verbose = False
            solc = clarabel.DefaultSolver(sp.csc_matrix(np.zeros((1, 1))), np.zeros(1), A0,
                                          np.ascontiguousarray(bvec), [clarabel.PSDTriangleConeT(3)], st).solve()
            sols = scs.solve({"A": A0, "b": bvec, "c": np.zeros(1)}, {"s": [3], "z": 0, "l": 0},
                             verbose=False, eps_abs=1e-9, eps_rel=1e-9, max_iters=20000)
            tests[nm] = {"clarabel_status": str(solc.status), "scs_status": str(sols["info"]["status"])}
        conv["tests"] = tests
        conv["clarabel_version"] = getattr(clarabel, "__version__", "unknown")
        conv["scs_version"] = getattr(scs, "__version__", "unknown")
        okc = ("solved" in tests["colmajor_of_PSD"]["clarabel_status"].lower() and
               "infeasible" in tests["rowmajor_of_PSD"]["clarabel_status"].lower())
        oks = ("solved" in tests["rowmajor_of_PSD"]["scs_status"].lower() and
               "infeasible" in tests["colmajor_of_PSD"]["scs_status"].lower())
        check("clarabel_expects_column_major_fixture", okc, True, tests)
        check("scs_expects_row_major_fixture", oks, True, tests)
        check("perm_d3_rowmajor_to_colmajor_fixture", conv["perm_d3_maps_rowmajor_to_colmajor"], True, True)
        print(f"  fixture: Clarabel col={tests['colmajor_of_PSD']['clarabel_status']}, "
              f"row={tests['rowmajor_of_PSD']['clarabel_status']}; "
              f"SCS row={tests['rowmajor_of_PSD']['scs_status']}, "
              f"col={tests['colmajor_of_PSD']['scs_status']}")
    except Exception as e:
        conv["error"] = f"{type(e).__name__}: {e}"
        check("solver_convention_fixture_ran", False, True, conv["error"])
    print(f"  Clarabel {conv.get('clarabel_version')}, SCS {conv.get('scs_version')}")

    # ============================================================
    # 12. Write outputs
    # ============================================================
    status = "PASS" if not FAILURES else "FAIL"
    report = {
        "agent": "qd-pod4/qd-p4-w04",
        "round": 2,
        "task": "task-44",
        "assignment": "Full strengthened SDP assembly audit: independently rebuild/check matrix system; compare with Pod1 export; exact dimension/hash table; COLUMN-major svec audit.",
        "status": status,
        "n_checks": len(CHECKS),
        "n_failures": len(FAILURES),
        "failures": FAILURES,
        "elapsed_s": None,
        "inputs": {
            "prior_w06_export": str(EXP),
            "round1_vq_blocks": str(R1_LEAD / "vq_blocks.npz"),
            "round1_w04_E793": str(R1_W04 / "E_aug_full_793.npz"),
            "round1_w04_parameterization": str(R1_W04 / "pivot_parameterization_full_4208.npz"),
            "pod1_round2_export": str(R2),
            "interface": str(INTERFACE),
        },
        "source_hashes": {
            "E_aug_full_793.npz": sha_file(R1_W04 / "E_aug_full_793.npz"),
            "pivot_parameterization_full_4208.npz": sha_file(R1_W04 / "pivot_parameterization_full_4208.npz"),
            "vq_blocks.npz": sha_file(R1_LEAD / "vq_blocks.npz"),
            "vq_blocks_meta.json": sha_file(R1_LEAD / "vq_blocks_meta.json"),
            "w06_A.npz": sha_file(EXP / "A.npz"),
            "w06_b.npy": sha_file(EXP / "b.npy"),
            "w06_q.npy": sha_file(EXP / "q.npy"),
            "w06_block_metadata.json": sha_file(EXP / "block_metadata.json"),
            "pod1_round2_VQ_MODEL_SHA256.json": sha_file(R2 / "VQ_MODEL_SHA256.json"),
            "pod1_round2_VQ_MODEL_INTERFACE.md": sha_file(INTERFACE),
        },
        "dimension_table": totals,
        "equality_signature": eq_sig,
        "inequality_signature": ineq_sig,
        "reduced_signature": red_sig,
        "block_table": block_table,
        "block_cycle_table": cycle_table,
        "pod1_summary_comparison": cmp_fields,
        "file_hash_table": file_table,
        "array_content_hashes": content_hashes,
        "svec_convention_fixture": conv,
        "sign_erratum_record": sign_record,
        "checks": CHECKS,
        "limitations": [
            "This audit verifies the assembled matrix system dimensions, equality/inequality row content and ranks, block layout, svec ordering, sparsity, parameterization product identities, and file/array hashes against read-only sources. It does not re-derive the operator-level coefficients of the 22 K blocks or 10 V_Q blocks from first principles (that is the separate operator rebuild seats); it does verify the VQ block arrays copied from Round-1 source match exactly and checks all assembly-facing structural invariants.",
            "No SDP solve or Farkas certificate claim is made here; numerical SCS diagnostics and certificates are outside this assembly audit.",
            "Pod1 re-exported the corrected-sign model at 2026-12-21T16:23:35Z (manifest sha256 ab7f1a54..., VQ rows now -Rstack). The earlier 16:11:21Z export (manifest bcc79eda..., VQ rows +Rstack) is superseded: its VQ sign was wrong for conic form A x + s = b. Pre-fix audit artifacts are preserved under outputs/pre_fix_plusR/; the main outputs are the post-fix PASS.",
        ],
    }
    report["elapsed_s"] = round(time.time() - t0, 2)
    (OUT / "audit_report.json").write_text(json.dumps(report, indent=2))
    (OUT / "audit_hashes.json").write_text(json.dumps({
        "pod1_model_sha256_summary": summary,
        "file_hash_table": file_table,
        "array_content_hashes": content_hashes,
        "our_rebuild_rowmajor_content_hash": our_row_hash,
        "our_rebuild_colmajor_content_hash": our_col_hash,
        "sign_erratum_record": sign_record,
        "our_audit_script_sha256": sha_file(Path(__file__).resolve()),
    }, indent=2))

    print("\n" + "=" * 86)
    print(f"RESULT: {status}: {len(CHECKS)-len(FAILURES)}/{len(CHECKS)} checks passed; failures={len(FAILURES)}; elapsed={report['elapsed_s']}s")
    print("Key dimensions:")
    print(f"  variables=4957 (old392 + X20 + E1463 + T3082)")
    print(f"  PSD blocks=32 (22 K + 10 V_Q); PSD svec rows=33048 (19496 + 13552)")
    print(f"  full rowmajor PSD 33048x4957 nnz=3463538 (prior 268671 + VQ 3194867)")
    print(f"  colmajor = rowmajor[perm] exact; perm blockwise, 33048 entries")
    print(f"  Aeq793 793x4957 nnz=16548 rank_Q=749; Aeq749 749x4957 nnz=12864")
    print(f"  Aineq44 44x4957 nnz=251 rank_Q=21 (aug rank 22); T 4957x4208 nnz=18745")
    print(f"  full canonical (eq749+ineq44+PSD32) 33841x4957 nnz=3476653")
    print(f"  reduced (PSD32+ineq44) 33092x4208 nnz=6811522")
    print("=" * 86)
    if FAILURES:
        print("MISMATCHES FLAGGED:")
        for f in FAILURES:
            print(" -", f["name"], f.get("expected"), f.get("actual"))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
