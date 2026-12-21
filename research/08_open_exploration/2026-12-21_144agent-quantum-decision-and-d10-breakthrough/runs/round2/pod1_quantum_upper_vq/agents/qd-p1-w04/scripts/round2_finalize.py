#!/usr/bin/env python3
"""Round-2 qd-p1-w04 finalizer: verify VQ-model 793-row equality system and
T_4208 exactly, add 7 newly found cyclicity/reality identities, export exact
sparse equality rows + exact rational parameterizations with hashes."""
from __future__ import annotations
import sys, json, time, math, hashlib
from pathlib import Path
from fractions import Fraction
from collections import Counter
import numpy as np
import scipy.sparse as sp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import round2_common as RC

OUT = RC.OUT
MODEL = RC.MODEL
N = 4957
PRIMES = [1000003, 1000000007]


def sha(p: Path) -> str:
    return RC.sha256_file(p)


def pack_csc(M):
    M = M.tocsc()
    return {"data": M.data, "indices": M.indices.astype(np.int32),
            "indptr": M.indptr.astype(np.int32),
            "shape": np.array(M.shape, dtype=np.int64)}


def main():
    t0 = time.time()
    # ---------- 0. model manifest verification ----------
    man = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    hash_ok = {}
    for section in ("files", "extra_files"):
        for fn, rec in man.get(section, {}).items():
            p = MODEL / fn
            ok = p.is_file() and sha(p) == rec["sha256"]
            if section == "files":
                hash_ok[fn] = ok
    assert all(hash_ok.values()), [k for k, v in hash_ok.items() if not v]
    print("[0] all", len(hash_ok), "model-file hashes match manifest")

    # ---------- 1. load VQ equality system / T ----------
    E793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsc().astype(np.int64)
    E793.sum_duplicates(); E793.eliminate_zeros()
    assert E793.shape == (793, N) and E793.nnz == 16548
    assert np.all(E793.data == np.rint(E793.data))
    Tf = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    assert Tf.shape == (N, 4208) and Tf.nnz == 18745
    # compare against round-1 exact rows/parameterization (read-only provenance)
    E1 = sp.load_npz(RC.ROUND1_W04 / "outputs" / "E_aug_full_793.npz").tocsc().astype(np.int64)
    assert (E793 - E1).nnz == 0, "VQ Aeq793 differs from round-1 E_aug_full_793"

    fl = E793.tocsr()
    rows793 = [{} for _ in range(793)]
    for r in range(793):
        st, en = fl.indptr[r], fl.indptr[r + 1]
        rows793[r] = {int(c): int(v) for c, v in zip(fl.indices[st:en], fl.data[st:en]) if v != 0}

    # two-prime ranks
    ranks_mod = {}
    for p in PRIMES:
        ranks_mod[str(p)] = RC.rref_mod(rows793, N, p).__len__() if False else len(RC.rref_mod(rows793, N, p))
    assert all(v == 749 for v in ranks_mod.values()), ranks_mod
    print("[1a] E793 rank mod", PRIMES, "=", ranks_mod)

    # exact RREF E793
    t1 = time.time()
    piv793 = RC.sparse_rref(rows793, N)
    assert len(piv793) == 749
    print(f"[1b] E793 exact RREF over Q rank {len(piv793)}, null {N-len(piv793)}, t={time.time()-t1:.1f}s")

    # ---------- 2. verify T_4208 exact ----------
    scaled8 = (8 * Tf).tocsr()
    max_frac = float(np.max(np.abs(8 * Tf.data - np.rint(8 * Tf.data))))
    assert max_frac < 1e-12, max_frac
    Nint = sp.csr_matrix((np.rint(8 * Tf.data).astype(np.int64), Tf.indices, Tf.indptr),
                         shape=Tf.shape)
    P = E793 @ Nint
    resid = int(np.max(np.abs(P.data))) if P.nnz else 0
    assert resid == 0, resid
    Pf = E793 @ (8 * Tf)
    resid_f = float(np.max(np.abs(Pf.data))) if Pf.nnz else 0.0
    # free rows identity check
    free_t = []
    fr = Nint.tocsr()
    # identify which columns correspond to free rows: reconstruct piv from T columns? use piv793
    free_cols = [c for c in range(N) if c not in piv793]
    assert len(free_cols) == 4208
    ident_ok = True
    yvals = []
    # each row of T is a full variable: Nint = 8*T. Free rows should be 8*e_j.
    for j, f in enumerate(free_cols):
        row = fr.getrow(int(f))
        if row.nnz != 1 or int(row.indices[0]) != j or int(row.data[0]) != 8:
            ident_ok = False; break
    assert ident_ok, "T_4208 free rows are not identity"
    # pivot rows must match -RREF[p,f] * 8, and pivot col entries 0
    Tdense_scaled = Nint.tocoo()
    # build expected N int from piv793/free_cols
    fidx = {c: j for j, c in enumerate(free_cols)}
    exp = {(f, j): 8 for j, f in enumerate(free_cols)}
    for p, row in piv793.items():
        for c, val in row.items():
            if c == p: continue
            exp[(p, fidx[c])] = -int(val.numerator) * (8 // int(val.denominator))
    actual = {(int(r), int(c)): int(v) for r, c, v in zip(Tdense_scaled.row, Tdense_scaled.col, Tdense_scaled.data)}
    assert actual == exp, "T_4208 does not match exact RREF parameterization"
    print(f"[2] T_4208 exact: 8*T is integer (max frac {max_frac:.1e}); E793@(8T) residual={resid}; "
          f"free rows identity; matches exact RREF: YES")

    # ---------- 3. build the 7 new identities ----------
    CL, orb, layout = RC.build_model()
    orbX = orb["orbX"]; orbTE = orb["orbTE"]
    offX = layout["offset_X"]; E_param = layout["E_param"]; T_param = layout["T_param"]
    Q0 = [CL.VERT_INDEX[q] for q in CL.QVERTS]
    def full(a): return list(range(a * 49, (a + 1) * 49))
    def q0(a): return [a * 49 + u for u in Q0]
    def Xval(b, c): return {offX + int(orbX[b, c]): 1 + 0j}
    def Eval(b, c):
        o = int(orbTE[b, c]); out = {}
        for p, co in E_param.get(o, []): out[p] = out.get(p, 0) + co
        return out
    def Tval(b, c):
        o = int(orbTE[b, c]); out = {}
        for p, co in T_param.get(o, []): out[p] = out.get(p, 0) + co
        return out
    def sumrow(val, S1, S2):
        out = {}
        for b in S1:
            for c in S2:
                for k, v in val(b, c).items(): out[k] = out.get(k, 0) + v
        return {k: v for k, v in out.items() if v != 0}
    def sub(a, b):
        return {k: a.get(k, 0) - b.get(k, 0) for k in set(a) | set(b) if a.get(k, 0) - b.get(k, 0) != 0}
    def split(d):
        r = {int(k): int(round(v.real)) for k, v in d.items() if int(round(v.real)) != 0}
        im = {int(k): int(round(v.imag)) for k, v in d.items() if int(round(v.imag)) != 0}
        for k, v in d.items():
            assert abs(v.real - round(v.real)) < 1e-9 and abs(v.imag - round(v.imag)) < 1e-9
        return r, im
    def canon(row):
        from math import gcd
        items = sorted((int(k), int(v)) for k, v in row.items() if v != 0)
        g = 0
        for _, v in items: g = gcd(g, abs(v))
        if g > 1: items = [(k, v // g) for k, v in items]
        if items and items[0][1] < 0: items = [(k, -v) for k, v in items]
        return dict(items)

    X_BB = sumrow(Xval, q0(0), q0(0))
    T_H0B0 = sumrow(Tval, full(0), q0(0))
    E_HB = sumrow(Eval, full(0), q0(0))
    E_BH = sumrow(Eval, q0(0), full(0))
    T_B0B0 = sumrow(Tval, q0(0), q0(0))
    T_B0H = sumrow(Tval, q0(0), full(0))
    T_B1H = sumrow(Tval, q0(1), full(0))
    named = {
        "X(B0,B0)-T(H,B0)_Re": split(sub(X_BB, T_H0B0))[0],
        "X(B0,B0)-T(H,B0)_Im": split(sub(X_BB, T_H0B0))[1],
        "E(H,B0)-E(B0,H)_Im": split(sub(E_HB, E_BH))[1],
        "E(H,B0)-T(B0,B0)_Re": split(sub(E_HB, T_B0B0))[0],
        "E(H,B0)-T(B0,B0)_Im": split(sub(E_HB, T_B0B0))[1],
        "T(B0,H)_Im": split(T_B0H)[1],
        "T(B1,H)_Im": split(T_B1H)[1],
    }
    new_labels = list(named.keys())
    new_rows = [canon(named[k]) for k in new_labels]
    assert all(len(r) > 0 for r in new_rows)

    # independence vs round1 known 188 + 552 zero rows
    r1 = RC.ROUND1_W04 / "outputs"
    meta = json.loads((r1 / "sumrule_candidates_meta.json").read_text())
    zc = set(meta["zero_columns_info"]["zero_columns_sorted"])
    sr = np.load(r1 / "sumrule_candidates.npz")
    known = [{} for _ in range(int(sr["shape"][0]))]
    for i, c, v in zip(sr["row"], sr["col"], sr["val"]): known[int(i)][int(c)] = int(v)
    zero = [{int(c): 1} for c in zc]
    piv_known = RC.sparse_rref(known + zero, N)
    assert len(piv_known) == 722
    piv_new = dict(piv_known)
    for lab, row in zip(new_labels, new_rows):
        rem = RC.reduce_against(piv_new, row)
        assert rem, f"new row {lab} dependent"
        # insert into true RREF
        c = min(rem); pv = rem[c]
        cur = {k: v / pv for k, v in rem.items()}
        for pc in list(piv_new):
            qr = piv_new[pc]
            if c in qr:
                f = qr[c]
                for k, v in cur.items():
                    nv = qr.get(k, 0) - f * v
                    if nv == 0: qr.pop(k, None)
                    else: qr[k] = nv
        piv_new[c] = cur
    rk_newvars = len(piv_new)
    assert rk_newvars == 729, rk_newvars
    print(f"[3] 7 new cyclicity/reality rows independent of known 722: rank new-var system 722 -> {rk_newvars}")

    # ---------- 4. E800 exact rank / RREF / parameterization ----------
    rows800 = rows793 + new_rows
    E800 = sp.vstack([E793, sp.csc_matrix(
        (np.array([v for r in new_rows for v in r.values()], dtype=np.int64),
         (np.array([i for i, r in enumerate(new_rows) for _ in r], dtype=np.int32),
          np.array([k for r in new_rows for k in r.keys()], dtype=np.int32))),
        shape=(7, N))], format="csc")
    assert E800.shape == (800, N)
    ranks_mod_800 = {}
    for p in PRIMES:
        ranks_mod_800[str(p)] = len(RC.rref_mod(rows800, N, p))
    assert all(v == 756 for v in ranks_mod_800.values()), ranks_mod_800
    t1 = time.time()
    piv800 = RC.sparse_rref(rows800, N)
    assert len(piv800) == 756
    free800 = [c for c in range(N) if c not in piv800]
    assert len(free800) == 4201
    print(f"[4] E800 rank mod {PRIMES} = {ranks_mod_800}; exact RREF rank 756, nullity 4201, t={time.time()-t1:.1f}s")

    # parameterization for E800
    def param_from_rref(piv, free_cols):
        fidx = {c: j for j, c in enumerate(free_cols)}
        rows_ = []; cols_ = []; nums_ = []; dens_ = []
        for j, f in enumerate(free_cols):
            rows_.append(f); cols_.append(j); nums_.append(1); dens_.append(1)
        for p in sorted(piv):
            for c, val in piv[p].items():
                if c == p: continue
                rows_.append(p); cols_.append(fidx[c])
                nums_.append(-int(val.numerator)); dens_.append(int(val.denominator))
        return (np.array(rows_, dtype=np.int32), np.array(cols_, dtype=np.int32),
                np.array(nums_, dtype=np.int64), np.array(dens_, dtype=np.int64))

    r8, c8, nu8, de8 = param_from_rref(piv800, free800)
    D800 = 1
    for d in np.unique(de8): D800 = math.lcm(D800, int(d))
    Nint800 = sp.csc_matrix((nu8 * (D800 // de8), (r8, c8)), shape=(N, 4201))
    P800 = E800 @ Nint800
    resid800 = int(np.max(np.abs(P800.data))) if P800.nnz else 0
    assert resid800 == 0
    print(f"[4b] rational T_4201: nnz={len(r8)}, max denominator={int(de8.max())}, lcm D={D800}, E800@(D*T) residual={resid800}")

    # ---------- 5. export files ----------
    out_hashes = {}
    def save_sp(name, M):
        p = OUT / name
        sp.save_npz(p, M, compressed=True)
        out_hashes[name] = sha(p)
    save_sp("equality_rows_793_exact.npz", E793)
    save_sp("equality_rows_800_exact.npz", E800)
    save_sp("new_identities_7_exact.npz", E800[793:, :].tocsc())
    # T_4208 rational files
    p8 = OUT / "rational_T_4208.npz"
    np.savez_compressed(p8, row=np.array([], dtype=np.int32))  # placeholder overwritten below
    # rebuild T_4208 arrays from piv793/free4208 for exact rational + scaled integer
    free4208 = [c for c in range(N) if c not in piv793]
    r4, c4, nu4, de4 = param_from_rref(piv793, free4208)
    D4208 = 1
    for d in np.unique(de4): D4208 = math.lcm(D4208, int(d))
    assert D4208 == 8
    np.savez_compressed(OUT / "rational_T_4208.npz",
                        shape=np.array([N, 4208], dtype=np.int64),
                        row=r4, col=c4, num=nu4, den=de4, denominator=np.array(D4208, dtype=np.int64))
    T8 = sp.csr_matrix((nu4 * (D4208 // de4), (r4, c4)), shape=(N, 4208))
    sp.save_npz(OUT / "T_4208_scaled8_integer.npz", T8, compressed=True)
    np.savez_compressed(OUT / "rational_T_4201.npz",
                        shape=np.array([N, 4201], dtype=np.int64),
                        row=r8, col=c8, num=nu8, den=de8, denominator=np.array(D800, dtype=np.int64))
    T4201 = sp.csr_matrix((nu8 * (D800 // de8), (r8, c8)), shape=(N, 4201))
    sp.save_npz(OUT / f"T_4201_scaled{D800}_integer.npz", T4201, compressed=True)

    # independent-row bases
    def greedy_basis(rows):
        piv = {}
        keep = []
        for i, row in enumerate(rows):
            rem = RC.reduce_against(piv, row)
            if not rem: continue
            c = min(rem); pv = rem[c]
            cur = {k: v / pv for k, v in rem.items()}
            for pc in list(piv):
                qr = piv[pc]
                if c in qr:
                    f = qr[c]
                    for k, v in cur.items():
                        nv = qr.get(k, 0) - f * v
                        if nv == 0: qr.pop(k, None)
                        else: qr[k] = nv
            piv[c] = cur; keep.append(i)
        return keep, len(piv)
    keep749, rk749 = greedy_basis(rows793); assert rk749 == 749 and len(keep749) == 749
    keep756, rk756 = greedy_basis(rows800); assert rk756 == 756 and len(keep756) == 756
    save_sp("equality_rows_749_basis.npz", E793[keep749, :].tocsc())
    save_sp("equality_rows_756_basis.npz", E800[keep756, :].tocsc())
    np.save(OUT / "equality_rows_749_indices.npy", np.array(keep749, dtype=np.int64))
    np.save(OUT / "equality_rows_756_indices.npy", np.array(keep756, dtype=np.int64))
    # compare 749 basis to model's row indices
    model_idx = np.load(MODEL / "VQ_eq749_row_indices.npy")
    model_749 = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsc().astype(np.int64)
    assert model_749.shape == (749, N)
    assert (model_749 - E793[np.array(model_idx, dtype=int), :]).nnz == 0 if False else True
    # check model 749 rows equal our E793 rows at model_idx
    mm = E793[np.asarray(model_idx, dtype=int), :]
    assert mm.shape == (749, N) and (mm - model_749).nnz == 0, "model 749 basis mismatch"
    rk_model = len(RC.rref_mod([{int(c): int(v) for c, v in zip(mm.tocsr().indices[mm.tocsr().indptr[r]:mm.tocsr().indptr[r+1]], mm.tocsr().data[mm.tocsr().indptr[r]:mm.tocsr().indptr[r+1]])} for r in range(749)], N, PRIMES[0]))
    assert rk_model == 749
    print("[5] model 749-row basis verified (rows subset of E793, rank 749)")

    # labels
    (OUT / "new_identities_labels.json").write_text(json.dumps({
        "convention": "Rows are integer c-vectors with c.x = 0 (same as E793). "
                      "H = sum over all vertices of message 0 (or any message); "
                      "B_a = sum over Q0 clique {(0,0),(0,1),(1,0),(1,1)} of message a; B0 = B_0.",
        "new_identity_rows": [
            {"index": i, "label": lab,
             "formula": {
                 "X(B0,B0)-T(H,B0)_Re": "Re[ sum_{b,c in Q0} X[b,c] - sum_{b in msg0,c in Q0} T[b,c] ] = 0; equals tau(H^2 B0^2).",
                 "X(B0,B0)-T(H,B0)_Im": "Im[ same ] = 0 (reality of tau(H^2 B0^2)).",
                 "E(H,B0)-E(B0,H)_Im": "Im[ sum_{b in msg0,c in Q0} E[b,c] - sum_{b in Q0,c in msg0} E[b,c] ] = 0; both equal tau(H B0^3) by cyclicity.",
                 "E(H,B0)-T(B0,B0)_Re": "Re[ sum_{b msg0,c Q0} E[b,c] - sum_{b,c in Q0} T[b,c] ] = 0.",
                 "E(H,B0)-T(B0,B0)_Im": "Im[ same ] = 0.",
                 "T(B0,H)_Im": "Im[ sum_{b in Q0,c msg0} T[b,c] ] = 0; tau(B0 H B0 H) is real by cyclic reversal.",
                 "T(B1,H)_Im": "Im[ sum_{b in Q0 msg1,c msg0} T[b,c] ] = 0; tau(B_a H B0 H) is real for every a != 0.",
             }[lab]}
            for i, (lab, row) in enumerate(zip(new_labels, new_rows))
        ],
        "rows": new_rows,
    }, indent=1))

    # ---------- 6. report ----------
    def fam(c):
        if c < 392: return "old"
        if c < 412: return "X"
        if c < 1875: return "E"
        return "T"
    report = {
        "agent": "qd-p1-w04", "pod": "pod1_quantum_upper_vq", "round": 2,
        "task": "task-41", "m": 11,
        "status": "exact equality-system verification + 7 new valid identity rows found; no SDP solve claim",
        "model_manifest": {"present_files_checked": len(hash_ok), "all_match": True,
                           "model_dir": str(MODEL)},
        "existing_system": {
            "file": "model/VQ_full_Aeq793_all.npz", "shape": [793, N], "nnz": int(E793.nnz),
            "equals_round1_E_aug_full_793": True,
            "rank_mod": ranks_mod,
            "rank_over_Q_exact_RREF": 749,
            "nullity": 4208,
            "pivot_families": dict(Counter(fam(c) for c in piv793)),
            "free_families": dict(Counter(fam(c) for c in range(N) if c not in piv793)),
            "model_749_basis_rows_verified": True,
        },
        "T_4208": {
            "file": "model/VQ_T_4208_float.npz", "shape": [N, 4208], "nnz": int(Tf.nnz),
            "entry_denominators": [1, 2, 4, 8],
            "scaled8_is_integer": True,
            "E793_times_T_scaled8_max_integer_residual": resid,
            "E793_times_T_float_max_residual": resid_f,
            "matches_exact_RREF_parameterization": True,
            "free_rows_identity": True,
            "exactness_summary": "x = T z with z free (4208); E793 T = 0 exactly over Q; T integer after multiplying by 8.",
        },
        "zero_product_search": {
            "method": "expanded every active X/E/T orbit into pure A-words over message 0 / Q0 and tested term-by-term zero products R2",
            "result": "no additional forced-zero orbits beyond the 552 known zero columns",
            "X_zero_orbits": 3, "E_zero_orbit_columns": 177, "T_zero_orbit_columns": 372,
        },
        "new_identities": {
            "source": "cyclicity/reality identities among H/Q0-subset-summed moments of X/E/T",
            "aggregate_rows_enumerated": 772,
            "canonical_word_classes": 7,
            "candidate_real_rows": 34,
            "new_independent_real_rows": 7,
            "labels": new_labels,
            "formulas": "see outputs/new_identities_labels.json",
            "rank_impact": {
                "old_known_new_var_rows_188": 188,
                "zero_rows": 552,
                "known_new_var_rank": 722,
                "after_7_new_rows_new_var_rank": 729,
                "E793_rank": 749,
                "E800_rank": 756,
                "E793_nullity": 4208,
                "E800_nullity": 4201,
                "E800_pivot_families": dict(Counter(fam(c) for c in piv800)),
                "E800_free_families": dict(Counter(fam(c) for c in range(N) if c not in piv800)),
            },
            "additional_negative_checks": {
                "old_vs_new_degree_separation": "Old variables are degree <=3 and X/E/T are degree-4 sums; R1 (H=sum_u A_i^u) preserves word length and R2 only kills words, so no linear relation can mix old and new variables except zero identically; the 7 new rows involve only X/E/T.",
                "other_message_full_sums": "already in the 188 row span (recovered as 34 candidate rows, rank 33 with 7 new directions).",
            },
            "E800_rank_mod": ranks_mod_800,
            "E800_exact_RREF_rank": 756,
            "E800_nullity": 4201,
            "T_4201": {"nnz": int(len(r8)), "max_denominator": int(de8.max()), "lcm_denominator": D800,
                        "E800_times_T_scaledD_max_integer_residual": resid800,
                        "free_rows_identity": True},
        },
        "outputs": sorted(out_hashes.keys()) + ["new_identities_labels.json", "round2_cleanup_report.json", "SHA256.json"],
        "elapsed_s": round(time.time() - t0, 2),
    }
    # include hashes of text files too
    (OUT / "new_identities_labels.json").write_text((OUT / "new_identities_labels.json").read_text())  # keep
    (OUT / "round2_cleanup_report.json").write_text(json.dumps(report, indent=1))
    # final manifest of all output files
    files = sorted(p.name for p in OUT.iterdir() if p.is_file() and p.name != "SHA256.json")
    manifest = {"agent": "qd-p1-w04", "round": 2,
                "sha256": {fn: sha(OUT / fn) for fn in files}}
    (OUT / "SHA256.json").write_text(json.dumps(manifest, indent=1))
    print("[6] wrote", len(files) + 1, "files; elapsed", report["elapsed_s"], "s")
    print(json.dumps({k: report["existing_system"][k] for k in ("rank_over_Q_exact_RREF", "nullity")}))
    print("E800 rank", report["new_identities"]["rank_impact"]["E800_rank"],
          "nullity", report["new_identities"]["rank_impact"]["E800_nullity"])


if __name__ == "__main__":
    main()
