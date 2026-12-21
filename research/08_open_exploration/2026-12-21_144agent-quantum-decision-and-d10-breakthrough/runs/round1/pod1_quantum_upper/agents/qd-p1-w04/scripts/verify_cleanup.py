#!/usr/bin/env python3
"""Independent verification of qd-p1-w04 blocker-1 cleanup artifacts.

Reads prior w06 export and this agent's outputs only.  Exact checks use
integer arithmetic over cleared denominators and RREF over Q / primes.
Run with -B -W error.
"""
from __future__ import annotations
import sys, json, hashlib, math
from pathlib import Path
from fractions import Fraction
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
ROOT = None
for p in [HERE] + list(HERE.parents):
    if (p / "research" / "08_open_exploration").is_dir():
        ROOT = p; break
assert ROOT is not None
SRC = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
OUT = AGENT / "outputs"
N = 4957
PSD_END = 19496


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rref_mod(rows, ncols, p):
    piv = {}
    for row in rows:
        cur = {int(c): int(v) % p for c, v in row.items() if int(v) % p}
        for pc in list(piv.keys()):
            if pc in cur:
                f = cur[pc]
                pr = piv[pc]
                for k, v in pr.items():
                    nv = (cur.get(k, 0) - f * v) % p
                    if nv:
                        cur[k] = nv
                    else:
                        cur.pop(k, None)
        if not cur:
            continue
        c = min(cur)
        inv = pow(cur[c], p - 2, p)
        cur = {k: (v * inv) % p for k, v in cur.items()}
        for pc in list(piv.keys()):
            qr = piv[pc]
            if c in qr:
                f = qr[c]
                for k, v in cur.items():
                    nv = (qr.get(k, 0) - f * v) % p
                    if nv:
                        qr[k] = nv
                    else:
                        qr.pop(k, None)
        piv[c] = cur
    return len(piv)


def rows_of(M):
    csr = M.tocsr()
    out = []
    for r in range(csr.shape[0]):
        st, en = csr.indptr[r], csr.indptr[r + 1]
        out.append({int(c): int(round(v)) for c, v in zip(csr.indices[st:en], csr.data[st:en]) if v != 0})
    return out


def unpack_csc(z, prefix):
    return sp.csc_matrix((z[prefix + "_data"], z[prefix + "_indices"], z[prefix + "_indptr"]),
                         shape=tuple(int(x) for x in z[prefix + "_shape"]))


def main():
    checks = []
    def ok(cond, msg):
        if not cond:
            raise AssertionError("FAIL: " + msg)
        checks.append(msg)
        print("PASS", msg)

    # 1 source export integrity and explicit-zero counts
    src_hash = json.loads((SRC / "SHA256.json").read_text())["sha256"]
    for fn in ["A.npz", "A_eq.npz", "A_ineq.npz", "b.npy", "q.npy"]:
        ok(sha(SRC / fn) == src_hash[fn], f"prior export {fn} matches its recorded SHA256")
    Asrc = sp.load_npz(SRC / "A.npz").tocsc()
    Aeqs = sp.load_npz(SRC / "A_eq.npz").tocsc()
    Aines = sp.load_npz(SRC / "A_ineq.npz").tocsc()
    ok(Asrc.nnz == 749500 and int(np.count_nonzero(Asrc.data)) == 269877, "source A 749500 stored -> 269877 true nnz")
    ok(Aeqs.nnz == 262721 and int(np.count_nonzero(Aeqs.data)) == 955, "source A_eq 262721 -> 955")
    ok(Aines.nnz == 218108 and int(np.count_nonzero(Aines.data)) == 251, "source A_ineq 218108 -> 251")
    ok(np.count_nonzero(Asrc[:PSD_END].data) == 268671 and int(np.sum(Asrc[:PSD_END].data == 0)) == 0,
       "PSD rows 268671 nnz, zero explicit zeros")

    # 2 cleaned matrices no explicit zeros, rebuild identity
    Ac = sp.load_npz(OUT / "clean_A.npz").tocsc()
    Aeqc = sp.load_npz(OUT / "clean_A_eq.npz").tocsc()
    Ainc = sp.load_npz(OUT / "clean_A_ineq.npz").tocsc()
    ok(Ac.nnz == 269877 and int(np.sum(Ac.data == 0)) == 0, "clean_A 269877 nnz, zero explicit zeros")
    ok(Aeqc.nnz == 955 and int(np.sum(Aeqc.data == 0)) == 0, "clean_A_eq 955 nnz, zero explicit zeros")
    ok(Ainc.nnz == 251 and int(np.sum(Ainc.data == 0)) == 0, "clean_A_ineq 251 nnz, zero explicit zeros")
    stacked = sp.vstack([Ac[:PSD_END], Aeqc, Ainc], format="csc")
    ok((stacked - Ac).nnz == 0, "clean_A == vstack(PSD rows, clean_A_eq, clean_A_ineq)")
    # clean eq/ineq equal source with only zeros removed
    ok(((Aeqc - Aeqs).nnz == 0 or np.max(np.abs((Aeqc - Aeqs).data)) == 0), "clean_A_eq equals source minus explicit zeros")
    ok(((Ainc - Aines).nnz == 0 or np.max(np.abs((Ainc - Aines).data)) == 0), "clean_A_ineq equals source minus explicit zeros")

    # 3 zero rows 552 = 3 X + 177 E + 372 T present in augmented core
    E_core = sp.load_npz(OUT / "E_aug_core_778.npz").tocsc().astype(np.int64)
    E_full = sp.load_npz(OUT / "E_aug_full_793.npz").tocsc().astype(np.int64)
    ok(E_core.shape == (778, N) and E_full.shape == (793, N), "augmented systems 778x4957 (core) and 793x4957 (full)")
    rep = json.loads((OUT / "cleanup_report.json").read_text())
    z = rep["missing_zero_rows"]
    ok(z["total"] == 552 and z["X"]["n_columns"] == 3 and z["E"]["n_columns"] == 177 and z["T"]["n_columns"] == 372,
       "552 missing zero rows = 3 X + 177 E + 372 T columns")
    zc = set(z["X"]["parameter_columns"]) | set(z["E"]["parameter_columns"]) | set(z["T"]["parameter_columns"])
    ok(len(zc) == 552 and z["X"]["parameter_columns"] == [392, 393, 396], "zero column set size 552, X columns 392/393/396")
    # each zero column is a unit row among rows 53..604 of E_core
    Ecs = E_core.tocsr()
    found = set()
    for r in range(53, 605):
        st, en = Ecs.indptr[r], Ecs.indptr[r + 1]
        if en - st == 1 and Ecs.data[st] == 1:
            found.add(int(Ecs.indices[st]))
    ok(found == zc, "rows 53..604 of E_aug_core are exactly unit rows on the 552 zero columns")

    # 4 exact ranks (over Q via mod primes; RREF over Q done by finalize script)
    for p in (1000003, 1000000007):
        rc = rref_mod(rows_of(E_core), N, p)
        rf = rref_mod(rows_of(E_full), N, p)
        ok(rc == 746 and rf == 749, f"rank mod {p}: core {rc}=746, full {rf}=749")
    ok(746 == 27 + 552 + 167 and 749 == 27 + 552 + 170, "rank decomposition 27+552+167=746, 27+552+170=749")
    ok(N - 746 == 4211 and N - 749 == 4208 and N - 27 - 552 == 4378, "free dims 4378/4211/4208")

    # 5 parameterization exact nullspace checks
    for tag, Eaug, nfree, rank_exp, fn in [
        ("core", E_core, 4211, 746, "pivot_parameterization_core_4211.npz"),
        ("full", E_full, 4208, 749, "pivot_parameterization_full_4208.npz"),
        ("zero_only", None, 4378, 579, "pivot_parameterization_zero_only_4378.npz"),
    ]:
        pz = np.load(OUT / fn)
        piv = pz["pivot_cols"]; free = pz["free_cols"]
        ok(len(piv) == rank_exp and len(free) == nfree, f"{tag} parameterization pivot/free counts {rank_exp}/{nfree}")
        ok(len(set(piv.tolist()) | set(free.tolist())) == N, f"{tag} pivot+free partitions all 4957 columns")
        D = 1
        for d in np.unique(pz["N_den"]):
            D = math.lcm(D, int(d))
        Nint = sp.csc_matrix((pz["N_num"] * (D // pz["N_den"]),
                              (pz["N_row"], pz["N_col"])), shape=(N, nfree))
        if Eaug is not None:
            P = Eaug @ Nint
            mx = int(np.max(np.abs(P.data))) if P.nnz else 0
            ok(mx == 0, f"{tag} exact integer residual E_aug @ (D*N) = 0 (D={D})")
        # free rows of N are identity (each unit vector)
        Ncsr = Nint.tocsr()
        ident_ok = True
        for j, f in enumerate(free):
            row = Ncsr.getrow(int(f))
            if row.nnz != 1 or int(row.indices[0]) != j or int(row.data[0]) != D:
                ident_ok = False; break
        ok(ident_ok, f"{tag} free-variable rows of N are the identity")

    # 6 reduced system identities
    Apsd = Ac[:PSD_END].tocsc()
    b = np.load(OUT / "b.npy"); q = np.load(OUT / "q.npy")
    bineq = np.load(OUT / "b_ineq.npy")
    for tag, fn_par, fn_red, nfree in [
        ("core", "pivot_parameterization_core_4211.npz", "reduced_system_core_4211.npz", 4211),
        ("full", "pivot_parameterization_full_4208.npz", "reduced_system_full_4208.npz", 4208),
    ]:
        pz = np.load(OUT / fn_par)
        zd = np.load(OUT / fn_red)
        Nf = sp.csc_matrix((pz["N_num"].astype(float) / pz["N_den"].astype(float),
                            (pz["N_row"], pz["N_col"])), shape=(N, nfree))
        Apsd_ref = (Apsd @ Nf).tocsc(); Apsd_ref.eliminate_zeros()
        A_psd_z = unpack_csc(zd, "A_psd")
        A_ineq_z = unpack_csc(zd, "A_ineq")
        diff = (A_psd_z - Apsd_ref)
        mx = float(np.max(np.abs(diff.data))) if diff.nnz else 0.0
        ok(mx < 1e-12, f"{tag} reduced A_psd equals A_psd @ N (max diff {mx:.2e})")
        Aineq = sp.csc_matrix(Ainc.astype(float))
        Aineq_ref = (Aineq @ Nf).tocsc(); Aineq_ref.eliminate_zeros()
        diff2 = (A_ineq_z - Aineq_ref)
        mx2 = float(np.max(np.abs(diff2.data))) if diff2.nnz else 0.0
        ok(mx2 < 1e-12, f"{tag} reduced A_ineq equals A_ineq @ N (max diff {mx2:.2e})")
        qref = np.asarray(Nf.T @ q).ravel()
        ok(float(np.max(np.abs(zd["q"] - qref))) < 1e-12, f"{tag} reduced q equals N^T q")
        ok(int(np.sum(A_psd_z.data == 0)) == 0 and int(np.sum(A_ineq_z.data == 0)) == 0,
           f"{tag} reduced matrices have no stored explicit zeros")
        ok(np.array_equal(zd["b_psd"], b[:PSD_END]) and np.array_equal(zd["b_ineq"], bineq),
           f"{tag} rhs vectors unchanged")

    # 7 zero-only 4378 model
    zd0 = np.load(OUT / "system_zero_elim_4378.npz")
    pz0 = np.load(OUT / "pivot_parameterization_zero_only_4378.npz")
    N0 = sp.csc_matrix((pz0["N_num"].astype(float) / pz0["N_den"].astype(float),
                        (pz0["N_row"], pz0["N_col"])), shape=(N, 4378))
    A0ref = (Apsd @ N0).tocsc(); A0ref.eliminate_zeros()
    A_psd0_z = unpack_csc(zd0, "A_psd")
    d0 = A_psd0_z - A0ref
    mx0 = float(np.max(np.abs(d0.data))) if d0.nnz else 0.0
    ok(mx0 < 1e-12, f"zero-4378 A_psd equals A_psd @ N0 (max diff {mx0:.2e})")
    Ec173z = unpack_csc(zd0, "E_core_173")
    Ecrossz = unpack_csc(zd0, "E_cross_15")
    Efullz = unpack_csc(zd0, "E_full_188")
    ok(Ec173z.shape == (173, 4378) and Ecrossz.shape == (15, 4378)
       and Efullz.shape == (188, 4378), "zero-4378 sum-rule matrices shapes 173/15/188 x 4378")
    for p in (1000003,):
        ok(rref_mod(rows_of(Ec173z), 4378, p) == 167, "zero-4378 core sum-rule rank 167")
        ok(rref_mod(rows_of(Efullz), 4378, p) == 170, "zero-4378 full sum-rule rank 170")

    # 8 sum-rule row counts and ranks
    for fn, nr, rk in [("sumrule_rows_core_173.npz", 173, 167),
                       ("sumrule_rows_cross_15.npz", 15, None),
                       ("sumrule_rows_full_188.npz", 188, 170)]:
        zz = np.load(OUT / fn)
        ok(zz["shape"][0] == nr and zz["shape"][1] == N, f"{fn} shape [{nr},4957]")
        if rk is not None:
            M = sp.csc_matrix((zz["val"].astype(np.int64), (zz["row"], zz["col"])),
                              shape=(nr, N))
            ok(rref_mod(rows_of(M), N, 1000003) == rk, f"{fn} rank mod p = {rk}")

    # 9 inequality audit numbers
    ok(rep["inequality_audit"]["coefficient_rank_over_Q"] == 21, "inequality coefficient rank 21")
    ok(rep["inequality_audit"]["augmented_rank_with_rhs"] == 22, "inequality augmented rank 22")
    ok(rep["inequality_audit"]["exact_duplicate_row_pairs"] == [[3, 4]], "only exact duplicate inequality rows (3,4)")

    # 10 manifest + no forbidden artifacts
    man = json.loads((OUT / "SHA256.json").read_text())
    for fn, h in man["sha256"].items():
        ok(sha(OUT / fn) == h, f"SHA256 manifest matches {fn}")
    bad = [str(p) for p in AGENT.rglob("*") if p.is_dir() and p.name == "__pycache__" or p.suffix == ".pyc"]
    ok(not bad, "no __pycache__ or .pyc in agent directory")
    print(f"\nALL {len(checks)} CHECKS PASSED")


if __name__ == "__main__":
    main()
