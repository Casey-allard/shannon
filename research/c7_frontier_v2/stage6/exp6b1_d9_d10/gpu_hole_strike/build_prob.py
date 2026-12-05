#!/usr/bin/env python3
"""Build prod_sa problem files and decode/verify results.
  build_prob.py fiber <libname> <out.bin>          G1=C_7^5, G2=letter graph (weights = |letter|), seed = C2 record
  build_prob.py core  <core.json> <out.bin>        G1=G2=H (5D core), seed = (367-crystal in H)^2
  build_prob.py decode-fiber <libname> <best.bin> <out_ids.i32>
  build_prob.py decode-core <core.json> <best.bin> <out_ids.i32>
"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *

T = STAGE5 / "track1a_q2"


def library(name):
    L = {k: load_ids(T / f"base_{k}.txt") for k in "BNADOHV"}
    names = list("BNADOHV")
    if name == "bpz7":
        pass
    elif name == "bpz7u":  # + all unions of pairwise-separated letters? keep letters only but add b10 + crystals
        for k in ("B", "H", "V"):
            L["b10" + k] = load_ids(T / f"b10_{k}.txt"); names.append("b10" + k)
        for k in ("ref367", "C367_B", "WIT_CAL5", "I0", "I1"):
            L[k] = load_ids(k); names.append(k)
    return names, [L[n] for n in names]


def sepmat(sets):
    n = len(sets)
    marks = []
    for P in sets:
        m = np.zeros(N5, dtype=bool); m[closed_nbhd_ids(P).ravel()] = True; marks.append(m)
    S = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            S[i, j] = (i != j) and not marks[i][sets[j]].any()
    return S


def c5_csr():
    nb = closed_nbhd_ids(np.arange(N5))
    rp = np.arange(0, N5 * 243 + 1, 243, dtype=np.int32)
    return rp, np.sort(nb, axis=1).astype(np.int32).ravel()


def write_prob(path, rp1, ci1, N2bits, w2, seeds, weighted):
    n1 = len(rp1) - 1; n2, W2 = N2bits.shape
    with open(path, "wb") as f:
        np.array([n1, n2, W2, weighted, len(seeds)], dtype=np.int32).tofile(f)
        rp1.astype(np.int32).tofile(f); ci1.astype(np.int32).tofile(f)
        N2bits.astype(np.uint64).tofile(f); np.asarray(w2, dtype=np.int32).tofile(f)
        for s in seeds:
            s.astype(np.uint64).tofile(f)


def bits_from_sets(n_rows, W, rows_to_cols):
    Z = np.zeros((n_rows, W), dtype=np.uint64)
    for r, cols in rows_to_cols.items():
        for c in cols:
            Z[r, c >> 6] |= np.uint64(1) << np.uint64(c & 63)
    return Z


def build_fiber(lib, out):
    names, sets = library(lib)
    S = sepmat(sets)
    n2 = len(sets); assert n2 <= 64
    N2 = np.zeros((n2, 1), dtype=np.uint64)
    for b in range(n2):
        for c in range(n2):
            if not S[b, c]:
                N2[b, 0] |= np.uint64(1) << np.uint64(c)
    w2 = [len(s) for s in sets]
    idx = {n: i for i, n in enumerate(names)}
    C2 = [("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A")]
    rows = {}
    for u, v in C2:
        for x in sets[idx[u]]:
            rows.setdefault(int(x), set()).add(idx[v])
    Z = bits_from_sets(N5, 1, rows)
    rp, ci = c5_csr()
    write_prob(out, rp, ci, N2, w2, [Z], 1)
    print("fiber", lib, "letters", names, "w", w2)
    print("sep matrix:\n", S.astype(int))


def core_H(core):
    d = json.load(open(core))
    return np.unique(enc(np.array(d["points"])))


def build_core(core, out):
    H = core_H(core)
    n = len(H); W = (n + 63) // 64
    A = adj_matrix(H)
    rp = np.zeros(n + 1, dtype=np.int32); ci = []
    for i in range(n):
        nb = np.where(A[i])[0]; ci.extend(nb.tolist()); rp[i + 1] = rp[i] + len(nb)
    N2 = bits_from_sets(n, W, {i: np.where(A[i])[0].tolist() for i in range(n)})
    pos = {int(h): i for i, h in enumerate(H)}
    seeds = []
    inH = np.zeros(N5, dtype=bool); inH[H] = True
    cands = []
    for cname in ("ref367", "C367_B", "WIT_CAL5"):
        X = dec(load_ids(cname))
        for tid in range(N5):  # any translate fully inside H
            Xt = enc(X + ALL5[tid])
            if inH[Xt].all():
                cands.append((cname, tid, Xt))
    print("translates inside H:", [(c, int(t)) for c, t, _ in cands][:12], "total", len(cands))
    import random; random.seed(1)
    pick = cands[:2] + random.sample(cands[2:], min(2, max(0, len(cands) - 2)))
    for cname, tid, Xt in pick:
        I = [pos[int(v)] for v in Xt]
        seeds.append(bits_from_sets(n, W, {i: I for i in I}))
        print("seed", cname, "+t", int(tid), "->", len(I) ** 2)
    write_prob(out, rp, np.array(ci, dtype=np.int32), N2, [1] * n, seeds[:4], 0)
    print("core", core, "n", n, "W", W, "nseeds", len(seeds[:4]))


def read_best(path, n1, W):
    return np.fromfile(path, dtype=np.uint64).reshape(n1, W)


def decode_fiber(lib, best, out):
    names, sets = library(lib)
    Z = read_best(best, N5, 1)
    ids = []
    for x in range(N5):
        m = int(Z[x, 0])
        while m:
            b = (m & -m).bit_length() - 1; m &= m - 1
            ids.append(x * N5 + sets[b])
    ids = np.sort(np.concatenate(ids)).astype(np.int64)
    np.asarray(ids, dtype=np.int32).tofile(out)
    print("decoded", len(ids), "->", out)


def decode_core(core, best, out):
    H = core_H(core); n = len(H); W = (n + 63) // 64
    Z = read_best(best, n, W)
    ids = []
    for x in range(n):
        for j in range(W):
            m = int(Z[x, j])
            while m:
                b = (m & -m).bit_length() - 1; m &= m - 1
                ids.append(int(H[x]) * N5 + int(H[j * 64 + b]))
    np.array(sorted(ids), dtype=np.int32).tofile(out)
    print("decoded", len(ids), "->", out)


if __name__ == "__main__":
    cmd = sys.argv[1]
    {"fiber": build_fiber, "core": build_core, "decode-fiber": decode_fiber, "decode-core": decode_core}[cmd](*sys.argv[2:])
