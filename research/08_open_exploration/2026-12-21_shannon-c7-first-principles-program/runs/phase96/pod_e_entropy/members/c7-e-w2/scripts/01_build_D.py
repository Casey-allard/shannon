#!/usr/bin/env python3
"""p96-w2: independently rebuild the D_B zero-coset ternary tables for the
eight Phase95 record source blocks, save cached arrays, and verify their
defining code equations and counts.  Writes only under this member directory.

Source (B) blocks of the eight records (B-block is first, A-block last):
  n24: B=K3                                  (D=3)
  n33: B=K21, A=K12                          (D=7721)
  n36: B=K15                                 (D=563)
  n39: B=K18                                 (D=2069)
  n42: B=K21                                 (D=7721)
  n45: B=blockdiag(K21,K3) = old n24         (D=23163)
  n48: B=blockdiag(K18,K9) = old n27         (D=97243)
  n51: B=K30new                              (D=355543)
We also materialise D_24new (candidate n24 record, D=22755) for the extended
"new-record as B" scan.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEM = HERE.parent
WORK = MEM / "work"
OUT = MEM / "outputs"
WORK.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)
ROOT_RUNS = HERE.parents[4]
P95W2 = ROOT_RUNS / "phase95" / "pod_e_entropy" / "members" / "c7-e-w2"
sys.path.insert(0, str(P95W2 / "scripts"))
import lib95 as L


def parse_raw_matrix(path):
    txt = path.read_text()
    return np.array([[int(x) for x in line.split()] for line in txt.splitlines() if line.strip()], dtype=np.int64)


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7
    B = np.asarray(B, dtype=np.int64) % 7
    out = np.zeros((A.shape[0] + B.shape[0], A.shape[1] + B.shape[1]), dtype=np.int64)
    out[:A.shape[0], :A.shape[1]] = A
    out[A.shape[0]:, A.shape[1]:] = B
    return out


def check_code(K, D, name):
    assert D.dtype == np.int8
    S = (D.astype(np.int64) @ K.T) % 7
    bad = int(np.count_nonzero(S))
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    unique_rows = len(np.unique(D, axis=0))
    print(f"  {name}: shape={D.shape} code_bad={bad} wtmax={int(wt.max())} unique_rows={unique_rows}", flush=True)
    assert bad == 0
    assert unique_rows == len(D)


def save(name, D, wt=None):
    if wt is None:
        wt = np.count_nonzero(D, axis=1).astype(np.int16)
    np.savez_compressed(WORK / f"D_{name}.npz", D=D.astype(np.int8), wt=wt.astype(np.int16))
    return (D, wt)


def main():
    t0 = time.time()
    cand_json = json.loads((P95W2 / "outputs" / "08_validate_candidates.json").read_text())
    CAND = {c["n"]: np.array(c["K_new"], dtype=np.int64) for c in cand_json["candidates"]}
    K3 = np.array([[1, 2, 3]], dtype=np.int64)
    K9 = L.K9; K12 = L.K12; K15 = L.K15; K18 = L.K18; K21 = L.K21
    K24new = CAND[24]
    K24old = blockdiag(K21, K3)
    K27old = blockdiag(K18, K9)
    K30 = parse_raw_matrix(P95W2 / "work" / "Knew_raw.txt")

    # structural checks of record matrices: K_new = [[U, K_A],[K_B, 0]], B block first
    struct = {24: (K21, K3), 33: (K12, K21), 36: (K21, K15),
              39: (K21, K18), 42: (K21, K21), 45: (K21, K24old),
              48: (K21, K27old), 51: (K21, K30)}
    for n, (KA, KB) in struct.items():
        K = CAND[n]
        rA = KA.shape[0]; nB = KB.shape[1]
        assert K.shape == (KA.shape[0] + KB.shape[0], KA.shape[1] + nB), (n, K.shape)
        assert np.array_equal(K[:rA, nB:] % 7, KA % 7), f"top-right n{n}"
        assert np.array_equal(K[rA:, nB:] % 7, np.zeros_like(K[rA:, nB:])), f"bottom-right n{n}"
        assert np.array_equal(K[rA:, :nB] % 7, KB % 7), f"bottom-left n{n}"
        rk, _ = L.rank_mod7(K)
        print(f"record n{n}: shape={K.shape} rank={rk} (expected {K.shape[0]})", flush=True)
        assert rk == K.shape[0]

    # ---- direct RREF D for base factors n3,n9,n12,n15,n18,n21 ----
    for nm, K in (("3", K3), ("9", K9), ("12", K12), ("15", K15), ("18", K18), ("21", K21)):
        ts = time.time()
        D, wt, meta = L.build_D(K)
        check_code(K, D, f"D_{nm}")
        save(nm, D, wt)
        print(f"D_{nm}: size={len(D)} build={time.time()-ts:.2f}s", flush=True)

    D3, wt3 = np.load(WORK / "D_3.npz")["D"], np.load(WORK / "D_3.npz")["wt"]
    D9, wt9 = np.load(WORK / "D_9.npz")["D"], np.load(WORK / "D_9.npz")["wt"]
    D18, wt18 = np.load(WORK / "D_18.npz")["D"], np.load(WORK / "D_18.npz")["wt"]
    D21, wt21 = np.load(WORK / "D_21.npz")["D"], np.load(WORK / "D_21.npz")["wt"]

    eng21 = L.CosetEngine(K21)

    def build_cosets_from_small(Dsmall, wtsmall, KA, U, name):
        """D_new = {(y,x): y in Dsmall, KA x = -U y}; B-block first, A-block last."""
        nB = Dsmall.shape[1]; nA = KA.shape[1]; rA = KA.shape[0]
        targets = (-(Dsmall.astype(np.int64) % 7) @ U.T) % 7
        keys = L.encode_mod7(targets)
        parts = []; wts = []
        for key in np.unique(keys):
            ys = np.nonzero(keys == key)[0]
            tv = L.decode_mod7(np.array([int(key)]), rA)[0]
            rows, wtx = eng21.coset(tv)
            for yi in ys:
                blk = np.empty((len(rows), nB + nA), dtype=np.int8)
                blk[:, :nB] = Dsmall[yi]
                blk[:, nB:] = rows
                parts.append(blk)
                wts.append(wtx.astype(np.int32) + int(wtsmall[yi]))
        Dnew = np.concatenate(parts); wtnew = np.concatenate(wts).astype(np.int16)
        print(f"  {name} cosets:", {int(k): int((keys == k).sum()) for k in np.unique(keys)}, flush=True)
        return Dnew, wtnew

    # ---- D_24new: candidate n24 record A21 x B3 ----
    U24 = CAND[24][:7, :3]
    D24new, wt24new = build_cosets_from_small(D3, wt3, K21, U24, "D24new")
    check_code(K24new, D24new, "D_24new"); save("24new", D24new, wt24new)
    print("D_24new size", len(D24new), "expected22755", flush=True)

    # ---- D_24old: product D21 x D3 = old blockdiag n24 (used as B of n45) ----
    D24old = np.empty((len(D21) * len(D3), 24), dtype=np.int8)
    D24old[:, :21] = np.repeat(D21, len(D3), axis=0)
    D24old[:, 21:] = np.tile(D3, (len(D21), 1))
    wt24old = (np.repeat(wt21.astype(np.int32), len(D3)) + np.tile(wt3.astype(np.int32), len(D21))).astype(np.int16)
    check_code(K24old, D24old, "D_24old"); save("24old", D24old, wt24old)
    print("D_24old size", len(D24old), "expected23163", flush=True)

    # ---- D_27old = D18 x D9 (used as B of n48) ----
    D27 = np.empty((len(D18) * len(D9), 27), dtype=np.int8)
    D27[:, :18] = np.repeat(D18, len(D9), axis=0)
    D27[:, 18:] = np.tile(D9, (len(D18), 1))
    wt27 = (np.repeat(wt18.astype(np.int32), len(D9)) + np.tile(wt9.astype(np.int32), len(D18))).astype(np.int16)
    check_code(K27old, D27, "D_27"); save("27", D27, wt27)
    print("D_27 size", len(D27), "expected97243", flush=True)

    # ---- D_30new: A21 x B9 with K30 raw ----
    U30 = K30[:7, :9]
    D30, wt30 = build_cosets_from_small(D9, wt9, K21, U30, "D30new")
    check_code(K30, D30, "D_30"); save("30", D30, wt30)
    print("D_30 size", len(D30), "expected355543", flush=True)

    codes = {str(n): K.tolist() for n, K in
             {3: K3, 9: K9, 12: K12, 15: K15, 18: K18, 21: K21,
              24: K24new, 24: K24new, "24old": K24old, 27: K27old, 30: K30}.items()}
    meta = dict(codes=codes,
                sizes={nm: int(np.load(WORK / f"D_{nm}.npz")["D"].shape[0])
                       for nm in ("3", "9", "12", "15", "18", "21", "24new", "24old", "27", "30")},
                sec=time.time() - t0)
    (OUT / "01_build_D.json").write_text(json.dumps(meta, indent=1))
    print("saved 01_build_D.json sec", round(time.time() - t0, 2), flush=True)


if __name__ == "__main__":
    main()
