#!/usr/bin/env python3
"""Standalone re-verification of the exact rational VQ model export.
Checks hashes, E@T=0 exact, exact full<->reduced block identity, constants,
labels/dims, and reports pass/fail. Reads only outputs in this agent dir.
"""
from __future__ import annotations
import hashlib, json, sys
from pathlib import Path
import numpy as np, scipy.sparse as sp

HERE=Path(__file__).resolve().parent; AGENT=HERE.parent; OUT=AGENT/"outputs"
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ok=True
    hashes=json.loads((OUT/"VQ_exact_rational_SHA256.json").read_text())
    for fn,h in hashes.items():
        if sha(OUT/fn)!=h:
            print("HASH MISMATCH",fn); ok=False
    meta=json.loads((OUT/"VQ_exact_rational_meta.json").read_text())
    labels=meta["block_order_labels"]
    assert len(labels)==32 and len(set(labels))==32
    T=np.load(OUT/"VQ_exact_rational_T.npz")
    Tint=sp.csr_matrix((T["T_data"],T["T_indices"],T["T_indptr"]),shape=(4957,4208))
    E749=sp.load_npz(OUT/"VQ_exact_rational_E749.npz").tocsr()
    E793=sp.load_npz(OUT/"VQ_exact_rational_E793.npz").tocsr()
    r1=(E749@Tint); r2=(E793@Tint)
    r1.eliminate_zeros(); r2.eliminate_zeros()
    print("E749@Tint8 nnz",r1.nnz,"E793@Tint8 nnz",r2.nnz)
    ok = ok and r1.nnz==0 and r2.nnz==0
    # exact full<->reduced identity on random integer z
    FB=np.load(OUT/"VQ_exact_rational_blocks_full4957.npz")
    RB=np.load(OUT/"VQ_exact_rational_blocks_reduced4208.npz")
    rng=np.random.default_rng(12345); z=rng.integers(-2,3,size=4208).astype(np.int64)
    xz=np.asarray(Tint@z,dtype=np.int64)
    maxerr=0.0
    for bi,bm in enumerate(meta["blocks_meta"]):
        nc=bm["complex_dim"]
        Rf=np.zeros((nc,nc),complex); Rr=np.zeros((nc,nc),complex)
        sf=FB["blk"]==bi; sr=RB["blk"]==bi
        np.add.at(Rf,(FB["row"][sf],FB["col"][sf]), xz[FB["param"][sf]]*(FB["re"][sf]+1j*FB["im"][sf]))
        np.add.at(Rr,(RB["row"][sr],RB["col"][sr]), z[RB["param"][sr]]*(RB["re"][sr]+1j*RB["im"][sr]))
        maxerr=max(maxerr,float(np.max(np.abs(Rf-Rr))))
    print("exact full-vs-reduced numerator identity maxerr",maxerr)
    ok = ok and maxerr==0.0
    # constants
    C=np.load(OUT/"VQ_exact_rational_constants.npz")
    print("constants entries",len(C["blk"]),"blk,row,col,re,im",C["blk"].tolist(),C["row"].tolist(),C["col"].tolist(),C["re"].tolist(),C["im"].tolist())
    ok = ok and C["blk"].tolist()==[10] and C["re"].tolist()==[1]
    # sanity dims
    dims=meta["counts"]["psd_realified_dims"]
    assert len(dims)==32 and sum(d*(d+1)//2 for d in dims)==33048
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
if __name__=="__main__": main()
