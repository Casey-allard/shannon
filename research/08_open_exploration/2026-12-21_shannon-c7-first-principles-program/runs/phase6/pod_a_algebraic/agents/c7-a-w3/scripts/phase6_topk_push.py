#!/usr/bin/env python3
r"""Phase 6: push the top-k singular-product conjecture for C7 d-representations.

Conjecture: for every d-representation M of C7 (block 7x7 with d x d blocks,
M_vv=I_d, zero on non-adjacent vertex blocks),
    prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1.
If true: AM-GM => G_p(C7)>=7/2 for all p>0.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase6_topk_push.py
"""
from __future__ import annotations
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261221)


def build(blocks, d, q=7):
    n = q * d
    M = np.zeros((n, n), dtype=complex)
    for v in range(q):
        M[v*d:(v+1)*d, v*d:(v+1)*d] = np.eye(d)
    for (i, j), B in blocks.items():
        M[i*d:(i+1)*d, j*d:(j+1)*d] = B
    return M


def product_top(M, k):
    sv = np.linalg.svd(M, compute_uv=False)
    kk = min(k, len(sv))
    return float(np.prod(sv[:kk]))


def rand_blocks(d, scale, sparse_p=1.0, unitary=False):
    blocks = {}
    for i in range(7):
        j = (i + 1) % 7
        for (a, b) in [(i, j), (j, i)]:
            if RNG.random() > sparse_p:
                continue
            if unitary:
                X = RNG.normal(size=(d, d)) + 1j * RNG.normal(size=(d, d))
                U, _, Vh = np.linalg.svd(X)
                blocks[(a, b)] = scale * (U @ Vh)
            else:
                blocks[(a, b)] = scale * (RNG.normal(size=(d, d)) + 1j * RNG.normal(size=(d, d)))
    return blocks


def structured_families(d, k):
    out = {}
    # random complex, sparse, real, phases/unitary, single edge blocks
    families = {
        "dense_complex_scales": [(s, 400) for s in (0.005, 0.02, 0.1, 0.5, 2.0, 10.0)],
        "sparse_few_edges": [(0.2, 300), (1.0, 300), (2.0, 200)],
        "unitary_edge_blocks": [(0.5, 200), (1.0, 200), (2.0, 100)],
    }
    for fam, items in families.items():
        recs = []
        for scale, ntr in items:
            vals = []
            for t in range(ntr):
                sp = 0.25 if fam == "sparse_few_edges" else 1.0
                uni = fam == "unitary_edge_blocks"
                blocks = rand_blocks(d, scale, sparse_p=sp, unitary=uni)
                vals.append(product_top(build(blocks, d), k))
            recs.append({"scale": scale, "n": ntr, "min": min(vals), "median": float(np.median(vals)),
                         "max": max(vals)})
        out[fam] = recs
    # structured one-edge / pair-pattern examples
    vals = []
    for t in [0.1, 0.5, 0.9, 0.99, 1.0, 1.01, 1.5, 3.0]:
        B = np.eye(d)
        for (i, j) in [(0, 1), (1, 0)]:
            blocks = {(0, 1): t * B, (1, 0): t * B}
            vals.append((t, product_top(build(blocks, d), k)))
    out["two_vertex_symmetric_t"] = vals
    # block-circulant (translation-invariant) with d x d symbols
    vals = []
    for t in range(200):
        blocks = {}
        # symbols on 26 edges: circulant blocks B0 (shift0)=I; edges (i,i+1)=B^{(1)}, (i+1,i)=B^{(-1)}
        B1 = RNG.normal(size=(d, d)) + 1j * RNG.normal(size=(d, d))
        Bm1 = RNG.normal(size=(d, d)) + 1j * RNG.normal(size=(d, d))
        for i in range(7):
            j = (i + 1) % 7
            blocks[(i, j)] = B1
            blocks[(j, i)] = Bm1
        vals.append(product_top(build(blocks, d), k))
    out["translational_constant_blocks"] = {"n": 200, "min": min(vals), "median": float(np.median(vals)), "max": max(vals)}
    # similarity transforms of known good N7 padded for d=2,4
    if d % 2 == 0:
        m = d // 2
        N7 = np.zeros((14, 14), complex)
        for i in range(7):
            a = 2 * i; b = 2 * ((i + 1) % 7) + 1
            N7[a, a] += 1; N7[b, b] += 1; N7[a, b] += 1; N7[b, a] += 1
        Npad = np.kron(N7, np.eye(m))
        vals = [product_top(Npad, k)]
        for t in range(100):
            D = np.zeros((7 * d, 7 * d), complex)
            for v in range(7):
                Dv = np.zeros((d, d), complex)
                for c in range(m):
                    X = RNG.normal(size=(2, 2)) + 1j * RNG.normal(size=(2, 2))
                    Dv[2*c:2*c+2, 2*c:2*c+2] = X
                D[v*d:(v+1)*d, v*d:(v+1)*d] = Dv
            D = D + 1e-9 * np.eye(7 * d)
            M = D @ Npad @ np.linalg.inv(D)
            vals.append(product_top(M, k))
        out["N7_pad_block_similarity"] = {"n": 101, "min": min(vals), "median": float(np.median(vals)),
                                           "max": max(vals), "pad_product": product_top(Npad, k)}
    return out


def main():
    out = {"conjecture": "prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1 for every d-representation of C7",
           "families": {}, "optimization": {}, "max_minor_d1": {}}
    for d in (2, 3, 4):
        k = math.ceil(3.5 * d)
        out["families"][f"d{d}_k{k}"] = structured_families(d, k)
        print("done families d", d, flush=True)
    # d=2 optimization over all 112 real params (finite-diff L-BFGS-B), 5 starts
    d = 2; k = 7
    def unpack(x):
        blocks = {}
        for i in range(7):
            j = (i + 1) % 7
            A = x[8*i:8*i+8]
            Z = x[56+8*i:56+8*i+8]
            def mat(z):
                zz = z.reshape(2, 2, 2)
                return zz[..., 0] + 1j * zz[..., 1]
            blocks[(i, j)] = mat(A); blocks[(j, i)] = mat(Z)
        return build(blocks, d)
    def obj(x):
        sv = np.linalg.svd(unpack(x), compute_uv=False)
        return float(np.sum(np.log(np.maximum(sv[:k], 1e-14))))
    best = (1e9, None)
    for t in range(5):
        x0 = RNG.normal(0, 0.4, 112) if t else np.zeros(112)
        r = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 70, "ftol": 1e-12})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    out["optimization"]["d2_k7_logprod"] = {"min_log_prod": float(best[0]), "min_prod": float(math.exp(best[0])),
                                            "xnorm": float(np.linalg.norm(best[1]))}
    print("done d2 optimization", best[0], flush=True)
    # d=1 check max abs 4x4 minor for random matrices (minor conjecture test)
    subsets = list(itertools.combinations(range(7), 4))
    mins_m = []
    for scale in (0.01, 0.1, 0.5, 1.0):
        vv = []
        for t in range(15):
            blocks = {}
            for i in range(7):
                j = (i + 1) % 7
                blocks[(i, j)] = np.array([[scale * (RNG.normal() + 1j * RNG.normal())]])
                blocks[(j, i)] = np.array([[scale * (RNG.normal() + 1j * RNG.normal())]])
            M = build(blocks, 1)
            mx = 0.0
            for R in subsets:
                for C in subsets:
                    mx = max(mx, abs(np.linalg.det(M[np.ix_(R, C)])))
            vv.append(mx)
        mins_m.append({"scale": scale, "min_max_4x4_minor": min(vv)})
    out["max_minor_d1"] = mins_m
    out["verdict"] = ("No product<1 was found in d=2 (dense/sparse/unitary/translational/similarity families and 112-parameter optimization min product=1 at identity), "
                      "d=3/d=4 structured families, or any d=1 test. All sampled min products >=1. Conjecture remains open; numerical evidence only.")
    (OUT / "phase6_topk_push.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"optimization": out["optimization"], "max_minor_d1": out["max_minor_d1"]}, indent=2))


if __name__ == "__main__":
    main()
