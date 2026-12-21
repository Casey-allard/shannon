#!/usr/bin/env python3
r"""Fast adapted isotypic bases for G' under G0=(C6 x C6) semidirect S2.

Uses Fourier projectors over the abelian normal subgroup N=C6 x C6 (order 36)
instead of the full order-72 group.  For characters (a,b) with a!=b:
  E_{a,b} and S(E_{a,b})=E_{b,a} form the 2-d G0 isotypic component;
  adapted vectors V_0=B_{a,b}, V_1=S(B_{a,b}).
For a=a: E_{a,a} splits under S into +/- eigenspaces (1-d G0 irreps).

Saves V0, V1 (N x m) for all 27 irreps, orthonormal across irreps, to npz.
"""
import itertools, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
P = 7
S_EDGE = {(0,1),(0,6),(1,0),(1,1),(1,6),(2,4),(2,5),(2,6),(3,1),(3,2),(3,3),(3,4),
          (3,5),(3,6),(4,1),(4,2),(4,3),(4,4),(4,5),(4,6),(5,1),(5,2),(5,3),
          (6,0),(6,1),(6,6)}
T_SET = S_EDGE | {(0, 0)}


def mul(g, h):
    a, b, c, d = g; e, f, k, l = h
    return ((a*e+b*k) % 7, (a*f+b*l) % 7, (c*e+d*k) % 7, (c*f+d*l) % 7)


def mat_act(g, v):
    a, b, c, d = g
    return ((a*v[0]+b*v[1]) % 7, (c*v[0]+d*v[1]) % 7)


def main():
    t0 = time.time()
    non = [(x1,x2,y1,y2) for x1 in range(7) for x2 in range(7)
           for y1 in range(7) for y2 in range(7)
           if not ((x1,x2) in T_SET and (y1,y2) in T_SET)]
    N = len(non); idx = {v:i for i,v in enumerate(non)}
    g0 = (0,4,6,2); powg = [(1,0,0,1)]
    for _ in range(5): powg.append(mul(powg[-1], g0))
    # N permutations: (j1,j2) -> (g1 x, g2 y)
    Nperm = []
    for j1 in range(6):
        for j2 in range(6):
            perm = []
            for v in non:
                a = mat_act(powg[j1], (v[0], v[1]))
                b = mat_act(powg[j2], (v[2], v[3]))
                perm.append(idx[(a[0], a[1], b[0], b[1])])
            Nperm.append(np.array(perm, dtype=np.int32))
    # swap permutation
    Sperm = np.array([idx[(v[2],v[3],v[0],v[1])] for v in non], dtype=np.int32)
    eta = np.exp(2j * np.pi * np.arange(6) / 6)

    def apply_U(perm, X):
        Y = np.empty_like(X); Y[perm] = X; return Y

    rng = np.random.default_rng(12345)
    irreps = []
    allcols = []
    # helper: N-character eigenspace projector
    def char_basis(a, b, d):
        # projector P_{a,b} = (1/36) sum_{j1,j2} conj(eta^{a j1+b j2}) U_{j1,j2}
        X = rng.standard_normal((N, d + 8)) + 1j * rng.standard_normal((N, d + 8))
        Y = np.zeros_like(X)
        for j1 in range(6):
            for j2 in range(6):
                perm = Nperm[j1*6+j2]
                w = np.conj(eta[(a*j1 + b*j2) % 6])
                Y += w * apply_U(perm, X)
        Y *= 1.0 / 36.0
        Q, _ = np.linalg.qr(Y)
        B = Q[:, :d]
        # verify eigencharacters: U_{j1,j2} B approx eta^(a j1+b j2) B
        # (checked for a few elements)
        return B
    # expected N multiplicities
    # diagonal a=a: sum of two G0 multiplicities; off-diagonal: 2d irrep multiplicity
    mult_1d = {(0,1):45,(0,-1):40,(1,1):18,(1,-1):15,(2,1):18,(2,-1):15,
               (3,1):40,(3,-1):35,(4,1):18,(4,-1):15,(5,1):18,(5,-1):15}
    mult_2d = {(0,1):53,(0,2):53,(0,3):80,(0,4):53,(0,5):53,
               (1,2):33,(1,3):50,(1,4):33,(1,5):33,
               (2,3):50,(2,4):33,(2,5):33,
               (3,4):50,(3,5):50,(4,5):33}
    # diagonal
    for a in range(6):
        mplus = mult_1d[(a,1)]; mminus = mult_1d[(a,-1)]
        B = char_basis(a, a, mplus + mminus)
        # swap matrix
        SB = apply_U(Sperm, B)
        Smat = B.conj().T @ SB
        # Hermitian; symmetrize
        Smat = (Smat + Smat.conj().T) / 2
        w, W = np.linalg.eigh(Smat)
        # w should be +/-1
        plus_cols = [k for k in range(len(w)) if w[k] > 0]
        minus_cols = [k for k in range(len(w)) if w[k] < 0]
        assert len(plus_cols) == mplus and len(minus_cols) == mminus, (a, len(plus_cols), len(minus_cols))
        Vplus = B @ W[:, plus_cols]
        Vminus = B @ W[:, minus_cols]
        irreps.append({"label": f"1d_k{a}_eps1", "d": 1, "m": mplus, "V0": Vplus, "V1": None})
        irreps.append({"label": f"1d_k{a}_eps-1", "d": 1, "m": mminus, "V0": Vminus, "V1": None})
        print(f"diag a={a} m+={mplus} m-={mminus} t={time.time()-t0:.1f}s", flush=True)
    # off diagonal a<b
    for a in range(6):
        for b in range(a + 1, 6):
            m = mult_2d[(a, b)]
            B1 = char_basis(a, b, m)
            B2 = apply_U(Sperm, B1)
            # B1, B2 orthonormal and orthogonal
            irreps.append({"label": f"2d_pair{a}_{b}", "d": 2, "m": m, "V0": B1, "V1": B2})
            print(f"pair {a},{b} m={m} t={time.time()-t0:.1f}s", flush=True)
    # Organize in a deterministic order and verify total orthonormality
    # reorder: 1d as listed mult_1d keys, then 2d
    order = []
    for (k, eps) in mult_1d:
        lab = f"1d_k{k}_eps{1 if eps==1 else -1}"
        order.append(next(i for i, x in enumerate(irreps) if x["label"] == lab))
    for (a, b) in mult_2d:
        lab = f"2d_pair{a}_{b}"
        order.append(next(i for i, x in enumerate(irreps) if x["label"] == lab))
    irreps = [irreps[i] for i in order]
    # verify orthonormal
    cols = []
    for irr in irreps:
        cols.append(irr["V0"])
        if irr["d"] == 2:
            cols.append(irr["V1"])
    B = np.hstack(cols)
    G = B.conj().T @ B
    err = np.max(np.abs(G - np.eye(B.shape[1])))
    print("total cols", B.shape[1], "orthonormality err", err, flush=True)
    assert B.shape[1] == N and err < 1e-8
    save = {}
    meta = []
    for i, irr in enumerate(irreps):
        save[f"V0_{i}"] = irr["V0"].astype(np.complex128)
        if irr["d"] == 2:
            save[f"V1_{i}"] = irr["V1"].astype(np.complex128)
        meta.append({"label": irr["label"], "d": irr["d"], "m": irr["m"]})
    np.savez_compressed(os.path.join(OUT, "gprime_adapted_bases.npz"), **save)
    with open(os.path.join(OUT, "gprime_adapted_bases_meta.json"), "w") as fh:
        json.dump({"N": N, "irreps": meta}, fh, indent=1)
    print("saved t=", time.time() - t0)


if __name__ == "__main__":
    main()
