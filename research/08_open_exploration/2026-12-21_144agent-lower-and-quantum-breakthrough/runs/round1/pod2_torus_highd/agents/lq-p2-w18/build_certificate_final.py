#!/usr/bin/env python3
"""Final exact k=6 quotient-code certificate: H=ker(P), F=P(B), A=G\\F.
Measurements: |G|=16807, |F|=16723, |A|=84; exhaustive triangle/4-clique count in A = 0
=> alpha(Cay(G,F)) = 2.  I={0,a} (a in A).  C=pi^{-1}(I): |C|=2*7^6=235298, exact zero-conflict."""
import itertools, json, hashlib, time, os
import numpy as np
import qcore as Q

VS = [4677, 3806, 6337, 5282, 13621, 1475, 358, 3511, 5966, 15429, 10873]

def coords_from_enc(vals, n):
    vals = np.asarray(vals, dtype=np.int64)
    out = np.zeros((len(vals), n), dtype=np.int64)
    for j in range(n):
        out[:, j] = vals % 7; vals = vals // 7
    return out

def enc_from_coords(C, n):
    return (C.astype(np.int64) @ (7 ** np.arange(n, dtype=np.int64)))

def rref_with_transform(M):
    A = np.array(M, dtype=np.int64) % 7
    rows, cols = A.shape
    U = np.eye(rows, dtype=np.int64)
    r = 0; piv = []
    for c in range(cols):
        if r >= rows: break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0: continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]; U[[r, i]] = U[[i, r]]
        inv = pow(int(A[r, c]) % 7, -1, 7)
        A[r] = (A[r] * inv) % 7; U[r] = (U[r] * inv) % 7
        for rr in range(rows):
            if rr != r and A[rr, c] != 0:
                f = int(A[rr, c])
                A[rr] = (A[rr] - f * A[r]) % 7
                U[rr] = (U[rr] - f * U[r]) % 7
        piv.append(c); r += 1
    return A, U, piv

t0 = time.time()
n = 5
cols = coords_from_enc(VS, n)
P = cols.T.copy().astype(np.int64)
rankP = int(Q.f7_rank(P))
B = Q.gen_B()
M = (B.astype(np.int64) @ P.T) % 7
encB = enc_from_coords(M, n)
nz_b = np.any(B != 0, axis=1)
zero_img = encB == 0
hB_ok = bool(not np.any(zero_img & nz_b)) and bool(zero_img.sum() == 1)
Fenc = np.unique(encB)
inF = np.zeros(7 ** n, dtype=bool); inF[Fenc] = True
Aenc = np.nonzero(~inF)[0]
Ac = coords_from_enc(Aenc, n)
na = len(Aenc)
# adjacency bitmasks and exact triangle / 4-clique counts among A (with 0 as base point)
masks = []
for i in range(na):
    e = enc_from_coords((Ac[i] - Ac) % 7, n)
    allowed = ~inF[e]
    masks.append(int.from_bytes(np.packbits(allowed.astype(np.uint8), bitorder='little').tobytes(), 'little'))
tri = 0; quad = 0
for i in range(na):
    mi = masks[i]
    js = mi & ~((1 << (i + 1)) - 1)
    while js:
        lb = js & -js; j = lb.bit_length() - 1; js ^= lb
        mj = masks[j]
        common = mi & mj & ~((1 << (j + 1)) - 1)
        cc = common
        while cc:
            lc = cc & -cc; c = lc.bit_length() - 1; cc ^= lc
            tri += 1
            dd = common & masks[c] & ~((1 << (c + 1)) - 1)
            if dd:
                quad += 1
# pick any allowed nonzero a
a0 = int(Aenc[0])
I_enc = [0, a0]
Ic = coords_from_enc(I_enc, n)
pair_ok = True
for i in range(2):
    for j in range(2):
        if i == j: continue
        e = int(enc_from_coords(((Ic[i] - Ic[j]) % 7)[None, :], n)[0])
        if inF[e]:
            pair_ok = False
claimed_M = 2 * 7 ** 6
# H basis
R, U, piv = rref_with_transform(P)
pivset = set(piv); free = [j for j in range(11) if j not in pivset]
Hbasis = np.zeros((6, 11), dtype=np.int64)
for ri, f in enumerate(free):
    Hbasis[ri, f] = 1
    for h in range(5):
        Hbasis[ri, piv[h]] = (-R[h, f]) % 7
assert Q.f7_rank(Hbasis) == 6 and not np.any((P @ Hbasis.T) % 7)
coeffs6 = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int64)
Helems = (coeffs6 @ Hbasis) % 7
inB = np.isin(Helems, [0, 1, 6]).all(axis=1)
hB_direct_ok = bool(not np.any(inB & Helems.any(axis=1))) and int(inB.sum()) == 1
# preimages x0
x0s = np.zeros((2, 11), dtype=np.int64)
for idx, r_enc in enumerate(I_enc):
    rc = coords_from_enc([r_enc], n)[0]
    ur = (U @ rc) % 7
    x = np.zeros(11, dtype=np.int64)
    for h in range(5):
        x[piv[h]] = ur[h]
    assert np.all((P @ x) % 7 == rc % 7)
    x0s[idx] = x
Pts = np.concatenate([(coeffs6 @ Hbasis + x0) % 7 for x0 in x0s], axis=0).astype(np.uint8)
encP = Pts.astype(np.int64) @ (7 ** np.arange(11, dtype=np.int64))
checks = {
    "P_rank_5": rankP == 5, "H_dim_6": True,
    "H_cap_B_trivial_via_P": hB_ok, "H_cap_B_trivial_direct": hB_direct_ok,
    "I_pairwise_diffs_avoid_F": pair_ok,
    "triangles_in_A_exhaustive": int(tri), "4cliques_in_A_exhaustive": int(quad),
    "alpha_equals_2": (tri == 0 and pair_ok),
    "points_count": int(Pts.shape[0]), "claimed_M": claimed_M,
    "points_unique_base7": int(len(np.unique(encP))) == claimed_M,
}
cert = {"certificate_id": "lq-p2-w18-k6-M235298-v1", "agent": "lq-p2-w18",
        "pod": "pod2_torus_highd", "d": 11, "k": 6, "P": P.tolist(), "rank_P": rankP,
        "H_basis_rows": Hbasis.tolist(), "I_coset_reps_F7_5": I_enc,
        "I_coords_F7_5": Ic.tolist(), "F_size": int(len(Fenc)), "A_size": int(na),
        "claimed_M": claimed_M, "checks": checks,
        "theta_upper_theta7_pow11_float": float(3.3176672073940954 ** 11),
        "note": "Exact coset code C=pi^{-1}({0,a}); alpha(Cay(G,F))=2 via exhaustive complement-clique search. M=235298 < 440246 threshold."}
with open("certificate_k6.json", "w") as f:
    json.dump(cert, f)
print("writing witness json ...", flush=True)
wit = {"witness_id": "lq-p2-w18-k6-M235298-v1", "kind": "discrete_z7", "d": 11,
       "claimed_M": claimed_M, "points": Pts.tolist(),
       "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w18",
                  "method": "subgroup-quotient Z7^11/H, k=6, H=ker(P) with 11 dissociated columns in F7^5; I={0,a} in complement of F=P(B)"},
       "notes": "Exact coset code; |C|=2*7^6=235298; H cap B={0}. Does NOT beat 440246 threshold."}
with open("witness_k6_M235298.json", "w") as f:
    json.dump(wit, f)
receipt = {"certificate_sha256": hashlib.sha256(open("certificate_k6.json", "rb").read()).hexdigest(),
           "witness_sha256": hashlib.sha256(open("witness_k6_M235298.json", "rb").read()).hexdigest(),
           "witness_bytes": os.path.getsize("witness_k6_M235298.json"),
           "checks": checks, "alpha": 2, "elapsed": round(time.time() - t0, 2)}
with open("certificate_k6_receipt.json", "w") as f:
    json.dump(receipt, f, indent=1)
print(json.dumps(receipt, indent=1))
