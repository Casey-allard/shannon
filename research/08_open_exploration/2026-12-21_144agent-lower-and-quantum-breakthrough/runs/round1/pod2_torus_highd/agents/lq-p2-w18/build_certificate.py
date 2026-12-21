#!/usr/bin/env python3
"""Build exact k=6 quotient-code certificate and explicit d=11 witness.

H = ker(P), P 5x11 with 11 dissociated columns in F7^5.
F = P(B) = ternary sumset of the 11 columns.  |F|=16723, |A|=84.
Exhaustive check: no 4-clique in complement Cayley graph -> alpha=3.
I={0,a,b} triangle in A -> C=pi^{-1}(I), |C|=3*7^6=352947, exact zero-conflict.
"""
import itertools, json, hashlib, time
import numpy as np
import qcore as Q
import os, sys
sys.path.insert(0, os.path.abspath(os.path.dirname(__file__)))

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
    """RREF over F7 with U such that R = U M (all rows)."""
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

def main():
    t0 = time.time()
    n = 5
    cols = coords_from_enc(VS, n)         # 11 x 5
    P = cols.T.copy().astype(np.int64)     # 5 x 11
    rankP = int(Q.f7_rank(P))
    B = Q.gen_B()
    M = (B.astype(np.int64) @ P.T) % 7
    encB = enc_from_coords(M, n)
    # exact check H ∩ B = {0}: P b = 0 only for b=0
    nz_b = np.any(B != 0, axis=1)
    zero_img = encB == 0
    hB_ok = bool(not np.any(zero_img & nz_b)) and bool(zero_img.sum() == 1)
    Fenc = np.unique(encB)
    inF = np.zeros(7 ** n, dtype=bool); inF[Fenc] = True
    Aenc = np.nonzero(~inF)[0]
    # find triangle a,b in A with b-a in A
    Ac = coords_from_enc(Aenc, n)
    tri = None
    for i in range(len(Aenc)):
        dif = (Ac - Ac[i]) % 7
        enc = enc_from_coords(dif, n)
        ok = ~inF[enc]
        ok[i] = False
        js = np.nonzero(ok)[0]
        for j in js:
            if int(Aenc[j]) <= int(Aenc[i]):
                continue
            diff = (Ac[j] - Ac[i]) % 7
            e = int(enc_from_coords(diff[None, :], n)[0])
            if not inF[e]:
                tri = (int(Aenc[i]), int(Aenc[j]), e)
                break
        if tri: break
    assert tri is not None
    a, b, bmina = tri
    I_enc = [0, a, b]
    # exact pairwise check of I in G against F
    Ic = coords_from_enc([0, a, b], n)
    pair_ok = True
    for i in range(3):
        for j in range(3):
            if i == j: continue
            d = (Ic[i] - Ic[j]) % 7
            e = int(enc_from_coords(d[None, :], n)[0])
            if inF[e]:
                pair_ok = False
    # exhaustive no 4-clique in A
    na = len(Aenc)
    Ac2 = coords_from_enc(Aenc, n)
    masks = []
    for i in range(na):
        e = enc_from_coords((Ac2[i] - Ac2) % 7, n)
        allowed = ~inF[e]
        bits = np.packbits(allowed.astype(np.uint8), bitorder='little')
        masks.append(int.from_bytes(bits.tobytes(), 'little'))
    quad = 0
    for i in range(na):
        mi = masks[i]
        js = mi & ~((1 << (i + 1)) - 1)
        j = 0
        while js:
            lb = js & -js; j = lb.bit_length() - 1; js ^= lb
            common = mi & masks[j] & ~((1 << (j + 1)) - 1)
            if not common: continue
            cc = common
            while cc:
                lc = cc & -cc; c = lc.bit_length() - 1; cc ^= lc
                dd = common & masks[c] & ~((1 << (c + 1)) - 1)
                if dd:
                    quad += 1; break
    # H basis = nullspace of P
    R, U, piv = rref_with_transform(P)
    pivset = set(piv)
    free = [j for j in range(11) if j not in pivset]
    Hbasis = np.zeros((len(free), 11), dtype=np.int64)
    for r_i, f in enumerate(free):
        Hbasis[r_i, f] = 1
        for h in range(len(piv)):
            Hbasis[r_i, piv[h]] = (-R[h, f]) % 7
    # verify P @ H^T = 0 and rank H = 6
    assert not np.any((P @ Hbasis.T) % 7)
    assert Q.f7_rank(Hbasis) == 6
    # verify H∩B={0} by enumerating H elements directly
    coeffs6 = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int64)
    Helems = (coeffs6 @ Hbasis) % 7
    inB = np.isin(Helems, [0, 1, 6]).all(axis=1)
    nzH = Helems.any(axis=1)
    hB_direct_ok = bool(not np.any(inB & nzH)) and int(inB.sum()) == 1
    # preimages x0 for each r in I: R x = U r with x_free=0, x_piv[h]=(U r)[h]
    x0s = np.zeros((3, 11), dtype=np.int64)
    for idx, r_enc in enumerate(I_enc):
        rc = coords_from_enc([r_enc], n)[0]
        ur = (U @ rc) % 7
        x = np.zeros(11, dtype=np.int64)
        for h in range(len(piv)):
            x[piv[h]] = ur[h]
        assert np.all((P @ x) % 7 == rc % 7)
        x0s[idx] = x
    # materialize explicit C
    pow_list = []
    for x0 in x0s:
        pts = (coeffs6 @ Hbasis + x0) % 7
        pow_list.append(pts)
    Pts = np.concatenate(pow_list, axis=0).astype(np.uint8)
    assert Pts.shape == (3 * 7 ** 6, 11)
    uniq = len(set(map(bytes, Pts)))
    # encode set for duplicate/exact checks
    encP = Pts.astype(np.int64) @ (7 ** np.arange(11, dtype=np.int64))
    uniq_enc = len(np.unique(encP))
    # exact direct zero-conflict via algebraic quotient: (I-I) cap F = {0}; already pair_ok
    claimed_M = 3 * 7 ** 6
    cert = {
        "certificate_id": "lq-p2-w18-k6-M352947-v1",
        "agent": "lq-p2-w18", "pod": "pod2_torus_highd",
        "d": 11, "k": 6, "P": P.tolist(), "rank_P": rankP,
        "H_basis_rows": Hbasis.tolist(),
        "I_coset_reps_F7_5": [int(x) for x in I_enc],
        "I_coords_F7_5": Ic.tolist(),
        "I_triangle_enc": [int(a), int(b), int(bmina)],
        "F_size": int(len(Fenc)), "A_size": int(len(Aenc)),
        "claimed_M": int(claimed_M),
        "checks": {
            "P_rank_5": rankP == 5,
            "H_dim_6": Q.f7_rank(Hbasis) == 6,
            "H_cap_B_trivial_via_P": hB_ok,
            "H_cap_B_trivial_direct": hB_direct_ok,
            "I_pairwise_diffs_avoid_F": pair_ok,
            "no_4clique_in_A_exhaustive": quad == 0,
            "alpha_equals_3": quad == 0 and pair_ok,
            "points_count": int(Pts.shape[0]),
            "points_unique_bytes": uniq == claimed_M,
            "points_unique_base7": uniq_enc == claimed_M,
        },
        "theta_upper_theta7_pow11_float": float(3.3176672073940954 ** 11),
    }
    with open("certificate_k6.json", "w") as f:
        json.dump(cert, f)
    # write witness JSON
    print("writing witness ...", flush=True)
    pts_list = Pts.tolist()
    wit = {
        "witness_id": "lq-p2-w18-k6-M352947-v1",
        "kind": "discrete_z7", "d": 11, "claimed_M": int(claimed_M),
        "points": pts_list,
        "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w18",
                   "method": "subgroup-quotient Z7^11/H, k=6, H=ker(P) with 11 dissociated columns; I={0,a,b} triangle in complement of F=P(B)"},
        "notes": "Exact coset code: 3 cosets of a 6-dim H; |I|=alpha=3; H cap B={0}; |C|=3*7^6=352947. Does NOT beat 440246 threshold; best exact verified quotient M in this work.",
    }
    with open("witness_k6_M352947.json", "w") as f:
        json.dump(wit, f)
    sha_cert = hashlib.sha256(open("certificate_k6.json", "rb").read()).hexdigest()
    sha_wit = hashlib.sha256(open("witness_k6_M352947.json", "rb").read()).hexdigest()
    receipt = {"certificate_sha256": sha_cert, "witness_sha256": sha_wit,
               "witness_bytes": os.path.getsize("witness_k6_M352947.json"),
               "certificate_bytes": os.path.getsize("certificate_k6.json"),
               "checks": cert["checks"], "tri": I_enc,
               "elapsed": round(time.time() - t0, 2)}
    with open("certificate_k6_receipt.json", "w") as f:
        json.dump(receipt, f, indent=1)
    print(json.dumps(receipt, indent=1))

if __name__ == "__main__":
    main()
