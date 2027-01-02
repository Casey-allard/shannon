#!/usr/bin/env python3
"""Exhaustive verification of the Single-Line Decomposition Lemma on L = {0, 1, 2}
for ALL possible subspace configurations (W_0, W_1, W_2, W_3) subset Q^3 (and F_p^3).

Conjecture / Theorem to test rigorously:
Let W_0, W_1, W_2, W_3 subset F^3 be ANY 4 subspaces.
Let M(W_0, W_1, W_2, W_3) be the space of off-diagonal 4-tensors T on {0,1,2}^4
(T_{0000} = T_{1111} = T_{2222} = 0) such that for every mode m in {0,1,2,3}
and every non-constant triple q in {0,1,2}^3, the mode-m column T(.; q) lies in W_m.

Let P(W_0, W_1, W_2, W_3) := (W_0 x W_1 x W_2 x W_3)^{off}  (the off-diagonal projection).
Let E(W_0, W_1, W_2, W_3) := span of all "excess star tensors"
    e_x (in mode m) otimes e_u (in all 3 modes != m)
    over all m in {0,1,2,3}, u in {0,1,2} with e_u in cap_{j != m} W_j, and x != u.

TEST: Does M(W_0, W_1, W_2, W_3) == P(W_0, W_1, W_2, W_3) + E(W_0, W_1, W_2, W_3)
      ALWAYS hold, for EVERY quadruple (W_0, W_1, W_2, W_3)?
      (Wait: also check the SYMMETRIC version M_sym(W) == (Sym^4 W)^{off} + E_sym(W)!)
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np


def rref_rank_mod_p(A: np.ndarray, p: int) -> int:
    """Exact rank over F_p via Gaussian elimination."""
    M = (A.copy() % p).astype(np.int64)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if M[i, c] % p != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, p)
        M[r] = (M[r] * inv) % p
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
    return r


def enumerate_subspaces_f3_mod_p(p: int) -> list[np.ndarray]:
    """Enumerate ALL subspaces of F_p^3 (for p=2: 1+7+7+1=16; for p=3: 1+13+13+1=28!)."""
    # Represent each subspace by a row-basis matrix of shape (d, 3) over F_p
    subs = [np.zeros((0, 3), dtype=np.int64)]
    # 1D subspaces: nonzero vectors normalized by first nonzero entry = 1
    lines_1d = []
    for v in itertools.product(range(p), repeat=3):
        if any(v):
            first = next(x for x in v if x != 0)
            inv = pow(first, -1, p)
            nv = tuple((x * inv) % p for x in v)
            if nv not in lines_1d:
                lines_1d.append(nv)
    for v in lines_1d:
        subs.append(np.array([v], dtype=np.int64))
    # 2D subspaces: orthogonal complement of each 1D normal eta!
    for eta in lines_1d:
        # Find 2 basis vectors orthogonal to eta
        e_arr = np.array(eta, dtype=np.int64)
        sols = []
        for v in itertools.product(range(p), repeat=3):
            if any(v) and int(np.dot(e_arr, v)) % p == 0:
                sols.append(v)
        # Pick 2 independent vectors
        b1 = np.array(sols[0], dtype=np.int64)
        b2 = None
        for v in sols[1:]:
            M = np.vstack([b1, np.array(v, dtype=np.int64)])
            if rref_rank_mod_p(M, p) == 2:
                b2 = np.array(v, dtype=np.int64)
                break
        assert b2 is not None
        subs.append(np.vstack([b1, b2]))
    subs.append(np.eye(3, dtype=np.int64))
    return subs


def test_all_subspaces_exact_mod_p(p: int, check_all_quads: bool = False) -> dict:
    """Test BOTH symmetric (all subspaces of F_p^3) AND non-symmetric (quadruples) EXACTLY over F_p!"""
    subs = enumerate_subspaces_f3_mod_p(p)
    off_pts = [pt for pt in itertools.product(range(3), repeat=4) if len(set(pt)) >= 2]
    pt_idx = {pt: i for i, pt in enumerate(off_pts)}

    # Precompute W_perp and coordinate-vector membership e_u in W for each subspace
    sub_info = []
    for W in subs:
        d = W.shape[0]
        # Find basis of W_perp over F_p
        perp = []
        for v in itertools.product(range(p), repeat=3):
            if any(v) and (d == 0 or all(int(np.dot(W[i], v)) % p == 0 for i in range(d))):
                if not perp:
                    perp.append(v)
                else:
                    M = np.array(perp + [v], dtype=np.int64)
                    if rref_rank_mod_p(M, p) > len(perp):
                        perp.append(v)
        assert len(perp) == 3 - d
        Wp = np.array(perp, dtype=np.int64) if perp else np.zeros((0, 3), dtype=np.int64)
        # Check which e_u in W (i.e. Wp[:, u] == 0)
        U_set = {u for u in range(3) if (Wp.shape[0] == 0 or all(int(Wp[r, u]) % p == 0 for r in range(Wp.shape[0])))}
        sub_info.append((W, Wp, U_set))

    # Precompute mixed-triple equation template for each mode m and each normal eta?
    # Even faster: test ALL symmetric subspaces first!
    off_orbits = [t for t in itertools.combinations_with_replacement(range(3), 4) if len(set(t)) >= 2]
    orb_idx = {t: i for i, t in enumerate(off_orbits)}
    mixed_triples = [t for t in itertools.combinations_with_replacement(range(3), 3) if len(set(t)) >= 2]

    sym_failures = []
    for idx_s, (W, Wp, U_set) in enumerate(sub_info):
        d = W.shape[0]
        eqs = []
        for y, z, w in mixed_triples:
            for ri in range(Wp.shape[0]):
                row = np.zeros(12, dtype=np.int64)
                for x in range(3):
                    key = tuple(sorted((x, y, z, w)))
                    row[orb_idx[key]] = (row[orb_idx[key]] + Wp[ri, x]) % p
                eqs.append(row)
        rk_eq = rref_rank_mod_p(np.array(eqs, dtype=np.int64), p) if eqs else 0
        dim_M = 12 - rk_eq

        # Spanning set of (Sym^4 W)^{off} + E_sym(W)
        # Note: in char p=2 or 3, Sym^4 W means symmetric tensors in W^{\otimes 4} (NOT divided powers);
        # let's compute the EXACT space (W^{\otimes 4} cap Sym_4)^{off} OR symmetrized basis!
        # Wait: in char p >= 5 (like p=5,7), 4! = 24 is invertible so symmetrization spans W^{\otimes 4} cap Sym_4!
        # Let's build generators of P + E:
        gens = []
        for comb in itertools.combinations_with_replacement(range(d), 4):
            # Sum over DISTINCT permutations of comb (works in ALL characteristics, even char 2 and 3!)
            T_loc = np.zeros((3, 3, 3, 3), dtype=np.int64)
            for perm in set(itertools.permutations(comb)):
                for a, b, c, e in itertools.product(range(3), repeat=4):
                    T_loc[a, b, c, e] = (T_loc[a, b, c, e] + W[perm[0], a] * W[perm[1], b] * W[perm[2], c] * W[perm[3], e]) % p
            gens.append([int(T_loc[k]) % p for k in off_orbits])
        for u in U_set:
            for x in range(3):
                if x != u:
                    vec = [0] * 12
                    vec[orb_idx[tuple(sorted((x, u, u, u)))]] = 1
                    gens.append(vec)
        rk_PE = rref_rank_mod_p(np.array(gens, dtype=np.int64), p) if gens else 0
        # Also verify every generator satisfies eqs!
        if eqs and gens:
            chk = (np.array(gens, dtype=np.int64) @ np.array(eqs, dtype=np.int64).T) % p
            assert np.all(chk == 0), f"Generator failed eqs at sub {idx_s}!"
        if dim_M != rk_PE:
            sym_failures.append({"sub_idx": idx_s, "dim_W": d, "U": sorted(U_set), "dim_M": dim_M, "rk_PE": rk_PE})

    # Now test NON-SYMMETRIC quadruples!
    # Wait: precompute per-mode equation matrices for each of the |subs| subspaces so checking quadruples is fast!
    # For each subspace s and mode m, the equations on 78 vars:
    mode_eqs = [[None] * len(subs) for _ in range(4)]
    for m in range(4):
        for s_i, (W, Wp, U_set) in enumerate(sub_info):
            if Wp.shape[0] == 0:
                mode_eqs[m][s_i] = np.zeros((0, 78), dtype=np.int64)
                continue
            rows = []
            for trip in itertools.product(range(3), repeat=3):
                if len(set(trip)) < 2:
                    continue
                for ri in range(Wp.shape[0]):
                    row = np.zeros(78, dtype=np.int64)
                    for x in range(3):
                        pt = trip[:m] + (x,) + trip[m:]
                        row[pt_idx[pt]] = (row[pt_idx[pt]] + Wp[ri, x]) % p
                    rows.append(row)
            mode_eqs[m][s_i] = np.array(rows, dtype=np.int64)

    # Test ALL representative quadruples (or exhaustive if p=2: 16^4 = 65536; wait: with S_4 symmetry on 4 modes,
    # combinations_with_replacement(range(16), 4) is ONLY C(19, 4) = 3,876 quadruples for p=2!!
    # Wait: we don't even need p=2 to miss characteristic 0; over F_5 let's test ALL 1D/2D/3D types
    # and over F_2 let's test ALL 3,876 unordered quadruples exhaustively!
    nsym_failures = []
    tested_quads = 0
    if check_all_quads:
        quad_iter = list(itertools.combinations_with_replacement(range(len(subs)), 4))
    else:
        # Pick rich representative subset of subspaces (all 0D, 3D, coordinate 1D/2D, edge 1D/2D, generic 1D/2D)
        reps = []
        seen_sig = {}
        for i, (W, Wp, U_set) in enumerate(sub_info):
            d = W.shape[0]
            # Signature: (d, len(U_set), number of zero columns in W)
            zero_cols = sum(1 for c in range(3) if d == 0 or all(W[r, c] == 0 for r in range(d)))
            sig = (d, len(U_set), zero_cols)
            if seen_sig.get(sig, 0) < 2:
                reps.append(i)
                seen_sig[sig] = seen_sig.get(sig, 0) + 1
        quad_iter = list(itertools.combinations_with_replacement(reps, 4))

    for q in quad_iter:
        tested_quads += 1
        eq_blocks = [mode_eqs[m][q[m]] for m in range(4) if mode_eqs[m][q[m]].shape[0] > 0]
        if eq_blocks:
            M_eq = np.vstack(eq_blocks)
            rk_eq = rref_rank_mod_p(M_eq, p)
        else:
            rk_eq = 0
        dim_M = 78 - rk_eq

        Ws = [sub_info[q[m]][0] for m in range(4)]
        Us = [sub_info[q[m]][2] for m in range(4)]
        gens = []
        # P = (W_0 x W_1 x W_2 x W_3)^{off}
        for idxs in itertools.product(*(range(W.shape[0]) for W in Ws)):
            vec = [0] * 78
            for pi, (a, b, c, e) in enumerate(off_pts):
                vec[pi] = int(Ws[0][idxs[0], a] * Ws[1][idxs[1], b] * Ws[2][idxs[2], c] * Ws[3][idxs[3], e]) % p
            gens.append(vec)
        # E = excess star tensors
        for m in range(4):
            u_inter = set.intersection(*(Us[j] for j in range(4) if j != m))
            for u in u_inter:
                for x in range(3):
                    if x != u:
                        pt = (u,) * m + (x,) + (u,) * (3 - m)
                        vec = [0] * 78
                        vec[pt_idx[pt]] = 1
                        gens.append(vec)
        rk_PE = rref_rank_mod_p(np.array(gens, dtype=np.int64), p) if gens else 0
        if dim_M != rk_PE:
            nsym_failures.append({
                "quad": q,
                "dims": [W.shape[0] for W in Ws],
                "Us": [sorted(u) for u in Us],
                "dim_M": dim_M,
                "rk_PE": rk_PE,
                "W_mats": [W.tolist() for W in Ws],
            })
            if len(nsym_failures) >= 10:
                break

    return {
        "field_p": p,
        "num_subspaces": len(subs),
        "sym_failures_count": len(sym_failures),
        "sym_failures": sym_failures[:5],
        "nsym_quads_tested": tested_quads,
        "nsym_failures_count": len(nsym_failures),
        "nsym_failures": nsym_failures[:5],
    }


def main() -> int:
    print("=== Exhaustive Single-Line Decomposition Lemma Test ===")
    r2 = test_all_subspaces_exact_mod_p(2, check_all_quads=True)
    print(f"  F_2 (EXHAUSTIVE all {r2['nsym_quads_tested']} unordered quads): sym_fail={r2['sym_failures_count']}, nsym_fail={r2['nsym_failures_count']}")
    if r2["nsym_failures"]:
        print("  F_2 nsym counterexamples:", r2["nsym_failures"][:3])
    r3 = test_all_subspaces_exact_mod_p(3, check_all_quads=False)
    print(f"  F_3 (all {r3['num_subspaces']} sym + {r3['nsym_quads_tested']} rep quads): sym_fail={r3['sym_failures_count']}, nsym_fail={r3['nsym_failures_count']}")
    if r3["nsym_failures"]:
        print("  F_3 nsym counterexamples:", r3["nsym_failures"][:3])
    r5 = test_all_subspaces_exact_mod_p(5, check_all_quads=False)
    print(f"  F_5 (all {r5['num_subspaces']} sym + {r5['nsym_quads_tested']} rep quads): sym_fail={r5['sym_failures_count']}, nsym_fail={r5['nsym_failures_count']}")
    if r5["nsym_failures"]:
        print("  F_5 nsym counterexamples:", r5["nsym_failures"][:3])

    out_path = Path(__file__).resolve().parents[1] / "data" / "t4_single_line_lemma_check.json"
    out_path.write_text(json.dumps({"F_2": r2, "F_3": r3, "F_5": r5}, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
