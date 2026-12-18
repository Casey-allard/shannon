#!/usr/bin/env python3
"""Decode Track 2 coset quotient solutions to explicit Z_7^d coordinates and zero-float verify."""
import os
import subprocess
import sys
from track1_groups import _rref_f7, _nullspace_f7
from verify_witness import save_witness
from solve_mwis import solve_graph

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
RES = os.path.join(BASE, "results")


def decode_coset_solution(d, k, P_flat, coset_indices, out_prefix, meta=None):
    r = d - k
    P = [P_flat[i * d : (i + 1) * d] for i in range(r)]
    G_basis = _nullspace_f7(P, r) if False else _nullspace_f7(P, d)
    assert len(G_basis) == k, f"Expected rank {k}, got {len(G_basis)}"
    # Generate all 7^k elements of L
    import itertools
    L_pts = []
    for coeffs in itertools.product(range(7), repeat=k):
        v = [0] * d
        for ci, c in enumerate(coeffs):
            if c:
                for j in range(d):
                    v[j] = (v[j] + c * G_basis[ci][j]) % 7
        L_pts.append(tuple(v))
    assert len(set(L_pts)) == 7**k

    # For each syndrome index s in coset_indices, find particular solution x_0 with P x_0 = s (mod 7)
    # Build lookup from syndrome (r-tuple) -> one representative x_0 in F_7^d!
    # Actually since r <= 5, solve P x_0 = s directly via RREF of [P | I_r]!
    aug = [P[i][:] + [1 if j == i else 0 for j in range(r)] for i in range(r)]
    pivs, aug_rref = _rref_f7(aug, d + r)
    assert len(pivs) == r
    # Notice P has pivot columns pivs; setting non-pivot columns to 0 gives x_0[pivs[i]] = (R * s)[i]!
    # Let's extract the r x r inverse-on-pivots matrix R = aug_rref[:, d:]!
    R = [row[d:] for row in aug_rref]

    all_pts = []
    for s_idx in coset_indices:
        s_vec = []
        t = int(s_idx)
        for _ in range(r):
            s_vec.append(t % 7)
            t //= 7
        x0 = [0] * d
        for ri, pc in enumerate(pivs):
            val = sum(R[ri][j] * s_vec[j] for j in range(r)) % 7
            x0[pc] = val
        # Check P x0 == s_vec
        for i in range(r):
            assert sum(P[i][j] * x0[j] for j in range(d)) % 7 == s_vec[i]
        for lv in L_pts:
            all_pts.append(tuple((x0[j] + lv[j]) % 7 for j in range(d)))

    txt_path, json_path = save_witness(all_pts, d, out_prefix, meta=meta)
    print(f"[COSET DECODED] d={d} k={k} M={len(all_pts)} verified_edges=0 -> {txt_path}")
    return txt_path, json_path


if __name__ == "__main__":
    # Parse a scan_full output file, optionally refine with CP-SAT, and decode!
    if len(sys.argv) < 2:
        print("Usage: decode_coset_and_check.py <scan_out.txt> [cpsat_time=0]")
        sys.exit(1)
    scan_file = sys.argv[1]
    tlim = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    lines = open(scan_file).read().splitlines()
    hdr = dict(kv.split("=") for kv in lines[0].split() if "=" in kv)
    d = int(hdr["d"])
    k = int(hdr["k"])
    P_flat = [int(x) for x in lines[1].split()[1:]]
    sol = [int(x) for x in lines[2].split()[1:]]

    if tlim > 0:
        pfile = scan_file + ".P"
        gfile = scan_file + ".a2gr"
        with open(pfile, "w") as f:
            f.write(" ".join(str(x) for x in P_flat) + "\n")
        subprocess.run([ENGINE, "coset_graph", str(d), str(k), pfile, gfile, "10"], check=True)
        res = solve_graph(gfile, time_limit=tlim, workers=10, verbose=True)
        if res["obj"] // (7**k) > len(sol):
            sol = res["selected_reps"]

    out_prefix = os.path.join(RES, f"decoded_coset_d{d}_k{k}_M{len(sol)*(7**k)}")
    decode_coset_solution(
        d,
        k,
        P_flat,
        sol,
        out_prefix,
        meta={"source": scan_file, "P": P_flat, "cosets": len(sol), "k": k},
    )
