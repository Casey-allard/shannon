#!/usr/bin/env python3
"""Expand best independent set of Cay(Z_7^9/H, F) to exact discrete witness + certificate."""
import json, hashlib, sys, time, subprocess
from pathlib import Path
import numpy as np
from lib import *

d = 9
rows = [[2,1,1,0,0,0,0,0,0],[0,2,1,1,0,0,0,0,0],[0,0,2,1,1,0,0,0,0]]
H, piv = rref(rows, d)
assert len(H) == 3
assert valid_subspace(H, d)
P = parity_check(H, d, piv)
F = np.load("F_chain.npy")
I = np.load("best_I_chain.npy")
I = [int(x) for x in I]
m = d - 3
free = [c for c in range(d) if c not in piv]
# representatives: free coords = digits of I, pivot coords = 0
dig = decode(np.array(I, dtype=np.int64), m)  # (L,m)
L = len(I)
reps = np.zeros((L, d), dtype=np.int64)
for j, fc in enumerate(free):
    reps[:, fc] = dig[:, j]
# coset elements: reps[:,None,:] + H combo
idx = np.arange(343, dtype=np.int64)
coeff = np.zeros((343, 3), dtype=np.int64)
for j in range(3):
    coeff[:, j] = (idx // (7 ** j)) % 7
Hb = np.array(H, dtype=np.int64)
Hall = (coeff @ Hb) % 7  # (343,d)
pts = (reps[:, None, :] + Hall[None, :, :]) % 7
pts = pts.reshape(-1, d)
M = pts.shape[0]
assert M == 343 * L
uniq = len(set(map(tuple, pts.tolist())))
assert uniq == M, (uniq, M)
pts_list = [[int(x) for x in row] for row in pts.tolist()]

# exact algebraic checks
Fset = set(int(x) for x in F)
# pairwise cotet differences avoid F (in quotient coords)
import itertools
for a in range(L):
    for b in range(a):
        diff = (dig[a] - dig[b]) % 7
        idxv = int(diff @ np.array(POW7[:m], dtype=np.int64))
        assert idxv not in Fset, (a, b)
# direct pairwise confirmation on quotient independent set done above; also full point-set verify below

witness = {
    "witness_id": "lq-p2-w16-d9-chain-k3-M%d-v1" % M,
    "kind": "discrete_z7",
    "d": d,
    "claimed_M": M,
    "points": pts_list,
    "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w16",
               "method": "subspace quotient Z_7^9/H (k=3, chain support H) + randomized greedy independent set in Cay(Z_7^6,F)"},
    "notes": "Union of %d cosets of H (|H|=343); F=image of {-1,0,1}^9, |F|=%d; L=%d cosets. Does NOT reach M>=41455; exact verified lower-bound witness only." % (L, len(F), L)
}
Path("witness_d9_chain_k3_M%d_v1.json" % M).write_text(json.dumps(witness, separators=(",", ":")))

cert = {
    "certificate_id": "lq-p2-w16-coset-d9-chain-k3-M%d-v1" % M,
    "kind": "subspace_quotient_coset_certificate",
    "d": d, "k": 3, "m": 6, "|H|": 343, "claimed_M": M,
    "H_basis_rref": [[int(x) for x in r] for r in H],
    "pivot_columns": [int(x) for x in piv],
    "free_columns": [int(x) for x in free],
    "parity_check_P": [[int(x) for x in r] for r in P.tolist()],
    "F_size": int(len(F)), "F_degree": int(len(F) - 1),
    "G_order": 7 ** m,
    "coset_indices_I": I,
    "n_cosets": L,
    "construction": "C = union_{y in I} (rep(y) + H); rep(y) has free coordinates = base-7 digits of y and pivot coordinates 0",
    "check_bound": None,
    "sha256": {},
    "verification": {}
}
cert["sha256"]["witness"] = hashlib.sha256(Path("witness_d9_chain_k3_M%d_v1.json" % M).read_bytes()).hexdigest()
Path("coset_cert_d9_chain_k3_M%d_v1.json" % M).write_text(json.dumps(cert, indent=1))
print("M", M, "L", L, "|F|", len(F), "unique", uniq, flush=True)

# run official verifier
sys.path.insert(0, "../../tools")
sys.path.insert(0, "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod2_torus_highd/tools")
import pod2_exact
t0=time.time()
v = pod2_exact.verify_witness_file("witness_d9_chain_k3_M%d_v1.json" % M)
v["elapsed_sec"] = round(time.time()-t0, 2)
Path("verification_d9_chain_k3_M%d_v1.json" % M).write_text(json.dumps(v, indent=1))
print(json.dumps(v, indent=1), flush=True)
bound = pod2_exact.check_bound(M, d)
print("bound", bound, flush=True)
# patch cert
cert["check_bound"] = bound
cert["verification"] = {"ok": v["ok"], "methods": v["verification"].get("methods"), "verification_file": "verification_d9_chain_k3_M%d_v1.json" % M}
cert["sha256"]["witness"] = pod2_exact.sha256_file("witness_d9_chain_k3_M%d_v1.json" % M)
Path("coset_cert_d9_chain_k3_M%d_v1.json" % M).write_text(json.dumps(cert, indent=1))
print("witness sha256", cert["sha256"]["witness"], flush=True)
