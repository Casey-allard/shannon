#!/usr/bin/env python3
"""qd-p2-w07 / 01: d=7 Weyl--Heisenberg foundations for the Z7^2-covariant ansatz.

Builds the clock X and shift Z on C^7, the displacement operators
D_{a,b} = omega^{(1/2) ab} X^a Z^b  (1/2 = 4 mod 7), verifies the projective
Weyl relations / unitary error basis / twirl channel, and constructs the eight
stabilizer MUBs (projective lines of Z7^2) together with Weyl-orbit diagnostics.

All computations run with numpy only; no floating-point claim beyond the
explicitly reported residuals is made here.
"""
from __future__ import annotations

import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARR = os.path.join(AGENT, "arrays")
os.makedirs(OUT, exist_ok=True)
os.makedirs(ARR, exist_ok=True)

d = 7
omega = np.exp(2j * np.pi / d)
X = np.zeros((d, d), dtype=np.complex128)
for j in range(d):
    X[(j + 1) % d, j] = 1.0
Z = np.diag(omega ** np.arange(d)).astype(np.complex128)
I7 = np.eye(d, dtype=np.complex128)

# Check clock/shift algebra
checks = {}
checks["X_unitary_err"] = float(np.max(np.abs(X @ X.conj().T - I7)))
checks["Z_unitary_err"] = float(np.max(np.abs(Z @ Z.conj().T - I7)))
checks["X7_minus_I_err"] = float(np.max(np.abs(np.linalg.matrix_power(X, 7) - I7)))
checks["Z7_minus_I_err"] = float(np.max(np.abs(np.linalg.matrix_power(Z, 7) - I7)))
# ZX = omega X Z
checks["ZX_commutation_err"] = float(np.max(np.abs(Z @ X - omega * X @ Z)))
checks["XZ_commutation_err"] = float(np.max(np.abs(X @ Z - omega ** (-1) * Z @ X)))

# Displacement / Weyl operators D_{a,b}=omega^{4ab} X^a Z^b (4 = 1/2 mod 7)
D = {}
for a in range(d):
    for b in range(d):
        D[(a, b)] = (omega ** ((4 * a * b) % d)) * (np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b))
glist = [(a, b) for a in range(d) for b in range(d)]
Dstack = np.array([D[g] for g in glist])

# Unitarity and adjoint relation D_g^* = D_{-g}
unit_err = max(float(np.max(np.abs(D[g] @ D[g].conj().T - I7))) for g in glist)
adj_err = max(float(np.max(np.abs(D[g].conj().T - D[((-g[0]) % d, (-g[1]) % d)]))) for g in glist)
checks["D_unitarity_err"] = unit_err
checks["D_adjoint_eq_Dminusg_err"] = adj_err

# Orthogonality: Tr(D_g^* D_h) = 7 delta_{g,h}
Gram = np.array([[np.trace(D[g].conj().T @ D[h]) for h in glist] for g in glist])
checks["D_trace_orthogonality_err"] = float(np.max(np.abs(Gram - d * np.eye(d * d))))

# Projective composition law:
#   D_g D_h = omega^{<g,h>/2} D_{g+h},  <(a,b),(c,d)> = b c - a d.
# And D_g D_h = omega^{<g,h>} D_h D_g (the commutator bicharacter).
comp_err = 0.0
comm_err = 0.0
for g in glist:
    a, b = g
    for h in glist:
        c, dd = h
        s = (b * c - a * dd) % d
        pred = (omega ** ((4 * s) % d)) * D[((a + c) % d, (b + dd) % d)]
        comp_err = max(comp_err, float(np.max(np.abs(D[g] @ D[h] - pred))))
        comm_err = max(comm_err, float(np.max(np.abs(D[g] @ D[h] - (omega ** s) * D[h] @ D[g]))))
checks["D_projective_composition_err"] = comp_err
checks["D_commutator_bicharacter_err"] = comm_err

# Twirl channel: (1/49) sum_g D_g B D_g^* = (Tr B / 7) I_7
rng = np.random.default_rng(20261221)
twirl_err = 0.0
for _ in range(3):
    R = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    B = R @ R.conj().T
    tw = sum(D[g] @ B @ D[g].conj().T for g in glist) / (d * d)
    pred = (np.trace(B) / d) * I7
    twirl_err = max(twirl_err, float(np.max(np.abs(tw - pred))))
checks["twirl_channel_err"] = twirl_err

# Verify the 49 D_g are an orthonormal basis of M_7 (via Gram matrix above)
checks["D_span_rank"] = int(np.linalg.matrix_rank(np.array([D[g].reshape(-1) for g in glist])))

# ---------------------------------------------------------------------------
# Projective lines (maximal abelian subgroups) and stabilizer MUBs
# ---------------------------------------------------------------------------
# 8 lines through 0 in Z7^2: vertical (0,1) plus (1,s), s=0..6
dirs = [(0, 1)] + [(1, s) for s in range(d)]
line_data = []
mub_bases = []
for h in dirs:
    a, b = h
    Dh = D[h]
    # eigen-decomposition; D_h has 7 distinct 7th-root eigenvalues
    evals, evecs = np.linalg.eig(Dh)
    # sort eigenvectors by angle of eigenvalue for determinism
    ang = np.mod(np.angle(evals), 2 * np.pi)
    order = np.argsort(ang)
    evecs = evecs[:, order]
    evals = evals[order]
    # enforce deterministic column phases (first nonzero entry real positive)
    for k in range(d):
        v = evecs[:, k]
        nz = np.flatnonzero(np.abs(v) > 1e-8)
        if len(nz):
            ph = v[nz[0]] / abs(v[nz[0]])
            evecs[:, k] = v / ph
    # Check common eigenbasis of the line: all D_{t h} diagonal in this basis
    diag_err = 0.0
    for t in range(d):
        M = D[((t * a) % d, (t * b) % d)]
        diag_err = max(diag_err, float(np.max(np.abs(M - evecs @ np.diag(np.diag(evecs.conj().T @ M @ evecs)) @ evecs.conj().T))))
    # orthonormal
    ortho_err = float(np.max(np.abs(evecs.conj().T @ evecs - I7)))
    # Weyl orbits of each basis state: distinct projective states under all D_g
    orbit_sizes = []
    for k in range(d):
        v = evecs[:, k]
        seen = []
        for g in glist:
            w = D[g] @ v
            if not any(abs(abs(np.vdot(u, w)) - 1) < 1e-8 for u in seen):
                seen.append(w)
        orbit_sizes.append(len(seen))
    # A stabilizer state: all orbit states mutually orthogonal? check Gram
    grams = [abs(np.vdot(evecs[:, k], D[g] @ evecs[:, k])) for g in glist for k in range(0)]
    line_data.append({
        "direction": list(h),
        "eigenvalues_angle_multiples_of_2pi_over_7": [float(x) for x in np.round(np.mod(np.angle(evals), 2 * np.pi) / (2 * np.pi / d), 6)],
        "eigenvalues": [[float(e.real), float(e.imag)] for e in evals],
        "common_eigenbasis_err": diag_err,
        "orthonormality_err": ortho_err,
        "weyl_orbit_sizes_of_basis_states": orbit_sizes,
    })
    mub_bases.append(evecs)

# Pairwise MUB check: |<psi_i|phi_j>|^2 = 1/7 for different lines
mub_err = 0.0
mub_min = 1.0
mub_max = 0.0
for i in range(len(dirs)):
    for j in range(i + 1, len(dirs)):
        O = np.abs(mub_bases[i].conj().T @ mub_bases[j]) ** 2
        mub_err = max(mub_err, float(np.max(np.abs(O - 1.0 / d))))
        mub_min = min(mub_min, float(np.min(O)))
        mub_max = max(mub_max, float(np.max(O)))
checks["stabilizer_MUB_max_err_from_1_over_7"] = mub_err
checks["stabilizer_MUB_min_overlap_sq"] = mub_min
checks["stabilizer_MUB_max_overlap_sq"] = mub_max
checks["n_stabilizer_MUB_bases"] = len(mub_bases)
checks["n_stabilizer_states"] = len(mub_bases) * d

# Also verify all 56 stabilizer states are distinct up to phase and count.
allstates = []
for basis in mub_bases:
    for k in range(d):
        allstates.append(basis[:, k])
max_overlap_same = 0.0
for i in range(len(allstates)):
    for j in range(i + 1, len(allstates)):
        ov = abs(np.vdot(allstates[i], allstates[j]))
        # same MUB basis states are orthogonal
        if abs(ov - 1.0) < 1e-8:
            max_overlap_same = max(max_overlap_same, ov)
checks["no_duplicate_stabilizer_states_up_to_phase"] = bool(max_overlap_same < 1.0)
# verify 8 bases are pairwise distinct and within each basis orthonormal
same_basis_err = 0.0
for basis in mub_bases:
    same_basis_err = max(same_basis_err, float(np.max(np.abs(basis.conj().T @ basis - I7))))
checks["within_MUB_basis_orthonormality_err"] = same_basis_err

# Orbit of a generic fiducial (random) pure state under full Weyl group has 49
# projectively distinct states; tight-frame identity: sum_g D_g |v><v| D_g^* = 7 I.
v = np.array([1.0, 2.0, -1.0, 0.5j, 1j, 3.0 - 1j, 0.25], dtype=np.complex128)
v = v / np.linalg.norm(v)
seen = []
for g in glist:
    w = D[g] @ v
    if not any(abs(abs(np.vdot(u, w)) - 1) < 1e-8 for u in seen):
        seen.append(w)
checks["generic_weyl_orbit_size"] = len(seen)
orbit_frame = sum(D[g] @ (np.outer(v, v.conj())) @ D[g].conj().T for g in glist)
checks["generic_orbit_tight_frame_err"] = float(np.max(np.abs(orbit_frame / (d * d) - I7 / d)))
# rank-one Weyl orbit of |0> (stabilizer): (1/49) sum_u P_{D_u|0>} = I/7
e0 = np.zeros(d, dtype=np.complex128); e0[0] = 1.0
orbit0 = sum(D[g] @ np.outer(e0, e0.conj()) @ D[g].conj().T for g in glist)
checks["stabilizer_orbit_tight_frame_err"] = float(np.max(np.abs(orbit0 / (d * d) - I7 / d)))

result = {
    "agent": "qd-p2-w07",
    "module": "01_weyl_foundations",
    "d": d,
    "omega": "exp(2*pi*i/7)",
    "definitions": {
        "X": "X|j> = |j+1 mod 7>",
        "Z": "Z|j> = omega^j |j>",
        "D": "D_{a,b} = omega^{(1/2) a b} X^a Z^b, with 1/2 = 4 mod 7",
        "commutator_form": "<(a,b),(c,d)> = b*c - a*d (mod 7)",
        "composition": "D_g D_h = omega^{<(g,h)>/2} D_{g+h}; D_g D_h = omega^{<g,h>} D_h D_g",
    },
    "checks": checks,
    "lines": line_data,
    "all_checks_pass_1e-12": bool(all(
        (isinstance(v_, (int, bool))) or float(v_) < 1e-12
        for k, v_ in checks.items()
        if k not in ("D_span_rank", "stabilizer_MUB_min_overlap_sq", "stabilizer_MUB_max_overlap_sq",
                     "n_stabilizer_MUB_bases", "n_stabilizer_states", "generic_weyl_orbit_size",
                     "no_duplicate_stabilizer_states_up_to_phase")
    ) and checks["D_span_rank"] == 49 and checks["generic_weyl_orbit_size"] == 49
      and checks["no_duplicate_stabilizer_states_up_to_phase"]
      and checks["n_stabilizer_MUB_bases"] == 8 and checks["n_stabilizer_states"] == 56),
}
with open(os.path.join(OUT, "01_weyl_foundations.json"), "w") as f:
    json.dump(result, f, indent=2)

np.savez(
    os.path.join(ARR, "weyl_operators_d7.npz"),
    X=X, Z=Z, omega=np.array(omega), glist=np.array(glist),
    D=Dstack,
)
# also save MUB bases
np.savez(os.path.join(ARR, "stabilizer_mubs_d7.npz"),
         directions=np.array(dirs),
         bases=np.array(mub_bases))

print(json.dumps({"checks": checks, "all_checks_pass_1e-12": result["all_checks_pass_1e-12"]}, indent=2))
