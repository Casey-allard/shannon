#!/usr/bin/env python3
"""02 -- explicit non-commuting projective representations at d=7,8.

Builds and verifies:
  * twisted Weyl-Heisenberg reps of Z7^2 with flux s=0..6 (H^2 = F7 classes);
    all s!=0 have unitarily equivalent adjoint action = regular rep on M_7;
  * the metaplectic / Clifford-like normalizer G7 = Z7^2 semidirect Z4 inside U(7):
    translations W_v and Fourier F implementing the order-4 symplectic rotation
    r:(x,y)->(-y,x); the adjoint action Ad on M_7 (r=49) is non-commuting;
  * 3-qubit Pauli (projective Z2^6) and Clifford-like generators in U(8), plus
    Q8, D8, Z8, and the Frobenius Z7 semidirect Z3 monomial rep in U(7) subset U(8);
  * embedding G7 -> U(8)=U(7+1), adjoint orbit structure on M_8 (r=64).
"""
from __future__ import annotations

import itertools
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wlib as W

OUT = os.path.join(os.path.dirname(HERE), "outputs")
OM = W.OMEGA
res = {}

# ---------------------------------------------------------------------------
# A. Twisted Weyl-Heisenberg for Z7^2, flux s in F7
#    W^{(s)}_{a,b} = X^a Z^{s b};  W_v W_w = omega^{s * a' b} W_{v+w}
#    commutator(W_v, W_w) = omega^{s (a' b - a b')} W_{v+w} (checked in 01).
# ---------------------------------------------------------------------------
def weyl_flux(s):
    return W.weyl_ops_7(flux=s)


# exact Ad action on Weyl basis for flux s: Ad_{W^{(s)}_v} W_{a,b} = omega^{s*(v1 b - v2 a)} W_{a,b}
ad_flux = {}
for s in range(7):
    Wops = weyl_flux(s)
    exps = {}
    ok = True
    for v1 in range(7):
        for v2 in range(7):
            U = Wops[W.site_index(v1, v2)]
            for a in range(7):
                for b in range(7):
                    A = Wops[W.site_index(a, b)]
                    L = U @ A @ U.conj().T
                    e = (-s * (v1 * b - v2 * a)) % 7
                    ph = OM ** e
                    if not np.allclose(L, ph * A, atol=1e-10):
                        ok = False
                    exps[(v1, v2, a, b)] = e
    # character injectivity in (v1,v2) for fixed (a,b): rank of the map v -> s*(v1 b - v2 a)
    ad_flux[f"flux_{s}"] = {"ad_action_formula_verified": bool(ok),
                             "distinct_characters": len({tuple((s * (v1 * b - v2 * a)) % 7 for a in range(7) for b in range(7))
                                                          for v1 in range(7) for v2 in range(7)})}
res["weyl_flux_ad"] = ad_flux
res["weyl_flux_equivalence_note"] = (
    "flux 0: Ad is trivial on M_7 (all 49 Weyl basis elements fixed) - abelian characters. "
    "flux s!=0: Ad is the regular representation of Z7^2 (49 distinct characters), "
    "independent of s up to relabeling (a,b)->(s a, s b) of the Weyl basis. "
    "Hence all six non-trivial classes give unitarily equivalent adjoint actions; no new "
    "covariant ansatz at r=49 comes from changing the flux.")

# explicit intertwiner Ad^{(s)} -> Ad^{(1)}: permutation of Weyl labels (a,b)->(s a, s b)
inter = {}
for s in range(1, 7):
    # Ad^{(s)}_v on W^{(s)}_{a,b} has character (a,b)-> s*(v1 b - v2 a).
    # Ad^{(1)}_v on W^{(1)}_{s a, s b} has character (s a, s b) -> (v1 s b - v2 s a) = s*(v1 b - v2 a).
    # so the identity map of labels (keeping W_{a,b} labels) intertwines the two
    # character systems up to the permutation (a,b)->(s a,s b) on the *label index* only.
    # Realized concretely as the diagonal unitary on the Weyl basis? Both act diagonally
    # on the same Weyl basis, so any permutation P_s sending label (a,b) -> (s a,s b)
    # conjugates the character tables: chi^{(s)}_v(a,b) = chi^{(1)}_v(s a, s b).
    ok = True
    for v1 in range(7):
        for v2 in range(7):
            for a in range(7):
                for b in range(7):
                    lhs = (s * (v1 * b - v2 * a)) % 7
                    rhs = ((v1 * (s * b) - v2 * (s * a))) % 7
                    if lhs != rhs:
                        ok = False
    inter[f"flux_{s}_vs_1"] = bool(ok)
res["flux_adjoint_equivalence_label_map"] = inter

# ---------------------------------------------------------------------------
# B. Fourier + metaplectic normalizer in U(7)
# ---------------------------------------------------------------------------
F = W.fourier_7()
X, Z = W.X(7), W.Z(7)
W1 = weyl_flux(1)
# Determine label action of Ad_F: F W_{a,b} F^* = phase * W_{a',b'}
label_map = {}
phi_exps = {}
for a in range(7):
    for b in range(7):
        L = F @ W1[W.site_index(a, b)] @ F.conj().T
        found = None
        for a2 in range(7):
            for b2 in range(7):
                B = W1[W.site_index(a2, b2)]
                # find scalar c with L = c B
                c = np.vdot(B.ravel(), L.ravel()) / 7.0
                if abs(abs(c) - 1) < 1e-8 and np.allclose(L, c * B, atol=1e-9):
                    found = (a2, b2, c)
                    break
            if found:
                break
        assert found is not None, (a, b)
        a2, b2, c = found
        label_map[(a, b)] = (a2, b2)
        phi_exps[(a, b)] = int(round(np.angle(c) * 7 / (2 * np.pi))) % 7
res["Fourier_label_action"] = {
    "map": {f"{a},{b}": list(label_map[(a, b)]) for a in range(7) for b in range(7)},
    "is_rotation_minus_b_a": all(label_map[(a, b)] == ((-b) % 7, a) for a in range(7) for b in range(7)),
    "F4_is_identity": bool(np.allclose(F @ F @ F @ F, np.eye(7), atol=1e-10)),
}
# simpler checks of F relations
Ppar = np.zeros((7, 7), dtype=complex)
for j in range(7):
    Ppar[(-j) % 7, j] = 1.0
res["Fourier_label_action"]["F2_equals_parity"] = bool(np.allclose(F @ F, Ppar, atol=1e-10))
res["Fourier_label_action"]["F4_equals_identity"] = bool(np.allclose(np.linalg.matrix_power(F, 4), np.eye(7), atol=1e-10))

# exact projective relation F W_v F^* = omega^{phi(v)} W_{r v}
rel_ok = True
phi_v = {}
for a in range(7):
    for b in range(7):
        L = F @ W1[W.site_index(a, b)] @ F.conj().T
        rv = label_map[(a, b)]
        c = omega_phase = np.vdot(W1[W.site_index(*rv)].ravel(), L.ravel()) / 7.0
        phi_v[(a, b)] = int(round(np.angle(c) * 7 / (2 * np.pi))) % 7
        if not np.allclose(L, c * W1[W.site_index(*rv)], atol=1e-9):
            rel_ok = False
res["Fourier_label_action"]["projective_relation_verified"] = bool(rel_ok)
res["Fourier_label_action"]["phi_exponents"] = {f"{a},{b}": phi_v[(a, b)] for a in range(7) for b in range(7)}

# non-commutation of the generators (Ad and U level)
noncomm_U = float(np.max(np.abs(F @ W1[W.site_index(1, 0)] - W1[W.site_index(1, 0)] @ F)))
noncomm_Ad = float(np.max(np.abs((F @ W1[W.site_index(1, 0)] @ F.conj().T) @ (W1[W.site_index(1, 0)] @ F @ W1[W.site_index(1, 0)].conj().T @ F.conj().T)
                                 - (W1[W.site_index(1, 0)] @ F @ W1[W.site_index(1, 0)].conj().T @ F.conj().T) @ (F @ W1[W.site_index(1, 0)] @ F.conj().T))))
res["G7_noncommuting"] = {
    "||F X - X F||_max": noncomm_U,
    "ad_noncommutator_norm": noncomm_Ad,
    "F_X_FX_anticommute?": bool(np.allclose(F @ W1[W.site_index(1, 0)] @ F.conj().T,
                                               OM ** phi_v[(1, 0)] * W1[W.site_index(*label_map[(1, 0)])], atol=1e-9)),
}

# orbit decomposition of <r> on the 49 Weyl labels
orbits = []
seen = set()
for a in range(7):
    for b in range(7):
        if (a, b) in seen:
            continue
        orb = []
        cur = (a, b)
        while cur not in seen:
            seen.add(cur)
            orb.append(cur)
            cur = label_map[cur]
        orbits.append(orb)
res["G7_weyl_label_orbits"] = {
    "orbit_sizes": sorted([len(o) for o in orbits], reverse=True),
    "n_orbits": len(orbits),
    "orbits": [[list(x) for x in o] for o in orbits],
}

# explicit representation matrices on C^49 (Weyl basis) for the adjoint action
# Ad_{W_v} = diag(omega^{(v1*b - v2*a)}) ; Ad_F = permutation-with-phases.
def ad_diag(v1, v2):
    return np.array([OM ** ((v1 * b - v2 * a) % 7) for a in range(7) for b in range(7)], dtype=np.complex128)


def ad_F_matrix():
    M = np.zeros((49, 49), dtype=np.complex128)
    for k, (a, b) in enumerate([(a, b) for a in range(7) for b in range(7)]):
        a2, b2 = label_map[(a, b)]
        k2 = W.site_index(a2, b2)
        M[k2, k] = OM ** phi_v[(a, b)]
    return M


ADF = ad_F_matrix()
res["G7_adjoint_representation"] = {
    "ADF_unitary_err": float(np.max(np.abs(ADF.conj().T @ ADF - np.eye(49)))),
    "ADF_order_4": bool(np.allclose(np.linalg.matrix_power(ADF, 4), np.eye(49), atol=1e-9)),
    "ADF_commutes_with_translations_check": None,
}
# check Ad_F Ad_{W_v} Ad_F^* = Ad_{W_{R v}} exactly (projective representation of semidirect group)
Rv = lambda v: ((-v[1]) % 7, v[0] % 7)
okrel = True
for v1 in range(7):
    for v2 in range(7):
        lhs = ADF @ np.diag(ad_diag(v1, v2)) @ ADF.conj().T
        rhs = np.diag(ad_diag(*Rv((v1, v2))))
        if not np.allclose(lhs, rhs, atol=1e-9):
            okrel = False
res["G7_adjoint_representation"]["ADF_AdW_ADFstar_equals_AdW_Rv"] = bool(okrel)
# noncommutation of ADF with a translation diagonal
D10 = np.diag(ad_diag(1, 0))
res["G7_adjoint_representation"]["commutator_norm_ADF_D10"] = float(np.linalg.norm(ADF @ D10 - D10 @ ADF))
# commutant dimension on C^49 = number of orbits = 13
res["G7_adjoint_representation"]["commutant_dimension"] = len(orbits)
res["G7_adjoint_representation"]["rep_dimension"] = 49
# decomposition of the 49-dim rep into G7-irreps: compute characters of ADF powers
# and use the fact the 0-label is fixed by everything => trivial subrep 1.
# The 12 four-orbits each carry a 4-dim induced rep; record trace data.
res["G7_adjoint_representation"]["trace_ADF_k"] = {
    str(k): complex(np.round(np.trace(np.linalg.matrix_power(ADF, k)), 8)) for k in range(4)}

# ---------------------------------------------------------------------------
# C. U(8): 3-qubit Pauli group (projective Z2^6), Clifford generators, and
#    finite subgroups Q8, D8, Z8; plus Frobenius Z7 semidirect Z3 in U(7) subset U(8)
# ---------------------------------------------------------------------------
def kron(*mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


I2 = np.eye(2, dtype=complex)
P_X = np.array([[0, 1], [1, 0]], dtype=complex)
P_Z = np.array([[1, 0], [0, -1]], dtype=complex)
P_H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
P_S = np.array([[1, 0], [0, 1j]], dtype=complex)

# 3-qubit Pauli operators P_{a,b}: tensor of X^{a_k} Z^{b_k}
paulis = []
labels = []
for bits in range(64):
    a1, b1 = (bits >> 0) & 1, (bits >> 1) & 1
    a2, b2 = (bits >> 2) & 1, (bits >> 3) & 1
    a3, b3 = (bits >> 4) & 1, (bits >> 5) & 1
    ops = []
    for a, b in ((a1, b1), (a2, b2), (a3, b3)):
        ops.append((np.linalg.matrix_power(P_X, a) @ np.linalg.matrix_power(P_Z, b)))
    paulis.append(kron(*ops))
    labels.append((a1, b1, a2, b2, a3, b3))
paulis = np.array(paulis)
# closure/orthogonality: tr(P_v P_w) = 8 delta
gram = np.einsum("kij,lij->kl", paulis.conj(), paulis)
# check every product P_k P_l is +/- a Pauli basis element
prod_ok = True
for k in range(0, 64, 7):
    for l in range(0, 64, 5):
        Q = paulis[k] @ paulis[l]
        ov = np.einsum("ij,mij->m", Q.conj(), paulis)
        if abs(np.max(np.abs(ov)) - 8) > 1e-8:
            prod_ok = False
res["U8_pauli"] = {
    "n": 64,
    "orthogonality_max_err": float(np.max(np.abs(gram - 8 * np.eye(64)))),
    "product_closed_up_to_sign_sample": bool(prod_ok),
    "all_unitary": bool(np.allclose(np.einsum("kij,klj->kil", paulis, paulis.conj()), np.broadcast_to(np.eye(8), (64, 8, 8)), atol=1e-9)),
}

# 3-qubit Clifford-like generators (non-commuting Ad): H on qubit1, S on qubit2, CNOT(1->2)
H1 = kron(P_H, I2, I2)
S2 = kron(I2, P_S, I2)
CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)
CNOT12 = kron(CNOT, I2)
res["U8_clifford_generators"] = {
    "H1_S2_noncommute_norm": float(np.max(np.abs(H1 @ S2 - S2 @ H1))),
    "H1_CNOT12_noncommute_norm": float(np.max(np.abs(H1 @ CNOT12 - CNOT12 @ H1))),
    "S2_CNOT12_noncommute_norm": float(np.max(np.abs(S2 @ CNOT12 - CNOT12 @ S2))),
}
# Ad action of H on Pauli labels (Clifford permutes Pauli strings with signs): check conjugation
# maps the Pauli basis to itself => Ad is a signed permutation matrix (monomial).
def ad_is_monomial(U, basis):
    # C_{k} = U P_k U^*; check each is +- one basis element
    ok = True
    perm = []
    for k in range(basis.shape[0]):
        L = U @ basis[k] @ U.conj().T
        ov = np.einsum("ij,mji->m", L, basis.conj())
        m = int(np.argmax(np.abs(ov)))
        if abs(abs(ov[m]) - 8) > 1e-7:
            ok = False
            perm.append(-1)
        else:
            perm.append(m)
    return ok, perm


for name, U in (("H1", H1), ("S2", S2), ("CNOT12", CNOT12)):
    ok, perm = ad_is_monomial(U, paulis)
    res["U8_clifford_generators"][f"{name}_monomial_on_Pauli"] = bool(ok)

# finite subgroups in U(8): Q8 (via 2x2 blocks acting on first qubit), D8, Z8
Q8_mats = {
    "i": np.kron(np.array([[1j, 0], [0, -1j]]), kron(I2, I2)),
    "j": np.kron(np.array([[0, 1], [-1, 0]], dtype=complex), kron(I2, I2)),
    "k": np.kron(np.array([[0, 1j], [1j, 0]], dtype=complex), kron(I2, I2)),
}
# verify Q8 relations i^2=j^2=k^2=ijk=-I
qi, qj, qk = Q8_mats["i"], Q8_mats["j"], Q8_mats["k"]
res["U8_subgroups"] = {
    "Q8_relations": bool(np.allclose(qi @ qi, -np.eye(8)) and np.allclose(qj @ qj, -np.eye(8))
                         and np.allclose(qk @ qk, -np.eye(8)) and np.allclose(qi @ qj @ qk, -np.eye(8))
                         and not np.allclose(qi @ qj, qj @ qi)),
    "D8_generators_X_Z_relation": bool(np.allclose(kron(P_X, I2, I2) @ kron(P_Z, I2, I2), -kron(P_Z, I2, I2) @ kron(P_X, I2, I2))),
    "Z8_generators": "diag(omega8^k) e.g. exp(2pi i/8) on first basis vector",
}
# explicit order-8 unitary Z8 in U(8)
w8 = np.exp(2j * np.pi / 8)
Gz8 = np.diag([w8 ** k for k in range(8)])
res["U8_subgroups"]["Z8_order_8"] = bool(np.allclose(np.linalg.matrix_power(Gz8, 8), np.eye(8)))
# order of group generated by 1-qubit Pauli X,Z with phases: projective V4 / unitary D8 (16 elements)
def closure_group(gens, maxsize=200):
    n = gens[0].shape[0]
    ident = np.eye(n, dtype=complex)
    mats = [ident]
    keys = [np.round(ident.ravel(), 8).astype(complex)]
    changed = True
    while changed and len(mats) < maxsize:
        changed = False
        for A in list(mats):
            for B in gens:
                C = A @ B
                # dedupe by value
                if not any(np.allclose(C, D, atol=1e-8) for D in mats):
                    mats.append(C)
                    changed = True
                    if len(mats) >= maxsize:
                        break
            if len(mats) >= maxsize:
                break
    return len(mats)


D8_1q = closure_group([kron(P_X, I2, I2), kron(P_Z, I2, I2)], maxsize=64)
res["U8_subgroups"]["group_order_1q_Pauli_X_Z"] = D8_1q
res["U8_subgroups"]["Q8_group_order"] = closure_group([qi, qj], maxsize=64)

# Frobenius group Z7 semidirect Z3 in U(7): permutation matrices of x -> 2x + b on F7
# (multiplier 2 has order 3 mod 7).
def perm_mat_7(perm):
    M = np.zeros((7, 7), dtype=complex)
    for j, pj in enumerate(perm):
        M[pj, j] = 1.0
    return M


transl = perm_mat_7([(j + 1) % 7 for j in range(7)])
mult2 = perm_mat_7([(2 * j) % 7 for j in range(7)])
# mult2 transl mult2^{-1}: x -> 2( x+1 ) with inverse map x->4x => x -> 2x+2? check order/closure
frob_gen = [transl, mult2]
# generate group as permutation matrices (max 21)
def closure_perm(gens, n=7, maxsize=64):
    ident = tuple(range(n))
    gens_t = [tuple(int(np.argmax(M[:, j])) for j in range(n)) for M in gens]
    seen = {ident}
    frontier = [ident]
    while frontier:
        new = []
        for cur in frontier:
            for g in gens_t:
                nxt = tuple(g[cur[i]] for i in range(n))
                if nxt not in seen:
                    seen.add(nxt)
                    new.append(nxt)
        frontier = new
    return len(seen), seen


order_frob, _ = closure_perm([transl, mult2], 7)
res["U7_Frobenius_Z7semidirectZ3"] = {
    "permutation_group_order": order_frob,
    "in_U7": True,
    "note": "monomial rep on C^7; cannot act as graph automorphisms of C7^2 because |Aut(C7^2)|=392 is not divisible by 3",
}

# Embedding of G7 = Z7^2 semidirect Z4 into U(8) = U(7+1) via block diag(U_7,1):
# adjoint representation on M_8 (64-dim) = M_7 (49) + C^7 + (C^7)^* + C.
# Dimension 64 = 49+7+7+1.  We record the block dimensions and the fact that the
# stabilizer F acts on M_7 with 13 orbits etc.
res["G7_in_U8_block7plus1"] = {
    "block_dimension": 8,
    "M8_decomposition_under_Ad": [49, 7, 7, 1],
    "note": "G7 acts via diag(U_7,1); all orders/relations inherited from U(7) block. "
            "Ad on M_8 is a 64-dim unitary rep with non-commuting image; rho invariant "
            "can live on all four blocks.",
}

# ---------------------------------------------------------------------------
# D. classification summary of finite subgroups of U(7),U(8) relevant to C7^2
# ---------------------------------------------------------------------------
res["classification_summary"] = {
    "U7": [
        "Z7^2 projective: 7 cocycle classes in H^2(Z7^2,U(1))=Z7; flux 0 = trivial (commuting chars); "
        "flux 1..6 = Heisenberg, Ad on M_7 = regular rep (abelian!), all six adjoint-equivalent.",
        "Z7^2 semidirect C4 = metaplectic/Clifford-like normalizer: non-abelian, non-commuting Ad; "
        "C4 is the unique non-trivial subgroup of D8 contained in SL(2,7) (unitary-implementable linear parts).",
        "Z7^2 semidirect Z2 generated by -I: non-abelian, realizable via parity P (P W_v P^* = W_{-v}); Ad on M_7 non-commuting.",
        "Z7 semidirect Z3 (Frobenius, order21) embeds in U(7) as monomial/permutation rep, but cannot act on C7^2 "
        "by graph automorphisms (3 does not divide 392).",
        "Subgroups L<=D8 containing det=-1 elements (reflections) are anti-symplectic: they cannot be implemented "
        "by unitary conjugation on the Heisenberg irreps (would need antiunitary).",
    ],
    "U8": [
        "3-qubit Pauli group: projective rep of Z2^6 on C^8 (order 128 with phases, 64 Weyl operators); "
        "Ad on M_8 = regular rep of Z2^6 (abelian, 64 characters) -- this is the 'abelian character' case in disguise.",
        "3-qubit Clifford-like generators H1,S2,CNOT12: Ad on M_8 is non-abelian and permutes the 64 Pauli operators "
        "(monomial/signed permutations).",
        "Q8 has a 2-dim irrep embedded in U(8); D8 (1-qubit Pauli X,Z) and Z8 (diagonal phases) are finite "
        "subgroups of U(8). None contains an order-7 element so none can be transitive on 49 sites.",
        "Z7^2 semidirect C4 embeds in U(8) via 7+1 block; its Ad 64-dim rep decomposes as 49+7+7+1.",
        "No subgroup of U(8) of order divisible by 49 can act transitively on 49 sites unless its 7-Sylow "
        "comes from the 7-dimensional Heisenberg block (dim 8 representation of Z7^2 semidirect L is 7+1 or 1^8).",
    ],
}

W.jdump(res, os.path.join(OUT, "02_projective_reps.json"))
print(json.dumps({k: res[k] for k in ("flux_adjoint_equivalence_label_map", "G7_noncommuting",
                                       "G7_weyl_label_orbits", "G7_adjoint_representation",
                                       "U8_pauli", "U8_clifford_generators", "U8_subgroups",
                                       "U7_Frobenius_Z7semidirectZ3")}, indent=1, default=str))
