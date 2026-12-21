#!/usr/bin/env python3
"""qd-p2-w03 Round-2 tself-contained independent orbit/representation audit of
the 10 V_Q reduced blocks.

Rebuilds from first principles (numpy only; no imports from Pod1/W06 code):
  * Aut(C7^2) = (D14 x D14) : S2, order 392; D4(Q0) stabilizer of the 2x2 square
    Q0 = {(0,0),(0,1),(1,0),(1,1)}, order 8, r=(x,y)->(1-y,x), s=(x,y)->(y,x).
  * D4 character table, vertex multiplicities (A1,A2,B1,B2,E) = (10,3,6,6,12)
    both by character inner products and by explicit projector ranks, plus
    orthonormal D4-adapted bases with intertwining checks.
  * Word space W = span{1} U {A_{j,x}}, dim 540 = 1 + m*49 at m=11, with the
    H0 = S_{m-1} x D4(Q0) action. S_{m-1} permutation module C^{m-1} =
    triv + std (dim m-2=9); decomposition of W and of the doubled space
    W (+) W (H-word and V_Q-word sectors) into the 10 H0 irreps.
  * Projector ranks in W and W(+)W, copy counts (triv/std), reduced block
    sizes 2b, full dim sum d_sigma*(2b) = 1080, realified svec dims 4b and row
    counts nreal(nreal+1)/2 summing to 13,552.
  * Comparison with Pod1 round-1 vq_blocks_meta.json / vq_blocks.npz and
    round-2 model/VQ_blocks_meta.json / VQ_blocks_rowmajor.npz, hashes,
    VQ_psd_dims/labels, and an independent evaluation of the exported blocks
    at the round-1 SCS candidate (union min eigenvalue check).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
R1_POD1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R2_POD1 = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq"
MODEL = R2_POD1 / "model"
OUT = AGENT / "outputs"
LOGS = OUT / "logs"
for _d in (OUT, LOGS):
    _d.mkdir(parents=True, exist_ok=True)

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]
VIDX = {v: k for k, v in enumerate(VERT)}
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
Q0_IDX = [VIDX[v] for v in Q0]
M11 = 11
KMSG = M11 - 1


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def log(msg):
    line = str(msg)
    print(line, flush=True)
    with open(LOGS / "audit_vq_representation.log", "a") as fh:
        fh.write(line + "\n")


def affine_perm(sw, s1, s2, c1, c2):
    p = np.empty(NV, dtype=np.int32)
    for i, (x, y) in enumerate(VERT):
        if sw:
            xx, yy = (s1 * y + c1) % 7, (s2 * x + c2) % 7
        else:
            xx, yy = (s1 * x + c1) % 7, (s2 * y + c2) % 7
        p[i] = VIDX[(int(xx), int(yy))]
    return p


def main():
    t_start = time.time()
    log_path = LOGS / "audit_vq_representation.log"
    if log_path.exists():
        log_path.unlink()
    report = {"agent": "qd-p2-w03", "step": "vq_orbit_representation_audit",
              "task": "task-42", "m": M11}

    # ------------------------------------------------------------------
    # 0. input hashes
    # ------------------------------------------------------------------
    inputs = {
        "round1_meta": R1_POD1 / "vq_blocks_meta.json",
        "round1_blocks_npz": R1_POD1 / "vq_blocks.npz",
        "round2_meta": MODEL / "VQ_blocks_meta.json",
        "round2_blocks_npz": MODEL / "VQ_blocks_rowmajor.npz",
        "interface": R2_POD1 / "VQ_MODEL_INTERFACE.md",
        "model_sha_json": MODEL / "VQ_MODEL_SHA256.json",
        "psd_dims": MODEL / "VQ_psd_dims.npy",
        "psd_labels": MODEL / "VQ_psd_labels.json",
        "scs_probe_x": R1_POD1 / "scs_probe_x.npz",
        "reduction_map": R1_POD1 / "reduction_map.npz",
    }
    report["inputs"] = {}
    for k, p in inputs.items():
        report["inputs"][k] = {"path": str(p), "exists": bool(p.exists()),
                               "bytes": p.stat().st_size if p.exists() else None,
                               "sha256": sha256_file(p) if p.exists() else None}
        log(f"input {k}: exists={p.exists()} sha={report['inputs'][k]['sha256']}")

    # ------------------------------------------------------------------
    # 1. Aut(C7^2), D4(Q0)
    # ------------------------------------------------------------------
    aut = {}
    for sw in (0, 1):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for c1 in range(7):
                    for c2 in range(7):
                        aut[(sw, s1, s2, c1, c2)] = affine_perm(sw, s1, s2, c1, c2)
    assert len(aut) == 392
    # closure: a[b] in set for all pairs
    enc = {p.tobytes() for p in aut.values()}
    # check group closure on a deterministic subset + all pairs is fast enough
    closure_ok = True
    n_checked = 0
    for a in aut.values():
        for b in aut.values():
            if a[b].tobytes() not in enc:
                closure_ok = False
                break
            n_checked += 1
        if not closure_ok:
            break
    assert closure_ok, "Aut closure failed"
    # identity and inverses implied by finite closed subset of S49
    qset = set(Q0_IDX)
    d4 = {k: p for k, p in aut.items() if set(int(p[u]) for u in Q0_IDX) == qset}
    assert len(d4) == 8
    rkey = (1, -1, 1, 1, 0)   # (x,y)->(1-y,x)
    skey = (1, 1, 1, 0, 0)    # (x,y)->(y,x)
    r = aut[rkey]
    s = aut[skey]
    assert r.tobytes() in {p.tobytes() for p in d4.values()}
    assert s.tobytes() in {p.tobytes() for p in d4.values()}

    def comp(a, b):  # a after b
        return a[b]

    ident = np.arange(NV, dtype=np.int32)
    r2 = comp(r, r)
    r3 = comp(r2, r)
    r4 = comp(r3, r)
    assert np.array_equal(r4, ident)
    assert np.array_equal(comp(s, s), ident)
    assert np.array_equal(comp(comp(s, r), s), r3)  # s r s = r^{-1} = r^3
    # D4 elements indexed (k,j): r^k s^j, as comp(rk,s^j)
    d4_elems = []
    seen = set()
    for k in range(4):
        rk = ident
        for _ in range(k):
            rk = comp(r, rk)
        for j in (0, 1):
            p = rk if j == 0 else comp(rk, s)
            assert p.tobytes() in {q.tobytes() for q in d4.values()}
            assert p.tobytes() not in seen
            seen.add(p.tobytes())
            d4_elems.append((k, j, p))
    assert len(d4_elems) == 8
    report["group"] = {
        "aut_order": len(aut), "aut_closure_checked_pairs": n_checked,
        "aut_closure_ok": bool(closure_ok),
        "d4_order": len(d4),
        "r_map": "r(x,y)=(1-y mod 7, x)", "s_map": "s(x,y)=(y, x)",
        "q0_vertices": Q0, "q0_indices": Q0_IDX,
        "r4_identity": True, "s2_identity": True, "srs_equals_rinv": True,
    }
    log(f"Aut order 392 closure={closure_ok}; D4(Q0) order {len(d4)}; relations OK")

    # ------------------------------------------------------------------
    # 2. D4 characters, irreps, multiplicities, bases
    # ------------------------------------------------------------------
    # explicit r,s matrices for E (2D irrep)
    R_E = np.array([[0.0, -1.0], [1.0, 0.0]])
    S_E = np.array([[1.0, 0.0], [0.0, -1.0]])
    assert np.allclose(np.linalg.matrix_power(R_E, 4), np.eye(2))
    assert np.allclose(S_E @ S_E, np.eye(2))
    assert np.allclose(S_E @ R_E @ S_E, np.linalg.matrix_power(R_E, 3))

    def rep_mat(k, j):
        M = np.linalg.matrix_power(R_E, k)
        if j:
            M = M @ S_E
        return M

    def chi(name, k, j):
        if name == "A1":
            return 1
        if name == "A2":
            return -1 if j else 1
        if name == "B1":
            return -1 if k % 2 else 1
        if name == "B2":
            return -1 if (k + j) % 2 else 1
        if name == "E":
            return float(np.trace(rep_mat(k, j)))
        raise ValueError(name)

    irreps = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}
    # orthogonality of characters via class sizes
    # classes: e (0,0); r2 (2,0); r,r3 (1,0),(3,0); s,r2s (0,1),(2,1); rs,r3s (1,1),(3,1)
    # sum over all 8 elements / 8
    orth = {}
    for a in irreps:
        for b in irreps:
            ip = sum(chi(a, k, j) * chi(b, k, j) for (k, j, _) in d4_elems) / 8.0
            orth[f"{a},{b}"] = float(ip)
    char_orth_ok = all(abs(orth[f"{a},{b}"] - (1.0 if a == b else 0.0)) < 1e-12
                       for a in irreps for b in irreps)
    assert char_orth_ok
    dim_sq = sum(d * d for d in irreps.values())
    assert dim_sq == 8

    # vertex permutation matrices U_(k,j) and fixed-point character
    U = {}
    fixed = {}
    for (k, j, p) in d4_elems:
        M = np.zeros((NV, NV), dtype=np.float64)
        M[p, np.arange(NV)] = 1.0
        U[(k, j)] = M
        fixed[(k, j)] = int(np.sum(p == np.arange(NV)))
    c_mult = {}
    for name, d in irreps.items():
        val = sum(chi(name, k, j) * fixed[(k, j)] for (k, j, _) in d4_elems) / 8.0
        c_mult[name] = int(round(val))
        assert abs(val - round(val)) < 1e-10
    vertex_dim_check = sum(irreps[n] * c_mult[n] for n in irreps)
    assert c_mult == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}
    assert vertex_dim_check == 49
    report["d4"] = {
        "vertex_fixed_counts": {f"{k},{j}": fixed[(k, j)] for (k, j, _) in d4_elems},
        "character_inner_products": orth,
        "character_orthogonality_ok": bool(char_orth_ok),
        "sum_irrep_dim_squared": int(dim_sq),
        "irrep_dims": irreps,
        "vertex_multiplicities_c": c_mult,
        "vertex_dimension_identity": int(vertex_dim_check),
    }

    # explicit projectors and bases
    bases = {}
    proj_checks = {}
    for name, d in irreps.items():
        P = np.zeros((NV, NV), dtype=np.float64)
        for (k, j, _) in d4_elems:
            P += chi(name, k, j) * U[(k, j)]
        P *= d / 8.0
        P = 0.5 * (P + P.T)
        idem = float(np.max(np.abs(P @ P - P)))
        tr = float(np.trace(P))
        ev = np.linalg.eigvalsh(P)
        rank = int(np.sum(ev > 0.5))
        assert abs(tr - d * c_mult[name]) < 1e-10
        assert rank == d * c_mult[name]
        proj_checks[name] = {"projector_trace": tr, "projector_rank": rank,
                             "expected_rank_d_times_c": int(d * c_mult[name]),
                             "idempotency_maxabs": idem}
        if name == "E":
            # E-adapted basis: weight-00 component V0 then V1 = U_(1,0) V0
            Q0op = np.zeros((NV, NV), dtype=np.float64)
            for (k, j, _) in d4_elems:
                Q0op += rep_mat(k, j)[0, 0] * U[(k, j)]
            Q0op *= 2.0 / 8.0
            Q0op = 0.5 * (Q0op + Q0op.T)
            ev0, vec0 = np.linalg.eigh(Q0op)
            V0 = vec0[:, ev0 > 0.5]
            V1 = U[(1, 0)] @ V0
            inter_err = 0.0
            for (k, j, _) in d4_elems:
                Rg = rep_mat(k, j)
                inter_err = max(
                    inter_err,
                    float(np.max(np.abs(U[(k, j)] @ V0 - (V0 * Rg[0, 0] + V1 * Rg[1, 0])))),
                    float(np.max(np.abs(U[(k, j)] @ V1 - (V0 * Rg[0, 1] + V1 * Rg[1, 1])))),
                )
            orth_err = max(float(np.max(np.abs(V0.T @ V0 - np.eye(V0.shape[1])))),
                           float(np.max(np.abs(V1.T @ V1 - np.eye(V1.shape[1])))),
                           float(np.max(np.abs(V0.T @ V1))))
            assert inter_err < 1e-10 and orth_err < 1e-10
            bases[name] = {"dim": 2, "c": int(V0.shape[1]), "V": [V0, V1],
                           "intertwine_err": inter_err, "orthogonality_err": orth_err}
        else:
            V = vec0 = None
            ev1, vec1 = np.linalg.eigh(P)
            V = vec1[:, ev1 > 0.5]
            inter_err = 0.0
            for (k, j, _) in d4_elems:
                inter_err = max(inter_err,
                                float(np.max(np.abs(U[(k, j)] @ V - chi(name, k, j) * V))))
            orth_err = float(np.max(np.abs(V.T @ V - np.eye(V.shape[1]))))
            assert inter_err < 1e-10 and orth_err < 1e-10
            bases[name] = {"dim": 1, "c": int(V.shape[1]), "V": [V],
                           "intertwine_err": inter_err, "orthogonality_err": orth_err}
        prod_ok = True
    report["d4"]["projectors"] = proj_checks
    report["d4"]["bases"] = {
        n: {"dim": b["dim"], "c": b["c"], "intertwine_err": b["intertwine_err"],
            "orthogonality_err": b["orthogonality_err"]} for n, b in bases.items()
    }
    log("D4 multiplicities " + str(c_mult) + "; bases/intertwining OK")

    # ------------------------------------------------------------------
    # 3. S_{m-1} factor and W decomposition
    # ------------------------------------------------------------------
    K = KMSG  # 10 other messages
    u_triv = np.ones(K) / np.sqrt(K)
    # deterministic orthonormal basis of sum-zero subspace (QR of centered identity)
    C = np.eye(K) - np.ones((K, K)) / K
    Qm, _ = np.linalg.qr(C[:, :K - 1] + 1e-3 * np.eye(K)[:, :K - 1])  # shifted, still spans
    # safer: SVD of projection
    Uu, su, _ = np.linalg.svd(C)
    Bstd = Uu[:, :K - 1]
    assert np.max(np.abs(Bstd.T @ Bstd - np.eye(K - 1))) < 1e-10
    assert np.max(np.abs(u_triv @ Bstd)) < 1e-10
    assert np.max(np.abs(Bstd @ Bstd.T - C)) < 1e-10
    # S_{m-1} representation on C^{m-1}: permutation matrices; trivial and std projectors
    J = np.ones((K, K))
    P_triv_msg = J / K
    P_std_msg = np.eye(K) - P_triv_msg
    rk_triv_msg = np.linalg.matrix_rank(P_triv_msg, tol=1e-10)
    rk_std_msg = np.linalg.matrix_rank(P_std_msg, tol=1e-10)
    assert rk_triv_msg == 1 and rk_std_msg == K - 1
    # verify Bstd spans std and permutation generators preserve/transform appropriately
    # transposition (1 2) on other messages:
    tau = np.arange(K)
    tau[0], tau[1] = 1, 0
    Ptau = np.zeros((K, K))
    Ptau[tau, np.arange(K)] = 1.0
    # std should be invariant under Ptau
    assert np.max(np.abs((np.eye(K) - P_triv_msg) @ Ptau @ (np.eye(K) - P_triv_msg) - P_std_msg @ Ptau)) < 1e-12
    report["S_{m-1}"] = {
        "m": M11, "other_messages": K, "trivial_dim": 1, "standard_dim": K - 1,
        "std_equals_m_minus_2": int(K - 1 == M11 - 2),
        "P_triv_rank": int(rk_triv_msg), "P_std_rank": int(rk_std_msg),
        "helmert_like_basis_orth_err": float(np.max(np.abs(Bstd.T @ Bstd - np.eye(K - 1)))),
    }

    # full W dimension and explicit H0 projectors on W
    D = 1 + M11 * NV
    assert D == 540
    # P_D4_full for each irrep: unit gets delta_{A1}; each message vertex block P_rho
    # rebuild vertex projectors P_rho
    vproj = {}
    for name, d in irreps.items():
        P = np.zeros((NV, NV))
        for (k, j, _) in d4_elems:
            P += chi(name, k, j) * U[(k, j)]
        P *= d / 8.0
        vproj[name] = 0.5 * (P + P.T)
    # S projectors on W
    Wblocks = np.arange(M11)  # message blocks
    P_S_triv = np.zeros((D, D))
    P_S_triv[0, 0] = 1.0
    P_S_triv[1:1 + NV, 1:1 + NV] = np.eye(NV)
    for i in range(1, M11):
        for j in range(1, M11):
            P_S_triv[1 + i * NV:1 + (i + 1) * NV,
                     1 + j * NV:1 + (j + 1) * NV] = (1.0 / K) * np.eye(NV)
    P_S_std = np.eye(D) - P_S_triv
    for P in (P_S_triv, P_S_std):
        assert np.max(np.abs(P @ P - P)) < 1e-12
    rk_S_triv = int(round(np.trace(P_S_triv)))
    rk_S_std = int(round(np.trace(P_S_std)))
    assert rk_S_triv == 1 + NV + NV and rk_S_std == (K - 1) * NV

    # W representation matrices for generators: transposition on other messages + D4 r,s
    perm_mat_W = {}
    for tag, msg_perm, v_perm in (("tau", tau, np.arange(NV)),
                                  ("r", np.arange(M11), r),
                                  ("s", np.arange(M11), s)):
        M = np.eye(D)
        # build permutation matrix mapping word basis
        newidx = np.empty(D, dtype=int)
        newidx[0] = 0
        for i in range(M11):
            for u in range(NV):
                if tag == "tau":
                    # message permutation fixes 0 and applies tau to 1..K
                    if i == 0:
                        ii = 0
                    else:
                        ii = 1 + int(tau[i - 1])
                else:
                    ii = i
                uu = int(v_perm[u]) if tag != "tau" else u
                newidx[1 + i * NV + u] = 1 + ii * NV + uu
        M = np.zeros((D, D))
        M[newidx, np.arange(D)] = 1.0
        perm_mat_W[tag] = M
    # check orthogonality, orders and commutation S with D4
    for tag, M in perm_mat_W.items():
        assert np.max(np.abs(M.T @ M - np.eye(D))) < 1e-12
    assert np.max(np.abs(perm_mat_W["tau"] @ perm_mat_W["r"] - perm_mat_W["r"] @ perm_mat_W["tau"])) < 1e-12
    assert np.max(np.abs(perm_mat_W["tau"] @ perm_mat_W["s"] - perm_mat_W["s"] @ perm_mat_W["tau"])) < 1e-12
    assert np.max(np.abs(perm_mat_W["tau"] @ perm_mat_W["tau"] - np.eye(D))) < 1e-12
    assert np.max(np.abs(np.linalg.matrix_power(perm_mat_W["r"], 4) - np.eye(D))) < 1e-12
    assert np.max(np.abs(perm_mat_W["s"] @ perm_mat_W["s"] - np.eye(D))) < 1e-12
    assert np.max(np.abs(perm_mat_W["s"] @ perm_mat_W["r"] @ perm_mat_W["s"] - np.linalg.matrix_power(perm_mat_W["r"], 3))) < 1e-12
    report["word_space"] = {
        "dim_W": D, "formula": "1 + m*49 = 540 at m=11",
        "S_triv_projector_rank": rk_S_triv, "S_std_projector_rank": rk_S_std,
        "S_triv_dim_identity": "1(unit)+49(msg0)+49(sum of other messages)=99",
        "S_std_dim_identity": "(m-2)*49 = 441",
        "generator_relations_ok": True,
        "tau_commutes_with_D4": True,
    }
    assert rk_S_triv == 99 and rk_S_std == 441

    # ------------------------------------------------------------------
    # 4. 10 H0 blocks: projector ranks, copies, block sizes, svec rows
    # ------------------------------------------------------------------
    names_order = []
    for rho in ("A1", "A2", "B1", "B2", "E"):
        for sector in ("triv", "std"):
            names_order.append(f"{rho}_{sector}")
    blocks = []
    rank_W_sum = 0
    rank_2W_sum = 0
    for rho in ("A1", "A2", "B1", "B2", "E"):
        for sector in ("triv", "std"):
            d_rho = irreps[rho]
            c = c_mult[rho]
            # D4 projector on W
            P_D4 = np.zeros((D, D))
            if rho == "A1":
                P_D4[0, 0] = 1.0
            for i in range(M11):
                sl = slice(1 + i * NV, 1 + (i + 1) * NV)
                P_D4[sl, sl] = vproj[rho]
            P_S = P_S_triv if sector == "triv" else P_S_std
            P_blk = P_S @ P_D4
            P_blk = 0.5 * (P_blk + P_blk.T)
            idem = float(np.max(np.abs(P_blk @ P_blk - P_blk)))
            assert idem < 1e-10
            tr = float(np.trace(P_blk))
            assert abs(tr - round(tr)) < 1e-8
            rank_W = int(round(tr))
            # expected formulas
            if sector == "triv":
                b = 2 * c + (1 if rho == "A1" else 0)
                d_sector = 1
            else:
                b = c
                d_sector = M11 - 2  # dim standard of S_{m-1} = m-2 = 9
            copies = d_sector * d_rho         # copies of K_sigma in full doubled space
            rank_expected = copies * b        # isotypic dimension in W
            assert rank_W == rank_expected, (rho, sector, rank_W, rank_expected)
            block_size = 2 * b                # complex reduced K_sigma size (doubled W)
            nreal = 2 * block_size            # realified symmetric dim (4b)
            rows = nreal * (nreal + 1) // 2
            doubled_rank = 2 * rank_W         # rank in W (+) W
            assert doubled_rank == copies * block_size
            blocks.append({
                "index": len(blocks),
                "name": f"{rho}_{sector}",
                "irrep": rho,
                "sector": sector,
                "D4_irrep_dim": d_rho,
                "D4_vertex_multiplicity_c": c,
                "S_m_minus_1_sector_dim": d_sector,
                "multiplicity_b_in_W": b,
                "complex_block_size_2b": block_size,
                "copies_in_full_K": copies,
                "rank_projector_on_W": rank_W,
                "rank_projector_on_doubled_W": doubled_rank,
                "realified_svec_dim_nreal": nreal,
                "svec_rows": rows,
                "projector_idempotency_err": idem,
            })
            rank_W_sum += rank_W
            rank_2W_sum += doubled_rank
    assert rank_W_sum == D
    assert rank_2W_sum == 2 * D == 1080
    assert sum(b["realified_svec_dim_nreal"] for b in blocks) == 448
    assert sum(b["copies_in_full_K"] * b["complex_block_size_2b"] for b in blocks) == 1080
    rows_sum = sum(b["svec_rows"] for b in blocks)
    assert rows_sum == 13552
    report["blocks_rebuilt"] = blocks
    report["totals"] = {
        "full_K_dim_doubled_W": 2 * D,
        "sum_rank_projector_on_W": rank_W_sum,
        "sum_rank_projector_on_doubled_W": rank_2W_sum,
        "sum_complex_reduced_block_sizes_2b": sum(b["complex_block_size_2b"] for b in blocks),
        "sum_multiplicity_b": sum(b["multiplicity_b_in_W"] for b in blocks),
        "sum_realified_svec_dims_nreal": sum(b["realified_svec_dim_nreal"] for b in blocks),
        "sum_svec_rows": rows_sum,
        "sum_copies_times_block_size": sum(b["copies_in_full_K"] * b["complex_block_size_2b"] for b in blocks),
        "expected_block_sizes_2b": [42, 20, 12, 6, 24, 12, 24, 12, 48, 24],
        "computed_block_sizes_2b": [b["complex_block_size_2b"] for b in blocks],
        "block_sizes_match_task": [b["complex_block_size_2b"] for b in blocks] == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24],
        "expected_rows": [3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176],
        "computed_rows": [b["svec_rows"] for b in blocks],
        "rows_match_task_sum_13552": rows_sum == 13552,
        "copies_triv_by_irrep": {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2},
        "copies_std_by_irrep": {"A1": 9, "A2": 9, "B1": 9, "B2": 9, "E": 18},
        "note": ("For each block, complex reduced block size = 2b (doubled space = "
                 "H-word sector (+) V_Q-word sector, each carrying b-dimensional "
                 "H0 multiplicity space); the block appears copies=dim(S-sector)*dim(D4-irrep) "
                 "times in full 1080; realified dim = 2*(2b)=4b; svec rows = 4b*(4b+1)/2."),
    }
    log("block table rebuilt: sizes " + str(report["totals"]["computed_block_sizes_2b"]) +
        " rows sum " + str(rows_sum))

    # ------------------------------------------------------------------
    # 5. compare against Pod1 meta and npz files
    # ------------------------------------------------------------------
    mismatches = []
    warnings = []
    with open(inputs["round1_meta"], "r") as fh:
        meta_r1 = json.load(fh)
    with open(inputs["round2_meta"], "r") as fh:
        meta_r2 = json.load(fh)
    if meta_r1 != meta_r2:
        mismatches.append("round1 vq_blocks_meta.json != round2 VQ_blocks_meta.json")
    meta = meta_r2
    meta_blocks = meta["blocks"]
    if len(meta_blocks) != 10:
        mismatches.append(f"meta has {len(meta_blocks)} blocks, expected 10")
    for i, (rb, mb) in enumerate(zip(blocks, meta_blocks)):
        for key_m, key_r in (("name", "name"), ("b", "multiplicity_b_in_W"),
                             ("nreal", "realified_svec_dim_nreal"),
                             ("rows", "svec_rows")):
            if mb[key_m] != rb[key_r]:
                mismatches.append(f"block {i} {key_m}: meta={mb[key_m]} rebuilt={rb[key_r]}")
    report["meta_comparison"] = {
        "round1_meta_equals_round2_meta": bool(meta_r1 == meta_r2),
        "meta_n": meta.get("n"), "meta_total_rows": meta.get("total_rows"),
        "meta_order": meta.get("order"),
        "meta_block_names": [b["name"] for b in meta_blocks],
        "rebuilt_names": [b["name"] for b in blocks],
        "names_match": [b["name"] for b in meta_blocks] == [b["name"] for b in blocks],
        "b_match": [b["b"] for b in meta_blocks] == [b["multiplicity_b_in_W"] for b in blocks],
        "nreal_match": [b["nreal"] for b in meta_blocks] == [b["realified_svec_dim_nreal"] for b in blocks],
        "rows_match": [b["rows"] for b in meta_blocks] == [b["svec_rows"] for b in blocks],
        "herm_values_from_meta": [b["herm"] for b in meta_blocks],
        "mismatches": mismatches,
    }

    # npz shapes round1 + round2
    shape_report = {}
    for tag, path in (("round1_vq_blocks_npz", inputs["round1_blocks_npz"]),
                      ("round2_VQ_blocks_rowmajor_npz", inputs["round2_blocks_npz"])):
        with np.load(path) as z:
            keys = list(z.files)
            shapes = {k: list(z[k].shape) for k in keys}
            dtypes = {k: str(z[k].dtype) for k in keys}
            ok = (keys == [f"R{i}" for i in range(10)])
            for i in range(10):
                if keys[i] != f"R{i}":
                    ok = False
                    mismatches.append(f"{tag}: key {i} is {keys[i]}, expected R{i}")
                    continue
                exp = (meta_blocks[i]["rows"], meta["n"])
                if tuple(shapes[keys[i]]) != exp:
                    ok = False
                    mismatches.append(f"{tag} {keys[i]} shape {shapes[keys[i]]} != {exp}")
                if dtypes[keys[i]] != "float32":
                    warnings.append(f"{tag} {keys[i]} dtype {dtypes[keys[i]]}")
        shape_report[tag] = {"keys": keys, "dtypes": dtypes, "shapes": shapes,
                             "all_shapes_match_meta_rows_by_4957": bool(ok)}
    # byte hashes of blocks files are equal? arrays equal?
    h1 = report["inputs"]["round1_blocks_npz"]["sha256"]
    h2 = report["inputs"]["round2_blocks_npz"]["sha256"]
    shape_report["round1_round2_blocks_files_identical_bytes"] = bool(h1 == h2)
    report["npz_shape_comparison"] = shape_report

    # model SHA json check
    with open(inputs["model_sha_json"], "r") as fh:
        model_sha = json.load(fh)
    sha_checks = {}
    for fname, rec in model_sha.get("files", {}).items():
        p = MODEL / fname
        if not p.exists():
            sha_checks[fname] = {"exists": False, "listed": rec.get("sha256")}
            continue
        actual = sha256_file(p)
        sha_checks[fname] = {"exists": True, "listed": rec.get("sha256"),
                             "actual": actual,
                             "match": bool(actual == rec.get("sha256"))}
        if actual != rec.get("sha256"):
            mismatches.append(f"sha mismatch for {fname}")
    report["model_sha_checks"] = sha_checks

    # psd dims/labels checks
    psd_dims = np.load(inputs["psd_dims"]).astype(int).tolist()
    with open(inputs["psd_labels"], "r") as fh:
        psd_labels = json.load(fh)
    exp_2b = [b["complex_block_size_2b"] for b in blocks]
    exp_4b = [b["realified_svec_dim_nreal"] for b in blocks]
    labels = psd_labels.get("labels", [])
    dims = psd_labels.get("dims", [])
    psd_report = {
        "n_blocks": psd_labels.get("n_blocks"),
        "old_k_blocks": psd_labels.get("old_k_blocks"),
        "vq_blocks": psd_labels.get("vq_blocks"),
        "psd_dims_shape": len(psd_dims),
        "dims_first10_old": psd_dims[:10],
        "dims_first10_equal_2b": psd_dims[:10] == exp_2b,
        "dims_next2_M2": psd_dims[10:12],
        "dims_clique_K_10": psd_dims[12:22],
        "dims_clique_K_equal_4b": psd_dims[12:22] == exp_4b,
        "dims_last10_VQ": psd_dims[22:32],
        "dims_last10_equal_4b": psd_dims[22:32] == exp_4b,
        "labels_last10": labels[-10:] if len(labels) >= 10 else labels,
        "labels_last10_match": labels[-10:] == [f"VQ:{n}" for n in [b["name"] for b in blocks]],
        "psd_labels_dims_equal_npy": dims == psd_dims,
        "listed_old_k_psd_rows": model_sha.get("old_k_psd_rows"),
        "listed_vq_psd_rows": model_sha.get("vq_psd_rows"),
        "listed_psd_rows_total": model_sha.get("psd_rows_total"),
    }
    # verify row accounting from dims: old complex 2b rows + M2 rows + clique_K realified rows
    old_rows = sum(d * (d + 1) // 2 for d in psd_dims[:10])
    m2_rows = sum(d * (d + 1) // 2 for d in psd_dims[10:12])
    ck_rows = sum(d * (d + 1) // 2 for d in psd_dims[12:22])
    vq_rows = sum(d * (d + 1) // 2 for d in psd_dims[22:32])
    psd_report["rows_from_dims"] = {"old10": old_rows, "M2_2": m2_rows,
                                     "clique_K_10": ck_rows, "VQ_10": vq_rows,
                                     "old_k_total": old_rows + m2_rows + ck_rows,
                                     "total": old_rows + m2_rows + ck_rows + vq_rows}
    if old_rows + m2_rows + ck_rows != model_sha.get("old_k_psd_rows"):
        mismatches.append("old_k_psd_rows accounting mismatch")
    if vq_rows != model_sha.get("vq_psd_rows") or vq_rows != rows_sum:
        mismatches.append("vq_psd_rows accounting mismatch")
    if old_rows + m2_rows + ck_rows + vq_rows != model_sha.get("psd_rows_total"):
        mismatches.append("psd_rows_total accounting mismatch")
    report["psd_dims_labels_comparison"] = psd_report

    # full Apsd shapes / nnz
    full_rep = {}
    for fname in ("VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
                  "VQ_full_Aineq44.npz", "VQ_full_Aeq749.npz", "VQ_full_Aeq793_all.npz",
                  "VQ_red4208_Apsd_rowmajor.npz"):
        p = MODEL / fname
        if p.exists():
            with np.load(p) as z:
                shp = z["shape"].tolist() if "shape" in z.files else None
                nnz = int(z["data"].size) if "data" in z.files else None
            full_rep[fname] = {"shape": shp, "nnz": nnz}
    report["model_matrix_shapes"] = full_rep
    if "VQ_full_Apsd_rowmajor.npz" in full_rep:
        shp = full_rep["VQ_full_Apsd_rowmajor.npz"]["shape"]
        if shp != [33048, meta["n"]]:
            mismatches.append(f"VQ_full_Apsd_rowmajor shape {shp} != [33048,{meta['n']}]")
        if full_rep["VQ_full_Apsd_rowmajor.npz"]["nnz"] != model_sha.get("Apsd_rowmajor_nnz"):
            mismatches.append("full Apsd nnz mismatch vs sha json")
        if full_rep["VQ_red4208_Apsd_rowmajor.npz"]["shape"] != [33048, 4208]:
            mismatches.append("red4208 shape mismatch")

    # ------------------------------------------------------------------
    # 6. secondary check: evaluate exported blocks at round1 SCS candidate
    # ------------------------------------------------------------------
    s = report["inputs"]["scs_probe_x"]
    m_ = report["inputs"]["reduction_map"]
    scs_report = {"available": bool(s["exists"] and m_["exists"])}
    if scs_report["available"]:
        import scipy.sparse as sp
        with np.load(inputs["reduction_map"]) as rm:
            T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                              shape=(int(rm["T_shape"][0]), int(rm["T_shape"][1])))
            Tshape = rm["T_shape"].astype(int).tolist()
        with np.load(inputs["scs_probe_x"]) as sx:
            xr = np.asarray(sx["x"], dtype=np.float64)
        x = np.asarray(T @ xr).ravel()
        assert x.size == meta["n"], (x.size, meta["n"])
        with np.load(inputs["round2_blocks_npz"]) as z:
            blocks_npz = {k: np.asarray(z[k], dtype=np.float64) for k in z.files}
        eig_union = []
        per_block = []
        row_checks = []
        for i in range(10):
            b = blocks[i]
            nreal = b["realified_svec_dim_nreal"]
            rows = b["svec_rows"]
            Rmat = blocks_npz[f"R{i}"]
            assert Rmat.shape == (rows, meta["n"])
            v = Rmat @ x
            # real symmetric reconstruction from row-major sqrt2 svec
            Mat = np.zeros((nreal, nreal), dtype=np.float64)
            r = 0
            for a in range(nreal):
                for c in range(a, nreal):
                    val = v[r]
                    if a != c:
                        val = val / np.sqrt(2.0)
                    Mat[a, c] = val
                    Mat[c, a] = val
                    r += 1
            assert r == rows
            sym_err = float(np.max(np.abs(Mat - Mat.T)))
            ev = np.linalg.eigvalsh(Mat)
            eig_union.append(ev)
            per_block.append({"k": i, "name": b["name"], "nreal": nreal,
                              "rows": rows, "min_eig": float(ev[0]),
                              "max_eig": float(ev[-1]),
                              "n_neg_below_1e-6": int(np.sum(ev < -1e-6)),
                              "symmetry_err": sym_err})
        alle = np.sort(np.concatenate(eig_union))
        scs_report.update({
            "reduction_map_shape": Tshape, "x_reduced_len": int(xr.size),
            "x_full_len": int(x.size), "p_tauAiu": float(x[0]),
            "per_block": per_block,
            "union_min_eig": float(alle[0]),
            "union_max_eig": float(alle[-1]),
            "union_second_min_eig": float(alle[1]),
            "interface_reported_union_min_eig": -0.042622297525739636,
            "interface_reported_full_KV_min_eig": -0.042622297525739636,
            "abs_diff_vs_interface": abs(float(alle[0]) - (-0.042622297525739636)),
        })
        log("SCS union min eig = %.16g (interface %.16g, diff %.3e)" % (
            alle[0], -0.042622297525739636, scs_report["abs_diff_vs_interface"]))
    report["scs_union_eigenvalue_check"] = scs_report

    # ------------------------------------------------------------------
    # 7. overall verdict
    # ------------------------------------------------------------------
    # only real comparison mismatches count; SCS difference reported separately
    critical = list(mismatches)
    if scs_report.get("available"):
        if scs_report["abs_diff_vs_interface"] > 1e-9:
            warnings.append("SCS union min eig differs from interface by >1e-9: %.3e" %
                            scs_report["abs_diff_vs_interface"])
    report["mismatches"] = critical
    report["warnings"] = warnings
    report["critical_mismatch"] = bool(critical)
    report["verdict"] = ("PASS: no orbit/representation mismatch found between independent "
                         "rebuild and Pod1 exported 10 V_Q blocks."
                         if not critical else "MISMATCH: see mismatches list")
    report["expected_checks"] = {
        "D4_multiplicities": c_mult == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12},
        "block_sizes_2b_match": report["totals"]["block_sizes_match_task"],
        "total_dim_1080": rank_2W_sum == 1080,
        "rows_sum_13552": rows_sum == 13552,
        "all_meta_b_nreal_rows_match": (not mismatches),
        "npz_shapes_match": shape_report["round1_vq_blocks_npz"]["all_shapes_match_meta_rows_by_4957"]
                             and shape_report["round2_VQ_blocks_rowmajor_npz"]["all_shapes_match_meta_rows_by_4957"],
    }
    report["elapsed_seconds"] = round(time.time() - t_start, 2)
    write_json(OUT / "vq_orbit_audit.json", report)
    log("VERDICT: " + report["verdict"] + " mismatches=" + str(critical) +
        " warnings=" + str(warnings))
    log("elapsed %.2fs" % report["elapsed_seconds"])
    # concise console summary
    print("\n=== SUMMARY ===")
    print("D4 mult:", c_mult, "  Aut order 392, D4 order 8")
    print("blocks (name, b, 2b, copies, nreal, rows):")
    for b in blocks:
        print("  %-8s b=%2d 2b=%2d copies=%2d nreal=%2d rows=%4d" % (
            b["name"], b["multiplicity_b_in_W"], b["complex_block_size_2b"],
            b["copies_in_full_K"], b["realified_svec_dim_nreal"], b["svec_rows"]))
    print("sum copies*2b =", sum(b["copies_in_full_K"] * b["complex_block_size_2b"] for b in blocks),
          " rows sum =", rows_sum)
    print("mismatches:", critical)
    print("warnings:", warnings)
    print("saved:", OUT / "vq_orbit_audit.json")


if __name__ == "__main__":
    main()
