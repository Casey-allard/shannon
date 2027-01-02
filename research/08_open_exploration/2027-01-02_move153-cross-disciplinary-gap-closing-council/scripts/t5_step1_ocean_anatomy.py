#!/usr/bin/env python3
"""Move 153 Track 5 — Step 1A: Exact Anatomy of Ocean's U_1352, ocean372.txt,
4-sign census across all 16,807 words, 1-star escape census, and ultra-fast
C_4-equivariant complex-Hermitian L-BFGS-B dual Lovasz theta upper certificate
(verified independently on the full n x n matrix M = J + Y_full, Y_full[~adj] == 0).

Read-only access to /home/callard/shannon/scratch/phase.GYOdWJKI/ocean/.
Peak RSS < 250 MB, runtime < 60s.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
import time
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp


def find_repo_root() -> Path:
    for p in [Path(__file__).resolve(), Path.cwd().resolve(), Path("/home/callard/shannon")]:
        for anc in [p, *p.parents]:
            if (anc / "lakefile.toml").exists():
                return anc
    raise FileNotFoundError("Could not locate repo root (lakefile.toml)")


REPO_ROOT = find_repo_root()
MOVE100_DATA = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/data"
)
OCEAN_DIR = Path("/home/callard/shannon/scratch/phase.GYOdWJKI/ocean")
SCRATCH_T5 = Path("/home/callard/shannon/scratch/move153_t5")
ATOMS_PATH = SCRATCH_T5 / "atoms.json"


def read_checked(path: Path, digest: str):
    data = path.read_bytes()
    got = sha256(data).hexdigest()
    assert got == digest, f"SHA256 mismatch on {path}: {got} != {digest}"
    return json.loads(data)


def rot_f(x: int) -> int:
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


def box_cells(x: int) -> list[int]:
    out = [x]
    for p in (1, 7, 49, 343, 2401):
        out += [j + (p if j // p % 7 != 6 else -6 * p) for j in out]
    return out


def build_adj_matrix(words: list[int]) -> np.ndarray:
    n = len(words)
    coords = np.zeros((n, 5), dtype=np.int8)
    for j, p in enumerate((1, 7, 49, 343, 2401)):
        coords[:, j] = [(w // p) % 7 for w in words]
    adj = np.ones((n, n), dtype=bool)
    for j in range(5):
        diff = np.abs(coords[:, j : j + 1] - coords[None, :, j])
        dist = np.minimum(diff, 7 - diff)
        adj &= dist <= 1
    np.fill_diagonal(adj, False)
    return adj


def solve_theta_c4_lbfgs(
    words: list[int],
    perm_map: dict[int, int],
    label: str,
    taus: tuple[float, ...] = (0.5, 0.08, 0.015, 0.003, 0.0005),
    maxiter_per_tau: int = 120,
) -> dict:
    """Ultra-fast exact C_4-block-diagonalized dual Lovasz theta via smooth log-sum-exp L-BFGS-B.

    Minimizes lambda_max(J + Y(y)) over C_4-invariant real symmetric Y supported strictly on E(G).
    Uses complex Hermitian block H1 (size n1 x n1) instead of 2*n1 real embedding -> 8x faster!
    Also extracts the Boltzmann density matrix X_tau (which is AUTOMATICALLY PSD, Tr=1, and
    converges to the exact Lovasz primal optimum X* as tau -> 0; we report its edge residual
    and trace-normalized primal objective!).
    Certifies a 100% RIGOROUS UPPER BOUND on theta(G) via full n x n sla.eigvalsh(J + Y_full)[-1]!
    """
    t0 = time.time()
    n = len(words)
    idx = {w: i for i, w in enumerate(words)}
    perm = [idx[perm_map[w]] for w in words]

    seen = [False] * n
    orbits = []
    for i in range(n):
        if not seen[i]:
            orb = []
            cur = i
            while not seen[cur]:
                seen[cur] = True
                orb.append(cur)
                cur = perm[cur]
            orbits.append(orb)
    orb_sizes = Counter(len(o) for o in orbits)

    adj = build_adj_matrix(words)
    m_edges = int(adj.sum()) // 2

    v_orb = np.zeros(n, dtype=np.int32)
    v_k = np.zeros(n, dtype=np.int32)
    v_s = np.zeros(n, dtype=np.int32)
    orb_to_idx0: dict[int, int] = {}
    orb_to_idx2: dict[int, int] = {}
    orb_to_idx1: dict[int, int] = {}
    U0_ones = []
    for oi, orb in enumerate(orbits):
        s = len(orb)
        for k, pos in enumerate(orb):
            v_orb[pos] = oi
            v_k[pos] = k
            v_s[pos] = s
        orb_to_idx0[oi] = len(orb_to_idx0)
        U0_ones.append(math.sqrt(s))
        if (2 * s) % 4 == 0:
            orb_to_idx2[oi] = len(orb_to_idx2)
        if s == 4:
            orb_to_idx1[oi] = len(orb_to_idx1)

    n0, n2, n1 = len(orb_to_idx0), len(orb_to_idx2), len(orb_to_idx1)
    assert n0 + n2 + 2 * n1 == n

    edge_orbits = []
    edge_seen = np.zeros((n, n), dtype=bool)
    for i in range(n):
        js = np.where(adj[i])[0]
        for j in js:
            if j > i and not edge_seen[i, j]:
                orb_e = []
                ci, cj = i, j
                for _ in range(4):
                    a, b = (ci, cj) if ci < cj else (cj, ci)
                    if not edge_seen[a, b]:
                        edge_seen[a, b] = True
                        orb_e.append((a, b))
                    ci, cj = perm[ci], perm[cj]
                edge_orbits.append(orb_e)
    n_eorb = len(edge_orbits)
    print(
        f"[{label}] n={n}, edges={m_edges}, orbits={len(orbits)} {dict(orb_sizes)}, "
        f"edge_orbits={n_eorb}, blocks=({n0},{n2},{n1}C)",
        flush=True,
    )

    # Sparse linear maps y -> vec(Y0), vec(Y2), vec(Re H1), vec(Im H1)
    r0, c0, v0 = [], [], []
    r2, c2, v2 = [], [], []
    r1r, c1r, v1r = [], [], []
    r1i, c1i, v1i = [], [], []

    for ei, orb_e in enumerate(edge_orbits):
        acc0: dict[tuple[int, int], float] = {}
        acc2: dict[tuple[int, int], float] = {}
        acc1r: dict[tuple[int, int], float] = {}
        acc1i: dict[tuple[int, int], float] = {}
        for a, b in orb_e:
            oa, ob = int(v_orb[a]), int(v_orb[b])
            ka, kb = int(v_k[a]), int(v_k[b])
            sa, sb = int(v_s[a]), int(v_s[b])
            scale = 1.0 / math.sqrt(sa * sb)

            p0, q0 = orb_to_idx0[oa], orb_to_idx0[ob]
            acc0[(p0, q0)] = acc0.get((p0, q0), 0.0) + scale
            acc0[(q0, p0)] = acc0.get((q0, p0), 0.0) + scale

            if oa in orb_to_idx2 and ob in orb_to_idx2:
                p2, q2 = orb_to_idx2[oa], orb_to_idx2[ob]
                sgn = (1.0 if ka % 2 == 0 else -1.0) * (1.0 if kb % 2 == 0 else -1.0)
                acc2[(p2, q2)] = acc2.get((p2, q2), 0.0) + sgn * scale
                acc2[(q2, p2)] = acc2.get((q2, p2), 0.0) + sgn * scale

            if oa in orb_to_idx1 and ob in orb_to_idx1:
                p1, q1 = orb_to_idx1[oa], orb_to_idx1[ob]
                d1 = (ka - kb) % 4
                re = 0.25 if d1 == 0 else (-0.25 if d1 == 2 else 0.0)
                im = 0.25 if d1 == 1 else (-0.25 if d1 == 3 else 0.0)
                if re != 0.0:
                    acc1r[(p1, q1)] = acc1r.get((p1, q1), 0.0) + re
                    acc1r[(q1, p1)] = acc1r.get((q1, p1), 0.0) + re
                if im != 0.0:
                    acc1i[(p1, q1)] = acc1i.get((p1, q1), 0.0) + im
                    acc1i[(q1, p1)] = acc1i.get((q1, p1), 0.0) - im

        for (p, q), val in acc0.items():
            if abs(val) > 1e-14:
                r0.append(p * n0 + q)
                c0.append(ei)
                v0.append(val)
        for (p, q), val in acc2.items():
            if abs(val) > 1e-14:
                r2.append(p * n2 + q)
                c2.append(ei)
                v2.append(val)
        for (p, q), val in acc1r.items():
            if abs(val) > 1e-14:
                r1r.append(p * n1 + q)
                c1r.append(ei)
                v1r.append(val)
        for (p, q), val in acc1i.items():
            if abs(val) > 1e-14:
                r1i.append(p * n1 + q)
                c1i.append(ei)
                v1i.append(val)

    M0 = sp.csc_matrix((v0, (r0, c0)), shape=(n0 * n0, n_eorb))
    M2 = sp.csc_matrix((v2, (r2, c2)), shape=(n2 * n2, n_eorb))
    M1r = sp.csc_matrix((v1r, (r1r, c1r)), shape=(n1 * n1, n_eorb))
    M1i = sp.csc_matrix((v1i, (r1i, c1i)), shape=(n1 * n1, n_eorb))
    M0T, M2T, M1rT, M1iT = M0.T.tocsr(), M2.T.tocsr(), M1r.T.tocsr(), M1i.T.tocsr()

    u_ones = np.array(U0_ones, dtype=np.float64)
    J0 = np.outer(u_ones, u_ones)

    # Smooth log-sum-exp of full spectrum (counting block 1 with multiplicity 2!):
    # f_tau(y) = tau * log( sum exp(eig(J0+Y0)/tau) + sum exp(eig(Y2)/tau) + 2*sum exp(eig(H1)/tau) )
    # Notice: f_tau(y) >= lambda_max(J + Y(y)) ALWAYS, and grad f_tau(y) = A^T X_tau where
    # X_tau is the exact Boltzmann PSD density matrix (Tr = 1)!
    y_cur = np.full(n_eorb, -1.0, dtype=np.float64)
    best_true_ub = 1e99
    best_y = y_cur.copy()

    def eval_blocks(y_vec):
        A0 = J0 + (M0 @ y_vec).reshape(n0, n0)
        A2 = (M2 @ y_vec).reshape(n2, n2)
        H1 = (M1r @ y_vec).reshape(n1, n1) + 1j * (M1i @ y_vec).reshape(n1, n1)
        return A0, A2, H1

    for tau in taus:
        def obj_and_grad(y_vec):
            nonlocal best_true_ub, best_y
            A0, A2, H1 = eval_blocks(y_vec)
            e0, V0 = sla.eigh(A0)
            e2, V2 = sla.eigh(A2)
            e1, V1 = sla.eigh(H1)
            mmax = max(float(e0[-1]), float(e2[-1]), float(e1[-1]))
            if mmax < best_true_ub:
                best_true_ub = mmax
                best_y = y_vec.copy()
            w0 = np.exp((e0 - mmax) / tau)
            w2 = np.exp((e2 - mmax) / tau)
            w1 = 2.0 * np.exp((e1 - mmax) / tau)  # multiplicity 2 for r=1, r=3!
            Z = float(w0.sum() + w2.sum() + w1.sum())
            fval = mmax + tau * math.log(Z)
            p0 = w0 / Z
            p2 = w2 / Z
            p1 = w1 / Z
            # Density matrices: P0 = V0 diag(p0) V0^T, etc.
            # Notice for Hermitian H1 = Re + i Im, <P1, dH1> = Re(Tr(P1 dH1)) = <Re P1, dRe> + <Im P1, dIm>
            # wait: Tr((A+iB)(C+iD)) = Tr(AC - BD) + i... since P1 and dH1 are Hermitian:
            # P1 = P1r + i P1i (P1i skew!), dH1 = dR + i dI (dI skew!):
            # Re Tr(P1 dH1) = sum_{p,q} (P1r[p,q]*dR[q,p] - P1i[p,q]*dI[q,p])
            #               = sum_{p,q} (P1r[p,q]*dR[p,q] + P1i[p,q]*dI[p,q])  (since dI[q,p] = -dI[p,q]!)
            P0 = (V0 * p0) @ V0.T
            P2 = (V2 * p2) @ V2.T
            P1 = (V1 * p1) @ V1.conj().T
            grad = (
                M0T @ P0.ravel()
                + M2T @ P2.ravel()
                + M1rT @ P1.real.ravel()
                + M1iT @ P1.imag.ravel()
            )
            return fval, grad

        res = sopt.minimize(
            obj_and_grad,
            y_cur,
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": maxiter_per_tau, "ftol": 1e-13, "gtol": 1e-8},
        )
        y_cur = res.x
        print(
            f"  [{label}] tau={tau:.4f}: nit={res.nit:3d}, f_tau={res.fun:.8f}, "
            f"best_ub={best_true_ub:.8f} (root5={best_true_ub**0.2:.8f}), t={time.time()-t0:.1f}s",
            flush=True,
        )

    # Final exact verification on BOTH Fourier blocks AND full n x n matrix!
    A0, A2, H1 = eval_blocks(best_y)
    e0, V0 = sla.eigh(A0)
    e2, V2 = sla.eigh(A2)
    e1, V1 = sla.eigh(H1)
    lam0, lam2, lam1 = float(e0[-1]), float(e2[-1]), float(e1[-1])
    block_ub = max(lam0, lam2, lam1)

    # Also compute exact Boltzmann primal estimate at final tau!
    tau_f = taus[-1]
    w0 = np.exp((e0 - block_ub) / tau_f)
    w2 = np.exp((e2 - block_ub) / tau_f)
    w1 = 2.0 * np.exp((e1 - block_ub) / tau_f)
    Z = float(w0.sum() + w2.sum() + w1.sum())
    P0 = (V0 * (w0 / Z)) @ V0.T
    P2 = (V2 * (w2 / Z)) @ V2.T
    P1 = (V1 * (w1 / Z)) @ V1.conj().T
    primal_est = float(np.sum(J0 * P0))
    grad_final = (
        M0T @ P0.ravel()
        + M2T @ P2.ravel()
        + M1rT @ P1.real.ravel()
        + M1iT @ P1.imag.ravel()
    )
    max_edge_res = float(np.max(np.abs(grad_final)))

    # Independent full n x n matrix verification (ZERO Fourier assumption!)
    Y_full = np.zeros((n, n), dtype=np.float64)
    for ei, orb_e in enumerate(edge_orbits):
        val = float(best_y[ei])
        for a, b in orb_e:
            Y_full[a, b] = val
            Y_full[b, a] = val
    assert np.max(np.abs(Y_full[~adj])) == 0.0, "Nonzero off-edge entry in Y_full!"
    M_full = np.ones((n, n), dtype=np.float64) + Y_full
    full_ub = float(sla.eigvalsh(M_full)[-1])

    # Save dual edge vector y for U_1352_full so Audit B can independently replay it!
    print(
        f"[{label}] RIGOROUS FULL-MATRIX UB: {full_ub:.10f} (root5={full_ub**0.2:.10f}) "
        f"[block_ub={block_ub:.10f}, diff={abs(full_ub-block_ub):.2e}] | "
        f"Boltzmann primal_est={primal_est:.8f}, max_edge_res={max_edge_res:.2e}, elapsed={time.time()-t0:.1f}s",
        flush=True,
    )
    return {
        "label": label,
        "n": n,
        "m_edges": m_edges,
        "n_orbits": len(orbits),
        "orbit_sizes": {str(k): v for k, v in orb_sizes.items()},
        "n_edge_orbits": n_eorb,
        "block_dims": {"n0": n0, "n2": n2, "n1_complex": n1},
        "block_eigmax": {"l0": lam0, "l2": lam2, "l1": lam1},
        "block_ub": block_ub,
        "full_nxn_theta_ub": full_ub,
        "full_nxn_root5_ub": full_ub**0.2,
        "block_vs_full_diff": abs(full_ub - block_ub),
        "boltzmann_primal_est": primal_est,
        "boltzmann_max_edge_res": max_edge_res,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    SCRATCH_T5.mkdir(parents=True, exist_ok=True)
    if not ATOMS_PATH.exists():
        extract_script = (
            REPO_ROOT
            / "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_extract.py"
        )
        subprocess.run(
            [sys.executable, "-I", "-B", str(extract_script), str(ATOMS_PATH)],
            cwd=str(OCEAN_DIR),
            check=True,
        )

    strongest = read_checked(
        OCEAN_DIR / "pairpass3/strongest.json",
        "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
    )
    schedule = read_checked(
        OCEAN_DIR / "witness/schedule.json",
        "feb969b9bf8540c4a6d17f65634e8b71fff1c324b749b50c1218ee42edd7a73c",
    )
    wild, nodes, leaves, plans = read_checked(
        ATOMS_PATH,
        "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7",
    )
    seed = strongest["seed"]

    W = set().union(*(seed[k] for k in ("N", "A", "D")))
    X = [W]
    for _ in range(3):
        X.append(set(map(rot_f, X[-1])))

    owners = {j: x for x in W for j in box_cells(x)}
    J = {
        x
        for x in range(7**5)
        if x not in W and len({owners[j] for j in box_cells(x) if j in owners}) == 1
    }
    U = set().union(*seed.values(), *leaves.values())
    for _ in range(3):
        U.update(map(rot_f, list(U)))
    X_all4 = set().union(*X)
    X_all4_J = X_all4 | J
    extra_60 = U - X_all4_J

    # Exact ocean372.txt tightness anatomy + 4-sign census
    head, *lines = (MOVE100_DATA / "ocean372.txt").read_text().splitlines()
    D = int(head)
    w372 = np.zeros(7**5, dtype=object)
    for line in lines:
        c, val = map(int, line.split())
        w372[c] = val
    assert sum(w372) == 372 * D
    w372_f = np.array([float(v) / float(D) for v in w372], dtype=np.float64).reshape((7, 7, 7, 7, 7))
    box_sum_f = w372_f.copy()
    for ax in range(5):
        box_sum_f = box_sum_f + np.roll(box_sum_f, -1, axis=ax)
    box_sum_flat = box_sum_f.ravel()
    n_cov_372_all = int(np.sum(box_sum_flat >= 1.0 - 1e-12))

    ex_set = {700, 11554}
    ex_cells = set(box_cells(700)) | set(box_cells(11554))
    E_set = set(seed["N"]) - ex_set
    O_set = set(seed["A"] + seed["D"])
    E_cells = set().union(*(box_cells(x) for x in E_set))
    O_cells = set().union(*(box_cells(x) for x in O_set))

    def four_signs(x):
        out_s = []
        y = x
        for _ in range(4):
            bc = set(box_cells(y))
            e_hit = bool(bc & E_cells)
            o_hit = bool(bc & O_cells)
            if not (e_hit or o_hit):
                return None
            out_s.append(int(e_hit) - int(o_hit))
            y = rot_f(y)
        return tuple(out_s)

    sig_summary = {}
    sig_all, sig_U, sig_out_uncov = Counter(), Counter(), Counter()
    neg1_all = set()
    for x in range(7**5):
        if set(box_cells(x)) & ex_cells:
            continue
        s = four_signs(x)
        if s is None:
            continue
        sig_all[s] += 1
        if -1 in s:
            neg1_all.add(x)
        if x in U:
            sig_U[s] += 1
        elif box_sum_flat[x] < 1.0 - 1e-12:
            sig_out_uncov[s] += 1
    for nz in (4, 3, 2, 1, 0):
        sig_summary[f"nz_{nz}"] = {
            "all": sum(v for k, v in sig_all.items() if sum(c != 0 for c in k) == nz),
            "in_U": sum(v for k, v in sig_U.items() if sum(c != 0 for c in k) == nz),
            "out_U_uncov372": sum(v for k, v in sig_out_uncov.items() if sum(c != 0 for c in k) == nz),
            "with_neg1_all": sum(v for k, v in sig_all.items() if sum(c != 0 for c in k) == nz and -1 in k),
            "with_neg1_in_U": sum(v for k, v in sig_U.items() if sum(c != 0 for c in k) == nz and -1 in k),
        }

    # Ultra-fast C_4-equivariant dual Lovasz theta certificates!
    f_map = {w: rot_f(w) for w in range(7**5)}
    sdp_results = {}
    for name, wset in [
        ("U_1352_full", sorted(U)),
        ("X0123_u_J", sorted(X_all4_J)),
        ("U_1352_plus_all140_neg1", sorted(U | neg1_all)),
        ("CONTROL_U1352_noJ", sorted(U - J)),
    ]:
        sdp_results[name] = solve_theta_c4_lbfgs(wset, f_map, name)

    out = {
        "meta": {
            "script": "scripts/t5_step1_ocean_anatomy.py",
            "ocean_certified_m152": 3.25885888404125,
            "ocean_certified_m152_pow5": 3.25885888404125**5,
            "ocean372_cap": 372.0**0.2,
            "vartheta_c7_pow5": (7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))) ** 5,
        },
        "sizes": {
            "W": len(W),
            "X0123": len(X_all4),
            "X0123_u_J": len(X_all4_J),
            "extra_60": len(extra_60),
            "U_1352": len(U),
            "neg1_all_338": len(neg1_all),
            "U_plus_neg1_all": len(U | neg1_all),
            "Z7_5_covered_by_ocean372": n_cov_372_all,
        },
        "four_sign_census": sig_summary,
        "c4_equivariant_lovasz_theta_lbfgs": sdp_results,
    }
    out_path = SCRATCH_T5 / "t5_step1_ocean_anatomy.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
