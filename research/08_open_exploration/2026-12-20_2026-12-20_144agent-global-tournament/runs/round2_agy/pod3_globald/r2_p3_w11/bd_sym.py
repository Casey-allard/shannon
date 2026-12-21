#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact real orthogonal irreducible representations of B_d = {+-1}^d wr S_d
(d <= 4) via Young's orthogonal form + Mackey induction, and exact
block-diagonalization of B_d-equivariant symmetric matrices on Z_q^d.
"""
from __future__ import annotations

import itertools
import math
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np


def partitions(n: int):
    if n == 0:
        yield ()
        return
    def rec(rem: int, mx: int, cur: List[int]):
        if rem == 0:
            yield tuple(cur)
            return
        for k in range(min(rem, mx), 0, -1):
            cur.append(k)
            yield from rec(rem - k, k, cur)
            cur.pop()
    yield from rec(n, n, [])


def standard_young_tableaux(lam: Tuple[int, ...]) -> List[Tuple[Tuple[int, int], ...]]:
    """Return list of SYTs of shape lam, each represented as pos[k] = (row, col) for k=0..n-1."""
    n = sum(lam)
    if n == 0:
        return [()]
    r = len(lam)
    shape = list(lam)
    filled = [0] * r
    pos: List[Tuple[int, int]] = [(0, 0)] * n
    out: List[Tuple[Tuple[int, int], ...]] = []

    def rec(k: int):
        if k == n:
            out.append(tuple(pos))
            return
        for row in range(r):
            col = filled[row]
            if col < shape[row] and (row == 0 or filled[row - 1] > col):
                filled[row] += 1
                pos[k] = (row, col)
                rec(k + 1)
                filled[row] -= 1
    rec(0)
    return out


def sn_adjacent_gens(lam: Tuple[int, ...]) -> List[np.ndarray]:
    """Young's orthogonal form matrices for adjacent transpositions s_i = (i, i+1)."""
    n = sum(lam)
    if n <= 1:
        return []
    syts = standard_young_tableaux(lam)
    syt_idx = {t: idx for idx, t in enumerate(syts)}
    dim = len(syts)
    gens: List[np.ndarray] = []
    for i in range(n - 1):
        M = np.zeros((dim, dim), dtype=float)
        for p, t in enumerate(syts):
            r1, c1 = t[i]
            r2, c2 = t[i + 1]
            # Axial distance r = content(i+1) - content(i)
            dist = (c2 - r2) - (c1 - r1)
            M[p, p] = 1.0 / dist
            if abs(dist) >= 2:
                tl = list(t)
                tl[i], tl[i + 1] = tl[i + 1], tl[i]
                q = syt_idx[tuple(tl)]
                val = math.sqrt(1.0 - 1.0 / (dist * dist))
                M[p, q] = val
        gens.append(M)
    return gens


def build_bd_elements(d: int):
    """Enumerate all elements g = (perm, signs) of B_d acting by (g.v)_i = signs[i] * v[perm[i]].

    Let's check group multiplication:
    ((p1, s1) * (p2, s2)).v_i = s1_i * ((p2, s2).v)_{p1_i} = s1_i * s2_{p1_i} * v_{p2_{p1_i}}.
    So (p1, s1) * (p2, s2) = (tuple(p2[p1[i]]), tuple(s1[i]*s2[p1[i]])).
    Generators:
      - s_k: swap coords k and k+1, signs all +1
      - t_k: identity perm, sign -1 at k
    """
    elems = []
    elem_idx = {}
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            g = (perm, signs)
            elem_idx[g] = len(elems)
            elems.append(g)
    return elems, elem_idx


def _word_for_element(perm: Tuple[int, ...], signs: Tuple[int, ...]) -> List[Tuple[str, int]]:
    """Express g = (perm, signs) as a product of generators t_k and s_k.
    (g.v)_i = signs[i] * v[perm[i]] = (diag(signs) * P_perm * v)_i.
    So g = (prod_{k: signs[k]==-1} t_k) * P_perm.
    We factor P_perm into adjacent transpositions using bubble sort.
    """
    d = len(perm)
    word: List[Tuple[str, int]] = []
    for k in range(d):
        if signs[k] == -1:
            word.append(("t", k))
    # Factor P_perm: we want P_perm = s_{a1} s_{a2} ... s_{am}
    # Apply generators on the right: if (P_perm v)_i = v[perm[i]],
    # then (P_perm * s_k) swaps perm[k] and perm[k+1].
    arr = list(perm)
    swaps = []
    for i in range(d):
        for j in range(d - 1 - i):
            if arr[j] > arr[j + 1]:
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
                swaps.append(j)
    # Now s_{swaps[-1]} * ... * s_{swaps[0]} * P_perm = I
    # => P_perm = s_{swaps[0]} * ... * s_{swaps[-1]}
    for k in swaps:
        word.append(("s", k))
    return word


def build_bd_irreps(d: int, verify: bool = True):
    """Build exact orthogonal matrix representations for all irreps of B_d.

    Returns dict with:
      - elems: list of (perm, signs)
      - elem_idx: dict g -> idx
      - irreps: list of ((lam, mu), dim, mats) where mats has shape (|B_d|, dim, dim)
    """
    elems, elem_idx = build_bd_elements(d)
    G = len(elems)
    irreps = []
    for a in range(d + 1):
        b = d - a
        subsets = list(itertools.combinations(range(d), a))
        for lam in partitions(a):
            syts_l = standard_young_tableaux(lam)
            fl = len(syts_l)
            gens_l = sn_adjacent_gens(lam)
            for mu in partitions(b):
                syts_m = standard_young_tableaux(mu)
                fm = len(syts_m)
                gens_m = sn_adjacent_gens(mu)
                dim = len(subsets) * fl * fm
                sub_idx = {s: idx for idx, s in enumerate(subsets)}

                def basis_idx(si: int, p: int, q: int) -> int:
                    return (si * fl + p) * fm + q

                # Build generator matrices
                t_mats = []
                for k in range(d):
                    M = np.zeros((dim, dim), dtype=float)
                    for si, s in enumerate(subsets):
                        sgn = 1.0 if k in s else -1.0
                        for p in range(fl):
                            for q in range(fm):
                                idx = basis_idx(si, p, q)
                                M[idx, idx] = sgn
                    t_mats.append(M)

                s_mats = []
                for k in range(d - 1):
                    M = np.zeros((dim, dim), dtype=float)
                    for si, s in enumerate(subsets):
                        in1 = k in s
                        in2 = (k + 1) in s
                        if in1 and in2:
                            # Relative rank of k inside s
                            rk = s.index(k)
                            Gl = gens_l[rk]
                            for p1 in range(fl):
                                for p2 in range(fl):
                                    val = Gl[p1, p2]
                                    if val != 0.0:
                                        for q in range(fm):
                                            M[basis_idx(si, p1, q), basis_idx(si, p2, q)] = val
                        elif (not in1) and (not in2):
                            sc = [x for x in range(d) if x not in s]
                            rk = sc.index(k)
                            Gm = gens_m[rk]
                            for q1 in range(fm):
                                for q2 in range(fm):
                                    val = Gm[q1, q2]
                                    if val != 0.0:
                                        for p in range(fl):
                                            M[basis_idx(si, p, q1), basis_idx(si, p, q2)] = val
                        else:
                            # Swap k <-> k+1 in subset s
                            ns = tuple(sorted((k + 1 if x == k else (k if x == k + 1 else x)) for x in s))
                            nsi = sub_idx[ns]
                            for p in range(fl):
                                for q in range(fm):
                                    M[basis_idx(nsi, p, q), basis_idx(si, p, q)] = 1.0
                    s_mats.append(M)

                mats = np.empty((G, dim, dim), dtype=float)
                for gi, (perm, signs) in enumerate(elems):
                    word = _word_for_element(perm, signs)
                    M = np.eye(dim, dtype=float)
                    for kind, k in word:
                        M = M @ (t_mats[k] if kind == "t" else s_mats[k])
                    mats[gi] = M
                irreps.append(((lam, mu), dim, mats))

    if verify:
        # Check sum(dim^2) == |B_d|
        assert sum(dim * dim for _, dim, _ in irreps) == G
        # Check orthogonality and homomorphism on sample products
        rng = np.random.default_rng(42)
        sample_pairs = [(int(rng.integers(G)), int(rng.integers(G))) for _ in range(12)]
        chars = []
        for (lam, mu), dim, mats in irreps:
            eye = np.eye(dim)
            for gi in range(0, G, max(1, G // 16)):
                err = np.max(np.abs(mats[gi].T @ mats[gi] - eye))
                assert err < 1e-12, f"Orthogonality fail {(lam, mu)}: {err}"
            for i1, i2 in sample_pairs:
                p1, s1 = elems[i1]
                p2, s2 = elems[i2]
                g12 = (tuple(p2[p1[k]] for k in range(d)), tuple(s1[k] * s2[p1[k]] for k in range(d)))
                i12 = elem_idx[g12]
                err = np.max(np.abs(mats[i1] @ mats[i2] - mats[i12]))
                assert err < 1e-12, f"Hom fail {(lam, mu)}: {err}"
            chars.append(np.trace(mats, axis1=1, axis2=2))
        C = np.array(chars)
        gram = (C @ C.T) / G
        assert np.allclose(gram, np.eye(len(irreps)), atol=1e-12), f"Char gram fail: {np.max(np.abs(gram - np.eye(len(irreps))))}"

    return {"d": d, "G": G, "elems": elems, "elem_idx": elem_idx, "irreps": irreps}


def build_symmetry_blocks(bd: dict, verts: List[Tuple[int, ...]], q: int, verify: bool = True):
    """For a B_d-invariant subset `verts` of Z_q^d, build exact orthonormal
    block-diagonalizing bases for each nonzero irrep of B_d.

    For each irrep rho of dimension d_rho and multiplicity m_rho in R[verts]:
      Returns W_rho in R^{|verts| x m_rho} such that:
        - W_rho.T @ W_rho = I_{m_rho}
        - E_{11}^{(rho)} @ W_rho = W_rho
      AND for any B_d-equivariant real symmetric matrix M on verts,
        B_rho(M) = W_rho.T @ M @ W_rho  in R^{m_rho x m_rho}
      has eigenvalues equal to those of M on the rho-isotypic component (each repeated d_rho times).

    Also returns orbit-sparse representation for fast exact construction of B_rho(M)
    from a single representative per B_d-orbit!
    """
    d = bd["d"]
    G = bd["G"]
    elems = bd["elems"]
    N = len(verts)
    vid = {v: i for i, v in enumerate(verts)}

    # Group verts into B_d orbits
    def orb_key(v):
        return tuple(sorted(min(x % q, (-x) % q) for x in v))

    orbits_dict: Dict[Tuple[int, ...], List[int]] = defaultdict(list)
    for idx, v in enumerate(verts):
        orbits_dict[orb_key(v)].append(idx)
    orb_keys = sorted(orbits_dict.keys())
    orb_lists = [orbits_dict[k] for k in orb_keys]
    n_orbs = len(orb_lists)

    # Precompute permutation action of all g in B_d on each orbit locally
    orb_actions = []
    for olist in orb_lists:
        osz = len(olist)
        loc = {verts[gi]: li for li, gi in enumerate(olist)}
        act = np.empty((G, osz), dtype=np.int32)
        for gi, (perm, signs) in enumerate(elems):
            for li, vidx in enumerate(olist):
                v = verts[vidx]
                w = tuple((signs[k] * v[perm[k]]) % q for k in range(d))
                act[gi, li] = loc[w]
        orb_actions.append(act)

    # Build W_rho and companion Q_rho (for fast single-rep orbit evaluation)
    # Wait: E_{k,1}^{(rho)} = (d_rho/G) sum_g rho_{k,1}(g) pi(g)
    # If w in im(E_{11}) with ||w||=1, then w^(k) = E_{k,1} w satisfies:
    #   <w^(k), w'^(k)> = <w, E_{1,k} E_{k,1} w'> = <w, E_{11} w'> = <w, w'>!
    #   And pi(g) w^(k) = sum_l rho_{l,k}(g) w^(l)!
    # Therefore for ANY B_d-equivariant matrix M:
    #   (W_rho^T M W_rho)_{a,b} = (1/d_rho) sum_k (w_a^(k))^T M w_b^(k)
    #                           = (1/d_rho) sum_{u,v} M_{u,v} sum_k w_a^(k)(u) w_b^(k)(v)
    # Since K(u,v) = (1/d_rho) sum_k w_a^(k)(u) w_b^(k)(v) is B_d-invariant (K(gu,gv)=K(u,v)):
    #   (W_rho,i^T M W_rho,j)_{a,b} = |O_i| * sum_{v in O_j} M_{u_i, v} * K_{ij}(u_i, v)_{a,b}!
    blocks = []
    for (lam, mu), d_rho, mats in bd["irreps"]:
        # Project each orbit via E_{11}^{(rho)}
        # Use mats[:, 0, 0] (real orthogonal, rho(g^{-1})_{11} = rho(g)_{11}!)
        # CAREFUL: check definition of pi(g): (pi(g) f)(v) = f(g^{-1} v), i.e., pi(g) e_v = e_{g v}.
        # Group algebra idempotent: E_{k,1} = (d_rho/G) sum_g rho_{k,1}(g^{-1}) pi(g) = (d_rho/G) sum_g rho_{1,k}(g) pi(g)!
        # Let's check: E_{1,k} E_{k,1} = (d/G)^2 sum_{g,h} rho_{k,1}(g) rho_{1,k}(h) pi(gh)
        #   = (d/G)^2 sum_x (sum_g rho_{k,1}(g) rho_{1,k}(g^{-1} x)) pi(x) = (d/G) sum_x rho_{1,1}(x) pi(x) = E_{11}!
        # Wait: (rho(g) rho(h))_{11} = sum_k rho_{1k}(g) rho_{k1}(h), so using rho_{1,k}(g) in E_{k,1}:
        #   E_{1,k} E_{k,1} = (d/G)^2 sum_{g,h} rho_{k,1}(g) rho_{1,k}(h) pi(gh)
        #   Wait: let x = gh, h = g^{-1} x => rho_{1,k}(g^{-1} x) = sum_m rho_{m,1}(g) rho_{m,k}(x).
        #   Sum_g rho_{k,1}(g) rho_{m,1}(g) = (G/d) delta_{k,m} => (d/G) sum_x rho_{k,k}(x) pi(x)...
        # Let's just define E_{k,1} = (d_rho/G) sum_g rho_{k,1}(g) pi(g^{-1})!
        # Since pi(g^{-1}) e_v = e_{g^{-1} v}, and (M)_{g^{-1}u, g^{-1}v} = M_{u,v}, this works identically!
        # Specifically: E_{k,1} e_v = (d_rho/G) sum_g rho_{k,1}(g) e_{g^{-1} v}.
        # Check pi(h) E_{k,1} e_v = (d/G) sum_g rho_{k,1}(g) e_{h g^{-1} v}; let g' = g h^{-1} => g = g' h:
        #   = (d/G) sum_{g'} sum_l rho_{k,l}(g') rho_{l,1}(h) e_{g'^{-1} v} = sum_l rho_{l,1}(h) E_{k,l} e_v!
        # Check E_{1,k} E_{k,1}:
        #   = (d/G)^2 sum_{g,h} rho_{1,k}(g) rho_{k,1}(h) pi(g^{-1} h^{-1}) = (d/G)^2 sum_{g,h} rho_{1,k}(g) rho_{k,1}(h) pi((hg)^{-1})
        #   let x = hg => h = x g^{-1}: sum_g rho_{k,1}(x g^{-1}) rho_{1,k}(g) = sum_{g,m} rho_{k,m}(x) rho_{1,m}(g) rho_{1,k}(g) = (G/d) rho_{k,k}(x).
        # Instead take E_{k,1} = (d_rho/G) sum_g rho_{1,k}(g) pi(g):
        #   pi(h) E_{k,1} = (d/G) sum_g rho_{1,k}(g) pi(hg) = (d/G) sum_x rho_{1,k}(h^{-1} x) pi(x)
        #                 = (d/G) sum_x sum_l rho_{l,1}(h) rho_{l,k}(x) pi(x) = sum_l rho_{l,1}(h) E_{k,l} ...
        # Standard textbook formula (exact!): E_{ij} = (d_rho/G) sum_g rho_{ji}(g^{-1}) pi(g) = (d_rho/G) sum_g rho_{ij}(g) pi(g).
        # Check: E_{ij} E_{kl} = (d/G)^2 sum_{g,h} rho_{ij}(g) rho_{kl}(h) pi(gh)
        #   let x = gh, h = g^{-1} x => rho_{kl}(g^{-1} x) = sum_m rho_{mk}(g) rho_{ml}(x).
        #   Sum_g rho_{ij}(g) rho_{mk}(g) = (G/d) delta_{im} delta_{jk} => delta_{jk} (d/G) sum_x rho_{il}(x) pi(x) = delta_{jk} E_{il}!
        # So with E_{ij} = (d_rho/G) sum_g rho_{ij}(g) pi(g):
        #   E_{11}^2 = E_{11},  E_{1,k} E_{k,1} = E_{11},  E_{k,1}^T = E_{1,k}!
        #   And pi(h) E_{k,1} = (d/G) sum_x rho_{k,1}(h^{-1} x) pi(x) = sum_l rho_{l,k}(h) E_{l,1}!
        # YES! EXACT!
        r00 = mats[:, 0, 0] * (d_rho / G)
        orb_W = []
        orb_Q = []  # shape (osz, m_i, d_rho)
        m_list = []
        for oi, (olist, act) in enumerate(zip(orb_lists, orb_actions)):
            osz = len(olist)
            # Build E_{11} on orbit oi
            E11 = np.zeros((osz, osz), dtype=float)
            for gi in range(G):
                c = r00[gi]
                if c != 0.0:
                    E11[act[gi], np.arange(osz)] += c
            # Symmetrize to remove 1e-16 noise and extract orthonormal basis of col space
            E11 = 0.5 * (E11 + E11.T)
            evals, evecs = np.linalg.eigh(E11)
            sel = evals > 0.5
            m_i = int(np.sum(sel))
            m_list.append(m_i)
            if m_i == 0:
                orb_W.append(np.zeros((osz, 0), dtype=float))
                orb_Q.append(np.zeros((osz, 0, d_rho), dtype=float))
                continue
            Wi = evecs[:, sel]  # (osz, m_i)
            orb_W.append(Wi)
            # Compute W_i^{(k)} = E_{k,1} @ Wi for k=0..d_rho-1
            Qi = np.zeros((osz, m_i, d_rho), dtype=float)
            for k in range(d_rho):
                if k == 0:
                    Qi[:, :, 0] = Wi
                else:
                    rk0 = mats[:, k, 0] * (d_rho / G)
                    res = np.zeros((osz, m_i), dtype=float)
                    for gi in range(G):
                        c = rk0[gi]
                        if c != 0.0:
                            res[act[gi], :] += c * Wi
                    Qi[:, :, k] = res
            orb_Q.append(Qi)

        m_tot = sum(m_list)
        if m_tot == 0:
            continue
        # Offsets of each orbit in the m_tot block
        offsets = []
        cur = 0
        for m_i in m_list:
            offsets.append((cur, cur + m_i))
            cur += m_i
        blocks.append({
            "irrep": (lam, mu),
            "dim": d_rho,
            "m": m_tot,
            "m_list": m_list,
            "offsets": offsets,
            "orb_W": orb_W,
            "orb_Q": orb_Q,
        })

    out = {
        "N": N,
        "verts": verts,
        "orb_keys": orb_keys,
        "orb_lists": orb_lists,
        "orb_reps": [ol[0] for ol in orb_lists],
        "orb_sizes": [len(ol) for ol in orb_lists],
        "blocks": blocks,
    }

    if verify:
        # Check sum(d_rho * m_rho) == N
        assert sum(b["dim"] * b["m"] for b in blocks) == N
        # Test on a random B_d-equivariant symmetric matrix (only if N <= 500 for speed)
        if N <= 500:
            rng = np.random.default_rng(123)
            # Build random B_d-invariant pair values using fast canonical key
            pair_vals = {}
            M = np.zeros((N, N), dtype=float)
            vid_map = {v: i for i, v in enumerate(verts)}
            for i in range(N):
                for j in range(i, N):
                    vi, vj = verts[i], verts[j]
                    # canonicalize (vi, vj) under B_d + swap
                    best = None
                    for perm, signs in elems:
                        wi = tuple((signs[k] * vi[perm[k]]) % q for k in range(d))
                        wj = tuple((signs[k] * vj[perm[k]]) % q for k in range(d))
                        c1 = (wi, wj) if wi <= wj else (wj, wi)
                        if best is None or c1 < best:
                            best = c1
                    if best not in pair_vals:
                        pair_vals[best] = float(rng.standard_normal())
                    M[i, j] = M[j, i] = pair_vals[best]
            eigs_full = np.sort(np.linalg.eigvalsh(M))
            eigs_blk = []
            for b in blocks:
                Bm = eval_block_from_reps(out, b, M)
                # Also compare with brute-force W^T M W
                W = np.zeros((N, b["m"]), dtype=float)
                for oi, olist in enumerate(orb_lists):
                    s, e = b["offsets"][oi]
                    if s < e:
                        W[olist, s:e] = b["orb_W"][oi]
                Bm_bf = W.T @ M @ W
                assert np.allclose(Bm, Bm_bf, atol=1e-11), f"Fast vs BF block fail {b['irrep']}: {np.max(np.abs(Bm - Bm_bf))}"
                ev = np.linalg.eigvalsh(Bm)
                for val in ev:
                    eigs_blk.extend([val] * b["dim"])
            eigs_blk = np.sort(np.array(eigs_blk))
            assert np.allclose(eigs_full, eigs_blk, atol=1e-11), f"Spectrum fail: {np.max(np.abs(eigs_full - eigs_blk))}"
    return out


def eval_block_from_reps(sym: dict, blk: dict, M: np.ndarray) -> np.ndarray:
    """Fast exact evaluation of B_rho(M) using only 1 representative per orbit!"""
    m = blk["m"]
    d_rho = blk["dim"]
    Bm = np.zeros((m, m), dtype=float)
    orb_lists = sym["orb_lists"]
    n_orbs = len(orb_lists)
    for oi in range(n_orbs):
        si, ei = blk["offsets"][oi]
        if si == ei:
            continue
        rep_i = orb_lists[oi][0]
        osz_i = len(orb_lists[oi])
        # Qi_rep has shape (m_i, d_rho)
        Qi_rep = blk["orb_Q"][oi][0]  # rep_i is index 0 in olist
        scale = osz_i / float(d_rho)
        for oj in range(n_orbs):
            sj, ej = blk["offsets"][oj]
            if sj == ej:
                continue
            olist_j = orb_lists[oj]
            m_row = M[rep_i, olist_j]  # shape (osz_j,)
            # Qj has shape (osz_j, m_j, d_rho)
            # We want sum_v m_row[v] * (Qi_rep @ Qj[v].T)
            Qj_w = np.tensordot(m_row, blk["orb_Q"][oj], axes=(0, 0))  # (m_j, d_rho)
            Bm[si:ei, sj:ej] = scale * (Qi_rep @ Qj_w.T)
    return 0.5 * (Bm + Bm.T)


if __name__ == "__main__":
    import time
    for d in (1, 2, 3, 4):
        t0 = time.perf_counter()
        bd = build_bd_irreps(d, verify=True)
        print(f"d={d}: |B_{d}|={bd['G']}, {len(bd['irreps'])} irreps verified in {time.perf_counter()-t0:.3f}s")
    # Verify spectrum on C_7^2 (N=49) and C_7^1 (N=7) and C_5^2 (N=25)
    for q, d in ((7, 1), (5, 2), (7, 2)):
        bd = build_bd_irreps(d, verify=False)
        verts = [v for v in itertools.product(range(q), repeat=d) if any(x not in (0, 1, q - 1) for x in v)]
        t0 = time.perf_counter()
        sym = build_symmetry_blocks(bd, verts, q, verify=True)
        print(f"C_{q}^{d} Nbar(0): |S|={len(verts)}, {len(sym['blocks'])} blocks, max_m={max(b['m'] for b in sym['blocks'])}, verified spectrum in {time.perf_counter()-t0:.3f}s")
    # Build C_7^4 Nbar(0) blocks and benchmark speed!
    bd4 = build_bd_irreps(4, verify=False)
    verts4 = [v for v in itertools.product(range(7), repeat=4) if any(x in (2, 3, 4, 5) for x in v)]
    t0 = time.perf_counter()
    sym4 = build_symmetry_blocks(bd4, verts4, 7, verify=True)
    print(f"C_7^4 Nbar(0): |S|={len(verts4)}, {len(sym4['blocks'])} blocks, max_m={max(b['m'] for b in sym4['blocks'])}, sum_m={sum(b['m'] for b in sym4['blocks'])}, built in {time.perf_counter()-t0:.3f}s")
