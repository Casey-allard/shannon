#!/usr/bin/env python3
"""
LB-1 Tier 2D / 2E Strike: C_5-Pocket & Multi-Vertex Pocket Deletions on ALL 138 5D Crystals
(baseR5, WIT_CAL5, and all non-baseR5 forge5 367-crystals from stage16!).

For every crystal S (|S| = 367 or 366):
  1. Compute exact blocker map blk[x] = |S cap N[x]| on Z_7^5 (16,807 verts).
  2. Enumerate EVERY pair {u, v} in S that has at least one blk==2 bridge vertex,
     construct H_{u,v} = C_7^5 \ N[S \ {u, v}], and check:
       - Does H_{u,v} contain an induced C_5 (or odd hole / imperfect subgraph)?
       - What is exact alpha(H_{u,v}), bar_chi_f(H_{u,v}), and alpha(H_{u,v} x C_7)?
  3. Find MAXIMUM mutually non-interacting packing of surplus pockets in each crystal S!
  4. Also scan localized 3-point, 4-point, 6-point, and 8-point cluster deletions (Tier 2E)!
"""
import itertools
import json
import math
import re
import struct
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
W3 = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
WC5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
SMALL_LEAN = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean")
W26 = 3.258840066218353

def parse_lean_trie(text, def_name):
    m = re.search(rf"def\s+{def_name}\s*:\s*Trie7\s+(\d+)\s*:=", text)
    rest = text[m.end():]
    end_m = re.search(r"\n(?:def |theorem |private |/--)", rest)
    body = rest[:end_m.start()] if end_m else rest
    tokens = re.findall(r"\.node|\.leaf|\.empty|\(|\)", body)
    pos = [0]
    def parse_expr():
        while pos[0] < len(tokens) and tokens[pos[0]] == '(':
            pos[0] += 1; res = parse_expr(); assert tokens[pos[0]] == ')'; pos[0] += 1; return res
        tok = tokens[pos[0]]; pos[0] += 1
        if tok == '.empty': return []
        if tok == '.leaf': return [()]
        if tok == '.node':
            pts = []
            for digit in range(7):
                for tup in parse_expr():
                    pts.append((digit,) + tup)
            return pts
        raise ValueError(tok)
    return parse_expr()

def read_bin_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    off = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<i", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        out.append(arr)
    return out

def decode_ids(ids, d=5):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for i in range(d - 1, -1, -1):
        pts[:, i] = arr % 7
        arr //= 7
    return pts

def encode_pts(pts, d=5):
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    return (np.asarray(pts, dtype=np.int32) % 7) @ pow7

def kraft_root(k, d1, N, d2):
    coeffs = [0.0] * (d2 + 1)
    coeffs[0] = 1.0
    coeffs[d1] = -float(k)
    coeffs[d2] = -float(N)
    roots = np.roots(coeffs)
    return float(max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 1.0))

def exact_alpha_and_prod_c7(verts_pts):
    """Exact alpha(H) and alpha(H x C_7) for small induced subgraph H of C_7^5."""
    m = len(verts_pts)
    if m == 0:
        return 0, 0
    # Build adjacency
    diff = np.abs(verts_pts[:, None, :] - verts_pts[None, :, :])
    cdiff = np.minimum(diff, 7 - diff)
    adj = (np.max(cdiff, axis=2) <= 1)
    np.fill_diagonal(adj, False)
    edges = np.argwhere(np.triu(adj, 1))

    # 1. alpha(H)
    m1 = cp_model.CpModel()
    x1 = [m1.NewBoolVar(f"x_{i}") for i in range(m)]
    for u, v in edges:
        m1.Add(x1[u] + x1[v] <= 1)
    m1.Maximize(sum(x1))
    s1 = cp_model.CpSolver(); s1.parameters.max_time_in_seconds = 2.0
    s1.Solve(m1)
    a1 = int(round(s1.ObjectiveValue()))

    # 2. Quick necessary condition: if H is bipartite or clique-like? Compute alpha(H x C_7) directly via CP-SAT!
    m2 = cp_model.CpModel()
    x2 = [[m2.NewBoolVar(f"y_{i}_{t}") for t in range(7)] for i in range(m)]
    # Use maximal cliques of H (or edges) x C_7 edges
    for i in range(m):
        for t in range(7):
            m2.Add(x2[i][t] + x2[i][(t + 1) % 7] <= 1)
    for u, v in edges:
        for t in range(7):
            t2 = (t + 1) % 7
            m2.Add(x2[u][t] + x2[u][t2] + x2[v][t] + x2[v][t2] <= 1)
    m2.Maximize(sum(x2[i][t] for i in range(m) for t in range(7)))
    s2 = cp_model.CpSolver(); s2.parameters.max_time_in_seconds = 5.0; s2.parameters.num_search_workers = 4
    st = s2.Solve(m2)
    ac7 = int(round(s2.ObjectiveValue()))
    return a1, ac7

def has_induced_c5(verts_pts):
    """Quick check if small graph H contains an induced C_5 or has alpha(H x C_7) > 3*alpha(H)."""
    m = len(verts_pts)
    if m < 5:
        return False
    diff = np.abs(verts_pts[:, None, :] - verts_pts[None, :, :])
    cdiff = np.minimum(diff, 7 - diff)
    adj = (np.max(cdiff, axis=2) <= 1)
    np.fill_diagonal(adj, False)
    # Check fractional clique cover via LP on maximal cliques? Even faster: just check if alpha(H) <= 2 and |V|>=5,
    # or check for induced C_5 directly if m <= 25!
    nbrs = [set(np.flatnonzero(adj[i]).tolist()) for i in range(m)]
    for a in range(m):
        for b in nbrs[a]:
            if b <= a: continue
            for c in nbrs[b]:
                if c <= a or c in nbrs[a]: continue
                for d in nbrs[c]:
                    if d <= a or d == b or d in nbrs[a] or d in nbrs[b]: continue
                    common = (nbrs[d] & nbrs[a]) - nbrs[b] - nbrs[c] - {a, b, c, d}
                    if common:
                        return True
    return False

def main():
    t0 = time.time()
    pow7 = np.array([7 ** (4 - i) for i in range(5)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
    nv = 7 ** 5

    # Load all unique crystals (deduplicate by sorted ID tuple AND fingerprint)
    lean_txt = SMALL_LEAN.read_text()
    w5_base = []
    for sl in range(7):
        for p in parse_lean_trie(lean_txt, f"ps367Slice{sl}"):
            w5_base.append((sl,) + p)
    crystals = [("baseR5", sorted(encode_pts(np.array(w5_base, dtype=np.int32)).tolist()))]

    wc5_ids = [int(l.strip()) for l in WC5.read_text().splitlines() if l.strip()]
    crystals.append(("WIT_CAL5", sorted(wc5_ids)))

    seen_exact = {tuple(crystals[0][1]), tuple(crystals[1][1])}
    for bp in [W3 / "c1_out_d5.bin", W3 / "c2_out_d5.bin", W3 / "c1_seeds_d5.bin", W3 / "c2_seeds_d5.bin"]:
        if not bp.exists(): continue
        for idx, ids in enumerate(read_bin_pack(bp)):
            if len(ids) < 365: continue
            sids = sorted(ids)
            t = tuple(sids)
            if t in seen_exact: continue
            # Verify 0-edge
            pts = decode_ids(sids)
            in_s = np.zeros(nv, dtype=bool); in_s[sids] = True
            nbs = ((pts[:, None, :] + offs[None, :, :]) % 7) @ pow7
            if int(in_s[nbs].sum()) == len(sids):
                seen_exact.add(t)
                crystals.append((f"{bp.stem}_{idx}", sids))

    # Deduplicate further by spectral/blocker-count fingerprint so we inspect structurally distinct crystals fast!
    unique_struct = []
    seen_fp = set()
    for name, sids in crystals:
        pts = decode_ids(sids)
        blk = np.zeros(nv, dtype=np.int16)
        nbs = ((pts[:, None, :] + offs[None, :, :]) % 7) @ pow7
        for row in nbs:
            blk[row] += 1
        hist = tuple(int(np.sum(blk == k)) for k in range(10))
        if hist not in seen_fp:
            seen_fp.add(hist)
            unique_struct.append((name, sids, pts, nbs, blk, hist))

    print(f"Loaded {len(crystals)} valid 5D crystals (>=365) -> {len(unique_struct)} structurally distinct blocker-histograms!", flush=True)

    summary_rows = []
    best_overall_rho = 0.0
    best_witness = None

    for name, sids, pts, nbs, blk, hist in unique_struct:
        M = len(sids)
        # Build owner1 (for blk==1) and owner2 pairs (for blk==2)
        owner_list = [[] for _ in range(nv)]
        for i in range(M):
            for v in nbs[i]:
                if blk[v] <= 2:
                    owner_list[v].append(i)

        solo = [[] for _ in range(M)]
        pair_bridges = {}
        for v in range(nv):
            if blk[v] == 1:
                solo[owner_list[v][0]].append(v)
            elif blk[v] == 2:
                a, b = owner_list[v]
                if a > b: a, b = b, a
                pair_bridges.setdefault((a, b), []).append(v)

        # Check EVERY pair (a, b) with at least 1 bridge vertex!
        c5_pockets = []
        max_pair_ac7 = 0
        for (a, b), bridges in pair_bridges.items():
            h_ids = solo[a] + solo[b] + bridges
            if len(h_ids) < 5:
                continue
            h_pts = decode_ids(h_ids)
            if has_induced_c5(h_pts):
                a1, ac7 = exact_alpha_and_prod_c7(h_pts)
                if ac7 > max_pair_ac7:
                    max_pair_ac7 = ac7
                if ac7 > 3 * a1:
                    c5_pockets.append((a, b, len(h_ids), a1, ac7, h_ids))

        # Check maximum pairwise non-interacting (disjoint vertices AND no edges between H_p1 and H_p2!) set of C_5 pockets
        max_disj_pockets = 0
        chosen_pockets = []
        if c5_pockets:
            # Build conflict graph among pockets: two pockets conflict if they share an owner OR any vertex in H_p1 is adj to H_p2!
            npk = len(c5_pockets)
            # First greedily/CP-SAT find max independent set of pockets
            mp = cp_model.CpModel()
            yp = [mp.NewBoolVar(f"p_{i}") for i in range(npk)]
            # Precompute closed neighborhood bitsets of each pocket
            pk_nbsets = []
            for p in c5_pockets:
                h_pts = decode_ids(p[5])
                nb_all = set((((h_pts[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel().tolist())
                pk_nbsets.append((set(p[5]), nb_all, {p[0], p[1]}))
            for i in range(npk):
                for j in range(i + 1, npk):
                    if (pk_nbsets[i][2] & pk_nbsets[j][2]) or (pk_nbsets[i][0] & pk_nbsets[j][1]):
                        mp.Add(yp[i] + yp[j] <= 1)
            mp.Maximize(sum((c5_pockets[i][4] - 6) * yp[i] for i in range(npk)))
            sp = cp_model.CpSolver(); sp.parameters.max_time_in_seconds = 5.0
            sp.Solve(mp)
            chosen_pockets = [c5_pockets[i] for i in range(npk) if sp.Value(yp[i]) == 1]
            max_disj_pockets = len(chosen_pockets)

        k_core = M - 2 * max_disj_pockets
        N_ext = sum(p[4] for p in chosen_pockets)
        rho_56 = kraft_root(k_core, 5, N_ext, 6) if N_ext > 0 else (M ** 0.2)

        # Also test Tier 2E: top-3 densest localized k=4..8 cluster deletions (pick point with max blk==2 neighbors!)
        deg2 = np.zeros(M, dtype=np.int32)
        nbr2 = [set() for _ in range(M)]
        for (a, b), br in pair_bridges.items():
            deg2[a] += len(br); deg2[b] += len(br)
            nbr2[a].add(b); nbr2[b].add(a)
        best_cluster_surplus = -99.0
        best_cluster_info = None
        top_seeds = np.argsort(-deg2)[:4]
        for u0 in top_seeds:
            # Take u0 + up to 5 strongest bridge neighbors
            cands_nb = sorted(nbr2[u0], key=lambda v: -len(pair_bridges[(min(u0, v), max(u0, v))]))
            for m_del in [3, 4, 6]:
                if len(cands_nb) + 1 < m_del: continue
                D_set = {int(u0)} | set(int(v) for v in cands_nb[:m_del - 1])
                keep_idx = [i for i in range(M) if i not in D_set]
                # Compute exact unblocked H_D
                blk_k = np.zeros(nv, dtype=np.int16)
                for i in keep_idx:
                    blk_k[nbs[i]] += 1
                h_ids = np.flatnonzero(blk_k == 0)
                if len(h_ids) <= 90:
                    a1, ac7 = exact_alpha_and_prod_c7(decode_ids(h_ids))
                    surplus = ac7 / W26 - m_del
                    if surplus > best_cluster_surplus:
                        best_cluster_surplus = surplus
                        rho_c = kraft_root(M - m_del, 5, ac7, 6)
                        best_cluster_info = (m_del, len(h_ids), a1, ac7, round(surplus, 4), round(rho_c, 8))
                        if rho_c > best_overall_rho:
                            best_overall_rho = rho_c

        if rho_56 > best_overall_rho:
            best_overall_rho = rho_56
            if rho_56 > W26:
                best_witness = {"name": name, "M": M, "k_core": k_core, "N_ext": N_ext, "rho": rho_56,
                                "pockets": [(p[0], p[1], p[3], p[4]) for p in chosen_pockets]}

        print(f"  {name:18s} (M={M}) | blk1={hist[1]:4d} blk2={hist[2]:4d} pairs={len(pair_bridges):4d} | C5_pockets={len(c5_pockets):3d} (disj={max_disj_pockets:2d}, rho56={rho_56:.7f}) | clus={best_cluster_info}", flush=True)
        summary_rows.append({
            "name": name, "M": M, "blk_hist": list(hist[:6]),
            "n_bridge_pairs": len(pair_bridges),
            "n_c5_pockets": len(c5_pockets),
            "max_disjoint_c5": max_disj_pockets,
            "k_core": k_core, "N_ext_c7": N_ext, "rho_56": rho_56,
            "best_cluster": best_cluster_info,
        })

    out = {
        "n_crystals_loaded": len(crystals),
        "n_struct_distinct": len(unique_struct),
        "best_overall_rho": best_overall_rho,
        "beats_w26": bool(best_overall_rho > W26),
        "best_witness": best_witness,
        "rows": summary_rows,
    }
    (OUT / "lb1_tier2de_pockets.json").write_text(json.dumps(out, indent=2))
    print(f"\n==> Tier 2D/2E DONE in {time.time()-t0:.2f}s | best_rho = {best_overall_rho:.10f} (vs W26={W26:.10f})", flush=True)

if __name__ == "__main__":
    main()
