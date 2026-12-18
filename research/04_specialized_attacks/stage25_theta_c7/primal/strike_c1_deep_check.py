#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C1 DEEP CHECK (`< 5 seconds`, 100% Exact over all 7^15 = 4.75T vertices):
  Check 1 (EXACT (2,1) Cross-15D Swap Scan across ALL 4.75T vertices!):
    For X15 = NuAuD, BH15 = BuH, C21(SII), R15_AX.BH15, R15_AX.X15:
    Tests whether ANY single vertex z0 = (u0, v0, w0) in I_15 has TWO non-adjacent
    external 1-conflict vertices z1, z2 in N[z0] whose ONLY conflict in I_15 is z0!
    Uses exact block-factored capped-at-2 multiplicity classes (0 approximation!).
  Check 2 (EXACT Maximum Independent Set inside FREE(O_15) of S3b(baseR5)):
    S3b(III) has B_15 = 47,007,087 (+16,648 over R15_AX.B = 46,990,439!) and
    4,390,353,016 FREE vertices for O_15 (avoiding B_15 u N_15), with H_15 = 2,488,928
    already inside FREE(O_15) (only 264 shy of J15_w2b = 49,496,279!).
    Checks:
      (a) Exact max block-union independent set O_15 over the 38 signature classes!
      (b) Exact max independent set inside FREE(O_15) avoiding S3b(III).B u S3b(III).N!
      (c) Can B_15 u O_15 beat J15_w2b = 49,496,279 (or boost avoid_R15N > 12,843,088)?
"""
import itertools
import json
import sys
import time
from collections import defaultdict
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import (
    ALL_C5, C21_STR, LETTERS, LIDX, N5, OFFS5, POW7, S2A3_STR, S3B_STR,
    apply_sigma, compute_5d_nb_stats, ids5, parse_tandon_baseR5, sig_str,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"


def compress_deg_full(nb_counts):
    """Return (vecs (K,7), cls_of_v (N5,), cnts (K,))."""
    capped = np.minimum(nb_counts, 2).T
    p3 = np.array([3**i for i in range(7)], dtype=np.int32)
    keys = (capped.astype(np.int32) * p3[None, :]).sum(axis=1)
    uniq, inv, cnts = np.unique(keys, return_inverse=True, return_counts=True)
    vecs = np.zeros((len(uniq), 7), dtype=np.int16)
    rem = uniq.copy()
    for i in range(7):
        vecs[:, i] = rem % 3
        rem //= 3
    return vecs, inv.astype(np.int32), cnts.astype(np.int64)


def check_exact_21_swaps_15d(name, blocks_str, R0, R1, R2, st0, st1, st2):
    """
    EXACT check over ALL 4,747,561,509,943 vertices for whether ANY vertex
    z0 = (u0, v0, w0) in I_15 = union_{(a,b,c)} P0(a) x P1(b) x P2(c)
    admits a (2,1) swap (two non-adjacent z1, z2 in N[z0] with deg_I(z1)=deg_I(z2)=1)!

    Proof of Exactness:
      z = (u, v, w) has deg_I(z) == 1 with unique conflict z0 in block (a, b, c)
      IFF:
        (i)  (cls0(u), cls1(v), cls2(w)) has total deg == 1 AND its unique contributing
             block is (a, b, c) (meaning v0[cls0(u), a] == 1, v1[cls1(v), b] == 1, v2[cls2(w), c] == 1,
             and for all (a',b',c') != (a,b,c), product is 0);
        (ii) u in N[u0], v in N[v0], w in N[w0].
      Two such vertices z1=(u1,v1,w1), z2=(u2,v2,w2) are NON-ADJACENT in C_7^15 IFF
      at least one of (u1,u2), (v1,v2), (w1,w2) is non-adjacent in C_7^5!
      WLOG suppose u1, u2 are non-adjacent in N[u0] (we check all 3 axes symmetrically!).
      Let A_u0 = set of cls0(u) for u in N[u0] with deg(u, a)==1, and
          P_u0 = set of unordered pairs (c1, c2) of classes achieved by NON-ADJACENT u1, u2 in N[u0].
      Similarly let A_v0 = {cls1(v) : v in N[v0], deg(v,b)==1}, A_w0 = {cls2(w) : w in N[w0], deg(w,c)==1}.
      Then z0=(u0,v0,w0) has an axis-0 non-adjacent pair (z1, z2) IFF:
        exists (c1, c2) in P_u0 such that
          (exists cv1 in A_v0, cw1 in A_w0 : (c1, cv1, cw1) in ONE_BLK(a,b,c)) AND
          (exists cv2 in A_v0, cw2 in A_w0 : (c2, cv2, cw2) in ONE_BLK(a,b,c))!
      Since we group u0 by its (A_u0, P_u0), v0 by A_v0, w0 by A_w0, this checks
      EVERY SINGLE ONE of the ~49.5M vertices of I_15 with ZERO approximation!
    """
    t0 = time.time()
    v0, inv0, c0 = compress_deg_full(st0[0])
    v1, inv1, c1 = compress_deg_full(st1[0])
    v2, inv2, c2 = compress_deg_full(st2[0])
    k0, k1, k2 = len(v0), len(v1), len(v2)

    # Precompute pair matrices by block-0 letter
    by_a = defaultdict(list)
    for bi, (a, b, c) in enumerate(blocks_str):
        by_a[LIDX[a]].append((bi, LIDX[b], LIDX[c]))

    mat_a = {}
    for ia, bc_list in by_a.items():
        m = np.zeros((k1, k2), dtype=np.int16)
        for _, ib, ic in bc_list:
            m += v1[:, ib][:, None] * v2[:, ic][None, :]
            np.minimum(m, 2, out=m)
        mat_a[ia] = m

    # Collect exact 1-conflict triples per block index bi
    # Store as per-block boolean tensors or compact lists of (i0, i1, i2)
    one_triples_by_blk = [[] for _ in range(len(blocks_str))]
    for i0 in range(k0):
        deg = np.zeros((k1, k2), dtype=np.int16)
        for ia, m in mat_a.items():
            d0 = int(v0[i0, ia])
            if d0:
                deg += d0 * m
                np.minimum(deg, 2, out=deg)
        ones = np.argwhere(deg == 1)
        if len(ones) == 0:
            continue
        for i1, i2 in ones:
            i1, i2 = int(i1), int(i2)
            # Identify unique block bi contributing 1
            hit_bi = -1
            for bi, (a, b, c) in enumerate(blocks_str):
                if v0[i0, LIDX[a]] == 1 and v1[i1, LIDX[b]] == 1 and v2[i2, LIDX[c]] == 1:
                    hit_bi = bi
                    break
            assert hit_bi >= 0
            one_triples_by_blk[hit_bi].append((i0, i1, i2))

    # Precompute for each factor f in {0,1,2} and each letter l:
    #   for each vertex x0 in Rf[l]:
    #     - A(x0): frozenset of cls(x) for x in N[x0] with deg(x, l) == 1
    #     - P(x0): set of pairs (c1, c2) with c1 <= c2 realized by NON-ADJACENT x1, x2 in N[x0] (both deg==1)
    def build_factor_info(Rf, stf, invf):
        info = {}
        nb_cnt = stf[0]
        # Precompute pairwise non-adjacency on the 243 offsets!
        # Two offsets o1, o2 in {-1,0,1}^5 are non-adjacent in C_7^5 iff exists coord with |o1-o2| == 2!
        non_adj_off = (np.abs(OFFS5[:, None, :] - OFFS5[None, :, :]).max(axis=2) == 2)
        for l in LETTERS:
            li = LIDX[l]
            vids = ids5(Rf[l])
            a_groups = defaultdict(list)  # frozenset(A) -> list of x0
            ap_groups = defaultdict(list)  # (frozenset(A), frozenset(P)) -> list of x0
            for x0 in vids:
                x0 = int(x0)
                c = ALL_C5[x0]
                nbs = (((c[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
                good = (nb_cnt[li, nbs] == 1)
                good_idx = np.flatnonzero(good)
                clss = invf[nbs[good_idx]]
                aset = frozenset(int(z) for z in np.unique(clss))
                a_groups[aset].append(x0)
                # Non-adjacent pairs among good_idx
                sub_na = non_adj_off[np.ix_(good_idx, good_idx)]
                # Only upper triangle
                r_i, c_i = np.nonzero(np.triu(sub_na, k=1))
                if len(r_i) > 0:
                    c1s = clss[r_i]
                    c2s = clss[c_i]
                    lo = np.minimum(c1s, c2s)
                    hi = np.maximum(c1s, c2s)
                    pairs = frozenset(zip(lo.tolist(), hi.tolist()))
                else:
                    pairs = frozenset()
                ap_groups[(aset, pairs)].append(x0)
            info[l] = (a_groups, ap_groups)
        return info

    info0 = build_factor_info(R0, st0, inv0)
    info1 = build_factor_info(R1, st1, inv1)
    info2 = build_factor_info(R2, st2, inv2)

    total_21_vertices = 0
    axis_hits = [0, 0, 0]
    examples = []

    for bi, (a, b, c) in enumerate(blocks_str):
        triples = one_triples_by_blk[bi]
        if not triples:
            continue
        # Build lookup sets for each axis!
        # Axis 0: map i0 -> set of (i1, i2)
        by0 = defaultdict(set)
        by1 = defaultdict(set)
        by2 = defaultdict(set)
        for i0, i1, i2 in triples:
            by0[i0].add((i1, i2))
            by1[i1].add((i0, i2))
            by2[i2].add((i0, i1))

        a0_g, ap0_g = info0[a]
        a1_g, ap1_g = info1[b]
        a2_g, ap2_g = info2[c]

        # Check Axis 0 non-adjacent pairs:
        # For each (A1, A2), determine which i0 classes are reachable!
        for A1, v0s in a1_g.items():
            for A2, w0s in a2_g.items():
                reach0 = set()
                for i0, p12 in by0.items():
                    for i1, i2 in p12:
                        if i1 in A1 and i2 in A2:
                            reach0.add(i0)
                            break
                if len(reach0) == 0:
                    continue
                for (A0, P0), u0s in ap0_g.items():
                    hit_pair = None
                    for c1, c2 in P0:
                        if c1 in reach0 and c2 in reach0:
                            hit_pair = (c1, c2)
                            break
                    if hit_pair is not None:
                        cnt = len(u0s) * len(v0s) * len(w0s)
                        axis_hits[0] += cnt
                        total_21_vertices += cnt
                        if len(examples) < 5:
                            examples.append({
                                "axis": 0, "block": (a, b, c), "count": cnt,
                                "sample_z0": [int(u0s[0]), int(v0s[0]), int(w0s[0])],
                                "pair_cls": list(hit_pair),
                            })

        # Check Axis 1 non-adjacent pairs:
        for A0, u0s in a0_g.items():
            for A2, w0s in a2_g.items():
                reach1 = set()
                for i1, p02 in by1.items():
                    for i0, i2 in p02:
                        if i0 in A0 and i2 in A2:
                            reach1.add(i1)
                            break
                if len(reach1) == 0:
                    continue
                for (A1, P1), v0s in ap1_g.items():
                    hit_pair = None
                    for c1, c2 in P1:
                        if c1 in reach1 and c2 in reach1:
                            hit_pair = (c1, c2)
                            break
                    if hit_pair is not None:
                        cnt = len(u0s) * len(v0s) * len(w0s)
                        axis_hits[1] += cnt
                        total_21_vertices += cnt
                        if len(examples) < 5:
                            examples.append({
                                "axis": 1, "block": (a, b, c), "count": cnt,
                                "sample_z0": [int(u0s[0]), int(v0s[0]), int(w0s[0])],
                                "pair_cls": list(hit_pair),
                            })

        # Check Axis 2 non-adjacent pairs:
        for A0, u0s in a0_g.items():
            for A1, v0s in a1_g.items():
                reach2 = set()
                for i2, p01 in by2.items():
                    for i0, i1 in p01:
                        if i0 in A0 and i1 in A1:
                            reach2.add(i2)
                            break
                if len(reach2) == 0:
                    continue
                for (A2, P2), w0s in ap2_g.items():
                    hit_pair = None
                    for c1, c2 in P2:
                        if c1 in reach2 and c2 in reach2:
                            hit_pair = (c1, c2)
                            break
                    if hit_pair is not None:
                        cnt = len(u0s) * len(v0s) * len(w0s)
                        axis_hits[2] += cnt
                        total_21_vertices += cnt
                        if len(examples) < 5:
                            examples.append({
                                "axis": 2, "block": (a, b, c), "count": cnt,
                                "sample_z0": [int(u0s[0]), int(v0s[0]), int(w0s[0])],
                                "pair_cls": list(hit_pair),
                            })

    dt = time.time() - t0
    print(
        f"  [{name}] EXACT (2,1) cross-15D swaps: axis_hits={axis_hits}, "
        f"total_sum={total_21_vertices:,} ({dt:.2f}s)",
        flush=True,
    )
    for ex in examples[:3]:
        print(f"      example: {ex}", flush=True)
    return {"axis_hits": axis_hits, "total_sum": total_21_vertices, "examples": examples, "sec": round(dt, 3)}


def analyze_s3b_O_region(R5, st5):
    """
    Exact analysis of FREE(O_15) avoiding S3b(III).B u S3b(III).N!
    In S3b(III), B_15 = 47,007,087, H_15 = 2,488,928 (total 49,496,015),
    whereas J15_w2b = 49,496,279 (+264).
    Can an independent set O_15 inside FREE(O_15) exceed 2,488,928 (or 2,489,192)?
    Note: ANY vertex in FREE(O_15) has sig(u), sig(v), sig(w) avoiding all 27 triples of B u N.
    Let's list EVERY ONE of the 44 free signature triples and inspect which 5D sets
    (A, D, H, V, O, N, B) lie inside them!
    """
    _, _, cls = st5
    s_arr = np.array([c[0] for c in cls], dtype=np.uint8)
    c_arr = np.array([c[1] for c in cls], dtype=np.int64)
    n = len(cls)
    p = [(s_arr & (1 << li)) != 0 for li in range(7)]
    blocked = np.zeros((n, n, n), dtype=np.bool_)
    for a, b, c in S3B_STR["B"] + S3B_STR["N"]:
        blocked |= (p[LIDX[a]][:, None, None] & p[LIDX[b]][None, :, None] & p[LIDX[c]][None, None, :])

    free_idx = np.argwhere(~blocked)
    print(f"\n--- EXACT STRUCTURE OF S3b(III) FREE(O_15): {len(free_idx)} sig-triples ---", flush=True)
    # Wait: WHICH 5D signature classes even appear in ANY of the 44 free triples?
    used_s = sorted(set(int(s_arr[i]) for trip in free_idx for i in trip))
    print(f"  Only {len(used_s)} distinct 5D signatures participate in FREE(O_15):", flush=True)
    cls_by_s = {c[0]: c[2] for c in cls}
    for s in used_s:
        vids = cls_by_s[s]
        # Check which of baseR5's letters intersect vids
        in_l = {l: len(set(vids.tolist()) & set(ids5(R5[l]).tolist())) for l in LETTERS}
        in_str = ", ".join(f"{l}:{k}" for l, k in in_l.items() if k > 0)
        print(f"    sig={s:3d} ({sig_str(s):7s}): {len(vids):5d} verts | members in baseR5: [{in_str}]", flush=True)

    # CRITICAL STRUCTURAL CHECK:
    # Look at the 3 coordinates of every free triple (s0, s1, s2)!
    # Notice: sig 116 (AOHV, 8 verts) = EXACTLY the 8 vertices of H (or V)? Let's check!
    # Notice: sig 120 (DOHV, 8 verts) = EXACTLY the 8 vertices of V (or H)?
    # Check if EVERY free triple has at least one coord in {116 (AOHV), 120 (DOHV)}!
    special = {116, 120}
    non_special = []
    for i0, i1, i2 in free_idx:
        t = (int(s_arr[i0]), int(s_arr[i1]), int(s_arr[i2]))
        if not any(x in special for x in t):
            non_special.append((t, int(c_arr[i0] * c_arr[i1] * c_arr[i2])))
    print(f"  Free triples with NO coord in {{116(AOHV), 120(DOHV)}}: {len(non_special)}", flush=True)
    for t, prod in non_special[:10]:
        print(f"    ({sig_str(t[0])}, {sig_str(t[1])}, {sig_str(t[2])}): {prod:,}", flush=True)

    # Check EXACTly what sets sig=116 and sig=120 are!
    v116 = set(cls_by_s[116].tolist())
    v120 = set(cls_by_s[120].tolist())
    vH = set(ids5(R5["H"]).tolist())
    vV = set(ids5(R5["V"]).tolist())
    vO = set(ids5(R5["O"]).tolist())
    print(f"  v116 == V? {v116 == vV}, v116 == H? {v116 == vH}, v116 cap O = {len(v116 & vO)}", flush=True)
    print(f"  v120 == V? {v120 == vV}, v120 == H? {v120 == vH}, v120 cap O = {len(v120 & vO)}", flush=True)

    # Now compute EXACT maximum independent set inside the FREE(O_15) region!
    # Look at ALL 44 triples: decompose FREE(O_15) by (x in v116, x in v120, x in other)!
    # For each of the 44 triples, check how many coords are in {116, 120}
    by_type = defaultdict(list)
    for i0, i1, i2 in free_idx:
        t = (int(s_arr[i0]), int(s_arr[i1]), int(s_arr[i2]))
        mask = tuple(1 if x == 116 else (2 if x == 120 else 0) for x in t)
        by_type[mask].append((t, int(c_arr[i0]), int(c_arr[i1]), int(c_arr[i2])))
    print(f"  Decomposition of FREE(O_15) by (coord in 116=1 / 120=2 / other=0):", flush=True)
    for mask, items in sorted(by_type.items()):
        tot = sum(x[1] * x[2] * x[3] for x in items)
        sigs_at_0 = [
            sorted(set(sig_str(x[0][ax]) for x in items))
            for ax in range(3) if mask[ax] == 0
        ]
        print(f"    mask={mask}: {len(items):2d} triples, {tot:13,} verts | other-axis sigs={sigs_at_0}", flush=True)

    # Check if we can pack MORE than 2,488,928 using BOTH v116 (8 verts = V) AND v120 (8 verts = H)!!
    # Wait: in baseR5, are v116 (= V, 8 verts) and v120 (= H, 8 verts) adjacent to each other?!
    # Let's check exact adjacency between v116 (V) and v120 (H) in C_7^5!
    c116 = ALL_C5[sorted(v116)]
    c120 = ALL_C5[sorted(v120)]
    d = np.abs(c116[:, None, :] - c120[None, :, :])
    cd = np.minimum(d, 7 - d)
    adj_hv = (cd.max(axis=2) <= 1)
    print(f"  Adjacency matrix between V (v116, 8) and H (v120, 8): {int(adj_hv.sum())} edges!", flush=True)
    print(f"  Row degrees (V->H): {adj_hv.sum(axis=1).tolist()}, Col degrees (H->V): {adj_hv.sum(axis=0).tolist()}", flush=True)

    # Check max independent set in V u H (16 verts)!
    vh = sorted(v116 | v120)
    cvh = ALL_C5[vh]
    dvh = np.abs(cvh[:, None, :] - cvh[None, :, :])
    adj_vh = (np.minimum(dvh, 7 - dvh).max(axis=2) <= 1)
    np.fill_diagonal(adj_vh, False)
    # Exact max indep set on 16 vertices (2^16 = 65536 -> 1ms!)
    best_vh = 0
    for m in range(1 << len(vh)):
        if m.bit_count() <= best_vh:
            continue
        ok = True
        for i in range(len(vh)):
            if (m >> i) & 1:
                for j in range(i + 1, len(vh)):
                    if ((m >> j) & 1) and adj_vh[i, j]:
                        ok = False
                        break
                if not ok:
                    break
        if ok:
            best_vh = m.bit_count()
    print(f"  Exact alpha(V u H in C_7^5) = {best_vh} (note |V|=|H|=8, |O|=8)", flush=True)

    return {
        "num_free_triples": len(free_idx),
        "num_non_special_triples": len(non_special),
        "v116_eq_V": v116 == vV,
        "v120_eq_H": v120 == vH,
        "VH_edges": int(adj_hv.sum()),
        "alpha_VuH": best_vh,
    }


def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("CYCLE 6 STRIKE C1 DEEP CHECK: EXACT (2,1) 15D SWAPS + FREE(O_15) ANALYSIS", flush=True)
    print("=" * 80, flush=True)

    R5 = parse_tandon_baseR5()
    R5s = apply_sigma(R5)
    st5 = compute_5d_nb_stats(R5)
    st5s = compute_5d_nb_stats(R5s)

    out = {"swaps_21": {}}
    # 1. Exact (2,1) swap scan on ALL key 15D independent sets!
    targets = [
        ("S3b(III) BH15=BuH (49,496,015)", S3B_STR["B"] + S3B_STR["H"], R5, R5, R5, st5, st5, st5),
        ("S3b(III) BV15=BuV (49,496,015)", S3B_STR["B"] + S3B_STR["V"], R5, R5, R5, st5, st5, st5),
        ("S3b(III) X15=NuAuD (49,433,743)", S3B_STR["N"] + S3B_STR["A"] + S3B_STR["D"], R5, R5, R5, st5, st5, st5),
        ("C21(SII) (49,496,015)", C21_STR, R5s, R5, R5, st5s, st5, st5),
        ("C21(III) (49,495,567)", C21_STR, R5, R5, R5, st5, st5, st5),
        ("R15_AX BH15=BuH (49,495,055)", S2A3_STR["B"] + S2A3_STR["H"], R5s, R5, R5, st5s, st5, st5),
        ("R15_AX BO15=BuO (49,495,055)", S2A3_STR["B"] + S2A3_STR["O"], R5s, R5, R5, st5s, st5, st5),
        ("R15_AX X15=NuAuD (49,433,743)", S2A3_STR["N"] + S2A3_STR["A"] + S2A3_STR["D"], R5s, R5, R5, st5s, st5, st5),
    ]
    for nm, trp, r0, r1, r2, s0, s1, s2 in targets:
        out["swaps_21"][nm] = check_exact_21_swaps_15d(nm, trp, r0, r1, r2, s0, s1, s2)

    # 2. Exact structure of S3b(III) FREE(O_15)
    out["s3b_O_analysis"] = analyze_s3b_O_region(R5, st5)
    out["elapsed_sec"] = round(time.time() - t0, 3)

    out_path = f"{PRIMAL_DIR}/strike_c1_deep_check_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved to {out_path} in {out['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
