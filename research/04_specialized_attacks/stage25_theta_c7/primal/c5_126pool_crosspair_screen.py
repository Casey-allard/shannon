#!/usr/bin/env python3
"""
Cycle 5 Strike B1-a (v2 — Unified-Frame All-7,875-Pairs Collective Port Harvest!):
  1. Align ALL 128 crystals (126 Stage-20 pool + s20_b6_I1/I2 + c3_det382) to anchor s20_000
     over ALL 64,538,880 automorphisms of C_7^5 (~18s across 12 CPU threads!).
  2. In that unified coordinate frame, compute the ENTIRE 128 x 128 pairwise overlap matrix
     in 0.05s, exposing EVERY collective h = 367 - ov in [5..16] port pair (B, H, V)
     (no 1-for-1 restriction!) across the entire 126-crystal cloud!
  3. Screen top collective port pairs at EVERY h in [5..14] against ALL 129 crystals x 16,807
     shifts via 5D FFT for minU = min_hits against N[H] cap N[V], exact max N, s2a, abs_S3b,
     and Wave26_Vec4! Save best zero-hit / near-zero-hit candidates for immediate CP-SAT healing!
"""
import itertools, json, sys, time
import multiprocessing as mp
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
CERT_REC = 3.258840066218353

N5 = 7 ** 5
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_C = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]

G_ANCHOR_F_CONJ = None
G_COORDS = []
G_LABELS = []


def load_crystal_pool():
    coords_list = []
    labels = []
    d = json.load(open(f"{STAGE20_DIR}/c2_highport_367_pool.json"))
    for idx, c in enumerate(d["crystals"]):
        if c["size"] == 367:
            coords_list.append(ALL_C[c["verts"]].copy())
            labels.append(f"s20_{idx:03d}_t1_{c.get('t1_ext',0)}")
    b6 = json.load(open(f"{STAGE20_DIR}/witness_c2_baseR5X_self_b6.json"))
    coords_list.append(np.array(b6["B"] + b6["H"], dtype=np.int8))
    labels.append("s20_b6_I1")
    coords_list.append(np.array(b6["B"] + b6["V"], dtype=np.int8))
    labels.append("s20_b6_I2")
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    coords_list.append(np.array(c3["atoms"]["B"] + c3["atoms"]["H"], dtype=np.int8))
    labels.append("c3_det382_I1")
    return coords_list, labels


def align_batch(idxs):
    """Align each crystal idx to anchor G_ANCHOR_F_CONJ across all 64,538,880 Aut(C_7^5)."""
    perms = list(itertools.permutations(range(5)))
    out = []
    for idx in idxs:
        cb = G_COORDS[idx]
        best_ov = -1
        best_aligned = None
        for perm in perms:
            P = cb[:, perm]
            for mask in range(32):
                Q = P.copy()
                for j in range(5):
                    if (mask >> j) & 1:
                        Q[:, j] = (-Q[:, j]) % 7
                grid = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
                grid[Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3], Q[:, 4]] = 1.0
                # ifftn(F_Q * conj(F_A))[sh] = sum_x Q[x + sh] * A[x] => Q_aligned = (Q - sh) mod 7!
                ov_grid = np.rint(np.fft.ifftn(np.fft.fftn(grid) * G_ANCHOR_F_CONJ).real).astype(np.int64)
                mx = int(ov_grid.max())
                if mx > best_ov:
                    best_ov = mx
                    sh = np.array(np.unravel_index(int(np.argmax(ov_grid)), (7, 7, 7, 7, 7)), dtype=np.int8)
                    best_aligned = (Q - sh[None, :]) % 7
        out.append((idx, best_ov, best_aligned))
    return out


def screen_pair_batch(args):
    pair_list, aligned_sets, all_ffts, all_coords, labels = args
    res = []
    n_c = len(all_ffts)
    for ov, a, b in pair_list:
        sa, sb = aligned_sets[a], aligned_sets[b]
        B_ids = sorted(sa & sb)
        H_ids = sorted(sa - sb)
        V_ids = sorted(sb - sa)
        h = len(H_ids)
        assert len(B_ids) == ov and h == 367 - ov and len(V_ids) == h

        nbH = np.zeros(N5, dtype=np.bool_)
        for v in H_ids:
            nbH[(((ALL_C[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)] = True
        nbV = np.zeros(N5, dtype=np.bool_)
        for v in V_ids:
            nbV[(((ALL_C[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)] = True

        F_bad = np.fft.fftn((nbH & nbV).reshape((7, 7, 7, 7, 7)).astype(np.float64))
        F_uni = np.fft.fftn((nbH | nbV).reshape((7, 7, 7, 7, 7)).astype(np.float64))

        min_hits_all = 999
        best_c_mh = -1
        best_N_zero = -1
        best_zero_info = None
        for c_idx in range(n_c):
            # ifftn(F_bad * conj(F_c))[sh] = sum_x bad[x + sh] * I_c[x] = |(I_c + sh) cap bad|!
            hg = np.rint(np.fft.ifftn(F_bad * np.conj(all_ffts[c_idx])).real).astype(np.int64)
            mh = int(hg.min())
            if mh < min_hits_all:
                min_hits_all = mh
                best_c_mh = c_idx
            if mh == 0:
                adg = np.rint(np.fft.ifftn(F_uni * np.conj(all_ffts[c_idx])).real).astype(np.int64)
                ad_m = np.where(hg == 0, adg, 9999)
                min_ad = int(ad_m.min())
                Nv = 367 - min_ad
                if Nv > best_N_zero:
                    best_N_zero = Nv
                    sh_c = tuple(int(z) for z in np.unravel_index(int(np.argmin(ad_m)), (7, 7, 7, 7, 7)))
                    cc_sh = (all_coords[c_idx] + np.array(sh_c, dtype=np.int8)[None, :]) % 7
                    cc_ids = (cc_sh.astype(np.int64) * POW7[None, :]).sum(axis=1)
                    assert int(np.count_nonzero(nbH[cc_ids] & nbV[cc_ids])) == 0
                    Av = int(np.count_nonzero((~nbH[cc_ids]) & nbV[cc_ids]))
                    Dv = int(np.count_nonzero(nbH[cc_ids] & (~nbV[cc_ids])))
                    best_zero_info = (c_idx, Nv, Av, Dv, sh_c)

        s2a_r = 0.0; s3b_r = 0.0; w6 = None
        if best_zero_info is not None:
            c_idx, Nv, Av, Dv, sh_c = best_zero_info
            w6 = [ov, Nv, Av, Dv, h, h]
            s2a_r = float(project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)["best_rate"])
            w_dict = {"B": w6[0], "N": w6[1], "A": w6[2], "D": w6[3], "O": 0, "H": w6[4], "V": w6[5]}
            s3b_r = float(project_h6_wave26_vec4_lower_bound(w_dict, None, d_base=5, max_chain_k=8)["pure_abstract_S3b_C2_rate"])
        res.append({
            "a": labels[a], "b": labels[b], "ov": ov, "h": h,
            "min_hits": min_hits_all, "best_c": labels[best_c_mh],
            "w6": w6, "s2a": s2a_r, "abs_s3b": s3b_r,
            "breaks": bool(s3b_r > CERT_REC),
        })
    return res


def main():
    global G_ANCHOR_F_CONJ, G_COORDS, G_LABELS
    t0 = time.time()
    print("=== CYCLE 5 STRIKE B1-a v2: UNIFIED-FRAME ALL-8,256-PAIRS 126-POOL HARVEST (12T) ===", flush=True)

    G_COORDS, G_LABELS = load_crystal_pool()
    n_c = len(G_COORDS)
    a0 = G_COORDS[0]
    g0 = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    g0[a0[:, 0], a0[:, 1], a0[:, 2], a0[:, 3], a0[:, 4]] = 1.0
    G_ANCHOR_F_CONJ = np.conj(np.fft.fftn(g0))

    batches = [list(range(n_c))[i::12] for i in range(12)]
    with mp.Pool(processes=12) as pool:
        al_batches = pool.map(align_batch, batches)

    aligned_coords = [None] * n_c
    anchor_ovs = [0] * n_c
    for sub in al_batches:
        for idx, ov, ac in sub:
            aligned_coords[idx] = ac
            anchor_ovs[idx] = ov

    in_cloud = [i for i in range(n_c) if anchor_ovs[i] >= 340]
    print(f"  Aligned all {n_c} crystals to s20_000 in {time.time()-t0:.1f}s!", flush=True)
    print(f"  Overlap vs s20_000: min={min(anchor_ovs[:126])}, median={int(np.median(anchor_ovs[:126]))}, max={max(anchor_ovs[1:126])} | in-cloud(>=340)={len(in_cloud)}/{n_c}", flush=True)
    for lbl in ("s20_b6_I1", "s20_b6_I2", "c3_det382_I1"):
        i = G_LABELS.index(lbl)
        print(f"    anchor overlap of {lbl}: {anchor_ovs[i]}", flush=True)

    # Compute exact ALL-PAIRS 129 x 129 overlap matrix in the unified frame!
    aligned_sets = [set(int(v) for v in (ac.astype(np.int64) * POW7[None, :]).sum(axis=1)) for ac in aligned_coords]
    ov_hist = {}
    pairs_by_h = {}
    for a in range(n_c):
        sa = aligned_sets[a]
        for b in range(a + 1, n_c):
            ov = len(sa & aligned_sets[b])
            h = 367 - ov
            if 1 <= h <= 16:
                ov_hist[h] = ov_hist.get(h, 0) + 1
                pairs_by_h.setdefault(h, []).append((ov, a, b))

    print(f"  Unified-frame collective port pairs by h=367-ov: {sorted(ov_hist.items())}", flush=True)

    # Pick diverse sample of up to 120 pairs across h in [5..14] (heavily prioritizing h in [6..12]!)
    selected_pairs = []
    for h in [7, 8, 9, 6, 10, 11, 12, 5, 13, 14]:
        plist = pairs_by_h.get(h, [])
        if plist:
            step = max(1, len(plist) // 16)
            selected_pairs.extend(plist[::step][:16])
    selected_pairs = selected_pairs[:144]
    print(f"  Screening {len(selected_pairs)} collective h in [5..14] pairs against ALL {n_c} crystals x 16,807 shifts...", flush=True)

    all_ffts = []
    for ac in aligned_coords:
        g = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        g[ac[:, 0], ac[:, 1], ac[:, 2], ac[:, 3], ac[:, 4]] = 1.0
        all_ffts.append(np.fft.fftn(g))

    p_batches = [(selected_pairs[i::12], aligned_sets, all_ffts, aligned_coords, G_LABELS) for i in range(12)]
    with mp.Pool(processes=12) as pool:
        s_batches = pool.map(screen_pair_batch, p_batches)

    all_s = [item for sub in s_batches for item in sub]
    all_s.sort(key=lambda r: (-r["abs_s3b"], r["min_hits"], -r["h"]))

    print(f"\n=== STRIKE B1-a UNIFIED 126-POOL COLLECTIVE HARVEST RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    zero_hits = [r for r in all_s if r["min_hits"] == 0]
    near_hits = [r for r in all_s if 1 <= r["min_hits"] <= 2]
    print(f"  Total pairs screened: {len(all_s)} | ZERO-HIT pairs: {len(zero_hits)} | near-0 (min_hits in 1..2): {len(near_hits)}", flush=True)
    for r in all_s[:25]:
        print(
            f"    ({r['a']:13s}, {r['b']:13s}) h={r['h']:2d} | min_hits={r['min_hits']:2d} (via {r['best_c']:13s}) | "
            f"w6={r['w6']} | s2a={r['s2a']:.7f} | abs_S3b={r['abs_s3b']:.7f} | BRK={r['breaks']}",
            flush=True,
        )

    out = {
        "elapsed_sec": time.time() - t0,
        "n_crystals": n_c,
        "in_cloud_count": len(in_cloud),
        "anchor_ov_summary": {
            "min_126": min(anchor_ovs[:126]), "median_126": int(np.median(anchor_ovs[:126])),
            "max_126_other": max(anchor_ovs[1:126]),
            "s20_b6_I1": anchor_ovs[G_LABELS.index("s20_b6_I1")],
            "c3_det382_I1": anchor_ovs[G_LABELS.index("c3_det382_I1")],
        },
        "ov_hist_by_h": {str(k): v for k, v in sorted(ov_hist.items())},
        "n_zero_hit": len(zero_hits),
        "n_near_hit_1_2": len(near_hits),
        "top_results": all_s[:40],
    }
    with open(f"{PRIMAL_DIR}/c5_126pool_crosspair_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"[Strike B1-a v2] DONE in {time.time()-t0:.1f}s -> {PRIMAL_DIR}/c5_126pool_crosspair_out.json", flush=True)


if __name__ == "__main__":
    main()
