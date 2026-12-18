#!/usr/bin/env python3
"""
Cycle 2 Independent Python 0-Edge Verifier, Spectral/Geometry/Box Auditor,
and Full S_6 Aut(C_7^6) / Cross-Set Port Pair Extractor.
"""
import itertools
import math
import struct
import time
from pathlib import Path
import numpy as np

WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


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


def decode_ids(ids, d):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for k in range(d - 1, -1, -1):
        pts[:, k] = arr % 7
        arr //= 7
    return pts


def verify_indep_exact(ids, d):
    nv = 7 ** d
    if len(ids) != len(set(ids)):
        return False, "duplicate vertex"
    if not ids:
        return True, "empty"
    if min(ids) < 0 or max(ids) >= nv:
        return False, "out of range"
    pts = decode_ids(ids, d)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    in_s = np.zeros(nv, dtype=bool)
    in_s[ids] = True
    total_hits = 0
    for i0 in range(0, len(pts), 512):
        blk = pts[i0:i0 + 512]
        nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        total_hits += int(in_s[nbrs].sum())
    if total_hits != len(ids):
        return False, f"edge found (hits={total_hits} != {len(ids)})"
    return True, "0-edge OK"


def full_audit(pts, d, h705_set):
    M = len(pts)
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    F = np.fft.fftn(grid)
    mag2 = np.abs(F) ** 2
    ks = np.indices((7,) * d).reshape(d, -1).T
    n3 = np.isin(ks, (3, 4)).sum(axis=1)
    hw = (ks != 0).sum(axis=1)
    mag2_flat = mag2.ravel()
    nz = hw > 0
    maxF_M = float(np.sqrt(mag2_flat[nz].max()) / M) if M > 0 else 0.0
    ac1d2d = float(np.sqrt(mag2_flat[(hw == 1) | (hw == 2)].max()) / M) if M > 0 else 0.0
    e_012 = float(mag2_flat[nz & (n3 == 0)].sum())
    lov = (THETA ** d) * M - M * M
    eff_mult = ((7 ** d) * lov / e_012) ** (1.0 / d) if e_012 > 1e-12 and lov > 0 else 0.0

    # Exact min/max (B_d^T S) via d sliding additions
    box = grid.astype(np.int32)
    for ax in range(d):
        box = box + np.roll(box, -1, axis=ax)
    min_box, max_box = int(box.min()), int(box.max())

    # Exact slice variances + distance-2 slice overlap ov2_pts
    vars_ax = []
    ov2_vals = []
    pow_rest = np.array([7 ** (d - 2 - k) for k in range(d - 1)], dtype=np.int32)
    for ax in range(d):
        cnts = np.bincount(pts[:, ax], minlength=7)
        vars_ax.append(float(np.var(cnts)))
        other = [k for k in range(d) if k != ax]
        slices = []
        for t in range(7):
            sub = pts[pts[:, ax] == t][:, other]
            slices.append(set(map(int, (sub @ pow_rest).tolist())))
        for t in range(7):
            ov2_vals.append(len(slices[t] & slices[(t + 2) % 7]))
    ov2_mean = float(np.mean(ov2_vals))
    ov2_max = int(max(ov2_vals))

    # H705 max overlap across 5-coord projections
    pow5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    hf = 0.0
    if d >= 5 and h705_set:
        for comb in itertools.combinations(range(d), 5):
            p5 = pts[:, list(comb)] @ pow5
            hits = sum(1 for v in p5 if int(v) in h705_set)
            hf = max(hf, hits / max(1, M))

    return {
        "maxF_M": maxF_M, "ac1d2d": ac1d2d, "effMult": eff_mult,
        "slVar": (min(vars_ax), max(vars_ax)),
        "ov2": (ov2_mean, ov2_max), "box": (min_box, max_box), "h705": hf,
    }


def eval_pair_and_X(d, ids0, ids1, rng, trials=6):
    nv = 7 ** d
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    s0, s1 = set(ids0), set(ids1)
    B = len(s0 & s1)
    H = sorted(s0 - s1)
    V = sorted(s1 - s0)

    def cnbr_mask(vids):
        m = np.zeros(nv, dtype=bool)
        if not vids:
            return m
        vp = decode_ids(vids, d)
        for i0 in range(0, len(vp), 256):
            blk = vp[i0:i0 + 256]
            m[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
        return m

    nH, nV = cnbr_mask(H), cnbr_mask(V)
    forb = nH & nV
    port_sc = np.ones(nv, dtype=np.float64)
    port_sc[nH ^ nV] = 1.75  # prioritize A and D ports!

    best_x, best_meta = None, None
    best_score = -1e18
    for _ in range(trials):
        blocked = forb.copy()
        rem = np.flatnonzero(~blocked)
        order = rem[np.argsort(-(port_sc[rem] + rng.normal(0.0, 0.08, size=len(rem))))]
        x = []
        for u in order:
            u_int = int(u)
            if not blocked[u_int]:
                x.append(u_int)
                c = decode_ids([u_int], d)[0]
                blocked[((c[None, :] + offs) % 7) @ pow7] = True
        x.sort()
        A = sum(1 for v in x if nV[v] and not nH[v])
        D_c = sum(1 for v in x if nH[v] and not nV[v])
        N = len(x) - A - D_c
        sc = B + N + 1.8 * (A + D_c) + 0.5 * min(A, D_c)
        if sc > best_score:
            best_score = sc
            best_x = x
            best_meta = (B, N, A, D_c, len(H), len(V))
    return best_score, best_meta, ids0, ids1, best_x


def search_S6_and_cross_pairs(sets6_tagged, rng):
    """Search S_6 perms x core flips (+ random full flips) via exact Fourier-space symmetry in <15s."""
    t0 = time.time()
    d = 6
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    perms = list(itertools.permutations(range(d)))
    core_flips = [0, 63] + [1 << i for i in range(6)]  # 0-flip, all-flip, 6 single-flips
    flip_idx = np.array([0, 6, 5, 4, 3, 2, 1], dtype=np.int32)

    grids = {}
    FFTs = {}
    ids_map = {}
    for tag, ids in sets6_tagged:
        pts = decode_ids(ids, d)
        g = np.zeros((7,) * d, dtype=np.float64)
        g[tuple(pts.T)] = 1.0
        grids[tag] = (pts, g)
        FFTs[tag] = np.fft.fftn(g)
        ids_map[tag] = sorted(ids)

    # Self-verify Fourier transpose+flip identity against real-space transform once
    p_chk = (2, 0, 5, 1, 4, 3)
    pts0, g0 = grids[sets6_tagged[0][0]]
    p2_chk = pts0[:, list(p_chk)].copy()
    p2_chk[:, 1] = (-p2_chk[:, 1]) % 7
    p2_chk[:, 4] = (-p2_chk[:, 4]) % 7
    g_real = np.zeros((7,) * d, dtype=np.float64); g_real[tuple(p2_chk.T)] = 1.0
    F_f = np.transpose(FFTs[sets6_tagged[0][0]], p_chk)[:, flip_idx, :, :, :, :][:, :, :, :, flip_idx, :]
    assert np.allclose(F_f, np.fft.fftn(g_real)), "Fourier symmetry identity failed!"

    raw_cands = []
    # Scan top 2 sets against top 3 target sets (core_flips for all 720 perms on #0->#0,#0->d6_1109 + sampled for rest)
    src_tags = [t for t, _ in sets6_tagged[:2]]
    tgt_tags = [t for t, _ in sets6_tagged[:3]] + ([sets6_tagged[-1][0]] if sets6_tagged[-1][0] not in [t for t, _ in sets6_tagged[:3]] else [])

    for st in src_tags:
        spts, _ = grids[st]
        F_src = FFTs[st]
        cand_specs = [(p, fm) for p in perms for fm in (core_flips[:2] if st == src_tags[0] else [0, 63])]
        # Plus 600 random (perm, 64-flip) pairs
        for _ in range(600):
            cand_specs.append((perms[int(rng.integers(0, len(perms)))], int(rng.integers(0, 64))))
        for i0 in range(0, len(cand_specs), 64):
            blk_specs = cand_specs[i0:i0 + 64]
            Fb = np.empty((len(blk_specs),) + (7,) * d, dtype=np.complex128)
            for bi, (p, fm) in enumerate(blk_specs):
                Fp = np.transpose(F_src, p)
                sl = [flip_idx if ((fm >> ax) & 1) else slice(None) for ax in range(d)]
                Fb[bi] = Fp[tuple(sl)]
            for tt in tgt_tags:
                xc = np.round(np.fft.ifftn(FFTs[tt][None, ...] * np.conj(Fb), axes=(1, 2, 3, 4, 5, 6)).real).astype(np.int32)
                M_tgt = len(ids_map[tt])
                for bi in range(len(blk_specs)):
                    xci = xc[bi]
                    mask = (xci >= 350) & (xci <= M_tgt - 15)
                    if np.any(mask):
                        mx = int(xci[mask].max())
                        pos = np.argwhere(xci == mx)[0]
                        raw_cands.append((mx, st, tt, blk_specs[bi], pos.tolist()))

    raw_cands.sort(key=lambda x: -x[0])
    seen = set()
    evaluated = []
    for mx, st, tt, (p, fm), delta in raw_cands:
        p2 = grids[st][0][:, list(p)].copy()
        for ax in range(d):
            if (fm >> ax) & 1:
                p2[:, ax] = (-p2[:, ax]) % 7
        p2a = (p2 + np.asarray(delta, dtype=np.int32)[None, :]) % 7
        ids0 = sorted(int(v) for v in (p2a @ pow7))
        ids1 = ids_map[tt]
        key = (tuple(ids0[:20]), len(ids0), tt, mx)
        if key in seen or ids0 == ids1:
            continue
        seen.add(key)
        sc, meta, i0, i1, x = eval_pair_and_X(d, ids0, ids1, rng, trials=3)
        evaluated.append((sc, meta, f"{st}->{tt}", (p, fm), delta, i0, i1, x))
        if len(evaluated) >= 18:
            break

    evaluated.sort(key=lambda r: (-int(r[1][2] > 0 and r[1][3] > 0), -r[0]))
    print(f"\n=== Full S_6 + Cross-Set d=6 Pair Scan ({time.time()-t0:.2f}s, {len(raw_cands)} hits) ===", flush=True)
    for idx, (sc, meta, tag, spec, delta, i0, i1, x) in enumerate(evaluated[:8]):
        B, N, A, D_c, H, V = meta
        print(f"  #{idx}: {tag:22s} perm={spec[0]} fl={spec[1]:2d} | B={B} N={N} A={A} D={D_c} H={H} V={V} |X|={len(x)}", flush=True)
    return evaluated[:6]


def main():
    rng = np.random.default_rng(20261208)
    h705 = set(read_bin_pack(WDIR / "h705.bin")[0]) if (WDIR / "h705.bin").exists() else set()

    # 1. Calibrate box/ov2 on benchmarks
    for label, path, d in [
        ("bench_d6_1109", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt", 6),
        ("bench_d7_3686", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", 7),
    ]:
        pts = np.array([list(map(int, l.split())) for l in open(path)], dtype=np.int32)
        pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
        ids = sorted(int(v) for v in (pts @ pow7))
        au = full_audit(pts, d, h705)
        print(f"[{label:14s}] M={len(ids):4d} | maxF/M={au['maxF_M']:.4f} effMult={au['effMult']:.4f} ov2=({au['ov2'][0]:.1f},{au['ov2'][1]}) box={au['box']} h705={au['h705']:.3f}")

    # 2. Audit c2_out_d5.bin
    p5 = WDIR / "c2_out_d5.bin"
    if p5.exists():
        vecs = read_bin_pack(p5)
        print(f"\n=== c2_out_d5.bin ({len(vecs)//3} triples) ===")
        bad = 0
        for ti in range(len(vecs) // 3):
            I0, I1, X = vecs[3*ti], vecs[3*ti+1], vecs[3*ti+2]
            ok0, _ = verify_indep_exact(I0, 5)
            ok1, _ = verify_indep_exact(I1, 5)
            okX, _ = verify_indep_exact(X, 5)
            if not (ok0 and ok1 and okX):
                bad += 1
            s0, s1 = set(I0), set(I1)
            H, V = sorted(s0 - s1), sorted(s1 - s0)
            # Quick F/A/D/N check
            nv5 = 7 ** 5
            offs5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int32)
            pow5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
            nH = np.zeros(nv5, dtype=bool); nV = np.zeros(nv5, dtype=bool)
            if H: nH[((decode_ids(H, 5)[:, None, :] + offs5[None, :, :]) % 7) @ pow5] = True
            if V: nV[((decode_ids(V, 5)[:, None, :] + offs5[None, :, :]) % 7) @ pow5] = True
            F_c = sum(1 for v in X if nH[v] and nV[v])
            A_c = sum(1 for v in X if nV[v] and not nH[v])
            D_c = sum(1 for v in X if nH[v] and not nV[v])
            N_c = len(X) - F_c - A_c - D_c
            if F_c != 0:
                bad += 1
            if ti < 8:
                au = full_audit(decode_ids(I0, 5), 5, h705)
                print(f"  t{ti:2d}: B={len(s0&s1)} N={N_c} A={A_c} D={D_c} H={len(H)} V={len(V)} F={F_c} inH705={len(s0&h705)} | effMult={au['effMult']:.4f} box={au['box']} ov2={au['ov2']}")
        print(f"  Verified {len(vecs)//3} d=5 triples, failures={bad}")

    # 3. Audit d=6 and d=7 exported packs
    sets6_for_S6 = []
    for d, fname in [(6, "c2_out_d6_best.bin"), (6, "c2_out_d6_iso.bin"), (7, "c2_out_d7_best.bin"), (7, "c2_out_d7_iso.bin")]:
        fp = WDIR / fname
        if not fp.exists():
            print(f"\n[MISSING] {fname}")
            continue
        sets = read_bin_pack(fp)
        print(f"\n=== {fname} ({len(sets)} sets, d={d}) ===")
        bad = 0
        best_em = 999.0
        for idx, s in enumerate(sets):
            ok, msg = verify_indep_exact(s, d)
            if not ok:
                bad += 1
                print(f"  [FAIL] idx={idx}: {msg}")
                continue
            if idx < 6:
                au = full_audit(decode_ids(s, d), d, h705)
                best_em = min(best_em, au["effMult"])
                print(f"  #{idx:2d}: M={len(s):4d} | maxF/M={au['maxF_M']:.4f} ac1d2d={au['ac1d2d']:.4f} effMult={au['effMult']:.4f} | slVar=[{au['slVar'][0]:.1f},{au['slVar'][1]:.1f}] ov2=({au['ov2'][0]:.1f},{au['ov2'][1]}) box={au['box']} h705={au['h705']:.3f}")
        print(f"  All {len(sets)} sets verified 0-edge={bad == 0} (failures={bad}), top6_min_effMult={best_em:.4f}")
        if d == 6 and bad == 0 and sets:
            for j in range(min(2, len(sets))):
                sets6_for_S6.append((f"{fname.replace('c2_out_','').replace('.bin','')}_{j}", sets[j]))

    # Add d6_1109 benchmark to S_6 / cross-set scan
    pts6_b = np.array([list(map(int, l.split())) for l in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")], dtype=np.int32)
    pow7_6 = np.array([7**k for k in range(5, -1, -1)], dtype=np.int32)
    sets6_for_S6.append(("d6_1109", sorted(int(v) for v in (pts6_b @ pow7_6))))

    top_pairs = search_S6_and_cross_pairs(sets6_for_S6, rng)
    if top_pairs:
        save_d = {}
        for pi, (sc, meta, tag, spec, delta, i0, i1, x) in enumerate(top_pairs):
            save_d[f"d6_pair_{pi}_meta"] = np.array([len(i0), *meta], dtype=np.int32)
            save_d[f"d6_pair_{pi}_I0"] = np.array(i0, dtype=np.int32)
            save_d[f"d6_pair_{pi}_I1"] = np.array(i1, dtype=np.int32)
            save_d[f"d6_pair_{pi}_X"] = np.array(x, dtype=np.int32)
        np.savez_compressed(WDIR / "c2_aut_pairs.npz", **save_d)
        print(f"Saved {len(top_pairs)} verified S_6/cross d=6 pairs -> c2_aut_pairs.npz")


if __name__ == "__main__":
    main()
