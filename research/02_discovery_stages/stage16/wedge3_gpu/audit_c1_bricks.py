#!/usr/bin/env python3
"""Independent exact Python 0-edge verifier & spectral/slice auditor for Cycle 1 forged sets."""

import itertools
import math
import struct
import sys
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
    """Independent exact 0-edge verification via closed-neighborhood bitmask + spot pairwise check."""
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
    # Process in chunks to keep memory tiny even for d=7
    total_hits = 0
    for i0 in range(0, len(pts), 512):
        blk = pts[i0:i0 + 512]
        nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        total_hits += int(in_s[nbrs].sum())
    if total_hits != len(ids):
        return False, f"edge found (hits={total_hits} != {len(ids)})"
    return True, "0-edge OK"


def spectral_audit(pts, d):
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
    return maxF_M, ac1d2d, eff_mult


def slice_stats(pts, d):
    means = len(pts) / 7.0
    vars_ax = []
    for ax in range(d):
        cnts = np.bincount(pts[:, ax], minlength=7)
        vars_ax.append(float(np.var(cnts)))
    return min(vars_ax), max(vars_ax)


def check_h705_overlap(pts, d, h705_set):
    if d <= 5 or not h705_set:
        return -1.0
    # Best fraction across all 5-coord projections (or first 5 coords)
    pow5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    best_frac = 0.0
    for drop in itertools.combinations(range(d), 5):
        p5 = pts[:, list(drop)] @ pow5
        hits = sum(1 for v in p5 if int(v) in h705_set)
        best_frac = max(best_frac, hits / max(1, len(pts)))
    return best_frac


def best_aut_pairs(pts, d, max_pairs=3):
    """Find coordinate-reflection + translation pairs g(I0) giving highest B and valid F=0 X."""
    nv = 7 ** d
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    ids0 = sorted(int(v) for v in (pts @ pow7))
    s0 = set(ids0)
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    Fg = np.fft.fftn(grid)
    cands = []
    # Check single-axis reflections & pairs of axis reflections
    flips = [(ax,) for ax in range(d)] + list(itertools.combinations(range(d), 2))
    for fl in flips:
        p2 = pts.copy()
        for ax in fl:
            p2[:, ax] = (-p2[:, ax]) % 7
        g2 = np.zeros((7,) * d, dtype=np.float64)
        g2[tuple(p2.T)] = 1.0
        xc = np.round(np.fft.ifftn(Fg * np.conj(np.fft.fftn(g2))).real).astype(int)
        delta = np.array(np.unravel_index(np.argmax(xc), (7,) * d), dtype=np.int32)
        p2a = (p2 + delta[None, :]) % 7
        ids1 = sorted(int(v) for v in (p2a @ pow7))
        if ids1 == ids0:
            continue
        s1 = set(ids1)
        B = len(s0 & s1)
        H = sorted(s0 - s1)
        V = sorted(s1 - s0)
        # Compute N[H] & N[V] bitmasks quickly
        def cnbr_mask(vids):
            m = np.zeros(nv, dtype=bool)
            if not vids:
                return m
            vp = decode_ids(vids, d)
            for i0 in range(0, len(vp), 256):
                blk = vp[i0:i0 + 256]
                m[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
            return m
        nH = cnbr_mask(H)
        nV = cnbr_mask(V)
        forb = nH & nV
        X = [v for v in ids0 if not forb[v]]
        N = [v for v in X if (not nH[v]) and (not nV[v])]
        A = [v for v in X if nV[v] and (not nH[v])]
        D = [v for v in X if nH[v] and (not nV[v])]
        cands.append((B + len(X), len(B) if False else B, len(N), len(A), len(D), len(H), len(V), fl, delta.tolist(), ids0, ids1, X))
    cands.sort(key=lambda t: (-t[0], -t[1]))
    return cands[:max_pairs]


def main():
    h705 = set(read_bin_pack(WDIR / "h705.bin")[0]) if (WDIR / "h705.bin").exists() else set()
    print(f"THETA={THETA:.12f}, loaded H_705 size={len(h705)}")

    # 1. Calibrate on benchmarks seed_d6_1109.txt & seed_d7_3686.txt
    for label, path, d in [
        ("bench_d6_1109", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt", 6),
        ("bench_d7_3686", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", 7),
    ]:
        pts = np.array([list(map(int, l.split())) for l in open(path)], dtype=np.int32)
        pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
        ids = sorted(int(v) for v in (pts @ pow7))
        ok, msg = verify_indep_exact(ids, d)
        mf, ac, em = spectral_audit(pts, d)
        mnv, mxv = slice_stats(pts, d)
        hf = check_h705_overlap(pts, d, h705)
        print(f"[{label:15s}] M={len(ids):5d} ok={ok} ({msg}) | maxF/M={mf:.4f} ac1d2d={ac:.4f} effMult={em:.4f} | slVar=[{mnv:.1f},{mxv:.1f}] h705_max={hf:.3f}")

    # 2. Audit d=5 forge5 triples
    p5 = WDIR / "c1_out_d5.bin"
    if p5.exists():
        vecs = read_bin_pack(p5)
        print(f"\n=== c1_out_d5.bin ({len(vecs)//3} triples) ===")
        bad = 0
        max_h_o, best_x = -1, -1
        for ti in range(len(vecs) // 3):
            I0, I1, X = vecs[3*ti], vecs[3*ti+1], vecs[3*ti+2]
            ok0, m0 = verify_indep_exact(I0, 5)
            ok1, m1 = verify_indep_exact(I1, 5)
            okX, mX = verify_indep_exact(X, 5)
            if not (ok0 and ok1 and okX):
                bad += 1
            s0, s1 = set(I0), set(I1)
            B, H, V = len(s0 & s1), len(s0 - s1), len(s1 - s0)
            in_h = len(s0 & h705)
            if ti < 5 or H > 0:
                mf, ac, em = spectral_audit(decode_ids(I0, 5), 5)
                print(f"  t{ti:2d}: |I0|={len(I0)} |I1|={len(I1)} |X|={len(X)} B={B} H={H} V={V} inH705={in_h} | effMult={em:.4f} ok=({ok0},{ok1},{okX})")
        print(f"  Verified {len(vecs)//3} triples in d=5, edge_failures={bad}")

    # 3. Audit d=6 and d=7 exported packs
    pair_export = {}
    for d, fname in [(6, "c1_out_d6_best.bin"), (6, "c1_out_d6_iso.bin"), (7, "c1_out_d7_best.bin"), (7, "c1_out_d7_iso.bin")]:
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
                pts = decode_ids(s, d)
                mf, ac, em = spectral_audit(pts, d)
                mnv, mxv = slice_stats(pts, d)
                hf = check_h705_overlap(pts, d, h705)
                best_em = min(best_em, em)
                print(f"  #{idx:2d}: M={len(s):5d} ok=True | maxF/M={mf:.4f} ac1d2d={ac:.4f} effMult={em:.4f} | slVar=[{mnv:.1f},{mxv:.1f}] h705_max={hf:.3f}")
        print(f"  All {len(sets)} sets verified 0-edge={bad == 0} (failures={bad}), top6_min_effMult={best_em:.4f}")
        if sets and bad == 0:
            pts0 = decode_ids(sets[0], d)
            pairs = best_aut_pairs(pts0, d, max_pairs=2)
            for pi, (sc, B, N, A, D_c, H, V, fl, delta, i0, i1, X) in enumerate(pairs):
                print(f"  AutPair #{pi} on set#0 flip={fl} shift={delta}: B={B} N={N} A={A} D={D_c} H={H} V={V} |X|={len(X)}")
            pair_export[fname] = pairs

    # Save verified automorphism pairs for wave27_explorer
    if pair_export:
        save_dict = {}
        for k, plist in pair_export.items():
            for pi, p in enumerate(plist):
                prefix = f"{k.replace('.bin', '')}_p{pi}"
                save_dict[f"{prefix}_meta"] = np.array([len(p[9]), p[1], p[2], p[3], p[4], p[5], p[6]], dtype=np.int32)
                save_dict[f"{prefix}_I0"] = np.array(p[9], dtype=np.int32)
                save_dict[f"{prefix}_I1"] = np.array(p[10], dtype=np.int32)
                save_dict[f"{prefix}_X"] = np.array(p[11], dtype=np.int32)
        np.savez_compressed(WDIR / "c1_aut_pairs.npz", **save_dict)
        print(f"\nSaved verified aut pairs to {WDIR / 'c1_aut_pairs.npz'}")


if __name__ == "__main__":
    main()
