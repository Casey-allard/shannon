#!/usr/bin/env python3
"""
Stage 16 Cycle 3 Independent Python 0-Edge Verifier, Fixed N[I] (B_d^T S) Box Auditor,
Spectral/Geometry Auditor (d=4,5,6,7,8), and S_6 / Cross-Set Port Pair Extractor.
"""
import itertools
import math
import struct
import time
from pathlib import Path
import numpy as np

WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
S12 = Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")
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
    for i0 in range(0, len(pts), 256):
        blk = pts[i0:i0 + 256]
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
    mag2 = (F.real ** 2 + F.imag ** 2).ravel()
    ks = np.indices((7,) * d, dtype=np.int8).reshape(d, -1).T
    n3 = ((ks == 3) | (ks == 4)).sum(axis=1)
    hw = (ks != 0).sum(axis=1)
    nz = hw > 0
    maxF_M = float(np.sqrt(mag2[nz].max()) / M) if M > 0 else 0.0
    ac1d2d = float(np.sqrt(mag2[(hw == 1) | (hw == 2)].max()) / M) if M > 0 else 0.0
    e_012 = float(mag2[nz & (n3 == 0)].sum())
    lov = (THETA ** d) * M - M * M
    eff_mult = ((7 ** d) * lov / e_012) ** (1.0 / d) if e_012 > 1e-12 and lov > 0 else 0.0

    # FIXED exact min/max (B_d^T S): S = B_d I (binary {0,1}^d box indicator), then B_d^T S = sum S(x-u)
    S_box = grid.astype(np.int32)
    for ax in range(d):
        S_box = S_box + np.roll(S_box, -1, axis=ax)
    BdT_S = S_box.copy()
    for ax in range(d):
        BdT_S = BdT_S + np.roll(BdT_S, +1, axis=ax)
    min_box, max_box = int(BdT_S.min()), int(BdT_S.max())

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

    pow5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    hf = 0.0
    if d >= 5 and h705_set and d <= 7:
        for comb in itertools.combinations(range(d), 5):
            p5 = pts[:, list(comb)] @ pow5
            hits = sum(1 for v in p5 if int(v) in h705_set)
            hf = max(hf, hits / max(1, M))

    return {
        "maxF_M": maxF_M, "ac1d2d": ac1d2d, "effMult": eff_mult,
        "slVar": (min(vars_ax), max(vars_ax)),
        "ov2": (ov2_mean, ov2_max), "box": (min_box, max_box), "h705": hf,
    }


def eval_pair_and_X(d, ids0, ids1, rng, trials=3):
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
    port_sc[nH ^ nV] = 1.75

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
    return best_score, best_meta, sorted(ids0), sorted(ids1), best_x


def search_S6_pairs(named_sets, rng):
    if len(named_sets) < 2:
        return []
    d = 6
    t0 = time.time()
    pow7 = np.array([7 ** k for k in range(d - 1, -1, -1)], dtype=np.int32)
    grids, ffts = {}, {}
    for nm, ids in named_sets:
        g = np.zeros((7,) * d, dtype=np.float64)
        pts = decode_ids(ids, d)
        g[tuple(pts.T)] = 1.0
        grids[nm] = g
        ffts[nm] = np.fft.fftn(g)

    flip_idx = [0, 6, 5, 4, 3, 2, 1]
    raw_cands = []
    for s_nm, _ in named_sets:
        F_s = ffts[s_nm]
        for p in itertools.permutations(range(d)):
            F_p = np.transpose(F_s, p)
            for fm in [0, 1, 3, 7, 15, 31, 63]:
                F_pf = F_p
                for ax in range(d):
                    if (fm >> ax) & 1:
                        F_pf = np.take(F_pf, flip_idx, axis=ax)
                F_pf_c = np.conj(F_pf)
                for t_nm, _ in named_sets:
                    xc = np.round(np.fft.ifftn(ffts[t_nm] * F_pf_c).real).astype(np.int32)
                    b = int(xc.max())
                    if b >= 700 and not (s_nm == t_nm and b == len(named_sets[0][1])):
                        delta = tuple(int(z) for z in np.unravel_index(np.argmax(xc), (7,) * d))
                        raw_cands.append((b, t_nm, s_nm, p, fm, delta))

    raw_cands.sort(key=lambda r: -r[0])
    seen = set()
    evaluated = []
    for b, t_nm, s_nm, p, fm, delta in raw_cands[:30]:
        ids0 = dict(named_sets)[t_nm]
        g1 = np.transpose(grids[s_nm], p)
        for ax in range(d):
            if (fm >> ax) & 1:
                g1 = np.take(g1, flip_idx, axis=ax)
        for ax in range(d):
            if delta[ax]:
                g1 = np.roll(g1, delta[ax], axis=ax)
        ids1 = sorted(int(v) for v in (np.argwhere(g1 > 0.5) @ pow7))
        key = (t_nm, tuple(ids1[:16]), len(ids1))
        if key in seen or ids0 == ids1:
            continue
        seen.add(key)
        sc, meta, i0, i1, x = eval_pair_and_X(d, ids0, ids1, rng, trials=3)
        evaluated.append((sc, meta, f"{s_nm}->{t_nm}", (p, fm), delta, i0, i1, x))
        if len(evaluated) >= 12:
            break
    evaluated.sort(key=lambda r: (-int(r[1][2] > 0 and r[1][3] > 0), -r[0]))
    print(f"\n=== Cycle 3 S_6 Cross-Set Pair Scan ({time.time()-t0:.2f}s, {len(raw_cands)} hits) ===", flush=True)
    for idx, (sc, meta, tag, spec, delta, i0, i1, x) in enumerate(evaluated[:6]):
        B, N, A, D_c, H, V = meta
        print(f"  #{idx}: {tag:22s} B={B} N={N} A={A} D={D_c} H={H} V={V} |X|={len(x)}", flush=True)
    return evaluated[:6]


def main():
    rng = np.random.default_rng(20261210)
    h705 = set(read_bin_pack(WDIR / "h705.bin")[0]) if (WDIR / "h705.bin").exists() else set()

    # 1. Calibrate FIXED B_d^T S box check against d4_108 (5..16) and d5_367 (5..32) + d6/d7
    for label, path, d in [
        ("bench_d4_108", S12 / "seed_d4_108.txt", 4),
        ("bench_d5_367", S12 / "seed_d5_367.txt", 5),
        ("bench_d6_1109", S12 / "seed_d6_1109.txt", 6),
        ("bench_d7_3686", S12 / "seed_d7_3686.txt", 7),
    ]:
        pts = np.array([list(map(int, l.split())) for l in open(path)], dtype=np.int32)
        au = full_audit(pts, d, h705)
        print(f"[{label:14s}] M={len(pts):4d} | maxF/M={au['maxF_M']:.4f} effMult={au['effMult']:.4f} ov2=({au['ov2'][0]:.1f},{au['ov2'][1]}) box(BdTS)={au['box']} h705={au['h705']:.3f}")

    sets6_S6 = []
    for d, fname in [
        (6, "c3_out_d6_best.bin"), (6, "c3_out_d6_iso.bin"),
        (7, "c3_out_d7_best.bin"), (7, "c3_out_d7_iso.bin"),
        (8, "c3_out_d8_best.bin"), (8, "c3_out_d8_iso.bin"),
    ]:
        fp = WDIR / fname
        if not fp.exists():
            print(f"\n[MISSING] {fname}")
            continue
        sets = read_bin_pack(fp)
        print(f"\n=== {fname} ({len(sets)} sets, d={d}) ===")
        bad = 0
        for idx, s in enumerate(sets):
            ok, msg = verify_indep_exact(s, d)
            if not ok:
                bad += 1
                print(f"  [FAIL] idx={idx}: {msg}")
                continue
            limit = 4 if d == 8 else 6
            if idx < limit:
                au = full_audit(decode_ids(s, d), d, h705)
                print(f"  #{idx:2d}: M={len(s):5d} | maxF/M={au['maxF_M']:.4f} ac1d2d={au['ac1d2d']:.4f} effMult={au['effMult']:.4f} | slVar=[{au['slVar'][0]:.1f},{au['slVar'][1]:.1f}] ov2=({au['ov2'][0]:.1f},{au['ov2'][1]}) box(BdTS)={au['box']} h705={au['h705']:.3f}")
        print(f"  All {len(sets)} sets verified 0-edge={bad == 0} (failures={bad})")
        if d == 6 and bad == 0 and sets and "best" in fname:
            for j in range(min(2, len(sets))):
                sets6_S6.append((f"{fname.replace('c3_out_','').replace('.bin','')}_{j}", sets[j]))

    if sets6_S6 and "--no-s6" not in __import__("sys").argv:
        pts6_b = np.array([list(map(int, l.split())) for l in open(S12 / "seed_d6_1109.txt")], dtype=np.int32)
        pow7_6 = np.array([7**k for k in range(5, -1, -1)], dtype=np.int32)
        sets6_S6.append(("d6_1109", sorted(int(v) for v in (pts6_b @ pow7_6))))
        top_pairs = search_S6_pairs(sets6_S6, rng)
        if top_pairs:
            save_d = {}
            for pi, (sc, meta, tag, spec, delta, i0, i1, x) in enumerate(top_pairs):
                save_d[f"c3_d6_pair_{pi}_meta"] = np.array([len(i0), *meta], dtype=np.int32)
                save_d[f"c3_d6_pair_{pi}_I0"] = np.array(i0, dtype=np.int32)
                save_d[f"c3_d6_pair_{pi}_I1"] = np.array(i1, dtype=np.int32)
                save_d[f"c3_d6_pair_{pi}_X"] = np.array(x, dtype=np.int32)
            np.savez_compressed(WDIR / "c3_aut_pairs.npz", **save_d)
            print(f"Saved {len(top_pairs)} pairs -> c3_aut_pairs.npz")


if __name__ == "__main__":
    main()
