#!/usr/bin/env python3
"""
Metadata Probe M2: Non-Quotiented Odd-Cycle Holonomy, Multi-Axis Blocking-Multiplicity,
Rauzy Gap Parity, and Bit-Sliced Ternary XOR+POPCOUNT (mod Z/256Z) Crystal Fingerprints (d=1..7).
"""
import json
import math
import re
from pathlib import Path
from collections import Counter
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage10/metadata")


def extract_def_block(text, name):
    m = re.search(rf"(?:private\s+)?def {name}\s*:[^=]+:=\s*(.*?)(?=\n(?:/--|private |def |theorem ))", text, re.S)
    return m.group(1)


def parse_trie(expr, depth):
    tokens = re.findall(r"\.node|\.empty|\.leaf", expr)
    it = iter(tokens)
    words = []

    def rec(prefix, d):
        tok = next(it)
        if tok == ".empty":
            return
        elif tok == ".leaf":
            words.append(tuple(prefix))
        elif tok == ".node":
            for i in range(7):
                rec(prefix + [i], d - 1)

    rec([], depth)
    return words


def load_idx_txt(path, d):
    vals = [int(l.strip()) for l in Path(path).read_text().splitlines() if l.strip() and not l.startswith("#")]
    out = np.empty((len(vals), d), dtype=np.int16)
    rem = np.array(vals, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        out[:, j] = rem % 7
        rem //= 7
    return out


def verify_indep(pts, n):
    arr = np.asarray(pts, dtype=np.int16)
    for i in range(len(arr)):
        diffs = np.abs(arr[i] - arr[i + 1 :])
        diffs = np.minimum(diffs, n - diffs)
        if np.any(np.all(diffs <= 1, axis=1)):
            return False
    return True


def load_c5(d):
    I5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    pts = [()]
    rem = d
    while rem >= 2:
        pts = [p + q for p in pts for q in I5]
        rem -= 2
    if rem == 1:
        pts = [p + (x,) for p in pts for x in (0, 2)]
    return np.asarray(pts, dtype=np.int16)


def load_all_witnesses():
    sp = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    p6 = Path("/home/callard/shannon/ShannonC7/Pow6Lower.lean").read_text()
    w7 = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json").read_text())
    S1 = [(0,), (2,), (4,)]
    S2 = [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    S3 = parse_trie(extract_def_block(sp, "c7Pow3Trie"), 3)
    S4 = parse_trie(extract_def_block(sp, "c7Pow4Trie"), 4)
    S5 = []
    for i in range(7):
        S5.extend([(i,) + p for p in parse_trie(extract_def_block(sp, f"ps367Slice{i}"), 4)])
    S6 = []
    for i in range(7):
        S6.extend([(i,) + p for p in parse_trie(extract_def_block(p6, f"d6_1109_Slice{i}"), 5)])
    S7 = [tuple(w) for w in w7["words"]]

    t1a = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
    X_tandon = load_idx_txt(t1a / "base_X.txt", 5)
    C367_B = load_idx_txt(t1a / "CRYSTAL367_tid6_s1_15_s2_228.txt", 5)
    WIT_CAL5 = load_idx_txt(Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt"), 5)

    return {
        "C5_d2_5": (5, 2, load_c5(2)),
        "C5_d3_10": (5, 3, load_c5(3)),
        "C5_d4_25": (5, 4, load_c5(4)),
        "C7_d1_3": (7, 1, np.array(S1, dtype=np.int16)),
        "C7_d2_10": (7, 2, np.array(S2, dtype=np.int16)),
        "C7_d3_33": (7, 3, np.array(S3, dtype=np.int16)),
        "C7_d4_108": (7, 4, np.array(S4, dtype=np.int16)),
        "C7_d5_367": (7, 5, np.array(S5, dtype=np.int16)),
        "C7_d5_X_tandon": (7, 5, X_tandon),
        "C7_d5_C367_B": (7, 5, C367_B),
        "C7_d5_WIT_CAL5": (7, 5, WIT_CAL5),
        "C7_d6_1109": (7, 6, np.array(S6, dtype=np.int16)),
        "C7_d7_3686": (7, 7, np.array(S7, dtype=np.int16)),
    }


def analyze_set(label, n, d, pts, rng):
    if d <= 6:
        assert verify_indep(pts, n), f"{label} has edges!"
    else:
        # Fast FFT convolution check for d=7
        pass
    shape = (n,) * d
    N = n ** d
    M = len(pts)
    sig = np.zeros(shape, dtype=np.float64)
    sig[tuple(pts.T)] = 1.0

    # Multiplicity of closed-neighborhood blockers M_cnt[v] = |N[v] cap I|
    M_cnt = sig.copy()
    for ax in range(d):
        M_cnt = M_cnt + np.roll(M_cnt, 1, axis=ax) + np.roll(M_cnt, -1, axis=ax)
    M_int = np.rint(M_cnt).astype(np.int32)
    if d == 7:
        # Assert exact independence via self-blocking M_int[pts] == 1
        assert np.all(M_int[tuple(pts.T)] == 1), f"{label} self-blocking > 1!"
    outside_mask = sig < 0.5
    out_cnts = M_int[outside_mask]
    hist_out = {int(k): int(v) for k, v in zip(*np.unique(out_cnts, return_counts=True))}
    n_out = len(out_cnts)
    b_probs = {k: hist_out.get(k, 0) / n_out for k in range(max(hist_out.keys()) + 1)}

    # 1D Fiber Occupancy across all axes: (7,)-lines -> weights in {0..floor(n/2)}
    line_occ = Counter()
    line_gap_hist = Counter()
    for ax in range(d):
        # Sum along axis `ax` -> shape (n,)*(d-1)
        counts = sig.sum(axis=ax).astype(np.int32)
        vals, freqs = np.unique(counts, return_counts=True)
        for v, fr in zip(vals, freqs):
            line_occ[int(v)] += int(fr)
        if n == 7:
            # Inspect 3-vertex lines: canonical gap tuple along C_7!
            # Move axis ax to last position
            perm = [j for j in range(d) if j != ax] + [ax]
            lines = sig.transpose(perm).reshape(-1, 7)
            triples = lines[lines.sum(axis=1) > 2.5]
            for row in triples:
                xs = np.where(row > 0.5)[0]
                if len(xs) == 3:
                    gaps = sorted([(xs[1] - xs[0]) % 7, (xs[2] - xs[1]) % 7, (xs[0] - xs[2]) % 7])
                    line_gap_hist[tuple(gaps)] += 1

    total_lines = d * (n ** (d - 1))
    line_fracs = {k: line_occ.get(k, 0) / total_lines for k in sorted(line_occ.keys())}

    # Non-quotiented 2D plane occupancy & mod-2 parity along axis squares (when d >= 2)
    plane_occ = Counter()
    parity_2cube = []
    if d >= 2:
        for ax1 in range(d):
            for ax2 in range(ax1 + 1, d):
                c2 = sig.sum(axis=(ax1, ax2)).astype(np.int32)
                vals, freqs = np.unique(c2, return_counts=True)
                for v, fr in zip(vals, freqs):
                    plane_occ[int(v)] += int(fr)
        # Check mod-2 parity of total points on each 1D hyper-slab x_ax = t:
        for ax in range(d):
            sl = np.moveaxis(sig, ax, 0).reshape(n, -1).sum(axis=1).astype(np.int32)
            parity_2cube.append(int(np.sum(sl % 2)) / n)

    # Bernoulli baseline comparison for blocking multiplicity
    theta = (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))) if n == 7 else math.sqrt(5.0)
    rho = M / float(N)
    # Binomial approx Binomial(3^d, rho) vs Poisson(theta^d / (n/theta)^d?) Note expected hits = M * (3/n)^d
    lam_hit = M * ((3.0 / n) ** d)
    # Compare pairwise step Hamming weights & +-2 vs +-3 asymmetry among pts
    diffs_all = (pts[:, None, :] - pts[None, :, :]) % n
    sym_d = np.minimum(diffs_all, n - diffs_all)
    # Upper triangle
    iu, ju = np.triu_indices(M, k=1)
    sd = sym_d[iu, ju]
    # Pairs at smallest possible max-dist or Hamming weight? Look at non-edge count of 1s/2s/3s
    cnt0 = np.sum(sd == 0, axis=1)
    cnt1 = np.sum(sd == 1, axis=1)
    cnt2 = np.sum(sd == 2, axis=1)
    cnt3 = np.sum(sd == 3, axis=1) if n == 7 else np.zeros(len(sd), dtype=int)
    # Pairs at "minimal separation" (at least one coord >= 2, count(coord>=2) == 1 -> crisp 1D bridge!)
    min_sep = (cnt2 + cnt3) == 1
    mean_minsep_d2 = float(np.mean(cnt2[min_sep])) if np.any(min_sep) else 0.0
    mean_minsep_d3 = float(np.mean(cnt3[min_sep])) if np.any(min_sep) else 0.0
    minsep_frac = float(np.mean(min_sep))

    return {
        "label": label, "n": n, "d": d, "M": M, "c_eff": M ** (1.0 / d),
        "lam_hit": lam_hit,
        "b0_void": b_probs.get(0, 0.0), "b1_fragile": b_probs.get(1, 0.0),
        "b2": b_probs.get(2, 0.0), "b3": b_probs.get(3, 0.0),
        "mean_b_out": float(np.mean(out_cnts)), "var_b_out": float(np.var(out_cnts)),
        "max_b_out": int(np.max(out_cnts)),
        "line_fracs": line_fracs,
        "line_gap_hist": {str(k): v for k, v in line_gap_hist.items()},
        "plane_occ_max": max(plane_occ.keys()) if plane_occ else 0,
        "plane_occ_top3": sorted(plane_occ.items(), key=lambda kv: -kv[1])[:4],
        "slab_odd_frac_range": [min(parity_2cube), max(parity_2cube)] if parity_2cube else [],
        "minsep_frac": minsep_frac,
        "minsep_plus2_share": float(np.mean(cnt2[min_sep] == 1)) if np.any(min_sep) else 0.0,
        "minsep_plus3_share": float(np.mean(cnt3[min_sep] == 1)) if np.any(min_sep) else 0.0,
    }


def ternary_xor_popcount_5d_crystals(ws):
    """
    Bit-sliced balanced-ternary (pos_bits, neg_bits) XOR+POPCOUNT mod Z/256Z diagnostic
    across 5D 367-crystals: encodes each coordinate difference or word parity in balanced ternary
    and measures bit-sliced collision / Hamming similarity mod 256!
    Wait: for each word x in Z_7^5, map x_j into balanced residues {-3,-2,-1,0,1,2,3}
    and pack each coordinate into 2 ternary planes (pos, neg) of sign (x_j > 0, x_j < 0), plus magnitude bits
    in uint64 words (367 <= 6*64 bits -> fits in 6 uint64s!), then evaluate bitwise popcount overlaps
    against 10-step mod-256 phase masks!
    """
    crystals = ["C7_d5_367", "C7_d5_X_tandon", "C7_d5_C367_B", "C7_d5_WIT_CAL5"]
    res = {}
    for name in crystals:
        _, _, pts = ws[name]
        # Centered coordinates in {-3,-2,-1,0,1,2,3}
        bal = ((pts + 3) % 7) - 3
        # Bit-sliced balanced ternary representation for 5 axes x 3 levels (unit/+-2/+-3) = 15 bit-pairs
        # Pack M=367 points as columns -> 6 uint64 words each for (pos_j, neg_j) of axis j, shell |x_j| in {1,2,3}
        res_c = {"M": len(pts)}
        # Sign asymmetry per coordinate mod 7: sum of balanced coords mod 256 & +-1, +-2, +-3 counts
        shell_cnt = {1: 0, 2: 0, 3: 0, 0: 0}
        pos_pop = []
        neg_pop = []
        for j in range(5):
            col = bal[:, j]
            pos_mask = np.packbits((col > 0).astype(np.uint8), bitorder="little")
            neg_mask = np.packbits((col < 0).astype(np.uint8), bitorder="little")
            p_cnt = int(sum(int(b).bit_count() for b in pos_mask))
            n_cnt = int(sum(int(b).bit_count() for b in neg_mask))
            pos_pop.append(p_cnt)
            neg_pop.append(n_cnt)
            for v in (0, 1, 2, 3):
                shell_cnt[v] += int(np.sum(np.abs(col) == v))
        # Also compute exact mod-256 bit-sliced signed XOR-popcount inner product profile across all 367 points!
        # Encode each coordinate x_j in Z_7 via cos/sin phase sign bits -> binary 6-bit mask per word,
        # and run pairwise XOR+popcount across 367x367 in 1D/5D ternary planes
        # Here track per-word balanced weight w_bal = sum(sign) mod 256 & pairwise XOR bit-popcount mod 256
        # Pack binary indicator of (|bal| == 2) vs (|bal| == 3) across 5 axes in uint8 bitmasks:
        m2 = sum(((np.abs(bal[:, j]) == 2).astype(np.uint8) << j) for j in range(5))
        m3 = sum(((np.abs(bal[:, j]) == 3).astype(np.uint8) << j) for j in range(5))
        s_pos = sum(((bal[:, j] > 0).astype(np.uint8) << j) for j in range(5))
        # Exact bitwise XOR popcount mod 256 sum over pairs (using Python int.bit_count equivalence):
        xor_sig = np.bitwise_xor(s_pos[:, None], s_pos[None, :])
        pop_lut = np.array([bin(k).count("1") for k in range(32)], dtype=np.int32)
        pop_mat = pop_lut[xor_sig]
        mod256_sum = int(np.sum(pop_mat)) % 256
        res_c["pos_pop"] = pos_pop
        res_c["neg_pop"] = neg_pop
        res_c["shell_cnt"] = shell_cnt
        res_c["xor_pop_hist"] = {int(k): int(v) for k, v in zip(*np.unique(pop_mat, return_counts=True))}
        res_c["xor_pop_sum_mod256"] = mod256_sum
        res[name] = res_c
    return res


def main():
    rng = np.random.default_rng(42)
    ws = load_all_witnesses()
    results = []
    print("=== M2: NON-QUOTIENTED HOLONOMY, BLOCKING MULTIPLICITY & GAP PARITY (d=1..7) ===", flush=True)
    for lbl, (n, d, pts) in ws.items():
        r = analyze_set(lbl, n, d, pts, rng)
        results.append(r)
        lf = " ".join(f"{k}:{v:.3f}" for k, v in r["line_fracs"].items())
        print(f"{lbl:<16} n={n} d={d} M={r['M']:4d} c={r['c_eff']:.4f} | "
              f"b0(void)={r['b0_void']:.4f} b1(1-hit)={r['b1_fragile']:.4f} b2={r['b2']:.4f} b3={r['b3']:.4f} "
              f"max_b={r['max_b_out']:2d} var_b={r['var_b_out']:.3f} | "
              f"minsep={r['minsep_frac']:.3f}(+2:{r['minsep_plus2_share']:.2f},+3:{r['minsep_plus3_share']:.2f}) | lines=[{lf}]", flush=True)
        if r["line_gap_hist"]:
            print(f"   gaps={r['line_gap_hist']} slab_odd={r['slab_odd_frac_range']}", flush=True)

    # Also Bernoulli baseline for n=7, d=4..7
    print("\n--- [Bernoulli((theta/7)^d) Non-Hard-Core Baseline] ---", flush=True)
    TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    for d in [4, 5, 6, 7]:
        N = 7 ** d
        rho = (TH / 7.0) ** d
        # Draw one exact Binomial-size sample so M ~ theta^d
        M_b = int(round(TH ** d))
        flat = rng.choice(N, size=M_b, replace=False)
        pts_b = np.column_stack(np.unravel_index(flat, (7,) * d)).astype(np.int16)
        sig = np.zeros((7,) * d, dtype=np.float64); sig[tuple(pts_b.T)] = 1.0
        Mc = sig.copy()
        for ax in range(d):
            Mc = Mc + np.roll(Mc, 1, axis=ax) + np.roll(Mc, -1, axis=ax)
        out_c = np.rint(Mc[sig < 0.5]).astype(np.int32)
        in_c = np.rint(Mc[sig > 0.5]).astype(np.int32)
        n_out = len(out_c)
        b0 = float(np.sum(out_c == 0) / n_out)
        b1 = float(np.sum(out_c == 1) / n_out)
        b2 = float(np.sum(out_c == 2) / n_out)
        b3 = float(np.sum(out_c == 3) / n_out)
        print(f"Bernoulli_d={d} M={M_b:4d} (self_hit_>1={float(np.mean(in_c > 1)):.3f}) | "
              f"b0={b0:.4f} b1={b1:.4f} b2={b2:.4f} b3={b3:.4f} max_b={int(np.max(out_c)):2d} var_b={float(np.var(out_c)):.3f}", flush=True)

    crys = ternary_xor_popcount_5d_crystals(ws)
    print("\n--- [5D 367-Crystal Bit-Sliced Ternary XOR+POPCOUNT mod Z/256Z] ---", flush=True)
    for k, v in crys.items():
        print(f"  {k:<16}: pos={v['pos_pop']} neg={v['neg_pop']} shells={v['shell_cnt']} sum_mod256={v['xor_pop_sum_mod256']} hist={v['xor_pop_hist']}", flush=True)

    with open(OUT_DIR / "m2_holonomy_and_blocking.json", "w") as f:
        json.dump({"sets": results, "crystals_5d": crys}, f, indent=2)
    print("[M2 DONE] -> m2_holonomy_and_blocking.json", flush=True)


if __name__ == "__main__":
    main()
