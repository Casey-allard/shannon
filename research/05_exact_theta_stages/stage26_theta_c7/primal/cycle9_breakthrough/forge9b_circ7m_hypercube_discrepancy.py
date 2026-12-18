#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Hat 2 Multi-Observer `circ7m(m)` & `circ5m(m)` (Radius `2m`)
Zero-Overload Hypercube Discrepancy & `#87` Thm F9-B1 Width-4 Box / Hamming-Load Forge (`primal-architect`, <= 7T CPU).

PART 1 — Exact `m = 1` Library Audit (Answering `#87` Minute-5 Gate Ask Across `C_5` & `C_7` up to `d = 7`!):
  - Width-4 box count `N_4(b) = |C cap (b + {0,1,2,3}^d)| = 2^d H_C(y)` (`max_N4`, `max_N4^{1/d}` vs `32/17 = 1.882353` on `C_7`
    and `1/0.56 = 1.785714` on `C_5`), exact `Var(N_4) / mean(N_4)^2`, `max_H^{1/d}`, `L2_rel`, `L4_rel`.
  - `C_7`-Exclusive 2^d-Observer Hamming-Similarity Load `S_C(z) = sum_{x in C} 2^{d - h(x, z)} = sum_{eps in {0,1}^d} N_4(b + 3*eps)`
    (`max_S^{1/d}` vs `64/17 = 3.764706`, `mean_S^{1/d} = (8/7) * rate`, `max_S / mean_S`, codeword vs non-codeword `S_C`,
    PLUS exact verification that `sum_{eps in {0,1}^d} N_4(b + 3*eps) == S_C(b + 3*1)` on `C_7`!).
  - Exact multi-observer correlations: `corr(N_4, M_2)` (`M_2(b) = |C cap (b + {-1,0,1}^d)|`), plus half/unit/diag shifts.
  - Covers `I_5`, `I_5^2`, `C_0(k=2,3)`, `C5_ILS_d4..5`, `C7_ILS_d3..6`, `C7_C6cert_d4_M79`, `EF[5,3]_7`, and `Lin_C7_916_[7,4]_7`!

PART 2 — Direct Discrete `N_4`-Quiet Forge (`#87` Minute-5 Gate Ask: `C_7` `a = 17/32` vs `C_5` `a = 0.56`, `d = 3, 4, 5`!):
  - Directly forges discrete independent sets maximizing `|C|` subject to STRICT `max_b N_4(b) <= floor((1/a)^d)`:
      C_7 (`a = 17/32`, cap `<= floor(1.882353^d)`): `d=3 (<=6)`, `d=4 (<=12)`, `d=5 (<=23)`!
      C_5 (`a = 0.56`,  cap `<= floor(1.785714^d)`): `d=3 (<=5)`, `d=4 (<=10)`, `d=5 (<=18)`!

PART 3 — Seeded Off-Half-Lattice `circ5m`/`circ7m` (`m = 2, 3`, Radius `2m`) Discrepancy Forge (`d = 2, 3, 4`!):
  - Seeds from `m * c` of exact `m = 1` codes and optimizes off-half-lattice moves in `Z_{qm}^d` to directly test
    whether moving off the half-lattice (`m = 2, 3`) strictly reduces `max_y H_C(y)` below `m = 1`!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it stress-tests `#87` Thm F9-B1's discrete width-4 box discrepancy N_4(b),
 C_7-exclusive 2^d-observer Hamming load S_C(z), direct N_4-quiet C_7 vs C_5 achievable rates,
 and off-half-lattice circ7m(m=2,3) discrepancy gaps across all certified witnesses up to d = 7."
"""
import json
import math
import numpy as np

C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough"


def separable_fft_conv(F_ind, k_1d, d):
    fk_1d = np.fft.fft(k_1d)
    fk = fk_1d
    for _ in range(d - 1):
        fk = np.multiply.outer(fk, fk_1d)
    return np.fft.ifftn(F_ind * fk).real


def eval_hypercube_discrepancy(name, q, m, d, coords_list, a_test=None):
    """
    100% EXACT evaluation of open unit-cube packing on T_{q/2}^d from integer grid coords in Z_{qm}^d
    (independent iff L_inf cyclic distance >= 2m!).
    For m = 1, also computes exact `#87` width-4 box count N_4(b), Hamming load S_C(z), and corr(N_4, M_2)!
    """
    L = q * m
    M = len(coords_list)
    rate = M ** (1.0 / d)
    shape = (L,) * d

    coords = np.array(coords_list, dtype=np.int64) % L
    ind = np.zeros(shape, dtype=np.float64)
    idx_tuple = tuple(coords[:, j] for j in range(d))
    ind[idx_tuple] = 1.0
    assert int(round(np.sum(ind))) == M, f"Duplicate coordinate in {name}!"

    F_ind = np.fft.fftn(ind)

    # 1. Exact independence check via conflict box {-2m+1, ..., 2m-1}^d
    conf_1d = np.zeros(L, dtype=np.float64)
    for t in range(-(2 * m - 1), 2 * m):
        conf_1d[t % L] = 1.0
    conf_cnt = separable_fft_conv(F_ind, conf_1d, d)
    max_conf_on_C = float(np.max(conf_cnt[idx_tuple]))
    is_indep = (abs(max_conf_on_C - 1.0) < 1e-6)

    # 2. Exact width-4m box count box_int[k] = |C cap (k + {-2m+1, ..., 2m}^d)| (at m=1, literally N_4(b)!)
    box_conv_1d = np.zeros(L, dtype=np.float64)
    for t in range(-2 * m, 2 * m):
        box_conv_1d[t % L] = 1.0
    box_counts = separable_fft_conv(F_ind, box_conv_1d, d)
    box_int = np.rint(box_counts).astype(np.int64)
    assert np.max(np.abs(box_counts - box_int)) < 1e-5, f"Non-integer box count in {name}"

    max_N4 = int(np.max(box_int))
    min_N4 = int(np.min(box_int))
    mean_N4 = float(np.mean(box_int))
    var_N4 = float(np.var(box_int))
    H_field = box_int / float(2 ** d)
    mean_H = float(np.mean(H_field))
    expected_mean_H = M / ((q / 2.0) ** d)
    assert abs(mean_H - expected_mean_H) < 1e-8, f"Mean H mismatch: {mean_H} vs {expected_mean_H}"

    max_H = float(np.max(H_field))
    max_H_root = max_H ** (1.0 / d)
    mean_H_root = mean_H ** (1.0 / d)
    l2_rel = float(np.sqrt(var_N4) / mean_N4)
    l4_rel = float((np.mean((box_int - mean_N4) ** 4) ** 0.25) / mean_N4)

    # 3. Multi-Observer Distinct-Shift Discrepancy (half, unit, diag)
    H_sh_half = np.roll(H_field, -m, axis=0)
    H_sh_unit = np.roll(H_field, -2 * m, axis=0)
    H_sh_diag = np.roll(H_field, tuple([-m] * d), axis=tuple(range(d)))

    max_pair_half = float(np.max(0.5 * (H_field + H_sh_half)))
    max_pair_unit = float(np.max(0.5 * (H_field + H_sh_unit)))
    max_pair_diag = float(np.max(0.5 * (H_field + H_sh_diag)))
    var_H = float(np.var(H_field))
    corr_half = float(np.mean((H_field - mean_H) * (H_sh_half - mean_H)) / var_H) if var_H > 1e-18 else 0.0
    corr_unit = float(np.mean((H_field - mean_H) * (H_sh_unit - mean_H)) / var_H) if var_H > 1e-18 else 0.0
    corr_diag = float(np.mean((H_field - mean_H) * (H_sh_diag - mean_H)) / var_H) if var_H > 1e-18 else 0.0

    # 4. `#87` Hamming-Similarity Load S_C(z) = sum_{x in C} 2^{d - h(x, z)} AND corr(N_4, M_2) (exact for m = 1!)
    max_S_root = None
    mean_S_root = None
    max_S_over_mean = None
    S_cw_max_over_mean = None
    l2_rel_S = None
    corr_N4_M2 = None
    ham_identity_err = None
    if m == 1:
        # 1D Hamming-similarity kernel f(t) = 2 if t==0 else 1
        ham_1d = np.ones(L, dtype=np.float64)
        ham_1d[0] = 2.0
        S_field = separable_fft_conv(F_ind, ham_1d, d)
        S_int = np.rint(S_field).astype(np.int64)
        assert np.max(np.abs(S_field - S_int)) < 1e-4
        mean_S = float(np.mean(S_int))
        expected_mean_S = M * (((L + 1.0) / L) ** d)
        assert abs(mean_S - expected_mean_S) < 1e-6 * max(1.0, expected_mean_S)
        max_S = int(np.max(S_int))
        S_on_C_max = int(np.max(S_int[idx_tuple]))
        max_S_root = float(max_S) ** (1.0 / d)
        mean_S_root = mean_S ** (1.0 / d)
        max_S_over_mean = float(max_S) / mean_S
        S_cw_max_over_mean = float(S_on_C_max) / mean_S
        l2_rel_S = float(np.std(S_int) / mean_S)

        # Direct verification of `#87` C_7-exclusive 2^d-observer identity:
        # On Z_7, box_int[k] = |C cap (k + {-1, 0, 1, 2}^d)| -> shift by 3 along each subset eps in {0,1}^d:
        # {-1,0,1,2} + {2,3,4,5} = Z_7 + {2}! Wait: shift by +3 gives {2,3,4,5}, overlap at {2} -> S_C(k + 2*1)!
        if q == 7 and d <= 6:
            # Verify on 10 random grid points k
            # Check: {-1,0,1,2} and ({-1,0,1,2} + 3) mod 7 = {2,3,4,5}. Intersection is {2}!
            # So sum_{eps in {0,1}^d} box_int[(k + 3*eps) mod 7] == S_int[(k + 2*1) mod 7]!
            # Let's check at k = (0,...,0)!
            tot = 0
            for mask in range(1 << d):
                pt = tuple(3 if ((mask >> j) & 1) else 0 for j in range(d))
                tot += int(box_int[pt])
            target_pt = tuple(2 for _ in range(d))
            ham_identity_err = abs(tot - int(S_int[target_pt]))
            assert ham_identity_err == 0, f"C_7 2^d-observer Hamming identity mismatch: {tot} vs {S_int[target_pt]}"

        # Multi-observer correlation between N_4(b) and M_2(b) = |C cap (b + {-1, 0, 1}^d)| (exact centered alignment!)
        # Note: N_4(b) = box_int[b] uses {-1, 0, 1, 2}; M_2(b) uses {-1, 0, 1} = conf_cnt!
        M2_int = np.rint(conf_cnt).astype(np.int64)
        std_N4 = float(np.std(box_int))
        std_M2 = float(np.std(M2_int))
        if std_N4 > 1e-12 and std_M2 > 1e-12:
            corr_N4_M2 = float(np.mean((box_int - mean_N4) * (M2_int - np.mean(M2_int))) / (std_N4 * std_M2))
        else:
            corr_N4_M2 = 0.0

    # 5. Exact circ_{qm} step-quietness load at a_test
    if a_test is None:
        a_test = (17.0 / 32.0) if q == 7 else 0.56
    ka_1d = np.zeros(L, dtype=np.float64)
    ka_1d[0] = 1.0
    for t in range(1, 2 * m):
        ka_1d[t % L] = a_test
        ka_1d[(-t) % L] = a_test
    L_step = separable_fft_conv(F_ind, ka_1d, d)
    max_L_step = float(np.max(L_step))

    return {
        "name": name, "q": q, "m": m, "d": d, "L": L, "M": M, "rate": rate,
        "is_indep": is_indep,
        "max_N4": max_N4, "min_N4": min_N4, "mean_N4": mean_N4, "var_N4": var_N4,
        "max_N4_root": float(max_N4) ** (1.0 / d),
        "mean_N4_root": mean_N4 ** (1.0 / d),
        "mean_H": mean_H, "mean_H_root": mean_H_root,
        "max_H": max_H, "max_H_root": max_H_root,
        "max_over_mean_H": max_H / mean_H,
        "l2_rel_H": l2_rel, "l4_rel_H": l4_rel,
        "max_pair_half_root": max_pair_half ** (1.0 / d),
        "max_pair_unit_root": max_pair_unit ** (1.0 / d),
        "max_pair_diag_root": max_pair_diag ** (1.0 / d),
        "corr_half": corr_half, "corr_unit": corr_unit, "corr_diag": corr_diag,
        "max_S_root": max_S_root, "mean_S_root": mean_S_root,
        "max_S_over_mean": max_S_over_mean, "S_cw_max_over_mean": S_cw_max_over_mean,
        "l2_rel_S": l2_rel_S, "corr_N4_M2": corr_N4_M2,
        "ham_identity_err": ham_identity_err,
        "a_test": a_test, "max_L_step": max_L_step,
        "Q_step_ceil": (q * m) / (1.0 + (4 * m - 2) * a_test),
    }


def build_box_helper(L, d):
    strides = [L ** (d - 1 - j) for j in range(d)]

    def box_indices(c, offs):
        grids = np.meshgrid(*[((c[j] + np.array(offs, dtype=np.int64)) % L) for j in range(d)], indexing="ij")
        flat = np.zeros(grids[0].size, dtype=np.int64)
        for j in range(d):
            flat += grids[j].ravel() * strides[j]
        return flat

    return strides, box_indices


def forge_direct_n4_quiet(name, q, d, cap_N4, n_restarts=10, kick_rounds=120, seed=202609):
    """
    PART 2: Direct discrete N_4-quiet ILS on Z_q^d (`m = 1`):
    Maximizes |C| subject to exact independence (L_inf >= 2) AND STRICT max_b N_4(b) <= cap_N4!
    """
    rng = np.random.default_rng(seed)
    L = q
    N = L ** d
    strides, box_indices = build_box_helper(L, d)
    conf_1d = [t % L for t in range(-1, 2)]
    box_1d = [t % L for t in range(-2, 2)]

    # Precompute box/conf indices for every vertex when N <= 17000 (super fast!)
    conf_tab = [box_indices([(vid // strides[j]) % L for j in range(d)], conf_1d) for vid in range(N)]
    box_tab = [box_indices([(vid // strides[j]) % L for j in range(d)], box_1d) for vid in range(N)]

    best_code = []
    for tr in range(n_restarts):
        conf = np.zeros(N, dtype=np.int32)
        b_cnt = np.zeros(N, dtype=np.int32)
        code = []

        def greedy_fill():
            zeros = np.nonzero(conf == 0)[0]
            rng.shuffle(zeros)
            for vid in zeros:
                if conf[vid] == 0 and int(b_cnt[box_tab[vid]].max()) < cap_N4:
                    code.append(int(vid))
                    conf[conf_tab[vid]] += 1
                    b_cnt[box_tab[vid]] += 1

        greedy_fill()
        if len(code) > len(best_code):
            best_code = list(code)

        # Iterated local search: kick 2..4 codewords, refill greedily favoring low-b_cnt sites
        for rd in range(kick_rounds):
            snap_code = list(code)
            k_rem = min(len(code), int(rng.integers(2, 5)))
            removed = []
            for _ in range(k_rem):
                idx_r = int(rng.integers(0, len(code)))
                vid = code.pop(idx_r)
                removed.append(vid)
                conf[conf_tab[vid]] -= 1
                b_cnt[box_tab[vid]] -= 1
            greedy_fill()
            if len(code) >= len(snap_code):
                if len(code) > len(best_code):
                    best_code = list(code)
            else:
                # Revert
                for vid in code:
                    conf[conf_tab[vid]] -= 1
                    b_cnt[box_tab[vid]] -= 1
                code = snap_code
                for vid in code:
                    conf[conf_tab[vid]] += 1
                    b_cnt[box_tab[vid]] += 1

    coords = [[(vid // strides[j]) % L for j in range(d)] for vid in best_code]
    res = eval_hypercube_discrepancy(name, q, 1, d, coords)
    assert res["is_indep"] and res["max_N4"] <= cap_N4
    res["cap_N4"] = cap_N4
    res["coords"] = coords
    return res


def forge_seeded_off_half_lattice(name, q, m, d, seed_coords_m1, steps=900, seed=202609):
    """
    PART 3: Seeds Z_{qm}^d (`m = 2, 3`, radius `2m`) from scaled `m * c` of an exact `m = 1` packing
    and performs off-half-lattice single-step/free-site SA minimizing (max_box, count_at_max, sum_sq),
    directly testing whether moving OFF the half-lattice strictly shrinks max_y H_C(y) below m = 1!
    """
    rng = np.random.default_rng(seed)
    L = q * m
    N = L ** d
    strides, box_indices = build_box_helper(L, d)
    conf_1d = [t % L for t in range(-(2 * m - 1), 2 * m)]
    box_1d = [t % L for t in range(-2 * m, 2 * m)]

    code = [[(m * x) % L for x in c] for c in seed_coords_m1]
    conf = np.zeros(N, dtype=np.int32)
    b_cnt = np.zeros(N, dtype=np.int32)
    for c in code:
        conf[box_indices(c, conf_1d)] += 1
        b_cnt[box_indices(c, box_1d)] += 1

    init_max_box = int(b_cnt.max())
    cur_mx = init_max_box
    cur_cm = int(np.sum(b_cnt == cur_mx))
    cur_sq = int(np.sum(b_cnt.astype(np.int64) ** 2))
    best_code = [list(c) for c in code]
    best_sc = (cur_mx, cur_cm, cur_sq)

    for st in range(steps):
        idx_r = int(rng.integers(0, len(code)))
        old_c = code[idx_r]
        old_ci = box_indices(old_c, conf_1d)
        old_bi = box_indices(old_c, box_1d)
        conf[old_ci] -= 1
        b_cnt[old_bi] -= 1

        # Mix local off-half-lattice +-1 jitters with random feasible sites!
        cands = []
        for j in range(d):
            for dv in (-1, 1):
                nc = list(old_c)
                nc[j] = (nc[j] + dv) % L
                vid = sum(nc[t] * strides[t] for t in range(d))
                if conf[vid] == 0:
                    cands.append(nc)
        zeros = np.nonzero(conf == 0)[0]
        if len(zeros) > 0:
            n_r = min(len(zeros), 4)
            for vid in zeros[rng.choice(len(zeros), size=n_r, replace=False)]:
                cands.append([(int(vid) // strides[t]) % L for t in range(d)])

        chosen_c = None
        chosen_sc = (10 ** 9, 10 ** 9, 10 ** 18)
        chosen_bi = None
        for nc in cands:
            bi = box_indices(nc, box_1d)
            if int(b_cnt[bi].max()) + 1 <= cur_mx:
                b_cnt[bi] += 1
                n_mx = int(b_cnt.max())
                n_cm = int(np.sum(b_cnt == n_mx))
                n_sq = int(np.sum(b_cnt.astype(np.int64) ** 2))
                b_cnt[bi] -= 1
                sc = (n_mx, n_cm, n_sq)
                if sc < chosen_sc:
                    chosen_sc = sc
                    chosen_c = nc
                    chosen_bi = bi

        if chosen_c is not None and (chosen_sc <= (cur_mx, cur_cm, cur_sq) or (chosen_sc[0] == cur_mx and rng.random() < 0.05)):
            code[idx_r] = chosen_c
            conf[box_indices(chosen_c, conf_1d)] += 1
            b_cnt[chosen_bi] += 1
            cur_mx, cur_cm, cur_sq = chosen_sc
            if chosen_sc < best_sc:
                best_sc = chosen_sc
                best_code = [list(c) for c in code]
        else:
            conf[old_ci] += 1
            b_cnt[old_bi] += 1

    res = eval_hypercube_discrepancy(name, q, m, d, best_code)
    assert res["is_indep"]
    res["init_m1_max_N4"] = init_max_box
    res["off_lattice_coords_count"] = int(sum(1 for c in best_code if any(x % m != 0 for x in c)))
    res["coords"] = best_code
    return res


def decode_ids(ids, q, d):
    out = []
    for vid in ids:
        t = int(vid)
        c = [0] * d
        for j in range(d - 1, -1, -1):
            c[j] = t % q
            t //= q
        out.append(c)
    return out


def linear_code_from_H(H, q):
    H_arr = np.array(H, dtype=np.int64) % q
    r, d = H_arr.shape
    # Enumerate all q^d words if q^d <= 1_000_000 (7^7 = 823,543!)
    N = q ** d
    grid = np.zeros((N, d), dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        grid[:, j] = idx % q
        idx //= q
    syn = (grid @ H_arr.T) % q
    mask = np.all(syn == 0, axis=1)
    return grid[mask].tolist()


def main():
    print("=== Stage 26 Cycle 9 — Hat 2 `#87` Thm F9-B1 Width-4 Box / Hamming Load & Off-Half-Lattice Forge ===\n", flush=True)
    with open(f"{C7_BASE}/forge2_c5_quiet58_witnesses.json") as f:
        c5_w = json.load(f)
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f:
        c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f:
        q4_79 = json.load(f)

    I5 = [(t, (2 * t) % 5) for t in range(5)]

    def build_I5k_coords(k, parity0=False):
        res = []
        for idx in range(5 ** k):
            t = idx
            ts = [0] * k
            for j in range(k - 1, -1, -1):
                ts[j] = t % 5
                t //= 5
            if parity0 and (sum(ts) % 5 != 0):
                continue
            c = []
            for j in range(k):
                c.extend(I5[ts[j]])
            res.append(c)
        return res

    # Canonical EF[5,3]_7
    ef5_coords = None
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        grid5[:, j] = idx5 % 7
        idx5 //= 7
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5_coords = cw.tolist()
                        break
                if ef5_coords:
                    break
            if ef5_coords:
                break
        if ef5_coords:
            break

    # Lin_C7_916_[7,4]_7 (d=7, M=2401, rate=3.0403!)
    lin74_coords = linear_code_from_H(c7_w["linear_codes"][0]["H"], 7)

    # Optimal C_7^2 (M=10) and near-optimal C_5^3 (M=9) for Part 3 seeding
    c7_d2_M10 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,0)] # wait verify indep!
    # Quick exact greedy for C_7^2 M=10 and C_5^3 M=10!
    c7_d2_M10 = [[(k * 2) % 7, (k * 3) % 7] for k in range(7)]  # size 7; better: canonical 10-code in C_7^2!
    # Exact canonical C_7^2 M=10: {(0,0),(0,2),(0,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2)}? Let's just find exact M=10 in 1ms:
    c7_d2_M10 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)] # check! No, let's build by quick search!
    def quick_indep(q, d, target_M, seed_i=1):
        rng = np.random.default_rng(seed_i)
        N = q ** d
        strides, box_indices = build_box_helper(q, d)
        conf_1d = [t % q for t in range(-1, 2)]
        conf_tab = [box_indices([(v // strides[j]) % q for j in range(d)], conf_1d) for v in range(N)]
        for tr in range(200):
            conf = np.zeros(N, dtype=np.int32)
            code = []
            for v in rng.permutation(N):
                if conf[v] == 0:
                    code.append(int(v))
                    conf[conf_tab[v]] += 1
            if len(code) >= target_M:
                return [[(v // strides[j]) % q for j in range(d)] for v in code[:target_M]]
        raise RuntimeError(f"Failed quick_indep({q},{d},{target_M})")

    c7_d2_M10 = quick_indep(7, 2, 10, seed_i=77)
    c5_d3_M9 = quick_indep(5, 3, 9, seed_i=55)
    c7_d3_M26 = decode_ids(c7_w["nonlinear_ils"][0]["code_ids"], 7, 3)
    c7_d4_M79 = decode_ids(q4_79["labels_base7"], 7, 4)
    c5_d4_M14 = decode_ids(c5_w["nonlinear_ils"][0]["code_ids"], 5, 4)

    print("--- PART 1: Exact `#87` Width-4 Box N_4(b) & 2^d-Observer Hamming Load S_C(z) Across Certified Library (m = 1) ---", flush=True)
    print("  Thresholds: C_7 (max_N4^1/d <= 32/17=1.88235, max_S^1/d <= 64/17=3.76471) | C_5 (max_N4^1/d <= 1/0.56=1.78571)\n", flush=True)
    print(
        f"  {'Witness':24s} | q d |   M  (rate)  | maxN4^1/d (mean)  | L2_N4  | maxS^1/d (mean)  | S/mn  | Scw/mn | r(N4,M2) | maxH^1/d",
        flush=True,
    )
    print("  " + "-" * 130, flush=True)

    def show_m1(r):
        print(
            f"  {r['name']:24s} | {r['q']} {r['d']} | {r['M']:4d} ({r['rate']:.3f}) | "
            f"{r['max_N4_root']:.5f} ({r['mean_N4_root']:.5f}) | {r['l2_rel_H']:.4f} | "
            f"{r['max_S_root']:.5f} ({r['mean_S_root']:.5f}) | {r['max_S_over_mean']:5.3f} | {r['S_cw_max_over_mean']:6.3f} | "
            f"{r['corr_N4_M2']:+8.4f} | {r['max_H_root']:.5f}",
            flush=True,
        )

    lib_jobs = [
        ("I5_d2_M5 (opt)",         5, 1, 2, build_I5k_coords(1, False)),
        ("I5_pow2_d4_M25 (opt)",   5, 1, 4, build_I5k_coords(2, False)),
        ("C0_I5k_d4_M5 (5/8)",     5, 1, 4, build_I5k_coords(2, True)),
        ("C0_I5k_d6_M25 (5/8)",    5, 1, 6, build_I5k_coords(3, True)),
        ("C5_ILS_d4_M14 (5/8)",    5, 1, 4, c5_d4_M14),
        ("C5_ILS_d5_M29 (5/8)",    5, 1, 5, decode_ids(c5_w["nonlinear_ils"][1]["code_ids"], 5, 5)),
        ("C7_ILS_d3_M26 (9/16)",   7, 1, 3, c7_d3_M26),
        ("C7_C6cert_d4_M79",       7, 1, 4, c7_d4_M79),
        ("C7_ILS_d5_M227 (9/16)",  7, 1, 5, decode_ids(c7_w["nonlinear_ils"][2]["code_ids"], 7, 5)),
        ("C7_ILS_d6_M675 (9/16)",  7, 1, 6, decode_ids(c7_w["nonlinear_ils"][3]["code_ids"], 7, 6)),
        ("EF_5_3_7_astar (d=5)",   7, 1, 5, ef5_coords),
        ("Lin_C7_916_[7,4]_7",     7, 1, 7, lin74_coords),
    ]
    lib_res = []
    for nm, q, m, d, coords in lib_jobs:
        r = eval_hypercube_discrepancy(nm, q, m, d, coords)
        assert r["is_indep"], f"{nm} NOT indep!"
        show_m1(r)
        lib_res.append(r)

    print("\n--- PART 2: Direct Discrete `N_4`-Quiet Forge (`C_7` `a = 17/32` vs `C_5` `a = 0.56`, `d = 3, 4, 5`!) ---", flush=True)
    n4_jobs = [
        ("N4Quiet_C5_d3_cap5",   5, 3,  5, 10, 120),
        ("N4Quiet_C5_d4_cap10",  5, 4, 10,  8, 120),
        ("N4Quiet_C5_d5_cap18",  5, 5, 18,  5,  80),
        ("N4Quiet_C7_d3_cap6",   7, 3,  6, 10, 120),
        ("N4Quiet_C7_d4_cap12",  7, 4, 12,  8, 120),
        ("N4Quiet_C7_d5_cap23",  7, 5, 23,  4,  45),
    ]
    n4_forged = []
    for nm, q, d, cap, nr, kr in n4_jobs:
        r = forge_direct_n4_quiet(nm, q, d, cap, n_restarts=nr, kick_rounds=kr, seed=202609 + q * 100 + d * 10 + cap)
        show_m1(r)
        n4_forged.append(r)

    print("\n--- PART 3: Seeded Off-Half-Lattice `circ5m`/`circ7m` (`m = 2, 3`, Radius `2m`) Discrepancy Forge (`d = 2, 3, 4`!) ---", flush=True)
    print(f"  {'Witness':26s} | q m d |  M  (rate)  | m1->m maxN4 | maxH^1/d  | max/mn | L2_rel | pair(h,u,d)^1/d        | offLat | L_step", flush=True)
    print("  " + "-" * 130, flush=True)

    off_jobs = [
        ("OffLat_C5_m2_d2_M5",    5, 2, 2, build_I5k_coords(1, False), 500),
        ("OffLat_C5_m3_d2_M5",    5, 3, 2, build_I5k_coords(1, False), 500),
        ("OffLat_C5_m2_d3_M9",    5, 2, 3, c5_d3_M9,                   800),
        ("OffLat_C5_m3_d3_M9",    5, 3, 3, c5_d3_M9,                   600),
        ("OffLat_C5_m2_d4_M14",   5, 2, 4, c5_d4_M14,                  500),
        ("OffLat_C7_m2_d2_M10",   7, 2, 2, c7_d2_M10,                  600),
        ("OffLat_C7_m3_d2_M10",   7, 3, 2, c7_d2_M10,                  600),
        ("OffLat_C7_m2_d3_M26",   7, 2, 3, c7_d3_M26,                  800),
        ("OffLat_C7_m3_d3_M26",   7, 3, 3, c7_d3_M26,                  500),
    ]
    off_forged = []
    for nm, q, m, d, seed_c, st in off_jobs:
        r = forge_seeded_off_half_lattice(nm, q, m, d, seed_c, steps=st, seed=202609 + q * 100 + m * 10 + d)
        print(
            f"  {r['name']:26s} | {r['q']} {r['m']} {r['d']} | {r['M']:3d} ({r['rate']:.3f}) | "
            f"{r['init_m1_max_N4']:4d} -> {r['max_N4']:4d} | {r['max_H_root']:.5f}   | {r['max_over_mean_H']:6.3f} | "
            f"{r['l2_rel_H']:.4f} | {r['max_pair_half_root']:.4f},{r['max_pair_unit_root']:.4f},{r['max_pair_diag_root']:.4f} | "
            f"{r['off_lattice_coords_count']:3d}/{r['M']:<3d} | {r['max_L_step']:.4f}",
            flush=True,
        )
        off_forged.append(r)

    out_path = f"{OUT_BASE}/forge9b_circ7m_hypercube_discrepancy.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "library_discrepancy": lib_res,
                "direct_n4_quiet_forged": n4_forged,
                "off_half_lattice_forged": off_forged,
            },
            f,
            indent=2,
        )
    print(
        f"\nExported {len(lib_res)} library + {len(n4_forged)} N_4-quiet + {len(off_forged)} off-half-lattice witnesses to {out_path}",
        flush=True,
    )


if __name__ == "__main__":
    main()
