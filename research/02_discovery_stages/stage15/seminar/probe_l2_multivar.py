#!/usr/bin/env python3
"""Fast (<5s) test of multivariate quadratic/cubic nonlinear phase codes:
(A) Zero-edge nonlinear (u, A u + Q(u)) on (m=3,r=3), (m=4,r=4), (m=5,r=5) + Kerdock coset packing!
(B) Gate LB-1 idx 26 (d=13, m=8, r=5) exact E(s) spectrum & 2-var polynomial Q(u0, u4) repair!
"""

import json
import time
import numpy as np


def canon_deltas(m):
    t = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    t = t[np.any(t != 0, axis=1)]
    fnz = np.argmax(t != 0, axis=1)
    return t[t[np.arange(len(t)), fnz] == 1]


def ev_1d_zero(y, wd, v, s):
    tot = 0
    for t in range(7):
        ds = (s[(t + wd) % 7] - s[t])[:, None] * v[None, :]
        yy = (y + ds) % 7
        tot += int(np.sum(np.all((yy <= 1) | (yy == 6), axis=1)))
    return tot


def main():
    t0 = time.time()
    rng = np.random.default_rng(123)

    # Part A: Fast 7-slice check of zero-edge nonlinear (u, A u + s(w.u)*v) on (m=3,r=3), (m=4,r=4), (m=5,r=5)
    print("--- Part A: Zero-edge NONLINEAR rank-1 (u, A u + s(w.u)*v) existence ---")
    t_arr = np.arange(7, dtype=np.int64)
    s_quad = (t_arr ** 2) % 7
    s_cub = (t_arr ** 3) % 7
    for m, r, n_trials in [(3, 3, 20), (4, 4, 20), (5, 5, 10)]:
        deltas = canon_deltas(m)
        good_As = []
        for _ in range(1000):
            A = rng.integers(0, 7, size=(m, r))
            y = (deltas @ A) % 7
            if np.sum(np.all((y <= 1) | (y == 6), axis=1)) == 0:
                good_As.append((A, y))
                if len(good_As) >= n_trials:
                    break
        zq, zc = 0, 0
        nl_examples = []
        for A, y in good_As:
            for _ in range(100):
                w = rng.integers(0, 7, size=m)
                if np.all(w == 0): continue
                v = rng.integers(0, 7, size=r)
                if np.all(v == 0): continue
                wd = (deltas @ w) % 7
                if ev_1d_zero(y, wd, v, s_quad) == 0:
                    zq += 1
                    if len(nl_examples) < 2:
                        nl_examples.append((A, w, v, s_quad))
                if ev_1d_zero(y, wd, v, s_cub) == 0:
                    zc += 1
                    if len(nl_examples) < 2:
                        nl_examples.append((A, w, v, s_cub))
        print(f"  [m={m}, r={r}] found {len(good_As)} bad=0 A's -> zero-edge NL: quad={zq}/{len(good_As)*100}, cubic={zc}/{len(good_As)*100}")

    # Test Kerdock-sheared coset packing on (m=4, r=4) [d=8, 2401 pts/coset, need 6 cosets = 14,406]!
    # Also test (m=5, r=5) [d=10, 16807 pts/coset, need 9 cosets = 151,263]!
    print("\n--- Part A2: Kerdock-sheared nonlinear coset packing on d=8 (m=4, r=4, need 6) ---")
    deltas4 = canon_deltas(4)
    u4 = np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * 4), indexing="ij")).reshape(4, -1).T
    # Collect ALL zero-edge nonlinear perturbations (w, v, s_nl) for one good A_4x4!
    A44 = None
    for _ in range(500):
        A = rng.integers(0, 7, size=(4, 4))
        y = (deltas4 @ A) % 7
        if np.sum(np.all((y <= 1) | (y == 6), axis=1)) == 0:
            A44, y44 = A, y
            break
    # Also find ALL good pairs (w, v, s) for A44
    nl_mods = [(np.zeros(4, dtype=np.int64), np.zeros(4, dtype=np.int64), np.zeros(7, dtype=np.int64))]
    for _ in range(400):
        w = rng.integers(0, 7, size=4)
        if np.all(w == 0): continue
        v = rng.integers(0, 7, size=4)
        if np.all(v == 0): continue
        wd = (deltas4 @ w) % 7
        for s_cand in [s_quad, s_cub]:
            if ev_1d_zero(y44, wd, v, s_cand) == 0:
                nl_mods.append((w, v, s_cand))
    print(f"  Found {len(nl_mods)-1} zero-edge NL perturbations on A44!")
    # Build candidate cosets (shift + NL perturbation) and test pairwise compatibility!
    # Wait: test pairwise compatibility between (0, 0) and random (w, v, s_nl) + shift sh in F_7^4!
    b4 = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 4), indexing="ij")).reshape(4, -1).T
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)
    f0 = (u4 @ A44) % 7
    compat_count = 0
    best_k_nl = 1
    cands_pts = [f0]
    for w, v, s_cand in nl_mods[1:40]:
        f_nl = (f0 + np.outer(s_cand[(u4 @ w) % 7], v)) % 7
        # Test random shifts sh in F_7^4 for 0 collisions against f0!
        # Wait: fast check: for each d in b4 (81 shifts), check if (f_nl[u+d] - f0[u] + sh) hits {0,1,6}^4!
        # Even faster: take unique diff_set = {f0[u] - f_nl[u+d] + e} -> wait: sh CANNOT be in diff_set!
        # Actually just compute forbidden shifts sh in F_7^4 for (f0, f_nl)!
        forb_mask = np.zeros(2401, dtype=bool)
        for d in b4:
            u_plus_d = ((u4 + d[None, :]) % 7) @ pows4
            base_diff = (f0 - f_nl[u_plus_d]) % 7  # 2401 x 4
            # Wait: for each e in b4 (81), sh = base_diff + e
            all_sh = (base_diff[:, None, :] + b4[None, :, :]) % 7
            idx_sh = (all_sh.reshape(-1, 4)) @ pows4
            forb_mask[idx_sh] = True
            if np.all(forb_mask):
                break
        n_free = int(np.sum(~forb_mask))
        if n_free > 0:
            compat_count += 1
    print(f"  Zero-edge NL perturbed cosets compatible with rigid f0 (across ALL 2401 shifts): {compat_count}/{min(39, len(nl_mods)-1)}")

    # Part B: Gate LB-1 idx 26 exact shift spectrum & 2-var poly Q(u0, u4)
    print("\n--- Part B: Gate LB-1 idx 26 (d=13, m=8, r=5) exact E(s) & 2-var Q(u0,u4) ---")
    with open("/home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/gate_lb1_summary.json") as f:
        lb1 = json.load(f)
    A13 = np.array(lb1["best_by_seed_group"]["random"]["A"], dtype=np.int64) % 7
    d8 = canon_deltas(8)
    y13 = (d8 @ A13) % 7
    d8_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T
    e5_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T
    y_full = (d8_full @ A13) % 7
    base7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    diffs13 = (e5_full[:, None, :] - y_full[None, :, :]) % 7
    E_s_13 = np.bincount((diffs13 @ base7_5).ravel(), minlength=16807)
    print(f"  Gate LB-1 idx 26: E(0)={E_s_13[0]}, min_{{s!=0}} |E(s)|={np.min(E_s_13[1:])}, zero_cosets={np.sum(E_s_13[1:]==0)}")

    best_2v_e = 10**12
    d_0, d_4 = d8[:, 0], d8[:, 4]
    aa = np.arange(7)[:, None]
    bb = np.arange(7)[None, :]
    for trial in range(150):
        v = rng.integers(0, 7, size=5)
        v2 = rng.integers(0, 7, size=5)
        c_q = rng.integers(0, 7, size=6)
        s_tab = ((c_q[0]*aa*bb + c_q[1]*aa**2 + c_q[2]*bb**2 + c_q[3]*aa**3)[:, :, None] * v[None, None, :] +
                 (c_q[4]*bb**3 + c_q[5]*aa**2*bb)[:, :, None] * v2[None, None, :]) % 7
        tot = 0
        for t0_i in range(7):
            for t4_i in range(7):
                ds = s_tab[(t0_i + d_0) % 7, (t4_i + d_4) % 7] - s_tab[t0_i, t4_i]
                yy = (y13 + ds) % 7
                tot += int(np.sum(np.all((yy <= 1) | (yy == 6), axis=1)))
        if tot < best_2v_e:
            best_2v_e = tot
    print(f"  Gate LB-1 idx 26 + 2-var poly Q(u0,u4): best tot_across_49 = {best_2v_e} (vs linear bad=1 => 49)")
    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
