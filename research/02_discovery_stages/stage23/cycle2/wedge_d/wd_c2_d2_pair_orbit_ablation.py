r"""Stage 23 Cycle 2 - Wedge D Quick Calibration (3s):
Pair-State B_2-Orbit Ablation on Las_2(C_7^2) to identify the highest-leverage
curated pair-state subsets S_sub for Las_2(C_7^4)!"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las2_c73_fft import build_midpoint_las2_vid

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7_2 = (7.0 * C_PI7 / (1.0 + C_PI7)) ** 2


def solve_d2_subset(d2, keep_sigs, tag):
    N = 49
    n_st = d2["n_st"]
    n_vars = d2["n_vars"]
    VID = d2["VID"]
    h_vid2 = d2["h_vid2"]
    canon_c = d2["canon_c_indices"]
    neg_c = d2["neg_c_idx"]
    k_reps = d2["k_reps"]
    verts = list(itertools.product(range(7), repeat=2))

    def is_adj(u, v):
        return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))
    h_list, seen_h = [], set()
    for h in verts:
        if h == (0, 0) or h in seen_h:
            continue
        if not is_adj((0, 0), tuple((2 * x) % 7 for x in h)):
            seen_h.add(h); seen_h.add(tuple((-x) % 7 for x in h)); h_list.append(h)

    st_sig = [(0, 0)] + [tuple(sorted(min(x, 7 - x) for x in h)) for h in h_list]
    keep_idx = [i for i, s in enumerate(st_sig) if s in keep_sigs]
    m_sub = len(keep_idx)

    # Build full Fourier blocks restricted to keep_idx + all 10 1-pt Fourier scalars
    VID_sub = np.where(VID[np.ix_(keep_idx, keep_idx, canon_c)] >= 0,
                       VID[np.ix_(keep_idx, keep_idx, canon_c)], n_vars).astype(np.int32)
    sqN = math.sqrt(float(N))
    s2 = math.sqrt(2.0)

    A_cols, s_dims = [], []
    triv_z00_idx = 0
    for bi, (k, _, _, _) in enumerate(k_reps):
        is_zero = (k == (0, 0))
        dm = m_sub + 1 if is_zero else m_sub
        s_dims.append(dm)
        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0] + k[1]*verts[ci][1]) % 7) / 7.0)
            for ci in canon_c
        ], dtype=np.float64)
        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        m_blk = len(tril_r)
        Ab = np.zeros((n_vars, m_blk), dtype=np.float64)
        sh = 1 if is_zero else 0
        for pos in range(m_blk):
            rw, cl = tril_r[pos], tril_c[pos]
            if is_zero and cl == 0 and rw == 0:
                continue
            if is_zero and cl == 0 and rw >= 1:
                orig_a = keep_idx[rw - 1]
                vid = 0 if orig_a == 0 else int(h_vid2[orig_a - 1])
                Ab[vid, pos] = scale[pos] * sqN
            else:
                a1, a2 = rw - sh, cl - sh
                Ab[:, pos] = np.bincount(VID_sub[a1, a2], weights=cos_c, minlength=n_vars + 1)[:n_vars] * scale[pos]
        A_cols.append(Ab)

    # Also add all 10 1-pt scalars
    VID_00 = np.where(VID[0, 0, canon_c] >= 0, VID[0, 0, canon_c], n_vars).astype(np.int32)
    A_1pt = np.zeros((n_vars, len(k_reps)), dtype=np.float64)
    for bi, (k, _, _, _) in enumerate(k_reps):
        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0] + k[1]*verts[ci][1]) % 7) / 7.0)
            for ci in canon_c
        ], dtype=np.float64)
        A_1pt[:, bi] = np.bincount(VID_00, weights=cos_c, minlength=n_vars + 1)[:n_vars]

    A_all = sp.hstack([sp.csc_matrix(Ab) for Ab in A_cols] + [sp.csc_matrix(A_1pt)], format="csc")
    nx_z = sum(Ab.shape[1] for Ab in A_cols)
    nx = nx_z + len(k_reps)
    c_tot = np.zeros(nx); c_tot[triv_z00_idx] = float(N)
    A_lam = sp.hstack([sp.csc_matrix((len(k_reps), nx_z)), -sp.eye(len(k_reps), format="csc")], format="csc")
    A_s = sp.hstack([-sp.eye(nx_z, format="csc"), sp.csc_matrix((nx_z, len(k_reps)))], format="csc")
    A_tot = sp.vstack([A_all, A_lam, A_s], format="csc")
    b_tot = np.zeros(n_vars + len(k_reps) + nx_z); b_tot[0] = -1.0
    sol = scs.solve({"A": A_tot, "b": b_tot, "c": c_tot}, {"l": n_vars + len(k_reps), "s": s_dims},
                    linear_solver=scs.LinearSolver.CPU_DENSE, eps_abs=1e-7, eps_rel=1e-7, max_iters=10000, verbose=False)
    val = float(np.dot(c_tot, sol["x"]))
    gap_pct = 100.0 * (THETA_C7_2 - val) / (THETA_C7_2 - 10.0085768)
    print(f"  [{tag:30s}] m_sub={m_sub:2d}/21 | Las_2={val:.6f} (closes {gap_pct:5.1f}% of theta^2->Las2 gap!)", flush=True)
    return {"tag": tag, "m_sub": m_sub, "sigs": [list(s) for s in sorted(keep_sigs)], "val": val, "gap_pct": gap_pct}


def main():
    d2 = build_midpoint_las2_vid(2)
    all_sigs = {(0,0), (0,1), (0,2), (1,3), (2,3), (1,1), (1,2), (2,2)}
    # Recall 2h mapping: h=(0,1)->2h=(0,2), h=(0,2)->2h=(0,3), h=(1,3)->2h=(2,1) KNIGHT, h=(2,3)->2h=(3,1) LONG KNIGHT,
    #                    h=(1,1)->2h=(2,2), h=(1,2)->2h=(2,3), h=(2,2)->2h=(3,3)
    tests = [
        ("only_2h_eq_02", {(0,0), (0,1)}),
        ("only_knight_2h_eq_21", {(0,0), (1,3)}),
        ("only_2h_eq_03", {(0,0), (0,2)}),
        ("only_longknight_31", {(0,0), (2,3)}),
        ("only_2h_eq_22", {(0,0), (1,1)}),
        ("only_2h_eq_23", {(0,0), (1,2)}),
        ("only_2h_eq_33", {(0,0), (2,2)}),
        ("shell_1coord_2 (02,21)", {(0,0), (0,1), (1,3)}),
        ("shell_1coord_3 (03,31)", {(0,0), (0,2), (2,3)}),
        ("shell_all_1coord_nonedge", {(0,0), (0,1), (1,3), (0,2), (2,3)}),
        ("shell_2_plus_22 (02,21,22)", {(0,0), (0,1), (1,3), (1,1)}),
        ("shell_no_33", all_sigs - {(2,2)}),
        ("full_all_8_orbits", all_sigs),
    ]
    res = []
    for tag, ss in tests:
        res.append(solve_d2_subset(d2, ss, tag))
    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d2_pair_orbit_ablation.json"
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {out_p}", flush=True)


if __name__ == "__main__":
    main()
