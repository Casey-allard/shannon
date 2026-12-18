#!/usr/bin/env python3
"""
Finish Round 2b:
1) Evaluate remaining D7wrS6 k=1 classes (#12..#19) inside Null(k1,k2,k3)
2) Snap-LNS push from a2k1_polish_bestE S_core=1050 (20 rds) and check overlap with M=1,092
3) Check 10 rounds of Snap-LNS on batch M=1,109 (from d6_1115_pow6_void_bestE)
"""
import itertools
import os
import subprocess
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits")
from track1_groups import _nullspace_f7
from snap_a1_batch import optimize_shift, extract_core_cpsat
from verify_witness import verify_points, save_witness

ENGINE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/a2_engine"
COSET_FAST = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/coset_fast"
RES = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results"


def is_indep_L(G_rows):
    k = len(G_rows)
    for coeffs in itertools.product(range(7), repeat=k):
        if all(c == 0 for c in coeffs):
            continue
        v = [sum(coeffs[r] * G_rows[r][j] for r in range(k)) % 7 for j in range(6)]
        if all(x in (0, 1, 6) for x in v):
            return False
    return True


def make_P_from_G(G_rows):
    P_rows = _nullspace_f7(G_rows, 6)
    return [x for row in P_rows for x in row]


def canon_vec_d7wrsd(v):
    best_c = None
    for m in range(1, 7):
        t = tuple(sorted(min((m * x) % 7, 7 - ((m * x) % 7)) for x in v))
        if best_c is None or t < best_c:
            best_c = t
    return best_c


def check_all_k1_null():
    print("=== Round 2b: Remaining Bragg k=1 classes (#12..#19) in Null(k1,k2,k3) ===")
    k1 = [0, 0, 1, 0, 6, 3]
    k2 = [3, 1, 0, 1, 0, 0]
    ns = _nullspace_f7([k1, k2], 6)
    seen = {}
    for c in itertools.product(range(7), repeat=4):
        if not any(c):
            continue
        fnz = next(x for x in c if x != 0)
        if fnz != 1:
            continue
        v = [sum(c[i] * ns[i][j] for i in range(4)) % 7 for j in range(6)]
        if not is_indep_L([v]):
            continue
        can = canon_vec_d7wrsd(v)
        if can not in seen:
            seen[can] = v
    classes = sorted(seen.items(), key=lambda item: (item[0].count(0), -len(set(item[0]) - {0}), item[0]))
    print(f"Total classes: {len(classes)}; running #12..#{len(classes)-1}")
    best_m = 0
    for idx in range(12, len(classes)):
        can, v = classes[idx]
        P_flat = make_P_from_G([v])
        pfile = os.path.join(RES, f"r2b_k1_{idx}.P")
        gfile = os.path.join(RES, f"r2b_k1_{idx}.a2gr")
        rfile = os.path.join(RES, f"r2b_k1_{idx}.reps")
        open(pfile, "w").write(" ".join(str(x) for x in P_flat) + "\n")
        gp = subprocess.run([ENGINE, "coset_graph", "6", "1", pfile, gfile, "10"], capture_output=True, text=True, check=True)
        deg = [kv.split("=")[1] for kv in gp.stdout.split() if kv.startswith("deg_sp=")][0]
        ip = subprocess.run([COSET_FAST, "solve_a2gr", gfile, "4000", str(4200 + idx), rfile, "10"], capture_output=True, text=True, check=True)
        wt = int([kv.split("=")[1] for kv in ip.stdout.split() if kv.startswith("best_wt=")][0])
        os.remove(gfile)
        if wt > best_m:
            best_m = wt
        print(f"  [Bragg k=1 #{idx:2d}] v={v} canon={list(can)} deg={deg} -> M={wt} ({wt//7} cosets)")


def snap_lns_push(core_pts, label, n_rounds=20, k_unf=220):
    d = 6
    N = 7**d
    pow7 = np.array([7**i for i in range(d)], dtype=np.int32)
    deltas = np.array(list(itertools.product((0, 1, 6), repeat=d)), dtype=np.int32)
    nz_deltas = deltas[np.any(deltas != 0, axis=1)]

    best_pts = list(map(tuple, core_pts.tolist()))
    best_set = set(best_pts)
    rng = np.random.default_rng(777)

    # Check void first
    blocked = np.zeros(N, dtype=np.int32)
    core_arr = np.array(best_pts, dtype=np.int32)
    for pt in core_arr:
        zs = ((pt[None, :] + deltas) % 7) @ pow7
        blocked[zs] += 1
    void_idxs = np.where(blocked == 0)[0]
    if len(void_idxs) > 0:
        print(f"  [{label}] initial void_U={len(void_idxs)}")

    for rnd in range(n_rounds):
        cur_arr = np.array(best_pts, dtype=np.int32)
        n_cur = len(cur_arr)
        mode = rnd % 3
        if mode == 0:
            center = cur_arr[rng.integers(n_cur)]
            diff = np.abs(cur_arr - center[None, :])
            diff = np.minimum(diff, 7 - diff)
            linf = diff.max(axis=1)
            order = np.argsort(linf + rng.uniform(0, 0.25, size=n_cur))
            unf_idx = order[:min(k_unf, n_cur)]
        elif mode == 1:
            ax = int(rng.integers(6))
            vals = rng.choice(7, size=2, replace=False)
            unf_idx = np.where((cur_arr[:, ax] == vals[0]) | (cur_arr[:, ax] == vals[1]))[0]
            if len(unf_idx) > 260:
                unf_idx = rng.choice(unf_idx, size=260, replace=False)
        else:
            unf_idx = rng.choice(n_cur, size=min(k_unf, n_cur), replace=False)

        unf_mask = np.zeros(n_cur, dtype=bool)
        unf_mask[unf_idx] = True
        fixed_arr = cur_arr[~unf_mask]

        blocked = np.zeros(N, dtype=np.int32)
        for pt in fixed_arr:
            zs = ((pt[None, :] + deltas) % 7) @ pow7
            blocked[zs] += 1
        U_idxs = np.where(blocked == 0)[0]
        nu = len(U_idxs)
        if nu == 0:
            continue
        u_arr = np.zeros((nu, d), dtype=np.int32)
        tmp = U_idxs.copy()
        for k in range(d):
            u_arr[:, k] = tmp % 7
            tmp //= 7

        pos_u = np.full(N, -1, dtype=np.int32)
        pos_u[U_idxs] = np.arange(nu, dtype=np.int32)
        nbr_u = ((u_arr[:, None, :] + nz_deltas[None, :, :]) % 7) @ pow7

        m = cp_model.CpModel()
        xu = [m.NewBoolVar(f"u_{i}") for i in range(nu)]
        ec = 0
        for i in range(nu):
            hit = pos_u[nbr_u[i]]
            for j in hit[hit > i]:
                m.AddBoolOr([xu[i].Not(), xu[int(j)].Not()])
                ec += 1
        m.Maximize(sum(xu))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 10
        sv.parameters.max_time_in_seconds = 3.0 if ec > 150000 else 5.0
        st = sv.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [tuple(int(z) for z in u_arr[i]) for i in range(nu) if sv.Value(xu[i]) == 1]
            new_total = len(fixed_arr) + len(chosen)
            if new_total > len(best_pts):
                best_pts = [tuple(int(z) for z in pt) for pt in fixed_arr] + chosen
                print(f"  [{label} rnd={rnd:2d} IMPROVED] |U|={nu} e={ec} {sv.StatusName(st)} -> M={len(best_pts)}")
    _, n_v, e_v = verify_points(best_pts, d=6)
    assert e_v == 0
    print(f"  [{label}] FINAL verified M={n_v}, edges={e_v}")
    return best_pts


def check_overlap_with_1092(pts_list, name):
    m1092 = np.loadtxt(os.path.join(RES, "decoded_coset_d6_k1_M1092.txt"), dtype=np.int32)
    p = np.array(pts_list, dtype=np.int32)
    pow7 = np.array([7**i for i in range(6)], dtype=np.int32)
    diffs = ((p[:, None, :] - m1092[None, :, :]) % 7) @ pow7
    counts = np.bincount(diffs.ravel(), minlength=7**6)
    best_ov = int(counts.max())
    best_idx = int(counts.argmax())
    sh_vec = [(best_idx // (7**k)) % 7 for k in range(6)]
    print(f"  [{name}] EXACT max translation overlap with M1092: {best_ov} / {len(p)} (shift={sh_vec})")
    for c in range(6):
        h = np.bincount(p[:, c], minlength=7).tolist()
        if max(h) - min(h) > 30 or c == 5:
            print(f"    ax={c} slices: {h}")


def main():
    check_all_k1_null()

    print("\n=== Round 2b: Exact Overlap & Slice Forensics on A1 Snapped Witnesses ===")
    p1074 = np.loadtxt(os.path.join(RES, "decoded_r2b_polish_snap_M1074.txt"), dtype=np.int32)
    check_overlap_with_1092(p1074, "polish_snap_M1074")
    p1070 = np.loadtxt(os.path.join(RES, "decoded_r2b_a1snap_M1070.txt"), dtype=np.int32)
    check_overlap_with_1092(p1070, "a1snap_M1070")
    p1109 = np.loadtxt(os.path.join(RES, "decoded_r2b_batch_core_M1109.txt"), dtype=np.int32)
    check_overlap_with_1092(p1109, "pow6_void_M1109")

    # Also check latest d6_1130_a2k1_spec_best_cloud.txt
    fp1130 = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/runs/d6_1130_a2k1_spec_best_cloud.txt"
    pts_f = np.loadtxt(fp1130)
    sc, sh, u_pts, uniq_idxs = optimize_shift(pts_f)
    core_1130, st = extract_core_cpsat(u_pts, uniq_idxs, time_limit=10.0)
    print(f"  latest d6_1130_a2k1_spec_best: snap dups={sc[2]} edges={sc[1]} -> S_core={len(core_1130)} ({st})")
    check_overlap_with_1092(core_1130, "1130_spec_core")
    pushed_1130 = snap_lns_push(core_1130, "1130_spec", n_rounds=15, k_unf=220)
    if len(pushed_1130) > 1074:
        out_pref = os.path.join(RES, f"decoded_r2b_1130_snap_M{len(pushed_1130)}")
        save_witness(pushed_1130, 6, out_pref, {"source": fp1130, "M": len(pushed_1130)})


if __name__ == "__main__":
    main()
