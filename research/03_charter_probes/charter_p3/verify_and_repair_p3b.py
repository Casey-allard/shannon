#!/usr/bin/env python3
"""
Phase 3B Step 4: Exact CP-SAT L_1=1 (+ conflict L_inf<=1) Nudge Repair
and Independent Zero-Float Verification for all Fourier-U_d Annealing Outputs.
"""
import glob
import json
import math
import os
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def load_pts(path, d):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            vals = [int(x) for x in line.split()]
            assert len(vals) == d
            for x in vals:
                assert 0 <= x < 7
            pts.append(tuple(vals))
    return pts


def verify_zero_conflicts_independent(pts, d):
    """Independent chunked all-pairs verification in pure integer arithmetic."""
    assert len(pts) == len(set(pts)), "Duplicate points found!"
    arr = np.array(pts, dtype=np.int16)
    n = len(arr)
    for start in range(0, n, 256):
        end = min(n, start + 256)
        chunk = arr[start:end]  # (B, d)
        diff = np.abs(chunk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff).max(axis=2)  # (B, n)
        for i in range(end - start):
            diff[i, start + i] = 7
        assert not (diff <= 1).any(), f"Conflict found in chunk {start}:{end}!"
    return True


def count_edges_independent(pts, d):
    arr = np.array(pts, dtype=np.int16)
    n = len(arr)
    edges = 0
    deg = np.zeros(n, dtype=np.int32)
    for start in range(0, n, 256):
        end = min(n, start + 256)
        chunk = arr[start:end]
        diff = np.abs(chunk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff).max(axis=2)
        for i in range(end - start):
            diff[i, start + i] = 7
        c = (diff <= 1)
        deg[start:end] = c.sum(axis=1)
        edges += int(c.sum())
    assert edges % 2 == 0
    return edges // 2, deg


def compute_exact_lovasz_defect(pts, d):
    """Exact FFT verification of Delta_theta(S) and 1D/2D shell leakages."""
    if not pts:
        return {}
    M = len(pts)
    grid = np.zeros((7,) * d, dtype=np.float64)
    arr = np.array(pts, dtype=np.int32)
    grid[tuple(arr[:, j] for j in range(d))] = 1.0
    fI = np.fft.fftn(grid)
    mag2 = (fI.real ** 2 + fI.imag ** 2)

    c1 = math.cos(math.pi / 7.0)
    theta1 = 7.0 * c1 / (1.0 + c1)
    fhat1 = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / c1 for k in range(7)], dtype=np.float64)
    fhat1[3] = 0.0
    fhat1[4] = 0.0

    # Build fhat_d and Hamming weight tensor on (7,)^d
    fhat_d = np.ones((7,) * d, dtype=np.float64)
    hw_d = np.zeros((7,) * d, dtype=np.int32)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = 7
        fhat_d *= fhat1.reshape(shape)
        nz = np.array([0 if k == 0 else 1 for k in range(7)], dtype=np.int32).reshape(shape)
        hw_d += nz

    # Mask DC (hw == 0)
    fhat_ud = fhat_d.copy()
    fhat_ud[(0,) * d] = 0.0
    norm = (7.0 ** d) * M
    q_tot = float(np.sum(fhat_ud * mag2) / norm)
    q_1d = float(np.sum(fhat_ud * (hw_d == 1) * mag2) / norm)
    q_2d = float(np.sum(fhat_ud * (hw_d == 2) * mag2) / norm)
    delta_lhs = 1.0 - M / (theta1 ** d)
    return {
        "size": M,
        "delta_theta_exact": delta_lhs,
        "q_tot_fft": q_tot,
        "q_1D": q_1d,
        "q_2D": q_2d,
        "frac_1D_pct": 100.0 * q_1d / max(1e-12, delta_lhs),
        "err_identity": abs(delta_lhs - q_tot),
    }


def cpsat_l1_repair(cloud_pts, d, time_limit=20.0):
    """Build L_1 <= 1 around all cloud points + L_inf <= 1 around colliding vertices; solve CP-SAT Max-IS."""
    t0 = time.time()
    n_edges, deg = count_edges_independent(cloud_pts, d)
    if n_edges == 0:
        return cloud_pts, 0, "ALREADY_IS", time.time() - t0

    NV = 7 ** d
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)
    arr = np.array(cloud_pts, dtype=np.int32)

    # L1 <= 1 offsets
    l1_offs = [(0,) * d]
    for j in range(d):
        for s in (-1, 1):
            v = [0] * d
            v[j] = s
            l1_offs.append(tuple(v))
    l1_offs = np.array(l1_offs, dtype=np.int32)

    # Full L_inf <= 1 offsets around conflicting points
    linf_offs = np.array(list(product((-1, 0, 1), repeat=d)), dtype=np.int32)
    conf_pts = arr[deg > 0]

    cands_l1 = ((arr[:, None, :] + l1_offs[None, :, :]) % 7).reshape(-1, d) @ powers
    if len(conf_pts) > 0:
        cands_conf = ((conf_pts[:, None, :] + linf_offs[None, :, :]) % 7).reshape(-1, d) @ powers
        cand_ids = np.unique(np.concatenate([cands_l1, cands_conf]))
    else:
        cand_ids = np.unique(cands_l1)

    U_sz = len(cand_ids)
    # Decode cand_ids
    cand_coords = np.zeros((U_sz, d), dtype=np.int32)
    tmp = cand_ids.copy()
    for j in range(d - 1, -1, -1):
        cand_coords[:, j] = tmp % 7
        tmp //= 7

    # Vectorized edge extraction inside U
    id_map = np.full(NV, -1, dtype=np.int32)
    id_map[cand_ids] = np.arange(U_sz, dtype=np.int32)
    nz_offs = np.array([o for o in product((-1, 0, 1), repeat=d) if any(o)], dtype=np.int32)

    nbr_mat = (((cand_coords[:, None, :] + nz_offs[None, :, :]) % 7) @ powers)  # (U_sz, deg)
    mapped = id_map[nbr_mat]  # (U_sz, deg)
    rows, cols = np.nonzero(mapped >= 0)
    u_idx = rows.astype(np.int32)
    v_idx = mapped[rows, cols].astype(np.int32)
    keep = u_idx < v_idx
    u_idx = u_idx[keep]
    v_idx = v_idx[keep]

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(U_sz)]
    for u, v in zip(u_idx.tolist(), v_idx.tolist()):
        model.Add(x[u] + x[v] <= 1)

    # Hint non-conflicting cloud vertices
    nonconf_ids = set((arr[deg == 0] @ powers).tolist())
    for i, cid in enumerate(cand_ids.tolist()):
        if cid in nonconf_ids:
            model.AddHint(x[i], 1)

    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 16
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol_pts = [tuple(int(c) for c in cand_coords[i]) for i in range(U_sz) if solver.Value(x[i]) == 1]
        verify_zero_conflicts_independent(sol_pts, d)
        return sol_pts, len(sol_pts), solver.StatusName(st), time.time() - t0
    return [], 0, solver.StatusName(st), time.time() - t0


def main():
    t0 = time.time()
    out_dir = "/home/callard/shannon/research/03_charter_probes/charter_p3"
    json_files = sorted(glob.glob(os.path.join(out_dir, "p3b_*.json")))
    json_files = [p for p in json_files if not p.endswith("p3b_fourier_anneal_out.json")]

    records = []
    repaired_records = []
    best_by_d = {5: 367, 6: 1109}

    print("=== Phase 3B Step 4: Independent Verification & L1=1 CP-SAT Repair ===")
    for jf in json_files:
        tag = os.path.basename(jf).replace(".json", "")
        with open(jf) as f:
            rec = json.load(f)
        d = int(rec["d"])
        is_path = os.path.join(out_dir, f"{tag}_is.txt")
        cloud_path = os.path.join(out_dir, f"{tag}_cloud.txt")

        is_pts = load_pts(is_path, d)
        verify_zero_conflicts_independent(is_pts, d)
        assert len(is_pts) == rec["best_IS_size"]
        spec_is = compute_exact_lovasz_defect(is_pts, d)
        assert spec_is["err_identity"] < 1e-11, f"Identity mismatch on {tag}: {spec_is['err_identity']}"

        rep_info = None
        if rec["min_E"] > 0 and rec["min_E"] <= 30 and os.path.exists(cloud_path):
            c_pts = load_pts(cloud_path, d)
            sol_pts, sol_sz, st_nm, rep_t = cpsat_l1_repair(c_pts, d, time_limit=20.0)
            rep_info = {"repaired_size": sol_sz, "status": st_nm, "sec": round(rep_t, 2)}
            if sol_sz > best_by_d[d]:
                rep_save = os.path.join(out_dir, f"{tag}_REPAIRED_{sol_sz}.txt")
                with open(rep_save, "w") as fw:
                    for p in sol_pts:
                        fw.write(" ".join(str(x) for x in p) + "\n")
                best_by_d[d] = sol_sz
                print(f"  *** NEW RECORD d={d}: {sol_sz} from {tag} (saved {rep_save}) ***", flush=True)

        if len(is_pts) > best_by_d[d]:
            best_by_d[d] = len(is_pts)
            print(f"  *** NEW RECORD d={d}: {len(is_pts)} direct from {tag} ***", flush=True)

        rec["verified_is_fft"] = spec_is
        rec["repair_l1"] = rep_info
        records.append({"tag": tag, **rec})
        print(f"  {tag:32s} | minE={rec['min_E']:3d} | IS={len(is_pts):4d} "
              f"(1D%={spec_is['frac_1D_pct']:5.2f}%, Q={spec_is['q_tot_fft']:.5f}) "
              f"| liqQ={rec['min_Q_liquid']:.5f}"
              + (f" | L1_repair={rep_info['repaired_size']} ({rep_info['status']})" if rep_info else ""), flush=True)

    summary = {
        "target_d5_record": 367,
        "target_d6_record": 1109,
        "best_d5_found": best_by_d[5],
        "best_d6_found": best_by_d[6],
        "records_broken": (best_by_d[5] > 367) or (best_by_d[6] > 1109),
        "runs": records,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_summary = os.path.join(out_dir, "p3b_fourier_anneal_out.json")
    with open(out_summary, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n[VERIFIED ALL {len(records)} RUNS in {summary['elapsed_sec']}s] "
          f"best_d5={best_by_d[5]} (rec=367), best_d6={best_by_d[6]} (rec=1109), "
          f"broken={summary['records_broken']}. Saved -> {out_summary}")


if __name__ == "__main__":
    main()
