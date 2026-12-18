#!/usr/bin/env python3
"""
Stage 6 Exp 6B-1 Phase 2:
Non-Product 10D B_5 + B_5 RTX 4090 Sparse-Manifold Bit-Sliced XOR+POPCOUNT + Cl(0,6)/E8 Strike
  + Targeted CP-SAT Cavity Repair
  + Standalone exact zero-edge verification via stage5/audit/verify_stage5_witness.py!

Strictly <= 1 CPU thread, <= 15 GiB VRAM, zero /tmp usage.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from ortools.sat.python import cp_model

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10")
STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
VERIFIER = STAGE5 / "audit/verify_stage5_witness.py"
CSR_BIN = DIR / "build_10d_csr"
GPU_BIN = DIR / "phase2_10d_manifold"
LOG_PATH = DIR / "phase2.log"
RES_PATH = DIR / "phase2_results.json"

WAVE25 = 3.258839180620259
TARGET_10D = 135092


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def decode_5(ids: List[int]) -> np.ndarray:
    arr = np.empty((len(ids), 5), dtype=np.int16)
    rem = np.array(ids, dtype=np.int64)
    for j in range(4, -1, -1):
        arr[:, j] = rem % 7
        rem //= 7
    return arr


def load_idx_5(path: Path) -> np.ndarray:
    ids = [int(s) for s in path.read_text().split()]
    return decode_5(ids)


def load_tuple_5(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) == 1:
            continue
        rows.append([int(x) for x in parts])
    return np.asarray(rows, dtype=np.int16)


def compute_s1_s2_5d(pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    grid = np.zeros((7,) * 5, dtype=np.int16)
    grid[tuple(pts[:, j] for j in range(5))] = 1
    cov = grid.copy()
    for ax in range(5):
        cov = cov + np.roll(cov, 1, axis=ax) + np.roll(cov, -1, axis=ax)
    s1 = np.argwhere((cov == 1) & (grid == 0)).astype(np.int16)
    s2 = np.argwhere((cov == 2) & (grid == 0)).astype(np.int16)
    return cov, s1, s2


def align_b5_lattice(ref_pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract continuous 382-site B_5(phi) lattice aligned to ref_pts via 5D FFT + residual refinement."""
    grid = np.zeros((7,) * 5, dtype=np.float64)
    grid[tuple(ref_pts[:, j] for j in range(5))] = 1.0
    F = np.fft.fftn(grid)
    mags = np.abs(F)
    mags[0, 0, 0, 0, 0] = 0.0
    flat_idx = np.argsort(mags.ravel())[::-1][:10]
    star = []
    seen = set()
    for idx in flat_idx:
        k = np.unravel_index(idx, (7,) * 5)
        ks = tuple(int(c if c <= 3 else c - 7) for c in k)
        neg = tuple(-c for c in ks)
        if neg not in seen:
            seen.add(ks)
            star.append((ks, float(np.angle(F[k]))))
        if len(star) == 5:
            break
    B = np.array([s[0] for s in star], dtype=np.int64)
    det = int(round(np.linalg.det(B.astype(np.float64))))
    abs_det = abs(det)
    assert abs_det == 382, f"Unexpected B5 det: {abs_det}"
    phases = np.array([s[1] for s in star], dtype=np.float64)
    rhs = (-7.0 * phases / (2.0 * math.pi)) % 7.0
    phi = np.linalg.solve(B.astype(np.float64), rhs) % 7.0

    # Enumerate 382 sites via adjugate generators
    Binv = np.linalg.inv(B.astype(np.float64))
    adj = np.rint(det * Binv).astype(np.int64)
    if det < 0:
        adj = -adj
    gens = [adj[:, j] % abs_det for j in range(5)]
    seen_pts = {(0, 0, 0, 0, 0)}
    queue = [np.zeros(5, dtype=np.int64)]
    head = 0
    while head < len(queue):
        cur = queue[head]
        head += 1
        for g in gens:
            nxt = (cur + g) % abs_det
            key = tuple(int(c) for c in nxt)
            if key not in seen_pts:
                seen_pts.add(key)
                queue.append(nxt)
    assert len(queue) == 382
    base_pts = (7.0 * np.array(queue, dtype=np.float64)) / 382.0
    pts_real = (base_pts + phi[None, :]) % 7.0

    # Refine phi to crystal centroid
    res = np.zeros(5, dtype=np.float64)
    for v in ref_pts:
        d = np.abs(pts_real - v[None, :])
        td = np.minimum(d, 7.0 - d)
        m = int(np.argmin(np.sum(td * td, axis=1)))
        dv = (v - pts_real[m] + 3.5) % 7.0 - 3.5
        res += dv
    phi = (phi + res / len(ref_pts)) % 7.0
    pts_real = (base_pts + phi[None, :]) % 7.0
    return pts_real, phi, B


def nearest_k_roundings(pts_real: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    For each continuous site s in pts_real (382 x 5):
      - r0: nearest Z_7^5 point (round(s) % 7)
      - r1: 2nd-nearest Z_7^5 point (flip coord closest to half-integer)
      - gap: min_j |0.5 - |s_j - round(s_j)|| (smaller = closer to half-integer boundary)
    """
    n = pts_real.shape[0]
    r0 = np.rint(pts_real).astype(np.int16) % 7
    diff = (pts_real - np.rint(pts_real))  # in [-0.5, 0.5]
    abs_diff = np.abs(diff)
    # Closest to half-integer <=> largest abs_diff!
    flip_j = np.argmax(abs_diff, axis=1)
    gap = 0.5 - np.max(abs_diff, axis=1)
    r1 = r0.copy()
    for i in range(n):
        j = int(flip_j[i])
        step = 1 if diff[i, j] >= 0.0 else -1
        r1[i, j] = (r0[i, j] + step) % 7
    return r0, r1, gap


def encode_10_arr(coords10: np.ndarray) -> np.ndarray:
    weights = np.array([7 ** (9 - j) for j in range(10)], dtype=np.int64)
    return coords10.astype(np.int64) @ weights


def build_candidate_manifold(
    ref_pts: np.ndarray,
    c367b_pts: np.ndarray,
    wit_cal5_pts: np.ndarray,
    phib_pts: np.ndarray,
    max_sites: int = 285000,
) -> Tuple[np.ndarray, List[np.ndarray], Dict[str, int]]:
    """
    Construct a rich non-product 10D candidate manifold (~285k sites) in Z_7^{10}:
      1. All base product crystals (ref367 x ref367, C367_B x C367_B, ref367 x C367_B, etc.)
      2. All 382 x 382 = 145,924 nearest-rounded B_5 + B_5 lattice sites
      3. Coupled non-product K=2 phason-jitter roundings around colliding/soft B_5 + B_5 sites
      4. Low-conflict S_1 / S_2 10D boundary pockets (cov_A * cov_B <= 4)
    """
    pts_real, phi, _ = align_b5_lattice(ref_pts)
    r0, r1, gap = nearest_k_roundings(pts_real)
    # Identify sites in r0 that are NOT in ref_pts (or collide in 5D!)
    ref_set = set(map(tuple, ref_pts.tolist()))
    active_5_mask = np.array([tuple(x) in ref_set for x in r0.tolist()])
    dropped_idx = np.where(~active_5_mask)[0]
    soft_order = np.argsort(gap)  # softest sites first (closest to half-integer boundary)
    # Also find collision partners of dropped sites in r0
    partners = set(dropped_idx.tolist())
    for di in dropped_idx:
        d = np.abs(r0 - r0[di][None, :])
        td = np.minimum(d, 7 - d)
        hits = np.where(td.max(axis=1) <= 1)[0]
        for h in hits:
            partners.add(int(h))
    hot_5_idx = sorted(set(partners) | set(soft_order[:120].tolist()))
    log(f"  5D B_5 alignment: 382 sites, {len(dropped_idx)} dropped from ref367, {len(partners)} collision-cluster sites, {len(hot_5_idx)} hot K=2 jitter sites.")

    # Use int64 base-7 encoding for fast deduplication!
    w5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    def enc5(a): return a.astype(np.int64) @ w5
    p7_5 = 7 ** 5

    cand_ids_list = []

    # 1. Seed crystals (exact cartesian pairs)
    crystals_5 = [("ref367", ref_pts), ("C367_B", c367b_pts), ("WIT_CAL5", wit_cal5_pts), ("phiB_K3", phib_pts)]
    seed_id_lists = []
    for name_a, pts_a in crystals_5:
        eA = enc5(pts_a)
        for name_b, pts_b in [(name_a, pts_a)] + ([("C367_B", c367b_pts)] if name_a == "ref367" else []):
            eB = enc5(pts_b)
            pair_ids = (eA[:, None] * p7_5 + eB[None, :]).reshape(-1)
            cand_ids_list.append(pair_ids)
            seed_id_lists.append((f"{name_a}x{name_b}", pair_ids))

    # 2. All 382 x 382 = 145,924 primary B_5 + B_5 sites
    e_r0 = enc5(r0)
    e_r1 = enc5(r1)
    primary_10 = (e_r0[:, None] * p7_5 + e_r0[None, :]).reshape(-1)
    cand_ids_list.append(primary_10)

    # 3. Coupled non-product K=2 phason-jitter around hot_5_idx x all + all x hot_5_idx + hot x hot
    hot_arr = np.array(hot_5_idx, dtype=np.int64)
    j_A = (e_r1[hot_arr][:, None] * p7_5 + e_r0[None, :]).reshape(-1)
    j_B = (e_r0[:, None] * p7_5 + e_r1[hot_arr][None, :]).reshape(-1)
    j_AB = (e_r1[hot_arr][:, None] * p7_5 + e_r1[hot_arr][None, :]).reshape(-1)
    cand_ids_list.extend([j_A, j_B, j_AB])

    # 4. Low-conflict S_1 / S_2 10D boundary pockets of ref367 & C367_B!
    cov_ref, s1_ref, s2_ref = compute_s1_s2_5d(ref_pts)
    cov_B, s1_B, s2_B = compute_s1_s2_5d(c367b_pts)
    for c_a, s1a, s2a, pa, pb, s1b, s2b in [
        (cov_ref, s1_ref, s2_ref, ref_pts, ref_pts, s1_ref, s2_ref),
        (cov_B, s1_B, s2_B, c367b_pts, c367b_pts, s1_B, s2_B),
    ]:
        e_pa = enc5(pa)
        e_pb = enc5(pb)
        e_s1a, e_s2a = enc5(s1a), enc5(s2a)
        e_s1b, e_s2b = enc5(s1b), enc5(s2b)
        cand_ids_list.append((e_s1a[:, None] * p7_5 + e_s1b[None, :]).reshape(-1))
        cand_ids_list.append((e_s1a[:, None] * p7_5 + e_s2b[None, :]).reshape(-1))
        cand_ids_list.append((e_s2a[:, None] * p7_5 + e_s1b[None, :]).reshape(-1))
        cand_ids_list.append((e_s1a[:, None] * p7_5 + e_pb[None, :]).reshape(-1))
        cand_ids_list.append((e_pa[:, None] * p7_5 + e_s1b[None, :]).reshape(-1))

    all_ids = np.unique(np.concatenate(cand_ids_list))
    if len(all_ids) > max_sites:
        # Keep ALL seed crystals + primary_10 + S1 pockets first, then fill with K=2 jitter up to max_sites!
        core_ids = np.unique(np.concatenate([x[1] for x in seed_id_lists] + [primary_10]))
        extra_ids = np.setdiff1d(all_ids, core_ids, assume_unique=True)
        rng = np.random.default_rng(10999)
        keep_n = max_sites - len(core_ids)
        if keep_n > 0:
            extra_sel = rng.choice(extra_ids, size=min(keep_n, len(extra_ids)), replace=False)
            all_ids = np.unique(np.concatenate([core_ids, extra_sel]))
        else:
            all_ids = core_ids

    M = len(all_ids)
    # Decode all_ids -> (M, 10) uint8
    coords10 = np.empty((M, 10), dtype=np.uint8)
    rem = all_ids.copy()
    for j in range(9, -1, -1):
        coords10[:, j] = (rem % 7).astype(np.uint8)
        rem //= 7

    # Map each seed crystal into binary mask [M] via sorted searchsorted
    seed_masks = []
    for sname, s_ids in seed_id_lists:
        pos = np.searchsorted(all_ids, s_ids)
        assert np.all(all_ids[pos] == s_ids), f"Seed {sname} missing from manifold"
        mask = np.zeros(M, dtype=np.uint8)
        mask[pos] = 1
        seed_masks.append(mask)
        log(f"  Seed '{sname}': {int(mask.sum())} sites mapped onto M={M} manifold.")

    stats = {"M": M, "n_primary": len(primary_10), "n_seeds": len(seed_masks)}
    return coords10, seed_masks, stats


def targeted_cpsat_cavity_repair(
    coords10: np.ndarray,
    rptr: np.ndarray,
    cidx: np.ndarray,
    init_mask: np.ndarray,
    max_cav_vars: int = 8000,
    timeout: float = 30.0,
) -> np.ndarray:
    """
    Exact OR-Tools CP-SAT cavity repair (1 thread):
    Unlock all unselected candidates with conflict degree <= 2 against init_mask
    PLUS their direct blockers in init_mask, fix the boundary, and solve exact Max-IS!
    """
    t0 = time.time()
    M = len(init_mask)
    inS = init_mask.astype(bool).copy()
    degS = np.zeros(M, dtype=np.int32)
    for u in np.where(inS)[0]:
        nbrs = cidx[rptr[u] : rptr[u + 1]]
        degS[nbrs] += 1

    # Verify init_mask has 0 edges
    assert np.all(degS[inS] == 0), "init_mask is not independent!"
    n_init = int(inS.sum())

    # Candidates outside S with degS <= 1 first, then degS == 2
    low1 = np.where((~inS) & (degS <= 1))[0]
    low2 = np.where((~inS) & (degS == 2))[0]
    log(f"  [CP-SAT REPAIR] init |I|={n_init} | free(deg=0)={(degS[~inS]==0).sum()}, deg1={len(low1)}, deg2={len(low2)}")

    # Build cavity set: low1 + low2 (capped) + all their S-blockers!
    cav_out = list(low1.tolist())
    rem_budget = max(0, (max_cav_vars // 2) - len(cav_out))
    if rem_budget > 0 and len(low2) > 0:
        cav_out.extend(low2[:rem_budget].tolist())
    cav_set = set(cav_out)
    for u in cav_out:
        for v in cidx[rptr[u] : rptr[u + 1]]:
            if inS[v]:
                cav_set.add(int(v))

    cav_nodes = sorted(cav_set)
    # Remove any node in cav_out that is adjacent to a FIXED node in S \ cav_set!
    # Wait: for u in cav_out, ALL of u's S-neighbors WERE added to cav_set, so u has ZERO neighbors in S \ cav_set!
    # Check that invariant!
    fixed_S = set(np.where(inS)[0].tolist()) - cav_set
    cav_idx_map = {u: i for i, u in enumerate(cav_nodes)}

    model = cp_model.CpModel()
    xv = [model.NewBoolVar(f"x_{i}") for i in range(len(cav_nodes))]
    for i, u in enumerate(cav_nodes):
        if inS[u]:
            model.SetHint(xv[i], 1)
        else:
            model.SetHint(xv[i], 0)
        # Check no neighbor in fixed_S
        for v in cidx[rptr[u] : rptr[u + 1]]:
            if int(v) in fixed_S:
                model.Add(xv[i] == 0)
            elif int(v) in cav_idx_map:
                j = cav_idx_map[int(v)]
                if i < j:
                    model.Add(xv[i] + xv[j] <= 1)

    model.Maximize(sum(xv))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout
    st = solver.Solve(model)

    out_mask = inS.copy()
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for i, u in enumerate(cav_nodes):
            out_mask[u] = (solver.Value(xv[i]) == 1)
    n_after = int(out_mask.sum())
    log(f"  [CP-SAT REPAIR] cav_nodes={len(cav_nodes)}, status={solver.StatusName(st)}, |I|={n_init} -> {n_after} ({time.time()-t0:.2f}s)")
    return out_mask.astype(np.uint8)


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 EXP 6B-1 PHASE 2: NON-PRODUCT 10D B_5+B_5 RTX 4090 + CP-SAT STRIKE ===")

    ref_pts = load_idx_5(STAGE5 / "track1a_q2/base_X.txt")
    c367b_pts = load_idx_5(STAGE5 / "track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt")
    wit_cal5_pts = load_idx_5(STAGE5 / "track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
    phib_pts = load_tuple_5(STAGE5 / "track1c_b5_and_t2/crystals_367/phiB_K3_maxH3_n367_c1_15.txt")

    coords10, seed_masks, man_stats = build_candidate_manifold(
        ref_pts, c367b_pts, wit_cal5_pts, phib_pts, max_sites=285000
    )
    M = len(coords10)
    coords_bin = DIR / "manifold_coords10.bin"
    man_bin = DIR / "manifold_10d.bin"
    seeds_bin = DIR / "manifold_seeds.bin"
    gpu_out_txt = DIR / "gpu_best_idx.txt"

    coords10.tofile(coords_bin)
    np.stack(seed_masks, axis=0).tofile(seeds_bin)

    log("Building exact L_inf <= 1 CSR adjacency graph in Z_7^{10} via C++...")
    p_csr = subprocess.run([str(CSR_BIN), str(coords_bin), str(man_bin)], capture_output=True, text=True, check=True)
    log("  " + p_csr.stdout.strip())

    # Read CSR back for CP-SAT & host verification
    with man_bin.open("rb") as fp:
        m_chk = int(np.fromfile(fp, dtype=np.int32, count=1)[0])
        e_chk = int(np.fromfile(fp, dtype=np.int32, count=1)[0])
        fp.seek(8 + m_chk * 10)
        rptr = np.fromfile(fp, dtype=np.int32, count=m_chk + 1)
        cidx = np.fromfile(fp, dtype=np.int32, count=e_chk)
    assert m_chk == M

    # Run RTX 4090 Sparse-Manifold Bit-Sliced XOR+POPCOUNT + Cl(0,6)/E8 Engine (B=96 basins, 75s)!
    B = 96
    run_secs = 75
    log(f"Launching RTX 4090 Phase 2 engine (M={M}, B={B}, {run_secs}s)...")
    p_gpu = subprocess.run(
        [str(GPU_BIN), str(man_bin), str(seeds_bin), str(len(seed_masks)), str(B), str(run_secs), str(gpu_out_txt)],
        capture_output=True,
        text=True,
        check=True,
    )
    for line in p_gpu.stdout.splitlines():
        log("  " + line)

    best_idx = [int(s) for s in gpu_out_txt.read_text().split()]
    gpu_mask = np.zeros(M, dtype=np.uint8)
    gpu_mask[best_idx] = 1
    gpu_sz = int(gpu_mask.sum())

    # Targeted CP-SAT cavity repair on GPU winner
    repaired_mask = targeted_cpsat_cavity_repair(coords10, rptr, cidx, gpu_mask, max_cav_vars=8000, timeout=30.0)
    rep_idx = np.where(repaired_mask == 1)[0]
    rep_sz = len(rep_idx)

    # Save integer witness (.txt) AND exact JSON points for standalone verifier verify_stage5_witness.py --direct 10!
    wit_path = DIR / f"WIT_PHASE2_10D_sz{rep_sz}.txt"
    wit_json_path = DIR / f"WIT_PHASE2_10D_sz{rep_sz}.json"
    wit_ids = encode_10_arr(coords10[rep_idx])
    wit_path.write_text("\n".join(str(int(x)) for x in wit_ids) + "\n")
    wit_json_path.write_text(json.dumps({"points": coords10[rep_idx].tolist()}))

    log(f"Running standalone verifier {VERIFIER} --direct 10 {wit_json_path} ...")
    p_ver = subprocess.run(
        ["/home/callard/shannon/.venv/bin/python", str(VERIFIER), "--direct", "10", str(wit_json_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    for line in p_ver.stdout.splitlines():
        log("  [VERIFIER] " + line)
    ver_json = json.loads(p_ver.stdout)
    assert ver_json["valid"] is True and ver_json["card"] == rep_sz

    # Clean huge temporary binary files so directory stays tidy
    for tmpf in (coords_bin, man_bin, seeds_bin):
        if tmpf.exists():
            tmpf.unlink()

    res = {
        "manifold": man_stats,
        "directed_edges": e_chk,
        "gpu_basins": B,
        "gpu_secs": run_secs,
        "gpu_best_size": gpu_sz,
        "cpsat_repaired_size": rep_sz,
        "rate_10d": rep_sz ** 0.1,
        "target_10d": TARGET_10D,
        "beats_wave25": bool(ver_json["beats_wave25"]),
        "witness_path": str(wit_path),
        "witness_json_path": str(wit_json_path),
        "standalone_verifier": ver_json,
    }
    RES_PATH.write_text(json.dumps(res, indent=2))
    log(f"=== EXP 6B-1 PHASE 2 COMPLETE: |I|={rep_sz} (rate={rep_sz**0.1:.10f}), beats_w25={ver_json['beats_wave25']} ===")


if __name__ == "__main__":
    main()
