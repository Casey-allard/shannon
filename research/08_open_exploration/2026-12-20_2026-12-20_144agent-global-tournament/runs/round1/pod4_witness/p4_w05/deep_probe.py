#!/usr/bin/env python3
"""Deepening probe for p4_w05: pushes Fourier flattening at M=3686, 3670, 3564
and adds a non-product flat-from-scratch C_7^{\\boxtimes 7} greedy+1->2 baseline.

Imports exact verifiers and FFT profiler from script.py.
CPU-only, pure NumPy.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

import script as base

OUT_DIR = Path(__file__).resolve().parent
D = base.D
N = base.N
POW7 = base.POW7


def deep_flatten_sa(
    name: str,
    start_pts: np.ndarray,
    terms: np.ndarray,
    rng: np.random.Generator,
    n_iters: int = 80000,
    K_track: int = 512,
    refresh_every: int = 120,
    t_start: float = 0.005,
    t_end: float = 1e-5,
    sample_cands: int = 8,
    save_path: Path | None = None,
) -> tuple[np.ndarray, dict]:
    """Targeted 1<->1 neutral-swap SA minimizing max|xhat| directly (soft-max + L4 tiebreak).

    Uses a movable-vertex mask so iterations never stall on completely frozen vertices,
    and checks every candidate batch of >=2 free-after-removal vertices for 1->2 expansion.
    """
    t0 = time.time()
    pts = start_pts.astype(np.int32).copy()
    M = len(pts)

    occ = np.zeros(N, dtype=np.int8)
    deg = np.zeros(N, dtype=np.int16)
    sel_idx = (pts @ POW7).astype(np.int32).tolist()
    sel_coords = pts.tolist()

    def nbrs_of(c: list[int] | np.ndarray) -> np.ndarray:
        return (
            terms[0, c[0]] + terms[1, c[1]] + terms[2, c[2]] + terms[3, c[3]]
            + terms[4, c[4]] + terms[5, c[5]] + terms[6, c[6]]
        )

    for c, u in zip(sel_coords, sel_idx):
        occ[u] = 1
        deg[nbrs_of(c)] += 1

    omega = np.exp(-2j * np.pi * np.arange(7) / 7.0)

    def decode_idx(u: int) -> list[int]:
        out = [0] * D
        for k in range(D - 1, -1, -1):
            out[k] = u % 7
            u //= 7
        return out

    # Track top K_track frequencies by |F(chi)| (dedup conjugate pairs by keeping one!)
    chis = np.empty((K_track, D), dtype=np.int32)
    F_tr = np.empty(K_track, dtype=np.complex128)
    cur_full_max = 1.0
    cur_full_l4 = 1e9
    best_full_max = 1e9
    best_full_l4 = 1e9
    best_M = M
    best_pts = start_pts.copy()
    expansions = 0
    hist = []
    # Also keep an explicit flag of vertices known to have 0 cands (invalidated on nearby swaps? Just skip with prob 0.85)
    frozen = np.zeros(M, dtype=bool)

    def score_vec(Fv: np.ndarray) -> float:
        p = np.sqrt(Fv.real * Fv.real + Fv.imag * Fv.imag)
        mx = float(p.max())
        # Smooth upper-tail penalty + gentle L4 term
        return mx + 0.08 * float(np.sum(p ** 6)) + 0.005 * float(np.sum(p ** 4))

    def refresh() -> float:
        nonlocal chis, F_tr, cur_full_max, cur_full_l4, best_full_max, best_full_l4, best_M, best_pts
        arr = np.zeros((7,) * D, dtype=np.float64)
        sc = np.asarray(sel_coords, dtype=np.int64)
        arr[tuple(sc.T)] = 1.0
        F = np.fft.fftn(arr) / len(sel_coords)
        P = F.real * F.real + F.imag * F.imag
        P[(0,) * D] = 0.0
        cur_full_max = float(math.sqrt(P.max()))
        cur_full_l4 = float((P * P).sum())
        hist.append((len(hist), len(sel_coords), round(cur_full_max, 5), round(cur_full_l4, 4)))
        cur_M = len(sel_coords)
        if cur_M > best_M or (cur_M == best_M and cur_full_max < best_full_max - 1e-12):
            best_M = cur_M
            best_full_max = cur_full_max
            best_full_l4 = cur_full_l4
            best_pts = sc.copy()
        flat = np.argpartition(P.ravel(), -K_track)[-K_track:]
        flat = flat[np.argsort(P.ravel()[flat])[::-1]]
        chis = np.empty((K_track, D), dtype=np.int32)
        tmp = flat.copy()
        for k in range(D - 1, -1, -1):
            chis[:, k] = tmp % 7
            tmp //= 7
        F_tr = F.ravel()[flat].copy()
        return score_vec(F_tr)

    cur_obj = refresh()
    init_max = cur_full_max
    init_l4 = cur_full_l4
    accepted = 0
    since_ref = 0
    dead_streak = 0

    for it in range(n_iters):
        cur_M = len(sel_idx)
        pos = int(rng.integers(0, cur_M))
        if pos < len(frozen) and frozen[pos] and rng.random() < 0.85:
            continue
        u = sel_idx[pos]
        cu = sel_coords[pos]
        nbr = nbrs_of(cu)
        cands = nbr[(occ[nbr] == 0) & (deg[nbr] == 1)]
        if len(cands) == 0:
            if pos < len(frozen):
                frozen[pos] = True
            dead_streak += 1
            if dead_streak > 400:
                frozen[:] = False
                dead_streak = 0
            continue
        if pos < len(frozen):
            frozen[pos] = False
        dead_streak = 0

        # Check for 1->2 expansion
        if 2 <= len(cands) <= 64:
            cc = np.empty((len(cands), D), dtype=np.int32)
            tmp = cands.copy()
            for k in range(D - 1, -1, -1):
                cc[:, k] = tmp % 7
                tmp //= 7
            diff = np.abs(cc[:, None, :] - cc[None, :, :])
            dist = np.minimum(diff, 7 - diff)
            non_adj = np.triu(np.any(dist >= 2, axis=2), k=1)
            pairs = np.argwhere(non_adj)
            if len(pairs) > 0:
                a_i, b_i = int(pairs[0, 0]), int(pairs[0, 1])
                va, vb = int(cands[a_i]), int(cands[b_i])
                cva, cvb = decode_idx(va), decode_idx(vb)
                occ[u] = 0
                deg[nbr] -= 1
                occ[va] = 1
                deg[nbrs_of(cva)] += 1
                occ[vb] = 1
                deg[nbrs_of(cvb)] += 1
                sel_idx[pos] = va
                sel_coords[pos] = cva
                sel_idx.append(vb)
                sel_coords.append(cvb)
                frozen = np.zeros(len(sel_idx), dtype=bool)
                expansions += 1
                accepted += 1
                cur_obj = refresh()
                since_ref = 0
                continue

        ph_u = omega[(chis @ np.asarray(cu, dtype=np.int32)) % 7]
        n_try = min(len(cands), sample_cands)
        pick_idx = rng.choice(len(cands), size=n_try, replace=False) if len(cands) > n_try else np.arange(len(cands))
        inv_M = 1.0 / cur_M
        best_v = -1
        best_cv = None
        best_newF = None
        best_sc = 1e18
        for pi in pick_idx:
            v = int(cands[pi])
            cv = decode_idx(v)
            ph_v = omega[(chis @ np.asarray(cv, dtype=np.int32)) % 7]
            newF = F_tr + (ph_v - ph_u) * inv_M
            sc = score_vec(newF)
            if sc < best_sc:
                best_sc = sc
                best_v = v
                best_cv = cv
                best_newF = newF
        if best_v < 0:
            continue
        frac = it / max(1, n_iters - 1)
        temp = t_start * ((t_end / t_start) ** frac)
        delta = best_sc - cur_obj
        if delta <= 0.0 or rng.random() < math.exp(-delta / max(temp, 1e-12)):
            occ[u] = 0
            deg[nbr] -= 1
            occ[best_v] = 1
            deg[nbrs_of(best_cv)] += 1
            sel_idx[pos] = best_v
            sel_coords[pos] = best_cv
            F_tr = best_newF
            cur_obj = best_sc
            accepted += 1
            since_ref += 1
            # Check free 0->1
            free_now = nbr[(occ[nbr] == 0) & (deg[nbr] == 0)]
            if len(free_now) > 0:
                vf = int(free_now[0])
                cvf = decode_idx(vf)
                occ[vf] = 1
                deg[nbrs_of(cvf)] += 1
                sel_idx.append(vf)
                sel_coords.append(cvf)
                frozen = np.zeros(len(sel_idx), dtype=bool)
                expansions += 1
                cur_obj = refresh()
                since_ref = 0
            elif since_ref >= refresh_every:
                cur_obj = refresh()
                since_ref = 0

    refresh()
    base.verify_independent_set(best_pts)
    if save_path is not None:
        base.save_witness(save_path, best_pts)
    dt = time.time() - t0
    stats = {
        "name": name,
        "elapsed_sec": round(dt, 2),
        "n_iters": n_iters,
        "accepted_swaps": accepted,
        "expansions_achieved": expansions,
        "start_M": int(M),
        "best_M": int(best_M),
        "init_max_xhat": init_max,
        "best_max_xhat": best_full_max,
        "init_L4_nondc": init_l4,
        "best_L4_nondc": best_full_l4,
        "n_refreshes": len(hist),
        "trajectory_sample": hist[:: max(1, len(hist) // 10)],
    }
    print(
        f"  DEEP [{name}] {dt:.1f}s | acc={accepted}/{n_iters} exp={expansions} "
        f"M:{M}->{best_M} max:{init_max:.4f}->{best_full_max:.4f} L4:{init_l4:.3f}->{best_full_l4:.3f}",
        flush=True,
    )
    return best_pts, stats


def scratch_greedy_expand(terms: np.ndarray, rng: np.random.Generator, n_expand_iters: int = 30000) -> tuple[np.ndarray, dict]:
    """Unbiased non-product randomized greedy + 1->2 expansion in C_7^{\\boxtimes 7}."""
    t0 = time.time()
    order = rng.permutation(N).astype(np.int32)
    occ = np.zeros(N, dtype=np.int8)
    deg = np.zeros(N, dtype=np.int16)
    sel_idx: list[int] = []
    sel_coords: list[list[int]] = []

    def decode_idx(u: int) -> list[int]:
        out = [0] * D
        for k in range(D - 1, -1, -1):
            out[k] = u % 7
            u //= 7
        return out

    def nbrs_of(c: list[int]) -> np.ndarray:
        return (
            terms[0, c[0]] + terms[1, c[1]] + terms[2, c[2]] + terms[3, c[3]]
            + terms[4, c[4]] + terms[5, c[5]] + terms[6, c[6]]
        )

    for u in order:
        if deg[u] == 0:
            cu = decode_idx(int(u))
            occ[u] = 1
            deg[nbrs_of(cu)] += 1
            sel_idx.append(int(u))
            sel_coords.append(cu)
    init_m = len(sel_idx)
    expansions = 0
    for _ in range(n_expand_iters):
        pos = int(rng.integers(0, len(sel_idx)))
        u = sel_idx[pos]
        cu = sel_coords[pos]
        nbr = nbrs_of(cu)
        cands = nbr[(occ[nbr] == 0) & (deg[nbr] == 1)]
        if len(cands) >= 2:
            # sample up to 64 if large
            sub = rng.choice(cands, size=64, replace=False) if len(cands) > 64 else cands
            cc = np.empty((len(sub), D), dtype=np.int32)
            tmp = sub.copy()
            for k in range(D - 1, -1, -1):
                cc[:, k] = tmp % 7
                tmp //= 7
            diff = np.abs(cc[:, None, :] - cc[None, :, :])
            dist = np.minimum(diff, 7 - diff)
            pairs = np.argwhere(np.triu(np.any(dist >= 2, axis=2), k=1))
            if len(pairs) > 0:
                a_i, b_i = int(pairs[0, 0]), int(pairs[0, 1])
                va, vb = int(sub[a_i]), int(sub[b_i])
                cva, cvb = decode_idx(va), decode_idx(vb)
                occ[u] = 0
                deg[nbr] -= 1
                occ[va] = 1
                deg[nbrs_of(cva)] += 1
                occ[vb] = 1
                deg[nbrs_of(cvb)] += 1
                sel_idx[pos] = va
                sel_coords[pos] = cva
                sel_idx.append(vb)
                sel_coords.append(cvb)
                expansions += 1
                # greedily absorb any free vertices
                free_now = nbr[(occ[nbr] == 0) & (deg[nbr] == 0)]
                for vf in free_now:
                    if deg[vf] == 0 and occ[vf] == 0:
                        cvf = decode_idx(int(vf))
                        occ[vf] = 1
                        deg[nbrs_of(cvf)] += 1
                        sel_idx.append(int(vf))
                        sel_coords.append(cvf)
                        expansions += 1
        elif len(cands) == 1 and rng.random() < 0.05:
            # occasional neutral 1<->1 drift to unlock new 1->2 moves
            v = int(cands[0])
            cv = decode_idx(v)
            occ[u] = 0
            deg[nbr] -= 1
            occ[v] = 1
            deg[nbrs_of(cv)] += 1
            sel_idx[pos] = v
            sel_coords[pos] = cv
    pts = np.asarray(sel_coords, dtype=np.int64)
    base.verify_independent_set(pts)
    dt = time.time() - t0
    print(f"  SCRATCH greedy+1->2 {dt:.1f}s | init_M={init_m} -> final_M={len(pts)} (exp={expansions})", flush=True)
    return pts, {"elapsed_sec": round(dt, 2), "init_M": init_m, "final_M": len(pts), "expansions": expansions}


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261221)
    terms = base.build_terms()

    print("=== p4_w05 deep_probe: pushing flattening floor + scratch flat baseline ===", flush=True)
    cur_3686 = base.load_txt_witness(OUT_DIR / "witness_best_flat_3686.txt")
    cur_3670_tw = base.load_txt_witness(OUT_DIR / "witness_best_flat_3670.txt")
    cur_3564_tw = base.load_txt_witness(OUT_DIR / "witness_best_flat_3564.txt")

    deep_logs = []
    deep_profiles = []

    p_3686, l_3686 = deep_flatten_sa(
        "deep_flat_3686", cur_3686, terms, rng,
        n_iters=120000, K_track=512, refresh_every=150, t_start=0.004, t_end=5e-6, sample_cands=8,
        save_path=OUT_DIR / "witness_best_flat_3686.txt",
    )
    deep_logs.append(l_3686)
    rec = base.fft_profile_7d("deep_flat_3686", p_3686, {"start": "flat_from_3686", "method": "deep 1<->1 SA (120k iters)"})
    base.print_summary(rec)
    deep_profiles.append(rec)

    p_3670, l_3670 = deep_flatten_sa(
        "deep_flat_twist3670", cur_3670_tw, terms, rng,
        n_iters=90000, K_track=512, refresh_every=150, t_start=0.004, t_end=5e-6, sample_cands=8,
        save_path=OUT_DIR / "witness_best_flat_3670.txt",
    )
    deep_logs.append(l_3670)
    rec = base.fft_profile_7d("deep_flat_twist3670", p_3670, {"start": "flat_from_twist3670", "method": "deep 1<->1 SA (90k iters)"})
    base.print_summary(rec)
    deep_profiles.append(rec)

    p_3564, l_3564 = deep_flatten_sa(
        "deep_flat_twist3564", cur_3564_tw, terms, rng,
        n_iters=90000, K_track=512, refresh_every=150, t_start=0.004, t_end=5e-6, sample_cands=8,
        save_path=OUT_DIR / "witness_best_flat_3564.txt",
    )
    deep_logs.append(l_3564)
    rec = base.fft_profile_7d("deep_flat_twist3564", p_3564, {"start": "flat_from_twist3564", "method": "deep 1<->1 SA (90k iters)"})
    base.print_summary(rec)
    deep_profiles.append(rec)

    # Scratch unbiased flat-spectrum non-product baseline
    p_scr, l_scr = scratch_greedy_expand(terms, rng, n_expand_iters=30000)
    base.save_witness(OUT_DIR / "witness_scratch_flat.txt", p_scr)
    rec_scr = base.fft_profile_7d("scratch_flat_nonproduct", p_scr, {"method": "unbiased random greedy + 1->2 expansion (no product seed)"})
    base.print_summary(rec_scr)
    deep_profiles.append(rec_scr)

    # Pure high-M / low-max comparison summary
    out = {
        "agent": "p4_w05",
        "stage": "deep_probe",
        "runtime_seconds": round(time.time() - t0, 2),
        "deep_sa_logs": deep_logs,
        "scratch_log": l_scr,
        "profiles": deep_profiles,
    }
    out_path = OUT_DIR / "deep_output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path} in {out['runtime_seconds']:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
