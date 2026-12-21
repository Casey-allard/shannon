#!/usr/bin/env python3
"""Random-MIS, local-search MIS, and G0 random-ghost null baselines on C_7^{boxtimes d} (d=3,4,5).

Measures mean/std/min/median/max of:
  - |I| (plus rate |I|^{1/d} and |I| / vartheta(C_7)^d)
  - conflicts (0 for all RMIS/LS-MIS trials; >0 for G0 ghosts)
  - max|xhat| := max_{chi != 0} |fhat(chi)| / |I|  (plus raw and B_0 maxima, heavy b=1 counts)
  - E_add := sum_{a+b=c+e in I} 1  (and E_add / |I|^3, (E_add / |I|^3)^{1/d})
  - U^3 := sum_h E_+(I cap (I - h))  (and U^3 / |I|^4, (U^3 / |I|^4)^{1/d})
  - b=1 share := sum_{b(chi)==1} |fhat(chi)|^2 / sum_{chi != 0} |fhat(chi)|^2
  - B_0 leakage in ALL standard repo conventions:
      * b0_share_nz: direct B_0 Parseval share of 1_I
      * b0_lovasz_deficit: 1 - |I|/vartheta^d (equals Lovasz-weighted B_0 energy for IS)
      * b0_leak_h2: exp123 self-convolution leakage ||P_{B_0}(h_{B>=1}^2)||^2 / ||h_{B>=1}^2||_nz^2
      * b0_leak_abs2: zero-phase control ||P_{B_0}(|h_{B>=1}|^2)||^2 / |||h_{B>=1}|^2||_nz^2
      * b0_phase_suppression: b0_leak_abs2 / b0_leak_h2

Read-only references measured for comparison:
  - d=4 (M=108): research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json
  - d=5 (M=367): research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

# Exact mathematical constants (matches scripts/calibration_suite.py)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
RHO = 2.0 * math.cos(math.pi / 7.0)
E_LOV = 1.0 / RHO
LAM_1D = np.array(
    [1.0 + 2.0 * E_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)],
    dtype=np.float64,
)

# Staged record sizes (d=3 alpha=33; d=4,5 exact read-only witness files)
RECORD_SIZES = {3: 33, 4: 108, 5: 367}
RECORD_FILES = {
    4: "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    5: "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
}

# Trial counts (>= 50 for d=3,4; >= 10 for d=5)
TRIAL_COUNTS = {3: 60, 4: 60, 5: 15}
SEED = 20261220

METRIC_KEYS = [
    "size",
    "rate",
    "ratio_to_vartheta",
    "conflicts",
    "max_xhat",
    "max_xhat_raw",
    "max_xhat_b0",
    "heavy_b1_gt05",
    "heavy_b1_gt03",
    "E_add",
    "E_add_ratio",
    "E_add_per_dim",
    "U3_raw",
    "U3_ratio",
    "U3_per_dim",
    "b1_share_nz",
    "b1_3_share_nz",
    "b0_share_nz",
    "b0_lovasz_deficit",
    "b0_lovasz_weighted_energy",
    "b0_leak_h2",
    "b0_leak_abs2",
    "b0_phase_suppression",
]


class C7PowerContext:
    """Precomputed adjacency, closed neighborhoods, and Fourier masks for C_7^{boxtimes d}."""

    def __init__(self, d: int) -> None:
        self.d = d
        self.N = 7**d
        self.powers = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
        self.coords = np.zeros((self.N, d), dtype=np.int8)
        for v in range(self.N):
            tmp = v
            for j in range(d - 1, -1, -1):
                self.coords[v, j] = tmp % 7
                tmp //= 7

        # Closed neighborhood offsets in {-1, 0, 1}^d mod 7 (size 3^d)
        offsets = np.indices((3,) * d).reshape(d, -1).T - 1  # (3^d, d)
        self.deg_closed = offsets.shape[0]
        # Vectorized neighbor table: (N, 3^d) int32
        nbr_coords = (self.coords[:, None, :] + offsets[None, :, :]) % 7
        self.nbrs = np.tensordot(nbr_coords, self.powers, axes=([2], [0])).astype(np.int32)

        # Fourier masks on shape (7,)*d
        grid = np.indices((7,) * d)
        self.b = np.sum((grid == 3) | (grid == 4), axis=0)
        self.nz = np.ones((7,) * d, dtype=bool)
        self.nz[(0,) * d] = False
        self.mask_b0_nz = (self.b == 0) & self.nz
        self.mask_b1 = self.b == 1
        self.mask_b1_3 = (self.b >= 1) & (self.b <= 3)
        self.mask_bge1 = self.b >= 1

        # Lovasz kernel eigenvalues lambda(chi)
        lam = np.ones((7,) * d, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            lam *= LAM_1D.reshape(sh)
        self.lam = lam
        self.lam_b0 = lam[self.mask_b0_nz]
        # Exact zero check on B_{>=1}
        assert float(np.max(np.abs(lam[self.mask_bge1]))) < 1e-13

        # Base-7 addition helper for exact U^3 computation
        self.shape = (7,) * d

    def is_adjacent(self, u: int, v: int) -> bool:
        if u == v:
            return False
        diff = np.abs(self.coords[u].astype(np.int16) - self.coords[v].astype(np.int16))
        lee = np.minimum(diff, 7 - diff)
        return bool(np.all(lee <= 1))

    def count_conflicts(self, verts: np.ndarray) -> int:
        if len(verts) <= 1:
            return 0
        c = self.coords[verts].astype(np.int16)
        conflicts = 0
        for i in range(len(verts) - 1):
            diff = np.abs(c[i] - c[i + 1 :])
            lee = np.minimum(diff, 7 - diff)
            conflicts += int(np.sum(np.all(lee <= 1, axis=1)))
        return conflicts

    def greedy_random_mis(self, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
        """Generate a random greedy maximal independent set via uniform permutation."""
        order = rng.permutation(self.N)
        blocked = np.zeros(self.N, dtype=np.int16)
        chosen: list[int] = []
        nbrs = self.nbrs
        for v in order:
            if blocked[v] == 0:
                chosen.append(int(v))
                blocked[nbrs[v]] += 1
        return np.array(chosen, dtype=np.int32), blocked

    def local_search_1_to_2(
        self,
        initial: np.ndarray,
        blocked: np.ndarray,
        rng: np.random.Generator,
        max_swaps: int = 5000,
    ) -> tuple[np.ndarray, np.ndarray, int]:
        """Exhaustive 1->2 swap local search until no (u -> {w1, w2}) improvement exists."""
        sel_set = set(int(x) for x in initial)
        blocked = blocked.copy()
        nbrs = self.nbrs
        coords = self.coords.astype(np.int16)
        swaps = 0

        while swaps < max_swaps:
            cand_u = list(sel_set)
            rng.shuffle(cand_u)
            improved = False
            for u in cand_u:
                nu = nbrs[u]
                # Newly freed vertices when u is removed (including u itself)
                freed = nu[blocked[nu] == 1]
                if len(freed) < 2:
                    continue
                # Find any pair (w1, w2) in freed that are non-adjacent in C_7^{boxtimes d}
                fc = coords[freed]
                # Pairwise Lee distance > 1 check
                m = len(freed)
                found_pair: tuple[int, int] | None = None
                for i in range(m - 1):
                    diff = np.abs(fc[i] - fc[i + 1 :])
                    lee = np.minimum(diff, 7 - diff)
                    non_adj = np.any(lee > 1, axis=1)
                    if np.any(non_adj):
                        j = i + 1 + int(np.argmax(non_adj))
                        found_pair = (int(freed[i]), int(freed[j]))
                        break
                if found_pair is not None:
                    w1, w2 = found_pair
                    sel_set.remove(u)
                    blocked[nu] -= 1
                    sel_set.add(w1)
                    blocked[nbrs[w1]] += 1
                    sel_set.add(w2)
                    blocked[nbrs[w2]] += 1
                    # Restore strict maximality if any other vertex became unblocked
                    zeros = np.flatnonzero(blocked == 0)
                    if len(zeros) > 0:
                        rng.shuffle(zeros)
                        for z in zeros:
                            zi = int(z)
                            if blocked[zi] == 0:
                                sel_set.add(zi)
                                blocked[nbrs[zi]] += 1
                    swaps += 1
                    improved = True
                    break
            if not improved:
                break
        return np.array(sorted(sel_set), dtype=np.int32), blocked, swaps

    def verify_mis(self, verts: np.ndarray, blocked: np.ndarray) -> None:
        """Exact verification of zero-conflict independence and strict maximality."""
        assert len(verts) == len(set(int(x) for x in verts)), "Duplicate vertex"
        assert int(np.min(blocked)) >= 1, "Not maximal: unblocked vertex remains"
        assert np.all(blocked[verts] == 1), "Conflict detected via blocked array"

    def exact_additive_energy_subset(self, sub_coords: np.ndarray) -> int:
        """Exact additive energy E_+(S) = sum_{a+b=c+e in S} 1 in Z_7^d."""
        k = sub_coords.shape[0]
        if k == 1:
            return 1
        if k == 2:
            # In Z_7^d (odd prime 7), 2a != 2b for a != b, so counts are {1,2,1} -> 6.
            return 6
        if k == 3:
            # Counts are {1,1,1,2,2,2} (15) unless there is a 3-AP (at most one in Z_7^d -> 19).
            a, b, c = sub_coords[0], sub_coords[1], sub_coords[2]
            if (
                np.all((2 * a) % 7 == (b + c) % 7)
                or np.all((2 * b) % 7 == (a + c) % 7)
                or np.all((2 * c) % 7 == (a + b) % 7)
            ):
                return 19
            return 15
        if k <= 45:
            s = (sub_coords[:, None, :].astype(np.int16) + sub_coords[None, :, :].astype(np.int16)) % 7
            codes = np.tensordot(s, self.powers, axes=([2], [0])).ravel()
            _, cnts = np.unique(codes, return_counts=True)
            return int(np.sum(cnts.astype(np.int64) ** 2))
        ind = np.zeros(self.shape, dtype=np.float64)
        ind[tuple(sub_coords.T)] = 1.0
        fh = np.fft.fftn(ind)
        return int(round(float(np.sum(np.abs(fh) ** 4) / self.N)))

    def compute_u3_exact(self, pts: np.ndarray, E_add_self: int) -> int:
        """Exact Gowers U^3 raw sum: sum_{h in Z_7^d} E_+(I cap (I - h))."""
        m = pts.shape[0]
        if m == 0:
            return 0
        # For each ordered pair (i, j) with i != j, h = (pts[i] - pts[j]) mod 7 puts i in S_h = I cap (I + h).
        # Since pts are distinct, each i appears at most once per h.
        p16 = pts.astype(np.int16)
        diffs = (p16[:, None, :] - p16[None, :, :]) % 7
        codes = np.tensordot(diffs, self.powers, axes=([2], [0]))  # (m, m)
        row_idx = np.broadcast_to(np.arange(m, dtype=np.int32)[:, None], (m, m))
        flat_codes = codes.ravel()
        flat_rows = row_idx.ravel()
        # Exclude h = 0 (diagonal i == j), accounted for by E_add_self.
        nz_mask = flat_codes != 0
        flat_codes = flat_codes[nz_mask]
        flat_rows = flat_rows[nz_mask]
        order = np.argsort(flat_codes, kind="quicksort")
        sc = flat_codes[order]
        sr = flat_rows[order]
        # Find group boundaries
        splits = np.flatnonzero(sc[1:] != sc[:-1]) + 1
        starts = np.concatenate(([0], splits))
        ends = np.concatenate((splits, [len(sc)]))
        total = E_add_self
        # Fast path for k=1, k=2, k=3 counts without slicing
        sizes = ends - starts
        total += int(np.sum(sizes == 1)) * 1
        total += int(np.sum(sizes == 2)) * 6
        for idx in np.flatnonzero(sizes >= 3):
            s0, s1 = int(starts[idx]), int(ends[idx])
            total += self.exact_additive_energy_subset(p16[sr[s0:s1]])
        return total

    def compute_u3_fft_bruteforce(self, ind: np.ndarray) -> float:
        """Reference FFT-based U^3 (matches probe_additive.py lines 79-86) for self-test."""
        total = 0.0
        axes = tuple(range(self.d))
        for shift in np.ndindex(self.shape):
            shifted = np.roll(ind, shift=[-c for c in shift], axis=axes)
            g = ind * shifted
            if np.any(g):
                ghat = np.fft.fftn(g)
                total += float(np.sum(np.abs(ghat) ** 4) / self.N)
        return total

    def measure_set(self, verts: np.ndarray, is_independent: bool) -> dict[str, Any]:
        """Compute all structural, Fourier, additive-energy, Gowers U^3, and B_0 metrics."""
        M = int(len(verts))
        pts = self.coords[verts]
        ind = np.zeros(self.shape, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        fhat = np.fft.fftn(ind)
        mag = np.abs(fhat)
        mag2 = mag**2
        xhat_mag = mag / M

        tot_nz = float(np.sum(mag2[self.nz]))
        b0_nz = float(np.sum(mag2[self.mask_b0_nz]))
        b1 = float(np.sum(mag2[self.mask_b1]))
        b1_3 = float(np.sum(mag2[self.mask_b1_3]))

        max_xhat = float(np.max(xhat_mag[self.nz]))
        max_xhat_raw = float(np.max(mag[self.nz]))
        max_xhat_b0 = float(np.max(xhat_mag[self.mask_b0_nz]))
        heavy_b1_gt05 = int(np.sum(self.mask_b1 & (xhat_mag > 0.5)))
        heavy_b1_gt03 = int(np.sum(self.mask_b1 & (xhat_mag > 0.3)))

        E_add_f = float(np.sum(mag2**2) / self.N)
        E_add = int(round(E_add_f))
        assert abs(E_add_f - E_add) < 1e-4, f"Non-integer E_add: {E_add_f}"
        E_add_ratio = E_add / (M**3)

        U3_raw = self.compute_u3_exact(pts, E_add)
        U3_ratio = U3_raw / (M**4)

        b0_lovasz_deficit = 1.0 - M / (VARTHETA_C7**self.d)
        b0_lovasz_weighted_energy = float(
            np.sum(self.lam_b0 * mag2[self.mask_b0_nz]) / (self.N * M)
        )
        if is_independent:
            assert abs(b0_lovasz_weighted_energy - b0_lovasz_deficit) < 1e-9, (
                f"Lovasz identity mismatch: {b0_lovasz_weighted_energy} vs {b0_lovasz_deficit}"
            )

        # exp123 B_0 leakage from h_{B>=1}^2 vs zero-phase |h_{B>=1}|^2 control
        h_phys = np.real(np.fft.ifftn(fhat * self.mask_bge1))
        h2_mag2 = np.abs(np.fft.fftn(h_phys**2)) ** 2
        b0_leak_h2 = float(np.sum(h2_mag2[self.mask_b0_nz]) / np.sum(h2_mag2[self.nz]))

        ha_phys = np.real(np.fft.ifftn(mag * self.mask_bge1))
        ha2_mag2 = np.abs(np.fft.fftn(ha_phys**2)) ** 2
        b0_leak_abs2 = float(np.sum(ha2_mag2[self.mask_b0_nz]) / np.sum(ha2_mag2[self.nz]))
        b0_phase_suppression = b0_leak_abs2 / b0_leak_h2 if b0_leak_h2 > 0 else float("inf")

        conflicts = 0 if is_independent else self.count_conflicts(verts)

        return {
            "size": M,
            "rate": M ** (1.0 / self.d),
            "ratio_to_vartheta": M / (VARTHETA_C7**self.d),
            "conflicts": conflicts,
            "max_xhat": max_xhat,
            "max_xhat_raw": max_xhat_raw,
            "max_xhat_b0": max_xhat_b0,
            "heavy_b1_gt05": heavy_b1_gt05,
            "heavy_b1_gt03": heavy_b1_gt03,
            "E_add": E_add,
            "E_add_ratio": E_add_ratio,
            "E_add_per_dim": E_add_ratio ** (1.0 / self.d),
            "U3_raw": U3_raw,
            "U3_ratio": U3_ratio,
            "U3_per_dim": U3_ratio ** (1.0 / self.d),
            "b1_share_nz": b1 / tot_nz,
            "b1_3_share_nz": b1_3 / tot_nz,
            "b0_share_nz": b0_nz / tot_nz,
            "b0_lovasz_deficit": b0_lovasz_deficit,
            "b0_lovasz_weighted_energy": b0_lovasz_weighted_energy,
            "b0_leak_h2": b0_leak_h2,
            "b0_leak_abs2": b0_leak_abs2,
            "b0_phase_suppression": b0_phase_suppression,
        }


def summarize(rows: list[dict[str, Any]], keys: list[str]) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    for k in keys:
        vals = np.array([float(r[k]) for r in rows], dtype=np.float64)
        out[k] = {
            "mean": float(np.mean(vals)),
            "std": float(np.std(vals, ddof=0)),
            "min": float(np.min(vals)),
            "median": float(np.median(vals)),
            "max": float(np.max(vals)),
        }
    return out


def run_selftests(ctx1: C7PowerContext, ctx3: C7PowerContext) -> dict[str, Any]:
    # 1. C_7^1 exact {0,2,4}: E_add/M^3 = 19/27, U^3/M^4 = 33/81
    m1 = ctx1.measure_set(np.array([0, 2, 4], dtype=np.int32), is_independent=True)
    assert abs(m1["E_add_ratio"] - 19.0 / 27.0) < 1e-12
    assert abs(m1["U3_ratio"] - 33.0 / 81.0) < 1e-12
    assert m1["b0_lovasz_deficit"] >= 0.0

    # 2. Cross-check fast exact U^3 against brute-force FFT U^3 on a random d=3 MIS
    rng = np.random.default_rng(12345)
    v3, b3 = ctx3.greedy_random_mis(rng)
    ctx3.verify_mis(v3, b3)
    m3 = ctx3.measure_set(v3, is_independent=True)
    ind3 = np.zeros(ctx3.shape, dtype=np.float64)
    ind3[tuple(ctx3.coords[v3].T)] = 1.0
    u3_fft = ctx3.compute_u3_fft_bruteforce(ind3)
    u3_diff = abs(m3["U3_raw"] - u3_fft)
    assert u3_diff < 1e-6, f"U3 mismatch: exact={m3['U3_raw']} fft={u3_fft}"

    return {
        "c7_d1_024_E_add_ratio": m1["E_add_ratio"],
        "c7_d1_024_U3_ratio": m1["U3_ratio"],
        "c7_d1_024_b0_share_nz": m1["b0_share_nz"],
        "c7_d1_024_b1_share_nz": m1["b1_share_nz"],
        "c7_d3_u3_exact_vs_fft_abs_diff": u3_diff,
        "c7_d3_selftest_mis_size": m3["size"],
        "status": "PASS",
    }


def find_repo_root() -> Path:
    cur = Path(__file__).resolve().parent
    for parent in [cur, *cur.parents]:
        if (parent / "ShannonC7").is_dir() and (parent / "research").is_dir():
            return parent
    raise RuntimeError("Could not locate repository root")


def load_reference_vertices(repo_root: Path, rel_path: str, ctx: C7PowerContext) -> np.ndarray:
    with open(repo_root / rel_path, encoding="utf-8") as fh:
        data = json.load(fh)
    pts = np.asarray(data["vertices"], dtype=np.int32)
    assert pts.shape[1] == ctx.d
    codes = np.tensordot(pts, ctx.powers, axes=([1], [0])).astype(np.int32)
    return codes


def main() -> int:
    t0 = time.perf_counter()
    repo_root = find_repo_root()
    out_dir = Path(__file__).resolve().parent
    rng = np.random.default_rng(SEED)

    ctx1 = C7PowerContext(1)
    ctx3 = C7PowerContext(3)
    selftest = run_selftests(ctx1, ctx3)

    contexts = {3: ctx3, 4: C7PowerContext(4), 5: C7PowerContext(5)}
    dimensions: dict[str, Any] = {}

    for d in (3, 4, 5):
        td = time.perf_counter()
        ctx = contexts[d]
        n_trials = TRIAL_COUNTS[d]
        rec_size = RECORD_SIZES[d]

        rmis_rows: list[dict[str, Any]] = []
        ls_rows: list[dict[str, Any]] = []
        ls_extra: list[dict[str, float]] = []

        for _ in range(n_trials):
            v_r, b_r = ctx.greedy_random_mis(rng)
            ctx.verify_mis(v_r, b_r)
            mr = ctx.measure_set(v_r, is_independent=True)
            rmis_rows.append(mr)

            v_l, b_l, swaps = ctx.local_search_1_to_2(v_r, b_r, rng)
            ctx.verify_mis(v_l, b_l)
            ml = ctx.measure_set(v_l, is_independent=True)
            ml["ls_swaps_accepted"] = swaps
            ml["gain_over_rmis"] = ml["size"] - mr["size"]
            ls_rows.append(ml)
            ls_extra.append({"ls_swaps_accepted": swaps, "gain_over_rmis": ml["size"] - mr["size"]})

        # G0 uniform random ghosts: size-matched to mean(|I|_ls_mis) and to record size
        m_ls_matched = int(round(float(np.mean([r["size"] for r in ls_rows]))))
        g0_ls_rows: list[dict[str, Any]] = []
        g0_rec_rows: list[dict[str, Any]] = []
        for _ in range(n_trials):
            v_g1 = rng.choice(ctx.N, size=m_ls_matched, replace=False).astype(np.int32)
            g0_ls_rows.append(ctx.measure_set(v_g1, is_independent=False))
            v_g2 = rng.choice(ctx.N, size=rec_size, replace=False).astype(np.int32)
            g0_rec_rows.append(ctx.measure_set(v_g2, is_independent=False))

        # Optional exact read-only staged record reference
        ref_metrics = None
        if d in RECORD_FILES:
            ref_verts = load_reference_vertices(repo_root, RECORD_FILES[d], ctx)
            assert ctx.count_conflicts(ref_verts) == 0, f"Reference {RECORD_FILES[d]} has conflicts"
            ref_metrics = ctx.measure_set(ref_verts, is_independent=True)
            ref_metrics["source_file"] = RECORD_FILES[d]

        # Key separation checks: record vs nulls (when reference exists)
        dt = time.perf_counter() - td
        dimensions[f"d{d}"] = {
            "d": d,
            "N": ctx.N,
            "n_trials": n_trials,
            "vartheta_pow_d": VARTHETA_C7**d,
            "floor_vartheta_pow_d": int(math.floor(VARTHETA_C7**d)),
            "zero_phase_b0_theory_5_7_pow_d": (5.0 / 7.0) ** d,
            "record_size_target": rec_size,
            "g0_ls_matched_size": m_ls_matched,
            "elapsed_sec": round(dt, 3),
            "rmis": summarize(rmis_rows, METRIC_KEYS),
            "ls_mis": summarize(ls_rows, METRIC_KEYS + ["ls_swaps_accepted", "gain_over_rmis"]),
            "g0_matched_ls": summarize(g0_ls_rows, METRIC_KEYS),
            "g0_matched_record": summarize(g0_rec_rows, METRIC_KEYS),
            "reference_record": ref_metrics,
        }
        print(
            f"[d={d}] N={ctx.N} trials={n_trials} ({dt:.2f}s) | "
            f"RMIS |I|={dimensions[f'd{d}']['rmis']['size']['mean']:.2f}±{dimensions[f'd{d}']['rmis']['size']['std']:.2f} "
            f"(max {int(dimensions[f'd{d}']['rmis']['size']['max'])}) | "
            f"LS-MIS |I|={dimensions[f'd{d}']['ls_mis']['size']['mean']:.2f}±{dimensions[f'd{d}']['ls_mis']['size']['std']:.2f} "
            f"(max {int(dimensions[f'd{d}']['ls_mis']['size']['max'])}) | "
            f"G0@{rec_size} conflicts={dimensions[f'd{d}']['g0_matched_record']['conflicts']['mean']:.1f}",
            flush=True,
        )

    result = {
        "agent": "p4_w21",
        "pod": "pod4_witness",
        "task": "Random-MIS, 1->2 local-search MIS, and G0 uniform random-ghost null baselines on C_7^{boxtimes d} (d=3,4,5)",
        "status": "numerical",
        "seed": SEED,
        "std_convention": "population (ddof=0)",
        "total_elapsed_sec": round(time.perf_counter() - t0, 3),
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "rho_2cos_pi_7": RHO,
            "e_lov": E_LOV,
        },
        "metric_definitions": {
            "max_xhat": "max_{chi != 0} |fhat(chi)| / |I| (matches E2 convention)",
            "E_add": "sum_{a+b=c+e in I} 1 (exact integer); E_add_ratio = E_add / |I|^3",
            "U3_raw": "sum_{h in Z_7^d} E_+(I cap (I - h)) (exact integer, matches probe_additive.py); U3_ratio = U3_raw / |I|^4",
            "b": "number of coordinates chi_j in {3, 4} (Lovasz zero-eigenvalue modes)",
            "b1_share_nz": "sum_{b(chi)==1} |fhat(chi)|^2 / sum_{chi != 0} |fhat(chi)|^2",
            "b0_share_nz": "sum_{b(chi)==0, chi != 0} |fhat(chi)|^2 / sum_{chi != 0} |fhat(chi)|^2",
            "b0_lovasz_deficit": "1 - |I| / vartheta(C_7)^d (equals (1/(N|I|)) sum_{B_0} lambda(chi)|fhat(chi)|^2 for any zero-conflict IS)",
            "b0_leak_h2": "exp123: sum_{B_0} |(h_{B>=1}^2)hat|^2 / sum_{chi != 0} |(h_{B>=1}^2)hat|^2",
            "b0_leak_abs2": "zero-phase control: sum_{B_0} |(|h_{B>=1}|^2)hat|^2 / sum_{chi != 0} |(|h_{B>=1}|^2)hat|^2 (~ (5/7)^d)",
            "b0_phase_suppression": "b0_leak_abs2 / b0_leak_h2",
        },
        "selftest": selftest,
        "dimensions": dimensions,
    }

    out_path = out_dir / "output.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
    print(f"Wrote {out_path} in {result['total_elapsed_sec']:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
