#!/usr/bin/env python3
"""Move 154 Team Door 4 — Workstream B (`ml-primal-rl`):
P3-Repaired (`TreeMERA-Implicit`): True Dyadic Binary-Tree Renormalization +
Permutohedral Phason Scaling-Depth Neural Implicit Generator f_theta(x_1, ..., x_n).

Mandatory `#127` / `#128` specifications enforced:
1. Mode 3A DROPPED (S_n invariance causes massive ties -> B90 lexicographic trap).
2. Mode 3B (`TreeMERA-Implicit`) uses a true dyadic binary-tree RG merge hierarchy
   of scaling depth T(n) = ceil(log2(n)) + 1 (disjoint sibling pairs at scale 0,
   4-blocks at scale 1, 8-blocks at scale 2, ..., up to global root + global
   coherent phase-product readout — escaping `seat_psiC` Theorem C fixed-range
   caps!) paired with an explicit Permutohedral A_{n-1}^* / Golden-Ratio Phason
   tie-breaking head (`assert unique_scores / q^n > 0.99` at EVERY dimension!).
3. Compact <= 400 total parameters (exact 341 params, `assert n_params <= 400`).
4. Identical architecture & RG sparsity prior across C_5 and C_7 (zero special-casing):
   - Mandatory C_5 calibration: trained ONLY on d in {2, 3}, evaluated STRICTLY
     ZERO-SHOT on d = 4 (MUST hit exact 25 = 5^2!) and d = 5, 6.
   - Live C_7 training: trained ONLY on d in {3, 4, 5} (Regime A pure black-box ES
     AND Regime B d<=5 supervised-distilled -> ES), evaluated STRICTLY ZERO-SHOT on
     held-out d = 6 (117,649v) and d = 7 (823,543v) against 100-seed random-greedy
     MIS baselines AND product baselines (1,101 / 3,670).
5. Zero-trust exact independent Python 0-conflict / 0-duplicate verification on
   every saved code; full params + raw coordinates saved to data/d4_p3_results.json.
6. Hardware safety: CUDA_VISIBLE_DEVICES="", <= 4T, <= 1.5 GiB RSS, mandatory
   `free -g >= 6 GiB` pre-launch guard, C++ `.so` cleaned in `try/finally`.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")

import numpy as np
import torch

torch.set_num_threads(4)

PHI_GOLDEN = (math.sqrt(5.0) - 1.0) / 2.0
VART_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VART_C5 = math.sqrt(5.0)


def find_repo_root() -> Path:
    for p in [Path(__file__).resolve(), Path.cwd().resolve(), Path("/home/callard/shannon")]:
        for anc in [p, *p.parents]:
            if (anc / "lakefile.toml").exists():
                return anc
    raise FileNotFoundError("Could not locate repo root (lakefile.toml)")


REPO_ROOT = find_repo_root()
CAMPAIGN_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2027-01-02_move154-three-door-invention-teams"
)
SCRATCH_DIR = Path(
    os.environ.get(
        "D4_P23_SCRATCH",
        str(REPO_ROOT / "scratch/move154_d4/primal_p23"),
    )
)


def check_free_ram_gib(min_gib: int = 6) -> float:
    if sys.platform.startswith("linux"):
        out = subprocess.check_output(["free", "-g"], text=True)
        for line in out.splitlines():
            if line.startswith("Mem:"):
                avail = int(line.split()[-1])
                print(f"[RAM guard] free -g available: {avail} GiB (min {min_gib} GiB)", flush=True)
                if avail < min_gib:
                    raise RuntimeError(f"Insufficient RAM: {avail} GiB < {min_gib} GiB")
                return float(avail)
    return -1.0


def peak_rss_mb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return (r / (1024.0 * 1024.0)) if sys.platform == "darwin" else (r / 1024.0)


# =============================================================================
# C++17 Priority-MIS Decoder & 100-Seed Random-MIS Baseline (OpenMP <= 4T)
# =============================================================================
CPP_SOURCE = r"""
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <vector>
#include <omp.h>

namespace {

inline void mark_neighbors(int q, int d, const int* powers, const int* coords,
                           int dim_idx, int cur_v, uint8_t* blocked) {
    if (dim_idx == d) {
        blocked[cur_v] = 1;
        return;
    }
    int c = coords[dim_idx];
    int p = powers[dim_idx];
    int cm = (c == 0) ? (q - 1) : (c - 1);
    int cp = (c == q - 1) ? 0 : (c + 1);
    mark_neighbors(q, d, powers, coords, dim_idx + 1, cur_v + cm * p, blocked);
    mark_neighbors(q, d, powers, coords, dim_idx + 1, cur_v + c  * p, blocked);
    mark_neighbors(q, d, powers, coords, dim_idx + 1, cur_v + cp * p, blocked);
}

int decode_single_mis(int q, int d, int n_verts, const float* scores,
                      std::vector<int>& order, std::vector<uint8_t>& blocked,
                      int* out_verts, int max_out) {
    int powers[12];
    int p = 1;
    for (int j = d - 1; j >= 0; --j) {
        powers[j] = p;
        p *= q;
    }
    order.resize(n_verts);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        float sa = scores[a], sb = scores[b];
        if (sa != sb) return sa > sb;
        return a < b;
    });
    blocked.assign(n_verts, 0);
    int coords[12];
    int count = 0;
    for (int idx = 0; idx < n_verts; ++idx) {
        int v = order[idx];
        if (blocked[v]) continue;
        if (out_verts != nullptr && count < max_out) {
            out_verts[count] = v;
        }
        ++count;
        int tmp = v;
        for (int j = d - 1; j >= 0; --j) {
            coords[j] = tmp % q;
            tmp /= q;
        }
        mark_neighbors(q, d, powers, coords, 0, 0, blocked.data());
    }
    return count;
}

inline uint64_t splitmix64(uint64_t& x) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

} // namespace

extern "C" {

void eval_priority_mis_batch(int q, int d, int n_verts, int batch,
                             const float* scores, int* out_sizes, int n_threads) {
    #pragma omp parallel num_threads(n_threads)
    {
        std::vector<int> order;
        std::vector<uint8_t> blocked;
        #pragma omp for schedule(dynamic, 1)
        for (int b = 0; b < batch; ++b) {
            out_sizes[b] = decode_single_mis(
                q, d, n_verts, scores + (size_t)b * (size_t)n_verts,
                order, blocked, nullptr, 0
            );
        }
    }
}

int decode_priority_mis_single(int q, int d, int n_verts, const float* scores,
                               int* out_verts, int max_out) {
    std::vector<int> order;
    std::vector<uint8_t> blocked;
    return decode_single_mis(q, d, n_verts, scores, order, blocked, out_verts, max_out);
}

void eval_random_mis_baseline(int q, int d, int n_verts, int n_seeds,
                              uint64_t base_seed, int* out_sizes, int n_threads) {
    #pragma omp parallel num_threads(n_threads)
    {
        std::vector<int> order(n_verts);
        std::vector<uint8_t> blocked(n_verts);
        int powers[12];
        int p = 1;
        for (int j = d - 1; j >= 0; --j) {
            powers[j] = p;
            p *= q;
        }
        int coords[12];
        #pragma omp for schedule(dynamic, 1)
        for (int s = 0; s < n_seeds; ++s) {
            uint64_t st = base_seed + (uint64_t)s * 0x9e3779b97f4a7c15ULL + 17ULL;
            std::iota(order.begin(), order.end(), 0);
            for (int i = n_verts - 1; i > 0; --i) {
                uint64_t r = splitmix64(st) % (uint64_t)(i + 1);
                std::swap(order[i], order[(int)r]);
            }
            std::fill(blocked.begin(), blocked.end(), 0);
            int count = 0;
            for (int idx = 0; idx < n_verts; ++idx) {
                int v = order[idx];
                if (blocked[v]) continue;
                ++count;
                int tmp = v;
                for (int j = d - 1; j >= 0; --j) {
                    coords[j] = tmp % q;
                    tmp /= q;
                }
                mark_neighbors(q, d, powers, coords, 0, 0, blocked.data());
            }
            out_sizes[s] = count;
        }
    }
}

} // extern "C"
"""


class FastMISDecoder:
    def __init__(self, scratch_dir: Path, n_threads: int = 4):
        self.scratch_dir = scratch_dir
        self.n_threads = n_threads
        self.cpp_path = scratch_dir / f"p3_mis_helper_{os.getpid()}.cpp"
        self.so_path = scratch_dir / f"lib_p3_mis_{os.getpid()}.so"
        self.lib = None

    def compile(self) -> None:
        self.scratch_dir.mkdir(parents=True, exist_ok=True)
        self.cpp_path.write_text(CPP_SOURCE)
        cmd = [
            "g++", "-O3", "-std=c++17", "-shared", "-fPIC", "-fopenmp", "-march=native",
            str(self.cpp_path), "-o", str(self.so_path),
        ]
        subprocess.run(cmd, check=True)
        lib = ctypes.CDLL(str(self.so_path))
        lib.eval_priority_mis_batch.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ]
        lib.decode_priority_mis_single.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ]
        lib.decode_priority_mis_single.restype = ctypes.c_int
        lib.eval_random_mis_baseline.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.c_uint64, ctypes.POINTER(ctypes.c_int), ctypes.c_int,
        ]
        self.lib = lib

    def cleanup(self) -> None:
        for p in (self.cpp_path, self.so_path):
            try:
                if p.exists():
                    p.unlink()
            except OSError:
                pass

    def eval_batch(self, q: int, d: int, scores_2d: np.ndarray) -> np.ndarray:
        assert scores_2d.dtype == np.float32 and scores_2d.flags["C_CONTIGUOUS"]
        batch, n_verts = scores_2d.shape
        out = np.zeros(batch, dtype=np.int32)
        self.lib.eval_priority_mis_batch(
            q, d, n_verts, batch,
            scores_2d.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            self.n_threads,
        )
        return out

    def decode_single(self, q: int, d: int, scores_1d: np.ndarray) -> np.ndarray:
        assert scores_1d.dtype == np.float32 and scores_1d.flags["C_CONTIGUOUS"]
        n_verts = scores_1d.shape[0]
        max_out = min(n_verts, int((q / 2.0) ** d) + 100)
        buf = np.zeros(max_out, dtype=np.int32)
        cnt = self.lib.decode_priority_mis_single(
            q, d, n_verts,
            scores_1d.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            buf.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            max_out,
        )
        return buf[:cnt].copy()

    def random_baseline(self, q: int, d: int, n_seeds: int = 100, base_seed: int = 20270102) -> np.ndarray:
        n_verts = q**d
        out = np.zeros(n_seeds, dtype=np.int32)
        self.lib.eval_random_mis_baseline(
            q, d, n_verts, n_seeds, ctypes.c_uint64(base_seed),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), self.n_threads,
        )
        return out


# =============================================================================
# Mode 3B TreeMERA-Implicit: 341 Params (<= 400), Depth T(n) = ceil(log2 n) + 1
# =============================================================================
def build_coord_bundle(
    q: int, d: int, chunk_start: int = 0, chunk_end: int | None = None
) -> tuple[torch.Tensor, torch.Tensor]:
    """Build (B, d, 6) chiral cycle Fourier tensor + (B,) Permutohedral/Phason tie-breaker."""
    n_verts = q**d
    if chunk_end is None:
        chunk_end = n_verts
    idx = np.arange(chunk_start, chunk_end, dtype=np.int64)
    B = len(idx)
    coords = np.zeros((B, d), dtype=np.int64)
    tmp = idx.copy()
    for j in range(d - 1, -1, -1):
        coords[:, j] = tmp % q
        tmp //= q

    feats = np.zeros((B, d, 6), dtype=np.float32)
    ang = (2.0 * math.pi / float(q)) * coords.astype(np.float64)
    c1, s1 = np.cos(ang), np.sin(ang)
    c2, s2 = np.cos(2.0 * ang), np.sin(2.0 * ang)
    feats[:, :, 0] = c1.astype(np.float32)
    feats[:, :, 1] = s1.astype(np.float32)
    feats[:, :, 2] = c2.astype(np.float32)
    feats[:, :, 3] = s2.astype(np.float32)
    if q >= 7:
        feats[:, :, 4] = np.cos(3.0 * ang).astype(np.float32)
        feats[:, :, 5] = np.sin(3.0 * ang).astype(np.float32)

    # Permutohedral A_{d-1}^* / Golden-Ratio irrational phason coordinate tie-breaker
    # Breaks ALL S_d and Z_d symmetries cleanly (unique_scores / q^d == 1.0)
    sym_val = s1 + 0.43 * c2 + 0.19 * c1
    jf = np.arange(d, dtype=np.float64)
    ph_w = (
        np.cos(2.0 * math.pi * PHI_GOLDEN * (jf + 1.0))
        + 0.6180339887 * np.sin(2.0 * math.pi * math.sqrt(2.0) * (jf + 1.0))
        + 0.3141592653 * ((jf + 0.5) / float(d) - 0.5)
    )
    phason_tie = ((sym_val * ph_w[None, :]).sum(axis=1) / float(d)).astype(np.float32)
    return torch.from_numpy(feats), torch.from_numpy(phason_tie)


def scaling_depth(n: int) -> int:
    return int(math.ceil(math.log2(max(2, n)))) + 1


class TreeMERAImplicit(torch.nn.Module):
    """True Binary-Tree Renormalization Group (MERA) + Global Phase-Product Implicit Field.

    At scale t = 0: disjoint sibling pairs (0,1), (2,3), (4,5), ... merge via a shared
      complex-bilinear RG cell (exact modular congruence detector!). Any odd tail carries up.
    At scale t >= 1: disjoint 4-blocks, 8-blocks, ... merge up to a single global root
      in T(n) = ceil(log2(n)) + 1 stages!
    Global all-n phase-product readout cos/sin(sum_j alpha_j) + root potential allow
      non-local all-n slack pooling (breaking seat_psiC Thm C bounded-complexity caps).

    Exact parameter count (H = 8):
      W_leaf (6*8) + b_leaf (8)   = 56
      w_leaf (8)                  = 8
      W_m1 (20*8) + b_m1 (8)      = 168
      W_m2 (8*8) + b_m2 (8)       = 72
      w_pair (8)                  = 8
      w_hi (8) + g_hi (1)         = 9
      w_root (8) + g_root (1)     = 9
      w_a (8) + c_phase (2) + g_phase (1) = 11
      TOTAL = 341 <= 400 params!
    """

    def __init__(self, hidden: int = 8):
        super().__init__()
        self.hidden = hidden
        self.W_leaf = torch.nn.Parameter(torch.empty(6, hidden))
        self.b_leaf = torch.nn.Parameter(torch.zeros(hidden))
        self.w_leaf = torch.nn.Parameter(torch.empty(hidden))
        self.W_m1 = torch.nn.Parameter(torch.empty(2 * hidden + 4, hidden))
        self.b_m1 = torch.nn.Parameter(torch.zeros(hidden))
        self.W_m2 = torch.nn.Parameter(torch.empty(hidden, hidden))
        self.b_m2 = torch.nn.Parameter(torch.zeros(hidden))
        self.w_pair = torch.nn.Parameter(torch.empty(hidden))
        self.w_hi = torch.nn.Parameter(torch.empty(hidden))
        self.g_hi = torch.nn.Parameter(torch.tensor([0.15], dtype=torch.float32))
        self.w_root = torch.nn.Parameter(torch.empty(hidden))
        self.g_root = torch.nn.Parameter(torch.tensor([0.15], dtype=torch.float32))
        self.w_a = torch.nn.Parameter(torch.empty(hidden))
        self.c_phase = torch.nn.Parameter(torch.tensor([0.5, 0.5], dtype=torch.float32))
        self.g_phase = torch.nn.Parameter(torch.tensor([0.15], dtype=torch.float32))
        self.reset_parameters(seed=42)
        assert self.num_params() <= 400, f"Params {self.num_params()} > 400!"

    def reset_parameters(self, seed: int = 42) -> None:
        g = torch.Generator().manual_seed(seed)
        torch.nn.init.normal_(self.W_leaf, 0.0, 0.6, generator=g)
        torch.nn.init.zeros_(self.b_leaf)
        torch.nn.init.normal_(self.w_leaf, 0.0, 0.4, generator=g)
        torch.nn.init.normal_(self.W_m1, 0.0, 0.4, generator=g)
        torch.nn.init.zeros_(self.b_m1)
        torch.nn.init.normal_(self.W_m2, 0.0, 0.4, generator=g)
        torch.nn.init.zeros_(self.b_m2)
        torch.nn.init.normal_(self.w_pair, 0.0, 0.6, generator=g)
        torch.nn.init.normal_(self.w_hi, 0.0, 0.4, generator=g)
        self.g_hi.data.fill_(0.15)
        torch.nn.init.normal_(self.w_root, 0.0, 0.4, generator=g)
        self.g_root.data.fill_(0.15)
        torch.nn.init.normal_(self.w_a, 0.0, 0.7, generator=g)
        self.c_phase.data.copy_(torch.tensor([0.5, 0.5]))
        self.g_phase.data.fill_(0.15)

    def num_params(self) -> int:
        return sum(p.numel() for p in self.parameters())

    def rg_gate_penalty(self) -> float:
        """Dimension-independent RG simplicity prior: prefer lower scales unless higher scales gain rate."""
        return float((self.g_hi**2 + self.g_root**2 + self.g_phase**2).item())

    def get_flat_params(self) -> np.ndarray:
        return np.concatenate([p.detach().cpu().numpy().ravel() for p in self.parameters()]).astype(np.float32)

    def set_flat_params(self, vec: np.ndarray) -> None:
        offset = 0
        with torch.no_grad():
            for p in self.parameters():
                sz = p.numel()
                p.copy_(torch.from_numpy(vec[offset : offset + sz].reshape(p.shape)))
                offset += sz

    def forward(self, feats: torch.Tensor, phason_tie: torch.Tensor) -> torch.Tensor:
        """feats: (B, d, 6), phason_tie: (B,) -> scores: (B,)"""
        B, d, _ = feats.shape
        # Stage 0: Leaf embedding
        h0 = torch.tanh(feats @ self.W_leaf + self.b_leaf)  # (B, d, 8)
        # Unpaired leaf bias (important for odd d like d=3,5,7!)
        leaf_scores = torch.einsum("bdh,h->bd", h0, self.w_leaf)  # (B, d)
        score = torch.zeros(B, dtype=feats.dtype, device=feats.device)
        if d % 2 == 1:
            score = score + 0.5 * leaf_scores[:, -1]

        # Binary-tree RG merge stages t = 0 .. ceil(log2(d)) - 1 (total stages = ceil(log2 d) + 1)
        cur = h0
        n_levels = scaling_depth(d) - 1
        for level in range(n_levels):
            m = cur.shape[1]
            if m <= 1:
                break
            n_pairs = m // 2
            a = cur[:, 0 : 2 * n_pairs : 2, :]  # (B, n_pairs, 8)
            b = cur[:, 1 : 2 * n_pairs : 2, :]  # (B, n_pairs, 8)
            # Complex bilinear interference products (exact modular congruence detector!)
            p_re1 = (a[:, :, 0] * b[:, :, 2] - a[:, :, 1] * b[:, :, 3]).unsqueeze(-1)
            p_im1 = (a[:, :, 0] * b[:, :, 3] + a[:, :, 1] * b[:, :, 2]).unsqueeze(-1)
            p_re2 = (a[:, :, 4] * b[:, :, 6] - a[:, :, 5] * b[:, :, 7]).unsqueeze(-1)
            p_im2 = (a[:, :, 4] * b[:, :, 7] + a[:, :, 5] * b[:, :, 6]).unsqueeze(-1)
            cat = torch.cat([a, b, p_re1, p_im1, p_re2, p_im2], dim=-1)  # (B, n_pairs, 20)
            merged = torch.tanh(torch.tanh(cat @ self.W_m1 + self.b_m1) @ self.W_m2 + self.b_m2)

            if level == 0:
                # Scale-0 pair potential summed over all disjoint pairs (0,1), (2,3), ...
                score = score + torch.einsum("bph,h->bp", merged, self.w_pair).sum(dim=1)
            else:
                # Higher-scale RG coupling (4-blocks, 8-blocks, ...)
                score = score + self.g_hi * torch.einsum("bph,h->bp", merged, self.w_hi).sum(dim=1)

            if m % 2 == 1:
                cur = torch.cat([merged, cur[:, -1:, :]], dim=1)
            else:
                cur = merged

        # Global root potential (full all-n receptive field!)
        root = cur[:, 0, :]  # (B, 8)
        score = score + self.g_root * torch.einsum("bh,h->b", root, self.w_root)

        # Global all-n coherent phase-product interference
        phi_a = torch.einsum("bdh,h->bd", h0, self.w_a).sum(dim=1)
        score = score + self.g_phase * (self.c_phase[0] * torch.cos(phi_a) + self.c_phase[1] * torch.sin(phi_a))

        # Permutohedral / Golden-Ratio Phason symmetry breaker (strictly 1e-3 scale -> unique_frac == 1.0!)
        return score + 1e-3 * phason_tie


@torch.no_grad()
def score_all_vertices_chunked(
    model: TreeMERAImplicit,
    q: int,
    d: int,
    cached_bundle: tuple[torch.Tensor, torch.Tensor] | None = None,
    chunk_size: int = 65536,
) -> np.ndarray:
    n_verts = q**d
    if cached_bundle is not None:
        f, pt = cached_bundle
        return np.ascontiguousarray(model(f, pt).cpu().numpy(), dtype=np.float32)
    out = np.empty(n_verts, dtype=np.float32)
    for start in range(0, n_verts, chunk_size):
        end = min(n_verts, start + chunk_size)
        f, pt = build_coord_bundle(q, d, start, end)
        out[start:end] = model(f, pt).cpu().numpy()
    return np.ascontiguousarray(out, dtype=np.float32)


def verify_independent_set_exact(q: int, d: int, verts_int: list[int]) -> dict:
    n = len(verts_int)
    assert len(set(verts_int)) == n, "Duplicate vertices!"
    coords = np.zeros((n, d), dtype=np.int16)
    for i, v in enumerate(verts_int):
        assert 0 <= v < q**d
        tmp = v
        for j in range(d - 1, -1, -1):
            coords[i, j] = tmp % q
            tmp //= q
    conflicts = 0
    chunk = 512
    for i0 in range(0, n, chunk):
        c1 = coords[i0 : i0 + chunk]
        diff = np.abs(c1[:, None, :] - coords[None, :, :])
        dist = np.minimum(diff, q - diff)
        adj = np.all(dist <= 1, axis=-1)
        for k in range(len(c1)):
            adj[k, i0 + k] = False
        conflicts += int(adj.sum())
    assert conflicts == 0, f"CONFLICTS DETECTED: {conflicts}"

    spans = [int(np.bincount(coords[:, j], minlength=q).max() - np.bincount(coords[:, j], minlength=q).min()) for j in range(d)]
    vartheta = VART_C7 if q == 7 else VART_C5
    rate = float(n) ** (1.0 / d) if n > 0 else 0.0
    v_d = (vartheta**d) / float(n) - 1.0 if n > 0 else float("inf")
    return {
        "q": q, "d": d, "size": n, "conflicts": 0, "duplicates": 0,
        "rate": rate, "V_d": v_d, "axis_spans": spans, "max_span": max(spans) if spans else 0,
    }


def ints_to_coords(q: int, d: int, verts_int: list[int]) -> list[list[int]]:
    out = []
    for v in verts_int:
        row = [0] * d
        tmp = int(v)
        for j in range(d - 1, -1, -1):
            row[j] = tmp % q
            tmp //= q
        out.append(row)
    return out


def coords_to_ints(q: int, coords_list: list[tuple[int, ...]]) -> list[int]:
    out = []
    for row in coords_list:
        v = 0
        for c in row:
            v = v * q + int(c)
        out.append(v)
    return out


def build_optimal_c7_d3() -> list[tuple[int, int, int]]:
    import highspy

    q, d = 7, 3
    n = q**d
    coords = [(v // 49, (v // 7) % 7, v % 7) for v in range(n)]
    h = highspy.Highs()
    h.silent()
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", 15.0)
    h.addVars(n, np.zeros(n), np.ones(n))
    for i in range(n):
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        h.changeColCost(i, 1.0)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    for a in range(7):
        for b in range(7):
            for c in range(7):
                idxs = [
                    ((a + da) % 7) * 49 + ((b + db) % 7) * 7 + ((c + dc) % 7)
                    for da in (0, 1) for db in (0, 1) for dc in (0, 1)
                ]
                h.addRow(-highspy.kHighsInf, 1.0, len(idxs), np.array(idxs, dtype=np.int32), np.ones(len(idxs)))
    h.run()
    sol = np.array(h.getSolution().col_value)
    verts = [i for i in range(n) if sol[i] > 0.5]
    assert len(verts) == 33
    verify_independent_set_exact(7, 3, verts)
    return [coords[v] for v in verts]


def run_es_training(
    decoder: FastMISDecoder,
    q: int,
    train_dims: list[int],
    dim_weights: list[float],
    init_theta: np.ndarray,
    n_gens: int,
    pop_pairs: int,
    sigma: float,
    lr: float,
    seed: int,
    label: str,
    bundles_cache: dict[int, tuple[torch.Tensor, torch.Tensor]],
    rg_pen_weight: float = 2e-3,
) -> tuple[np.ndarray, list[dict]]:
    rng = np.random.default_rng(seed)
    model = TreeMERAImplicit()
    n_p = model.num_params()
    theta = init_theta.astype(np.float32).copy()
    vartheta = VART_C7 if q == 7 else VART_C5

    m_adam = np.zeros(n_p, dtype=np.float32)
    v_adam = np.zeros(n_p, dtype=np.float32)
    beta1, beta2, eps_a = 0.9, 0.999, 1e-8

    def eval_single_theta(th: np.ndarray) -> tuple[float, dict[int, int]]:
        model.set_flat_params(th)
        sc = 0.0
        szs = {}
        for d, w in zip(train_dims, dim_weights):
            s = score_all_vertices_chunked(model, q, d, bundles_cache[d])
            sz = int(decoder.eval_batch(q, d, s[None, :])[0])
            szs[d] = sz
            sc += w * ((float(sz) ** (1.0 / d)) / vartheta)
        sc -= rg_pen_weight * model.rg_gate_penalty()
        return sc, szs

    best_score, best_sizes = eval_single_theta(theta)
    best_theta = theta.copy()
    history: list[dict] = []
    t0 = time.time()
    print(f"  [{label}] init score={best_score:.6f} sizes={best_sizes}", flush=True)

    batch = 2 * pop_pairs
    for gen in range(1, n_gens + 1):
        eps = rng.standard_normal((pop_pairs, n_p), dtype=np.float32)
        cur_sigma = sigma * (0.35 + 0.65 * 0.5 * (1.0 + math.cos(math.pi * gen / n_gens)))
        thetas = np.empty((batch, n_p), dtype=np.float32)
        thetas[:pop_pairs] = theta[None, :] + cur_sigma * eps
        thetas[pop_pairs:] = theta[None, :] - cur_sigma * eps

        fitness = np.zeros(batch, dtype=np.float64)
        per_dim_sizes = {}
        rg_pens = np.zeros(batch, dtype=np.float64)
        for b in range(batch):
            model.set_flat_params(thetas[b])
            rg_pens[b] = model.rg_gate_penalty()
        for d, w in zip(train_dims, dim_weights):
            n_v = q**d
            scores_mat = np.empty((batch, n_v), dtype=np.float32)
            for b in range(batch):
                model.set_flat_params(thetas[b])
                scores_mat[b] = score_all_vertices_chunked(model, q, d, bundles_cache[d])
            szs = decoder.eval_batch(q, d, scores_mat)
            per_dim_sizes[d] = szs
            fitness += w * ((szs.astype(np.float64) ** (1.0 / d)) / vartheta)
        fitness -= rg_pen_weight * rg_pens

        idx_max = int(np.argmax(fitness))
        if fitness[idx_max] > best_score:
            best_score = float(fitness[idx_max])
            best_theta = thetas[idx_max].copy()
            best_sizes = {d: int(per_dim_sizes[d][idx_max]) for d in train_dims}

        ranks = np.empty(batch, dtype=np.float64)
        ranks[np.argsort(fitness)] = np.linspace(-0.5, 0.5, batch)
        adv = (ranks[:pop_pairs] - ranks[pop_pairs:]).astype(np.float32)
        grad = (adv[:, None] * eps).mean(axis=0) / cur_sigma - 2e-4 * theta

        m_adam = beta1 * m_adam + (1.0 - beta1) * grad
        v_adam = beta2 * v_adam + (1.0 - beta2) * (grad * grad)
        m_hat = m_adam / (1.0 - beta1**gen)
        v_hat = v_adam / (1.0 - beta2**gen)
        cur_lr = lr * (0.2 + 0.8 * 0.5 * (1.0 + math.cos(math.pi * gen / n_gens)))
        theta = theta + cur_lr * m_hat / (np.sqrt(v_hat) + eps_a)

        if gen in (1, 15, 30, 60, 100, n_gens) or gen % 50 == 0:
            model.set_flat_params(best_theta)
            rec = {
                "gen": gen,
                "mean_fit": round(float(fitness.mean()), 6),
                "max_fit": round(float(fitness.max()), 6),
                "best_score": round(best_score, 6),
                "best_sizes": best_sizes,
                "rg_gates": [round(float(model.g_hi.item()), 4), round(float(model.g_root.item()), 4), round(float(model.g_phase.item()), 4)],
                "elapsed_s": round(time.time() - t0, 2),
            }
            history.append(rec)
            print(
                f"  [{label}] gen={gen:3d}/{n_gens} mean={rec['mean_fit']:.5f} max={rec['max_fit']:.5f} "
                f"best={rec['best_score']:.5f} best_sizes={best_sizes} gates={rec['rg_gates']} t={rec['elapsed_s']:.1f}s",
                flush=True,
            )

    return best_theta, history


def supervised_distill(
    q: int,
    bundles_cache: dict[int, tuple[torch.Tensor, torch.Tensor]],
    targets_d: dict[int, list[int]],
    dim_weights: list[tuple[int, float]],
    seed: int = 101,
    steps: int = 350,
    lr: float = 3e-2,
    rg_pen_weight: float = 2e-2,
) -> tuple[np.ndarray, list[dict]]:
    torch.manual_seed(seed)
    model = TreeMERAImplicit()
    model.reset_parameters(seed=seed)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=5e-4)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps, eta_min=lr * 0.05)

    y_tensors = {}
    pos_weights = {}
    for d, verts in targets_d.items():
        n_v = q**d
        y = torch.zeros(n_v, dtype=torch.float32)
        y[verts] = 1.0
        y_tensors[d] = y
        pos_weights[d] = torch.tensor([(n_v - len(verts)) / max(1, len(verts))], dtype=torch.float32)

    t0 = time.time()
    hist = []
    for step in range(1, steps + 1):
        opt.zero_grad()
        total_loss = rg_pen_weight * (model.g_hi**2 + model.g_root**2 + model.g_phase**2).sum()
        for d, w in dim_weights:
            f, pt = bundles_cache[d]
            logits = model(f, pt)
            loss_d = torch.nn.functional.binary_cross_entropy_with_logits(
                logits, y_tensors[d], pos_weight=pos_weights[d]
            )
            total_loss = total_loss + w * loss_d
        total_loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()
        if step in (1, 100, 200, steps):
            rec = {
                "step": step,
                "loss": round(float(total_loss.item()), 5),
                "rg_gates": [round(float(model.g_hi.item()), 4), round(float(model.g_root.item()), 4), round(float(model.g_phase.item()), 4)],
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(f"  [q={q} supervised distill] step={step:3d}/{steps} loss={rec['loss']:.5f} gates={rec['rg_gates']} t={rec['elapsed_s']:.1f}s", flush=True)
    return model.get_flat_params(), hist


def evaluate_model_all_dims(
    decoder: FastMISDecoder,
    theta: np.ndarray,
    q: int,
    dims: list[int],
    bundles_cache: dict[int, tuple[torch.Tensor, torch.Tensor]],
    save_coords_dims: set[int],
) -> dict:
    model = TreeMERAImplicit()
    model.set_flat_params(theta)
    out = {}
    for d in dims:
        t0 = time.time()
        n_v = q**d
        scores = score_all_vertices_chunked(model, q, d, bundles_cache.get(d))
        n_unique = int(len(np.unique(scores)))
        uniq_frac = n_unique / float(n_v)
        assert uniq_frac > 0.99, (
            f"SYMMETRY TIE COLLAPSE on q={q}, d={d}: unique_scores={n_unique}/{n_v} ({uniq_frac:.5f} <= 0.99)!"
        )
        verts = decoder.decode_single(q, d, scores).tolist()
        ver = verify_independent_set_exact(q, d, verts)
        ver["unique_scores"] = n_unique
        ver["unique_frac"] = round(uniq_frac, 6)
        ver["scaling_depth_T"] = scaling_depth(d)
        ver["eval_s"] = round(time.time() - t0, 3)
        if d in save_coords_dims:
            ver["coords"] = ints_to_coords(q, d, verts)
        out[str(d)] = ver
    return out


def main() -> None:
    t_global = time.time()
    check_free_ram_gib(min_gib=6)
    decoder = FastMISDecoder(SCRATCH_DIR, n_threads=4)
    try:
        decoder.compile()
        n_params = TreeMERAImplicit().num_params()
        print(f"TreeMERAImplicit Mode 3B initialized: n_params={n_params} (<= 400 OK)", flush=True)

        # =====================================================================
        # PART 1: MANDATORY C_5 CALIBRATION (Train ONLY d=2,3 -> Zero-Shot d=4,5,6)
        # =====================================================================
        print("\n=== PART 1: C_5 Calibration (Train d=2,3 ONLY -> Zero-Shot d=4,5,6) ===", flush=True)
        c5_bundles = {d: build_coord_bundle(5, d) for d in (2, 3, 4, 5)}
        c5_rand = {}
        for d in (2, 3, 4, 5, 6):
            r = decoder.random_baseline(5, d, n_seeds=100, base_seed=5000 + d)
            c5_rand[str(d)] = {
                "mean": round(float(r.mean()), 3),
                "std": round(float(r.std()), 3),
                "min": int(r.min()),
                "max": int(r.max()),
            }
            print(f"  C_5 d={d} 100-seed random MIS: {c5_rand[str(d)]}", flush=True)

        c5_restarts = []
        best_c5_tr = -1e9
        best_c5_theta = None
        best_c5_eval = None
        best_c5_hist = None

        # Pure Black-Box ES from scratch strictly on d in {2, 3} (ZERO d>=4 exposure!)
        for seed in (11, 22, 33, 44):
            m_init = TreeMERAImplicit()
            m_init.reset_parameters(seed=seed)
            th_best, hist = run_es_training(
                decoder=decoder,
                q=5,
                train_dims=[2, 3],
                dim_weights=[0.45, 0.55],
                init_theta=m_init.get_flat_params(),
                n_gens=80,
                pop_pairs=24,
                sigma=0.16,
                lr=0.05,
                seed=1000 + seed,
                label=f"C5_ES_s{seed}",
                bundles_cache=c5_bundles,
                rg_pen_weight=2e-3,
            )
            tr_sc = hist[-1]["best_score"]
            ev = evaluate_model_all_dims(decoder, th_best, 5, [2, 3, 4, 5, 6], c5_bundles, save_coords_dims={4})
            d2, d3, d4, d5, d6 = (ev[str(k)]["size"] for k in (2, 3, 4, 5, 6))
            print(
                f"  -> C5_ES_s{seed} train(d2,d3)=({d2},{d3}) [tr_sc={tr_sc:.5f}] | "
                f"ZERO-SHOT(d4,d5,d6)=({d4},{d5},{d6}) [uniq d4={ev['4']['unique_frac']:.5f}, d6={ev['6']['unique_frac']:.5f}]",
                flush=True,
            )
            c5_restarts.append({"mode": f"pure_es_s{seed}", "train_score": tr_sc, "d2": d2, "d3": d3, "zero_shot_d4": d4, "zero_shot_d5": d5, "zero_shot_d6": d6})
            # Select strictly by training objective (zero d=4 selection bias!)
            if tr_sc > best_c5_tr:
                best_c5_tr = tr_sc
                best_c5_theta = th_best.copy()
                best_c5_eval = ev
                best_c5_hist = hist

        print(
            f"[C_5 Calibration Verdict (selected strictly by d<=3 train_score!)] "
            f"ZERO-SHOT d=4 = {best_c5_eval['4']['size']}/25, "
            f"d=5 = {best_c5_eval['5']['size']}/50, d=6 = {best_c5_eval['6']['size']}/125",
            flush=True,
        )

        # =====================================================================
        # PART 2: LIVE C_7 (Train ONLY d=3,4,5 -> STRICTLY ZERO-SHOT d=6,7)
        # =====================================================================
        print("\n=== PART 2: C_7 TreeMERA-Implicit (Train d=3,4,5 ONLY -> Zero-Shot d=6,7) ===", flush=True)
        c7_bundles_train = {d: build_coord_bundle(7, d) for d in (3, 4, 5)}

        c7_rand = {}
        for d in (3, 4, 5, 6, 7):
            t_r = time.time()
            r = decoder.random_baseline(7, d, n_seeds=100, base_seed=7000 + d)
            c7_rand[str(d)] = {
                "n_seeds": 100,
                "mean": round(float(r.mean()), 3),
                "std": round(float(r.std()), 3),
                "min": int(r.min()),
                "max": int(r.max()),
                "mean_rate": round(float(r.mean()) ** (1.0 / d), 6),
                "max_rate": round(float(r.max()) ** (1.0 / d), 6),
                "elapsed_s": round(time.time() - t_r, 2),
            }
            print(f"  C_7 d={d} 100-seed random MIS: {c7_rand[str(d)]}", flush=True)

        # Regime A: Pure Black-Box ES from scratch (strictly d=3,4,5 ONLY, same rg_pen=2e-3!)
        print("\n--- Regime A: Pure Black-Box ES from Scratch (d=3,4,5 ONLY) ---", flush=True)
        regime_a_runs = []
        best_a_score = -1e9
        best_a_theta = None
        best_a_hist = None
        for seed in (101, 202, 303):
            m_init = TreeMERAImplicit()
            m_init.reset_parameters(seed=seed)
            th_a, hist_a = run_es_training(
                decoder=decoder,
                q=7,
                train_dims=[3, 4, 5],
                dim_weights=[0.15, 0.30, 0.55],
                init_theta=m_init.get_flat_params(),
                n_gens=120,
                pop_pairs=16,
                sigma=0.16,
                lr=0.045,
                seed=7000 + seed,
                label=f"C7_RegA_s{seed}",
                bundles_cache=c7_bundles_train,
                rg_pen_weight=2e-3,
            )
            tr_sc = hist_a[-1]["best_score"]
            ev_a = evaluate_model_all_dims(decoder, th_a, 7, [3, 4, 5, 6, 7], c7_bundles_train, save_coords_dims=set())
            print(
                f"  -> RegA_s{seed} train(d3,d4,d5)=({ev_a['3']['size']},{ev_a['4']['size']},{ev_a['5']['size']}) | "
                f"ZERO-SHOT(d6,d7)=({ev_a['6']['size']},{ev_a['7']['size']}) "
                f"[rates: d6={ev_a['6']['rate']:.5f}, d7={ev_a['7']['rate']:.5f}]",
                flush=True,
            )
            regime_a_runs.append({
                "seed": seed,
                "train_score": tr_sc,
                "sizes": {str(d): ev_a[str(d)]["size"] for d in (3, 4, 5, 6, 7)},
                "rates": {str(d): round(ev_a[str(d)]["rate"], 6) for d in (3, 4, 5, 6, 7)},
            })
            if tr_sc > best_a_score:
                best_a_score = tr_sc
                best_a_theta = th_a.copy()
                best_a_hist = hist_a

        # Regime B: Supervised Distillation strictly on d=3,4,5 records -> ES Fine-Tuning on d=3,4,5 ONLY
        print("\n--- Regime B: d<=5 Supervised Distillation -> ES Fine-Tuning (d=3,4,5 ONLY) ---", flush=True)
        seeds_dir = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
        i33_coords = build_optimal_c7_d3()
        i108_coords = [
            tuple(map(int, line.split()))
            for line in (seeds_dir / "d4_M108.txt").read_text().splitlines()
            if line.strip()
        ]
        i367_coords = [
            tuple(map(int, line.split()))
            for line in (seeds_dir / "d5_M367.txt").read_text().splitlines()
            if line.strip()
        ]
        targets_d345 = {
            3: coords_to_ints(7, i33_coords),
            4: coords_to_ints(7, i108_coords),
            5: coords_to_ints(7, i367_coords),
        }
        for d_chk in (3, 4, 5):
            verify_independent_set_exact(7, d_chk, targets_d345[d_chk])

        regime_b_runs = []
        best_b_score = -1e9
        best_b_theta = None
        best_b_hist = None
        best_b_distill_hist = None
        for seed in (404, 505):
            th_sup, d_hist = supervised_distill(
                7, c7_bundles_train, targets_d345, [(3, 0.25), (4, 0.35), (5, 0.40)],
                seed=seed, steps=300, lr=2.5e-2, rg_pen_weight=1e-2,
            )
            th_b, hist_b = run_es_training(
                decoder=decoder,
                q=7,
                train_dims=[3, 4, 5],
                dim_weights=[0.15, 0.30, 0.55],
                init_theta=th_sup,
                n_gens=120,
                pop_pairs=16,
                sigma=0.10,
                lr=0.03,
                seed=8000 + seed,
                label=f"C7_RegB_s{seed}",
                bundles_cache=c7_bundles_train,
                rg_pen_weight=2e-3,
            )
            tr_sc = hist_b[-1]["best_score"]
            ev_b = evaluate_model_all_dims(decoder, th_b, 7, [3, 4, 5, 6, 7], c7_bundles_train, save_coords_dims=set())
            print(
                f"  -> RegB_s{seed} train(d3,d4,d5)=({ev_b['3']['size']},{ev_b['4']['size']},{ev_b['5']['size']}) | "
                f"ZERO-SHOT(d6,d7)=({ev_b['6']['size']},{ev_b['7']['size']}) "
                f"[rates: d6={ev_b['6']['rate']:.5f}, d7={ev_b['7']['rate']:.5f}]",
                flush=True,
            )
            regime_b_runs.append({
                "seed": seed,
                "train_score": tr_sc,
                "sizes": {str(d): ev_b[str(d)]["size"] for d in (3, 4, 5, 6, 7)},
                "rates": {str(d): round(ev_b[str(d)]["rate"], 6) for d in (3, 4, 5, 6, 7)},
            })
            if tr_sc > best_b_score:
                best_b_score = tr_sc
                best_b_theta = th_b.copy()
                best_b_hist = hist_b
                best_b_distill_hist = d_hist

        # Regime C: Unfrozen Higher-RG Multi-Scale ES (rg_pen_weight = 0.0, strictly d=3,4,5 ONLY)
        # Tests whether releasing the RG gate penalty lets TreeMERA escape the 10^k (30,100,300) basin!
        print("\n--- Regime C: Unfrozen Zero-Penalty Higher-RG ES (d=3,4,5 ONLY) ---", flush=True)
        regime_c_runs = []
        best_c_score = -1e9
        best_c_theta = None
        best_c_hist = None
        for idx_c, (mode_c, seed_c) in enumerate([("warm_from_A", 606), ("cold_high_rg", 707), ("cold_high_rg", 808)]):
            m_c = TreeMERAImplicit()
            if mode_c == "warm_from_A":
                m_c.set_flat_params(best_a_theta)
                with torch.no_grad():
                    m_c.g_hi.fill_(0.65)
                    m_c.g_root.fill_(0.35)
                    m_c.g_phase.fill_(0.55)
            else:
                m_c.reset_parameters(seed=seed_c)
                with torch.no_grad():
                    m_c.g_hi.fill_(0.80)
                    m_c.g_root.fill_(0.50)
                    m_c.g_phase.fill_(0.80)
            th_c, hist_c = run_es_training(
                decoder=decoder,
                q=7,
                train_dims=[3, 4, 5],
                dim_weights=[0.20, 0.35, 0.45],
                init_theta=m_c.get_flat_params(),
                n_gens=150,
                pop_pairs=16,
                sigma=0.14 if mode_c != "warm_from_A" else 0.12,
                lr=0.04,
                seed=9000 + seed_c,
                label=f"C7_RegC_{mode_c}_s{seed_c}",
                bundles_cache=c7_bundles_train,
                rg_pen_weight=0.0,
            )
            tr_sc = hist_c[-1]["best_score"]
            ev_c = evaluate_model_all_dims(decoder, th_c, 7, [3, 4, 5, 6, 7], c7_bundles_train, save_coords_dims=set())
            print(
                f"  -> RegC_{mode_c}_s{seed_c} train(d3,d4,d5)=({ev_c['3']['size']},{ev_c['4']['size']},{ev_c['5']['size']}) | "
                f"ZERO-SHOT(d6,d7)=({ev_c['6']['size']},{ev_c['7']['size']}) "
                f"[rates: d6={ev_c['6']['rate']:.5f}, d7={ev_c['7']['rate']:.5f}]",
                flush=True,
            )
            regime_c_runs.append({
                "mode": mode_c,
                "seed": seed_c,
                "train_score": tr_sc,
                "sizes": {str(d): ev_c[str(d)]["size"] for d in (3, 4, 5, 6, 7)},
                "rates": {str(d): round(ev_c[str(d)]["rate"], 6) for d in (3, 4, 5, 6, 7)},
            })
            if tr_sc > best_c_score:
                best_c_score = tr_sc
                best_c_theta = th_c.copy()
                best_c_hist = hist_c

        scores_abc = [("Regime_A_Pure_ES", best_a_score), ("Regime_B_Distill_ES", best_b_score), ("Regime_C_Unfrozen_RG", best_c_score)]
        champ_label = max(scores_abc, key=lambda kv: kv[1])[0]
        full_eval_a = evaluate_model_all_dims(
            decoder, best_a_theta, 7, [3, 4, 5, 6, 7], c7_bundles_train, save_coords_dims={3, 4, 5, 6, 7}
        )
        full_eval_b = evaluate_model_all_dims(
            decoder, best_b_theta, 7, [3, 4, 5, 6, 7], c7_bundles_train, save_coords_dims={3, 4, 5, 6, 7}
        )
        full_eval_c = evaluate_model_all_dims(
            decoder, best_c_theta, 7, [3, 4, 5, 6, 7], c7_bundles_train, save_coords_dims={3, 4, 5, 6, 7}
        )

        # Extract final learned RG gates for interpretability (using .detach().item() -> zero warnings!)
        m_a = TreeMERAImplicit(); m_a.set_flat_params(best_a_theta)
        m_b = TreeMERAImplicit(); m_b.set_flat_params(best_b_theta)
        m_c_best = TreeMERAImplicit(); m_c_best.set_flat_params(best_c_theta)
        m_c5 = TreeMERAImplicit(); m_c5.set_flat_params(best_c5_theta)

        def get_gates(mod: TreeMERAImplicit) -> list[float]:
            return [round(float(mod.g_hi.detach().item()), 5), round(float(mod.g_root.detach().item()), 5), round(float(mod.g_phase.detach().item()), 5)]

        print("\n=== FINAL P3-REPAIRED (TreeMERA-Implicit) SUMMARY ===", flush=True)
        print(
            f"C_5 calibration ZERO-SHOT: d4={best_c5_eval['4']['size']}/25, "
            f"d5={best_c5_eval['5']['size']}/50, d6={best_c5_eval['6']['size']}/125 "
            f"[RG gates={get_gates(m_c5)}]",
            flush=True,
        )
        for nm, ev, mod in [
            ("Regime A (Pure ES)", full_eval_a, m_a),
            ("Regime B (Distill+ES)", full_eval_b, m_b),
            ("Regime C (Unfrozen RG)", full_eval_c, m_c_best),
        ]:
            print(
                f"C_7 {nm}: d3={ev['3']['size']}, d4={ev['4']['size']}, d5={ev['5']['size']} | "
                f"ZERO-SHOT d6={ev['6']['size']} (rate={ev['6']['rate']:.5f}, V6={ev['6']['V_d']:.4f}, span={ev['6']['max_span']}, "
                f"rand_max={c7_rand['6']['max']}, prod=1101) | "
                f"ZERO-SHOT d7={ev['7']['size']} (rate={ev['7']['rate']:.5f}, V7={ev['7']['V_d']:.4f}, span={ev['7']['max_span']}, "
                f"rand_max={c7_rand['7']['max']}, prod=3670) "
                f"[RG gates={get_gates(mod)}]",
                flush=True,
            )

        out = {
            "meta": {
                "script": "scripts/d4_p3_scalenet_nca.py",
                "model": "TreeMERAImplicit_Mode3B_DyadicRG_PermutohedralPhason",
                "n_params": n_params,
                "param_budget": 400,
                "scaling_depth_formula": "T(n) = ceil(log2(n)) + 1",
                "train_dims_c5": [2, 3],
                "zero_shot_dims_c5": [4, 5, 6],
                "train_dims_c7": [3, 4, 5],
                "zero_shot_dims_c7": [6, 7],
                "champion_by_train_score": champ_label,
                "elapsed_sec": round(time.time() - t_global, 2),
                "peak_rss_mb": round(peak_rss_mb(), 2),
                "threads": 4,
                "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            },
            "baselines": {
                "C_5_100seed_random_mis": c5_rand,
                "C_7_100seed_random_mis": c7_rand,
                "C_7_product_and_records": {
                    "d6_2block_10cubed": 1000,
                    "d6_product_367x3": 1101,
                    "d6_record_polarized": 1120,
                    "d6_ocean_target": 1198,
                    "d7_2block_10cubedx3": 3000,
                    "d7_product_367x10": 3670,
                    "d7_record": 3686,
                    "d7_ocean_target": 3904,
                },
            },
            "c5_calibration": {
                "restarts": c5_restarts,
                "selected_by_train_score_d4": best_c5_eval["4"]["size"],
                "passed_exact_25": bool(best_c5_eval["4"]["size"] == 25),
                "rg_gates": get_gates(m_c5),
                "best_theta": [round(float(x), 7) for x in best_c5_theta.tolist()],
                "best_eval": best_c5_eval,
                "training_curve": best_c5_hist,
            },
            "c7_regime_a_pure_es": {
                "restarts": regime_a_runs,
                "rg_gates": get_gates(m_a),
                "best_theta": [round(float(x), 7) for x in best_a_theta.tolist()],
                "training_curve": best_a_hist,
                "eval_all_dims": full_eval_a,
            },
            "c7_regime_b_distill_es": {
                "restarts": regime_b_runs,
                "rg_gates": get_gates(m_b),
                "best_theta": [round(float(x), 7) for x in best_b_theta.tolist()],
                "distill_curve": best_b_distill_hist,
                "training_curve": best_b_hist,
                "eval_all_dims": full_eval_b,
            },
            "c7_regime_c_unfrozen_rg": {
                "restarts": regime_c_runs,
                "rg_gates": get_gates(m_c_best),
                "best_theta": [round(float(x), 7) for x in best_c_theta.tolist()],
                "training_curve": best_c_hist,
                "eval_all_dims": full_eval_c,
            },
        }
        out_path = Path(
            os.environ.get(
                "D4_P3_OUT",
                str(CAMPAIGN_DIR / "data/d4_p3_results.json"),
            )
        )
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(out, indent=2))
        print(f"Saved {out_path} ({out_path.stat().st_size / 1024:.1f} KB), peak RSS={peak_rss_mb():.1f} MB", flush=True)
    finally:
        decoder.cleanup()


if __name__ == "__main__":
    main()
