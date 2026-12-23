#!/usr/bin/env python3
"""Move 10 (T2-C4-2, Seam S1): Global multi-seed L_n*(s) crossing and u_1+
slope/curvature envelope across d = 2..6 (plus C_5^{2,4} exact calibration).

Strictly single-threaded, sequential, zero multiprocessing,
ZERO dense matrices > 343 x 343 (100% pure Kronecker matvec + 3^d sparse-col FW),
< 40 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

OUT_PATH = HERE / "move10_results.json"

ORBITS_C7_3 = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"
I108_A_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
I108_B_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
I367_SEED_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
I367_POOL_PATH = REPO_ROOT / "research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json"
I1120_PATH = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)

R_060 = 0.60 / U1_C7
RATIOS = [1.005, 1.01, 1.02, 1.04, 1.06, R_060, 1.12]


# ---------------------------------------------------------------------------
# Pure-Kronecker matrix-free operators (general cycle length q in {5, 7})
# ---------------------------------------------------------------------------
def build_W1(q: int, s: float) -> np.ndarray:
    W = np.eye(q, dtype=np.float64)
    for i in range(q):
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def build_A1(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.float64)
    for i in range(q):
        A[i, (i + 1) % q] = 1.0
        A[i, (i - 1) % q] = 1.0
    return A


def kron_mv(x: np.ndarray, M1: np.ndarray, q: int, d: int) -> np.ndarray:
    y = x.reshape((q,) * d)
    for ax in range(d):
        y = np.tensordot(M1, y, axes=([1], [ax]))
        y = np.moveaxis(y, 0, ax)
    return y.reshape(-1)


def kron_mv_deriv_sum(x: np.ndarray, W1: np.ndarray, A1: np.ndarray, q: int, d: int) -> np.ndarray:
    """Compute (d/ds W_s^{otimes d}) x = sum_{j=0}^{d-1} (W_1^{...} otimes A_1^{(j)} otimes ...) x."""
    total = np.zeros_like(x)
    x_nd = x.reshape((q,) * d)
    for j in range(d):
        y = x_nd
        for ax in range(d):
            mat = A1 if ax == j else W1
            y = np.tensordot(mat, y, axes=([1], [ax]))
            y = np.moveaxis(y, 0, ax)
        total += y.reshape(-1)
    return total


def compute_lambda_kron(p: np.ndarray, W1: np.ndarray, A1: np.ndarray, q: int, d: int, s: float, m: float) -> float:
    dWp = kron_mv_deriv_sum(p, W1, A1, q, d)
    return float((s / (d * m)) * np.dot(p, dWp))


def compute_lambda_offsets(
    p: np.ndarray, q: int, d: int, s: float, m: float, off: np.ndarray, hw: np.ndarray, powq: np.ndarray
) -> float:
    act = np.flatnonzero(p > 1e-13)
    p_act = p[act]
    c_act = decode_many(act, q, d)
    total_w = 0.0
    total_ea = 0.0
    for k in range(len(off)):
        hd = int(hw[k])
        uw = s ** hd
        yi = ((c_act + off[k]) % q) @ powq
        ws = float(np.dot(p_act, p[yi]) * uw)
        total_w += ws
        total_ea += ws * hd
    assert abs(total_w - m) < 1e-9, f"Lambda offset m mismatch: {total_w} vs {m}"
    return (total_ea / total_w) / d


def precompute_offsets(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    off = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    hw = np.count_nonzero(off, axis=1).astype(np.int64)
    powq = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    return off, hw, powq


def decode_idx(idx: int, q: int, d: int) -> np.ndarray:
    c = np.empty(d, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        c[j] = idx % q
        idx //= q
    return c


def decode_many(indices: np.ndarray, q: int, d: int) -> np.ndarray:
    out = np.empty((len(indices), d), dtype=np.int64)
    rem = indices.copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = rem % q
        rem //= q
    return out


def tuples_to_indices(pts: list[list[int]] | list[tuple[int, ...]], q: int, d: int) -> list[int]:
    powq = [q ** (d - 1 - j) for j in range(d)]
    return [sum(int(c) * pw for c, pw in zip(pt, powq)) for pt in pts]


def verify_is_kron(vs: list[int], q: int, d: int) -> np.ndarray:
    N = q ** d
    assert len(set(vs)) == len(vs), f"duplicate vertices in q={q} d={d}"
    ind = np.zeros(N, dtype=np.float64)
    ind[vs] = 1.0
    deg_closed = np.rint(kron_mv(ind, build_W1(q, 1.0), q, d)).astype(np.int64)
    assert np.all(deg_closed[vs] == 1), f"conflict detected in q={q} d={d}"
    return deg_closed


# ---------------------------------------------------------------------------
# Witness loaders (read-only)
# ---------------------------------------------------------------------------
def find_i10_c7_2() -> list[int]:
    rows, cols = [], []
    k = 0
    for a in range(7):
        for b in range(7):
            for da in (0, 1):
                for db in (0, 1):
                    v = ((a + da) % 7) * 7 + ((b + db) % 7)
                    rows.append(k)
                    cols.append(v)
            k += 1
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k, 49))
    res = milp(
        c=-np.ones(49),
        integrality=np.ones(49, dtype=int),
        bounds=Bounds(np.zeros(49), np.ones(49)),
        constraints=LinearConstraint(A, -np.inf, np.ones(k)),
        options={"presolve": True},
    )
    assert res.status == 0 and res.x is not None
    vs = np.flatnonzero(res.x > 0.5).tolist()
    assert len(vs) == 10
    verify_is_kron(vs, 7, 2)
    return vs


def load_c7_3_orbits(targets: tuple[int, ...]) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {}
    with ORBITS_C7_3.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            if oid not in targets:
                continue
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33
            verify_is_kron(vs, 7, 3)
            out[oid] = vs
    assert set(out.keys()) == set(targets)
    return out


def load_txt_witness(path: Path, d: int) -> list[int]:
    pts = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                pts.append([int(x) for x in line.split()])
    vs = tuples_to_indices(pts, 7, d)
    verify_is_kron(vs, 7, d)
    return vs


def find_i367_max_deg1() -> tuple[int, int, list[int]]:
    with I367_POOL_PATH.open("r", encoding="utf-8") as f:
        crystals = json.load(f)["crystals"]
    assert len(crystals) == 126
    W1_1 = build_W1(7, 1.0)
    N = 7 ** 5
    best_pick: tuple[tuple[int, int], list[int]] | None = None
    for idx, c in enumerate(crystals):
        vs = [int(v) for v in c["verts"]]
        ind = np.zeros(N, dtype=np.float64)
        ind[vs] = 1.0
        deg_c = np.rint(kron_mv(ind, W1_1, 7, 5)).astype(np.int64)
        mask = np.ones(N, dtype=bool)
        mask[vs] = False
        d1 = int(np.sum(deg_c[mask] == 1))
        key = (-d1, idx)
        if best_pick is None or key < best_pick[0]:
            best_pick = (key, vs)
    assert best_pick is not None
    verify_is_kron(best_pick[1], 7, 5)
    return best_pick[0][1], -best_pick[0][0], best_pick[1]


def build_n3_base() -> list[int]:
    vs = []
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
                    vs.append((x0 * 7 + x1) * 7 + x2)
    assert len(vs) == 49
    return vs


def build_c5_2_i5() -> list[int]:
    pts = [(t, (2 * t) % 5) for t in range(5)]
    vs = tuples_to_indices(pts, 5, 2)
    verify_is_kron(vs, 5, 2)
    return vs


# ---------------------------------------------------------------------------
# Optimization engine: MWU warmup + matrix-free pairwise Frank-Wolfe
# ---------------------------------------------------------------------------
def fw_budget(q: int, d: int) -> tuple[int, float]:
    if q == 5:
        return (6000, 1e-12) if d == 2 else (6000, 1e-10)
    if d == 2:
        return 8000, 1e-11
    if d == 3:
        return 8000, 1e-10
    if d == 4:
        return 8000, 1e-8
    if d == 5:
        return 6000, 1e-7
    return 4000, 1e-6


def mwu_warmup(p0: np.ndarray, W1: np.ndarray, q: int, d: int, steps: int = 20) -> np.ndarray:
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    Wp = kron_mv(p, W1, q, d)
    m = float(np.dot(p, Wp))
    for _ in range(steps):
        g = Wp - Wp.min()
        gmax = float(g.max())
        if gmax < 1e-12:
            break
        eta = min(8.0 / gmax, 2.0)
        improved = False
        for _bt in range(6):
            cand = p * np.exp(-eta * g)
            csum = float(cand.sum())
            if csum <= 0.0:
                eta *= 0.5
                continue
            cand /= csum
            Wc = kron_mv(cand, W1, q, d)
            mc = float(np.dot(cand, Wc))
            if mc < m - 1e-15:
                p, Wp, m = cand, Wc, mc
                improved = True
                break
            eta *= 0.5
        if not improved:
            break
    return p


def pairwise_fw_mf(
    p0: np.ndarray,
    q: int,
    d: int,
    s: float,
    W1: np.ndarray,
    off: np.ndarray,
    hw: np.ndarray,
    powq: np.ndarray,
    max_iter: int,
    tol: float,
) -> dict:
    col_w = s ** hw
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    Wp = kron_mv(p, W1, q, d)
    half_q = q // 2
    n_iter = 0
    converged = False

    for it in range(1, max_iter + 1):
        n_iter = it
        act = p > 1e-13
        i_min = int(np.argmin(Wp))
        i_max = int(np.argmax(np.where(act, Wp, -np.inf)))
        gap = float(Wp[i_max] - Wp[i_min])
        if gap < tol:
            converged = True
            break

        c_min = decode_idx(i_min, q, d)
        c_max = decode_idx(i_max, q, d)
        diff = np.abs(c_min - c_max)
        cdist = np.minimum(diff, q - diff)
        if int(cdist.max()) <= 1:
            hd = int(np.count_nonzero(cdist))
            w_ij = s ** hd
        else:
            w_ij = 0.0
        denom = 2.0 - 2.0 * w_ij
        pmax = float(p[i_max])
        t = min(pmax, gap / denom) if denom > 1e-16 else pmax
        if t <= 1e-15:
            break

        p[i_min] += t
        p[i_max] -= t
        if p[i_max] < 1e-15:
            p[i_max] = 0.0

        nbr_min = ((c_min + off) % q) @ powq
        nbr_max = ((c_max + off) % q) @ powq
        Wp[nbr_min] += t * col_w
        Wp[nbr_max] -= t * col_w

        if it % 2000 == 0:
            p /= p.sum()
            Wp = kron_mv(p, W1, q, d)

    _ = half_q
    p /= p.sum()
    Wp = kron_mv(p, W1, q, d)
    m = float(np.dot(p, Wp))
    act_full = p > 1e-13
    kkt_full = float(Wp[act_full].max() - Wp.min())
    return {
        "p": p,
        "m": m,
        "kkt_full": kkt_full,
        "n_iter": n_iter,
        "converged": converged,
        "supp_size": int(np.sum(p > 1e-8)),
        "supp_nz": int(np.sum(p > 1e-13)),
    }


def make_is_seeds(vs: list[int], W1: np.ndarray, q: int, d: int, tag: str, include_pure: bool = True) -> list[tuple[str, str, np.ndarray]]:
    """Build pure Unif(I) and S_lt1-seeded initial distributions for an independent set I."""
    N = q ** d
    ind = np.zeros(N, dtype=np.float64)
    ind[vs] = 1.0
    p_pure = ind / len(vs)
    seeds: list[tuple[str, str, np.ndarray]] = []
    if include_pure:
        seeds.append((f"{tag}_pure", "I_n_gas", p_pure))
    h_all = kron_mv(ind, W1, q, d)
    mask = np.ones(N, dtype=bool)
    mask[vs] = False
    out_idx = np.flatnonzero(mask)
    s_lt1 = out_idx[h_all[mask] < 1.0 - 1e-12]
    if len(s_lt1) > 0:
        p_mix = p_pure * 0.85
        p_mix[s_lt1] += 0.15 / len(s_lt1)
        seeds.append((f"{tag}_slt1", "I_n_gas", p_mix))
    return seeds


def eval_exact_tensor(p: np.ndarray, W1: np.ndarray, q: int, d: int) -> dict:
    p = p / p.sum()
    Wp = kron_mv(p, W1, q, d)
    m = float(np.dot(p, Wp))
    act_full = p > 1e-13
    kkt_full = float(Wp[act_full].max() - Wp.min())
    return {
        "p": p,
        "m": m,
        "kkt_full": kkt_full,
        "n_iter": 0,
        "converged": True,
        "supp_size": int(np.sum(p > 1e-8)),
        "supp_nz": int(np.sum(p > 1e-13)),
    }


def serialize_winner(rec: dict) -> dict:
    if rec["encoding"] == "tensor":
        return {"encoding": "tensor", "factors": rec["factors"]}
    p = rec["p"]
    nz = np.flatnonzero(p > 1e-13)
    w = p[nz]
    w_list = [float(x) for x in w]
    return {"encoding": "sparse", "idx": [int(i) for i in nz], "val": w_list}


def is_better(cand: dict, cur: dict | None) -> bool:
    if cur is None:
        return True
    if cand["m"] < cur["m"] - 1e-13:
        return True
    if abs(cand["m"] - cur["m"]) <= 1e-13 and cand["kkt_full"] < cur["kkt_full"] - 1e-14:
        return True
    return False


# ---------------------------------------------------------------------------
# Run C_5 exact calibration (d = 2, 4)
# ---------------------------------------------------------------------------
def run_c5_calibration(offsets: dict[tuple[int, int], tuple], rng: np.random.Generator) -> dict:
    print("=== C_5 EXACT CALIBRATION (d=2, 4) ===", flush=True)
    i5 = build_c5_2_i5()
    i25_pts = cs.c5_nonlinear_keyed_flat_4d()
    i25 = tuples_to_indices(i25_pts, 5, 4)
    verify_is_kron(i25, 5, 4)
    A1 = build_A1(5)
    out: dict[str, dict] = {}
    best_p2: list[np.ndarray] = []

    for d in (2, 4):
        N = 5 ** d
        off, hw, pow5 = offsets[(5, d)]
        max_iter, tol = fw_budget(5, d)
        out[str(d)] = {}
        for k, r in enumerate(RATIOS):
            s = r * U1_C5
            W1 = build_W1(5, s)
            seeds: list[tuple[str, str, np.ndarray, bool, list[int] | None]] = []
            if d == 2:
                for nm, fam, p0 in make_is_seeds(i5, W1, 5, 2, "I5", include_pure=True):
                    seeds.append((nm, fam, p0, False, None))
                seeds.append(("unif", "bulk_rand", np.full(N, 1.0 / N), False, None))
                for si in range(2):
                    seeds.append((f"dir_{si}", "bulk_rand", rng.dirichlet(np.ones(N)), True, None))
            else:
                for nm, fam, p0 in make_is_seeds(i25, W1, 5, 4, "I25_kf", include_pure=True):
                    seeds.append((nm, fam, p0, False, None))
                p_kron = np.kron(best_p2[k], best_p2[k])
                seeds.append(("p2xp2_exact", "tensor", p_kron, False, [2, 2]))
                seeds.append(("unif", "bulk_rand", np.full(N, 1.0 / N), False, None))
                for si in range(2):
                    seeds.append((f"dir_{si}", "bulk_rand", rng.dirichlet(np.ones(N)), True, None))

            best = None
            for nm, fam, p0, use_mwu, factors in seeds:
                if factors is not None:
                    sol = eval_exact_tensor(p0, W1, 5, d)
                    enc = "tensor"
                else:
                    p_init = mwu_warmup(p0, W1, 5, d, steps=15) if use_mwu else p0
                    sol = pairwise_fw_mf(p_init, 5, d, s, W1, off, hw, pow5, max_iter, tol)
                    enc = "sparse"
                cand = {**sol, "seed_name": nm, "seed_family": fam, "encoding": enc, "factors": factors}
                if is_better(cand, best):
                    best = cand
            assert best is not None
            if d == 2:
                best_p2.append(best["p"])
            m = best["m"]
            L_n = math.log((VT_C5 ** d) * m) / d
            lam_kron = compute_lambda_kron(best["p"], W1, A1, 5, d, s, m)
            lam_off = compute_lambda_offsets(best["p"], 5, d, s, m, off, hw, pow5)
            assert abs(lam_kron - lam_off) < 1e-13, f"C5 deriv mismatch: {lam_kron} vs {lam_off}"
            assert abs(L_n) < 1e-11 and abs(lam_kron) < 1e-11, f"C5 cal fail d={d} r={r}: L={L_n} lam={lam_kron}"
            out[str(d)][f"{r:.6f}"] = {
                "d": d,
                "r": r,
                "s": s,
                "m": m,
                "L_n": L_n,
                "Lambda_n": lam_kron,
                "kkt_full": best["kkt_full"],
                "supp_size": best["supp_size"],
                "supp_nz": best["supp_nz"],
                "seed_name": best["seed_name"],
                "seed_family": best["seed_family"],
                "n_iter": best["n_iter"],
                "converged": best["converged"],
                "winner_p": serialize_winner(best),
            }
            print(f"  C_5^{d} r={r:.6f} (s={s:.6f}): L={L_n:+.3e} Lam={lam_kron:+.3e} kkt={best['kkt_full']:.2e} win={best['seed_name']}", flush=True)
    return out


# ---------------------------------------------------------------------------
# Main C_7 sweep (d = 2..6)
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122310)
    print(f"Move 10 (T2-C4-2): U1_C7={U1_C7:.12f}, VT_C7={VT_C7:.12f}, R_060={R_060:.10f}", flush=True)

    # Load all read-only witnesses
    i10 = find_i10_c7_2()
    orbs3 = load_c7_3_orbits((0, 467, 503, 928))
    n3_base = build_n3_base()
    i108_a = load_txt_witness(I108_A_PATH, 4)
    with I108_B_PATH.open("r", encoding="utf-8") as f:
        i108_b = tuples_to_indices(json.load(f)["vertices"], 7, 4)
    verify_is_kron(i108_b, 7, 4)
    i367_seed = load_txt_witness(I367_SEED_PATH, 5)
    i367_max_idx, i367_max_d1, i367_max = find_i367_max_deg1()
    with I1120_PATH.open("r", encoding="utf-8") as f:
        i1120 = tuples_to_indices(json.load(f)["points"], 7, 6)
    verify_is_kron(i1120, 7, 6)
    print(f"Witnesses loaded & verified in {time.perf_counter() - t0:.2f}s (I367 max_deg1 pool_idx={i367_max_idx}, deg1={i367_max_d1})", flush=True)

    offsets: dict[tuple[int, int], tuple] = {
        (5, 2): precompute_offsets(5, 2),
        (5, 4): precompute_offsets(5, 4),
    }
    for d in (2, 3, 4, 5, 6):
        offsets[(7, d)] = precompute_offsets(7, d)

    # Step 1: exact C_5 calibration
    c5_cal = run_c5_calibration(offsets, rng)

    # Step 2: C_7 sweep d = 2..6
    A1_7 = build_A1(7)
    winners_p: dict[int, list[np.ndarray]] = {}
    best_all: dict[int, list[dict]] = {}
    best_gas: dict[int, list[dict | None]] = {}
    best_nongas: dict[int, list[dict | None]] = {}
    max_deriv_err = 0.0

    def record_cand(d: int, k: int, cand: dict, cur_best: dict | None, cur_gas: dict | None, cur_ng: dict | None):
        if is_better(cand, cur_best):
            cur_best = cand
        if cand["seed_family"] == "I_n_gas":
            if is_better(cand, cur_gas):
                cur_gas = cand
        else:
            if is_better(cand, cur_ng):
                cur_ng = cand
        return cur_best, cur_gas, cur_ng

    # Prebuild n3_base and n3_base x n3_base uniform distributions
    p_n3_base = np.zeros(7 ** 3, dtype=np.float64)
    p_n3_base[n3_base] = 1.0 / len(n3_base)
    p_n3_x_n3 = np.kron(p_n3_base, p_n3_base)

    for d in (2, 3, 4, 5, 6):
        td = time.perf_counter()
        N = 7 ** d
        off, hw, pow7 = offsets[(7, d)]
        max_iter, tol = fw_budget(7, d)
        print(f"\n=== C_7^{d} (N={N}, max_iter={max_iter}, tol={tol:.0e}) ===", flush=True)

        d_best: list[dict] = []
        d_gas: list[dict | None] = []
        d_ng: list[dict | None] = []

        # Pass 1: full multi-seed bank at each r
        for k, r in enumerate(RATIOS):
            s = r * U1_C7
            W1 = build_W1(7, s)
            # Each seed tuple: (name, family, p0, use_mwu, is_exact_tensor, factors, custom_iters)
            seeds: list[tuple[str, str, np.ndarray, bool, bool, list[int] | None, int | None]] = []

            if d == 2:
                for nm, fam, p0 in make_is_seeds(i10, W1, 7, 2, "I10", include_pure=True):
                    seeds.append((nm, fam, p0, False, False, None, None))
                seeds.append(("unif", "bulk_rand", np.full(N, 1.0 / N), True, False, None, None))
                for si in range(6):
                    p_dir = np.random.default_rng(100 + si).dirichlet(np.ones(N))
                    seeds.append((f"dir_{100+si}", "bulk_rand", p_dir, True, False, None, None))

            elif d == 3:
                for oid in (0, 467, 503, 928):
                    inc_slt1 = oid in (467, 503)
                    for nm, fam, p0 in make_is_seeds(orbs3[oid], W1, 7, 3, f"I33_o{oid}", include_pure=True):
                        if nm.endswith("_slt1") and not inc_slt1:
                            continue
                        seeds.append((nm, fam, p0, False, False, None, None))
                seeds.append(("n3_base", "bulk_rand", p_n3_base, True, False, None, None))
                seeds.append(("unif", "bulk_rand", np.full(N, 1.0 / N), True, False, None, None))
                for si in range(3):
                    p_dir = np.random.default_rng(200 + si).dirichlet(np.ones(N))
                    seeds.append((f"dir_{200+si}", "bulk_rand", p_dir, True, False, None, None))

            elif d == 4:
                p2 = winners_p[2][k]
                pk = np.kron(p2, p2)
                seeds.append(("p2xp2_exact", "tensor", pk, False, True, [2, 2], None))
                p_pert = 0.95 * pk + 0.05 * np.random.default_rng(300 + k).dirichlet(np.ones(N))
                seeds.append(("p2xp2_pert", "tensor", p_pert, True, False, None, None))
                for nm, fam, p0 in make_is_seeds(i108_a, W1, 7, 4, "I108a", include_pure=True):
                    seeds.append((nm, fam, p0, False, False, None, None))
                for nm, fam, p0 in make_is_seeds(i108_b, W1, 7, 4, "I108b", include_pure=False):
                    seeds.append((nm, fam, p0, False, False, None, None))
                seeds.append(("unif", "bulk_rand", np.full(N, 1.0 / N), True, False, None, None))
                for si in range(2):
                    p_dir = np.random.default_rng(310 + si).dirichlet(np.ones(N))
                    seeds.append((f"dir_{310+si}", "bulk_rand", p_dir, True, False, None, None))

            elif d == 5:
                pk = np.kron(winners_p[2][k], winners_p[3][k])
                seeds.append(("p2xp3_exact", "tensor", pk, False, True, [2, 3], None))
                p_pert = 0.95 * pk + 0.05 * np.random.default_rng(400 + k).dirichlet(np.ones(N))
                seeds.append(("p2xp3_pert", "tensor", p_pert, True, False, None, 4000))
                for nm, fam, p0 in make_is_seeds(i367_seed, W1, 7, 5, "I367s", include_pure=True):
                    seeds.append((nm, fam, p0, False, False, None, None))
                for nm, fam, p0 in make_is_seeds(i367_max, W1, 7, 5, "I367max", include_pure=False):
                    seeds.append((nm, fam, p0, False, False, None, None))
                seeds.append(("unif", "bulk_rand", np.full(N, 1.0 / N), True, False, None, 2500))
                for si in range(2):
                    p_dir = np.random.default_rng(410 + si).dirichlet(np.ones(N))
                    seeds.append((f"dir_{410+si}", "bulk_rand", p_dir, True, False, None, 2500))

            else:  # d == 6
                p2 = winners_p[2][k]
                p3 = winners_p[3][k]
                pk2 = np.kron(np.kron(p2, p2), p2)
                pk3 = np.kron(p3, p3)
                seeds.append(("p2x3_exact", "tensor", pk2, False, True, [2, 2, 2], None))
                seeds.append(("p3x2_exact", "tensor", pk3, False, True, [3, 3], None))
                p_pert2 = 0.95 * pk2 + 0.05 * np.random.default_rng(500 + k).dirichlet(np.ones(N))
                p_pert3 = 0.95 * pk3 + 0.05 * np.random.default_rng(520 + k).dirichlet(np.ones(N))
                seeds.append(("p2x3_pert", "tensor", p_pert2, True, False, None, 2500))
                seeds.append(("p3x2_pert", "tensor", p_pert3, True, False, None, 2500))
                for nm, fam, p0 in make_is_seeds(i1120, W1, 7, 6, "I1120", include_pure=True):
                    seeds.append((nm, fam, p0, False, False, None, None))
                seeds.append(("n3xn3_exact", "bulk_rand", p_n3_x_n3, True, False, None, 2000))
                p_dir = np.random.default_rng(540 + k).dirichlet(np.ones(N))
                seeds.append((f"dir_{540+k}", "bulk_rand", p_dir, True, False, None, 1500))

            cur_b = None
            cur_g = None
            cur_ng = None
            for nm, fam, p0, use_mwu, is_exact, factors, cust_it in seeds:
                if is_exact:
                    sol = eval_exact_tensor(p0, W1, 7, d)
                    enc = "tensor"
                else:
                    p_init = mwu_warmup(p0, W1, 7, d, steps=20) if use_mwu else p0
                    it_lim = cust_it if cust_it is not None else max_iter
                    sol = pairwise_fw_mf(p_init, 7, d, s, W1, off, hw, pow7, it_lim, tol)
                    enc = "sparse"
                cand = {**sol, "seed_name": nm, "seed_family": fam, "encoding": enc, "factors": factors}
                cur_b, cur_g, cur_ng = record_cand(d, k, cand, cur_b, cur_g, cur_ng)

            assert cur_b is not None
            d_best.append(cur_b)
            d_gas.append(cur_g)
            d_ng.append(cur_ng)

        # Pass 2: Forward & backward r-continuation (polish within winning basin families)
        cont_it = 3000 if d <= 4 else (2500 if d == 5 else 2000)
        unif = np.full(N, 1.0 / N)
        for direction, indices in (("fwd", range(1, len(RATIOS))), ("bwd", range(len(RATIOS) - 2, -1, -1))):
            for k in indices:
                prev_k = k - 1 if direction == "fwd" else k + 1
                r = RATIOS[k]
                s = r * U1_C7
                W1 = build_W1(7, s)
                prev_b = d_best[prev_k]
                prev_g = d_gas[prev_k]
                prev_ng = d_ng[prev_k]
                cont_seeds: list[tuple[str, str, np.ndarray]] = [
                    (f"{direction}_best_{prev_b['seed_name']}", prev_b["seed_family"], prev_b["p"]),
                    (f"{direction}_best_p2u_{prev_b['seed_name']}", prev_b["seed_family"], 0.98 * prev_b["p"] + 0.02 * unif),
                ]
                if prev_g is not None and prev_g is not prev_b:
                    cont_seeds.append((f"{direction}_gas_{prev_g['seed_name']}", "I_n_gas", prev_g["p"]))
                if prev_ng is not None and prev_ng is not prev_b:
                    cont_seeds.append((f"{direction}_ng_{prev_ng['seed_name']}", prev_ng["seed_family"], prev_ng["p"]))

                for nm, fam, p0 in cont_seeds:
                    sol = pairwise_fw_mf(p0, 7, d, s, W1, off, hw, pow7, cont_it, tol)
                    cand = {**sol, "seed_name": nm, "seed_family": fam, "encoding": "sparse", "factors": None}
                    d_best[k], d_gas[k], d_ng[k] = record_cand(d, k, cand, d_best[k], d_gas[k], d_ng[k])

        # Also check exact tensor product ceiling explicitly at d >= 4 (Fekete sanity)
        if d >= 4:
            for k, r in enumerate(RATIOS):
                s = r * U1_C7
                W1 = build_W1(7, s)
                decomps = {4: [(2, 2)], 5: [(2, 3)], 6: [(2, 2, 2), (3, 3), (2, 4)]}[d]
                for facs in decomps:
                    pk = winners_p[facs[0]][k]
                    for f in facs[1:]:
                        pk = np.kron(pk, winners_p[f][k])
                    sol = eval_exact_tensor(pk, W1, 7, d)
                    cand = {
                        **sol,
                        "seed_name": "x".join(f"p{f}" for f in facs) + "_exact",
                        "seed_family": "tensor",
                        "encoding": "tensor",
                        "factors": list(facs),
                    }
                    d_best[k], d_gas[k], d_ng[k] = record_cand(d, k, cand, d_best[k], d_gas[k], d_ng[k])

        winners_p[d] = [x["p"] for x in d_best]
        best_all[d] = d_best
        best_gas[d] = d_gas
        best_nongas[d] = d_ng

        for k, r in enumerate(RATIOS):
            s = r * U1_C7
            W1 = build_W1(7, s)
            b = d_best[k]
            m = b["m"]
            L_n = math.log((VT_C7 ** d) * m) / d
            lam_kron = compute_lambda_kron(b["p"], W1, A1_7, 7, d, s, m)
            if d in (2, 3):
                lam_off = compute_lambda_offsets(b["p"], 7, d, s, m, off, hw, pow7)
                derr = abs(lam_kron - lam_off)
                max_deriv_err = max(max_deriv_err, derr)
                assert derr < 1e-12, f"deriv mismatch d={d} r={r}: {derr}"
            b["L_n"] = L_n
            b["Lambda_n"] = lam_kron
            g_rec = d_gas[k]
            ng_rec = d_ng[k]
            L_gas = math.log((VT_C7 ** d) * g_rec["m"]) / d if g_rec is not None else None
            L_ng = math.log((VT_C7 ** d) * ng_rec["m"]) / d if ng_rec is not None else None
            b["L_gas"] = L_gas
            b["L_nongas"] = L_ng
            diff_str = f"{(L_gas - L_ng):+.6f}" if (L_gas is not None and L_ng is not None) else "n/a"
            print(
                f"  d={d} r={r:.6f} (s={s:.5f}): L*={L_n:.7f} Lam*={lam_kron:.5f} "
                f"gas-ng={diff_str} supp={b['supp_size']:5d} kkt={b['kkt_full']:.2e} win={b['seed_name']} [{b['seed_family']}]",
                flush=True,
            )
        print(f"  [d={d} done in {time.perf_counter() - td:.2f}s]", flush=True)

    # Step 3: Exact Fekete checks, secant slopes, and crossing brackets
    c7_out: dict[str, dict] = {}
    max_fekete_viol = -1.0
    crossings: dict[str, dict] = {}
    secants: dict[str, list[dict]] = {}

    for d in (2, 3, 4, 5, 6):
        c7_out[str(d)] = {}
        gas_wins = []
        ng_wins = []
        for k, r in enumerate(RATIOS):
            b = best_all[d][k]
            s = r * U1_C7
            fekete_ub = None
            fekete_slack = None
            if d >= 4:
                decomps = {4: [(2, 2)], 5: [(2, 3)], 6: [(2, 2, 2), (3, 3), (2, 4)]}[d]
                fekete_ub = min(sum(f * best_all[f][k]["L_n"] for f in dec) / d for dec in decomps)
                fekete_slack = b["L_n"] - fekete_ub
                max_fekete_viol = max(max_fekete_viol, fekete_slack)
                assert fekete_slack <= 1e-9, f"Fekete violation d={d} r={r}: {fekete_slack}"

            c7_out[str(d)][f"{r:.6f}"] = {
                "d": d,
                "r": r,
                "s": s,
                "m": b["m"],
                "L_n": b["L_n"],
                "Lambda_n": b["Lambda_n"],
                "L_gas": b["L_gas"],
                "L_nongas": b["L_nongas"],
                "L_gas_minus_nongas": (b["L_gas"] - b["L_nongas"]) if (b["L_gas"] is not None and b["L_nongas"] is not None) else None,
                "gas_seed": best_gas[d][k]["seed_name"] if best_gas[d][k] is not None else None,
                "nongas_seed": best_nongas[d][k]["seed_name"] if best_nongas[d][k] is not None else None,
                "gas_kkt": best_gas[d][k]["kkt_full"] if best_gas[d][k] is not None else None,
                "nongas_kkt": best_nongas[d][k]["kkt_full"] if best_nongas[d][k] is not None else None,
                "gas_supp": best_gas[d][k]["supp_size"] if best_gas[d][k] is not None else None,
                "nongas_supp": best_nongas[d][k]["supp_size"] if best_nongas[d][k] is not None else None,
                "fekete_ub": fekete_ub,
                "fekete_slack": fekete_slack,
                "kkt_full": b["kkt_full"],
                "supp_size": b["supp_size"],
                "supp_nz": b["supp_nz"],
                "seed_name": b["seed_name"],
                "seed_family": b["seed_family"],
                "n_iter": b["n_iter"],
                "converged": b["converged"],
                "winner_p": serialize_winner(b),
            }
            if b["L_gas"] is not None and b["L_nongas"] is not None:
                if b["L_gas"] < b["L_nongas"] - 1e-10:
                    gas_wins.append(r)
                else:
                    ng_wins.append(r)

        # Crossing bracket
        first_gas_r = min(gas_wins) if gas_wins else None
        last_ng_before = max([r for r in ng_wins if first_gas_r is None or r < first_gas_r], default=None)
        crossings[str(d)] = {
            "gas_win_r": gas_wins,
            "nongas_win_r": ng_wins,
            "r_cross_bracket": [last_ng_before, first_gas_r] if first_gas_r is not None else None,
            "s_cross_bracket": [last_ng_before * U1_C7, first_gas_r * U1_C7] if (first_gas_r is not None and last_ng_before is not None) else (
                [None, first_gas_r * U1_C7] if first_gas_r is not None else None
            ),
        }

        # Secant slopes vs Lambda_n
        s_list = []
        for k in range(len(RATIOS) - 1):
            r0, r1 = RATIOS[k], RATIOS[k + 1]
            b0, b1 = best_all[d][k], best_all[d][k + 1]
            sec = (b1["L_n"] - b0["L_n"]) / math.log(r1 / r0)
            s_list.append({
                "r0": r0,
                "r1": r1,
                "secant": sec,
                "Lam0": b0["Lambda_n"],
                "Lam1": b1["Lambda_n"],
                "dLam": b1["Lambda_n"] - b0["Lambda_n"],
            })
        secants[str(d)] = s_list

    # Decision rule evaluation (Convocation 4 Chair A2)
    d456_ng_low = all(best_all[d][k]["seed_family"] != "I_n_gas" for d in (4, 5, 6) for k in range(4))  # r <= 1.04
    d456_lam_ge_020 = all(best_all[d][k]["Lambda_n"] >= 0.20 for d in (4, 5, 6) for k in range(3))  # r <= 1.02
    d56_gas_low = any(
        best_all[d][k]["seed_family"] == "I_n_gas" for d in (5, 6) for k in range(3)  # r <= 1.02
    )
    if d456_ng_low and d456_lam_ge_020:
        verdict = "PROMOTE"
    elif d56_gas_low:
        verdict = "CLOSE_P2_BULK"
    else:
        verdict = "INTERMEDIATE"

    elapsed = time.perf_counter() - t0
    payload = {
        "meta": {
            "move": "Move 10 (T2-C4-2)",
            "seam": "S1",
            "U1_C7": U1_C7,
            "VT_C7": VT_C7,
            "U1_C5": U1_C5,
            "VT_C5": VT_C5,
            "ratios": RATIOS,
            "i367_max_deg1_pool_index": i367_max_idx,
            "i367_max_deg1": i367_max_d1,
            "max_deriv_err_d23": max_deriv_err,
            "max_fekete_slack": max_fekete_viol,
            "elapsed_s": round(elapsed, 3),
        },
        "c5_calibration": c5_cal,
        "c7_envelope": c7_out,
        "crossings": crossings,
        "secants": secants,
        "decision": {
            "verdict": verdict,
            "d456_nongas_wins_r_le_104": d456_ng_low,
            "d456_lam_ge_020_r_le_102": d456_lam_ge_020,
            "d56_gas_wins_r_le_102": d56_gas_low,
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    size_mb = OUT_PATH.stat().st_size / (1024 * 1024)
    print(f"\n=== SUMMARY ({elapsed:.2f}s, JSON={size_mb:.2f} MB) ===", flush=True)
    print(f"max_deriv_err_d23={max_deriv_err:.3e}, max_fekete_slack={max_fekete_viol:.3e}", flush=True)
    print(f"DECISION: {verdict} | {payload['decision']}", flush=True)
    for d in (2, 3, 4, 5, 6):
        print(f"  crossing d={d}: {crossings[str(d)]}", flush=True)


if __name__ == "__main__":
    main()
