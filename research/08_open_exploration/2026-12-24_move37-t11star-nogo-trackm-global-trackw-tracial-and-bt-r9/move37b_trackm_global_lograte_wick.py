#!/usr/bin/env python3
r"""Move 37B (32-core wick — Global Track M Psi_{d,k}(C_7) & Proper Log-Rate Off-Face tau_{d,k}^{log}):
  Fixes Move 34C's local-minimum catch (where random-start (5,3) gave min_tot=1.32389 > I_367's 1.09526!)
  by seeding directly from the pure-kernel Lean sets I_10, I_33, I_108, I_367, I_1109, their
  noisy perturbations, product/fiber constructions, AND 32 sparse/dense random starts using
  monotone-restarted pure-FFT FISTA (zero dense matmul; up to N = 7^6 = 117,649)!
  Scope: Unrestricted Theta(C_7) < vartheta (Seam S1 x Seam S6 Track M).
"""
from __future__ import annotations

import json
import math
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

N_CORES = max(1, os.cpu_count() or 1)
REPO = Path("/home/callard/shannon")
HERE = Path(__file__).resolve().parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)


def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {name}"
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    idx = 0

    def parse():
        nonlocal idx
        t = tokens[idx]; idx += 1
        if t == "(":
            r = parse(); assert tokens[idx] == ")"; idx += 1; return r
        if t == ".empty": return None
        if t == ".leaf": return "leaf"
        if t == ".node": return [parse() for _ in range(7)]
        raise ValueError(t)

    tree = parse()
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "leaf": pts.append(pre); return
        for d, ch in enumerate(node):
            walk(ch, pre + (d,))
    walk(tree, ())
    return np.array(pts, dtype=np.uint8)


def load_lean_sets(repo_root: Path) -> dict[int, np.ndarray]:
    sets: dict[int, np.ndarray] = {}
    sets[2] = np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8)
    sp_txt = (repo_root / "ShannonC7/SmallPowers.lean").read_text()
    sets[3] = parse_lean_trie(sp_txt, "c7Pow3Trie", 3)
    sets[4] = parse_lean_trie(sp_txt, "c7Pow4Trie", 4)
    p5 = []
    for s_i in range(7):
        sl = parse_lean_trie(sp_txt, f"ps367Slice{s_i}", 4)
        p5.append(np.hstack([np.full((len(sl), 1), s_i, dtype=np.uint8), sl]))
    sets[5] = np.vstack(p5)
    assert len(sets[5]) == 367
    p6_txt = (repo_root / "ShannonC7/Pow6Lower.lean").read_text()
    p6 = []
    for s_i in range(7):
        sl = parse_lean_trie(p6_txt, f"d6_1109_Slice{s_i}", 5)
        p6.append(np.hstack([np.full((len(sl), 1), s_i, dtype=np.uint8), sl]))
    sets[6] = np.vstack(p6)
    assert len(sets[6]) == 1109
    return sets


def pts_to_prob(pts: np.ndarray, q: int, d: int) -> np.ndarray:
    N = q ** d
    p = np.zeros(N, dtype=np.float64)
    idx = np.zeros(len(pts), dtype=np.int64)
    for j in range(d):
        idx = idx * q + pts[:, j].astype(np.int64)
    p[idx] = 1.0 / len(pts)
    return p


def lam_L(q: int) -> np.ndarray:
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    m = q // 2
    lam = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    lam[m] = lam[q - m] = 0.0
    return lam


def lam_Q(q: int) -> np.ndarray:
    return np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)


def make_w_mixed(q: int, d: int, k: int) -> np.ndarray:
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    lL = lam_L(q)
    lQ = lam_Q(q)
    w = np.array(1.0)
    for j in range(d):
        w = np.multiply.outer(w, lL if j < d - k else lQ)
    return w * ((vt / q) ** d)


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(u) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def run_monotone_fista(p0: np.ndarray, W_L: np.ndarray, W_E: np.ndarray, pen: float,
                       shape: tuple[int, ...], max_iter: int = 800) -> dict:
    """Monotone-restarted pure-FFT FISTA on non-convex p^T (W_E + pen * W_L) p over Delta."""
    W_tot = W_E + pen * W_L
    # Exact Lipschitz bound for grad = 2 * ifftn(W_tot * fftn(p))
    L_lip = max(1e-8, 2.0 * float(np.max(np.abs(W_tot))))
    step = 0.95 / L_lip

    def eval_obj(pv: np.ndarray) -> tuple[float, float, float, np.ndarray]:
        ph = np.fft.fftn(pv.reshape(shape))
        pwr = ph.real ** 2 + ph.imag ** 2
        f_L = float(np.sum(W_L * pwr))
        f_E = float(np.sum(W_E * pwr))
        return f_E + pen * f_L, f_L, f_E, ph

    p = p0.copy()
    f_cur, fL_cur, fE_cur, ph_cur = eval_obj(p)
    y = p.copy()
    ph_y = ph_cur
    t_f = 1.0

    for it in range(max_iter):
        grad = 2.0 * np.fft.ifftn(ph_y * W_tot).real.ravel()
        p_new = proj_simplex(y - step * grad)
        f_new, fL_new, fE_new, ph_new = eval_obj(p_new)
        if f_new > f_cur + 1e-15:
            # Monotone restart from p!
            grad_p = 2.0 * np.fft.ifftn(ph_cur * W_tot).real.ravel()
            p_fb = proj_simplex(p - step * grad_p)
            f_fb, fL_fb, fE_fb, ph_fb = eval_obj(p_fb)
            if f_fb <= f_cur:
                diff = float(np.max(np.abs(p_fb - p)))
                p, f_cur, fL_cur, fE_cur, ph_cur = p_fb, f_fb, fL_fb, fE_fb, ph_fb
                y, ph_y, t_f = p.copy(), ph_cur, 1.0
                if diff < 1e-11:
                    break
            else:
                break
        else:
            diff = float(np.max(np.abs(p_new - p)))
            t_new = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_f * t_f))
            beta = (t_f - 1.0) / t_new
            y = p_new + beta * (p_new - p)
            ph_y = np.fft.fftn(y.reshape(shape))
            p, f_cur, fL_cur, fE_cur, ph_cur = p_new, f_new, fL_new, fE_new, ph_new
            t_f = t_new
            if diff < 1e-11 and it >= 30:
                break

    # Final exact KKT residual
    grad = 2.0 * np.fft.ifftn(ph_cur * W_tot).real.ravel()
    kkt = float(np.max(float(np.dot(p, grad)) - grad))
    d = len(shape)
    delta = fL_cur - 1.0
    E_dk = fE_cur
    tot = fL_cur + fE_cur
    return {
        "delta": delta, "E_dk": E_dk, "tot": tot,
        "log_delta_rate": math.log(max(fL_cur, 1e-30)) / d,
        "log_tot_rate": math.log(max(tot, 1e-30)) / d,
        "psi_lb": (VT_C7 ** d) / max(tot, 1e-30),
        "log_psi_rate": LN_VT7 - math.log(max(tot, 1e-30)) / d,
        "kkt": kkt, "n_supp": int(np.sum(p > 1e-9)),
    }


def _solve_dk_worker(args: tuple) -> dict:
    d, k, pen_list, seeds_info = args
    shape = (7,) * d
    N = 7 ** d
    W_L = make_w_mixed(7, d, 0)
    W_M = make_w_mixed(7, d, k)
    W_E = W_M - W_L

    lean_sets = load_lean_sets(REPO)
    p_lean = pts_to_prob(lean_sets[d], 7, d)

    # Also build product/fiber seeds
    prod_seeds = [p_lean]
    if d >= 4:
        # I_{d-2} x I_2
        A, B = lean_sets[d - 2], lean_sets[2]
        prod_pts = np.vstack([np.hstack([np.repeat(A[i:i+1], len(B), axis=0), B]) for i in range(len(A))])
        prod_seeds.append(pts_to_prob(prod_pts, 7, d))
    if d >= 5:
        # I_{d-3} x I_3
        A, B = lean_sets[d - 3], lean_sets[3]
        prod_pts = np.vstack([np.hstack([np.repeat(A[i:i+1], len(B), axis=0), B]) for i in range(len(A))])
        prod_seeds.append(pts_to_prob(prod_pts, 7, d))

    # Build perturbation + random seeds
    seed_vecs: list[tuple[str, np.ndarray]] = []
    for idx_ps, pv in enumerate(prod_seeds):
        seed_vecs.append((f"lean_prod_{idx_ps}", pv))
    rng = np.random.default_rng(37000 + d * 100 + k)
    for eps in [0.01, 0.05, 0.2, 0.5]:
        noise = rng.exponential(1.0, size=N)
        noise /= np.sum(noise)
        seed_vecs.append((f"lean_eps{eps}", (1.0 - eps) * p_lean + eps * noise))
    # Sparse noisy perturbations inside/near I_d
    for trial in range(4):
        p_sp = p_lean.copy()
        extra = rng.random(N) < min(1.0, 2.0 * len(lean_sets[d]) / N)
        p_sp[extra] += rng.exponential(0.5 / len(lean_sets[d]), size=int(np.sum(extra)))
        p_sp /= np.sum(p_sp)
        seed_vecs.append((f"lean_sp_{trial}", p_sp))

    n_rand = seeds_info
    max_it = 1200 if d <= 5 else 350
    for r in range(n_rand):
        pv = rng.exponential(1.0, size=N)
        if r % 2 == 0:
            # Sparse random seed
            k_sp = int(rng.integers(max(3, int(0.5 * len(lean_sets[d]))), min(N, int(2.5 * len(lean_sets[d])) + 1)))
            mask = np.zeros(N, dtype=bool)
            mask[rng.choice(N, size=k_sp, replace=False)] = True
            pv *= mask
        pv /= np.sum(pv)
        seed_vecs.append((f"rand_{r}", pv))

    # 1. Global Psi_{d,k} (pen = 1.0 minimizes f_L + f_E = vt^d * p^T M_{d,k} p!)
    best_glob = None
    best_seed_name = ""
    for sname, pv in seed_vecs:
        it_lim = max_it if d <= 5 else (250 if sname.startswith("lean") else 180)
        res = run_monotone_fista(pv, W_L, W_E, 1.0, shape, max_iter=it_lim)
        if best_glob is None or res["tot"] < best_glob["tot"]:
            best_glob = res
            best_seed_name = sname
    best_glob["best_seed"] = best_seed_name

    # 2. Pareto frontier (log_delta_rate, log_tot_rate) across penalty sweep
    pareto_pts = [(best_glob["log_delta_rate"], best_glob["log_tot_rate"], best_glob["delta"], best_glob["E_dk"], 1.0)]
    for pen in pen_list:
        if d == 6 and len(seed_vecs) > 10:
            sub_seeds = [sv for sv in seed_vecs if sv[0].startswith("lean")][:5] + seed_vecs[-4:]
        else:
            sub_seeds = [seed_vecs[0], seed_vecs[2], seed_vecs[4]] + seed_vecs[10:18]
        for sname, pv in sub_seeds:
            it_lim = 800 if d <= 5 else 200
            res = run_monotone_fista(pv, W_L, W_E, pen, shape, max_iter=it_lim)
            pareto_pts.append((res["log_delta_rate"], res["log_tot_rate"], res["delta"], res["E_dk"], pen))

    # Sample proper log-rate off-face tau_{d,k}^{log}(eta) = min { log_tot_rate : log_delta_rate <= eta }
    etas = [0.0, 0.001, 0.005, 0.010, 0.015, 0.01789035, 0.025, 0.05]
    tau_log = {}
    for eta in etas:
        feas = [pt for pt in pareto_pts if pt[0] <= eta + 1e-10]
        if feas:
            bp = min(feas, key=lambda x: x[1])
            tau_log[f"{eta:.5f}"] = {
                "log_tot_rate": bp[1], "log_delta_rate": bp[0],
                "delta": bp[2], "E_dk": bp[3], "pen": bp[4],
                "gap_vs_alpha": bp[1] - (LN_VT7 - math.log(len(lean_sets[d])) / d),
            }
        else:
            tau_log[f"{eta:.5f}"] = None

    return {
        "d": d, "k": k, "theta": k / float(d), "N": N,
        "alpha_lean": int(len(lean_sets[d])),
        "alpha_log_rate": math.log(len(lean_sets[d])) / d,
        "global": best_glob,
        "tau_log": tau_log,
    }


def main() -> None:
    t0 = time.perf_counter()
    # 1. Exact Lean-set verification & C_5^4 keyed-flat calibration control
    lean_sets = load_lean_sets(REPO)
    lean_checks = {}
    for d in [2, 3, 4, 5, 6]:
        p = pts_to_prob(lean_sets[d], 7, d)
        ph = np.fft.fftn(p.reshape((7,) * d))
        pwr = ph.real ** 2 + ph.imag ** 2
        W_L = make_w_mixed(7, d, 0)
        fL = float(np.sum(W_L * pwr))
        max_E = 0.0
        for k in range(1, d + 1):
            W_E = make_w_mixed(7, d, k) - W_L
            fE = float(np.sum(W_E * pwr))
            max_E = max(max_E, abs(fE))
        assert max_E < 1e-11, f"Nonzero E on Lean I_{len(lean_sets[d])}: {max_E}"
        assert abs(fL - (VT_C7 ** d) / len(lean_sets[d])) < 1e-10
        lean_checks[f"C7_{d}_I{len(lean_sets[d])}"] = {
            "alpha_lean": int(len(lean_sets[d])),
            "vt_pow_d_over_alpha": fL,
            "max_abs_E_dk": max_E,
            "log_tot_rate_lean": math.log(fL) / d,
        }
        print(f"[Lean check C7^{d} I_{len(lean_sets[d])}] fL={fL:.6f}, max|E|={max_E:.2e}, log_tot_rate={math.log(fL)/d:.6f}", flush=True)

    # C_5^4 keyed-flat control
    c5_kf = np.array([(a, (2 * a) % 5, (b + a * a) % 5, (2 * b) % 5)
                      for a in range(5) for b in range(5)], dtype=np.uint8)
    p_c5 = pts_to_prob(c5_kf, 5, 4)
    ph_c5 = np.fft.fftn(p_c5.reshape((5,) * 4))
    pwr_c5 = ph_c5.real ** 2 + ph_c5.imag ** 2
    c5_max_err = 0.0
    for k in range(5):
        wk = make_w_mixed(5, 4, k)
        val = float(np.sum(wk * pwr_c5))
        c5_max_err = max(c5_max_err, abs(val - 1.0))
    assert c5_max_err < 1e-12
    print(f"[Calibration C_5^4 KF] max|vt^4 p^T M_k p - 1| = {c5_max_err:.2e}", flush=True)

    # 2. Launch parallel jobs across all 32 cores!
    pen_list_small = [0.2, 0.5, 2.0, 5.0, 15.0, 50.0, 200.0, 1000.0, 10000.0]
    pen_list_d6 = [0.5, 2.0, 10.0, 100.0, 1000.0]
    tasks = []
    for d in [2, 3, 4, 5]:
        n_rand = 32 if d <= 4 else 24
        for k in range(1, d + 1):
            tasks.append((d, k, pen_list_small, n_rand))
    for k in range(1, 7):
        tasks.append((6, k, pen_list_d6, 8))

    print(f"Dispatching {len(tasks)} (d,k) Track M global tasks across {min(N_CORES, len(tasks))} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=min(N_CORES, len(tasks))) as ex:
        results = list(ex.map(_solve_dk_worker, tasks))
    results.sort(key=lambda r: (r["d"], r["k"]))

    # Verify global invariant: Psi_{d,k} >= alpha_Lean(C_7^d) - 1e-6!
    for r in results:
        g = r["global"]
        assert g["psi_lb"] >= r["alpha_lean"] - 1e-5, f"BUG at ({r['d']},{r['k']}): Psi={g['psi_lb']} < {r['alpha_lean']}"
        print(f"  [({r['d']},{r['k']}) th={r['theta']:.3f}] Psi={g['psi_lb']:.4f} (vs I_{r['alpha_lean']}), log_psi_rt={g['log_psi_rate']:.6f}, log_tot_rt={g['log_tot_rate']:.6f}, log_del_rt={g['log_delta_rate']:.6f}, seed={g['best_seed']}, kkt={g['kkt']:.2e}", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "VT_C7": VT_C7,
        "LN_VT7": LN_VT7,
        "c5_4_kf_max_err": c5_max_err,
        "lean_checks": lean_checks,
        "results": results,
    }
    (HERE / "move37b_trackm_global_lograte_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 37B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
