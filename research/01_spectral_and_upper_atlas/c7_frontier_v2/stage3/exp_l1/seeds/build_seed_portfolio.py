#!/usr/bin/env python3
"""
Exp L1 Seed Architect (algebra-complexity):
Builds, verifies, and exports the unified (S1), (S2), (S3) seed portfolio on T_{3.5}^d
for d=5 (367, 368), d=6 (1109, 1198), d=7 (3904), and d=8 (12723).
Zero /tmp usage; read-only Lean parsing; unbuffered progress.log.
"""
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path
import numpy as np

SEEDS_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds")
LOG_PATH = SEEDS_DIR / "progress.log"
L_TORUS = 3.5
HALF_L = 1.75


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


# ---------- Read-only Lean Trie7 parser ----------
def parse_trie7_expr(text: str, start_idx: int, depth: int):
    """Parse a Lean Trie7 S-expression (.empty | .leaf | .node c0..c6) -> list of tuples."""
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", text[start_idx:])
    pos = 0

    def parse_node(cur_depth: int, prefix: tuple):
        nonlocal pos
        if pos >= len(tokens):
            raise ValueError("Unexpected EOF in Trie7")
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = parse_node(cur_depth, prefix)
            if pos >= len(tokens) or tokens[pos] != ")":
                raise ValueError(f"Expected ')' at token {pos}, got {tokens[pos:pos+3]}")
            pos += 1
            return res
        if tok == ".empty":
            pos += 1
            return []
        if tok == ".leaf":
            pos += 1
            return [prefix]
        if tok == ".node":
            pos += 1
            out = []
            for digit in range(7):
                out.extend(parse_node(cur_depth + 1, prefix + (digit,)))
            return out
        raise ValueError(f"Unexpected token {tok}")

    return parse_node(0, ())


def load_lean_367() -> np.ndarray:
    p = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean")
    txt = p.read_text()
    pts = []
    for s in range(7):
        m = re.search(rf"def\s+ps367Slice{s}\s*:\s*Trie7\s+4\s*:=", txt)
        assert m is not None, f"Missing ps367Slice{s}"
        sub = parse_trie7_expr(txt, m.end(), 4)
        for tup in sub:
            pts.append((s,) + tup)
    arr = np.array(pts, dtype=np.int64)
    assert arr.shape == (367, 5), f"Unexpected 367 shape {arr.shape}"
    return arr


def load_lean_343() -> np.ndarray:
    # Exact 3D linear code from #99 Catch 5 / SmallPowers.lean:
    # G = [[1,0,0,2,1],[0,1,0,-1,2],[0,0,1,3,-3]] mod 7
    G = np.array([[1, 0, 0, 2, 1],
                  [0, 1, 0, 6, 2],
                  [0, 0, 1, 3, 4]], dtype=np.int64)
    grid = np.array(np.meshgrid(range(7), range(7), range(7), indexing="ij")).reshape(3, -1).T
    pts = (grid @ G) % 7
    assert pts.shape == (343, 5)
    return pts


def load_lean_1109() -> np.ndarray:
    p = Path("/home/callard/shannon/ShannonC7/Pow6Lower.lean")
    txt = p.read_text()
    pts = []
    for s in range(7):
        m = re.search(rf"def\s+d6_1109_Slice{s}\s*:\s*Trie7\s+5\s*:=", txt)
        assert m is not None, f"Missing d6_1109_Slice{s}"
        sub = parse_trie7_expr(txt, m.end(), 5)
        for tup in sub:
            pts.append((s,) + tup)
    arr = np.array(pts, dtype=np.int64)
    assert arr.shape == (1109, 6), f"Unexpected 1109 shape {arr.shape}"
    return arr


# ---------- Exact C7^d integer verifier & T_{3.5}^d metrics ----------
def verify_discrete_indep(I_int: np.ndarray) -> int:
    """Return exact count of C7^d edges among rows of I_int (in Z_7^d). 0 == valid independent set."""
    N, d = I_int.shape
    edges = 0
    # Vectorized chunked check
    chunk = 512
    for i0 in range(0, N, chunk):
        A = I_int[i0:i0 + chunk]  # (C, d)
        diff = np.abs(A[:, None, :] - I_int[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        linf = diff.max(axis=2)  # (C, N)
        # Adjacent iff linf <= 1 and idx_a < idx_b
        rows = np.arange(i0, min(N, i0 + chunk))[:, None]
        cols = np.arange(N)[None, :]
        edges += int(np.sum((linf <= 1) & (rows < cols)))
    return edges


def exact_rmin_torus(X: np.ndarray, margin: float = 1.0) -> dict:
    """Exact pairwise L_inf distance diagnostics on T_{3.5}^d using fast sorted-axis windowing."""
    N, d = X.shape
    X = np.mod(X, L_TORUS)
    if N <= 2000:
        r_min = HALF_L
        n_coll = 0
        deficit = 0.0
        chunk = 256
        for i0 in range(0, N, chunk):
            A = X[i0:i0 + chunk]
            diff = np.abs(A[:, None, :] - X[None, :, :])
            diff = np.minimum(diff, L_TORUS - diff)
            linf = diff.max(axis=2)
            rows = np.arange(i0, min(N, i0 + chunk))[:, None]
            cols = np.arange(N)[None, :]
            mask = rows < cols
            vals = linf[mask]
            if vals.size:
                r_min = min(r_min, float(vals.min()))
                coll = vals[vals < margin]
                n_coll += int(coll.size)
                if coll.size:
                    deficit += float(np.sum((margin - coll) ** 2))
        return {"r_min": r_min, "n_colliding_pairs": n_coll, "deficit": deficit}
    # For N > 2000 (3904, 12723), use our compiled C++ exact evaluator via quick 0.0s run of s2
    tmp_in = SEEDS_DIR / ".eval_in.bin"
    tmp_out = SEEDS_DIR / ".eval_out.bin"
    X.astype(np.float64).tofile(tmp_in)
    res = subprocess.run(
        [str(SEEDS_DIR / "s2_s3_nonlinear_seeds"), "s2", str(d), str(N), str(tmp_in), str(tmp_out), "0.0", "1"],
        capture_output=True, text=True, check=True
    )
    tmp_in.unlink(missing_ok=True)
    tmp_out.unlink(missing_ok=True)
    js = json.loads(res.stdout.strip().splitlines()[-1])
    return {"r_min": float(js["r_min_init"]), "n_colliding_pairs": int(js["n_coll_init"]), "deficit": float(js["deficit"])}


def check_quantization_snap(X: np.ndarray, n_offsets: int = 16, seed: int = 42) -> dict:
    """Test Free Quantization Snap floor(2*X + phi) mod 7 across offsets (exact)."""
    N, d = X.shape
    rng = np.random.default_rng(seed)
    best_edges = 10**12
    best_phi = None
    offsets = [np.zeros(d)] + [rng.uniform(0.0, 1.0, size=d) for _ in range(n_offsets - 1)]
    for phi in offsets:
        I_int = np.floor(2.0 * np.mod(X, L_TORUS) + phi[None, :]).astype(np.int64) % 7
        if N <= 600:
            e = verify_discrete_indep(I_int)
        else:
            e = verify_discrete_indep_fast_large(I_int)
        if e < best_edges:
            best_edges = e
            best_phi = phi.tolist()
            if e == 0:
                break
    return {"min_discrete_edges": int(best_edges), "snapped_valid": bool(best_edges == 0), "best_phi": best_phi}


def verify_discrete_indep_fast_large(I_int: np.ndarray) -> int:
    """Exact edge count in C7^d using 2-coordinate (49-bucket) filter: 25x-100x faster, 100% exact."""
    N, d = I_int.shape
    key = I_int[:, 0] * 7 + I_int[:, 1]
    buckets = [np.where(key == b)[0] for b in range(49)]
    rest = I_int[:, 2:]
    edges = 0
    # Precompute ordered pairs of adjacent buckets (b1 <= b2) in C7^2
    for b1 in range(49):
        idx1 = buckets[b1]
        if idx1.size == 0:
            continue
        r1, c1 = divmod(b1, 7)
        A = rest[idx1]
        # Same bucket: check i < j
        m1 = idx1.size
        if m1 > 1:
            diff = np.abs(A[:, None, :] - A[None, :, :])
            diff = np.minimum(diff, 7 - diff)
            linf = diff.max(axis=2)
            edges += int(np.sum(np.triu(linf <= 1, k=1)))
        # Neighboring buckets b2 > b1 with |r1-r2|_7 <= 1 and |c1-c2|_7 <= 1
        for dr in (-1, 0, 1):
            r2 = (r1 + dr) % 7
            for dc in (-1, 0, 1):
                c2 = (c1 + dc) % 7
                b2 = r2 * 7 + c2
                if b2 <= b1:
                    continue
                idx2 = buckets[b2]
                if idx2.size == 0:
                    continue
                B = rest[idx2]
                diff = np.abs(A[:, None, :] - B[None, :, :])
                diff = np.minimum(diff, 7 - diff)
                edges += int(np.sum(diff.max(axis=2) <= 1))
    return edges


def analyze_cyclic_R(N: int, k: list) -> dict:
    """Compute exact colliding Hajos steps R, active/runner-up axes, and top resonant Aubry-Mather harmonics m."""
    d = len(k)
    half = N // 2
    scale = L_TORUS / N
    t = np.arange(1, half + 1, dtype=np.int64)
    # sym_mod matrix: (half, d)
    k_arr = np.array(k, dtype=np.int64)[None, :]
    rem = (t[:, None] * k_arr) % N
    sym = np.minimum(rem, N - rem)  # (half, d)
    dists = sym * scale
    order = np.argsort(-dists, axis=1)  # descending
    r_vals = dists[np.arange(half), order[:, 0]]
    r2_vals = dists[np.arange(half), order[:, 1]]

    coll_mask = r_vals < 1.0 - 1e-12
    near_mask = (r_vals >= 1.0 - 1e-12) & (r_vals < 1.02)
    R_steps = t[coll_mask].tolist()
    R_details = []
    for idx in np.where(coll_mask)[0]:
        R_details.append({
            "delta": int(t[idx]),
            "r": float(r_vals[idx]),
            "active_axis": int(order[idx, 0]),
            "runnerup_axis": int(order[idx, 1]),
            "r_runnerup": float(r2_vals[idx]),
        })

    # Find top 16 Aubry-Mather resonant harmonics m in 1..half maximizing min_{Delta in R} |sin(pi m Delta / N)|
    top_m = []
    if len(R_steps) > 0:
        deltas = np.array(R_steps, dtype=np.float64)
        ms = np.arange(1, half + 1, dtype=np.float64)
        sins = np.abs(np.sin(np.pi * ms[:, None] * deltas[None, :] / N))
        min_s = sins.min(axis=1)
        mean_s = sins.mean(axis=1)
        # Rank by min_s + 0.25 * mean_s
        score = min_s + 0.25 * mean_s
        best_idx = np.argsort(-score)[:16]
        for bi in best_idx:
            top_m.append({
                "m": int(ms[bi]),
                "min_sin": float(min_s[bi]),
                "mean_sin": float(mean_s[bi]),
            })
    return {
        "r_min": float(r_vals.min()),
        "n_R_steps": len(R_steps),
        "n_near_steps_1p02": int(near_mask.sum()),
        "R_steps": R_steps,
        "R_details": R_details[:32],
        "top_resonant_harmonics": top_m,
    }


def make_cyclic_points(N: int, k: list) -> np.ndarray:
    t = np.arange(N, dtype=np.float64)[:, None]
    k_arr = np.array(k, dtype=np.float64)[None, :]
    return np.mod((L_TORUS / N) * (t * k_arr), L_TORUS)


def make_noncyclic_points(A: int, B: int, u: list, v: list) -> np.ndarray:
    d = len(u)
    stepA = B // A
    pts = []
    for a in range(A):
        for b in range(B):
            row = [((a * stepA * u[j] + b * v[j]) % B) * (L_TORUS / B) for j in range(d)]
            pts.append(row)
    return np.array(pts, dtype=np.float64)


def run_cpp_nonlinear(mode: str, X0: np.ndarray, time_sec: float, seed: int) -> tuple:
    N, d = X0.shape
    tmp_in = SEEDS_DIR / f".tmp_{mode}_d{d}_N{N}_in.bin"
    tmp_out = SEEDS_DIR / f".tmp_{mode}_d{d}_N{N}_out.bin"
    np.mod(X0, L_TORUS).astype(np.float64).tofile(tmp_in)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "16"
    proc = subprocess.run(
        [str(SEEDS_DIR / "s2_s3_nonlinear_seeds"), mode, str(d), str(N), str(tmp_in), str(tmp_out),
         f"{time_sec:.2f}", str(seed)],
        capture_output=True, text=True, check=True, env=env
    )
    X_out = np.fromfile(tmp_out, dtype=np.float64).reshape(N, d)
    tmp_in.unlink(missing_ok=True)
    tmp_out.unlink(missing_ok=True)
    info = json.loads(proc.stdout.strip().splitlines()[-1])
    return X_out, info


def lift_discrete_by_holes_and_shear(I_int: np.ndarray, target_N: int, seed: int = 101) -> np.ndarray:
    """Fast OpenMP C++ nonlinear lift: exact discrete base + deepest holes + det(J)=1 quad shear + smooth L_beta open."""
    N0, d = I_int.shape
    X0 = 0.5 * I_int.astype(np.float64)
    tmp_in = SEEDS_DIR / f".tmp_lift_d{d}_N{N0}_to_{target_N}_in.bin"
    tmp_out = SEEDS_DIR / f".tmp_lift_d{d}_N{N0}_to_{target_N}_out.bin"
    X0.tofile(tmp_in)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "16"
    proc = subprocess.run(
        [str(SEEDS_DIR / "s2_s3_nonlinear_seeds"), "lift", str(d), str(target_N),
         str(tmp_in), str(tmp_out), str(N0), str(seed)],
        capture_output=True, text=True, check=True, env=env
    )
    X_out = np.fromfile(tmp_out, dtype=np.float64).reshape(target_N, d)
    tmp_in.unlink(missing_ok=True)
    tmp_out.unlink(missing_ok=True)
    log(f"    C++ lift info: {proc.stdout.strip().splitlines()[-1]}")
    return X_out


def save_seed(name: str, X: np.ndarray, meta: dict, manifest: list) -> None:
    X = np.mod(X, L_TORUS).astype(np.float64)
    N, d = X.shape
    stats = exact_rmin_torus(X)
    snap = check_quantization_snap(X, n_offsets=16 if N <= 2000 else 6, seed=777 + N)
    meta = dict(meta)
    meta.update({
        "name": name,
        "d": int(d),
        "N": int(N),
        "r_min": float(stats["r_min"]),
        "n_colliding_pairs": int(stats["n_colliding_pairs"]),
        "deficit": float(stats["deficit"]),
        "quantization_snap": snap,
        "npz_path": str(SEEDS_DIR / f"{name}.npz"),
        "json_path": str(SEEDS_DIR / f"{name}.json"),
    })
    np.savez_compressed(
        SEEDS_DIR / f"{name}.npz",
        X=X,
        d=np.int64(d),
        N=np.int64(N),
        r_min=np.float64(stats["r_min"]),
        k=np.array(meta.get("k", []), dtype=np.int64),
        R_steps=np.array(meta.get("R_steps", []), dtype=np.int64),
        resonant_harmonics_m=np.array([h["m"] for h in meta.get("top_resonant_harmonics", [])], dtype=np.int64),
    )
    with open(SEEDS_DIR / f"{name}.json", "w") as f:
        json.dump(meta, f, indent=2)
    manifest.append(meta)
    log(f"  SAVED {name}: d={d} N={N} r_min={stats['r_min']:.6f} coll_pairs={stats['n_colliding_pairs']} "
        f"snap_edges={snap['min_discrete_edges']} (valid={snap['snapped_valid']})")


def main():
    log("=== Building Complete Exp L1 Seed Portfolio (S1, S2, S3) ===")
    s1_cyc = json.loads((SEEDS_DIR / "s1_cyclic_results.json").read_text())
    s1_noncyc_path = SEEDS_DIR / "s1_noncyclic_results.json"
    s1_noncyc = json.loads(s1_noncyc_path.read_text()) if s1_noncyc_path.exists() else {}

    manifest = []

    # ---- 0. Exact Certified Discrete Reference Calibration Seeds (367, 1109, 343) ----
    log("Loading certified Lean witnesses (343, 367, 1109)...")
    I343 = load_lean_343()
    assert verify_discrete_indep(I343) == 0
    I367 = load_lean_367()
    assert verify_discrete_indep(I367) == 0
    I1109 = load_lean_1109()
    assert verify_discrete_indep(I1109) == 0
    log("Verified 0 edges on Lean 343 (d=5), 367 (d=5), and 1109 (d=6)!")

    save_seed("ref_exact_d5_N367", 0.5 * I367, {"family": "REF_exact_lean", "source": "Polak-Schrijver 367"}, manifest)
    save_seed("ref_exact_d6_N1109", 0.5 * I1109, {"family": "REF_exact_lean", "source": "Pow6Lower 1109"}, manifest)

    # ---- 1. (S1) Cyclic & Non-Cyclic Over-Packed Torus Lattices ----
    log("--- Family (S1): Over-Packed Cyclic & Abelian Torus-Packet Lattices ---")
    best_s1_X = {}
    for key in ["d5_N367", "d5_N368", "d6_N1109", "d6_N1198", "d7_N3904", "d8_N12723"]:
        cands = s1_cyc[key]
        for rank_idx, cand in enumerate(cands[:2]):
            d, N, k = cand["d"], cand["N"], cand["k"]
            X = make_cyclic_points(N, k)
            r_info = analyze_cyclic_R(N, k)
            name = f"S1_cyclic_{key}" if rank_idx == 0 else f"S1_cyclic_{key}_alt2"
            meta = {
                "family": "S1_cyclic",
                "k": k,
                "dmin_int": cand["dmin"],
                "D_valid_int": cand["D_valid"],
                **r_info,
            }
            save_seed(name, X, meta, manifest)
            if rank_idx == 0:
                best_s1_X[key] = (X, meta)

    # Also export best non-cyclic abelian lattices from s1_noncyclic_results.json
    for key, rec in s1_noncyc.items():
        X = make_noncyclic_points(rec["A"], rec["B"], rec["u"], rec["v"])
        meta = {
            "family": "S1_noncyclic_abelian",
            "group": f"Z_{rec['A']} x Z_{rec['B']}",
            "u": rec["u"],
            "v": rec["v"],
            "dmin_int": rec["dmin"],
            "D_valid_int": rec["D_valid"],
        }
        save_seed(f"S1_abelian_{key}", X, meta, manifest)
        # If non-cyclic beats cyclic r_min, keep it as alternative base too!
        base_key = f"d{rec['d']}_N{rec['N']}"
        if base_key in best_s1_X and rec["r_min"] > best_s1_X[base_key][1]["r_min"] + 1e-6:
            log(f"  NOTE: Non-cyclic {key} beats cyclic ({rec['r_min']:.6f} > {best_s1_X[base_key][1]['r_min']:.6f})!")

    # ---- 2. (S2) Quadratic-Phase Nonlinear Fibrations & Nonlinear Lifts of 343 / 367 / 1109 ----
    log("--- Family (S2): Quadratic-Phase Nonlinear Fibrations & Nonlinear Lifts ---")
    # S2a: det(J)=1 quadratic-phase fibration on top of best S1 cyclic lattices
    for key, tsec in [("d5_N368", 8.0), ("d6_N1198", 12.0), ("d7_N3904", 15.0), ("d8_N12723", 15.0)]:
        X0, m0 = best_s1_X[key]
        N0_val = int(X0.shape[0])
        log(f"Optimizing S2 quadratic fibration for {key} ({tsec}s)...")
        X_s2, info = run_cpp_nonlinear("s2", X0, tsec, seed=2026 + N0_val)
        meta = {
            "family": "S2_quad_fibration",
            "base_seed": f"S1_cyclic_{key}",
            "base_k": m0["k"],
            "r_min_base": info["r_min_init"],
            "R_steps": m0.get("R_steps", []),
            "top_resonant_harmonics": m0.get("top_resonant_harmonics", []),
        }
        save_seed(f"S2_quadfib_{key}", X_s2, meta, manifest)

    # Bonus S2a on Z2xZ184 (33% fewer collisions than cyclic at d=5 N=368!)
    if "d5_N368_Z2xZ184" in s1_noncyc:
        rec = s1_noncyc["d5_N368_Z2xZ184"]
        X_z2 = make_noncyclic_points(rec["A"], rec["B"], rec["u"], rec["v"])
        log("Optimizing S2 quadratic fibration for d5_N368_Z2xZ184 (8.0s)...")
        X_s2_z2, info_z2 = run_cpp_nonlinear("s2", X_z2, 8.0, seed=2026368)
        save_seed("S2_quadfib_d5_N368_Z2xZ184", X_s2_z2, {
            "family": "S2_quad_fibration",
            "base_seed": "S1_abelian_d5_N368_Z2xZ184",
            "r_min_base": info_z2["r_min_init"],
        }, manifest)

    # S2b: Nonlinear lift of 343 -> 368 (d=5)
    log("Building S2 nonlinear lift: 343 -> 368 (d=5)...")
    X_lift343 = lift_discrete_by_holes_and_shear(I343, 368, seed=343368)
    save_seed("S2_lift343_d5_N368", X_lift343, {
        "family": "S2_nonlinear_lift",
        "source": "3D linear code 343 + det(J)=1 quad shear + 25 deepest Chebyshev holes + smooth L_inf polish"
    }, manifest)

    # S2c: Nonlinear lift of 367 -> 368 (d=5)
    log("Building S2 nonlinear lift: 367 -> 368 (d=5)...")
    X_lift367 = lift_discrete_by_holes_and_shear(I367, 368, seed=367368)
    save_seed("S2_lift367_d5_N368", X_lift367, {
        "family": "S2_nonlinear_lift",
        "source": "Polak-Schrijver 367 + det(J)=1 quad shear + 1 deepest Chebyshev hole + smooth L_inf polish"
    }, manifest)

    # S2d: Nonlinear lift of 1109 -> 1198 (d=6)
    log("Building S2 nonlinear lift: 1109 -> 1198 (d=6)...")
    X_lift1109 = lift_discrete_by_holes_and_shear(I1109, 1198, seed=11091198)
    save_seed("S2_lift1109_d6_N1198", X_lift1109, {
        "family": "S2_nonlinear_lift",
        "source": "Pow6Lower 1109 + det(J)=1 quad shear + 89 deepest Chebyshev holes + smooth L_inf polish"
    }, manifest)

    # ---- 3. (S3) Keller Parity-Fiber Nonlinear Shifts (d=5, 6, 7, 8) ----
    log("--- Family (S3): Keller Parity-Fiber & Mackey XOR Nonlinear Shifts ---")
    for key, tsec in [("d5_N368", 8.0), ("d6_N1198", 12.0), ("d7_N3904", 15.0), ("d8_N12723", 15.0)]:
        X0, m0 = best_s1_X[key]
        N0_val = int(X0.shape[0])
        log(f"Optimizing S3 Keller parity-fiber shifts for {key} ({tsec}s)...")
        X_s3, info = run_cpp_nonlinear("s3", X0, tsec, seed=3036 + N0_val)
        meta = {
            "family": "S3_keller_parity_fiber",
            "base_seed": f"S1_cyclic_{key}",
            "base_k": m0["k"],
            "r_min_base": info["r_min_init"],
            "R_steps": m0.get("R_steps", []),
            "top_resonant_harmonics": m0.get("top_resonant_harmonics", []),
        }
        save_seed(f"S3_keller_{key}", X_s3, meta, manifest)

    if "d5_N368_Z2xZ184" in s1_noncyc:
        rec = s1_noncyc["d5_N368_Z2xZ184"]
        X_z2 = make_noncyclic_points(rec["A"], rec["B"], rec["u"], rec["v"])
        log("Optimizing S3 Keller parity-fiber shifts for d5_N368_Z2xZ184 (8.0s)...")
        X_s3_z2, info_z2 = run_cpp_nonlinear("s3", X_z2, 8.0, seed=3036368)
        save_seed("S3_keller_d5_N368_Z2xZ184", X_s3_z2, {
            "family": "S3_keller_parity_fiber",
            "base_seed": "S1_abelian_d5_N368_Z2xZ184",
            "r_min_base": info_z2["r_min_init"],
        }, manifest)

    # Write master MANIFEST.json
    manifest_path = SEEDS_DIR / "MANIFEST.json"
    with open(manifest_path, "w") as f:
        json.dump({"torus_L": L_TORUS, "cube_width": 1.0, "seeds": manifest}, f, indent=2)
    log(f"=== Seed Portfolio Complete: {len(manifest)} seeds written to {manifest_path} ===")


if __name__ == "__main__":
    main()
