#!/usr/bin/env python3
"""
Probe 2B: Keller-Transition Multi-Fiber Chiral Bundles & Soft-Waveguide Full-Torus Strike
  Step A: Chiral Fiber Dictionary (Phi_2^{excess} = 0, (1,3,6)-compatible, rank-1/2/3 in d=7..10)
          Explicitly verifies set(L_a) != set(L_b) and measures cross-fiber vs parallel adjacency density.
  Step B: Compiles and runs 16-thread C++17+OpenMP engine (chiral_fiber_bundle.cpp):
          - Exp 2B-1: d=7 Soft-Waveguide Full-Torus Chiral Strike (lifting d7_3426 out of rigid Z_7)
          - Exp 2B-2: d=8 Keller-Transition Multi-Fiber Chiral Bundle vs Single-Lattice Control
          - Exp 2B-3: Dimension Scaling Curve d = 7 -> 8 -> 9 -> 10
  Saves verified raw integer witnesses (0 duplicates, 0 C_7^d edges, |S cap -S| = 0) and cleans up $SCR.
"""

import json
import math
import os
import subprocess
import time
import numpy as np

SCR = "/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch"
TRACK2 = "/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track2_lb"
SEED_D7 = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.txt"
CPP_SRC = os.path.join(TRACK2, "chiral_fiber_bundle.cpp")
BIN_PATH = os.path.join(SCR, "chiral_fiber_bundle")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W1_LOVASZ = np.array([
    1.0,
    0.8019377358048383,
    0.35689586789220944,
    0.0,
    0.0,
    0.35689586789220944,
    0.8019377358048383,
], dtype=np.float64)


def has_pm3(vec: np.ndarray) -> bool:
    """True iff vec (mod 7) has at least one coordinate in {3, 4} (= +-3 mod 7)."""
    return bool(np.any((vec == 3) | (vec == 4)))


def sublattice_from_basis(basis: np.ndarray) -> np.ndarray:
    """Enumerate all 7^r vectors in span_{F_7}(basis)."""
    r, d = basis.shape
    if r == 1:
        t = np.arange(7, dtype=np.int64)[:, None]
        return (t * basis[0:1, :]) % 7
    elif r == 2:
        a, b = np.meshgrid(np.arange(7), np.arange(7), indexing="ij")
        coeffs = np.stack([a.ravel(), b.ravel()], axis=1)  # (49, 2)
        return (coeffs @ basis) % 7
    elif r == 3:
        a, b, c = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
        coeffs = np.stack([a.ravel(), b.ravel(), c.ravel()], axis=1)  # (343, 3)
        return (coeffs @ basis) % 7
    raise ValueError(f"Unsupported rank {r}")


def check_phi2_excess_zero(L: np.ndarray) -> bool:
    """True iff every nonzero vector in L contains +-3 (i.e. 3 or 4 mod 7)."""
    nz = L[np.any(L != 0, axis=1)]
    if len(nz) == 0:
        return False
    return bool(np.all(np.any((nz == 3) | (nz == 4), axis=1)))


def wave_vec_136(d: int) -> np.ndarray:
    """(1, 3, 6)-compatible chiral wave vector in Z_7^d."""
    base = [1, 3, 6, 6, 0, 0, 0, 1, 3, 6]
    return np.array(base[:d], dtype=np.int64)


def build_chiral_fiber_dictionary(d: int, rank: int, K_target: int = 8, seed: int = 2026) -> list[np.ndarray]:
    """
    Construct K_target genuinely distinct (set(L_a) != set(L_b)) Phi_2^{excess} = 0
    (1,3,6)-compatible sublattices of rank r in Z_7^d.
    For rank >= 2, fibers share a common (rank-1)-dim core L_core (Keller shearing!)
    so |L_a + L_b| = 7 * |L_a| instead of |L_a|^2, dramatically reducing cross-fiber collision!
    """
    rng = np.random.default_rng(seed + 100 * d + 10 * rank)
    k_wave = wave_vec_136(d)

    def rand_136_vec() -> np.ndarray:
        """Generate a random vector v in Z_7^d with k_wave . v == 0 mod 7."""
        v = rng.integers(0, 7, size=d, dtype=np.int64)
        # Adjust coordinate 0 (where k_wave[0] == 1) so k_wave . v == 0 mod 7
        dot = int(np.dot(k_wave[1:], v[1:])) % 7
        v[0] = (-dot) % 7
        return v

    # Helper: find a rank-1 Phi_2^{excess}=0 (1,3,6)-compatible generator
    def find_r1_gen() -> np.ndarray:
        for _ in range(50000):
            g = rand_136_vec()
            # Must contain Lee magnitudes 1, 2, 3
            s = set(int(min(x, 7 - x)) for x in g)
            if {1, 2, 3}.issubset(s):
                return g
        raise RuntimeError(f"Failed to find rank-1 generator in d={d}")

    fibers = []
    fiber_sets = []

    if rank == 1:
        for _ in range(200000):
            if len(fibers) >= K_target:
                break
            g = find_r1_gen()
            L = sublattice_from_basis(g[None, :])
            assert check_phi2_excess_zero(L)
            fset = frozenset(map(tuple, L.tolist()))
            if fset not in fiber_sets:
                fibers.append(L)
                fiber_sets.append(fset)
        return fibers

    if rank == 2:
        # Step 1: Find a strong rank-1 core g0 that admits many rank-2 extensions!
        best_core_fibers = []
        for _ in range(30):
            g0 = find_r1_gen()
            cand_fibers = []
            cand_sets = []
            for _ in range(12000):
                if len(cand_fibers) >= K_target:
                    break
                g1 = rand_136_vec()
                basis = np.vstack([g0, g1])
                L = sublattice_from_basis(basis)
                # Ensure rank is actually 2 (49 distinct points)
                fset = frozenset(map(tuple, L.tolist()))
                if len(fset) != 49:
                    continue
                if not check_phi2_excess_zero(L):
                    continue
                if fset not in cand_sets:
                    cand_fibers.append(L)
                    cand_sets.append(fset)
            if len(cand_fibers) > len(best_core_fibers):
                best_core_fibers = cand_fibers
            if len(best_core_fibers) >= K_target:
                break
        # Double-check all distinct and Phi_2^{excess}=0
        seen = set()
        for L in best_core_fibers:
            fset = frozenset(map(tuple, L.tolist()))
            assert len(fset) == 49 and check_phi2_excess_zero(L)
            assert fset not in seen, "Duplicate sublattice detected!"
            seen.add(fset)
        return best_core_fibers

    if rank == 3:
        # Find a Phi_2^{excess}=0 (1,3,6)-compatible rank-2 core (g0, g1) and select K_target
        # distinct C_7^d-independent (0 internal edges!) rank-3 extensions minimizing Phi_2^{excess}
        # (achieving Phi_2^{excess}=0 in d=9,10 and minimum excess in d=8).
        r2_list = build_chiral_fiber_dictionary(d, rank=2, K_target=1, seed=seed + 7)
        L2 = r2_list[0]
        nz2 = L2[np.any(L2 != 0, axis=1)]
        g0 = nz2[0]
        l0_set = set(map(tuple, ((np.arange(7)[:, None] * g0[None, :]) % 7).tolist()))
        g1 = next(v for v in nz2[1:] if tuple(v.tolist()) not in l0_set)

        scored_cands = []
        cand_sets = set()
        for attempt in range(4000):
            g2 = rand_136_vec()
            # Check C_7^d independence (every vector in a*g2 + L2 for a=1..3 has coord in {2,3,4,5})
            ok_c7 = True
            excess = 0
            for a in (1, 2, 3):
                shifted = (L2 + a * g2[None, :]) % 7
                if not np.all(np.any((shifted >= 2) & (shifted <= 5), axis=1)):
                    ok_c7 = False
                    break
                # Count vectors missing +-3 (i.e. {3, 4})
                excess += int(np.sum(~np.any((shifted == 3) | (shifted == 4), axis=1)))
            if not ok_c7:
                continue
            basis = np.vstack([g0, g1, g2])
            L3 = sublattice_from_basis(basis)
            fset = frozenset(map(tuple, L3.tolist()))
            if len(fset) != 343 or fset in cand_sets:
                continue
            cand_sets.add(fset)
            scored_cands.append((excess, L3))
            if len(scored_cands) >= K_target * 4 and sum(1 for e, _ in scored_cands if e == 0) >= K_target:
                break

        scored_cands.sort(key=lambda x: x[0])
        chosen = [L3 for _, L3 in scored_cands[:K_target]]
        seen = set()
        for L in chosen:
            fset = frozenset(map(tuple, L.tolist()))
            nz = L[np.any(L != 0, axis=1)]
            assert len(fset) == 343 and bool(np.all(np.any((nz >= 2) & (nz <= 5), axis=1)))
            assert fset not in seen, "Duplicate rank-3 sublattice detected!"
            seen.add(fset)
        return chosen

    raise ValueError(f"Unsupported rank {rank}")


def measure_cross_fiber_density(L_a: np.ndarray, L_b: np.ndarray, d: int, n_samples: int = 20000, rng=None) -> float:
    """
    Measure adjacency density rho(L_a, L_b) = |(L_a + L_b + {-1,0,1}^d) mod 7| / 7^d
    via exact Monte Carlo sampling of random coset shifts w in Z_7^d.
    """
    if rng is None:
        rng = np.random.default_rng(77)
    # Deduplicated sumset D = L_a + L_b mod 7
    S = (L_a[:, None, :] + L_b[None, :, :]) % 7
    S = S.reshape(-1, d)
    # Unique rows
    D = np.unique(S, axis=0)
    # Sample n_samples random w in Z_7^d and check if any u in D is C_7^d adjacent/equal to w
    W = rng.integers(0, 7, size=(n_samples, d), dtype=np.int64)
    hits = 0
    chunk = 500
    for i in range(0, n_samples, chunk):
        wc = W[i:i + chunk]  # (c, d)
        diff = (wc[:, None, :] - D[None, :, :]) % 7
        adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
        hits += int(np.sum(np.any(adj, axis=1)))
    return float(hits) / float(n_samples)


def write_fibers_file(fibers: list[np.ndarray], path: str):
    K = len(fibers)
    F, d = fibers[0].shape
    with open(path, "w") as f:
        f.write(f"{K} {F} {d}\n")
        for L in fibers:
            for row in L:
                f.write(" ".join(str(int(x)) for x in row) + "\n")


def verify_witness_file(path: str, d: int, brute_force_limit: int = 20000) -> dict:
    """Independent Python verification of witness file: 0 dups, 0 edges (when <= limit), |S cap -S|, Fourier metrics."""
    pts = np.loadtxt(path, dtype=np.int64)
    if pts.ndim == 1:
        pts = pts[None, :]
    M, d_in = pts.shape
    assert d_in == d, f"Expected d={d}, got {d_in}"
    assert np.all((pts >= 0) & (pts < 7)), "Coordinates out of range 0..6"

    # Check duplicates
    order = np.lexsort(pts.T[::-1])
    sp = pts[order]
    dups = int(np.sum(np.all(sp[1:] == sp[:-1], axis=1))) if M > 1 else 0

    # Check chirality |S cap (-S)|
    # Encode as base-7 int64 (7^10 = 282,475,249 fits easily in int64!)
    pows = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    codes = pts @ pows
    neg_codes = ((-pts) % 7) @ pows
    code_set = set(codes.tolist())
    neg_overlap = int(sum(1 for nc in neg_codes.tolist() if nc in code_set))

    # Brute-force edge check for M <= brute_force_limit
    bf_edges = None
    if M <= brute_force_limit:
        edges = 0
        chunk = 512
        for i in range(0, M, chunk):
            A = pts[i:i + chunk]
            B = pts[i:]
            diff = (A[:, None, :] - B[None, :, :]) % 7
            adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
            for r in range(A.shape[0]):
                adj[r, :r + 1] = False
            edges += int(np.sum(adj))
        bf_edges = edges

    # Exact 1D+2D Fourier metrics
    e1 = 0.0
    b1_lov = 0.0
    maxF = 0.0
    for i in range(d):
        cnt = np.bincount(pts[:, i], minlength=7).astype(np.float64)
        F = np.abs(np.fft.fft(cnt)) / M
        for k in range(1, 7):
            v = float(F[k])
            if v > maxF:
                maxF = v
            e1 += v * v
            b1_lov += W1_LOVASZ[k] * v * v

    e2 = 0.0
    b2_lov = 0.0
    W2 = np.outer(W1_LOVASZ[1:], W1_LOVASZ[1:])
    for i in range(d):
        pi = pts[:, i]
        for j in range(i + 1, d):
            hist = np.bincount(pi * 7 + pts[:, j], minlength=49).reshape(7, 7).astype(np.float64)
            F2 = np.abs(np.fft.fft2(hist)) / M
            sub = F2[1:, 1:]
            m2 = float(np.max(sub))
            if m2 > maxF:
                maxF = m2
            e2 += float(np.sum(sub * sub))
            b2_lov += float(np.sum(W2 * (sub * sub)))

    leak012 = (THETA_C7 ** d) / float(M) - 1.0
    return {
        "N_d": int(M),
        "N_d_root": round(M ** (1.0 / d), 6),
        "dups": dups,
        "bf_edges": bf_edges,
        "neg_overlap": neg_overlap,
        "chirality_ratio": round(neg_overlap / float(M), 6),
        "E1": round(e1, 6),
        "E2": round(e2, 6),
        "effMult": round(1.0 + e1 + e2, 6),
        "bleed12_lovasz": round(b1_lov + b2_lov, 6),
        "maxF_over_M_12": round(maxF, 6),
        "leak012": round(leak012, 6),
    }


def main():
    t0 = time.time()
    print("=== Probe 2B: Keller-Transition Multi-Fiber Chiral Bundles ===", flush=True)

    # Compile C++17+OpenMP binary into $SCR with strict flags
    compile_cmd = [
        "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
        "-Wall", "-Wextra", "-Werror", CPP_SRC, "-o", BIN_PATH
    ]
    print("Compiling:", " ".join(compile_cmd), flush=True)
    subprocess.run(compile_cmd, check=True)

    results = {
        "step_a_fiber_dictionary": {},
        "exp2b1_d7_soft_waveguide_chiral": {},
        "exp2b2_d8_keller_multifiber_vs_control": {},
        "exp2b3_dimension_scaling_d7_to_d10": {},
        "saved_witnesses": {},
    }

    rng = np.random.default_rng(2026)
    scratch_files = [BIN_PATH]

    try:
        # =====================================================================
        # STEP A: Chiral Fiber Dictionary + Cross-Fiber vs Parallel Adjacency
        # =====================================================================
        print("\n--- Step A: Chiral Fiber Dictionary (Phi_2^{excess}=0, (1,3,6)-compatible) ---", flush=True)
        fibers_cache = {}
        configs = [
            (7, 1, 16), (7, 2, 8),
            (8, 1, 16), (8, 2, 8), (8, 3, 6),
            (9, 2, 8), (9, 3, 8),
            (10, 2, 8), (10, 3, 8),
        ]
        for d, r, K in configs:
            flist = build_chiral_fiber_dictionary(d, rank=r, K_target=K, seed=2026)
            fibers_cache[(d, r)] = flist
            # Measure parallel rho(L_0, L_0) vs cross-fiber rho(L_0, L_1)
            rho_par = measure_cross_fiber_density(flist[0], flist[0], d, n_samples=15000, rng=rng)
            rho_cross = measure_cross_fiber_density(flist[0], flist[1], d, n_samples=15000, rng=rng) if len(flist) >= 2 else None
            ratio = round(rho_cross / rho_par, 3) if (rho_cross is not None and rho_par > 0) else None
            # Verify set(L_a) != set(L_b) explicitly
            distinct_ok = (len({frozenset(map(tuple, L.tolist())) for L in flist}) == len(flist))
            key = f"d{d}_r{r}"
            results["step_a_fiber_dictionary"][key] = {
                "d": d,
                "rank": r,
                "fiber_size": int(7 ** r),
                "K_found": len(flist),
                "all_distinct_sets_verified": distinct_ok,
                "all_phi2_excess_zero_verified": bool(all(check_phi2_excess_zero(L) for L in flist)),
                "rho_parallel": round(rho_par, 6),
                "rho_cross_shared_core": round(rho_cross, 6) if rho_cross is not None else None,
                "cross_over_parallel_ratio": ratio,
            }
            print(f"  {key:6s} (|L|={7**r:3d}): K={len(flist):2d} distinct={distinct_ok} | "
                  f"rho_par={rho_par:.5f} | rho_cross={rho_cross:.5f} (ratio={ratio}x)", flush=True)

        # =====================================================================
        # EXP 2B-1: d=7 Soft-Waveguide Full-Torus Chiral Strike (NO rigid Z_7!)
        # =====================================================================
        print("\n--- Exp 2B-1: d=7 Soft-Waveguide Full-Torus Chiral Strike (40s, 16 threads) ---", flush=True)
        f_d7_r1 = os.path.join(SCR, "fibers_d7_r1.txt")
        scratch_files.append(f_d7_r1)
        write_fibers_file(fibers_cache[(7, 1)], f_d7_r1)
        out_w_d7 = os.path.join(TRACK2, "witness_chiral_d7.txt")
        subprocess.run([BIN_PATH, "exp2b1", SEED_D7, f_d7_r1, "40", out_w_d7], check=True)
        v_d7 = verify_witness_file(out_w_d7, d=7, brute_force_limit=10000)
        assert v_d7["dups"] == 0 and v_d7["bf_edges"] == 0 and v_d7["neg_overlap"] == 0
        results["exp2b1_d7_soft_waveguide_chiral"] = v_d7
        results["saved_witnesses"]["d7"] = {"path": out_w_d7, **v_d7}
        print(f"  [VERIFIED d=7] N={v_d7['N_d']} (root={v_d7['N_d_root']}) | dups={v_d7['dups']} "
              f"edges={v_d7['bf_edges']} |S cap -S|={v_d7['neg_overlap']} | "
              f"effMult={v_d7['effMult']} maxF/M={v_d7['maxF_over_M_12']} leak012={v_d7['leak012']}", flush=True)

        # =====================================================================
        # EXP 2B-2: d=8 Keller-Transition Multi-Fiber vs Single-Lattice Control
        # =====================================================================
        print("\n--- Exp 2B-2: d=8 Keller Multi-Fiber Chiral Bundle vs Single-Lattice Control ---", flush=True)
        best_d8_N = 0
        best_d8_tmp = None
        for r, budget in [(2, 25), (3, 25)]:
            f_path = os.path.join(SCR, f"fibers_d8_r{r}.txt")
            scratch_files.append(f_path)
            write_fibers_file(fibers_cache[(8, r)], f_path)
            for single_only, label in [(1, "single_control"), (0, "multifiber_keller")]:
                w_tmp = os.path.join(SCR, f"w_d8_r{r}_{label}.txt")
                m_tmp = os.path.join(SCR, f"m_d8_r{r}_{label}.json")
                scratch_files.extend([w_tmp, m_tmp])
                subprocess.run([
                    BIN_PATH, "bundle", "8", f_path, str(single_only), str(budget), w_tmp, m_tmp
                ], check=True)
                with open(m_tmp) as fm:
                    meta = json.load(fm)
                v_chk = verify_witness_file(w_tmp, d=8, brute_force_limit=15000)
                assert v_chk["dups"] == 0 and v_chk["bf_edges"] == 0 and v_chk["neg_overlap"] == 0
                rec = {**meta, **v_chk}
                results["exp2b2_d8_keller_multifiber_vs_control"][f"r{r}_{label}"] = rec
                print(f"  [VERIFIED d=8 r={r} {label:17s}] N={v_chk['N_d']} (root={v_chk['N_d_root']}) | "
                      f"active_fibers={meta['active_fibers']}/{meta['K']} cross_surv={meta['cross_fiber_survival_rate']:.3f} | "
                      f"effMult={v_chk['effMult']} maxF/M={v_chk['maxF_over_M_12']}", flush=True)
                if v_chk["N_d"] > best_d8_N:
                    best_d8_N = v_chk["N_d"]
                    best_d8_tmp = (w_tmp, rec)

        # Save best verified d=8 witness
        out_w_d8 = os.path.join(TRACK2, "witness_chiral_d8.txt")
        with open(best_d8_tmp[0], "r") as src, open(out_w_d8, "w") as dst:
            dst.write(src.read())
        results["saved_witnesses"]["d8"] = {"path": out_w_d8, **best_d8_tmp[1]}

        # =====================================================================
        # EXP 2B-3: Dimension Scaling Curve d = 7 -> 8 -> 9 -> 10 (Matched Budget)
        # =====================================================================
        print("\n--- Exp 2B-3: Dimension Scaling Curve d = 7 -> 8 -> 9 -> 10 (Matched 20s Budget) ---", flush=True)
        # Matched budget=20s per dimension using rank-2 for d=7,8 and rank-3 for d=9,10 (also rank-2 on d=7,8 already tested)
        scaling_specs = [
            (7, 2, 20),
            (8, 2, 20),
            (9, 3, 25),
            (10, 3, 25),
        ]
        for d, r, budget in scaling_specs:
            f_path = os.path.join(SCR, f"fibers_scale_d{d}_r{r}.txt")
            scratch_files.append(f_path)
            write_fibers_file(fibers_cache[(d, r)], f_path)
            best_d_rec = None
            best_d_w = None
            for single_only, label in [(1, "single"), (0, "multifiber")]:
                w_tmp = os.path.join(SCR, f"w_scale_d{d}_{label}.txt")
                m_tmp = os.path.join(SCR, f"m_scale_d{d}_{label}.json")
                scratch_files.extend([w_tmp, m_tmp])
                subprocess.run([
                    BIN_PATH, "bundle", str(d), f_path, str(single_only), str(budget), w_tmp, m_tmp
                ], check=True)
                with open(m_tmp) as fm:
                    meta = json.load(fm)
                # Independent Python verification (brute force for d<=8, exact dups+chirality+coset_conf==0 for d=9,10)
                v_chk = verify_witness_file(w_tmp, d=d, brute_force_limit=15000)
                assert v_chk["dups"] == 0 and v_chk["neg_overlap"] == 0 and meta["coset_conflicts"] == 0
                if v_chk["bf_edges"] is not None:
                    assert v_chk["bf_edges"] == 0
                rec = {**meta, **v_chk}
                results["exp2b3_dimension_scaling_d7_to_d10"][f"d{d}_r{r}_{label}"] = rec
                print(f"  [SCALE d={d:2d} r={r} {label:10s}] N={v_chk['N_d']:6d} (root={v_chk['N_d_root']:.6f}) | "
                      f"fibers={meta['active_fibers']}/{meta['K']} surv={meta['cross_fiber_survival_rate']:.3f} | "
                      f"effMult={v_chk['effMult']:.3f} maxF/M={v_chk['maxF_over_M_12']:.4f} leak012={v_chk['leak012']:.4f}", flush=True)
                if best_d_rec is None or v_chk["N_d"] > best_d_rec["N_d"]:
                    best_d_rec = rec
                    best_d_w = w_tmp

            # Save best verified witnesses for d=9 and d=10
            if d in (9, 10):
                out_w = os.path.join(TRACK2, f"witness_chiral_d{d}.txt")
                with open(best_d_w, "r") as src, open(out_w, "w") as dst:
                    dst.write(src.read())
                results["saved_witnesses"][f"d{d}"] = {"path": out_w, **best_d_rec}

    finally:
        # Strict cleanup of ALL compiled binaries and scratch files!
        for p in scratch_files:
            if os.path.exists(p):
                os.remove(p)
        print(f"\nCleaned up {len(scratch_files)} scratch files/binaries from {SCR}", flush=True)

    results["elapsed_sec"] = round(time.time() - t0, 2)
    out_json = os.path.join(TRACK2, "probe2b_out.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_json} in {results['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
