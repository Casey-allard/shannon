#!/home/callard/shannon/.venv/bin/python
"""Cycle 37 — Option 2 Track 4:
Ternary {-1,0,+1} Modulo Z/256Z Encoders Driven by Clifford Cl(0,7), Cayley Octonions,
Fano G_2, E_8 Hadamard, & Ternary-Quantized 120-Icosians, plus Cayley-Dickson Doubling.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle37")
from option1_octonion_clifford_cvz3 import build_octonion_and_clifford  # noqa: E402

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle37")


def verify_quantizer_lemma():
    """Exact 65,536-pair verification: |z1 - z2|_{256} >= 74 => |(7*z1)//256 - (7*z2)//256|_7 >= 2."""
    z = np.arange(256, dtype=np.int32)
    q = (7 * z) // 256
    dz = np.abs(z[:, None] - z[None, :])
    lee256 = np.minimum(dz, 256 - dz)
    dq = np.abs(q[:, None] - q[None, :])
    lee7 = np.minimum(dq, 7 - dq)
    mask = lee256 >= 74
    assert int(np.sum(lee7[mask] <= 1)) == 0
    return {"checked_pairs": 65536, "violations": 0, "threshold_lee256": 74}


def greedy_indep_c7(words: np.ndarray, order: np.ndarray | None = None) -> np.ndarray:
    """Fast vectorized greedy independent subset extraction in C_7^{x k} (0-edge verified)."""
    if len(words) == 0:
        return words
    if order is not None:
        words = words[order]
    kept = [words[0]]
    for idx in range(1, len(words)):
        w = words[idx]
        K = np.asarray(kept, dtype=np.int32)
        d = np.abs(K - w)
        lee = np.minimum(d, 7 - d)
        if np.all(np.max(lee, axis=1) >= 2):
            kept.append(w)
    out = np.asarray(kept, dtype=np.int32)
    # Exact pairwise check
    if len(out) > 1:
        diff = np.abs(out[:, None, :] - out[None, :, :])
        lee = np.minimum(diff, 7 - diff)
        m = np.max(lee, axis=2)
        np.fill_diagonal(m, 7)
        assert np.all(m >= 2)
    return out


def greedy_indep_mod256(Z: np.ndarray) -> np.ndarray:
    """Fast vectorized greedy subset with d_{inf, 256}(z1, z2) >= 74."""
    if len(Z) == 0:
        return Z
    kept = [Z[0]]
    for idx in range(1, len(Z)):
        z = Z[idx]
        K = np.asarray(kept, dtype=np.int32)
        d = np.abs(K - z)
        lee = np.minimum(d, 256 - d)
        if np.all(np.max(lee, axis=1) >= 74):
            kept.append(z)
    return np.asarray(kept, dtype=np.int32)


def build_ternary_library(octo: dict) -> dict:
    """Build exact {-1, 0, +1} matrices from Cl(0,7), Octonions, Fano, Hadamard-8, & 120-Icosians."""
    gammas = [g.astype(np.int32) for g in octo["gammas"]]
    L_mats = [L.astype(np.int32) for L in octo["L_mats"]]
    for M in gammas + L_mats:
        assert set(np.unique(M)).issubset({-1, 0, 1})

    # Fano 7x7 ternary signed incidence
    F7 = octo["phi_g2"][:, :, 0].astype(np.int32)  # slice of G2 3-form, plus cyclic Fano {0,1,3}:
    Fano_inc = np.zeros((7, 7), dtype=np.int32)
    for b in range(7):
        for off, sgn in [(0, 1), (1, 1), (3, -1)]:
            Fano_inc[b, (b + off) % 7] = sgn

    # Hadamard 8x8 in {-1, +1}
    H2 = np.array([[1, 1], [1, -1]], dtype=np.int32)
    H4 = np.kron(H2, H2)
    H8 = np.kron(H2, H4)

    # Ternary quantized 120-icosian blocks (first 8 unique norm-balanced rows of sign(round(2*q)))
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    inv_phi = phi - 1.0
    ico_rows = []
    for p in itertools.permutations([0, 1, 2, 3]):
        if sum(1 for a in range(4) for b in range(a + 1, 4) if p[a] > p[b]) % 2 == 0:
            vals = [0.0, 0.5, 0.5 * phi, 0.5 * inv_phi]
            q = [vals[p[r]] for r in range(4)]
            tq = [int(np.sign(round(2.0 * x))) for x in q]
            ico_rows.append(tq)
    Ico_tern = np.array(ico_rows[:8], dtype=np.int32)  # 8 x 4 ternary

    return {
        "gammas": gammas,
        "L_mats": L_mats,
        "Fano_inc": Fano_inc,
        "H4": H4,
        "H8": H8,
        "Ico_tern": Ico_tern,
    }


def evaluate_mod256_map(Z: np.ndarray, unique_only: bool = True) -> dict:
    Z_mod = np.mod(Z.astype(np.int32), 256)
    Y = (7 * Z_mod) // 256
    assert np.all((Y >= 0) & (Y < 7))
    if unique_only:
        Y_u = np.unique(Y, axis=0)
        Z_u = np.unique(Z_mod, axis=0)
    else:
        Y_u = Y
        Z_u = Z_mod
    indep_c7 = greedy_indep_c7(Y_u)
    indep_256 = greedy_indep_mod256(Z_u) if len(Z_u) <= 1200 else np.empty((0, Z.shape[1]), dtype=np.int32)
    k = Z.shape[1]
    return {
        "k": int(k),
        "raw_domain_pts": int(len(Z)),
        "unique_Z7_pts": int(len(Y_u)),
        "c7_indep_size": int(len(indep_c7)),
        "c7_rate": float(len(indep_c7) ** (1.0 / k)) if len(indep_c7) > 0 else 0.0,
        "strict256_indep_size": int(len(indep_256)),
        "strict256_rate": float(len(indep_256) ** (1.0 / k)) if len(indep_256) > 0 else 0.0,
        "indep_words_sample": indep_c7[:8].tolist(),
    }


def main():
    t0 = time.time()
    print("=== Cycle 37 Option 2 Track 4: Ternary Mod-256 Clifford / Octonion / Icosian Codes ===")
    q_cal = verify_quantizer_lemma()
    print(f"[Calib Mod256 Quantizer] {q_cal['checked_pairs']} pairs checked, violations={q_cal['violations']}")

    octo = build_octonion_and_clifford()
    lib = build_ternary_library(octo)
    gammas = lib["gammas"]
    L_mats = lib["L_mats"]
    Fano_inc = lib["Fano_inc"]
    H4 = lib["H4"]
    H8 = lib["H8"]
    Ico_tern = lib["Ico_tern"]
    mul_table = octo["mul_table"]

    # 1. Linear & Bilinear Clifford/Octonion/Fano/E8/Icosian Ternary Mod-256 Encoders across k=4..8
    linear_trials = []
    strides = [37, 53, 73, 74, 85, 111]

    # Define domain specs (k, m, d) keeping m^d <= 1024 for exact greedy check
    domain_specs = [
        (4, 7, 2),   # 49 -> wait also (4, 5, 3)=125, (4, 7, 3)=343
        (4, 7, 3),   # 343
        (5, 7, 3),   # 343 (compare directly with Cycle 35 2.99748!)
        (5, 8, 3),   # 512
        (6, 8, 3),   # 512
        (6, 4, 5),   # 1024
        (7, 4, 5),   # 1024
        (8, 4, 5),   # 1024
    ]

    best_by_k = {}
    best_k4_obj = None

    rng = np.random.default_rng(3704)
    for k, m, d in domain_specs:
        X = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int32)
        # Candidate ternary matrices W of shape (k, d) from algebraic library
        W_cands = [
            (f"Cl07_g0_{k}x{d}", gammas[0][:k, :d]),
            (f"Cl07_g0p1_{k}x{d}", np.clip(gammas[0][:k, :d] + gammas[1][:k, :d], -1, 1)),
            (f"Oct_L1pL2_{k}x{d}", np.clip(L_mats[1][:k, :d] + L_mats[3][:k, :d], -1, 1)),
            (f"H8_ternary_{k}x{d}", H8[:k, :d]),
        ]
        if k <= 7 and d <= 7:
            W_cands.append((f"Fano_{k}x{d}", Fano_inc[:k, :d]))
        if d <= 4:
            W_cands.append((f"Ico_tern_{k}x{d}", Ico_tern[:k, :d]))
        if k == 4 and d == 3:
            # Explicit cyclic/quaternion-inspired 4x3 ternary encoders
            W_cands.append(("Quat_4x3", np.array([[1, 0, 1], [0, 1, 1], [1, 1, -1], [1, -1, 0]], dtype=np.int32)))

        for w_name, W in W_cands:
            assert set(np.unique(W)).issubset({-1, 0, 1})
            WX = X @ W.T  # pure ternary matmul!
            for s in strides:
                Z = (s * WX) % 256
                res = evaluate_mod256_map(Z)
                res.update({"encoder": w_name, "kind": "linear", "m": m, "d": d, "stride": s})
                linear_trials.append(res)
                if k not in best_by_k or res["c7_rate"] > best_by_k[k]["c7_rate"]:
                    best_by_k[k] = res
                    if k == 4:
                        best_k4_obj = (X, W, s)

        # Bilinear 2-layer Clifford / Octonion product mod 256:
        # z(x) = s1 * (W1 x) + c * ((W2 x) * (W3 x)) mod 256  [and 8D octonion bilinear product at k=8!]
        for bi_t in range(4):
            W1 = gammas[bi_t % 7][:k, :d]
            W2 = gammas[(bi_t + 1) % 7][:k, :d]
            W3 = H8[:k, :d] if bi_t % 2 == 0 else L_mats[(bi_t + 2) % 8][:k, :d]
            A1 = X @ W1.T
            A2 = X @ W2.T
            A3 = X @ W3.T
            for s1 in (37, 74):
                for c_nl in (1, 16, 37, 64):
                    if k == 8 and bi_t >= 2:
                        # True 8D Octonion bilinear multiplication mod 256: u *_O v!
                        # (u *_O v)_r = sum_{p,q} mul[p,q,r] u_p v_q
                        nl = np.einsum("pqr,np,nq->nr", mul_table, A2, A3)
                        name_bi = f"OctBilinear_t{bi_t}_s{s1}_c{c_nl}"
                    else:
                        nl = A2 * A3
                        name_bi = f"CliffordHadamard_t{bi_t}_s{s1}_c{c_nl}"
                    Z = (s1 * A1 + c_nl * nl) % 256
                    res = evaluate_mod256_map(Z)
                    res.update({"encoder": name_bi, "kind": "bilinear_2layer", "m": m, "d": d, "stride": s1, "c_nl": c_nl})
                    linear_trials.append(res)
                    if k not in best_by_k or res["c7_rate"] > best_by_k[k]["c7_rate"]:
                        best_by_k[k] = res
                        if k == 4:
                            best_k4_obj = None  # keep linear W or track general callable

    for k in sorted(best_by_k):
        b = best_by_k[k]
        print(
            f"[Mod256 k={k}] best_c7={b['c7_indep_size']:4d} (rate={b['c7_rate']:.6f}) | "
            f"strict256={b['strict256_indep_size']:3d} ({b['strict256_rate']:.6f}) | "
            f"{b['kind']}:{b['encoder']} m={b['m']} d={b['d']} s={b['stride']}"
        )

    # 2. Explicit All-k Cayley-Dickson Recursive Doubling (k=4 -> k=8 -> k=16)
    # Build explicit k=4 base map f4: Z_7^3 -> Z_256^4 (or top ternary linear/bilinear map at k=4)
    # Using W4 = Quat_4x3 * 37 mod 256 (or best k=4) and test Cayley-Dickson coupling (a, b) -> (f4(a) + W_cd f4(b), f4(b) - W_cd^T f4(a))
    X4 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    W4 = np.array([[1, 0, 1], [0, 1, 1], [1, 1, -1], [1, -1, 0]], dtype=np.int32)
    Z4_base = (37 * (X4 @ W4.T)) % 256
    Y4_base = (7 * Z4_base) // 256
    I4_base = greedy_indep_c7(np.unique(Y4_base, axis=0))
    # Also keep corresponding Z4 vectors for C7-independent subset!
    Y4_all = (7 * Z4_base) // 256
    # Map unique Y4 rows back to Z4 representatives
    _, uniq_idx = np.unique(Y4_all, axis=0, return_index=True)
    Z4_rep = Z4_base[uniq_idx]
    Y4_rep = Y4_all[uniq_idx]
    kept_mask = []
    kept_y = []
    for idx, y in enumerate(Y4_rep):
        if not kept_y or np.all(np.max(np.minimum(np.abs(np.asarray(kept_y) - y), 7 - np.abs(np.asarray(kept_y) - y)), axis=1) >= 2):
            kept_y.append(y)
            kept_mask.append(idx)
    Z4_indep = Z4_rep[kept_mask]
    m4 = len(Z4_indep)

    # Test Cayley-Dickson doubling from Z4_indep (size m4) -> k=8 on sampled pairs (up to 900 pairs) + full grid if small
    W_cd_cands = [
        ("zero_direct_prod", np.zeros((4, 4), dtype=np.int32)),
        ("H4_ternary", H4),
        ("Quat_L_i", L_mats[1][:4, :4]),
        ("Quat_skew_sum", np.clip(L_mats[1][:4, :4] + L_mats[2][:4, :4], -1, 1)),
    ]
    cd_results = []
    # Pairwise Z4_indep x Z4_indep (if m4^2 <= 1200 test all pairs, else deterministic 1024 subset + all shifts)
    pairs_4 = np.array(list(itertools.product(range(m4), repeat=2)), dtype=np.int32)
    if len(pairs_4) > 1024:
        rng_cd = np.random.default_rng(3705)
        sel = rng_cd.choice(len(pairs_4), size=1024, replace=False)
        pairs_4 = pairs_4[sel]
    A4 = Z4_indep[pairs_4[:, 0]]
    B4 = Z4_indep[pairs_4[:, 1]]
    for cd_name, W_cd in W_cd_cands:
        for scale_cd in ((0,) if cd_name == "zero_direct_prod" else (1, 16, 37)):
            Z8 = np.hstack([
                (A4 + scale_cd * (B4 @ W_cd.T)) % 256,
                (B4 - scale_cd * (A4 @ W_cd)) % 256,
            ])
            r8 = evaluate_mod256_map(Z8, unique_only=True)
            r8.update({"cd_matrix": cd_name, "scale_cd": scale_cd, "base_k4_size": m4, "base_k4_rate": m4 ** 0.25})
            cd_results.append(r8)
            print(
                f"[CD Doubling k=4->{8}] {cd_name:18s} sc={scale_cd:2d} | "
                f"k8_indep={r8['c7_indep_size']:4d} rate={r8['c7_rate']:.6f} (base k4 rate={m4**0.25:.6f})"
            )

    # Also test k=8 -> k=16 doubling from best k=8 set using Octonion L_1 (8x8)
    best_k8_cd = max(cd_results, key=lambda x: x["c7_rate"])
    # Reconstruct its Z8 indep set quickly
    W_cd0 = dict(W_cd_cands)[best_k8_cd["cd_matrix"]]
    sc0 = best_k8_cd["scale_cd"]
    Z8_best = np.hstack([(A4 + sc0 * (B4 @ W_cd0.T)) % 256, (B4 - sc0 * (A4 @ W_cd0)) % 256])
    Y8_best = (7 * (Z8_best % 256)) // 256
    # Extract matching Z8 vectors
    kept_z8, kept_y8 = [], []
    for z8, y8 in zip(Z8_best, Y8_best):
        if not kept_y8 or np.all(np.max(np.minimum(np.abs(np.asarray(kept_y8) - y8), 7 - np.abs(np.asarray(kept_y8) - y8)), axis=1) >= 2):
            kept_y8.append(y8); kept_z8.append(z8)
    Z8_ind = np.asarray(kept_z8, dtype=np.int32)
    # Take first 32 elements -> 32^2 = 1024 pairs for k=16 check!
    sub8 = Z8_ind[: min(32, len(Z8_ind))]
    p16 = np.array(list(itertools.product(range(len(sub8)), repeat=2)), dtype=np.int32)
    A8, B8 = sub8[p16[:, 0]], sub8[p16[:, 1]]
    Z16 = np.hstack([
        (A8 + 37 * (B8 @ L_mats[1].T)) % 256,
        (B8 - 37 * (A8 @ L_mats[1])) % 256,
    ])
    r16 = evaluate_mod256_map(Z16, unique_only=True)
    r16.update({"cd_matrix": "Oct_L1_16D", "scale_cd": 37, "sub_base_pts": len(sub8)})
    print(f"[CD Doubling k=8->16] Oct_L1_16D (from {len(sub8)}^2=1024 pairs): indep={r16['c7_indep_size']} rate={r16['c7_rate']:.6f}")

    out = {
        "cycle": 37,
        "track": "Option 2 Track 4 — Ternary Mod-256 Clifford / Octonion / Icosian Codes & CD Doubling",
        "elapsed_s": time.time() - t0,
        "quantizer_calib": q_cal,
        "best_by_k": {str(k): v for k, v in best_by_k.items()},
        "cayley_dickson_k4_to_k8": cd_results,
        "cayley_dickson_k8_to_k16": r16,
        "num_trials": len(linear_trials),
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option2_mod256_clifford_octonion_codes_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
