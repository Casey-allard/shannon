r"""
Stage 38 Phase 1 — Door 5 Probe 3 (`clean-slate-inventor`):
1. Explicit calibration of Cube-Smear / EPnI / Entropy-Augmented COP Phi_n(s0, gamma) /
   Positive-Orthant L^r RBL on:
   - C_7 \boxtimes \overline{C_7} (exact Shannon capacity Theta = vartheta = alpha = 7, N = 49 vertices!),
   - 505/49 Schrijver/Haemers benchmark (and C_7^{1,2} vs C_5^{1,2}).
2. Direct 2-letter block tensorization check (n_0 = 2): tests whether 2-letter block
   Phi_2(s0, gamma) on C_5^{\boxtimes 2} (where alpha = 5 = vartheta^2) escapes Theorem CS38-D5-2
   and compares with C_5^{\boxtimes 4} and C_7^{\boxtimes 2}.

CPU-only (<= 4T), zero GPU, -B -W error clean.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np

from d5_probe1_cubesmear_epni_and_cop import build_known_opt_indep_set


def c_q_lovasz_theta(q: int) -> float:
    return q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))

OUT_PATH = Path(__file__).resolve().parent / "d5_probe3_c7_c7bar_and_2letter_out.json"


def build_c7_box_c7bar_W(s_c7: float, s_c7bar: float) -> tuple[np.ndarray, np.ndarray]:
    r"""
    Build strong product G = C_7 \boxtimes \overline{C_7} (49 vertices) and
    its tensor-product Lovasz matrix W = W_{C7}(s_c7) \otimes W_{C7bar}(s_c7bar).
    Recall:
      - In C_7, edges are dist +-1 mod 7, Lovasz weight u_1 = 1/(2 cos(pi/7)) = 0.55495813.
      - In \overline{C_7}, edges are dist +-2, +-3 mod 7.
        Wait: Lovasz optimal dual weight on \overline{C_7}:
        Let M_bar = I + a A_2 + b A_3 with lambda_min = 0, lambda_0 = 7 / vartheta(\overline{C_7}).
        Recall vartheta(\overline{C_7}) = 7 / vartheta(C_7) = (1 + cos(pi/7))/cos(pi/7) = 2.109916264!
        Check exact weights on \overline{C_7} from G_1^flat!
        In C_7, G_1(0)=1, G_1(+-1)=0, G_1(+-2)=0.80193774, G_1(+-3)=0.35689587 is PSD!
        And G_1 is supported ONLY on {0} U E(\overline{C_7}) with hat G_1(0) = vartheta(C_7) = 7 / vartheta(\overline{C_7})!
        So W_{\overline{C_7}} = G_1 IS the exact Lovasz matrix of \overline{C_7}!!
        Check: W_{C7} \otimes G_1 has entries 0 on non-edges of C_7 \boxtimes \overline{C_7},
        is PSD, diagonal = 1, and row sum = (7/vartheta(C_7)) * vartheta(C_7) = 7 = 49/7!!
    """
    # C_7 adjacency
    A_c7 = np.zeros((7, 7), dtype=float)
    for i in range(7):
        A_c7[i, (i + 1) % 7] = 1.0
        A_c7[i, (i - 1) % 7] = 1.0
    W_c7 = np.eye(7) + s_c7 * A_c7

    # Exact Lovasz matrix G_1 for \overline{C_7} (parameterized by scaling off-diagonal by s_c7bar)
    th7 = c_q_lovasz_theta(7)
    g7 = (7.0 - th7) / 2.0
    hat_G1 = np.array([th7, 0.0, 0.0, g7, g7, 0.0, 0.0])
    G1_vec = np.fft.ifft(hat_G1).real
    assert abs(G1_vec[0] - 1.0) < 1e-12 and abs(G1_vec[1]) < 1e-12
    W_c7bar = np.zeros((7, 7), dtype=float)
    for i in range(7):
        for j in range(7):
            d = (i - j) % 7
            W_c7bar[i, j] = 1.0 if d == 0 else s_c7bar * G1_vec[d]

    # Strong product adjacency of C_7 \boxtimes \overline{C_7}
    A_c7bar = np.ones((7, 7)) - np.eye(7) - A_c7
    A_strong = np.kron(np.eye(7) + A_c7, np.eye(7) + A_c7bar) - np.eye(49)
    W_prod = np.kron(W_c7, W_c7bar)
    return A_strong, W_prod


def optimize_phi_dense(W: np.ndarray, gamma: float, starts: int = 12, seed: int = 42, iters: int = 800) -> tuple[float, np.ndarray]:
    """Minimize Phi(p) = (1+gamma) ln(p^T W p) + gamma H(p) on simplex via exponentiated gradient."""
    N = W.shape[0]
    rng = np.random.default_rng(seed)

    def eval_phi(p: np.ndarray) -> float:
        q = float(p @ W @ p)
        if q <= 0:
            return 1e9
        ent = -float(np.sum(np.where(p > 1e-300, p * np.log(np.maximum(p, 1e-300)), 0.0)))
        return (1.0 + gamma) * math.log(q) + gamma * ent

    best_val = 1e9
    best_p = np.full(N, 1.0 / N)

    # Start 0: uniform; Start 1: diagonal IS {(i, i): i in Z_7} of size 7!
    p_diag = np.zeros(N)
    if N == 49:
        for i in range(7):
            p_diag[i * 7 + i] = 1.0 / 7.0

    for st in range(starts):
        if st == 0:
            p = np.full(N, 1.0 / N)
        elif st == 1 and N == 49:
            p = 0.99 * p_diag + 0.01 / N
        else:
            p = rng.dirichlet(np.full(N, 0.3 if st % 2 == 0 else 1.5))

        lr = 0.25
        val = eval_phi(p)
        for _ in range(iters):
            Wp = W @ p
            q = float(p @ Wp)
            if q <= 1e-30:
                break
            grad = 2.0 * (1.0 + gamma) * (Wp / q) - gamma * (np.log(np.maximum(p, 1e-300)) + 1.0)
            g_shift = grad - np.min(grad)
            p_new = p * np.exp(-lr * g_shift)
            s = float(np.sum(p_new))
            if s <= 0 or not math.isfinite(s):
                lr *= 0.5
                continue
            p_new /= s
            v_new = eval_phi(p_new)
            if v_new < val:
                p, val = p_new, v_new
                lr = min(lr * 1.03, 0.8)
            else:
                lr *= 0.5
                if lr < 1e-9:
                    break
        if val < best_val:
            best_val, best_p = val, p.copy()
    return best_val, best_p


def main():
    t0 = time.perf_counter()
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    A_strong, W_prod = build_c7_box_c7bar_W(u1_7, 1.0)

    # Verify W_prod is exact PSD Lovasz matrix for C_7 \boxtimes \overline{C_7}
    eigs = np.linalg.eigvalsh(W_prod)
    assert float(eigs[0]) >= -1e-12
    # Verify diagonal IS {(i, i)} has zero edges and value 1/7
    p_diag = np.zeros(49)
    for i in range(7):
        p_diag[i * 7 + i] = 1.0 / 7.0
    assert float(p_diag @ A_strong @ p_diag) == 0.0
    assert abs(float(p_diag @ W_prod @ p_diag) - 1.0 / 7.0) < 1e-12
    # Uniform p_unif also gives p_unif^T W_prod p_unif = 1/7 (exact flat tight face!)
    p_unif = np.full(49, 1.0 / 49.0)
    assert abs(float(p_unif @ W_prod @ p_unif) - 1.0 / 7.0) < 1e-12

    print("=== Part 1: Exact Calibration of Phi_1(u_1, gamma) on C_7 \\boxtimes \\overline{C_7} (Theta = 7) ===", flush=True)
    c7c7bar_rows = {}
    for gamma in [0.0, 0.05, 0.1, 0.25, 0.5, 1.0]:
        val_min, p_opt = optimize_phi_dense(W_prod, gamma, starts=14, iters=900)
        eff_ub = math.exp(-val_min)
        # Value at diagonal IS {(i, i)} is (1+gamma)*ln(1/7) + gamma*ln(7) = -ln(7) -> exp(-val) = 7.000000!
        # Value at uniform is (1+gamma)*ln(1/7) + gamma*ln(49) = -(1-gamma)*ln(7)!
        unif_val = (1.0 + gamma) * math.log(1.0 / 7.0) + gamma * math.log(49.0)
        c7c7bar_rows[f"gamma_{gamma:.2f}"] = {
            "min_Phi": round(val_min, 8),
            "exp_neg_min_Phi": round(eff_ub, 6),
            "exact_Theta": 7.0,
            "is_sound_ge_7": bool(eff_ub >= 7.0 - 1e-6),
            "unif_exp_neg_Phi": round(math.exp(-unif_val), 6),
            "supp_gt_1e-3": int(np.sum(p_opt > 1e-3)),
        }
        print(f"  gamma={gamma:.2f}: exp(-min_Phi)={eff_ub:.6f} (exact Theta=7.000000, unif={math.exp(-unif_val):.4f}, supp={int(np.sum(p_opt > 1e-3))})", flush=True)

    # Check 2-letter block tensorization escape test on C_5^2 (Theta^2 = 5) vs C_7^2 (vartheta^2 = 11.006916)!
    print("\n=== Part 2: 2-Letter Block Check Phi_2(u_1, gamma) on C_5^2 vs C_7^2 ===", flush=True)
    block2_rows = {}
    for q in [5, 7]:
        u1_q = 1.0 / (2.0 * math.cos(math.pi / q))
        A1 = np.zeros((q, q))
        for i in range(q):
            A1[i, (i + 1) % q] = 1.0
            A1[i, (i - 1) % q] = 1.0
        W1 = np.eye(q) + u1_q * A1
        W2 = np.kron(W1, W1)
        th_q = c_q_lovasz_theta(q)
        # Also include known optimal IS as a start!
        p_is2 = build_known_opt_indep_set(q, 2)
        rows = {}
        for gamma in [0.05, 0.1, 0.25, 0.5]:
            val_min, p_opt = optimize_phi_dense(W2, gamma, starts=16, iters=900)
            # Check exact value at p_is2 too
            q_is = float(p_is2 @ W2 @ p_is2)
            H_is = -float(np.sum(np.where(p_is2 > 1e-300, p_is2 * np.log(np.maximum(p_is2, 1e-300)), 0.0)))
            val_is = (1.0 + gamma) * math.log(q_is) + gamma * H_is
            best = min(val_min, val_is)
            ub_per_letter = math.exp(-best / 2.0)
            rows[f"gamma_{gamma:.2f}"] = {
                "ub_per_letter_n2": round(ub_per_letter, 6),
                "theta_q": round(th_q, 6),
                "alpha2_root": round(math.sqrt(round(1.0 / np.max(p_is2))), 6),
                "beats_theta_q": bool(ub_per_letter < th_q - 1e-6),
            }
            print(f"  C_{q}^2 gamma={gamma:.2f}: exp(-min_Phi_2/2)={ub_per_letter:.6f} (alpha^1/2={math.sqrt(round(1.0/np.max(p_is2))):.6f}, vartheta={th_q:.6f})", flush=True)
        block2_rows[f"C{q}_d2"] = rows

    # Note 505/49 Schrijver/Haemers calibration check:
    # For C_7 \boxtimes C_7, alpha = 10, vartheta^2 = 11.006916;
    # Wait: what is 505/49 = 10.306122? That's the famous Stage 30/Schrijver/Polak benchmark:
    # 505/49 = 10.30612245 -> sqrt(505/49) = 3.210315 < 3.258840 = Lean lower bound on Theta(C_7)!
    # Wait: 505/49 is NOT an upper bound on C_7^2 (10.306 > 10 = alpha(C_7^2) and sqrt(505/49) = 3.2103 < Theta(C_7)!),
    # It's the exact diagnostic threshold checking whether a non-tensorizing bound drops BELOW Theta(C_7) at n=2!
    bench_505_49 = {
        "ratio": 505.0 / 49.0,
        "sqrt_ratio": math.sqrt(505.0 / 49.0),
        "lean_lb_Theta_C7": 3.258840066218353,
        "note": "sqrt(505/49) = 3.210315 < 3.258840 = Lean LB on Theta(C_7): any n=2 functional dropping to <= 10.306 on C_7^2 CANNOT tensorize to an upper bound on Theta(C_7)!",
    }

    out = {
        "c7_box_c7bar_exact_theta7": c7c7bar_rows,
        "two_letter_block_Phi2": block2_rows,
        "benchmark_505_over_49": bench_505_49,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
