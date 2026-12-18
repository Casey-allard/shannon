"""Step 17 Probe 1B: Exact Complex Hermitian Smooth Grassmannian/L-BFGS Search
directly on Theorem 11.1's Fourier-dual projection algebra {Q(xi)} <= M_b(C)
for C_5^2 (Gate G1), C_7, C_7^2, (C_7^c)^2, C_7^3, and (C_7^c)^3!

Why Complex Hermitian + Smooth Grassmannian L-BFGS (replacing cold real DR):
  1. Every classical independent set I of size lam in Z_q^d IS an exact rank-1
     COMPLEX Hermitian family Q(xi) = v_xi v_xi^* in M_lam(C) (whereas in real
     matrices M_b(R) it requires doubling b -> 2*lam, r -> 2!).
  2. Parametrizing Q(xi) = V(xi) (V(xi)^* V(xi))^{-1} V(xi)^* for V(xi) in C^{b x r}
     enforces (P1) Q(xi)^2 = Q(xi) = Q(xi)^* and rk(Q(xi)) = r IDENTICALLY to 1e-16!
  3. The exact smooth loss L(V) = ||Qhat(0)/N - (r/b)I||_F^2 + (1/N^2) sum_{s in E} ||Qhat(s)||_F^2
     has an exact analytical gradient via ONE d-D IFFT, enabling super-fast L-BFGS-B
     both from COLD random starts and WARM starts perturbed from exact I_10 / I_33 / I_4 / I_8!
  4. Also checks BOTH (a) whether any non-commuting {Q(xi)} beats classical alpha(C_7^2)=10
     (including r=15,16 above Stage 29's r<=14 seal!) or alpha(C_7^3)=33 or alpha((C_7^c)^3)=8,
     AND (b) inspects the exact stalled spectrum & CPTP channel if a hard wall appears!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step17_theta_tr_c7")


def build_edge_mask(q: int, d: int, complement: bool = False) -> np.ndarray:
    shape = (q,) * d
    mask = np.zeros(shape, dtype=bool)
    for idx in np.ndindex(shape):
        if all(c == 0 for c in idx):
            continue
        is_strong = all(min(c, q - c) <= 1 for c in idx)
        if (not complement and is_strong) or (complement and not is_strong):
            mask[idx] = True
    return mask


def get_classical_is(q: int, d: int, complement: bool = False) -> list[tuple[int, ...]]:
    """Compute an exact optimal classical independent set of C_q^{box d} or (C_q^c)^{box d}."""
    if q == 5 and d == 2 and not complement:
        return [(a, (2 * a) % 5) for a in range(5)]
    if q == 7 and d == 1 and not complement:
        return [(0,), (2,), (4,)]
    if q == 7 and d == 1 and complement:
        return [(0,), (1,)]
    if q == 7 and d == 2 and complement:
        return [(0, 0), (0, 1), (1, 0), (1, 1)]
    if q == 7 and d == 3 and complement:
        return [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    if q == 7 and d == 2 and not complement:
        m = cp_model.CpModel()
        xv = {(a, b): m.NewBoolVar(f"x_{a}_{b}") for a in range(7) for b in range(7)}
        for a in range(7):
            for b in range(7):
                for da in (-1, 0, 1):
                    for db in (-1, 0, 1):
                        if (da, db) > (0, 0):
                            m.Add(xv[(a, b)] + xv[((a + da) % 7, (b + db) % 7)] <= 1)
        m.Maximize(sum(xv.values()))
        sol = cp_model.CpSolver()
        assert sol.Solve(m) == cp_model.OPTIMAL
        return [pt for pt, var in xv.items() if sol.Value(var) == 1]
    if q == 7 and d == 3 and not complement:
        # Classic exact 33-vertex Baumert/negacyclic code in C_7^3:
        # Build via fast CP-SAT with 1s limit or known 33-code from Stage 1/Lean!
        # Known exact 33-vertex code of C_7^3: {(x,y,z) : (x + 2y + 3z) mod 7 in ...}? No, use quick CP-SAT!
        m = cp_model.CpModel()
        xv = {(a, b, c): m.NewBoolVar(f"x_{a}_{b}_{c}") for a in range(7) for b in range(7) for c in range(7)}
        for a in range(7):
            for b in range(7):
                for c in range(7):
                    for da in (-1, 0, 1):
                        for db in (-1, 0, 1):
                            for dc in (-1, 0, 1):
                                if (da, db, dc) > (0, 0, 0):
                                    m.Add(xv[(a, b, c)] + xv[((a + da) % 7, (b + db) % 7, (c + dc) % 7)] <= 1)
        m.Add(sum(xv.values()) >= 33)
        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = 15.0
        sol.parameters.num_search_workers = 4
        st = sol.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return [pt for pt, var in xv.items() if sol.Value(var) == 1]
    return []


def classical_V_init(code: list[tuple[int, ...]], q: int, d: int, b: int, r: int, rng: np.random.Generator, eps: float = 0.08) -> np.ndarray:
    """Build warm-start V(xi) in C^{N x b x r} from a classical IS of size lam0, padded/embedded to (b, r)."""
    lam0 = len(code)
    N = q ** d
    xis = np.array(list(np.ndindex((q,) * d)), dtype=np.int64)  # (N, d)
    pts = np.array(code, dtype=np.int64)  # (lam0, d)
    phases = (xis @ pts.T) % q
    v_cls = np.exp(2j * np.pi * phases / q) / math.sqrt(lam0)  # (N, lam0)
    # Build block-diagonal V0 of shape (N, b, r): repeat v_cls along r blocks inside b!
    V = eps * (rng.standard_normal((N, b, r)) + 1j * rng.standard_normal((N, b, r))) / math.sqrt(b)
    for col in range(r):
        start = (col * lam0) % b
        for a in range(lam0):
            row = (start + a) % b
            V[:, row, col] += v_cls[:, a]
    return V


def solve_grassmann_lbfgs(
    q: int,
    d: int,
    complement: bool,
    b: int,
    r: int,
    seed: int,
    maxiter: int = 400,
    warm_code: list[tuple[int, ...]] | None = None,
    warm_eps: float = 0.12,
) -> dict:
    """Exact smooth L-BFGS-B on C^{N x b x r} with Q(xi) = V(xi) (V(xi)^* V(xi))^{-1} V(xi)^*."""
    rng = np.random.default_rng(seed)
    N = q ** d
    shape = (q,) * d
    axes = tuple(range(d))
    edge_mask = build_edge_mask(q, d, complement)
    gamma = r / float(b)
    I_b = np.eye(b, dtype=np.complex128)
    I_r = np.eye(r, dtype=np.complex128)

    if warm_code is not None and len(warm_code) > 0:
        V0 = classical_V_init(warm_code, q, d, b, r, rng, eps=warm_eps)
    else:
        V0 = (rng.standard_normal((N, b, r)) + 1j * rng.standard_normal((N, b, r))) / math.sqrt(b)

    x0 = np.concatenate([V0.real.ravel(), V0.imag.ravel()])
    n_half = N * b * r

    def loss_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        V = (x[:n_half] + 1j * x[n_half:]).reshape(N, b, r)
        # Gram matrix G_n = V_n^* V_n (N, r, r) + tiny ridge 1e-14 for safety
        Vh = np.swapaxes(V.conj(), -1, -2)  # (N, r, b)
        G = Vh @ V + 1e-14 * I_r  # (N, r, r)
        # Solve G^{-1} V^* -> W_h = G^{-1} V^* (N, r, b), so Q = V @ W_h (N, b, b)
        W_h = np.linalg.solve(G, Vh)  # (N, r, b)
        Q = V @ W_h  # (N, b, b), exact rank-r Hermitian projection!

        # FFT of Q over d grid axes: Qhat(s) = sum_xi exp(-2pi i s.xi/q) Q(xi)
        Q_grid = Q.reshape(shape + (b, b))
        Qhat = np.fft.fftn(Q_grid, axes=axes)

        # Residual R(s) = (1/N) Qhat(s) - gamma * I (at s=0), (1/N) Qhat(s) (on edges), 0 otherwise
        R = np.zeros_like(Qhat)
        R[(0,) * d] = Qhat[(0,) * d] / N - gamma * I_b
        R[edge_mask] = Qhat[edge_mask] / N

        # Loss L = (1/2) sum_s ||R(s)||_F^2 (scaled by N so gradient is O(1))
        # Using Parseval: dL/dQ(xi) = IFFT_d(R)(xi) * (N) * (1/N) -> wait:
        # Let L = 0.5 * sum_s ||R(s)||_F^2.
        # For Hermitian Q, dL / dQ(xi)^* = (1/N) sum_s exp(+2pi i s.xi/q) R(s) = IFFT_d(R)(xi)!
        # Check scaling! np.fft.ifftn(R) = (1/N) sum_s exp(+2pi i s.xi/q) R(s)! EXACT!
        loss = 0.5 * float(np.sum(np.abs(R) ** 2))
        G_Q = np.fft.ifftn(R, axes=axes).reshape(N, b, b)  # Hermitian gradient dL/dQ^*
        G_Q = 0.5 * (G_Q + np.swapaxes(G_Q.conj(), -1, -2))

        # Backprop through Q = V G^{-1} V^*:
        # dQ = dV W_h + W_h^* dV^* - Q dV W_h - W_h^* dV^* Q = (I - Q) dV W_h + W_h^* dV^* (I - Q)
        # Since G_Q is Hermitian:
        # Re Tr(G_Q dQ) = 2 Re Tr( W_h G_Q (I - Q) dV ) = 2 Re < (I - Q) G_Q W_h^*, dV >
        # Therefore Wirtinger gradient w.r.t. (Re V, Im V) is 2 * (I - Q) @ G_Q @ W!
        W = np.swapaxes(W_h.conj(), -1, -2)  # (N, b, r) = V G^{-1}
        GQ_W = G_Q @ W  # (N, b, r)
        grad_V = 2.0 * (GQ_W - Q @ GQ_W)  # (N, b, r)

        # Tiny norm regularizer to keep V well-conditioned (||G - I_r||_F^2 * 1e-9 doesn't move optimum!)
        # Actually, Q is scale-invariant, so adding 1e-8 * ||V^*V - I||_F^2 keeps G ~ I_r without biasing Q!
        diff_G = G - I_r
        loss += 1e-9 * float(np.sum(np.abs(diff_G) ** 2))
        grad_V += 4e-9 * (V @ diff_G)

        g_out = np.concatenate([grad_V.real.ravel(), grad_V.imag.ravel()])
        return loss, g_out

    res = minimize(
        loss_and_grad,
        x0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": maxiter, "ftol": 1e-20, "gtol": 1e-12, "maxcor": 20},
    )

    # Recompute exact unregularized residuals
    V = (res.x[:n_half] + 1j * res.x[n_half:]).reshape(N, b, r)
    Vh = np.swapaxes(V.conj(), -1, -2)
    G = Vh @ V
    W_h = np.linalg.solve(G, Vh)
    Q = V @ W_h
    p1_err = float(np.max(np.abs(Q @ Q - Q)))
    Qhat = np.fft.fftn(Q.reshape(shape + (b, b)), axes=axes)
    p2_err = float(np.max(np.abs(Qhat[(0,) * d] / N - gamma * I_b)))
    p3_err = float(np.max(np.abs(Qhat[edge_mask] / N))) if np.any(edge_mask) else 0.0
    # True unregularized Frobenius loss
    frob_loss = 0.5 * (
        float(np.sum(np.abs(Qhat[(0,) * d] / N - gamma * I_b) ** 2))
        + (float(np.sum(np.abs(Qhat[edge_mask] / N) ** 2)) if np.any(edge_mask) else 0.0)
    )
    # Non-commutativity max ||[Q(0), Q(xi)]||_F
    comm = Q[0][None, :, :] @ Q - Q @ Q[0][None, :, :]
    max_comm = float(np.max(np.linalg.norm(comm, axis=(-2, -1))))
    return {
        "seed": seed,
        "warm": warm_code is not None,
        "nit": int(res.nit),
        "frob_loss": frob_loss,
        "p1_err": p1_err,
        "p2_err": p2_err,
        "p3_err": p3_err,
        "max_c2_err": max(p2_err, p3_err),
        "max_comm": max_comm,
    }


def run_suite(name: str, q: int, d: int, complement: bool, cases: list[tuple[int, int, int, int]]) -> list[dict]:
    print(f"\n=== Target: {name} (q={q}, d={d}, comp={complement}) ===")
    cls_code = get_classical_is(q, d, complement)
    print(f"  Classical IS loaded: len={len(cls_code)}")
    out = []
    for b, r, n_trials, maxiter in cases:
        t0 = time.time()
        lam = b / float(r)
        best = None
        for s in range(n_trials):
            use_warm = (s % 2 == 1) and (len(cls_code) > 0)
            res = solve_grassmann_lbfgs(
                q, d, complement, b, r,
                seed=17500 + 100 * b + 10 * r + s,
                maxiter=maxiter,
                warm_code=cls_code if use_warm else None,
                warm_eps=0.10 if s < 2 else 0.35,
            )
            if best is None or res["frob_loss"] < best["frob_loss"]:
                best = res
        dt = time.time() - t0
        rec = {"target": name, "b": b, "r": r, "lambda": lam, "elapsed_sec": round(dt, 2), **best}
        out.append(rec)
        tag = "HIT!" if best["max_c2_err"] < 1e-6 else "WALL"
        print(
            f"  [{tag}] b={b:3d}, r={r:2d} (lam={lam:8.5f}): "
            f"frob={best['frob_loss']:.3e}, max_c2={best['max_c2_err']:.3e} (p2={best['p2_err']:.2e}, p3={best['p3_err']:.2e}), "
            f"p1={best['p1_err']:.1e}, comm={best['max_comm']:.3f}, warm={best['warm']}, {dt:.1f}s"
        )
    return out


def main() -> None:
    results = []
    # 1. Gate G1: C_5^2 (alpha = 5)
    results += run_suite("C_5^2 (Gate G1)", 5, 2, False, [
        (5, 1, 2, 300),
        (10, 2, 2, 300),
        (11, 2, 4, 400),  # lam = 5.5 > 5 (MUST WALL)
    ])
    # 2. C_7 (alpha_tr = 3)
    results += run_suite("C_7", 7, 1, False, [
        (3, 1, 2, 300),
        (7, 2, 4, 400),   # 3.5 > 3 (MUST WALL)
        (10, 3, 4, 400),  # 3.333 > 3 (MUST WALL)
        (31, 10, 4, 400), # 3.1 > 3 (MUST WALL)
    ])
    # 3. C_7^2 (alpha = 10, Stage 29 Tracial-NPA_2 = 10.0630 => r<=14 sealed; test r=1..16!)
    results += run_suite("C_7^2", 7, 2, False, [
        (10, 1, 4, 400),   # 10.0 (exact classical!)
        (21, 2, 4, 500),   # 10.5
        (31, 3, 4, 500),   # 10.333
        (51, 5, 4, 500),   # 10.20
        (101, 10, 4, 500), # 10.10
        (161, 16, 4, 500), # 10.0625 (FIRST ADMISSIBLE ABOVE STAGE 29 SEAL!)
    ])
    # 4. (C_7^c)^2 (alpha = 4, Tracial-NPA_2 = 4.0545, thbar^2 = 4.4517)
    results += run_suite("(C_7^c)^2", 7, 2, True, [
        (4, 1, 4, 400),    # 4.0
        (9, 2, 4, 500),    # 4.5
        (17, 4, 4, 500),   # 4.25
        (41, 10, 4, 500),  # 4.10
        (81, 20, 4, 500),  # 4.05 (FIRST ADMISSIBLE ABOVE STAGE 29 SEAL!)
    ])
    # 5. C_7^3 (343v, alpha = 33, Tracial_NC = 35.2437, th^3 = 36.5173)
    results += run_suite("C_7^3", 7, 3, False, [
        (33, 1, 2, 350),   # 33.0 (classical alpha!)
        (34, 1, 4, 450),   # 34.0 (> 33!)
        (35, 1, 4, 450),   # 35.0
        (67, 2, 4, 400),   # 33.5 (> 33, rank 2!)
    ])
    # 6. (C_7^c)^3 (343v, alpha = 8, Tracial_NC = 8.9815, thbar^3 = 9.3928)
    results += run_suite("(C_7^c)^3", 7, 3, True, [
        (8, 1, 4, 400),    # 8.0
        (9, 1, 6, 500),    # 9.0 (> 8)
        (17, 2, 4, 500),   # 8.5 (> 8, rank 2!)
        (25, 3, 4, 500),   # 8.333 (> 8, rank 3!)
    ])

    out_path = OUT_DIR / "probe1b_grassmann_lbfgs_out.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {len(results)} Grassmann L-BFGS records to {out_path}")


if __name__ == "__main__":
    main()
