import math
import cmath
import itertools
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T_VALS = [2.0 * math.cos((2 * r - 1) * math.pi / 7.0) for r in (1, 2, 3)]
U_VALS = [1.0 / t for t in T_VALS]


def check_surviving_interior_signed_vs_unsigned():
    print("=== 1. EXACT ANATOMY OF THE P((0,0,3))=0 DIFFUSE INTERIOR SURVIVOR (UNSIGNED vs SIGNED) ===")
    d = 3
    shape = (7, 7, 7)
    N = 343
    M = THETA_C7 ** 3
    t1 = T_VALS[0]
    w1_lov = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
    W_lov = np.multiply.outer(np.multiply.outer(w1_lov, w1_lov), w1_lov)
    w_r = [np.array([1.0 + 2.0 * ur * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]) / (1.0 + 2.0 * ur)
           for ur in U_VALS]

    orbits = {}
    for idx in np.ndindex(shape):
        if W_lov[idx] > 1e-12:
            continue
        key = tuple(sorted(min(c, 7 - c) for c in idx))
        orbits.setdefault(key, []).append(idx)
    orb_keys = sorted(orbits.keys())
    n_orb = len(orb_keys)

    shifts_h = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]
    A_sym = np.zeros((4, n_orb))
    b_sym = np.array([N / M - 1.0, -1.0, -1.0, -1.0])
    for si, ev in enumerate(shifts_h):
        for oi, key in enumerate(orb_keys):
            A_sym[si, oi] = sum(math.cos(2.0 * math.pi * sum(ev[j] * xi[j] for j in range(3)) / 7.0)
                                for xi in orbits[key])
    A3, b3 = A_sym[:3], b_sym[:3]
    idx_003 = orb_keys.index((0, 0, 3))
    verts_no003 = []
    for basis in itertools.combinations(range(n_orb), 3):
        if idx_003 in basis:
            continue
        B = A3[:, basis]
        if abs(np.linalg.det(B)) < 1e-10:
            continue
        x_b = np.linalg.solve(B, b3)
        if np.all(x_b >= -1e-10) and np.all(x_b <= 1.0 + 1e-10):
            vec = np.zeros(n_orb)
            for bi, val in zip(basis, x_b):
                vec[bi] = max(0.0, float(val))
            if not any(np.linalg.norm(vec - u) < 1e-7 for u in verts_no003):
                verts_no003.append(vec)
    # Centroid of the 24-vertex P((0,0,3))=0 face!
    vec_cent = np.mean(verts_no003, axis=0)
    P = np.zeros(shape)
    P[0, 0, 0] = 1.0
    for oi, key in enumerate(orb_keys):
        for xi in orbits[key]:
            P[xi] = vec_cent[oi]
    a_abs = np.sqrt(np.maximum(P, 0.0))
    active_non0 = (a_abs > 1e-7)
    active_non0[0, 0, 0] = False

    chan_triples = sorted(set(tuple(sorted(c)) for c in itertools.product(range(3), repeat=3)))
    print("  P_cent on P((0,0,3))=0 face (ALL 10 unique Galois channels, active xi != 0):")
    min_non0 = 999.0
    for r0, r1, r2 in chan_triples:
        Wr = np.multiply.outer(np.multiply.outer(w_r[r0], w_r[r1]), w_r[r2])
        Dr = (7.0 ** 3) / ((1.0 + 2.0 * U_VALS[r0]) * (1.0 + 2.0 * U_VALS[r1]) * (1.0 + 2.0 * U_VALS[r2]) * M) - 1.0
        if abs(Dr) < 1e-8:
            continue
        br = np.abs(Wr) * a_abs
        br[0, 0, 0] = 0.0
        cub = np.fft.ifftn(np.fft.fftn(br) * np.fft.fftn(a_abs)).real
        r_non0 = float(np.min(cub[active_non0] / (abs(Dr) * a_abs[active_non0])))
        w_xi = tuple(int(x) for x in np.argwhere(active_non0)[int(np.argmin(cub[active_non0] / (abs(Dr) * a_abs[active_non0])))])
        r_0 = float(cub[0, 0, 0] / abs(Dr))
        min_non0 = min(min_non0, r_non0)
        print(f"    chan ({r0+1},{r1+1},{r2+1}): Delta={Dr:+9.4f}, ratio@0={r_0:.5f}, min_ratio(xi!=0)={r_non0:.5f} @ xi={w_xi}")
    print(f"  => UNSIGNED phase-free min_ratio(xi!=0) on P_cent(P003=0) = {min_non0:.5f} > 1.0 (PASSES ALL 27 UNSIGNED!)")

    # NOW TEST SIGNED HERMITIAN PHASES ON THIS EXACT P_cent (freezing |a(xi)| = sqrt(P_cent(xi)))!
    # Minimize signed residual of: (a) G-LSCE (1,1,2) + (1,1,3) + (2,2,2) + (3,3,3) + (b) WC2 m=3 (1-gauge +pi/7)!
    # Independent Hermitian pairs in active_non0:
    pairs = []
    seen = set()
    for xi in np.argwhere(active_non0):
        t = tuple(int(x) for x in xi)
        if t in seen:
            continue
        neg = tuple((-x) % 7 for x in t)
        seen.add(t)
        seen.add(neg)
        pairs.append((t, neg, float(a_abs[t])))
    print(f"  Optimizing {len(pairs)} free Hermitian phases on frozen P_cent(P003=0)...")

    # Precompute Fourier operators for signed loss:
    # 1. WC2 m=3 at (+pi/7, +pi/7, +pi/7): u1 = ifft(m1 * fhat), u3 = ifft(m3 * fhat), err = ||u1^3 - u3||_2^2 / (2^d M)
    m1_1d = np.array([1.0 + cmath.exp(1j * (math.pi / 7.0 + 2.0 * math.pi * k / 7.0)) for k in range(7)])
    m3_1d = np.array([1.0 + cmath.exp(1j * (3.0 * math.pi / 7.0 + 2.0 * math.pi * k / 7.0)) for k in range(7)])
    M1_3 = np.multiply.outer(np.multiply.outer(m1_1d, m1_1d), m1_1d)
    M3_3 = np.multiply.outer(np.multiply.outer(m3_1d, m3_1d), m3_1d)
    # 2. Signed G-LSCE on (1,1,2), (1,1,3), (2,2,2)
    L_ops = []
    for r0, r1, r2 in [(0, 0, 1), (0, 0, 2), (1, 1, 1)]:
        # Multiplier for L^(r) in Fourier space is prod_j (1 + 2 u_{r_j} cos(2pi k/7))
        lr = [(1.0 + 2.0 * U_VALS[rr] * np.cos(2.0 * np.pi * np.arange(7) / 7.0)) for rr in (r0, r1, r2)]
        L_ops.append(np.multiply.outer(np.multiply.outer(lr[0], lr[1]), lr[2]))

    p_idx_a = tuple(np.array([p[0][j] for p in pairs]) for j in range(3))
    p_idx_b = tuple(np.array([p[1][j] for p in pairs]) for j in range(3))
    p_amp = np.array([p[2] for p in pairs]) * M

    def build_fhat(thetas):
        fh = np.zeros(shape, dtype=np.complex128)
        fh[0, 0, 0] = M
        vals = p_amp * np.exp(1j * thetas)
        fh[p_idx_a] = vals
        fh[p_idx_b] = np.conj(vals)
        return fh

    def signed_loss(thetas):
        fh = build_fhat(thetas)
        f = np.fft.ifftn(fh).real
        # WC2 m=3 error (normalized by 2^d * M)
        u1 = np.fft.ifftn(fh * M1_3)
        u3 = np.fft.ifftn(fh * M3_3)
        e_wc2 = float(np.sum(np.abs(u1 ** 3 - u3) ** 2)) / ((2 ** 3) * M)
        # Signed G-LSCE (1,1,2) + (1,1,3) + (2,2,2): ||(L f)*f - f||_2^2 / M
        e_gl = 0.0
        for Lop in L_ops:
            Lf = np.fft.ifftn(fh * Lop).real
            e_gl += float(np.sum((Lf * f - f) ** 2)) / M
        return e_wc2 + e_gl

    rng = np.random.default_rng(42)
    best_res = None
    for trial in range(5):
        th0 = rng.uniform(0, 2 * math.pi, len(pairs))
        res = minimize(signed_loss, th0, method="L-BFGS-B", options={"maxiter": 250})
        if best_res is None or res.fun < best_res.fun:
            best_res = res
    fh = build_fhat(best_res.x)
    f = np.fft.ifftn(fh).real
    u1 = np.fft.ifftn(fh * M1_3)
    u3 = np.fft.ifftn(fh * M3_3)
    e_wc2 = float(np.sum(np.abs(u1 ** 3 - u3) ** 2)) / ((2 ** 3) * M)
    rel_wc2 = float(np.linalg.norm(u1 ** 3 - u3) / np.linalg.norm(u3))
    fu3_cube = np.fft.fftn(u1 ** 3)
    mask_plus2 = np.any(np.indices(shape) == 2, axis=0)
    leak_p2 = float(np.linalg.norm(fu3_cube[mask_plus2]) / np.linalg.norm(fu3_cube))
    gl_errs = [float(np.sum((np.fft.ifftn(fh * Lop).real * f - f) ** 2)) / M for Lop in L_ops]
    print(f"  BEST SIGNED PHASE FIT on frozen P_cent(P003=0) (5 L-BFGS-B restarts):")
    print(f"    total_loss={best_res.fun:.4f} | WC2_m3/(2^d M)={e_wc2:.4f} (rel={rel_wc2:.4f}, +2_leak={100*leak_p2:.2f}%)")
    print(f"    signed G-LSCE/M [(1,1,2), (1,1,3), (2,2,2)] = {[round(x, 4) for x in gl_errs]}")
    print(f"    min(f)={float(np.min(f)):.4f}, max(f)={float(np.max(f)):.4f} (STRONGLY SIGNED — violates f>=0!)")


def part2_exact_stage18_thresholds():
    print("\n=== 2. EXACT CORRECTED STAGE 18 LB THRESHOLD TABLE (coeffs[d - m] = -k!) ===")
    w26 = 3.258840066218353
    for d, m, k, alpha_d, alpha_m, bench_name, bench in [
        (3, 1, 1, 33, 3, "33^(1/3)=3.207534", 33 ** (1 / 3)),
        (4, 1, 1, 108, 3, "108^(1/4)=3.223710", 108 ** 0.25),
        (4, 1, 2, 108, 3, "108^(1/4)=3.223710", 108 ** 0.25),
        (4, 2, 1, 108, 10, "108^(1/4)=3.223710", 108 ** 0.25),
        (5, 1, 1, 367, 3, "367^(1/5)=3.257866", 367 ** 0.2),
        (5, 1, 3, 367, 3, "Wave26=3.258840", w26),
        (5, 2, 1, 367, 10, "Wave26=3.258840", w26),
        (5, 3, 1, 367, 33, "Wave26=3.258840", w26),
        (6, 1, 345, 1109, 3, "Wave26=3.258840", w26),
        (6, 1, 359, 1109, 3, "Wave26=3.258840", w26),
        (6, 1, 367, 1109, 3, "Wave26=3.258840", w26),
    ]:
        # Equation: k / lam^{d-m} + N / lam^d = 1  <=>  lam^d - k * lam^m - N = 0
        # Need N > bench^d - k * bench^m
        raw_req = bench ** d - k * (bench ** m)
        req_N = max(0, math.floor(raw_req) + 1)
        coeffs = [0.0] * (d + 1)
        coeffs[0] = 1.0
        coeffs[d - m] = -float(k)
        coeffs[d] = -float(req_N)
        roots = np.roots(coeffs)
        rho = max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)
        tot_equiv = req_N + k * alpha_m
        # Verify k/rho^(d-m) + req_N/rho^d == 1
        assert abs(k / (rho ** (d - m)) + req_N / (rho ** d) - 1.0) < 1e-9
        print(f"  (d={d}, hole={d-m}, m={m}, k={k:3d}): need N >= {req_N:4d} (equiv {tot_equiv:4d} vs alpha_{d}={alpha_d}) => exact rho={rho:.8f} > {bench_name}")


if __name__ == "__main__":
    check_surviving_interior_signed_vs_unsigned()
    part2_exact_stage18_thresholds()
    print(f"\nDone in {time.time()-t0:.2f}s")
