r"""
Stage 37 Phase 2 — Track 37-P2 (2B):
Chiral-Flux-Twisted Partition Function Z_{C_q^2}(z, theta) & Z_{C_5^3}(z, theta)
Breaking -I Spatial Inversion via Exact Aharonov-Bohm / Helical Peierls Flux!

For slice transfer matrix T_{S, S'}(z, theta) = 1[S ~ S'] * z^{(|S|+|S'|)/2} * exp(i * theta * Phi(S, S')):
  1. Exact Helical Winding Flux Phi_hel(S, S') = #{(u in S, v in S') : v - u === +2 mod q}
                                                - #{(u in S, v in S') : v - u === -2 mod q}
     (Exact integer, ODD under S <-> S' AND ODD under -I spatial inversion!
      Hence T(z, theta) is HERMITIAN, and Z(z, theta) = Tr(T(z, theta)^q) is a REAL polynomial
      in z with coefficients that oscillate with cos(w * theta) by chiral winding number w!)
  2. Exact Sinusoidal Peierls Flux Phi_sin(S, S') = sum_{u in S, v in S'} sin(2*pi*(v - u) / q)
     (Smooth Aharonov-Bohm flux capturing both +-2 and +-3 steps!)

Tests on C_5^2, C_6^2, C_7^2, C_9^2, and C_5^3:
  - Does nonzero chiral magnetic flux theta break real-rootedness of C_5^2 and C_7^2,
    driving Lee-Yang zeros OFF the negative real axis toward the positive real axis (+R)?
  - What is the EXACT chiral winding-number spectrum of the 980 optimal 10-codes of C_7^2
    vs. the 10 optimal 5-codes of C_5^2 vs. the 28 optimal 9-codes of C_6^2?
  - At what critical flux theta_c does the satellite root z_alpha(theta) collide or diverge to infinity
    (total destructive Aharonov-Bohm interference of the supermultiplicative ground states!)?
"""
import json, math
import numpy as np
import mpmath as mp

mp.mp.dps = 50

def indep_sets_cycle(q):
    states = []
    for mask in range(1 << q):
        ok = True
        for i in range(q):
            if ((mask >> i) & 1) and ((mask >> ((i + 1) % q)) & 1):
                ok = False; break
        if ok: states.append(mask)
    return states

def build_chiral_transfer_2d(q, gauge="helical"):
    states = indep_sets_cycle(q)
    m = len(states)
    sz = np.array([bin(s).count("1") for s in states], dtype=int)
    bits = [[i for i in range(q) if (s >> i) & 1] for s in states]
    compat = np.zeros((m, m), dtype=bool)
    phi = np.zeros((m, m), dtype=np.float64)
    for i, s1 in enumerate(states):
        nc = s1
        for u in bits[i]:
            nc |= (1 << ((u + 1) % q)) | (1 << ((u - 1) % q))
        for j, s2 in enumerate(states):
            if (s2 & nc) == 0:
                compat[i, j] = True
                acc = 0.0
                for u in bits[i]:
                    for v in bits[j]:
                        d = (v - u) % q
                        if gauge == "helical":
                            if d == 2: acc += 1.0
                            elif d == q - 2: acc -= 1.0
                        elif gauge == "sin":
                            acc += math.sin(2.0 * math.pi * d / q)
                phi[i, j] = acc
    # Verify antisymmetry: phi[j, i] == -phi[i, j]
    assert np.allclose(phi, -phi.T, atol=1e-12)
    return states, sz, compat, phi

def poly_coeffs_at_theta(q, sz, compat, phi, theta):
    """
    Compute exact real polynomial Z(z, theta) = Tr(T(z, theta)^q) via exact DFT interpolation
    on the unit circle (or roots of unity) of degree max_deg = (q//2)*q!
    """
    m = len(sz)
    max_deg = (q // 2) * q
    # Exact polynomial matrix power using complex128 array of shape (m, m, max_deg+1) -> tiny since m <= 76!
    # Even simpler & 100% exact to machine precision: evaluate Tr(T(z_k, theta)^q) at N_pts = max_deg + 1
    # roots of unity z_k = r * exp(2pi i k / N_pts), then inverse FFT!
    # Better: use exact polynomial matrix multiplication in numpy (deg <= 20, m <= 76 -> 0.01s!).
    D = max_deg + 1
    # T_phase[i, j] = compat[i, j] * exp(i * theta * phi[i, j])
    T0 = np.where(compat, np.exp(1j * theta * phi), 0.0 + 0.0j)
    # Build polynomial trace directly: A(z)_{i,j} = T0[i, j] * z^{sz[j]}
    # Keep vector of matrices P[d] (m x m) representing degree d!
    # Wait: Tr(A^q) via exact evaluation at M = D points on circle |z| = 0.5?
    # Better: exact discrete convolution on small degree D <= 20!
    cur = np.zeros((D, m, m), dtype=np.complex128)
    for j in range(m):
        cur[sz[j], :, j] = T0[:, j]
    # Multiply by A, q - 1 times!
    for _ in range(q - 1):
        nxt = np.zeros((D, m, m), dtype=np.complex128)
        for d in range(D):
            M_d = cur[d]
            if not np.any(M_d): continue
            prod = M_d @ T0  # (m, m)
            for j in range(m):
                nd = d + sz[j]
                if nd < D:
                    nxt[nd, :, j] += prod[:, j]
        cur = nxt
    coeffs_c = np.array([np.trace(cur[d]) for d in range(D)])
    assert np.max(np.abs(coeffs_c.imag)) < 1e-8, f"Imaginary trace! {np.max(np.abs(coeffs_c.imag))}"
    coeffs = coeffs_c.real
    # Trim tiny trailing zeros? Keep up to true alpha(C_q^2)!
    return coeffs

def winding_spectrum_top_codes(q, sz, compat, phi):
    """Exact integer helical-winding histogram of ALL maximum independent sets of C_q^2!"""
    m = len(sz)
    alpha_2d = {5: 5, 6: 9, 7: 10, 8: 16, 9: 18}[q]
    # Exact integer DP tracking (deg, winding_w)!
    # Only need top degree alpha_2d!
    from collections import defaultdict
    hist = defaultdict(int)
    for start in range(m):
        # dp[u] = dict {(deg, w): count}
        dp = [defaultdict(int) for _ in range(m)]
        dp[start][(0, 0)] = 1
        for step in range(q):
            ndp = [defaultdict(int) for _ in range(m)]
            rem = q - 1 - step
            max_rem_deg = rem * (q // 2)
            for u in range(m):
                if not dp[u]: continue
                for v in range(m):
                    if not compat[u, v]: continue
                    sv = int(sz[v])
                    dw = int(round(phi[u, v]))
                    for (d, w), cnt in dp[u].items():
                        nd = d + sv
                        if nd <= alpha_2d and nd + max_rem_deg >= alpha_2d:
                            ndp[v][(nd, w + dw)] += cnt
            dp = ndp
        for (d, w), cnt in dp[start].items():
            if d == alpha_2d:
                hist[w] += cnt
    return dict(sorted(hist.items()))

def analyze_flux_sweep(q, gauge="helical"):
    states, sz, compat, phi = build_chiral_transfer_2d(q, gauge=gauge)
    alpha_2d = {5: 5, 6: 9, 7: 10, 9: 18}[q]
    print(f"\n================ CHIRAL FLUX SWEEP ON C_{q}^2 (gauge={gauge}, alpha={alpha_2d}) ================")
    if gauge == "helical":
        whist = winding_spectrum_top_codes(q, sz, compat, phi)
        print(f"  EXACT helical winding histogram of ALL {sum(whist.values())} optimal {alpha_2d}-codes: {whist}")

    thetas = [0.0, 0.05, 0.1, 0.2, 0.3, np.pi/10, 0.4, 0.5, np.pi/6, np.pi/4, np.pi/3, np.pi/2]
    rows = []
    for th in thetas:
        coeffs = poly_coeffs_at_theta(q, sz, compat, phi, th)[:alpha_2d + 1]
        c_top = coeffs[alpha_2d]
        # Find roots via numpy (check if c_top ~ 0 -> degree drops!)
        eff_deg = alpha_2d
        while eff_deg > 0 and abs(coeffs[eff_deg]) < 1e-7:
            eff_deg -= 1
        rts = np.roots(coeffs[:eff_deg + 1][::-1])
        cx = [z for z in rts if abs(z.imag) > 1e-5]
        pos_re = [z for z in rts if z.real > 1e-5]
        min_ang = float(np.degrees(min(abs(np.angle(z)) for z in rts))) if len(rts) else 180.0
        r_max = float(max(abs(z) for z in rts)) if len(rts) else 0.0
        top_z = sorted(rts, key=lambda z: abs(z), reverse=True)[0]
        print(f"  theta={th:6.4f}: c_top={c_top:+10.3f} | deg={eff_deg:2d} | cx={len(cx):2d} | Re>0:{len(pos_re):2d} | "
              f"min|arg|={min_ang:6.2f}deg | top_z={top_z.real:+9.3f}{top_z.imag:+8.3f}i")
        rows.append({
            "theta": float(th), "c_top": float(c_top), "eff_deg": int(eff_deg),
            "n_complex": len(cx), "n_pos_real_part": len(pos_re),
            "min_arg_deg": min_ang, "top_z": [float(top_z.real), float(top_z.imag)],
            "coeffs": [float(x) for x in coeffs]
        })
    return rows, (whist if gauge == "helical" else None)

def main():
    out = {}
    for q in [5, 6, 7]:
        rows_h, whist = analyze_flux_sweep(q, "helical")
        rows_s, _ = analyze_flux_sweep(q, "sin")
        out[f"C_{q}^2"] = {"helical_winding_top": whist, "helical_sweep": rows_h, "sin_sweep": rows_s}
    path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_chiral_flux_leeyang.json"
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")

if __name__ == "__main__":
    main()
