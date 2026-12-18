r"""
Stage 37 Phase 2 — Track 37-P2 (2B):
100-Digit mpmath Lee-Yang Zero Portrait & Close-Packing / Magnetic-Moment Analysis
of the EXACT Degree-33 Independence Polynomial I(C_7^{box 3}, z) (343 vertices)!
"""
import json, math
import numpy as np
import mpmath as mp

mp.mp.dps = 100

def main():
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt") as f:
        line = f.read().strip()
    parts = line.split()
    assert parts[0] == "POLY" and parts[1] == "C_7^3" and parts[2] == "DEG" and int(parts[3]) == 33
    coeffs = [int(x) for x in parts[5:]]
    assert len(coeffs) == 34
    assert coeffs[0] == 1 and coeffs[1] == 343 and coeffs[2] == 343 * (343 - 27) // 2
    assert coeffs[33] == 16672544

    # Check exact Newton log-concavity & ultra-log-concavity ratios i_k^2 / (i_{k-1} i_{k+1})!
    print("=== EXACT DEGREE-33 POLYNOMIAL I(C_7^3, z) ===")
    Z1 = sum(coeffs)
    print(f"Total independent sets Z(1) = {Z1} ({float(Z1):.6e})")
    print(f"Top ratios: i_32/i_33 = {coeffs[32]/coeffs[33]:.4f}, i_31/i_32 = {coeffs[31]/coeffs[32]:.4f}, "
          f"i_30/i_31 = {coeffs[30]/coeffs[31]:.4f}, i_29/i_30 = {coeffs[29]/coeffs[30]:.4f}, "
          f"i_28/i_29 = {coeffs[28]/coeffs[29]:.4f}, i_27/i_28 = {coeffs[27]/coeffs[28]:.4f}")

    # Check Newton inequality: (i_k / C(33, k))^2 >= (i_{k-1}/C(33,k-1)) * (i_{k+1}/C(33,k+1))
    newton_fails = []
    for k in range(1, 33):
        lhs = (coeffs[k] * coeffs[k]) * (k) * (33 - k)
        rhs = coeffs[k - 1] * coeffs[k + 1] * (k + 1) * (34 - k)
        ratio = (coeffs[k] ** 2 / (coeffs[k - 1] * coeffs[k + 1])) * (k * (33 - k)) / ((k + 1) * (34 - k))
        if lhs < rhs:
            newton_fails.append((k, ratio))
    print(f"Newton real-rootedness necessary condition failures: {len(newton_fails)} {newton_fails}")

    # 100-digit polyroots!
    rts = mp.polyroots([mp.mpf(v) for v in reversed(coeffs)], maxsteps=600, extraprec=100)
    # Verify residuals!
    max_rel_res = mp.mpf("0")
    for z in rts:
        val = mp.mpf("0")
        mag = mp.mpf("0")
        zp = mp.mpf("1")
        for c in coeffs:
            term = mp.mpf(c) * zp
            val += term
            mag += abs(term)
            zp *= z
        rel = abs(val) / mag
        if rel > max_rel_res:
            max_rel_res = rel
    print(f"100-digit root verification: max relative residual = {mp.nstr(max_rel_res, 6)}")

    rts_sorted = sorted(rts, key=lambda z: (abs(z), float(mp.im(z))))
    cx = [z for z in rts_sorted if abs(mp.im(z)) > mp.mpf("1e-20")]
    re = [z for z in rts_sorted if abs(mp.im(z)) <= mp.mpf("1e-20")]
    print(f"\n=== ALL 33 LEE-YANG ZEROS OF C_7^3: real={len(re)}/33, COMPLEX={len(cx)}/33 ===")
    min_ang = min(abs(float(mp.arg(z))) for z in rts_sorted)
    print(f"R_min = {mp.nstr(abs(rts_sorted[0]), 12)}, R_max = {mp.nstr(abs(rts_sorted[-1]), 12)}, min|arg(z)| = {np.degrees(min_ang):.6f} deg")

    prev_mod = None
    for idx, z in enumerate(rts_sorted, 1):
        mod = float(abs(z))
        gap_str = f"  [gap {mod/prev_mod:6.2f}x]" if (prev_mod is not None and mod / prev_mod > 2.0) else ""
        ang = np.degrees(float(mp.arg(z)))
        tag = "COMPLEX!" if abs(mp.im(z)) > mp.mpf("1e-20") else "real"
        w = 1 / z  # close-packing root w = 1/z!
        print(f"  #{idx:2d}: z = {float(mp.re(z)):+14.6f} {float(mp.im(z)):+12.6f}j  |z|={mod:13.6f}  "
              f"arg={ang:+8.3f}deg  w=1/z={float(mp.re(w)):+.6e}{float(mp.im(w)):+.3e}j  [{tag}]{gap_str}")
        prev_mod = mod

    # Also compute exact Mayer / Ursell cluster coefficients c_1..c_7 of log Z(z) = sum c_k z^k / k! (or sum a_k z^k)
    # Wait: log Z(z) = sum_{n>=1} kappa_n z^n where kappa_n = -(1/n) sum_k z_k^{-n}!
    # Compute exact thermodynamic magnetic moment m(z) = z Z'(z) / Z(z) and susceptibility chi(z) = z d m / dz along log z!
    print("\n=== THERMODYNAMIC MAGNETIC MOMENT m(z) = <I>_z & SUSCEPTIBILITY chi(z) = Var_z(I) ===")
    m_profile = []
    for log10_z in np.linspace(-2.0, 5.0, 29):
        z = mp.power(10, mp.mpf(str(log10_z)))
        # m(z) = sum z / (z - z_k), chi(z) = sum (-z * z_k) / (z - z_k)^2
        m_val = mp.re(sum(z / (z - zk) for zk in rts_sorted))
        chi_val = mp.re(sum(-z * zk / ((z - zk) ** 2) for zk in rts_sorted))
        m_profile.append({"log10_z": float(log10_z), "z": float(z), "m": float(m_val), "chi": float(chi_val)})
        if log10_z in (-2.0, -1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0):
            print(f"  z=10^{log10_z:+4.1f}: m(z) = {float(m_val):9.5f} (m^(1/3)={float(m_val)**(1/3):.5f}), chi(z) = {float(chi_val):9.5f}")

    # Save complete 60-digit JSON receipt!
    out = {
        "graph": "C_7^3", "vertices": 343, "alpha": 33,
        "Z_1": str(Z1),
        "coeffs": [str(c) for c in coeffs],
        "max_rel_residual_100dps": mp.nstr(max_rel_res, 10),
        "n_real": len(re), "n_complex": len(cx),
        "R_min": float(abs(rts_sorted[0])),
        "R_max": float(abs(rts_sorted[-1])),
        "min_arg_deg": float(np.degrees(min_ang)),
        "newton_fails": newton_fails,
        "roots_60dps": [[mp.nstr(mp.re(z), 60), mp.nstr(mp.im(z), 60)] for z in rts_sorted],
        "roots_float": [[float(mp.re(z)), float(mp.im(z))] for z in rts_sorted],
        "m_chi_profile": m_profile,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_leeyang_60dps.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")

if __name__ == "__main__":
    main()
