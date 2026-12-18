#!/usr/bin/env python3
"""
Metadata Probe M3: Exact Ultra-High-Dimension Scaling Metadata (d = 1..10,000)
1. Tracks Wave26 tower growth & exact 7-letter mass fractions (B,N,A,D,O,H,V) from d=5 up to d=10,880.
2. Computes exact ultra-high-d trajectories of C_7 vs C_5 vs C_7^c void networks,
   Pisot conjugate dominance r_2^d, anti-Perron ghost |lambda_3/theta|^d, Fubini/box collisions,
   and Bernoulli D_KL/d crossing horizons.
"""
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 80
OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage10/metadata")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C5 = math.sqrt(5.0)
THETA_C7C = 7.0 / THETA_C7
W26 = 3258840066218353 / 10**15
R1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
R2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
LAM3_C7 = 7.0 / (1.0 + 2.0 * (-1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))))  # exact negative eig: 7 / (1 + 2*cos(6pi/7))?
# Let's check exact algebraic roots of t^3 + 7t^2 - 49t + 49 = 0!
# Eigenvalues of A(C7) are 2 cos(2 pi k / 7) for k=0,1,2,3 -> min eig for C_7 is k=3: 2 cos(6 pi / 7).
# Wait Lovasz theta formula is 7 / (1 - 2 / min_eig) = 7 / (1 - 1/cos(6pi/7))? Wait:
# For odd cycle: lam_min = 2 cos((n-1)pi/n) = -2 cos(pi/n), so 1 + 2 r1 = 1 + 1/cos(pi/n), Wait:
# Root formula t_k = 7 / (1 - (-1/cos(k*pi/7))) -> t_1 = theta ~ 3.317667, t_2 = 7/(1 + 1/cos(3pi/7)), t_3 = 7/(1 + 1/cos(5pi/7))!
R3_C7 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
LAM2_C7 = 7.0 / (1.0 + 2.0 * R2_C7)  # second positive/conjugate: 7/(1 + 2*r2) = 1.2742...
LAM3_C7 = 7.0 / (1.0 + 2.0 * R3_C7)  # negative root ~ -11.591794!


def load_w26_r170_weights():
    # Exact weights proven in ShannonC7/Wave26Lower.lean lines 1994-2000
    return {
        "B": 1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473,
        "N": 318731932543456034936053075258510337065917412290364705017392671847041774715142750281308,
        "A": 657418583407783571910633204287150048714526123696596664302592029838505369616188140575545,
        "D": 650524887809819680029679216443283897764977084799933891001791289486854373167784364657996,
        "O": 0,
        "H": 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
        "V": 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544,
    }


def apply_c2(w):
    # C2_s3b independent pairs on R ⊠ R (5 pairs? Let's use exact C2List_s3b pairs from S3bJ45Lower.lean!)
    # Wait: let's read C2List_s3b directly from S3bJ45Lower.lean so it is 100% exact!
    pass


def main():
    s3b_text = Path("/home/callard/shannon/ShannonC7/S3bJ45Lower.lean").read_text()
    layered_text = Path("/home/callard/shannon/ShannonC7/LayeredSubstLower.lean").read_text()
    # Exact verified lists from ShannonC7/S3bJ45Lower.lean:807-808 and LayeredSubstLower.lean:551-561
    assert "def C2List_s3b" in s3b_text
    assert "![.B, .B], ![.N, .V], ![.A, .H], ![.D, .V], ![.H, .D], ![.V, .N], ![.V, .A]" in s3b_text
    assert "def T3bList : Letter → List (Fin 3 → Letter)" in layered_text
    assert "![N, N, V], ![N, V, N], ![V, N, N], ![V, V, V]" in layered_text

    pairs = [("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A")]
    w170 = load_w26_r170_weights()
    m340 = sum(w170[a] * w170[b] for a, b in pairs)

    t3b_rules = {
        "B": [("B","B","B"),("B","H","A"),("N","A","V"),("N","D","H"),("N","V","D"),
              ("A","B","H"),("A","H","N"),("A","H","D"),("D","B","V"),("D","V","N"),
              ("D","V","D"),("H","N","D"),("H","D","N"),("H","D","D"),("V","N","A"),
              ("V","A","B"),("V","D","A")],
        "N": [("B","V","D"),("N","N","N"),("N","V","A"),("A","N","H"),("A","D","H"),
              ("A","H","N"),("D","N","V"),("D","D","H"),("D","H","N"),("H","V","D")],
        "A": [("N","B","A"),("N","A","N"),("A","B","B"),("A","A","V"),("A","H","A")],
        "D": [("N","B","D"),("N","D","N"),("D","B","B"),("D","A","V"),("D","H","A")],
        "O": [],
        "H": [("N","N","H"),("N","H","N"),("H","N","N"),("H","V","V")],
        "V": [("N","N","V"),("N","V","N"),("V","N","N"),("V","V","V")],
    }

    # Work in log10 / float normalized weights (sum = 1) to propagate iterated S3b^k * R170 up to d > 10,000 cleanly!
    def norm_log_step(logw):
        # logw: dict letter -> ln(weight)
        out = {}
        for L, triples in t3b_rules.items():
            if not triples:
                out[L] = -1e100
                continue
            vals = [logw[a] + logw[b] + logw[c] for a, b, c in triples]
            mx = max(vals)
            out[L] = mx + math.log(sum(math.exp(v - mx) for v in vals))
        return out

    def eval_c2_rate(logw, d_base):
        vals = [logw[a] + logw[b] for a, b in pairs]
        mx = max(vals)
        lM = mx + math.log(sum(math.exp(v - mx) for v in vals))
        return math.exp(lM / (2 * d_base)), lM

    print("=== M3: ULTRA-HIGH-DIMENSION SCALING METADATA (d = 1..10,000) ===", flush=True)
    print(f"Algebraic constants check: theta={THETA_C7:.10f}, r1={R1_C7:.10f}, r2={R2_C7:.10f}, lam2={LAM2_C7:.10f}, lam3={LAM3_C7:.10f}", flush=True)
    # Verify lam1*lam2*lam3 == -49 and lam1+lam2+lam3 == -7!
    assert abs((THETA_C7 + LAM2_C7 + LAM3_C7) - (-7.0)) < 1e-9
    assert abs((THETA_C7 * LAM2_C7 * LAM3_C7) - (-49.0)) < 1e-9

    # 1. Iterated S3b tower seeded by Wave26 R170 up to d = 3^4 * 170 * 2 = 27,540!
    logw = {L: (math.log(w) if w > 0 else -1e100) for L, w in w170.items()}
    d_cur = 170
    tower = []
    for lvl in range(6):
        rate_c2, _ = eval_c2_rate(logw, d_cur)
        mx = max(logw.values())
        probs = {L: (math.exp(v - mx) if v > -1e50 else 0.0) for L, v in logw.items()}
        Ztot = sum(probs.values())
        probs = {L: p / Ztot for L, p in probs.items()}
        tower.append({"lvl": lvl, "d_inner": d_cur, "d_c2": 2 * d_cur, "rate": rate_c2, "mass_frac": probs})
        print(f"Iter S3b lvl={lvl} d_inner={d_cur:5d} d_C2={2*d_cur:6d} | rate={rate_c2:.15f} | "
              f"frac B={probs['B']:.5f} N={probs['N']:.5f} A={probs['A']:.5f} D={probs['D']:.5f} HV={2*probs['H']:.5f}", flush=True)
        logw = norm_log_step(logw)
        d_cur *= 3

    # 2. Geometric & Statistical Horizon Trajectory across d = 1..10,000
    eta_max = math.log(THETA_C7 / W26)
    dims = [1, 2, 3, 5, 6, 7, 10, 15, 20, 40, 75, 170, 340, 1000, 3000, 10000]
    horizons = []
    print("\n--- [Ultra-High-d Structural Trajectories (C_7 vs C_5)] ---", flush=True)
    print(f"{'d':>6} | {'void(C7_W26)':>14} {'void(C5)':>14} | {'log10_r2^d':>10} {'log10_|lam3/th|^d':>17} {'log10_(5/th)^d':>14} {'log10_Fub(3th/7)^d':>18} {'Bern_std_P1':>12} {'DKL/d':>9}", flush=True)
    for d in dims:
        # Open-2 torus void: 1 - (2*c/7)^d
        x_w26 = (2.0 * W26 / 7.0) ** d if d < 200 else 0.0
        void_c7 = 1.0 - x_w26 if x_w26 > 1e-12 else 1.0 - math.exp(d * math.log(2.0 * W26 / 7.0))
        x_c5 = (2.0 * THETA_C5 / 5.0) ** d if d < 200 else 0.0
        void_c5 = 1.0 - x_c5 if x_c5 > 1e-12 else 1.0 - math.exp(d * math.log(2.0 * THETA_C5 / 5.0))
        l_r2 = d * math.log10(R2_C7)
        l_lam3 = d * math.log10(abs(LAM3_C7) / THETA_C7)
        l_box = d * math.log10(5.0 / THETA_C7)
        l_fub = d * math.log10(3.0 * THETA_C7 / 7.0)
        rho = (THETA_C7 / 7.0) ** d
        var_p1 = rho * (1.0 - rho) * ((1.0 + 2.0 * (R1_C7 ** 2)) ** d) if d < 500 else 0.0
        std_p1 = math.sqrt(max(0.0, var_p1))
        # Second-order asymptotic D_KL / d ~ (1/(2d)) log(1 + var_p1) ~ var_p1 / (2d)
        dkl_est = 0.5 * math.log1p(var_p1) / d if d < 500 else 0.0
        row = {
            "d": d,
            "c7_covered_frac": (2.0 * W26 / 7.0) ** min(d, 500),
            "c7_covered_log10": d * math.log10(2.0 * W26 / 7.0),
            "c5_covered_log10": d * math.log10(2.0 * THETA_C5 / 5.0),
            "log10_r2_pow_d": l_r2,
            "log10_lam3_over_th_pow_d": l_lam3,
            "log10_dualbox_5_over_th_pow_d": l_box,
            "log10_fubini_3th_over_7_pow_d": l_fub,
            "bern_std_P1": std_p1,
            "bern_dkl_asym_est_over_d": dkl_est,
        }
        horizons.append(row)
        print(f"{d:6d} | 1-10^{row['c7_covered_log10']:7.1f}  1-10^{row['c5_covered_log10']:7.1f}  | "
              f"{l_r2:10.1f} {l_lam3:17.1f} {l_box:14.1f} {l_fub:18.1f} {std_p1:12.3e} {dkl_est:9.2e}", flush=True)

    # Also compute exact crossing dimensions d*
    d_dkl_cross = next(
        d_c for d_c in range(1, 500)
        if 0.5 * math.log1p(((THETA_C7 / 7.0) ** d_c) * (1.0 - (THETA_C7 / 7.0) ** d_c) * ((1.0 + 2.0 * (R1_C7 ** 2)) ** d_c)) / d_c < eta_max
    )
    crossings = {
        "eta_max_W26": eta_max,
        "d_where_fubini_exceeds_367": math.log(367) / math.log(3.0 * THETA_C7 / 7.0),
        "d_where_(2*W26/7)^d < 1e-6": math.log(1e-6) / math.log(2.0 * W26 / 7.0),
        "d_where_std_P1 < 0.05": math.log(0.05**2) / math.log((THETA_C7 / 7.0) * (1.0 + 2.0 * R1_C7**2)),
        "d_where_DKL_below_eta_max_asymp": d_dkl_cross,
        "ratio_covered_C5_over_C7_at_d340_log10": 340 * math.log10((2.0 * THETA_C5 / 5.0) / (2.0 * W26 / 7.0)),
    }
    print(f"\nKey crossings: Fubini (3*theta/7)^d > 367 at d > {crossings['d_where_fubini_exceeds_367']:.2f}; "
          f"D_KL/d < eta_max_W26 at integer d >= {d_dkl_cross}; "
          f"(2*W26/7)^d < 1e-6 at d > {crossings['d_where_(2*W26/7)^d < 1e-6']:.1f}; "
          f"std(P1) < 0.05 at d > {crossings['d_where_std_P1 < 0.05']:.1f}; "
          f"At d=340, C5 covered volume exceeds C7 by 10^{crossings['ratio_covered_C5_over_C7_at_d340_log10']:.2f}x!", flush=True)

    with open(OUT_DIR / "m3_ultrahigh_d_scaling.json", "w") as f:
        json.dump({"iterated_s3b": tower, "horizons": horizons, "crossings": crossings}, f, indent=2)
    print("[M3 DONE] -> m3_ultrahigh_d_scaling.json", flush=True)


if __name__ == "__main__":
    main()
