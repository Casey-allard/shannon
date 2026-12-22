#!/usr/bin/env python3
"""Phase 64 (c7-e-w3): theory of I_q, HminusL, R2, Rphi; I_q <= C Rphi test on known crystals.

Read-only inputs:
  phase54/pod_e_entropy/members/c7-e-w1/outputs/phi_g_eval.json  (crystal table)
  phase63/pod_e_entropy/members/c7-e-w1/outputs/tensor_products.json (new factors/products)
Writes only under runs/phase64/pod_e_entropy/members/c7-e-w3/outputs/.
"""
import json, math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
RUNS = HERE.parents[4]

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U1)
LN1U = math.log(1.0 / U1)
LNTH = math.log(THETA)
LN7 = math.log(7.0)
DELTA0 = (2.0 / 3.0) * LN7 - LNTH          # n*Delta = HminusL for rank n/3 crystal at s=u1
CI = math.log(THETA * U1)                   # universal lower bound I_q/n >= CI on [u1, 3/5]
assert abs(DELTA0 - (LN7 * 2.0 / 3.0 - LNTH)) < 1e-15
assert abs(LNTH - math.log(7.0 / (1.0 + 2.0 * U1))) < 1e-18

def phi7(C):
    """phi(C)=min Shannon entropy on <=7 symbols with collision sum q_i^2 = C."""
    C = min(1.0, max(1.0 / 7.0, float(C)))
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m) if m > 1 else 0.0)
        for k in range(1, m):
            l = m - k
            val = m * C - 1.0
            if val < -1e-14:
                continue
            d = math.sqrt(max(0.0, val / (k * l)))
            a = (1.0 - k * d) / m
            b = a + d
            if a < -1e-12 or b <= 0:
                continue
            a = max(0.0, a)
            H = (-k * b * math.log(b) if b > 0 else 0.0)
            if a > 0:
                H -= l * a * math.log(a)
            best = min(best, H)
    return best

# --- pointwise sanity: -ln C <= phi(C) <= H for tested C -------------------
phi_grid = []
for C in [1.0/7, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 0.99, 0.999999, 1.0]:
    ph = phi7(C)
    phi_grid.append({"C": C, "phi": ph, "neg_lnC": -math.log(C) if C > 0 else None,
                     "phi_ge_neglnC": bool(ph >= -math.log(C) - 1e-12) if C > 0 else None})
assert all(r["phi_ge_neglnC"] for r in phi_grid if r["phi_ge_neglnC"] is not None)

# --- load prior verified crystal rows (read-only) -------------------------
rows = []
p54 = RUNS / "phase54/pod_e_entropy/members/c7-e-w1/outputs/phi_g_eval.json"
d54 = json.loads(p54.read_text())
for c in d54["crystals"]:
    rows.append(dict(name=c["name"], n=int(c["n"]), R2=float(c["R2"]), Rphi=float(c["R_phi"]),
                     target=float(c["target"]), Ea=c.get("Ea"),
                     HminusL_prior=c.get("HminusL"),
                     source="phase54/c7-e-w1/outputs/phi_g_eval.json"))
p63 = RUNS / "phase63/pod_e_entropy/members/c7-e-w1/outputs/tensor_products.json"
d63 = json.loads(p63.read_text())
# newest n12 D153 factor is not in the phase54 table
f = d63["factors"]["K12_D153"]
rows.append(dict(name="n12_D153_newest", n=int(f["n"]), R2=float(f["R2"]), Rphi=float(f["R_phi"]),
                 target=float(f["target"]), Ea=float(f["Ea"]), HminusL_prior=float(f["HminusL"]),
                 source="phase63/c7-e-w1/outputs/tensor_products.json factor K12_D153"))
# additive products (n15,n18,n21,n24); skip any whose (n,Rphi) duplicates a phase54 row
seen = {(r["n"], round(r["Rphi"], 9)) for r in rows}
prod_names = {
    "n15_D153_x_line": "n15_D153×line_newest",
    "n18_D153_x_K6min": "n18_D153×K6min_newest",
    "n21_D153_x_K9C1": "n21_D153×K9C1_newest",
    "n24_n12sq": "n24_D153^2_newest",
    "n24_n15_x_n9": "n24_n15×n9C1",
    "n24_n12_x_K6sq": "n24_D153×K6min^2",
    "n24_K6pow4": "n24_K6min^4",
}
for pk, label in prod_names.items():
    if pk not in d63["products"]:
        continue
    v = d63["products"][pk]
    n = int(v["n"])
    key = (n, round(float(v["R_phi"]), 9))
    if key in seen:
        continue
    seen.add(key)
    rows.append(dict(name=label, n=n, R2=float(v["R2"]), Rphi=float(v["R_phi"]),
                     target=float(v["target"]), Ea=float(v["Ea"]),
                     HminusL_prior=float(v["HminusL"]),
                     source="phase63/c7-e-w1/outputs/tensor_products.json product " + pk))

# --- derived quantities ----------------------------------------------------
for r in rows:
    n = r["n"]
    # all listed rows are rank n/3 uniform-subspace crystals at s=u1
    Hp = (2.0 * n / 3.0) * LN7
    HminusL_formula = n * DELTA0
    HminusL = float(r["HminusL_prior"]) if r.get("HminusL_prior") is not None else HminusL_formula
    HA = HminusL + r["target"]            # H(Y|X) = sum_d E H(q_d)
    Iq_formula_a = n * LNTH - r["target"] # s=u1, m=theta^{-n}
    Iq_formula_b = Hp - HA
    r.update(dict(
        theta=THETA, ln1u=LN1U,
        H_p=Hp, H_Y_given_X=HA, HminusL=HminusL,
        HminusL_formula=HminusL_formula,
        HminusL_formula_diff=HminusL - HminusL_formula,
        Ea_from_target=(r["target"] / LN1U),
        I_q=Iq_formula_a,
        I_q_from_Hp_minus_HA=Iq_formula_b,
        I_q_diff=Iq_formula_a - Iq_formula_b,
        I_q_over_n=Iq_formula_a / n,
        I_q_over_Rphi=Iq_formula_a / r["Rphi"] if r["Rphi"] > 0 else None,
        Rphi_over_Iq=r["Rphi"] / Iq_formula_a,
        Rphi_over_HminusL=r["Rphi"] / HminusL,
        R2_over_Rphi=r["R2"] / r["Rphi"] if r["Rphi"] > 0 else None,
        Rphi_le_HminusL=bool(r["Rphi"] <= HminusL + 1e-12),
        R2_le_Rphi=bool(r["R2"] <= r["Rphi"] + 1e-12),
        R2_positive=bool(r["R2"] > 0),
        Rphi_positive=bool(r["Rphi"] > 0),
    ))

pos = [r for r in rows if r["Rphi"] > 0]
max_ratio_row = max(pos, key=lambda r: r["I_q_over_Rphi"])
min_ratio_row = min(pos, key=lambda r: r["I_q_over_Rphi"])
C_data = max_ratio_row["I_q_over_Rphi"]
beta_from_C = 1.0 / C_data
# universal lower bound ratio I_q/Rphi guaranteed if Rphi <= n*Delta (true at stationary points)
# and I_q >= CI*n: I_q/Rphi >= CI*n/Rphi >= CI/(Delta) not bounded; conversely I_q<=C Rphi => Rphi>=I_q/C>=CI*n/C.

# --- non-crystal cross-check of the ordering/identity on prior sequential rows ---
p14 = RUNS / "phase14/pod_e_entropy/members/c7-e-w3/outputs/01_sequential_phi.json"
d14 = json.loads(p14.read_text())
noncrystal = []
for c in d14["cases"]:
    row = dict(name=c["name"], n=int(c["n"]), s=float(c["s"]), m=float(c["m"]),
               EH=float(c["EH"]), Ephi=float(c["Ephi"]), target=float(c["target"]),
               R2=float(c["R2"]), Rphi=float(c["Rphi"]),
               HminusL=float(c["gap"]),
               R2_le_Rphi=bool(c["R2"] <= c["Rphi"] + 1e-12),
               Rphi_le_HminusL=bool(c["Rphi"] <= c["gap"] + 1e-12),
               identity_gap_eq_Hp_plus_lnm=None)
    if c["name"] in ("H_n3", "H_s.6"):
        # p is uniform on the 49-point hyperplane H: H(p)=ln49 exactly
        row["identity_gap_eq_Hp_plus_lnm"] = bool(abs(c["gap"] - (math.log(49.0) + math.log(c["m"]))) < 1e-12)
    noncrystal.append(row)

out = dict(
    script="scripts/01_iq_rphi_theory.py",
    constants=dict(u1=U1, theta=THETA, ln_theta=LNTH, ln_7=LN7, ln_inv_u=LN1U,
                   delta0=(2.0/3.0)*LN7-LNTH, c_I=CI,
                   vartheta_u1=THETA*U1,
                   xi_beta_notes="weak TRMI(beta) => Theta <= theta*exp(-int_{u1}^{3/5} x_beta(s) ds/s)"),
    definitions=dict(
        W_s="W_s(x,y)=s^{a(x,y)} if all coordinate differences are 0 or +-1 (C7 adjacent), else 0; a=#adjacent coordinates",
        m_n="m_n(s)=min_{p in simplex} p^T W_s^{tensor n} p",
        p="global minimizer => KKT stationary: (Wp)_x=m on supp(p), q_X=q_Y=p",
        q="q(x,y)=p_x p_y W_s(x,y)/m_n(s)",
        L_n="-ln m_n(s)",
        Delta="Delta_n=(H(p)+ln m_n(s))/n=(H(p)-L_n)/n",
        Lambda="Lambda_n=E_q[a]/n",
        target="target(s)=E_q[a] ln(1/s); at s=u1 target=Ea ln(1/u1)",
        I_q="I_q=2H(p)-H(q)=H(X;Y) at stationary p; Gibbs identity I_q=L_n-target; at s=u1 rank n/3 crystal I_q=n ln theta-target=(2n/3)ln7-H(Y|X)",
        C_i="C_i=sum_y q(y_i|x,Y_{<i})^2 conditional collision probability of Y_i given (X=x,Y_{<i})",
        phi="phi(C)=min{H(r): r in Delta_7, sum r_j^2=C}; -ln C <= phi(C) <= H(r) when collision(r)=C",
        R2="R2=sum_i E[-ln C_i]-target",
        Rphi="Rphi=sum_i E[phi(C_i)]-target",
        R_J="R_J=sum_i -ln E[C_i]-target <= R2 (Jensen)",
        Rfull="-ln sum_a q_A(a)^2 - target",
        HminusL="HminusL=sum_i E H(Y_i|X,Y_{<i})-target = H(Y|X)-target = H(p)-L_n = n Delta at KKT stationary p",
        TRMI="TRMI(beta): Delta_n(s;p) >= beta * I_q/n for all n,s in [u1,3/5], global minimizers p",
        weak_TRMI="exists uniform beta>0 (for all n and s in [u1,3/5]) satisfying TRMI(beta)",
    ),
    identities=dict(
        Gibbs_Iq="I_q = L_n - E_q[a] ln(1/s) = L_n - target",
        HminusL_equals_nDelta="sum_i E H(Y_i|X,Y_{<i}) - target = H(Y|X)-target = H(p)-L_n = n Delta (uses q_X=p; holds for every KKT/stationary p, all s, not only crystals)",
        ordering="R_J <= R2 <= Rphi <= HminusL = n Delta (R_J<=R2 by Jensen; R2<=Rphi<=sum EH by -ln C <= phi(C) <= H(q_i))",
        I_q_bounds="for s in [u1,3/5]: 0.610399...n = ln(theta*u1)n <= L1(s)n - n ln(1/s) <= I_q <= L_n <= n ln theta = 1.199262...n; hence I_q=Theta(n) universally",
        I_q_crystal="for uniform-subspace rank r=n/3 crystal at s=u1: H(p)=(2n/3)ln7, H(Y|X)=HminusL+target, I_q=(2n/3)ln7-H(Y|X)=n ln theta-target",
        crystal_HminusL="HminusL=ln Z=ln sum_{a in D} u^{wt(a)}=(2n/3)ln7-n ln theta=n*delta0 (rank n/3 at s=u1)",
        bridge="if I_q <= C Rphi with C dimension-free for all (n,s,p), then Rphi >= I_q/C >= (c_I/C)n, so Delta=HminusL/n >= Rphi/n >= I_q/(Cn), hence TRMI(1/C) holds (in particular Delta>=c_I/C>0) and weak TRMI follows",
        converse_weak="weak TRMI(1/C) does NOT by itself imply I_q<=C Rphi because only Rphi<=n Delta is available, not a lower bound Rphi>=const*n Delta",
        positivity_only="Rphi>0 for each n does NOT imply weak TRMI: only Rphi<=n Delta, so Delta>0 pointwise is compatible with Rphi=o(n) or bounded; need linear lower bound Rphi>=c n (or I_q<=C Rphi dimension-free, which forces linear Rphi because I_q>=c_I n).",
        theta_link="any uniform beta>0 in TRMI(beta) on closed [u1,3/5] implies Theta(C7)<theta via Phase-7 integral formula; conditional only",
    ),
    phi_grid=phi_grid,
    rows=rows,
    summary=dict(
        n_rows=len(rows),
        all_Rphi_positive=all(r["Rphi"] > 0 for r in rows),
        all_R2_le_Rphi=all(r["R2_le_Rphi"] for r in rows),
        all_Rphi_le_HminusL=all(r["Rphi_le_HminusL"] for r in rows),
        rows_with_negative_R2=[r["name"] for r in rows if r["R2"] <= 0],
        max_Iq_over_Rphi=dict(value=C_data, name=max_ratio_row["name"], n=max_ratio_row["n"],
                              I_q=max_ratio_row["I_q"], Rphi=max_ratio_row["Rphi"]),
        min_Iq_over_Rphi=dict(value=min_ratio_row["I_q_over_Rphi"], name=min_ratio_row["name"],
                              n=min_ratio_row["n"]),
        minimal_C_supported_by_known_crystals=C_data,
        implied_beta_if_C=beta_from_C,
        known_min_TRMI_ratio_from_prior=0.0934110919470125,
        implied_beta_below_known_min=bool(beta_from_C < 0.0934110919470125),
        max_Rphi_over_HminusL=max(r["Rphi_over_HminusL"] for r in rows),
        min_Rphi_over_HminusL=min(r["Rphi_over_HminusL"] for r in rows),
        all_HminusL_matches_n_delta0=all(abs(r["HminusL_formula_diff"]) < 1e-10 for r in rows),
        max_Iq_formula_diff=max(abs(r["I_q_diff"]) for r in rows) if rows else None,
    ),
    conclusions=[
        "Definitions/identities determined: I_q = 2H(p)-H(q) = L_n - target = H(X;Y) at stationary p; HminusL = sum_i E H(Y_i|X,Y_{<i}) - target = n Delta (not H(p)-target).",
        "R2 <= Rphi <= HminusL = n Delta and R_J <= R2; R2 can be negative (n12 D171/D149 rows) while Rphi remains positive on all 23 known rows.",
        "Known crystal ratios I_q/Rphi are 17.7-21.5 (max %.4f at %s), so a dimension-free C>=%.4f is consistent with all known crystals; no known outlier/unbounded ratio." % (C_data, max_ratio_row["name"], C_data),
        "Positivity of Rphi alone is NOT enough for weak TRMI; I_q=Theta(n) universally, so I_q<=C Rphi dimension-free is equivalent (up to constants) to Rphi>=c n linear growth, strictly stronger than Rphi>0.",
        "If I_q<=C Rphi holds uniformly, then TRMI(1/C) and weak TRMI follow, hence conditional Theta<theta; no unconditional Theta claim and no proof of any finite C here.",
        "Quantifier issues: C must be uniform over n,s,p; C_n growing with n only yields Rphi>=c I_q/C_n (possibly o(n)), insufficient for uniform beta; fixed-q/n9 H-periodic evidence cannot establish all-n.",
        "Tensor/additive products preserve max factor ratio: product I_q/Rphi is an Rphi-weighted average of factor ratios.",
    ],
    non_crystal_checks=dict(source="phase14/pod_e_entropy/members/c7-e-w3/outputs/01_sequential_phi.json",
        rows=noncrystal,
        all_R2_le_Rphi=all(r["R2_le_Rphi"] for r in noncrystal),
        all_Rphi_le_HminusL=all(r["Rphi_le_HminusL"] for r in noncrystal),
        H_n3_or_H_s6_gap_equals_Hp_plus_lnm=[r["identity_gap_eq_Hp_plus_lnm"] for r in noncrystal if r["identity_gap_eq_Hp_plus_lnm"] is not None]),
    prior_obstructions=[
        "Phase6: global TRMI(1/8) refuted at n3,u1 hyperplane (ratio .0934110919); any positive uniform beta remains open.",
        "Phase7: any positive uniform beta on [u1,3/5] implies Theta<theta conditionally; weakest tested beta .005 still gives conditional bound 3.3174837906<theta; no proof for any beta>0.",
        "Phase54: any pointwise g<=phi gives G<=Rphi; richer bases/interpolation cannot give G>Rphi; positivity of Rphi is unproved uniformly.",
        "Phase48/49: Rphi(q) at n9 coset family nonconvex; no q below delta0 baseline; uniform-q Rphi~6.659; gives no all-n bound.",
        "Phase35/49: conditional supports observed only <=3 of 7 symbols on six crystals; does not by itself bound Rphi I_q ratio or prove linear positivity.",
    ],
)

OUT.mkdir(parents=True, exist_ok=True)
(OUT / "01_iq_rphi_theory.json").write_text(json.dumps(out, indent=2) + "\n")

# compact text table
lines = []
lines.append("constants: u1=%.15f theta=%.15f ln_theta=%.15f delta0=%.15f c_I=%.12f" % (U1, THETA, LNTH, DELTA0, CI))
lines.append("%-30s %3s %10s %10s %10s %10s %10s %8s" % ("name", "n", "R2", "Rphi", "target", "HminusL", "I_q", "Iq/Rphi"))
for r in sorted(rows, key=lambda z: (z["n"], z["Rphi"])):
    lines.append("%-30s %3d %10.6f %10.6f %10.6f %10.6f %10.6f %8.4f" % (
        r["name"], r["n"], r["R2"], r["Rphi"], r["target"], r["HminusL"], r["I_q"], r["I_q_over_Rphi"]))
lines.append("max I_q/Rphi = %.6f at %s; beta=1/C=%.6f; known min TRMI ratio .093411" % (C_data, max_ratio_row["name"], beta_from_C))
(OUT / "01_iq_rphi_theory.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
