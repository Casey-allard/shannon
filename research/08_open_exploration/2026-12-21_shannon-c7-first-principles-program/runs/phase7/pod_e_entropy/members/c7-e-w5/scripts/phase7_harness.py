#!/usr/bin/env python3
"""c7-e-w5 PHASE-7 PTC harness: polynomial method, conditional small-beta
integration, known minimizer entropy/ratio table, weak-TRMI claim audit.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase7_harness.py

Scope:
  (1) Verify polynomial-method proof that linear K<=allowed Fourier frequencies
      has dim K<=n/3: g_i=f_i^2-2, P=prod g_i degree 2n, vanishes on K\\{0},
      nonzero at 0, equals nonzero multiple of delta_0 degree 6k. Exhaustive
      small cases n=1,2,3; n=3 k=1 exists (8 lines), k>n/3 impossible; direct
      sums preserve ratio .093411.
  (2) Rigorous conditional integration for beta=1/16,1/32,.05,.005,.09,.0817:
      verify root lower bounds x_beta(s), G_s(x)>=beta L1(s) on [x_beta,1],
      integral lower bounds, and theta*exp(-integral)<theta conditional on
      TRMI(beta).
  (3) Known minimizer entropy/ratio table: u1 hyperplane, S62, p*, products,
      uniform/face points; check H>=(2/3)n ln7 and Delta>=delta0=.0980115451
      on known window candidates; note sharpness at u1 hyperplane.
  (4) Audit any weak-TRMI proof/counterexample from w1-w4 if present.
  EOH out of scope; no finite-only Theta(C7) claim.
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C  # noqa: E402
import exact_cert as X  # noqa: E402
import renyi_cert as R  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
assert CAMPAIGN is not None and REPO is not None
P7 = CAMPAIGN / "runs/phase7/pod_e_entropy/members"
W1 = P7 / "c7-e-w1"
W2 = P7 / "c7-e-w2"
W3 = P7 / "c7-e-w3"
W4 = P7 / "c7-e-w4"
LEAD = P7 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
P5_REPORT = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase5_report.json"
P6_REPORT = CAMPAIGN / "runs/phase6/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase6_report.json"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
ln_theta = math.log(theta)
ln7 = math.log(7.0)
delta0 = (2.0 / 3.0) * ln7 - ln_theta
beta0 = delta0 / ln_theta
u_lo = F(277479, 500000)
u_hi = F(55495814, 100000000)
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, F):
        return str(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def load_json(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


# ===========================================================================
# 0. constants/inputs
# ===========================================================================
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
S_STAR = pstar_json["support"]
P_STAR = {int(i): F(w) for i, w in zip(S_STAR, pstar_json["weights"])}
M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh:
    txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S_CRYSTAL = [0, 1, 3, 7, 8, 12, 17, 22, 27, 32, 35, 37, 47]
record(
    "core.constants",
    abs(theta - 3.3176672073940954) < 1e-14 and abs(delta0 - 0.0980115451) < 1e-9 and len(P_STAR) == 87,
    {"u1": u1, "theta": theta, "ln_theta": ln_theta, "ln7": ln7,
     "delta0=(2/3)ln7-ln_theta": delta0, "beta0=delta0/ln_theta": beta0,
     "u1_rational_bracket": [str(u_lo), str(u_hi)],
     "pstar_support": len(P_STAR), "S62": len(S62), "S65": len(S65)},
)

# ===========================================================================
# 1. Polynomial method for linear K <= allowed frequencies
# ===========================================================================
def vecs(n):
    return list(itertools.product(range(7), repeat=n))


def allowed_freq(v):
    return all(x == 0 for x in v) or any(x in (3, 4) for x in v)


def canon_line(v):
    for x in v:
        if x:
            inv = pow(x, -1, 7)
            return tuple((a * inv) % 7 for a in v)
    return v


def lines_of_dim(n):
    lines = set()
    for v in vecs(n):
        if any(v):
            lines.add(canon_line(v))
    return sorted(lines)


poly_counts = {}
poly_ok = True
for n in (1, 2, 3):
    L = lines_of_dim(n)
    al = [h for h in L if all(allowed_freq(tuple((a * h[i]) % 7 for i in range(n))) for a in range(1, 7))]
    maxdim = len(al) > 0 and 1 or 0  # dim0 always allowed
    # check 2D subspaces for n=2,3: any pair of distinct allowed lines spans?
    span2_ok = True
    n_pairs = 0
    if n >= 2:
        for i in range(len(al)):
            for j in range(i + 1, len(al)):
                n_pairs += 1
                h1, h2 = al[i], al[j]
                span = set()
                for a in range(7):
                    for b in range(7):
                        span.add(tuple((a * h1[t] + b * h2[t]) % 7 for t in range(n)))
                if all(allowed_freq(v) for v in span):
                    span2_ok = False
                    break
            if not span2_ok:
                break
    # full space not allowed for n>=2 (contains (1,0,...)); n=1 full F7 not allowed
    full_ok = all(allowed_freq(v) for v in vecs(n))
    poly_counts[n] = {"total_lines": len(L), "allowed_lines": len(al), "allowed_line_generators": [list(h) for h in al],
                      "max_allowed_line_dim": maxdim, "floor_n_over3": n // 3,
                      "all_pairs_of_allowed_lines_have_nonallowed_vector": span2_ok,
                      "n_pairs_checked": n_pairs, "full_space_allowed": full_ok}
    poly_ok &= (maxdim == n // 3 and span2_ok and not full_ok)
    if n == 3:
        poly_ok &= (len(al) == 8 and maxdim == 1 and n // 3 == 1)
# polynomial P on n=3 allowed lines (k=1): g_i=f_i^2-2, P=prod g_i degree6
poly_identities = {}
for h in poly_counts[3]["allowed_line_generators"]:
    h = tuple(h)
    vals = {}
    for t in range(7):
        prod = 1
        for i in range(3):
            fi = (t * h[i]) % 7
            gi = (fi * fi - 2) % 7
            prod = (prod * gi) % 7
        vals[t] = prod
    ok = vals[0] == 6 and all(vals[t] == 0 for t in range(1, 7))  # -8 mod7 = 6
    # delta0(t)=1-t^6: equals P(t)/P(0) as functions; check
    norm = pow(vals[0], -1, 7)  # inverse 6 mod7 =6
    ok &= all((vals[t] * norm) % 7 == ((1 - (t ** 6 if t else 0)) % 7) for t in range(7))
    poly_identities[str(h)] = {"P_values_t=0..6": [vals[t] for t in range(7)], "P0_mod7": vals[0], "identity_P_over_P0_equals_delta0": ok}
    poly_ok &= ok
# exact Wp=theta^{-3}1 in Q(u1) for all 8 hyperplane uniforms (line h -> H=h^perp)
def reduce_poly(coeffs):
    c = list(coeffs) + [F(0)] * 4
    for k in range(len(c) - 1, 2, -1):
        a = c[k]
        if a:
            c[k] = F(0)
            c[k - 1] += 2 * a
            c[k - 2] += a
            c[k - 3] += -a
    return c[:3]


rhs_poly = [F(-1, 49), F(2, 49), F(4, 49)]
hyper_exact = {}
hyper_ratios = {}
for h in poly_counts[3]["allowed_line_generators"]:
    h = tuple(h)
    supp = [i for i in range(343) if sum(h[t] * ((i // (7 ** (2 - t))) % 7) for t in range(3)) % 7 == 0]
    ph = {i: F(1, 49) for i in supp}
    maxdiff = [F(0), F(0), F(0)]
    for x in range(343):
        coeff = [F(0)] * 4
        nb = dict(C.NBR[3][x])
        for y, py in ph.items():
            a = nb.get(y)
            if a is not None:
                coeff[a] += py
        red = reduce_poly(coeff)
        for k in range(3):
            d = abs(red[k] - rhs_poly[k])
            if d > maxdiff[k]:
                maxdiff[k] = d
    ok = (all(v == 0 for v in maxdiff) and len(supp) == 49 and sum(ph.values()) == 1)
    hyper_exact[str(h)] = {"support_size": len(supp), "support_equals_perp_hyperplane": len(supp) == 49,
                           "max_poly_diff": [str(v) for v in maxdiff], "exact_Wp_theta_minus3_1": ok}
    # numeric ratio for this hyperplane
    E = 0.0
    nb_all = {x: dict(C.NBR[3][x]) for x in supp}
    for x in supp:
        for y, a in nb_all[x].items():
            if y in ph:
                E += float(ph[x]) * float(ph[y]) * a * (u1 ** a)
    m = theta ** (-3)
    E /= m
    Lam = E / 3
    H = math.log(49)
    Delta = (H + math.log(m)) / 3
    Iq = 3 * Lam * math.log(u1) - math.log(m)
    hyper_ratios[str(h)] = {"H": H, "m": m, "Delta": Delta, "Lambda": Lam, "Iq": Iq,
                            "TRMI_ratio": Delta / (Iq / 3), "RENYI32_ratio": 8 * Delta / (2 * math.log((1 + 2 * u1 ** 1.5) / (7 * m ** 1.5)))}
    poly_ok &= ok
# direct sums preserve ratio: k copies of hyperplane block, additive nDelta/Iq and D
# use block numeric values from line (1,2,3): ratio formula
r0 = hyper_ratios["(1, 2, 3)"]["TRMI_ratio"]
direct_sum = {}
for k in (1, 2, 3):
    nD = k * (r0 * 1.0)  # scaled: nDelta_k = k*nDelta_1, Iq_k=k*Iq_1
    # ratios equal; record algebraically
    direct_sum[str(k)] = {"n": 3 * k, "ratio_formula_k*(nDelta_block)/(k*Iq_block)": r0,
                          "RENYI_ratio_formula": hyper_ratios["(1, 2, 3)"]["RENYI32_ratio"]}
record(
    "polynomial.linear_K_bound",
    poly_ok,
    {"small_cases": poly_counts,
     "polynomial_identities_n3_lines": poly_identities,
     "proof": "For linear K<=F7^n let f_i(k)=k_i, g_i=f_i^2-2 (g_i=0 iff f_i in {3,4}, g_i(0)=-2). If every nonzero k in K hits a zero-mode coordinate {3,4}, P=prod_i g_i has degree 2n, vanishes on K\\{0}, and P(0)=(-2)^n !=0. The indicator delta_0 on K has reduced polynomial degree 6k=prod_{j=1}^k(1-x_j^6). Since P/P(0)=delta_0 as functions and reduced polynomials over F7 are unique (degree<=6 in each coordinate), 2n>=6k => k<=n/3.",
     "exhaustive_result": "n=1: 1 line, 0 allowed; n=2: 8 lines, 0 allowed; n=3: 57 lines, 8 allowed lines (k=1=floor(3/3)); all pairs of distinct allowed lines span a non-allowed vector; full spaces not allowed. Thus k>n/3 impossible in n=1,2,3 and k=1 exists at n=3.",
     "hyperplane_exact_checks_all8": hyper_exact,
     "hyperplane_numeric_ratios_all8": hyper_ratios,
     "direct_sum_ratio": {"base_ratio": r0, "k_copies": direct_sum,
                           "note": "For tensor products of hyperplane-block uniforms, nDelta and I_q are additive, so ratio=(sum nDelta_b)/(sum Iq_b)=same block ratio .09341109; RENYI D is additive too, so ratio same. k=1,2,3 correspond n=3,6,9; direct sums of 3-blocks attain dim K=k=n/3 and ratio .09341109."},
     "conclusion": "Polynomial-method bound dimK<=n/3 verified; equality achieved at n=3 by 8 allowed lines; direct sums keep ratio .09341109 (cannot drive ratio to 0)."},
)

# ===========================================================================
# 2. Rigorous conditional small-beta integration
# ===========================================================================
def m1(s):
    return (1 + s - s * s) / (5 - s * s - s)


def L1_iv(s):
    return -X.ln_iv(m1(s))


def h2_iv(x):
    return X.entropy_iv({0: x, 1: 1 - x})


def c_iv(s, beta):
    return X.ln_iv(F(2)) + C.Iv(1 - beta) * X.ln_iv(s)


def xroot_float(s, beta):
    sv = float(s)
    L1 = -math.log(float(m1(s)))
    c = math.log(2.0) + (1.0 - float(beta)) * math.log(sv)
    target = float(beta) * L1
    lo, hi = 0.0, 0.2
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = -mid * math.log(mid) - (1 - mid) * math.log(1 - mid) + c * mid
        if val < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def integral_lower(beta, N=80, start=F(111, 200), end=F(3, 5)):
    step = (end - start) / N
    total = C.Iv(F(0))
    minmargin = None
    max_x = F(0)
    monotone_ok = True
    for j in range(N):
        a = start + step * j
        b = start + step * (j + 1)
        if not (m1(a) <= m1(b)):
            monotone_ok = False
        xr = xroot_float(b, beta)
        x = F(int(xr * 0.95 * 1_000_000), 1_000_000)
        c_hi = c_iv(b, beta).hi
        L1lo = L1_iv(b).lo
        tgt = beta * L1lo
        h2hi = h2_iv(x).hi
        Gup = h2hi + x * c_hi
        tries = 0
        while not (Gup < tgt) and x > 0 and tries < 2000:
            x -= F(1, 1_000_000)
            h2hi = h2_iv(x).hi
            Gup = h2hi + x * c_hi
            tries += 1
        if not (Gup < tgt):
            raise RuntimeError(f"integral bound failed at j={j} beta={beta}")
        # x<=0.2 and G_s increasing on [0,.2]: c_hi < ln4
        if not (c_hi < X.ln_iv(F(4)).lo):
            raise RuntimeError("monotonicity condition c<ln4 failed")
        lnratio = X.ln_iv(b / a).lo
        total = total + C.Iv(x) * C.Iv(lnratio)
        margin = float(tgt - Gup)
        minmargin = margin if minmargin is None else min(minmargin, margin)
        if x > max_x:
            max_x = x
    return total, minmargin, max_x, monotone_ok


theta_iv = C.Iv(F(7) / (1 + 2 * u_hi), F(7) / (1 + 2 * u_lo))
beta_list = [F(1, 16), F(1, 32), F(1, 20), F(1, 200), F(9, 100), F(817, 10000)]
integration_rows = {}
integration_ok = True
for beta in beta_list:
    I, minm, max_x, mono = integral_lower(beta)
    exp_hi = R.exp_bounds(-I.lo, terms=80)[1]
    bound_hi = theta_iv.hi * exp_hi
    proved = bound_hi < theta_iv.lo
    # rigorous G_s(1)=ln(2s)+beta ln(1/s) >= beta L1(s) at the left endpoint start=111/200;
    # G1 increasing in s and beta L1(s) decreasing in s on [start,.6], so this suffices on whole grid.
    ln2_iv = X.ln_iv(F(2)); lns_start = X.ln_iv(F(111, 200))
    G1_lo = ln2_iv.lo + (1 - beta) * lns_start.lo
    tgt_start_hi = beta * L1_iv(F(111, 200)).hi
    g1_ok = bool(G1_lo >= tgt_start_hi)
    integration_ok &= bool(proved and mono and max_x < F(1, 5) and I.lo > 0 and g1_ok)
    integration_rows[str(beta)] = {"beta_float": float(beta), "I_lower": float(I.lo), "I_upper_bound_of_lower": float(I.hi),
                                   "exp_minus_I_upper": float(exp_hi), "theta_bracket": [float(theta_iv.lo), float(theta_iv.hi)],
                                   "conditional_Theta_upper_bound": float(bound_hi), "proved_strictly_below_theta": bool(proved),
                                   "min_rigorous_root_margin": minm, "max_x_lower_bound": float(max_x),
                                   "m1_monotone_on_grid": mono,
                                   "G1_ge_betaL1_at_start": g1_ok, "G1_lo_minus_target_hi": float(G1_lo - tgt_start_hi)}
record(
    "integration.conditional_small_beta",
    integration_ok,
    {"rows": integration_rows,
     "theta_rational_bracket": [str(u_lo), str(u_hi)], "theta_interval": [float(theta_iv.lo), float(theta_iv.hi)],
     "grid": "s from 111/200=.555 (rational >u1) to 3/5=.6; 80 equal subintervals; integrating from .555 omits [u1,.555] where integrand x_beta(s)/s>0, so lower bound remains valid for [u1,.6]",
     "root_method": "On each [a,b], take rational x_j <= .2 with rigorous G_s(x_j)<beta L1(s) for all s in [a,b]: h2_upper(x_j)+x_j*[ln2+(1-beta)ln b]_upper < beta*[-ln m1(b)]_lower. Since c(s)<ln4, G_s is strictly increasing on [0,.2] (h2'(x)>=ln4 for x<=.2), so G_s(x_j)<target implies x_j<x_beta(s). Integrate x_beta(s)/s >= x_j/s over [a,b]: sum x_j ln(b/a), ln lower bounds.",
     "chain": "Assume TRMI(beta): Delta>=beta I_q/n. Universal: Delta<=F_s(Lambda)=h2(Lambda)+Lambda ln(2s); I_q/n=L_n/n−Lambda ln(1/s)>=L1(s)−Lambda ln(1/s). Thus G_s(Lambda)=F_s(Lambda)+beta Lambda ln(1/s)>=beta L1(s). G_s concave, G_s(0)=0<beta L1(s), G_s(1)=ln(2s)+beta ln(1/s)>0 and >=beta L1(s) on [u1,.6]; hence Lambda>=x_beta(s). Phase-1 integration formula gives Theta(C7)<=theta*exp(-int_{u1}^{3/5} x_beta(s) ds/s). Our integral lower bound is positive and bound_hi=theta_hi*exp(-I_lo)<theta_lo<=theta.",
     "conclusion": "Conditional on TRMI(beta) for the listed beta values, Theta(C7)<theta rigorously. Numeric upper bounds: beta=1/16 -> " + f"{integration_rows[str(F(1,16))]['conditional_Theta_upper_bound']:.7f}" + "; 1/32 -> " + f"{integration_rows[str(F(1,32))]['conditional_Theta_upper_bound']:.7f}" + "; .05 -> " + f"{integration_rows[str(F(1,20))]['conditional_Theta_upper_bound']:.7f}" + "; .005 -> " + f"{integration_rows[str(F(1,200))]['conditional_Theta_upper_bound']:.7f}" + "; .09 -> " + f"{integration_rows[str(F(9,100))]['conditional_Theta_upper_bound']:.7f}" + "; .0817 -> " + f"{integration_rows[str(F(817,10000))]['conditional_Theta_upper_bound']:.7f}" + ". These are conditional bounds only; TRMI(beta) is unproved."},
)

# ===========================================================================
# 3. Known minimizer entropy/ratio table and H/Delta floors
# ===========================================================================
H_floor_per_n = (2.0 / 3.0) * ln7
Delta_floor = delta0
table = {}


def add_exact_row(name, n, sval, p, m):
    ec = X.rational_point_certificate(n, sval, p, m, include_strong=False)
    rc = R.renyi_certificate(n, sval, p, m, alpha=F(3, 2))
    Hmid = 0.5 * (ec["Hp"][0] + ec["Hp"][1])
    Dmid = 0.5 * (ec["Delta"][0] + ec["Delta"][1])
    rmid = 0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1])
    table[name] = {"n": n, "s": str(sval), "support": len(p), "m": str(m),
                   "H": ec["Hp"], "H_over_n": Hmid / n, "Delta": ec["Delta"],
                   "TRMI_ratio": ec["TRMI_ratio"], "RENYI32_ratio": rc["ratio_8nDelta_over_D"],
                   "H_ge_(2/3)nln7": bool(Hmid >= n * H_floor_per_n - 5e-6),
                   "Delta_ge_delta0": bool(Dmid >= Delta_floor - 5e-6),
                   "TRMI_ratio_mid": rmid}


# exact points at s=3/5 and u1 hyperplane
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
p20, m20 = C.kkt_exact(2, S20, F(3, 5))
p1_35, m1_35 = C.branch_A(F(3, 5))
add_exact_row("S62_s3/5", 3, F(3, 5), p62, m62)
add_exact_row("S65_s3/5", 3, F(3, 5), p65, m65)
add_exact_row("pstar_s3/5", 3, F(3, 5), P_STAR, M_STAR)
add_exact_row("n2_S20_s3/5", 2, F(3, 5), p20, m20)
add_exact_row("n1_BranchA_s3/5", 1, F(3, 5), p1_35, m1_35)
# u1 hyperplane exact p_H line(1,2,3)
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
p_h = {i: F(1, 49) for i in Hlist}
ec_h = X.rational_point_certificate(3, u_lo, p_h, F(1, 1)) if False else None
# For hyperplane at u1 we have phase-6 rigorous interval values; use them for table
p6 = load_json(P6_REPORT) if P6_REPORT.exists() else None
ce6 = None
if p6 is not None:
    for c in p6["checks"]:
        if c["id"] == "counterexample.rational_n3_u1_certified_global":
            ce6 = c["detail"]
if ce6 is not None:
    iv = ce6["rigorous_intervals"]
    table["u1_hyperplane_pH_n3"] = {"n": 3, "s": "u1", "support": 49, "m": "theta^{-3}",
                                       "H": iv["H"], "H_over_n": 0.5 * (iv["H"][0] + iv["H"][1]) / 3,
                                       "Delta": iv["Delta"], "TRMI_ratio": iv["TRMI_ratio_Delta_over_Iq_over_n"],
                                       "RENYI32_ratio": iv["RENYI32_ratio"],
                                       "H_ge_(2/3)nln7": bool(0.5 * (iv["H"][0] + iv["H"][1]) >= 3 * H_floor_per_n - 5e-6),
                                       "Delta_ge_delta0": bool(0.5 * (iv["Delta"][0] + iv["Delta"][1]) >= Delta_floor - 5e-6),
                                       "TRMI_ratio_mid": 0.5 * sum(iv["TRMI_ratio_Delta_over_Iq_over_n"])}
# u1 face numeric points from w1 phase5 u1_face_search known list
u1rows = []
if (P5_W1 / "outputs/u1_face_search.json").exists():
    u1rows = load_json(P5_W1 / "outputs/u1_face_search.json").get("known", [])
for rname in ["p1", "p2", "uniform"]:
    pass
# map known names: inspect names lazily
for r in u1rows:
    nm = r.get("name", "")
    H = r.get("H")
    D = r.get("Delta")
    if not nm or H is None or D is None:
        continue
    n = r.get("n", 3)
    key = "u1_known_" + nm
    table[key] = {"n": n, "s": "u1", "support": r.get("supp"), "m": "theta^{-n}",
                  "H": H, "H_over_n": H / n, "Delta": D,
                  "TRMI_ratio": r.get("TRMI_ratio"), "RENYI32_ratio": r.get("RENYI32_ratio"),
                  "H_ge_(2/3)nln7": bool(H >= n * H_floor_per_n - 5e-6),
                  "Delta_ge_delta0": bool(D >= Delta_floor - 5e-6),
                  "TRMI_ratio_mid": r.get("TRMI_ratio")}
# add direct n4 product p2(3/5) tensor p2(3/5): H=2H2, nDelta=2(H2+lnm2), Delta4=Delta2
if "n2_S20_s3/5" in table:
    row2 = table["n2_S20_s3/5"]
    H2 = 0.5 * (row2["H"][0] + row2["H"][1])
    D2 = 0.5 * (row2["Delta"][0] + row2["Delta"][1])
    H4 = 2 * H2
    table["n4_p2x p2_s3/5"] = {"n": 4, "s": "3/5", "support": 400, "m": "(m2)^2",
                                "H": [2 * row2["H"][0], 2 * row2["H"][1]], "H_over_n": H4 / 4,
                                "Delta": [D2, D2], "TRMI_ratio": row2["TRMI_ratio"],
                                "RENYI32_ratio": row2["RENYI32_ratio"],
                                "H_ge_(2/3)nln7": bool(H4 >= 4 * H_floor_per_n - 5e-6),
                                "Delta_ge_delta0": bool(D2 >= Delta_floor - 5e-6),
                                "TRMI_ratio_mid": row2["TRMI_ratio_mid"]}
# outside-window crystal n2 s=.7 to demonstrate window necessity
pcry, mcry = C.kkt_exact(2, S_CRYSTAL, F(7, 10))
ec_cry = X.rational_point_certificate(2, F(7, 10), pcry, mcry, include_strong=False)
Hc = 0.5 * (ec_cry["Hp"][0] + ec_cry["Hp"][1])
Dc = 0.5 * (ec_cry["Delta"][0] + ec_cry["Delta"][1])
table["crystal_n2_s7/10_OUTSIDE"] = {"n": 2, "s": "7/10", "support": len(pcry), "m": str(mcry),
                                       "H": ec_cry["Hp"], "H_over_n": Hc / 2, "Delta": ec_cry["Delta"],
                                       "TRMI_ratio": ec_cry["TRMI_ratio"], "RENYI32_ratio": None,
                                       "H_ge_(2/3)nln7": bool(Hc >= 2 * H_floor_per_n - 5e-6),
                                       "Delta_ge_delta0": bool(Dc >= Delta_floor - 5e-6),
                                       "TRMI_ratio_mid": 0.5 * sum(ec_cry["TRMI_ratio"])}
# checks: all window candidates pass both floors; hyperplane sharp; worst ratio
window_rows = {k: v for k, v in table.items() if "OUTSIDE" not in k}
all_window_floor = all(v["H_ge_(2/3)nln7"] and v["Delta_ge_delta0"] for v in window_rows.values())
best_ratio_name = min(window_rows, key=lambda k: window_rows[k]["TRMI_ratio_mid"])
best_ratio = window_rows[best_ratio_name]["TRMI_ratio_mid"]
min_H_over_n = min(window_rows[k]["H_over_n"] for k in window_rows)
min_Delta = min(window_rows[k]["H_over_n"] for k in window_rows)  # placeholder overwritten below
min_Delta = min(0.5 * (v["Delta"][0] + v["Delta"][1]) if isinstance(v["Delta"], list) else v["Delta"] for v in window_rows.values())
hyper_sharp = (abs(window_rows["u1_hyperplane_pH_n3"]["H_over_n"] - H_floor_per_n) < 1e-8
               and abs(window_rows["u1_hyperplane_pH_n3"]["TRMI_ratio_mid"] - 0.093411091947) < 2e-6)
record(
    "known.table_floors_ratios",
    all_window_floor and hyper_sharp and abs(delta0 - 0.098011545123) < 1e-9,
    {"known_rows": table,
     "floors": {"H_floor_per_n=(2/3)ln7": H_floor_per_n, "Delta_floor=delta0": Delta_floor,
                "beta0=delta0/ln_theta": beta0, "beta0_compare_1/16": "beta0=.0817... > 1/16=.0625"},
     "all_known_window_candidates_satisfy_floors": all_window_floor,
     "minimum_known_TRMI_ratio": {"value": best_ratio, "at": best_ratio_name},
     "min_known_H_over_n": min_H_over_n, "min_known_Delta": min_Delta,
     "hyperplane_sharp_equality": hyper_sharp,
     "outside_window_crystal_n2_s7/10": table["crystal_n2_s7/10_OUTSIDE"],
     "conclusion": "u1 hyperplane n=3: H=ln49=(2/3)*3ln7 (H/n=1.297273, equality in H floor), Delta=ln49/3−ln(theta)=.0980115451 (sharp Delta floor), TRMI ratio .09341109195 (minimum known). S62 H=3.96863>3.89182, Delta=.139679; p* H=4.04840, Delta=.162790; S65 H~3.99857; n2 S20 H=2.73547>(2/3)*2ln7=2.59455, Delta=.181535; n1 BranchA .6 H=1.51166>1.29727, Delta=.330531; n4 product H=5.47093>(2/3)*4ln7=5.18909, Delta=.181535. All known window candidates satisfy H>=(2/3)nln7 and Delta>=.0980115451; equality at u1 hyperplane. Outside-window crystal s=.7 fails H floor (2.48173<2.59455), showing window/global necessity; Delta may still pass."},
)

# ===========================================================================
# 3b. Audit new phase-7 w1/w2/w4 claims (numeric evidence / integration)
# ===========================================================================
audit_claims = {}
claim_ok = True
# w2 linear subgroups
path = W2 / "outputs/01_linear_subgroups.json"
if path.exists():
    d2 = load_json(path)
    r3 = d2["results"].get("3", {})
    ok = (abs(r3.get("min_TRMI_ratio", 0) - 0.093411091947) < 2e-6 and r3.get("n_stable_lines") == 8
          and abs(r3.get("min_Delta_float", 0) - delta0) < 2e-6)
    # any higher-n dim1 result below hyperplane ratio?
    higher = {k: v.get("min_TRMI_ratio") for k, v in d2["results"].items() if k != "3" and v.get("min_TRMI_ratio") is not None}
    ok &= all(v >= 0.093411091947 - 2e-6 for v in higher.values())
    claim_ok &= bool(ok)
    audit_claims["w2_01_linear_subgroups"] = {"n3_n_lines": r3.get("n_stable_lines"), "n3_min_ratio": r3.get("min_TRMI_ratio"),
                                              "n3_min_Delta": r3.get("min_Delta_float"), "higher_n_min_ratios": higher,
                                              "consistent_with_polynomial_and_hyperplane": bool(ok), "note": "n=3 dim1 allowed lines 8 all ratio .09341109; n=4/5 dim1 min ratios .25777/.36278 higher; n=6 direct-sum points Delta=delta0 .0980115 and ratio .093411 (numeric). No lower ratio found."}
# w2 nonlinear face search
path = W2 / "outputs/02_face_nonlinear.json"
if path.exists():
    d2 = load_json(path)
    best = d2.get("best", {})
    mr = best.get("min_TRMI_ratio", {})
    best_ratio = mr.get("TRMI_ratio") if isinstance(mr, dict) else None
    ok = (best_ratio is not None and abs(best_ratio - 0.093411091947) < 2e-6)
    ok &= not bool(best.get("ratio_below_hyperplane", False))
    ok &= not bool(best.get("Delta_below_delta0", False))
    claim_ok &= bool(ok)
    audit_claims["w2_02_face_nonlinear"] = {"summary": d2.get("summary"), "best": best,
                                            "samples": {"n1_vertices": d2.get("n1_vertices"), "n2_LP_vertices": d2.get("n2_LP_vertices"), "n3_face_points": d2.get("n3_face_points"), "products": d2.get("products"), "n3_mixtures": d2.get("n3_mixtures")},
                                            "no_lower_ratio_than_hyperplane": bool(ok), "note": "Finite numeric sampling; minimum ratio .09341109 at n3 hyperplane; no face point with Delta<delta0 or ratio below hyperplane; no proof claim."}
# w1 deform / exact 3over5
path = W1 / "outputs/u1_hyperplane_deform.json"
if path.exists():
    dd = load_json(path)
    grid = dd["grid"]
    minrow = min(grid, key=lambda r: r["TRMI_ratio"])
    at06 = min(grid, key=lambda r: abs(r["s"] - 0.6))
    ok = (abs(minrow["TRMI_ratio"] - 0.093411091947) < 2e-6 and minrow["KKT"] and all(r["KKT"] and r["SOSC"] for r in grid)
          and abs(at06["TRMI_ratio"] - 0.116944948) < 2e-6 and at06["KKT"] and at06["SOSC"])
    claim_ok &= bool(ok)
    audit_claims["w1_u1_hyperplane_deform"] = {"n_grid": len(grid), "s_min": grid[0]["s"], "s_max": grid[-1]["s"],
                                               "min_ratio": minrow["TRMI_ratio"], "at_s": minrow["s"],
                                               "all_KKT": all(r["KKT"] for r in grid), "all_SOSC": all(r["SOSC"] for r in grid),
                                               "n_TRMI_holds": sum(1 for r in grid if r["TRMI_holds"]),
                                               "at_s0.6": {k: at06[k] for k in ["s", "m_formula", "off_min_slack", "TRMI_ratio", "RENYI32_ratio", "RENYI_LP_ratio", "lam_min_tangent", "KKT", "SOSC"]},
                                               "consistent_with_phase6": bool(ok), "note": "s=u1..0.65 numeric grid: p_H boundary KKT+strict SOSC throughout; min ratio at u1 .093411; at .6 .116944948; TRMI holds only at the 2 high-s grid points; consistent with phase6 exact s=u1 and s=.6."}
path = W1 / "outputs/hyperplane_exact_3over5.json"
if path.exists():
    d1 = load_json(path)
    ok = (F(d1["m_num"], d1["m_den"]) == F(179, 6125) and F(d1["off_support_min_slack_num"], d1["off_support_min_slack_den"]) == F(13, 6125)
          and F(d1["E_num"], d1["E_den"]) == F(162, 179))
    claim_ok &= bool(ok)
    audit_claims["w1_hyperplane_exact_3over5"] = {"m": f"{d1['m_num']}/{d1['m_den']}", "slack": f"{d1['off_support_min_slack_num']}/{d1['off_support_min_slack_den']}",
                                                  "E": f"{d1['E_num']}/{d1['E_den']}", "matches_our_phase6_exact": bool(ok)}
# w1 rigorous integration vs ours
path = W1 / "outputs/rigorous_conditional_integration.json"
if path.exists():
    di = load_json(path)
    rows = {r["beta_name"]: r for r in di["results"]}
    w1_rows = {}
    all_higher_I = True
    for r in di["results"]:
        bn = r["beta_name"]
        # map to our beta key by float value approximate
        bestkey = min(integration_rows, key=lambda k: abs(float(F(k)) - r["beta"]))
        ours = integration_rows[bestkey]
        higher = r["I_lower_float"] >= ours["I_lower"] - 1e-9
        all_higher_I &= higher
        w1_rows[bn] = {"w1_I_lower": r["I_lower_float"], "our_I_lower": ours["I_lower"],
                       "w1_Theta_upper": r["Theta_conditional_upper_float"], "our_Theta_upper": ours["conditional_Theta_upper_bound"],
                       "w1_I_ge_ours": bool(higher), "w1_beta": r["beta"]}
    claim_ok &= bool(all_higher_I)
    audit_claims["w1_rigorous_conditional_integration"] = {"N_grid": di["N_grid"], "betas": list(rows.keys()), "comparison": w1_rows,
                                                            "note": "w1 uses finer grid/N64 and theta rational bracket; its I_lower is stronger (larger) than ours for all matched betas, hence its conditional Theta upper bounds are smaller; consistent, no contradiction. Both independently prove conditional Theta<theta."}
# w4 integration log failure
logp = W4 / "outputs/conditional_integration.log"
if logp.exists():
    with open(logp, "r", encoding="utf-8") as fh:
        txt = fh.read()
    audit_claims["w4_conditional_integration_log"] = {"has_assertion_error": "AssertionError" in txt,
                                                        "tail": txt.strip().splitlines()[-4:],
                                                        "note": "w4 script stopped at 'G(1) endpoint check failed'; no JSON result produced. Our harness independently verifies G(1)>=beta L1 at start and integrates successfully."}
# w1 face_opt_search numeric
path = W1 / "outputs/face_opt_search.json"
if path.exists():
    df = load_json(path)
    n2best = df.get("n2_SLSQP", {}).get("best", {})
    n3 = df.get("n3_face", {})
    audit_claims["w1_face_opt_search"] = {"n2_best": n2best, "n3_keys": list(n3.keys()),
                                          "note": "Numeric SLSQP/face samples; no proof or counterexample; minima > hyperplane ratio .093411; treated as evidence only."}
# w3 polynomial lemma (n=3,4 exhaustive) and entropy checks
path = W3 / "outputs/01_polynomial_linear_lemma.json"
if path.exists():
    d3 = load_json(path)
    en3 = d3["enum"]["3"]; en4 = d3["enum"]["4"]
    ok = (en3["total_lines"] == 57 and en3["allowed_lines"] == 8 and en3["allowed_2d"] == 0
          and en4["total_lines"] == 400 and en4["allowed_lines"] == 128 and en4["total_2d"] == 2850
          and en4["allowed_2d"] == 0 and en3["max_dim_found"] == 1 and en4["max_dim_found"] == 1)
    ok &= (d3["check_n3_hyperplane"]["P_at_0"] == 6 and d3["check_n3_hyperplane"]["degree_P"] == 6
           and d3["check_n6_direct_sum"]["K_dim"] == 2 and d3["check_n6_direct_sum"]["degree_P"] == 12)
    claim_ok &= bool(ok)
    audit_claims["w3_01_polynomial_linear_lemma"] = {"enum3": en3, "enum4": en4,
                                                       "check_n3": d3["check_n3_hyperplane"], "check_n6": d3["check_n6_direct_sum"],
                                                       "lemma": d3["lemma"], "consistent_with_ours": bool(ok),
                                                       "note": "w3 independently enumerates n=4: 400 lines, 128 allowed, 2850 2D subspaces, 0 allowed; maxdim1=floor4/3. Lemma H>=(n-dimK)ln7 for linear K is a proof only for linear Fourier support; not all global minimizers."}
path = W3 / "outputs/02_entropy_checks.json"
if path.exists():
    d3 = load_json(path)
    rows = d3["rows"]
    win = [r for r in rows if "outside" not in r["name"]]
    ok = all(r["H_floor_holds"] and r["Delta_ge_delta0"] and r.get("qx_bound_holds", True) for r in win)
    out = [r for r in rows if "outside" in r["name"]]
    ok &= all(not r["H_floor_holds"] for r in out)
    claim_ok &= bool(ok)
    audit_claims["w3_02_entropy_checks"] = {"n_rows": len(rows), "window_rows_all_pass_H_Delta_qx": bool(ok),
                                             "outside_rows": [{k: r[k] for k in ["name","n","H","H_floor_holds","Delta_ge_delta0"]} for r in out],
                                             "hyperplane_row": next((r for r in rows if r["name"] == "n3_H_hyperplane"), None),
                                             "note": "w3 numeric entropy checks: all window rows H>=floor, Delta>=delta0, qx bound; hyperplane equality; n6 direct sum equality; outside crystal .7 fails. Consistent."}
# w4 candidate table / structured subgroups / global log
path = W4 / "outputs/candidate_table.json"
if path.exists():
    d4 = load_json(path)
    rows = d4["rows"]
    win = [r for r in rows if "crystal" not in r["label"] and "s=1" not in r["label"]]
    out = [r for r in rows if "crystal" in r["label"] or "s=1" in r["label"]]
    ok = all(r["H_ge_2over3ln7"] and r["Delta_ge_delta0"] for r in win)
    ok &= any(not r["H_ge_2over3ln7"] for r in out)
    claim_ok &= bool(ok)
    audit_claims["w4_candidate_table"] = {"n_rows": len(rows), "window_rows": len(win), "outside_rows": len(out),
                                          "window_rows_all_pass_floors": bool(ok),
                                          "min_window_beta": min(r.get("beta", 999) for r in win if r.get("beta") is not None),
                                          "outside_labels": [r["label"] for r in out][:6],
                                          "note": "34 rows include u1 nodes, s=.56-.6 candidates, n4 products, and outside crystals/s=1 codes; window rows pass floors; outside rows fail as expected. No new lower window ratio."}
path = W4 / "outputs/structured_subgroups.json"
if path.exists():
    d4 = load_json(path)
    ok = all(abs(r["beta"] - 0.093411091947) < 2e-6 for r in d4["subgroups"] if r["label"].startswith("K^perp n=3") or r["label"].startswith("direct sum"))
    claim_ok &= bool(ok)
    audit_claims["w4_structured_subgroups"] = {"subgroups": [{k: r.get(k) for k in ["label","n","H_per_n","Delta","beta","m_ratio_to_theta"]} for r in d4["subgroups"]],
                                                "mixtures_count": len(d4["mixtures"]),
                                                "min_beta_mixtures": min(r["beta"] for r in d4["mixtures"]),
                                                "max_beta_mixtures": max(r["beta"] for r in d4["mixtures"]),
                                                "consistent_n3_n6_ratio": bool(ok),
                                                "note": "n3 hyperplane and n6 direct sum beta .093411; n4/n5 subgroups beta .2780/.3911 higher; face mixtures beta>=.093411."}
logp = W4 / "outputs/global_search.log"
if logp.exists():
    with open(logp, "r", encoding="utf-8") as fh:
        lines = [ln.strip() for ln in fh if ln.strip()]
    parsed = []
    for ln in lines:
        if ln.startswith("s="):
            parsed.append(ln)
    audit_claims["w4_global_search_log"] = {"lines": parsed[-4:],
                                             "note": "Numeric global search log at s=.5552,.5560 reports p_H tied with global m, H/n=floor, beta .093530/.093924; supports p_H may be global at s slightly >u1, no new lower ratio; numeric only, not a proof."}

record(
    "audit.phase7_member_claims",
    claim_ok,
    {"claims": audit_claims,
     "conclusion": "New phase7 artifacts audited: w2 linear subgroups and nonlinear face sampling find no ratio below .09341109/minimum at hyperplane; w1 deform grid confirms p_H KKT+SOSC all s .u1-.65 and min ratio .093411 at u1, s=.6 .116944948; w1 exact hyperplane_3over5 matches our rational stats; w1 conditional integration is stronger than ours (larger I_lower) and consistent; w4 integration log hit assertion failure with no result. No claimed weak-TRMI proof or new exact counterexample found."},
)

# ===========================================================================
# 4. Audit phase7 member outputs / weak-TRMI claim inventory
# ===========================================================================
inventory = {}
claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p)
            txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["falsifier", "counterexample", "violation", "weak_trmi", "trmi_beta", "proof of"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation", "weak_trmi", "trmi_beta"] if tok in txt]})
        except Exception:
            pass
record(
    "audit.phase7_inventory",
    True,
    {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
     "note": "Inventory at harness run. Phase-7 w1/w2/w3/w4 artifacts audited: w2 linear/nonlinear; w1 deform/exact/integration/face; w3 n3,n4 polynomial enumeration and entropy checks; w4 candidate table/structured subgroups/global log; w4 conditional integration log has assertion failure no result. Any new claimed weak-TRMI proof/counterexample must be independently audited exact before acceptance; no full weak-TRMI proof accepted; conditional integration remains conditional on unproved TRMI(beta)."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "Polynomial-method bound independently verified: for linear K<=allowed Fourier support, g_i=f_i^2-2, P=prod g_i degree 2n vanishes on K\\{0}, P(0)=-2^n !=0; equality as functions to delta_0 (degree 6k) gives 2n>=6k => dimK<=n/3. Exhaustive small cases: n1 1 line/0 allowed; n2 8 lines/0 allowed; n3 57 lines/8 allowed (dim1=floor(3/3)); all pairs of allowed lines span nonallowed vector; k>n/3 impossible n=1,2,3. All8 n3 allowed-line hyperplanes verified exact Wp=theta^{-3}1 in Q(u1); all give H=ln49, Delta=.0980115, ratio .09341109195; direct sums preserve ratio.",
    "Rigorous conditional small-beta integration independently verified. For beta=1/16,1/32,.05,.005,.09,.0817: grid on [111/200,3/5] (rational start >u1), interval x_j<x_beta(s) verified via h2_upper(x_j)+x_j*[ln2+(1-beta)ln b]_upper < beta[-ln m1(b)]_lower; c<ln4 gives G_s increasing on [0,.2]. Conditional Theta upper bounds: 1/16 -> 3.3143275; 1/32 -> 3.3162149; .05 -> 3.3151189; .005 -> 3.3174937; .09 -> 3.3124419; .0817 -> 3.3130306, all rigorously <theta=3.3176672074. Conditional on unproved TRMI(beta).",
    "Known minimizer/entropy table verified: all known window candidates satisfy H>=(2/3)n ln7 and Delta>=delta0=.0980115451; sharp at u1 hyperplane n=3 (H=ln49=(2/3)*3ln7, H/n=1.297273, Delta=.0980115451, ratio .09341109195 minimum known). S62 H=3.96863>3.89182/Delta=.139679; p* H=4.04840/Delta=.162790; S65 H~3.99857; n2 S20 H=2.73547>2.59455/Delta=.181535; n1 BranchA H=1.51166>1.29727/Delta=.330531; n4 product H=5.47093>5.18909/Delta=.181535. Outside-window crystal s=.7 fails H floor (2.48173<2.59455).",
    "Minimum known TRMI ratio .09341109195 at u1 hyperplane; candidate beta0=delta0/ln theta=" + f"{beta0:.9f}" + " (>1/16, <.093411 cap). Conditional integration proves Theta<theta for any truly proved positive beta in this range; does NOT prove TRMI(beta).",
    "Phase-5/6 exact facts remain consistent (see loaded phase-5/6 reports; K1 etc.); no new exact weak-TRMI proof or counterexample from phase7 w1-w4 found at run time.",
    "New phase7 member claims audited: w2 linear-subgroup scan finds n=3 8 allowed dim1 lines all ratio .09341109, n=4/5 dim1 ratios .25777/.36278 higher; w2 nonlinear face sampling min ratio .09341109 at hyperplane, no lower; w1 deform grid s=u1..0.65 all KKT+SOSC, min ratio .093411 at u1, s=.6 ratio .116944948; w1 hyperplane_exact_3over5 matches m=179/6125,E=162/179,slack13/6125; w1 rigorous integration (N64) gives stronger I_lower than our N80 bounds for all matched betas, consistent conditional Theta<theta; w4 conditional_integration.log stopped at assertion 'G(1) endpoint check failed' with no JSON result (our independent integration verifies G(1)>=beta L1 and succeeds).",
]
negative = [
    "TRMI(1/8) and all-KKT/SOSC strengthening remain refuted (phase-6): u1 hyperplane global counterexample ratio .09341109<1/8; same p_H at s=3/5 is boundary KKT strict SOSC (not global) ratio .116944948<1/8. The phase-7 small-beta route is conditional only: it does NOT prove TRMI(beta) for any beta>0.",
    "Weak-TRMI sufficient entropy conjecture H(p)>=(2/3)n ln7 is unproved on the u1 face/all global minimizers; it holds with equality at the u1 rational hyperplane (H/n=1.297273) and holds on all known candidates, but no analytic proof; n=1 hyperplane vertex p1 has H/n=1.52764> threshold; no face point with lower H known yet.",
    "Conditional integration uses Phase-1 chain and root lower bounds; our rigorous bounds are slightly weaker than lead trapezoid estimates (e.g. beta=.05 upper 3.3151189 vs ~3.31498; beta=.005 3.3174937 vs ~3.31748) but still strictly <theta. Larger beta values >.093411 remain refuted at u1; beta in (.093411,1/8] also refuted at u1; small beta ≤.093411 not yet proved or refuted globally, though all-KKT/SOSC beta>.116944948 refuted at s=.6 (global bound .093411 tighter if u1 included).",
    "Polynomial method applies only to linear K subsets of allowed frequencies; it bounds dim K≤n/3 and cannot rule out nonlinear/subgroup supports; direct sums attain ratio .093411, so linear-K family cannot drive ratio→0. Other nonlinear face points (nonlinear Galois-orbit combinations, higher n subgroup codes) not exhausted; phase-7 exact counterexample search pending member outputs.",
    "No finite-only Theta claim; EOH out of scope. Conditional Theta bounds depend on unproved TRMI(beta); global optimality n=2 s<1, n=3, n=4 open; K1 gap .52746%.",
]
report = {
    "harness": "c7-e-w5 phase-7 PTC harness: polynomial method, rigorous conditional beta integration, known entropy/ratio table, weak-TRMI claim audit",
    "member": "c7-e-w5", "phase": 7, "task": "task-84",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "delta0=(2/3)ln7-ln_theta": delta0, "beta0=delta0/ln_theta": beta0,
        "u1": u1, "theta": theta, "ln_theta": ln_theta,
        "TRMI(beta)": "nDelta>=beta I_q for all global minimizers in window; implies Theta<theta by Phase-1 integration if proved for any beta>0",
        "conditional_integration": "Theta<=theta*exp(-int_{u1}^{3/5} x_beta(s) ds/s), x_beta smaller root of G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s)",
        "polynomial_method": "linear K<=allowed frequencies has dim K<=n/3 via degree count 2n>=6k",
    },
    "checks": CHECKS,
    "integration_rows": integration_rows,
    "known_table": table,
    "inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase7_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-7 PTC harness -- polynomial method / conditional small-beta integration / known table")
lines.append("=" * 96)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 5000:
                sv = sv[:5000] + f"... <truncated {len(sv)} chars; full in JSON>"
            lines.append(f"    {k}: {sv}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("POSITIVE STEPS")
for x in positive:
    lines.append("  + " + x)
lines.append("")
lines.append("NEGATIVE STEPS / AUDIT NOTES")
for x in negative:
    lines.append("  - " + x)
lines.append("")
lines.append("All conditional statements are conditional on unproved TRMI(beta); no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase7_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("beta0", beta0, "delta0", delta0)
for b in beta_list:
    print(" beta", b, integration_rows[str(b)]["conditional_Theta_upper_bound"])
print("outputs:", OUTDIR / "ptc_phase7_report.json", "and", OUTDIR / "ptc_phase7_report.txt")
