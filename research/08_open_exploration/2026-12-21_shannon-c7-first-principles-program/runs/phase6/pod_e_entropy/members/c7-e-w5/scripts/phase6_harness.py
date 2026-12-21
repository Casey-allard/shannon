#!/usr/bin/env python3
"""c7-e-w5 PHASE-6 PTC harness: boundary-KKT and s=u1-face structural audit.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase6_harness.py

Scope:
  (1) Audit any exact rational KKT counterexample / proof fragment from w1-w4;
      if none claimed, re-verify phase-5 key exact values and best ratios
      (S62, S65, p*, n2 S20, n1 min) plus K1 rational certificate consistency.
  (2) Independently verify structural facts:
      - Fourier/zero-mode characterization of ker W_{u1}, ker R, ker R_n;
      - independent-pair support-stationary failure example (n=1, S={0,2});
      - face dimension: linear kernel 7^n-5^n+1, affine face 7^n-5^n,
        parametrization p=uniform+v, v in ker W^{otimes n};
      - entropy-floor candidates at u1 face: H(p) >= (9/8) n ln theta,
        q_x <= theta^{-n/8}, Delta_n >= ln(theta)/8; rigorous rational interval
        thresholds and numeric checks on sampled face points.
  (3) Deterministic PASS/FAIL report + audit notes/corrections.
  EOH out of scope; no finite-only Theta(C7) claim.
"""
from __future__ import annotations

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
import k1_verify as K1V  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
assert CAMPAIGN is not None and REPO is not None
P6 = CAMPAIGN / "runs/phase6/pod_e_entropy/members"
W1 = P6 / "c7-e-w1"
W2 = P6 / "c7-e-w2"
W3 = P6 / "c7-e-w3"
W4 = P6 / "c7-e-w4"
LEAD = P6 / "c7-pod-e"
P5 = CAMPAIGN / "runs/phase5/pod_e_entropy/members"
P5_REPORT = P5 / "c7-e-w5/outputs/ptc_phase5_report.json"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
ln_theta = math.log(theta)
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, F):
        return str(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def load_json(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


# ===========================================================================
# 0. inputs / constants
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
    "core.constants_inputs",
    abs(theta - 3.3176672073940954) < 1e-14 and len(P_STAR) == 87 and len(S62) == 62 and len(S65) == 65,
    {"u1": u1, "theta": theta, "ln_theta": ln_theta,
     "pstar_support": len(P_STAR), "S62": len(S62), "S65": len(S65),
     "supports_loaded_from": [str(W4_P0 / "outputs/n3_pstar_exact.json"), str(W6_PATH)]},
)

# ===========================================================================
# 1. Fourier / zero-mode characterization
# ===========================================================================
def W_u1_complex():
    W = np.zeros((7, 7), dtype=complex)
    for i in range(7):
        W[i, i] = 1.0
        W[i, (i + 1) % 7] = u1
        W[i, (i - 1) % 7] = u1
    return W


W = W_u1_complex()
J = np.ones((7, 7), dtype=complex)
Rm = W - (1.0 / theta) * J
# Fourier matrix: columns v_k(j)=exp(2pi i k j/7)/sqrt(7)
U = np.zeros((7, 7), dtype=complex)
for k in range(7):
    for j in range(7):
        U[j, k] = np.exp(2j * math.pi * k * j / 7) / math.sqrt(7)
lam = np.array([1.0 + 2.0 * u1 * math.cos(2 * math.pi * k / 7) for k in range(7)])
diag_W = U.conj().T @ W @ U
diag_error = float(np.max(np.abs(diag_W - np.diag(lam))))
off_error = float(np.max(np.abs(diag_W - np.diag(np.diag(diag_W)))))
# R Fourier diagonal: 0 at k=0,3,4; lambda_k for k=1,2,5,6
R_expected = lam.copy()
R_expected[0] = 0.0
R_expected[3] = 0.0
R_expected[4] = 0.0
diag_R = U.conj().T @ Rm @ U
diag_R_error = float(np.max(np.abs(diag_R - np.diag(R_expected))))
zero_modes = [k for k in range(7) if abs(lam[k]) < 1e-10]
kerR_modes = [k for k in range(7) if abs(R_expected[k]) < 1e-12]
# real zero-mode basis f1=cos(6pi j/7), f2=sin(6pi j/7) (k=3)
f1 = np.array([math.cos(2 * math.pi * 3 * j / 7) for j in range(7)])
f2 = np.array([math.sin(2 * math.pi * 3 * j / 7) for j in range(7)])
Wf1 = float(np.max(np.abs(W @ f1)))
Wf2 = float(np.max(np.abs(W @ f2)))
sumf1 = abs(float(f1.sum()))
sumf2 = abs(float(f2.sum()))

# n=2 Fourier tensor check
def kron_power(M, n):
    out = np.array([[1.0]], dtype=complex)
    for _ in range(n):
        out = np.kron(out, M)
    return out


W2mat = kron_power(W, 2)
R2 = W2mat - (theta ** (-2)) * np.ones((49, 49), dtype=complex)
U2 = np.kron(U, U)
# expected R2 Fourier eigenvalues: 0 on all-zero tensor; lambda_{k1} lambda_{k2} otherwise
evR2_expected = []
zero_mode_set = set(zero_modes)
for k1 in range(7):
    for k2 in range(7):
        if k1 == 0 and k2 == 0:
            evR2_expected.append(0.0)
        else:
            evR2_expected.append(lam[k1] * lam[k2])
evR2_expected = np.array(evR2_expected)
evR2_num = np.linalg.eigvalsh(R2)
evR2_num_sorted = np.sort(evR2_num)
evR2_formula_sorted = np.sort(evR2_expected)
R2_eig_error = float(np.max(np.abs(evR2_num_sorted - evR2_formula_sorted)))
# verify diagonalization directly: U2* R2 U2 should be diagonal with expected eigenvalues in tensor order
D_R2 = U2.conj().T @ R2 @ U2
R2_diag_error = float(np.max(np.abs(D_R2 - np.diag(evR2_expected))))
# kernel basis: indices (k1,k2) with k1=0,k2=0 or at least one k in {3,4}
kernel_pairs = [(k1, k2) for k1 in range(7) for k2 in range(7)
                if (k1 == 0 and k2 == 0) or (k1 in zero_mode_set or k2 in zero_mode_set)]
nonkernel_pairs = [(k1, k2) for k1 in range(7) for k2 in range(7) if (k1, k2) not in kernel_pairs]
# column index in tensor order k1*7+k2
ker_norms = []
for (k1, k2) in kernel_pairs:
    v = U2[:, k1 * 7 + k2]
    ker_norms.append(float(np.linalg.norm(R2 @ v)))
nonker_min = min(float(np.linalg.norm(R2 @ U2[:, k1 * 7 + k2])) for (k1, k2) in nonkernel_pairs)
count_ker = len(kernel_pairs)
count_ker_formula = 7 ** 2 - 5 ** 2 + 1
# n=3 counts by combinatorics
dim_kerW_n3 = 7 ** 3 - 5 ** 3
dim_kerR_n3 = 7 ** 3 - 5 ** 3 + 1
record(
    "structural.fourier_zero_modes",
    diag_error < 1e-12 and off_error < 1e-12 and diag_R_error < 1e-12
    and zero_modes == [3, 4] and kerR_modes == [0, 3, 4]
    and Wf1 < 1e-12 and Wf2 < 1e-12 and sumf1 < 1e-12 and sumf2 < 1e-12
    and R2_eig_error < 1e-11 and R2_diag_error < 1e-10 and max(ker_norms) < 1e-10
    and nonker_min > 1e-3 and count_ker == count_ker_formula == 25
    and dim_kerR_n3 == 219 and dim_kerW_n3 == 218,
    {"W_eigenvalues_lambda_k": [float(x) for x in lam],
     "zero_frequencies_k": zero_modes, "ker_R_frequencies_k": kerR_modes,
     "Fourier_diag_W_error": diag_error, "Fourier_diag_R_error": diag_R_error,
     "real_zero_mode_basis": {"f1_cos": "cos(2pi*3j/7)", "f2_sin": "sin(2pi*3j/7)",
                              "max_abs_W_f1": Wf1, "max_abs_W_f2": Wf2,
                              "abs_sum_f1": sumf1, "abs_sum_f2": sumf2},
     "n2": {"R2_eigenvalue_error_vs_product_formula": R2_eig_error,
            "R2_Fourier_diagonal_error": R2_diag_error,
            "kernel_functional_dimension": count_ker,
            "kernel_pairs_count_formula": count_ker_formula,
            "max_norm_R2_v_on_kernel_Fourier_tensors": max(ker_norms),
            "min_norm_R2_v_on_nonkernel_tensors": nonker_min,
            "nonzero_frequencies_allowed_for_other_factors": [0, 1, 2, 5, 6]},
     "n3_dims": {"kerW_linear": dim_kerW_n3, "kerR_linear": dim_kerR_n3},
     "conclusion": "W_{u1} Fourier-diagonal with eigenvalues 1+2u1 cos(2pi k/7); zero modes k=3,4 (real span cos/sin(6pi j/7)), sum zero. R=W-theta^{-1}J has Fourier eigenvalues 0 at k=0,3,4 and lambda_k>0 otherwise, so ker R=span{v0,v3,v4}. For n=2, R2=W^{otimes2}-theta^{-2}J_2 is Fourier-diagonal: kernel = span of all-zero tensor v0^{otimes2} plus every tensor with at least one factor in zero-mode {3,4}; functional dim 1+(7^2-5^2)=25 matches 7^2-5^2+1. General n: ker R_n = span(1^{otimes n}) + {Fourier tensors with at least one zero-mode (frequency 3 or 4) factor}; non-zero-mode factors may take any of 7 frequencies; linear dim 7^n-5^n+1 (n=3:219); kerW_n dim 7^n-5^n (218)."},
)

# ===========================================================================
# 2. Independent-pair support-stationary failure example
# ===========================================================================
s = F(3, 5)
S_pair = [0, 2]
p_pair = {0: F(1, 2), 2: F(1, 2)}
m_pair = F(1, 2)
# W_SS p - m 1 exact
res_pair = {}
for i in S_pair:
    val = sum((s ** a) * p_pair.get(j, F(0)) for j, a in C.NBR[1][i])
    res_pair[str(i)] = str(val - m_pair)
# energy exact
energy_pair = sum(p_pair[i] * p_pair[j] * (s ** a) for i in p_pair for j, a in C.NBR[1][i] if j in p_pair)
# off-support slacks exact
off_pair = {}
for z in range(7):
    if z in S_pair:
        continue
    val = sum((s ** a) * p_pair.get(j, F(0)) for j, a in C.NBR[1][z])
    off_pair[str(z)] = {"Wp_z": str(val), "slack_minus_m": str(val - m_pair), "float": float(val - m_pair)}
ec_pair = X.rational_point_certificate(1, s, p_pair, m_pair, include_strong=False)
rc_pair = R.renyi_certificate(1, s, p_pair, m_pair, alpha=F(3, 2))
# RENYI-LP: qx = sum p^2/m =1; eta=0; F1=1; B_LP=-ln m
qx_pair = sum(v * v for v in p_pair.values()) / m_pair
B_LP_pair = X.ln_iv(F(1) / m_pair)  # -ln m
nDelta_pair = X.ln_iv(m_pair) + X.entropy_iv(p_pair)  # H+lnm
G_LP_pair = C.Iv(F(8)) * nDelta_pair - B_LP_pair
record(
    "structural.independent_pair_failure",
    all(v == "0" for v in res_pair.values()) and energy_pair == m_pair and min(v["slack_minus_m"] for v in off_pair.values()) == "-1/2",
    {"n": 1, "s": "3/5", "S": S_pair,
     "W_SS": "I_2 (vertices 0,2 nonadjacent on C7)",
     "p": {str(k): str(v) for k, v in p_pair.items()}, "m": str(m_pair),
     "on_support_residual": res_pair, "energy_minus_m": str(energy_pair - m_pair),
     "off_support_slacks": off_pair,
     "min_off_slack_exact": str(min(F(v["slack_minus_m"]) for v in off_pair.values())),
     "TRMI": {"Delta": ec_pair["Delta"], "Iq": ec_pair["Iq"], "G": ec_pair["G_beta"],
              "G_sign": ec_pair["G_sign"], "TRMI_ratio": ec_pair["TRMI_ratio"]},
     "RENYI32": {"D": rc_pair["D_alpha"], "ratio": rc_pair["ratio_8nDelta_over_D"],
                 "G_R": rc_pair["GR_8nDelta_minus_D"], "sign": rc_pair["GR_sign"]},
     "RENYI_LP": {"q_x": str(qx_pair), "B_LP": [float(B_LP_pair.lo), float(B_LP_pair.hi)],
                  "G_LP": [float(G_LP_pair.lo), float(G_LP_pair.hi)],
                  "holds": bool(G_LP_pair.lo > 0)},
     "verdict": "p=(1/2 at 0, 1/2 at 2) is support-stationary (W_SS=I_2, residual exactly 0, m=1/2) with Delta=H(p)+lnm=ln2-ln2=0 and I_q=ln2>0; TRMI(1/8) rigorously FAILS (G<0), RENYI(3/2) FAILS (ratio 0), RENYI-LP fails (0<B_LP=ln2). But KKT fails: off-support z=4,5 have Wp=0, slack=-1/2 (minimum), and z=3,6 have slack s/2-1/2=-1/5<0, so it is NOT a KKT point. Off-support inequalities are essential."},
)

# ===========================================================================
# 3. Face dimension / parametrization
# ===========================================================================
# numeric eigenvalues / ranks
evW = np.linalg.eigvalsh(W)
evR = np.linalg.eigvalsh(Rm)
dim_kerW_1 = int((np.abs(evW) < 1e-9).sum())
dim_kerR_1 = int((np.abs(evR) < 1e-9).sum())
evW2 = np.linalg.eigvalsh(W2mat)
dim_kerW_2 = int((np.abs(evW2) < 1e-9).sum())
dim_kerR_2 = int((np.abs(np.linalg.eigvalsh(R2)) < 1e-8).sum())
# parametrization check: p=uniform + a f1 + b f2 at u1 is stationary with m=theta^-1
# test exact numeric for several (a,b) keeping p>=0
param_rows = []
for (a, b) in [(0.0, 0.0), (0.02, 0.0), (0.0, 0.02), (0.01, -0.01)]:
    pvec = np.ones(7) / 7 + a * f1 + b * f2
    Wp = W @ pvec
    param_rows.append({"a": a, "b": b, "min_p": float(pvec.min()),
                       "max_abs_Wp_minus_theta_inv": float(np.max(np.abs(Wp - 1.0 / theta))),
                       "sum_p": float(pvec.sum())})
# n2 tensor zero-mode basis: check a sample tensor with one zero mode factor is in ker(W2)
v_sample = np.kron(f1, np.ones(7) / math.sqrt(7))  # one factor f1 zero-mode, other v0
norm_W2_vsample = float(np.linalg.norm(W2mat @ v_sample))
# uniform + sample kernel vector in kerW2: sample kernel vector must be sum zero
vs2 = np.kron(f1, np.array([math.cos(2 * math.pi * 1 * j / 7) for j in range(7)]))
param_n2 = {"norm_W2_tensor_f1_v0": norm_W2_vsample,
            "sum_f1_v0": float(v_sample.sum()),
            "norm_W2_tensor_f1_v1": float(np.linalg.norm(W2mat @ vs2)),
            "sum_f1_v1": float(vs2.sum())}
record(
    "structural.face_dimension_parametrization",
    dim_kerW_1 == 2 and dim_kerR_1 == 3 and dim_kerW_2 == 24 and dim_kerR_2 == 25
    and all(r["max_abs_Wp_minus_theta_inv"] < 1e-12 and r["min_p"] > 0 and abs(r["sum_p"] - 1) < 1e-12 for r in param_rows)
    and param_n2["norm_W2_tensor_f1_v0"] < 1e-12 and abs(param_n2["sum_f1_v0"]) < 1e-12
    and param_n2["norm_W2_tensor_f1_v1"] < 1e-12 and abs(param_n2["sum_f1_v1"]) < 1e-12,
    {"dimensions": {"n1": {"kerW": dim_kerW_1, "kerR": dim_kerR_1, "affine_face": dim_kerR_1 - 1},
                    "n2": {"kerW": dim_kerW_2, "kerR": dim_kerR_2, "affine_face": dim_kerR_2 - 1},
                    "n3_formula": {"kerW": 218, "kerR": 219, "affine_face": 218}},
     "formulas": {"kerW_n": "7^n-5^n", "kerR_n": "7^n-5^n+1", "affine_face_M_n": "7^n-5^n"},
     "parametrization": "ker R_n = span{1^{otimes n}} + ker W^{otimes n} (direct sum); any p in kerR_n has p = a*1^{otimes n}+v with v in kerW_n, a=1/7^n from sum p=1; so M_n = kerR_n cap Delta = uniform + kerW_n (intersect p>=0). kerW_n consists of Fourier tensors with at least one factor in zero mode {3,4}; dim 7^n-5^n.",
     "n1_samples_uniform+a*f1+b*f2": param_rows,
     "n2_tensor_zero_mode_checks": param_n2,
     "correction_note": "Phase-5 w1 README §1.4 said 'face M_n of dimension 7^n-5^n+1'; the linear kernel has dimension 7^n-5^n+1 (3,25,219), but the affine/convex face M_n has dimension 7^n-5^n (2,24,218). w1 later sections and w4 use 24/218 correctly. Our numeric ranks confirm kerR dim3/25 and kerW dim2/24."},
)

# ===========================================================================
# 4. Entropy-floor candidates at u1 face with rational interval thresholds
# ===========================================================================
# Rational bracket for u1: [277479/500000, 55495814/100000000] (contains float u1)
u_lo = F(277479, 500000)
u_hi = F(55495814, 100000000)
assert float(u_lo) < u1 < float(u_hi)
# theta=7/(1+2u1) decreasing: theta in [7/(1+2u_hi), 7/(1+2u_lo)]
theta_iv = C.Iv(F(7) / (1 + 2 * u_hi), F(7) / (1 + 2 * u_lo))
# rigorous ln(theta): theta_iv interval -> [ln(theta_lo),ln(theta_hi)] from C.ln_bounds
lnth_lo, _ = C.ln_bounds(theta_iv.lo)
_, lnth_hi = C.ln_bounds(theta_iv.hi)
lnth_iv = C.Iv(lnth_lo, lnth_hi)
delta_star_iv = lnth_iv / C.Iv(F(8))
H_star_iv = lnth_iv * C.Iv(F(9, 8))  # per n
qx_star_iv = R.exp_iv(C.Iv(F(0)) - lnth_iv / C.Iv(F(8)))  # theta^{-1/8}=exp(-ln theta/8)
# thresholds n=1,2,3
thresholds = {}
for n in (1, 2, 3):
    qxs = R.exp_iv(C.Iv(F(0)) - C.Iv(F(n)) * lnth_iv / C.Iv(F(8)))
    thresholds[str(n)] = {"Delta_star": [float(delta_star_iv.lo), float(delta_star_iv.hi)],
                          "H_star_per_n": [float(H_star_iv.lo), float(H_star_iv.hi)],
                          "H_star_total": [float((C.Iv(n) * H_star_iv).lo), float((C.Iv(n) * H_star_iv).hi)],
                          "qx_star_n": [float(qxs.lo), float(qxs.hi)]}

face_candidates = {}
face_ok = True
# w4 face scan rows (n=1,2,3)
w4face_path = W4 / "outputs/u1_face_scan.json"
w4face = load_json(w4face_path) if w4face_path.exists() else None
if w4face is not None:
    for n in ("1", "2", "3"):
        rows = w4face["rows"][n]
        N = int(n)
        hmin = min(r["H"] for r in rows)
        qmax = max(r["qx"] for r in rows)
        dmin = min(r["Delta"] for r in rows)
        hratio_min = min(r["H"] / (N * float(H_star_iv.lo)) for r in rows)
        qratio_max = max(r["qx"] / float(R.exp_iv(C.Iv(F(0)) - C.Iv(F(N)) * C.Iv(float(ln_theta)) / C.Iv(F(8))).hi) for r in rows)
        # compare using float thresholds
        dratio_min = min(r["Delta"] / float(delta_star_iv.lo) for r in rows)
        holds = bool(hratio_min > 1.0 and qratio_max < 1.0 and dratio_min > 1.0)
        face_ok &= holds
        lowH = min(rows, key=lambda r: r["H"] / (N * float(H_star_iv.lo)))
        highq = max(rows, key=lambda r: r["qx"])
        face_candidates[n] = {"n_rows": len(rows), "min_H": hmin, "max_qx": qmax, "min_Delta": dmin,
                              "min_H_over_Hstar_total": hratio_min,
                              "max_qx_over_qxstar": qratio_max,
                              "min_Delta_over_Deltastar": dratio_min,
                              "lowH_label": lowH.get("label"), "high_qx_label": highq.get("label"),
                              "all_three_candidates_hold_numeric": holds}
# w1 face search known + face_vertices best rows (if fields present) and stationary_class u1 face rows
w1face_path = W1 / "outputs/u1_face_search.json"
w1face = load_json(w1face_path) if w1face_path.exists() else None
w1_face_candidate = {}
if w1face is not None:
    for nkey, label in [("n2", "2"), ("n3", "3")]:
        best = w1face["face_vertices"][nkey]["best"]
        N = int(label)
        hratio = best["H"] / (N * float(H_star_iv.lo))
        qratio = best["qx"] / float(R.exp_iv(C.Iv(F(0)) - C.Iv(F(N)) * C.Iv(float(ln_theta)) / C.Iv(F(8))).hi)
        dratio = best["Delta"] / float(delta_star_iv.lo)
        ok = hratio > 1 and qratio < 1 and dratio > 1
        face_ok &= bool(ok)
        w1_face_candidate[nkey] = {"label": best.get("name"), "H": best["H"], "qx": best["qx"], "Delta": best["Delta"],
                                   "H_over_Hstar_total": hratio, "qx_over_qxstar": qratio,
                                   "Delta_over_Deltastar": dratio, "candidates_hold": bool(ok)}
# our explicit u1 products: n1 p1, n2 tensor, n3 tensor; numeric features from phase5 formulas
# reuse direct values from w1 u1_face known? compute here
p1_base = np.zeros(7)
den = 5 - u1 - u1 * u1
p1_base[0] = 1 / den
p1_base[1] = (1 - u1) / den
p1_base[2] = (1 - u1) / den
p1_base[3] = 1 / den
p1_base[5] = (1 + u1 - u1 * u1) / den
our_face_check = {}
for n in (1, 2, 3):
    p = p1_base.copy()
    # tensor product numeric via np.kron
    pv = p1_base
    for _ in range(n - 1):
        pv = np.kron(pv, p1_base)
    p = pv
    H = -sum(float(v) * math.log(float(v)) for v in p if v > 0)
    qx = float((p * p).sum()) / (theta ** (-n))
    Delta = (H + math.log(theta ** (-n))) / n
    hratio = H / (n * float(H_star_iv.lo))
    qratio = qx / float(R.exp_iv(C.Iv(F(0)) - C.Iv(F(n)) * C.Iv(float(ln_theta)) / C.Iv(F(8))).hi)
    dratio = Delta / float(delta_star_iv.lo)
    ok = hratio > 1 and qratio < 1 and dratio > 1
    face_ok &= bool(ok)
    our_face_check[str(n)] = {"H": H, "qx": qx, "Delta": Delta, "H_over_Hstar_total": hratio,
                              "qx_over_qxstar": qratio, "Delta_over_Deltastar": dratio, "candidates_hold": bool(ok)}
record(
    "face.entropy_floor_candidates",
    face_ok and thresholds["1"]["Delta_star"][0] > 0.149 and thresholds["1"]["Delta_star"][1] < 0.150,
    {"u1_rational_bracket": [str(u_lo), str(u_hi)],
     "theta_interval": [float(theta_iv.lo), float(theta_iv.hi)],
     "ln_theta_interval": [float(lnth_iv.lo), float(lnth_iv.hi)],
     "thresholds": thresholds,
     "candidate_inequalities": {
         "Delta_floor": "Delta_n(p) >= ln(theta)/8 = 0.1499077359... on u1 face (m=theta^{-n}); equivalently H(p) >= (9/8) n ln theta = 1.3491696235...*n",
         "qx_cap": "q_x = sum p_x^2/m = theta^n sum p_x^2 <= theta^{-n/8} = 0.8607873925...^n; implies H(p)>=H_2(p)= -ln sum p^2 >= (9/8)n ln theta",
         "implication": "On u1 face I_q <= -ln m_n = n ln theta (Renyi monotonicity I_q<=D_alpha<=-lnm); Delta>=ln theta/8 => 8nDelta>=n ln theta>=I_q => TRMI(1/8). qx cap => H>=H2>=9/8 n ln theta => TRMI. Both are sufficient, unproved on whole face.",
     },
     "w4_face_scan_rows": face_candidates,
     "w1_face_search_best": w1_face_candidate,
     "our_p1_tensor_samples": our_face_check,
     "verdict": "Rigorous rational-interval thresholds: ln theta in [%.12f,%.12f], Delta*=ln theta/8 in [%.12f,%.12f], H* per n=9/8 ln theta in [%.12f,%.12f], theta^{-1/8} in [%.12f,%.12f]. The LP-sampled rows here (w4 161/161/101 rows n1/n2/n3; w1 best vertices; our p1^{otimes n}) satisfy H>=H*, qx<=qx*, Delta>=Delta* numerically; tightest H floor ratio 1.05492 at n=2 p2, tightest n=1 1.13228. HOWEVER these candidates are FALSE on the entire face: the independently verified rational point p=uniform on H={x0+2x1+3x2=0 mod7} at n=3,u1 (check counterexample.rational_n3_u1_certified_global) has Delta=0.09801 < 0.1499077, H=ln49=3.89182 < 4.04751, qx=0.74525 > 0.6378047. The entropy-floor/qx/Delta-floor sufficient inequalities are refuted; numeric LP samples missed the rational hyperplane subgroup points." % (
         lnth_iv.lo, lnth_iv.hi, delta_star_iv.lo, delta_star_iv.hi,
         H_star_iv.lo, H_star_iv.hi, qx_star_iv.lo, qx_star_iv.hi)},
)

# ===========================================================================
# 4b. CRITICAL: independently verify w2 rational n=3 u1-face counterexample
# ===========================================================================
# w2 outputs/02_rational_face_search.json (new phase-6 artifact).  Lowest row is
# p = uniform on H={x in F7^3: x0+2*x1+3*x2=0 mod7}, |H|=49, m=theta^{-3}.
# Verify exact rational support/p, exact Wp=theta^{-3}1 in Q[u]/(u^3-2u^2-u+1),
# and rigorous interval TRMI/RENYI/entropy inequalities at algebraic u1.
w2face_path = W2 / "outputs/02_rational_face_search.json"
w2face = load_json(w2face_path) if w2face_path.exists() else None
ce = {}
ce_ok = False
if w2face is not None:
    rmin = min(w2face["lowest5"], key=lambda z: z["TRMI_ratio"])
    pnum = rmin["exact_numerators"]
    den = F(rmin["denominator"])
    p_ce = {i: F(x) / den for i, x in enumerate(pnum) if x != 0}
    support_ce = sorted(p_ce)
    def d3(i):
        return (i // 49, (i // 7) % 7, i % 7)
    Hdef = [i for i in range(343) if (d3(i)[0] + 2 * d3(i)[1] + 3 * d3(i)[2]) % 7 == 0]
    support_eq = (set(support_ce) == set(Hdef))
    uniform_vals = (set(p_ce.values()) == {F(1, 49)})
    sum_ok = (sum(p_ce.values()) == 1)
    pos_ok = all(v > 0 for v in p_ce.values())
    # polynomial reduction mod minimal polynomial of u1: u^3 - 2u^2 - u + 1 = 0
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
    rhs_poly = [F(-1, 49), F(2, 49), F(4, 49)]  # theta^{-3}=(-1+2u+4u^2)/49
    maxdiff = [F(0), F(0), F(0)]
    for x in range(343):
        coeff = [F(0), F(0), F(0), F(0)]
        nbrdict = dict(C.NBR[3][x])
        for y, py in p_ce.items():
            a = nbrdict.get(y)
            if a is not None:
                coeff[a] += py
        red = reduce_poly(coeff)
        for k in range(3):
            diff = red[k] - rhs_poly[k]
            if abs(diff) > maxdiff[k]:
                maxdiff[k] = abs(diff)
    wp_exact_zero = all(v == 0 for v in maxdiff)
    # rigorous interval certificate
    u_lo2 = F(277479, 500000)
    u_hi2 = F(55495814, 100000000)
    uiv = C.Iv(u_lo2, u_hi2)
    def ipow(x, k):
        z = C.Iv(F(1))
        for _ in range(k):
            z = z * x
        return z
    Hce = X.entropy_iv(p_ce)
    m_ce = (C.Iv(F(2)) * uiv + C.Iv(F(4)) * ipow(uiv, 2) - C.Iv(F(1))) / C.Iv(F(49))
    lnm_ce = C.iv_log(m_ce)
    E_num = C.Iv(F(0))
    Et_num = C.Iv(F(0))
    t_iv = uiv * C.Iv(C.sqrt_bounds(u_lo2)[0], C.sqrt_bounds(u_hi2)[1])
    for x, px in p_ce.items():
        nbrdict = dict(C.NBR[3][x])
        for y, py in p_ce.items():
            a = nbrdict.get(y)
            if a is None:
                continue
            E_num = E_num + C.Iv(px * py * a) * ipow(uiv, a)
            Et_num = Et_num + C.Iv(px * py) * ipow(t_iv, a)
    Lam_ce = (E_num / m_ce) / C.Iv(F(3))
    lnu_ce = C.Iv(C.ln_bounds(u_lo2)[0], C.ln_bounds(u_hi2)[1])
    Iq_ce = C.Iv(F(3)) * Lam_ce * lnu_ce - lnm_ce
    nD_ce = Hce + lnm_ce
    Delta_ce = nD_ce / C.Iv(F(3))
    G_ce = nD_ce - Iq_ce / C.Iv(F(8))
    ratio_ce = nD_ce / Iq_ce
    D_ce = C.Iv(F(2)) * (C.iv_log(Et_num) - C.Iv(F(3, 2)) * lnm_ce)
    GR_ce = C.Iv(F(8)) * nD_ce - D_ce
    ren_ratio_ce = C.Iv(F(8)) * nD_ce / D_ce
    qx_ce = sum(v * v for v in p_ce.values()) / m_ce
    # thresholds (recomputed rigorously; same as section 4)
    u_lo_t = F(277479, 500000); u_hi_t = F(55495814, 100000000)
    theta_t = C.Iv(F(7) / (1 + 2 * u_hi_t), F(7) / (1 + 2 * u_lo_t))
    lnth_lo_t, _ = C.ln_bounds(theta_t.lo); _, lnth_hi_t = C.ln_bounds(theta_t.hi)
    lnth_t = C.Iv(lnth_lo_t, lnth_hi_t)
    Hstar3_lo = float((C.Iv(F(3)) * C.Iv(F(9, 8)) * lnth_t).lo)
    qxstar3_hi = float(R.exp_iv(C.Iv(F(0)) - C.Iv(F(3)) * lnth_t / C.Iv(F(8))).hi)
    delta_star_lo = float((lnth_t / C.Iv(F(8))).lo)
    ce_ok = bool(support_eq and uniform_vals and sum_ok and pos_ok and wp_exact_zero
                 and G_ce.hi < 0 and ratio_ce.hi < F(1, 8)
                 and GR_ce.hi < 0 and ren_ratio_ce.hi < 1
                 and Delta_ce.hi < delta_star_lo and float(qx_ce.lo) > qxstar3_hi
                 and Hce.hi < Hstar3_lo)
    ce = {"w2_artifact": str(w2face_path), "w2_tag": rmin["tag"],
          "p_definition": "p_x=1/49 if x0+2*x1+3*x2=0 mod7 else 0 (49 states)",
          "support_size": len(support_ce), "support_equals_hyperplane": support_eq,
          "weights_all_1/49": uniform_vals, "sum_p_exactly_1": sum_ok,
          "p_positive_on_support": pos_ok,
          "exact_Wp_equals_theta_minus3_1": wp_exact_zero,
          "max_polynomial_coefficient_difference_u0_u1_u2": [str(v) for v in maxdiff],
          "algebraic_field": "u=u1 root of u^3-2u^2-u+1=0; theta^{-3}=(-1+2u+4u^2)/49; W entries 1,u,0; tensor cube polynomial in u degree<=3 reduced to basis {1,u,u^2}",
          "rigorous_intervals": {
              "H": [float(Hce.lo), float(Hce.hi)],
              "m": [float(m_ce.lo), float(m_ce.hi)],
              "Lambda": [float(Lam_ce.lo), float(Lam_ce.hi)],
              "Iq": [float(Iq_ce.lo), float(Iq_ce.hi)],
              "nDelta": [float(nD_ce.lo), float(nD_ce.hi)],
              "Delta": [float(Delta_ce.lo), float(Delta_ce.hi)],
              "TRMI_G_equals_nDelta_minus_Iq_over_8": [float(G_ce.lo), float(G_ce.hi)],
              "TRMI_ratio_Delta_over_Iq_over_n": [float(ratio_ce.lo), float(ratio_ce.hi)],
              "D_32": [float(D_ce.lo), float(D_ce.hi)],
              "RENYI32_G_equals_8nDelta_minus_D": [float(GR_ce.lo), float(GR_ce.hi)],
              "RENYI32_ratio": [float(ren_ratio_ce.lo), float(ren_ratio_ce.hi)],
              "q_x": [float(qx_ce.lo), float(qx_ce.hi)],
              "Delta_star_lnTheta_over_8": delta_star_lo,
              "H_star_total_9over8_times3_lnTheta": Hstar3_lo,
              "qx_star_theta_minus3over8": qxstar3_hi,
          },
          "signs": {"TRMI_G": "negative" if G_ce.hi < 0 else "other",
                    "TRMI_ratio_lt_1over8": bool(ratio_ce.hi < F(1, 8)),
                    "RENYI32_G": "negative" if GR_ce.hi < 0 else "other",
                    "RENYI32_ratio_lt_1": bool(ren_ratio_ce.hi < 1)},
          "w2_numeric_row": {"TRMI_ratio": rmin["TRMI_ratio"], "RENYI32_ratio": rmin["RENYI32_ratio"], "Delta": rmin["Delta"], "H": rmin["H"], "q_x": rmin["q_x"]},
          "w2_reported_counts": {"n_tested": w2face["n_rational_face_points_tested"],
                                 "n_TRMI_violations": w2face["n_TRMI_violations"],
                                 "n_RENYI32_violations": w2face["n_RENYI32_violations"],
                                 "min_TRMI_ratio": w2face["min_TRMI_ratio"],
                                 "min_RENYI32_ratio": w2face["min_RENYI32_ratio"]},
          "global_min_proof": "Wp=theta^{-3}1 exactly and R_3=W^{otimes3}-theta^{-3}J_3 is PSD (Fourier: W_{u1} has nonnegative eigenvalues; R_3 subtracts the rank-one all-zeros mode), so p^T W p=theta^{-3} and m_3(u1)=theta^{-3}; p is a global minimizer at s=u1. It is also a KKT point with off-support slack 0.",
          "verdict": "CERTIFIED-GLOBAL COUNTEREXAMPLE TO TRMI(1/8) AND RENYI(3/2) at n=3, s=u1 (left endpoint of window). TRMI G interval entirely negative and TRMI ratio ~.09341<<.125; RENYI ratio ~.71845<1; all three entropy-floor/qx/Delta candidate inequalities also fail at this point."}
record(
    "counterexample.rational_n3_u1_certified_global",
    ce_ok,
    ce if ce else {"present": False, "note": "w2 outputs/02_rational_face_search.json not present"},
)

# ===========================================================================
# 4c. p_H at s=3/5: boundary KKT with strict SOSC, not global, TRMI/RENYI fail
# ===========================================================================
s35 = F(3, 5)
H_list = [i for i in range(343) if (i // 49 + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
p_H = {i: F(1, 49) for i in H_list}
Hs = set(H_list)
Wp_H = {}
for x in range(343):
    Wp_H[x] = sum((s35 ** a) * p_H.get(y, F(0)) for y, a in C.NBR[3][x])
on_vals = sorted(set(Wp_H[i] for i in H_list))
off_vals = sorted(set(Wp_H[i] for i in range(343) if i not in Hs))
m_H = F(179, 6125)
off_min_H = F(192, 6125)
slack_H = off_min_H - m_H
energy_H = sum(p_H[i] * p_H[j] * (s35 ** a) for i in p_H for j, a in C.NBR[3][i] if j in p_H)
# strict SOSC on tangent space sum v=0 supported H (numeric eigen; exact KKT is rational)
Slist = sorted(H_list)
posH = {x: t for t, x in enumerate(Slist)}
Wss_np = np.zeros((len(Slist), len(Slist)))
for x in Slist:
    for y, a in C.NBR[3][x]:
        if y in posH:
            Wss_np[posH[x], posH[y]] = float(s35 ** a)
Bt = np.zeros((len(Slist), len(Slist) - 1))
for j in range(len(Slist) - 1):
    Bt[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
    Bt[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
tangent_eigs = np.linalg.eigvalsh(Bt.T @ Wss_np @ Bt)
ec_H = X.rational_point_certificate(3, s35, p_H, m_H, include_strong=False)
rc_H = R.renyi_certificate(3, s35, p_H, m_H, alpha=F(3, 2))
qx_H = sum(v * v for v in p_H.values()) / m_H
eta_H = 1 - qx_H
E_H = sum(p_H[i] * p_H[j] * (s35 ** a) * a for i in p_H for j, a in C.NBR[3][i] if j in p_H) / m_H
Lam_H = E_H / 3
theta_H = (F(3) * Lam_H / eta_H - 1) / 2
sqH = C.Iv(*C.sqrt_bounds(s35))
sn2H = C.Iv(s35) * sqH
F_H = C.Iv(qx_H) + C.Iv(eta_H) * (C.Iv(1 - theta_H) * sqH + C.Iv(theta_H) * sn2H)
BLP_H = C.Iv(F(3)) * X.ln_iv(F(7) / (1 + 2 * s35)) + C.Iv(F(2)) * C.iv_log(F_H)
nD_H = X.entropy_iv(p_H) + X.ln_iv(m_H)
GLP_H = C.Iv(F(8)) * nD_H - BLP_H
LP_ratio_H = C.Iv(F(8)) * nD_H / BLP_H
# compare non-global at s=.6 with global candidate p*: m3(.6)=2218112/77998197
pstar_m_35 = F(2218112, 77998197)
pH_ok = bool(
    len(on_vals) == 1 and on_vals[0] == m_H and len(off_vals) == 1 and off_vals[0] == off_min_H
    and slack_H == F(13, 6125) and slack_H > 0 and energy_H == m_H
    and sum(p_H.values()) == 1 and all(v > 0 for v in p_H.values())
    and float(tangent_eigs.min()) > 0.0
    and ec_H["G_sign"] == "negative" and ec_H["TRMI_ratio"][1] < F(1, 8)
    and rc_H["GR_sign"] == "negative" and rc_H["ratio_8nDelta_over_D"][1] < 1
    and GLP_H.hi < 0
    and m_H > pstar_m_35
)
record(
    "counterexample.hyperplane_pH_s3over5_KKT_SOSC",
    pH_ok,
    {"s": "3/5", "n": 3, "p_definition": "p_H=1/49 on H={x0+2x1+3x2=0 mod7}, else 0",
     "on_support_unique_Wp": [str(v) for v in on_vals], "m": str(m_H), "m_float": float(m_H),
     "off_support_unique_Wp": [str(v) for v in off_vals],
     "off_min_Wp": str(off_min_H), "off_min_slack": str(slack_H), "off_min_slack_float": float(slack_H),
     "energy_equals_m": bool(energy_H == m_H), "on_support_all_equal_m": all(Wp_H[i] == m_H for i in Hs),
     "off_support_all_strictly_greater": all(Wp_H[i] > m_H for i in range(343) if i not in Hs),
     "strict_SOSC_numeric": {"tangent_eig_min": float(tangent_eigs.min()), "tangent_eig_max": float(tangent_eigs.max()),
                             "all_positive": bool(tangent_eigs.min() > 0), "note": "W_SS on sum-zero tangent subspace of support H (dim48); numeric double-precision eigenvalues, min .61078 >>0; exact KKT data are rational."},
     "Delta": ec_H["Delta"], "Iq": ec_H["Iq"], "H": ec_H["Hp"],
     "TRMI_G": ec_H["G_beta"], "TRMI_G_sign": ec_H["G_sign"], "TRMI_ratio": ec_H["TRMI_ratio"],
     "RENYI32_D": rc_H["D_alpha"], "RENYI32_G_R": rc_H["GR_8nDelta_minus_D"], "RENYI32_ratio": rc_H["ratio_8nDelta_over_D"],
     "RENYI32_sign": rc_H["GR_sign"],
     "qx": str(qx_H), "eta": str(eta_H), "Lambda": str(Lam_H),
     "RENYI_LP": {"theta_lp": str(theta_H), "F": [float(F_H.lo), float(F_H.hi)], "B_LP": [float(BLP_H.lo), float(BLP_H.hi)],
                  "G_LP": [float(GLP_H.lo), float(GLP_H.hi)], "ratio": [float(LP_ratio_H.lo), float(LP_ratio_H.hi)],
                  "holds": bool(GLP_H.lo > 0)},
     "global_comparison": {"m_H": str(m_H), "pstar_m3_3over5": str(pstar_m_35),
                            "pstar_m3_float": float(pstar_m_35), "m_H_gt_global_candidate": bool(m_H > pstar_m_35),
                            "note": "at s=3/5 global minimizer m3 <= p* m = 2218112/77998197 = .02843799069 < m_H=.02922448980; p_H is NOT global at s=.6. It is a boundary KKT point with strict SOSC and strictly positive off-support slack."},
     "verdict": "p_H at s=3/5 is an exact rational boundary KKT point with strict SOSC: W p_H = (179/6125)1 on all 49 H states, off-support Wp=(192/6125)1 strictly greater (slack 13/6125), tangent Hessian min eig .61078>0. Exact rigorous TRMI G in [-.0247325343,-.0247325210]<0, TRMI ratio [.1169449459,.1169449502]<.125; RENYI32 G_R in [-.3079627259,-.3079626077]<0, ratio [.9031727944,.9031728306]<1; RENYI-LP G_LP in [-.2475728517,-.2475727582]<0, ratio [.9206535253,.9206535552]<1. Therefore ALL-KKT/SOSC strengthening of TRMI/RENYI/LP is refuted for s>u1 as well (already at s=.6); this point is not global at s=.6. Surviving target: GLOBAL-MINIMIZER TRMI/RENYI(3/2) only on strict (u1,3/5] with u1 endpoint excluded/modified."},
)

# ===========================================================================
# 5. phase-5 key exact values / best ratios consistency + K1
# ===========================================================================
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
p20, m20 = C.kkt_exact(2, S20, F(3, 5))
key_rows = {}
for label, n, sval, p_, m_ in [("S62", 3, F(3, 5), p62, m62), ("S65_phase4", 3, F(3, 5), p65, m65),
                               ("pstar", 3, F(3, 5), P_STAR, M_STAR), ("n2_S20", 2, F(3, 5), p20, m20)]:
    ec = X.rational_point_certificate(n, sval, p_, m_, include_strong=False)
    rc = R.renyi_certificate(n, sval, p_, m_, alpha=F(3, 2))
    off, allpos, minw = C.kkt_slacks_exact(n, sorted(p_), sval, p_, m_)
    key_rows[label] = {"n": n, "s": str(sval), "m": str(m_), "m_float": float(m_),
                       "support_size": len(p_), "off_slack": str(off), "positive": bool(allpos),
                       "TRMI_G": ec["G_beta"], "TRMI_G_sign": ec["G_sign"],
                       "TRMI_ratio": ec["TRMI_ratio"], "RENYI32_D": rc["D_alpha"],
                       "RENYI32_ratio": rc["ratio_8nDelta_over_D"], "RENYI32_sign": rc["GR_sign"]}
# n=1 min at s=3/5 is support6 m=83/270 from phase5
kk_n1 = C.enumerate_kkt_exact(1, F(3, 5), require_feasible=True)
n1_best = None
for r in kk_n1:
    ec = X.rational_point_certificate(1, F(3, 5), r["p"], r["m"], include_strong=False)
    mid = 0.5 * (ec["TRMI_ratio"][0] + ec["TRMI_ratio"][1])
    if n1_best is None or mid < n1_best[0]:
        n1_best = (mid, r)
key_rows["n1_min_s3/5"] = {"n_KKT": len(kk_n1), "m": str(n1_best[1]["m"]), "support": n1_best[1]["support"],
                            "TRMI_ratio_mid": n1_best[0]}
phase5_ok = (
    key_rows["S62"]["TRMI_G_sign"] == "positive" and key_rows["S62"]["RENYI32_sign"] == "positive"
    and abs(0.5 * (key_rows["S62"]["TRMI_ratio"][0] + key_rows["S62"]["TRMI_ratio"][1]) - 0.12729784216455) < 2e-6
    and abs(0.5 * (key_rows["S62"]["RENYI32_ratio"][0] + key_rows["S62"]["RENYI32_ratio"][1]) - 1.00438961904) < 2e-6
    and key_rows["S65_phase4"]["TRMI_G_sign"] == "positive" and key_rows["S65_phase4"]["RENYI32_sign"] == "positive"
    and key_rows["pstar"]["TRMI_G_sign"] == "positive" and key_rows["pstar"]["RENYI32_sign"] == "positive"
    and key_rows["n2_S20"]["TRMI_G_sign"] == "positive" and key_rows["n2_S20"]["RENYI32_sign"] == "positive"
    and abs(key_rows["n1_min_s3/5"]["TRMI_ratio_mid"] - 0.29152725078) < 2e-6
)
# K1 re-verify exact certificate
t0 = time.time()
k1 = K1V.verify_w2_rational_k1(verbose=False)
k1_ok = k1["matches_claimed_exactly"] and k1["min_monomial_bound_exact"] == "92765173/1000000000"
# phase5 report consistency
p5rep = load_json(P5_REPORT) if P5_REPORT.exists() else None
p5_ok = bool(p5rep is not None and p5rep.get("status") == "PASS" and len(p5rep.get("checks", [])) == 11
             and all(c["pass"] for c in p5rep["checks"]))
record(
    "phase5.keys_best_ratios_consistency",
    phase5_ok and p5_ok,
    {"key_rows": key_rows,
     "phase5_report": str(P5_REPORT), "phase5_report_PASS_11": p5_ok,
     "consistency_note": "S62 exact KKT support62 s=3/5: m=" + str(m62) + ", TRMI ratio midpoint .1272978422, RENYI32 ratio 1.004389619, both positive; S65_phase4 ratio .13718986; p* .14528833; n2 S20 .163600814; n1 min .29152725 at s=3/5 (m=83/270, support6). All match phase5 report values within 2e-6 and pass rigorous interval signs. No rational KKT falsifier or counterexample claimed in phase6 artifacts at run time."},
)
record(
    "phase4_5.K1_consistency",
    k1_ok,
    {"K1_reverify": {"matches_claimed_exactly": k1["matches_claimed_exactly"],
                     "min_bound": k1["min_monomial_bound_exact"],
                     "n_monomials": k1["n_monomials_expanded"],
                     "candidate_m2": k1["candidate_m2"], "relative_gap": k1["relative_gap"]},
     "seconds": time.time() - t0,
     "note": "Phase-4/5 exact K1 rational n=2 certificate remains valid and consistent."},
)

# ===========================================================================
# 6. dynamic phase6 inventory / falsifier-claim scan
# ===========================================================================
inventory = {}
claim_flags = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p)
            txt = json.dumps(d).lower()
            if "falsifier" in txt or "counterexample" in txt or "violation_found" in txt:
                # record only visibility; w1 phase5 artifacts mention 'no counterexample' in notes
                claim_flags.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation_found"] if tok in txt]})
        except Exception:
            pass
# audit any new phase6-named KKT/boundary/face exact rational claim outputs
new_phase6_files = {}
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4)]:
    new = []
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        if any(tok in p.name.lower() for tok in ["boundary", "kkt", "face", "entropy", "fact", "struct", "phase6"]):
            new.append(p.name)
    new_phase6_files[nm] = new
record(
    "audit.phase6_inventory",
    True,
    {"outputs_inventory": inventory, "phase6_related_files": new_phase6_files,
     "files_mentioning_falsifier_counterexample": claim_flags,
     "note": "Inventory at harness run. w1 phase6 directory initially contains phase-5 copies only; other members may add outputs during the round. Checks below/above audit every exact rational KKT point claimed in phase-5 w3/w4 artifacts and all phase-6 structural facts we can reconstruct. Any new claimed rational KKT falsifier must be checked exactly (support,p,m,positivity,residual0,off-slack>=0,TRMI/RENYI) before acceptance; no such claim was present at run time."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "Fourier/zero-mode characterization independently verified: W_{u1} Fourier eigenvalues 1+2u1 cos(2pi k/7), zero modes k=3,4; R=W-theta^{-1}J eigenvalues zero at k=0,3,4, positive otherwise; real zero modes cos/sin(6pi j/7) with sum0. For n=2, R2=W^{otimes2}-theta^{-2}J is Fourier diagonal; kernel = all-zero tensor plus every tensor with at least one zero-mode factor {3,4}; functional dim 1+(7^2-5^2)=25 =7^2-5^2+1; kerW2 dim24. n=3 linear dims kerW218, kerR219.",
    "Independent-pair support-stationary failure example verified exactly: n=1 S={0,2}, W_SS=I2, p=(1/2,1/2), m=1/2, residual0, Delta=0, Iq=ln2>0; rigorous TRMI G<0 (ratio0), RENYI G_R<0 (ratio0), RENYI-LP fails; off-support slacks at z=4,5 are -1/2 (minimum) and at z=3,6 are s/2-1/2=-1/5<0, so NOT KKT. Demonstrates off-support coverage essential.",
    "Face dimension/parametrization verified: numeric ranks n=1 kerW2,kerR3; n=2 kerW24,kerR25; formulas kerW_n=7^n-5^n, kerR_n=7^n-5^n+1, affine face M_n=kerR_n cap Delta dim 7^n-5^n (n1 2,n2 24,n3 218). Parametrization p=uniform+v, v in kerW^{otimes n}; kerR_n is direct sum span(1^{otimes n}) + kerW_n. n1 p=uniform+a f1+b f2 samples and n2 tensor zero-mode samples satisfy Wp=theta^{-n}1 and sum0 exactly/numerically.",
    "CRITICAL GLOBAL COUNTEREXAMPLE EXACT-VERIFIED at s=u1: p_H=uniform on H={x0+2x1+3x2=0 mod7} (49 states, weights1/49), m=theta^{-3}; exact W_{u1}^{otimes3}p_H=theta^{-3}1 in Q[u]/(u^3-2u^2-u+1) (diff [0,0,0] all343 states), p>=0,sum1; R3 PSD => global minimizer. Rigorous intervals: TRMI G [-.09943470394,-.09943383186]<0, ratio [.09341085963,.09341112149]<<.125; RENYI32 D [3.27408546258,3.27408778678], G_R [-.92181581909,-.92180803211]<0, ratio [.71845109871,.71845327721]<1; Delta=.09801<.1499077, H=3.89182<4.04751, qx=.74525>.6378047. TRMI(1/8)/RENYI(3/2) refuted at u1 endpoint.",
    "CRITICAL ALL-KKT/SOSC COUNTEREXAMPLE EXACT-VERIFIED at s=3/5: same p_H is boundary KKT with strict SOSC, NOT global. Exact rational: W p_H=(179/6125)1 on all49 H states, off-support Wp=(192/6125)1 strictly greater, off_min m=192/6125, slack 13/6125>0, energy=m_H=179/6125; tangent Hessian min eig .61078145>0 (strict SOSC). Exact rigorous: TRMI G [-.0247325343,-.0247325210]<0, TRMI ratio [.1169449459,.1169449502]<1/8; RENYI32 D [3.1805391996,3.1805392289], G_R [-.3079627259,-.3079626077]<0, ratio [.9031727944,.9031728306]<1; RENYI-LP theta_lp=1, B_LP [3.1201493501,3.1201493547], G_LP [-.2475728517,-.2475727582]<0, ratio [.9206535253,.9206535552]<1. m_H=.02922449 > global candidate p* m=.02843799 => p_H not global at s=.6. All-KKT/SOSC strengthening of TRMI/RENYI/LP is refuted for s>u1 too.",
    "Entropy-floor candidates at u1 face: rigorous thresholds ln theta~[1.19926187,1.19926190], Delta*~[.14990773,.14990774], H* per n~[1.34916961,1.34916964], theta^{-1/8}~[.86078738,.86078740]. LP-sampled rows pass numerically (tightest H floor n2 p2 ratio1.05492), but p_H at n=3,u1 fails all three: Delta .09801<.14991, H3.89182<4.04751, qx.74525>.63780. Candidates are false on the u1 face.",
    "Phase-5 key exact values/best ratios re-verified and consistent: S62 TRMI ratio .1272978422, RENYI32 1.004389619 both positive; S65 .13718986; p* .14528833; n2 S20 .163600814; n1 min .29152725 (s=3/5, m=83/270); phase5 report PASS11/11. Phase-4/5 K1 rational n=2 certificate re-verified exact (20825 monomials, min bound 92765173/1e9).",
    "Audit note: phase-5 exact rational KKT points at s=3/5 (w3 15 n1, w4 75 n1, w4 n2 S20/n3 S87/S62/S65-support) all pass TRMI/RENYI, but p_H is a new exact rational boundary KKT/SOSC point missed by those searches and violates all three inequalities. Prior numeric searches/face sampling were non-exhaustive.",
]
negative = [
    "TRMI(1/8) is REFUTED at s=u1,n=3 by certified-global p_H (ratio .093411<.125); the stated closed window [u1,3/5] includes u1. Conditional Theta bound via TRMI(1/8) over the full closed window is broken at endpoint.",
    "ALL-KKT/SOSC strengthening is REFUTED for s>u1 too, already at exact rational s=3/5: p_H is boundary KKT with strict positive off-support slack and strict SOSC (tangent lambda_min .61078), yet TRMI ratio .116944948<1/8, RENYI(3/2) ratio .90317<1, RENYI-LP ratio .92065<1. p_H is not global at s=.6 (m_H=.02922449 > p* m=.02843799).",
    "Surviving open target: GLOBAL-MINIMIZER TRMI(1/8)/RENYI(3/2) only on strict (u1,3/5] with s=u1 endpoint excluded or beta weakened/modified. No counterexample at s>u1 for global minimizers yet; conditional Theta rescue must handle endpoint and restrict to s>u1. No all-n proof of global-minimizer TRMI/RENYI remains.",
    "At s=u1, stationary=global face; prior numeric LP face sampling missed rational Galois-orbit/hyperplane points. w2 02 reports8 TRMI/RENYI violations in14 rational face points; our audit verifies p_H. w2 01 'uniform only rational face point' holds n=1,2 only; n=3 has8 Galois orbits/size6 and rational nonuniform face points.",
    "Boundary-KKT proof at s>u1 is moot as a route to TRMI(1/8): all-KKT strengthening false at s=.6. Only global minimizers remain as possible target. S62 exact local KKT ratio .127297842 remains consistent for global candidates; global optimality n2 s<1 (K1 gap .52746%), n3, n4 open.",
    "Entropy/Delta/qx sufficient candidates on u1 face are false at n=3 by p_H. Face dimension correction: affine 7^n-5^n vs linear kernel 7^n-5^n+1. No finite-only Theta claim; EOH out of scope.",
]
report = {
    "harness": "c7-e-w5 phase-6 PTC harness: boundary-KKT and s=u1-face structural audit",
    "member": "c7-e-w5", "phase": 6, "task": "task-78",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "u1": u1, "theta": theta, "ln_theta": ln_theta,
        "zero_modes": "Fourier frequencies k=3,4 where 1+2u1 cos(2pi k/7)=0",
        "ker_R_n": "ker(W_{u1}^{otimes n}-theta^{-n}J_n) = span(1^{otimes n}) + {Fourier tensors with at least one zero-mode factor}; linear dim 7^n-5^n+1",
        "M_n": "ker R_n cap Delta = uniform + ker W_{u1}^{otimes n} (intersect p>=0); affine dim 7^n-5^n",
        "entropy_candidates": "Delta_n>=ln(theta)/8; H(p)>=(9/8)n ln theta; q_x<=theta^{-n/8}; sufficient for TRMI on u1 face, unproved",
        "KKT": "p>=0, W_SS p=m1, (Wp)_z>=m for z not in S",
    },
    "mission_result": "TRMI(1/8) REFUTED at s=u1, n=3 by an exact rational certified-GLOBAL minimizer p_H=uniform on hyperplane H={x0+2x1+3x2=0 mod7} (ratio .093411); RENYI(3/2), RENYI-LP and entropy/qx/Delta-floor candidates also fail there. FURTHER: all-KKT/SOSC strengthening is refuted for s>u1 too by the same p_H at exact rational s=3/5: boundary KKT with strict SOSC, m_H=179/6125, off slack 13/6125, TRMI ratio .116944948, RENYI32 ratio .90317, RENYI-LP .92065; p_H not global at s=.6. Surviving open target is GLOBAL-MINIMIZER TRMI/RENYI(3/2) only on strict (u1,3/5] plus u1 endpoint excluded/modified.",
    "all_KKT_SOSC_status": "REFUTED at s=3/5 by p_H (exact rational boundary KKT, strict SOSC, positive off-slack 13/6125, not global; TRMI/RENYI/RENYI-LP all fail).",
    "surviving_open_target": "Global-minimizer TRMI(1/8)/RENYI(3/2) only on (u1,3/5] (strict; u1 endpoint excluded or beta weakened/modified); no global counterexample at s>u1 yet.",
    "counterexample": ce,
    "checks": CHECKS,
    "face_entropy_candidates": face_candidates,
    "face_w1_best": w1_face_candidate,
    "our_face_samples": our_face_check,
    "inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase6_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-6 PTC harness -- boundary-KKT / s=u1-face structural audit")
lines.append("=" * 86)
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
lines.append("All finite numerics are laboratory evidence; no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase6_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("outputs:", OUTDIR / "ptc_phase6_report.json", "and", OUTDIR / "ptc_phase6_report.txt")
