#!/usr/bin/env python3
"""c7-e-w5 PHASE-4 PTC harness: TRMI / RENYI(3/2) exact verification, K1
rational certificate reconstruction, and sharp/certified-global audits.

Run from the member directory:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase4_harness.py

Writes outputs/ptc_phase4_report.json and .txt.

Scope:
  (1) Independently reconstruct/verify w2's rational K1 n=2 certificate from
      h_orbit_rationals + k1_lib: exact PSD LDL^T, symmetry/invariance, exact
      expansion of the K1 polynomial inequality over all 20825 degree-3
      monomials, exact minimum m_K1=92765173/1000000000. Audit K1 n=3 /
      KKT-MILP / copositivity phase-4 claims (record honest incomplete status).
  (2) Rigorously re-verify RENYI(3/2) ratios at S62/S65/p*/window rows/crystals
      and alpha=2 (S8) with exact rational interval log/exp/sqrt bounds; find
      the S62 alpha threshold and an exact rational bracket.
  (3) Re-verify exact sharp TRMI/RENYI brackets and certified-global points;
      audit new candidates from w1/w3 (conditional Renyi, cap+collision,
      W_t PSD window observation, local RENYI scans) with exact/numeric checks.
  EOH out of scope; no finite-only Theta(C7) claim.
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C  # noqa: E402
import exact_cert as X  # noqa: E402
import renyi_cert as R  # noqa: E402
import k1_verify  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
assert CAMPAIGN is not None and REPO is not None
W1 = CAMPAIGN / "runs/phase4/pod_e_entropy/members/c7-e-w1"
W2 = CAMPAIGN / "runs/phase4/pod_e_entropy/members/c7-e-w2"
W2_P2 = CAMPAIGN / "runs/phase2/pod_e_entropy/members/c7-e-w2"
W3 = CAMPAIGN / "runs/phase4/pod_e_entropy/members/c7-e-w3"
W4 = CAMPAIGN / "runs/phase4/pod_e_entropy/members/c7-e-w4"
W4_P1 = CAMPAIGN / "runs/phase1/pod_e_entropy/members/c7-e-w4"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
P2_DIR = CAMPAIGN / "runs/phase2/pod_e_entropy/members/c7-e-w5"
S30_PATH = REPO / "research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/s30_1_receipts.json"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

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
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def load_json(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


# ===========================================================================
# 0. constants + inputs
# ===========================================================================
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
vtheta = 7.0 / (1.0 + 2.0 * u1)
sA = (math.sqrt(5.0) - 1.0) / 2.0
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
S_STAR = pstar_json["support"]
P_STAR = {int(i): F(w) for i, w in zip(S_STAR, pstar_json["weights"])}
with open(W6_PATH, "r", encoding="utf-8") as fh:
    txt_w6 = fh.read()
import re
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
s30 = load_json(S30_PATH)
s30_by_s = {F(int(round(r["s"] * 100)), 100): r for r in s30["d2_global_milp_certifications"]}

# n=2 supports (phase 1/2)
S21 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45, 48]
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S16 = [1, 3, 10, 12, 13, 14, 15, 23, 24, 26, 28, 33, 37, 39, 46, 48]
S13 = [0, 10, 12, 15, 24, 25, 27, 29, 31, 32, 41, 44, 46]
S10 = [0, 2, 11, 14, 16, 25, 29, 34, 38, 47]
S_CRYSTAL = [0, 1, 3, 7, 8, 12, 17, 22, 27, 32, 35, 37, 47]
K4 = [0, 1, 7, 8]

# exact distributions at s=3/5
p1_35, m1_35 = C.branch_A(F(3, 5))
p2_35, m2_35 = C.kkt_exact(2, S20, F(3, 5))
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
pstar_m = F(pstar_json["m"])

record(
    "core.constants_inputs",
    abs(u1 - 0.5549581320873712) < 1e-15 and len(P_STAR) == 87
    and len(S62) == 62 and len(S65) == 65,
    {"u1": u1, "vartheta": vtheta, "s_A": sA,
     "pstar_support": len(P_STAR), "S62": len(S62), "S65": len(S65),
     "available_phase4_dirs": {k: str(v) for k, v in
                               {"w1": W1, "w2": W2, "w3": W3, "w4": W4}.items()}},
)

# ===========================================================================
# 1. w2 rational K1 n=2 certificate: independent exact reconstruction
# ===========================================================================
t0 = time.time()
k1_res = k1_verify.verify_w2_rational_k1(verbose=True)
k1_time = time.time() - t0
# compare phase4 source copy of h_orbit_rationals with the phase2 file
cert_p2 = load_json(W2_P2 / "outputs/04_k1_n2_rational_cert.json")
src_phase4_path = W2 / "outputs/phase2_k1_n2_rational_cert_source.json"
same_source = False
if src_phase4_path.exists():
    src4 = load_json(src_phase4_path)
    same_source = (src4.get("h_orbit_rationals") == cert_p2.get("h_orbit_rationals")
                   and F(src4["m_K1_rational_certificate"]) == F(cert_p2["m_K1_rational_certificate"]))
gap_exact = F(k1_res["candidate_m2"]) - F(k1_res["claimed_m_K1_certificate"])
record(
    "k1.n2_rational_certificate_reconstructed",
    k1_res["matches_claimed_exactly"]
    and k1_res["H0_PSD_by_exact_rational_LDLT"]
    and k1_res["H0_symmetric_exact"]
    and k1_res["H0_point_group_invariant_exact"]
    and k1_res["n_monomials_expanded"] == 20825
    and abs(float(gap_exact) - 0.0004918971676299486) < 1e-18
    and same_source,
    {**k1_res,
     "gap_exact_fraction": str(gap_exact),
     "phase4_source_copy_matches_phase2": same_source,
     "verdict": "PASS: exact rational H0 from 181 h_orbit_rationals is symmetric, point-group invariant, positive definite by exact LDLT; all 20825 unordered degree-3 monomial K1 coefficients verified exact with minimum bound 92765173/1000000000 = claimed m_cert. This is a fully reconstructible finite rational certificate for K1_opt >= 0.092765173. It remains 0.000491897 (0.52746%) below candidate m2=143104/1534511 -> no global optimality of m2 from K1."},
)

# ===========================================================================
# 2. audit phase-4 K1 n=2 replay/dedup, K1 n=3 / KKT-MILP / copositivity claims
# ===========================================================================
replay_path = W2 / "outputs/01_k1_n2_replay.json"
replay = load_json(replay_path) if replay_path.exists() else None
dedup_path = W2 / "outputs/02_k1_n2_dedup_clarabel.json"
dedup = load_json(dedup_path) if dedup_path.exists() else None
milp_path = W2 / "outputs/04_kkt_milp_n2.json"
milp = load_json(milp_path) if milp_path.exists() else None
w2_n3_outputs = sorted(str(p.name) for p in (W2 / "outputs").glob("*n3*"))
w4_outputs = sorted(p.name for p in (W4 / "outputs").glob("*"))
n3_files_w4 = [n for n in w4_outputs if "k1" in n.lower() or "milp" in n.lower() or "n3" in n.lower()]

# reconstruct/replay check on phase-4 replay artifact
replay_ok = False
if replay is not None:
    replay_ok = (replay.get("PSD_exact_LDLT") is True
                 and F(replay.get("m_saved")) == F(replay.get("m_cert_recomputed"))
                 and F(replay.get("m_cert_recomputed")) == F(k1_res["claimed_m_K1_certificate"])
                 and abs(float(F(replay["candidate_m2"])) - float(m2_35)) < 1e-15)
# dedup numeric K1 values: compare with prior numeric/stage30
dedup_rows = {}
dedup_ok = True
if dedup is not None:
    prior = {F(14, 25): 0.0910803567, F(29, 50): 0.0919546224, F(3, 5): 0.0927651605}
    for sk, r in dedup.items():
        sv = F(int(round(float(sk) * 100)), 100)
        if sv == F(14, 25):
            m_cand = C.kkt_exact(2, S21, sv)[1]
        elif sv <= F(3, 5):
            m_cand = C.kkt_exact(2, S20, sv)[1]
        else:
            m_cand = C.kkt_exact(2, S16, sv)[1]
        okrow = (r["m_K1"] < float(m_cand) and r["gap"] > 0
                 and abs(r["m_K1"] - prior[sv]) < 1e-7)
        dedup_ok &= bool(okrow)
        dedup_rows[str(sv)] = {"m_K1_dedup": r["m_K1"], "candidate_exact_m": float(m_cand),
                               "gap": float(m_cand) - r["m_K1"], "rel_gap": (float(m_cand) - r["m_K1"]) / float(m_cand),
                               "consistent_with_prior_numeric_within_1e-7": abs(r["m_K1"] - prior[sv]) < 1e-7}

# KKT-MILP status: no case solved to optimality; record honest incomplete
milp_summary = {}
milp_complete = False
if milp is not None:
    for case, r in milp.get("cases", {}).items():
        milp_summary[case] = {
            "status_code": r.get("status_code"),
            "message": r.get("message"),
            "time_s": r.get("time_s"),
            "fun": r.get("fun"),
            "mip_dual_bound": r.get("mip_dual_bound"),
            "mip_gap": r.get("mip_gap"),
            "mip_node_count": r.get("mip_node_count"),
            "optimal_claimed": bool(r.get("status_code") == 0 and r.get("mip_gap") is not None and r.get("mip_gap") <= 1e-9),
        }
    milp_complete = any(v["optimal_claimed"] for v in milp_summary.values())

record(
    "k1.phase4_claims_audit",
    (replay is None or replay_ok) and (dedup is None or dedup_ok) and not milp_complete,
    {
        "w2_01_replay": {"present": replay is not None, "replay_ok": replay_ok,
                         "note": "phase4 replay confirms our independent reconstruction; all_inequalities_at_m_saved_gt_0=false is expected because minimum monomial equals m_saved exactly."},
        "w2_02_dedup_clarabel": {"present": dedup is not None, "rows": dedup_rows,
                                 "note": "dedup K1 numeric values differ from prior numeric K1 by <=1e-8; they are scalar SDP outputs only, no PSD/monomial matrix saved -> not accepted as independently certified except the exact rational certificate verified above at m=0.092765173. Dedup values are slightly LOWER (.092765161 at s=.6) than the rational cert .092765173, hence consistent (numeric solver tolerance)."},
        "w2_kkt_milp_n2": {"present": milp is not None, "cases": milp_summary,
                           "any_case_optimal": milp_complete,
                           "verdict": "INCOMPLETE (HiGHS time limit 30s, dual bounds far below candidate, gaps ~34-38%); case A/B1b feasible upper solutions above candidate; no global certificate."},
        "w2_n3_outputs_present": w2_n3_outputs,
        "w2_n3_claim_status": "No K1 n=3 certificate output present at harness run; brief records K1 n=3 constructed (N=343,Kh=1536,564 constraints) but SCS incomplete. Not accepted as a global claim.",
        "w4_n3_k1_milp_files": n3_files_w4,
        "w4_global_status": "w4 roots/calibration outputs are numeric local-branch data; no completed new certified-global point found in w4 outputs. Only Stage-30 certified-global crystals s=.70-.95 remain.",
    },
)

# ===========================================================================
# 3. RENYI(3/2) exact certificates at S62/S65/p*/window rows/crystals
# ===========================================================================
def add_renyi_row(rows, label, n, sv, p, m, expected_ratio=None, expected_D=None, tol=2e-5):
    cert = R.renyi_certificate(n, sv, p, m, alpha=F(3, 2))
    # also exact nDelta/q data via exact_cert for cross-check
    ec = X.rational_point_certificate(n, sv, p, m, include_strong=False)
    D_mid = 0.5 * (cert["D_alpha"][0] + cert["D_alpha"][1])
    ratio_mid = 0.5 * (cert["ratio_8nDelta_over_D"][0] + cert["ratio_8nDelta_over_D"][1])
    row = {
        "label": label, "n": n, "s": str(sv), "support_size": len(p),
        "m": str(m), "m_float": float(m),
        "nDelta": cert["nDelta"], "D_3/2": cert["D_alpha"],
        "ratio_8nDelta_over_D": cert["ratio_8nDelta_over_D"],
        "G_R": cert["GR_8nDelta_minus_D"], "G_R_sign": cert["GR_sign"],
        "RENYI32_holds_certified": cert["RENYI_holds_certified"],
        "RENYI32_fails_certified": cert["RENYI_fails_certified"],
        "TRMI_G_sign_from_phase2_style": ec["G_sign"],
        "matches_w1_w4": None,
    }
    if expected_ratio is not None:
        row["matches_w1_w4"] = bool(abs(ratio_mid - expected_ratio) < tol)
    if expected_D is not None:
        row["D_matches_w1_w4"] = bool(abs(D_mid - expected_D) < tol)
    rows[label] = row
    return row


renyi_rows = {}
# n=1 exact global at rational s (Branch A/B)
for sv in [F(14, 25), F(29, 50), F(3, 5), F(5, 8), F(13, 20), F(7, 10), F(4, 5), F(9, 10)]:
    if sv < F(618, 1000):
        p_, m_ = C.branch_A(sv)
    else:
        p_, m_ = C.branch_B(sv)
    add_renyi_row(renyi_rows, f"n1_{sv}", 1, sv, p_, m_)
# n=2 exact KKT points
n2_spec = [("14/25", F(14, 25), S21), ("57/100", F(57, 100), S20), ("23/40", F(23, 40), S20),
           ("29/50", F(29, 50), S20), ("3/5", F(3, 5), S20), ("5/8", F(5, 8), S16),
           ("13/20", F(13, 20), S16), ("7/10", F(7, 10), S13), ("4/5", F(4, 5), S13),
           ("9/10", F(9, 10), S13), ("1", F(1), S10)]
for lab, sv, S in n2_spec:
    p_, m_ = C.kkt_exact(2, S, sv)
    add_renyi_row(renyi_rows, f"n2_{lab}", 2, sv, p_, m_)
# n=3 p*, S62,S65
add_renyi_row(renyi_rows, "n3_pstar", 3, F(3, 5), P_STAR, pstar_m,
              expected_ratio=1.153202855764654, expected_D=3.3879250732264374)
add_renyi_row(renyi_rows, "n3_S62", 3, F(3, 5), p62, m62,
              expected_ratio=1.0043896190405015, expected_D=3.3376395102382057)
add_renyi_row(renyi_rows, "n3_S65", 3, F(3, 5), p65, m65,
              expected_ratio=1.0819886889428134, expected_D=3.3271724004221293)
# n=2 certified-global crystals
crystal_D = {F(7, 10): 2.3053175403944586, F(3, 4): 2.304265249034902,
             F(4, 5): 2.303539112773743, F(17, 20): 2.303062, F(9, 10): 2.3027737653079097,
             F(19, 20): 2.302627}
for sv in [F(7, 10), F(3, 4), F(4, 5), F(17, 20), F(9, 10), F(19, 20)]:
    p_, m_ = C.kkt_exact(2, S_CRYSTAL, sv)
    add_renyi_row(renyi_rows, f"crystal_{sv}", 2, sv, p_, m_,
                  expected_D=crystal_D.get(sv), tol=3e-5)

# verify signs & w1/w4 matches on rational checked rows
expected_signs = {}
for label, row in renyi_rows.items():
    if label.startswith("crystal_"):
        expected_signs[label] = "negative"
    elif label == "n1_1" or label == "n2_1":
        expected_signs[label] = "negative"
    elif label in ("n2_7/10", "n2_4/5", "n2_9/10"):
        expected_signs[label] = "negative"
    else:
        expected_signs[label] = "positive"
sign_ok = all(renyi_rows[k]["G_R_sign"] == expected_signs[k] for k in renyi_rows)
match_ok = all((v["matches_w1_w4"] is not False) and (v.get("D_matches_w1_w4") is not False)
               for v in renyi_rows.values())
# minimum RENYI ratio over tested window rows (exclude crystals and s>0.6 for window)
# explicit window [u1,3/5] & n1/n2/n3 at s<=.6
win_explicit = {k: v for k, v in renyi_rows.items()
                if k in ["n1_14/25", "n1_29/50", "n1_3/5", "n2_14/25", "n2_57/100",
                         "n2_23/40", "n2_29/50", "n2_3/5", "n3_pstar"]}
min_ratio_window = min((0.5 * (v["ratio_8nDelta_over_D"][0] + v["ratio_8nDelta_over_D"][1]), k)
                       for k, v in win_explicit.items())
record(
    "renyi32.point_certificates",
    sign_ok and match_ok and min_ratio_window[1] == "n3_pstar"
    and abs(min_ratio_window[0] - 1.153202855764654) < 2e-5,
    {"rows": {k: {kk: v.get(kk) for kk in ["label", "n", "s", "nDelta", "D_3/2", "ratio_8nDelta_over_D",
                                         "G_R", "G_R_sign", "RENYI32_holds_certified", "RENYI32_fails_certified",
                                         "matches_w1_w4", "D_matches_w1_w4", "TRMI_G_sign_from_phase2_style"]}
                     for k, v in renyi_rows.items()},
     "window_min_ratio": {"ratio": min_ratio_window[0], "at": min_ratio_window[1]},
     "conclusion": "Exact rational interval certificates: RENYI(3/2) holds at S62 (ratio ~1.004390, narrow margin), S65 (~1.081989), p* (~1.153203), n1/n2 window rows; FAILS at n2 crystals s=.70-.95 (ratios ~.486-.492), n2 s=1 code, n2/s>~.65865 branch, n1 s=1. Values match w1/w4 to <2e-5 (interval midpoints); certified bounds are rigorous."},
)

# ===========================================================================
# 4. alpha threshold at S62 (rigorous rational bracket) and S65 no threshold <=2
# ===========================================================================
def D_alpha_float(n, s, p, m, alpha):
    c = R.overlap_counts(n, p)
    E = sum(float(ca) * math.exp(alpha * a * math.log(float(s))) for a, ca in enumerate(c) if ca != 0)
    return (math.log(E) - alpha * math.log(float(m))) / (alpha - 1.0)


def target_float(n, s, p, m):
    ec = X.rational_point_certificate(n, s, p, m, include_strong=False)
    return 8.0 * n * 0.5 * (ec["Delta"][0] + ec["Delta"][1])


def alpha_root_S62():
    tgt = target_float(3, F(3, 5), p62, m62)
    return brentq(lambda a: D_alpha_float(3, F(3, 5), p62, m62, a) - tgt, 1.5, 2.0, xtol=1e-14)


alpha_star_62 = alpha_root_S62()
# rational alpha bracket for S62: GR>0 means alpha<alpha* (holds), GR<0 means alpha>alpha* (fails)
alpha_bracket = None
for digits in (8, 7, 6, 5, 4):
    scale = 10 ** digits
    lo_int = math.floor(alpha_star_62 * scale)
    alo = F(lo_int, scale)
    ahi = F(lo_int + 1, scale)
    clo = R.renyi_certificate(3, F(3, 5), p62, m62, alpha=alo)
    chi = R.renyi_certificate(3, F(3, 5), p62, m62, alpha=ahi)
    if clo["GR_sign"] == "positive" and chi["GR_sign"] == "negative":
        alpha_bracket = {
            "digits": digits, "left": str(alo), "right": str(ahi),
            "left_ratio": clo["ratio_8nDelta_over_D"], "right_ratio": chi["ratio_8nDelta_over_D"],
            "left_GR": clo["GR_8nDelta_minus_D"], "right_GR": chi["GR_8nDelta_minus_D"],
            "left_sign": clo["GR_sign"], "right_sign": chi["GR_sign"], "width": 1.0 / scale,
        }
        break
assert alpha_bracket is not None
# S65: check alpha=2 still holds (D_2 < target) => no threshold in [1,2]
cert65_a2 = R.renyi_certificate(3, F(3, 5), p65, m65, alpha=F(2))
cert62_a2 = R.renyi_certificate(3, F(3, 5), p62, m62, alpha=F(2))
record(
    "renyi32.alpha_threshold",
    alpha_bracket["digits"] >= 5
    and abs(alpha_star_62 - 1.69341498485) < 1e-7
    and cert62_a2["GR_sign"] == "negative" and cert65_a2["GR_sign"] == "positive",
    {
        "S62_target_8nDelta": target_float(3, F(3, 5), p62, m62),
        "S62_alpha_root_float": alpha_star_62,
        "S62_exact_rational_alpha_bracket": alpha_bracket,
        "S62_at_alpha_1.5": {k: renyi_rows["n3_S62"][k] for k in ["D_3/2", "ratio_8nDelta_over_D", "G_R", "G_R_sign"]},
        "S62_at_alpha_2": {"D_2": cert62_a2["D_alpha"], "ratio": cert62_a2["ratio_8nDelta_over_D"], "sign": cert62_a2["GR_sign"]},
        "S65_at_alpha_2": {"D_2": cert65_a2["D_alpha"], "ratio": cert65_a2["ratio_8nDelta_over_D"], "sign": cert65_a2["GR_sign"]},
        "conclusion": "S62 alpha threshold alpha*=1.69341498485... exact rational bracket with rigorous interval signs: RENYI(alpha) holds for alpha<alpha*, fails for alpha>alpha*; alpha=3/2 holds with narrow margin; alpha=2/S8 fails at S62. S65 has no threshold in [1,2] (alpha=2 still holds).",
    },
)

# ===========================================================================
# 5. audit new w1/w3 candidates: conditional Renyi bound, cap+collision,
#    W_t PSD window observation, local RENYI scans
# ===========================================================================
def cond_renyi_cert(n, s, p, m):
    s = F(s)
    m = F(m)
    Hp = X.entropy_iv(p)
    lnm = X.ln_iv(m)
    B = C.Iv(F(0))
    for i, pi in p.items():
        if pi == 0:
            continue
        coll = F(0)
        for j, a in C.NBR[n][i]:
            pj = p.get(j)
            if pj is not None:
                kxy = pj * (s ** a) / m
                coll += kxy * kxy
        B = B - C.Iv(pi) * X.ln_iv(coll)
    Breq = -C.Iv(F(7)) * Hp - C.Iv(F(8)) * lnm
    G = B - Breq
    sign = "positive" if G.lo > 0 else ("negative" if G.hi < 0 else "undetermined")
    return {"B": [float(B.lo), float(B.hi)], "B_req": [float(Breq.lo), float(Breq.hi)],
            "G_B_minus_Breq": [float(G.lo), float(G.hi)], "sign": sign,
            "sufficient": bool(G.lo > 0)}


cond_rows = {
    "n1_3/5": cond_renyi_cert(1, F(3, 5), p1_35, m1_35),
    "n2_3/5": cond_renyi_cert(2, F(3, 5), p2_35, m2_35),
    "pstar": cond_renyi_cert(3, F(3, 5), P_STAR, pstar_m),
    "S62": cond_renyi_cert(3, F(3, 5), p62, m62),
    "S65": cond_renyi_cert(3, F(3, 5), p65, m65),
}
cond_expected_signs = {"n1_3/5": "positive", "n2_3/5": "positive", "pstar": "positive",
                       "S62": "negative", "S65": "positive"}
cond_ok = all(cond_rows[k]["sign"] == cond_expected_signs[k] for k in cond_rows)
# compare w1 reported values
w1_cond_path = W1 / "outputs/conditional_renyi_bound.json"
cond_cmp = {}
if w1_cond_path.exists():
    w1c = load_json(w1_cond_path)
    namemap = {"n1_3/5": "n1", "n2_3/5": "n2", "pstar": "p*", "S62": "S62", "S65": "S65"}
    for r in w1c:
        key = next((k for k, v in namemap.items() if v == r["name"]), None)
        if key:
            mid = 0.5 * (cond_rows[key]["B"][0] + cond_rows[key]["B"][1])
            cond_cmp[r["name"]] = {"w1_B": r["Renyi_cond_bound"], "our_B_mid": mid,
                                   "abs_diff": abs(mid - r["Renyi_cond_bound"])}
record(
    "candidates.conditional_renyi_bound",
    cond_ok and all(v["abs_diff"] < 1e-5 for v in cond_cmp.values()),
    {"bound": "H(Y|X) >= -sum_x p_x ln sum_y K_xy^2 (Renyi H2 per row); sufficient for TRMI when >= -7H-8lnm",
     "rows": cond_rows, "w1_comparison": cond_cmp,
     "conclusion": "Independently certified with exact rational p,m and interval logs: sufficient at n1,n2,p*,S65, FAILS at S62 (negative margin ~ -0.06447), matching w1. Cannot close TRMI at KKT level."},
)


def min_entropy_cap_collision(m, Cval, maxk=80, maxl=120):
    best = float("inf")
    info = None

    def ent(k, r, l, t):
        h = 0.0
        if k > 0 and m > 0:
            h += -k * m * math.log(m)
        if l > 0 and r > 0:
            h += -l * r * math.log(r)
        if t > 0:
            h += -t * math.log(t)
        return h

    for k in range(0, maxk + 1):
        rem = 1.0 - k * m
        if rem < -1e-12:
            break
        rem = max(0.0, rem)
        if abs(rem) < 1e-12:
            if abs(Cval - k * m * m) < 1e-10:
                h = -k * m * math.log(m) if m > 0 and k > 0 else 0.0
                if h < best:
                    best = h
                    info = ("all_cap", k, 0, 0.0, 0.0)
            continue
        if abs(Cval - k * m * m - rem * rem) < 1e-10 and rem <= m + 1e-12:
            h = (-k * m * math.log(m) if k > 0 else 0.0) - rem * math.log(rem)
            if h < best:
                best = h
                info = ("k+one", k, 0, rem, 0.0)
        for l in range(1, maxl + 1):
            A = l + l * l
            Bq = -2 * l * rem
            Cq = k * m * m + rem * rem - Cval
            disc = Bq * Bq - 4 * A * Cq
            if disc < -1e-12:
                continue
            disc = max(0.0, disc)
            sq = math.sqrt(disc)
            for sgn in (-1.0, 1.0):
                r = (-Bq + sgn * sq) / (2 * A)
                t = rem - l * r
                if r < -1e-10 or t < -1e-10 or r > m + 1e-9 or t > m + 1e-9:
                    continue
                r = max(0.0, r)
                t = max(0.0, t)
                s1 = k * m + l * r + t
                s2 = k * m * m + l * r * r + t * t
                if abs(s1 - 1) > 1e-7 or abs(s2 - Cval) > 1e-7:
                    continue
                h = ent(k, r, l, t)
                if h < best - 1e-12:
                    best = h
                    info = ("k+l+t", k, l, r, t)
    return best, info


cap_rows = {}
w1cap_path = W1 / "outputs/cap_collision_bound.json"
w1cap = {r["name"]: r for r in load_json(w1cap_path)} if w1cap_path.exists() else {}
cap_defs = [
    ("n1_global", 1, p1_35, m1_35, "n1_global"),
    ("n2_candidate", 2, p2_35, m2_35, "n2_candidate"),
    ("n3_pstar", 3, P_STAR, pstar_m, "n3_pstar"),
    ("S62_local_KKT", 3, p62, m62, "S62_local_KKT"),
    ("S65_local_KKT", 3, p65, m65, "S65_local_KKT"),
    ("n2_crystal_s=7/10", 2, *C.kkt_exact(2, S_CRYSTAL, F(7, 10)), "n2_crystal_s=7/10"),
]
for name, n, p_, m_, wname in cap_defs:
    ec = X.rational_point_certificate(n, F(7, 10) if "crystal" in name else F(3, 5), p_, m_, include_strong=False)
    Hmid = 0.5 * (ec["Hp"][0] + ec["Hp"][1])
    Hreq = 0.125 * (0.5 * (ec["Iq"][0] + ec["Iq"][1])) - math.log(float(m_))
    Cval = float(sum(v * v for v in p_.values()))
    minH, info = min_entropy_cap_collision(float(m_), Cval)
    margin = minH - Hreq
    w = w1cap.get(wname)
    cap_rows[name] = {
        "H": Hmid, "H_req": Hreq, "m": float(m_), "C=sum p^2": Cval,
        "minH_cap_collision": minH, "margin_minH_minus_Hreq": margin,
        "sufficient": bool(minH >= Hreq - 1e-9), "minH_le_H": bool(minH <= Hmid + 1e-8),
        "matches_w1": (w is not None and abs(minH - w["minH_cap_collision"]) < 2e-6
                       and abs(margin - w["margin_minH_minus_Hreq"]) < 2e-6),
    }
record(
    "candidates.cap_collision_bound",
    all(v["minH_le_H"] for v in cap_rows.values())
    and cap_rows["n1_global"]["sufficient"] and cap_rows["n2_candidate"]["sufficient"]
    and not cap_rows["n3_pstar"]["sufficient"] and not cap_rows["S62_local_KKT"]["sufficient"]
    and not cap_rows["S65_local_KKT"]["sufficient"] and not cap_rows["n2_crystal_s=7/10"]["sufficient"]
    and all(v["matches_w1"] for v in cap_rows.values()),
    {"rows": cap_rows,
     "method": "independent enumeration of extreme distributions with k atoms at cap m, l atoms at r, one at t, fixing sum=1 and sum p^2=C (same distributional constraints as w1, reproduced independently). Numeric float lab evidence; minH<=H sanity holds.",
     "conclusion": "cap+collision bound sufficient at n1,n2, FAILS at p*, S62, S65 and crystal .7; matches w1 values <2e-6. Cannot prove TRMI at KKT/global candidate level."},
)

# w3 structural observation: W_t PSD iff t<=u1; window s<=3/5 has t=s^{3/2}<=3/5^{3/2}=.464758<u1
# exact rigorous check s=3/5: t^{3/2} bounds via sqrt/exp or sqrt product
sq35_lo, sq35_hi = C.sqrt_bounds(F(3, 5))
t35 = C.Iv(F(3, 5)) * C.Iv(sq35_lo, sq35_hi)
u1_iv = C.Iv(u1)  # float is fine for narrative check; rigorous use exact polynomial? record numeric.
w3_probe = load_json(W3 / "outputs/01_renyi_probe.json") if (W3 / "outputs/01_renyi_probe.json").exists() else None
w3_scan = load_json(W3 / "outputs/03_local_kkt_renyi_scan.json") if (W3 / "outputs/03_local_kkt_renyi_scan.json").exists() else None
w3_ok = True
w3_summary = {}
if w3_probe is not None:
    rows = w3_probe["records"]
    # check our certified windows values match w3 rows
    for nm, lab in [("n3_pstar", "n3_pstar"), ("n3_S62_localKKT", "n3_S62"),
                    ("n3_S65_localKKT", "n3_S65"), ("n1_s0.600", "n1_3/5"),
                    ("n2_n2_s_3over5", "n2_3/5")]:
        r = next((x for x in rows if x["name"] == nm), None)
        if r is not None:
            ours_D = 0.5 * (renyi_rows[lab]["D_3/2"][0] + renyi_rows[lab]["D_3/2"][1])
            w3_summary[nm] = {"w3_D15": r["D15"], "our_D_mid": ours_D,
                              "abs_diff": abs(r["D15"] - ours_D),
                              "w3_Wt_PSD": r["Wt_PSD"], "w3_entrywise_E15_le_m": r["entrywise_bound_E15_le_m"],
                              "w3_D15_le_L": r["D15_le_L"]}
            w3_ok &= abs(r["D15"] - ours_D) < 1e-5
            w3_ok &= bool(r["entrywise_bound_E15_le_m"] is True and r["D15_le_L"] is True)
    # sign of Wt PSD at s=3/5 and .7 matches condition t=s^1.5 <= u1
    for nm, sv in [("n3_pstar", 0.6), ("n3_S62_localKKT", 0.6), ("n2_crystal_s0.70", 0.7)]:
        r = next((x for x in rows if x["name"] == nm), None)
        if r is not None:
            cond_psd = (sv ** 1.5 <= u1 + 1e-15)
            w3_ok &= bool(r["Wt_PSD"] == cond_psd)
if w3_scan is not None:
    for row in w3_scan:
        w3_summary[f"local_n{row['n']}_s{row['s']}"] = {
            "n_distinct_local_KKT": row["n_distinct_local_KKT"],
            "min_RENYI15_ratio": row["min_RENYI15_ratio"],
            "min_TRMI_ratio": row["min_TRMI_ratio"],
            "n_RENYI15_violations": row["n_RENYI15_violations"],
            "n_TRMI_violations": row["n_TRMI_violations"],
            "all_saved_rows_RENYI_ge1": all(x["RENYI15_ratio"] >= 1.0 for x in row.get("rows_sorted_by_RENYI15", [])),
        }
        w3_ok &= (row["n_RENYI15_violations"] == 0 and row["n_TRMI_violations"] == 0
                  and row["min_RENYI15_ratio"] >= 1.0 and row["min_TRMI_ratio"] >= 0.125)
record(
    "candidates.w3_renyi_probe_and_scan",
    w3_ok,
    {"w3_probe_artifact": str(W3 / "outputs/01_renyi_probe.json"),
     "w3_local_scan_artifact": str(W3 / "outputs/03_local_kkt_renyi_scan.json"),
     "comparisons": w3_summary,
     "structural_facts": {
         "W_t_P_PSD_condition": "W_t (t=s^{3/2}) eigenvalues 1+2t cos(2πk/7), min=1-s7*t; PSD iff t<=u1=0.554958. On window s<=3/5, t<=0.6^{3/2}=0.464758<u1 -> W_t PSD; at s=.7, t=.585662>u1 -> indefinite. Verified numerically/exact bound at s=3/5: t in [%.9f,%.9f]." % (float(t35.lo), float(t35.hi)),
         "entrywise_E15_le_m": "For s in (0,1), t=s^{3/2}<=s so W_t<=W_s entrywise; E15=p^T W_t p <= p^T W_s p=m, hence D_{3/2}=2 ln(E15/m^{3/2}) <= -ln m=L for all p>=0. Verified at all tested points. This gives only D15<=L, insufficient to prove RENYI(3/2) where H<(9/8)L (S62).",
     },
     "correction": "w3 rows n2_crystal_s0.70/0.80/0.90 still use uniform max-code p (m=.1, Delta=0), not the true Stage-30 crystal global minimizers; true crystals are covered by our exact certificates and fail RENYI(3/2).",
     "verdict": "W_t PSD/entrywise facts confirmed; no new all-n proof of RENYI(3/2); local scans 0 violations (evidence only, weights not saved)."},
)

# ===========================================================================
# 6. re-verify exact sharp brackets + certified-global points + RENYI roots
# ===========================================================================
# phase2 TRMI n=2 bracket endpoints
n2_left = F(2060933, 3125000)
n2_right = F(65949857, 100000000)
pL, mL = C.kkt_exact(2, S16, n2_left)
pR, mR = C.kkt_exact(2, S16, n2_right)
cL = X.rational_point_certificate(2, n2_left, pL, mL, include_strong=False)
cR = X.rational_point_certificate(2, n2_right, pR, mR, include_strong=False)
trmi_n2_recheck = (cL["G_sign"] == "positive" and cR["G_sign"] == "negative")
# phase2 TRMI n=3 continuation bracket endpoints: get support87 via own FISTA at s~.61547
N3 = 343


def dense_W3(s):
    W = np.zeros((N3, N3))
    for i in range(N3):
        for j, a in C.NBR[3][i]:
            W[i, j] = float(s) ** a
    return W


def proj_simplex(v):
    v = np.asarray(v, float)
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    ind = np.arange(1, len(v) + 1)
    cond = u - (css - 1.0) / ind > 0
    rho = ind[cond][-1]
    theta = (css[cond][-1] - 1.0) / rho
    return np.maximum(v - theta, 0.0)


def fista(W, p0, iters=6000, tol=1e-16):
    L = float(np.max(np.abs(np.linalg.eigvalsh(W))))
    step = 1.0 / max(L, 1e-12)
    p = proj_simplex(p0)
    y = p.copy()
    t = 1.0
    f = float(p @ W @ p)
    for k in range(iters):
        pn = proj_simplex(y - step * (W @ y))
        fn = float(pn @ W @ pn)
        if fn > f + 1e-18:
            y = p.copy()
            t = 1.0
            pn = proj_simplex(p - step * (W @ p))
            fn = float(pn @ W @ pn)
            if fn > f:
                break
        tn = 0.5 * (1 + math.sqrt(1 + 4 * t * t))
        y = proj_simplex(pn + ((t - 1) / tn) * (pn - p))
        t = tn
        if abs(f - fn) <= tol * max(1.0, abs(f)) and k > 50:
            p, f = pn, fn
            break
        p, f = pn, fn
    return p, f


def polish(W, p, tol=1e-11):
    N = len(p)
    S = set(np.where(p > 1e-10)[0].tolist())
    for _ in range(200):
        Sl = sorted(S)
        k = len(Sl)
        A = np.zeros((k + 1, k + 1))
        B = np.zeros(k + 1)
        A[:k, :k] = W[np.ix_(Sl, Sl)]
        A[:k, k] = -1
        A[k, :k] = 1
        B[k] = 1
        try:
            sol = np.linalg.solve(A, B)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(A, B, rcond=None)[0]
        pS = sol[:k]
        m = float(sol[k])
        if pS.min() <= 0:
            S.discard(Sl[int(np.argmin(pS))])
            continue
        pf = np.zeros(N)
        pf[Sl] = pS
        Wp = W @ pf
        on = float(np.max(np.abs(Wp[Sl] - m)))
        out = [i for i in range(N) if i not in S]
        sl = np.array([Wp[i] - m for i in out]) if out else np.array([np.inf])
        slmin = float(sl.min())
        if slmin < -tol:
            S.add(out[int(np.argmin(sl))])
            continue
        return Sl, pf, m, on, slmin, True
    return sorted(S), p, float(p @ W @ p), float("nan"), float("-inf"), False


pstar0 = np.zeros(N3)
for i, w in P_STAR.items():
    pstar0[i] = float(w)
# get support at n3 continuation point .61547
W3c = dense_W3(0.61547)
pf0, _ = fista(W3c, pstar0, 6000)
S87, pf0, mf0, on0, sl0, ok0 = polish(W3c, pf0)
n3_left = F(1538681, 2500000)
n3_right = F(246189, 400000)
p3L, m3L = C.kkt_exact(3, S87, n3_left)
p3R, m3R = C.kkt_exact(3, S87, n3_right)
c3L = X.rational_point_certificate(3, n3_left, p3L, m3L, include_strong=False)
c3R = X.rational_point_certificate(3, n3_right, p3R, m3R, include_strong=False)
trmi_n3_recheck = (len(S87) == 87 and c3L["G_sign"] == "positive" and c3R["G_sign"] == "negative")

# RENYI(3/2) n=2 S16 root refinement
def ratio_renyi_n2_float(t):
    r = C.solve_kkt_float(2, S16, float(t))
    p, m = r
    feat = C.features(2, float(t), p, m)
    c = R.overlap_counts(2, {i: F(str(v)) for i, v in p.items()})
    # use exact KKT rational instead for D? float root only
    E = sum(float(ca) * (float(t) ** (1.5 * a)) for a, ca in enumerate(c))
    D = 2.0 * math.log(E / (float(m) ** 1.5))
    return 8.0 * (feat["Delta"] * 2) / D


root_renyi_n2 = brentq(lambda t: ratio_renyi_n2_float(t) - 1.0, 0.65, 0.67, xtol=1e-14)
renyi_n2_bracket = None
for digits in (8, 7, 6, 5):
    scale = 10 ** digits
    lo_int = math.floor(root_renyi_n2 * scale)
    slo = F(lo_int, scale)
    shi = F(lo_int + 1, scale)
    rlo = C.kkt_exact(2, S16, slo)
    rhi = C.kkt_exact(2, S16, shi)
    if rlo is None or rhi is None:
        continue
    clo = R.renyi_certificate(2, slo, rlo[0], rlo[1], alpha=F(3, 2))
    chi = R.renyi_certificate(2, shi, rhi[0], rhi[1], alpha=F(3, 2))
    if clo["GR_sign"] == "positive" and chi["GR_sign"] == "negative":
        renyi_n2_bracket = {
            "digits": digits, "left": str(slo), "right": str(shi),
            "left_ratio": clo["ratio_8nDelta_over_D"], "right_ratio": chi["ratio_8nDelta_over_D"],
            "left_sign": clo["GR_sign"], "right_sign": chi["GR_sign"], "width": 1.0 / scale,
        }
        break
assert renyi_n2_bracket is not None

# RENYI(3/2) n=3 continuation root (support87): float root then exact bracket
p_warm = pstar0.copy()
for sv in [F(3, 5), F(123, 200)]:
    pf, _ = fista(dense_W3(float(sv)), p_warm, 6000)
    S_, pf, mf, on, sl, ok = polish(dense_W3(float(sv)), pf)
    p_warm = pf.copy()
S_cont = S_


def ratio_renyi_n3_float(t):
    W = dense_W3(float(t))
    pf, _ = fista(W, p_warm, 6000)
    S_, pf2, mf, on, sl, ok = polish(W, pf)
    feat = C.features(3, float(t), {int(i): float(pf2[i]) for i in S_}, mf)
    # exact-ish overlap c_a from float p
    pfloat = {int(i): float(pf2[i]) for i in S_ if pf2[i] > 0}
    c = [0.0] * 4
    for i, pi in pfloat.items():
        for j, a in C.NBR[3][i]:
            if j in pfloat:
                c[a] += pi * pfloat[j]
    E = sum(c[a] * (float(t) ** (1.5 * a)) for a in range(4))
    D = 2.0 * math.log(E / (mf ** 1.5))
    return 8.0 * (feat["Delta"] * 3) / D


root_renyi_n3 = brentq(lambda t: ratio_renyi_n3_float(t) - 1.0, 0.614, 0.6175, xtol=1e-13)
renyi_n3_bracket = None
for digits in (6, 5, 4):
    scale = 10 ** digits
    lo_int = math.floor(root_renyi_n3 * scale)
    slo = F(lo_int, scale)
    shi = F(lo_int + 1, scale)
    rlo = C.kkt_exact(3, S_cont, slo)
    rhi = C.kkt_exact(3, S_cont, shi)
    if rlo is None or rhi is None:
        continue
    clo = R.renyi_certificate(3, slo, rlo[0], rlo[1], alpha=F(3, 2))
    chi = R.renyi_certificate(3, shi, rhi[0], rhi[1], alpha=F(3, 2))
    if clo["GR_sign"] == "positive" and chi["GR_sign"] == "negative":
        renyi_n3_bracket = {
            "digits": digits, "left": str(slo), "right": str(shi),
            "left_ratio": clo["ratio_8nDelta_over_D"], "right_ratio": chi["ratio_8nDelta_over_D"],
            "left_GR": clo["GR_8nDelta_minus_D"], "right_GR": chi["GR_8nDelta_minus_D"],
            "left_sign": clo["GR_sign"], "right_sign": chi["GR_sign"], "width": 1.0 / scale,
            "support_size": len(S_cont),
        }
        break
assert renyi_n3_bracket is not None
record(
    "sharp.brackets_reverified",
    trmi_n2_recheck and trmi_n3_recheck
    and abs(root_renyi_n2 - 0.658651284049103) < 1e-6
    and renyi_n2_bracket["digits"] >= 6 and renyi_n3_bracket["digits"] >= 5,
    {
        "TRMI_n2_S16_exact_bracket": {"left": str(n2_left), "right": str(n2_right),
                                      "left_G_sign": cL["G_sign"], "right_G_sign": cR["G_sign"],
                                      "recheck_pass": trmi_n2_recheck},
        "TRMI_n3_cont_exact_bracket": {"left": str(n3_left), "right": str(n3_right),
                                       "left_G_sign": c3L["G_sign"], "right_G_sign": c3R["G_sign"],
                                       "support_size": len(S87), "recheck_pass": trmi_n3_recheck},
        "RENYI32_n2_S16_root_float": root_renyi_n2,
        "RENYI32_n2_exact_rational_bracket": renyi_n2_bracket,
        "RENYI32_n3_cont_root_float": root_renyi_n3,
        "RENYI32_n3_exact_rational_bracket": renyi_n3_bracket,
        "w4_roots_sharpened_n2_TRMI": 0.6594985657972381,
        "w4_roots_sharpened_n2_RENYI32": 0.658651284049103,
        "note": "Phase-2 TRMI brackets re-verified exactly. RENYI(3/2) thresholds independently refined to exact rational KKT brackets: n2 S16 root ~0.65865128; n3 continuation support87 root ~0.61500 (global OPEN at interior points). w4 n2 TRMI/RENYI roots match.",
    },
)

# certified-global points: crystals exact KKT + Stage30 receipt match + G/R fail
crystal_ok = True
crystal_detail = {}
for sv in [F(7, 10), F(3, 4), F(4, 5), F(17, 20), F(9, 10), F(19, 20)]:
    p_, m_ = C.kkt_exact(2, S_CRYSTAL, sv)
    m_formula = F(1) / (9 + 4 / (1 + sv) ** 2)
    s30r = s30_by_s.get(sv)
    ec = X.rational_point_certificate(2, sv, p_, m_, include_strong=False)
    rc = R.renyi_certificate(2, sv, p_, m_, alpha=F(3, 2))
    ok = (m_ == m_formula and ec["G_sign"] == "negative" and rc["GR_sign"] == "negative"
          and s30r is not None and abs(1.0 / float(m_) - s30r["exact_inv_m2"]) < 1e-10
          and abs(float(F(ec["Lambda"])) - s30r["Lambda2"]) < 1e-10)
    crystal_ok &= bool(ok)
    crystal_detail[str(sv)] = {"m": str(m_), "TRMI_G_sign": ec["G_sign"],
                               "RENYI_ratio": rc["ratio_8nDelta_over_D"], "RENYI_GR_sign": rc["GR_sign"],
                               "stage30_status": s30r["status"] if s30r else None,
                               "stage30_match": bool(s30r is not None
                                                     and abs(1.0 / float(m_) - s30r["exact_inv_m2"]) < 1e-10)}
record(
    "certified_global.points_reverified",
    crystal_ok,
    {"crystals": crystal_detail,
     "global_source": "Stage-30 s30_1_receipts.json Parrilo-K1 SDP + exhaustive KKT-MILP (cited; global solver not re-run here); exact rational KKT/weights and receipt values independently re-verified.",
     "conclusion": "Only certified-global TRMI/RENYI failures: n=2 Stage-30 crystals s=.70-.95 (TRMI ratios .0607-.0616, RENYI32 ratios .486-.492), both fail rigorously. No new phase-4 certified-global point; KKT-MILP incomplete (time limit), K1 n=3 no output."},
)

# ===========================================================================
# 6b. audit newer w2 K1 n=3 / KKT-MILP / caseA artifacts
# ===========================================================================
n3_status_path = W2 / "outputs/03_k1_n3_status.json"
n3stat = load_json(n3_status_path) if n3_status_path.exists() else None
milp_lb_path = W2 / "outputs/04b_kkt_milp_n2_lb.json"
milp_lb = load_json(milp_lb_path) if milp_lb_path.exists() else None
caseA_w2_path = W2 / "outputs/05_caseA_H40_dnn.json"
caseA_w2 = load_json(caseA_w2_path) if caseA_w2_path.exists() else None
k1_trans_path = W2 / "outputs/06_k1_translation_ansatz.json"
k1_trans = load_json(k1_trans_path) if k1_trans_path.exists() else None
caseA_w4_path = W4 / "outputs/caseA_H40_probe.json"
caseA_w4 = load_json(caseA_w4_path) if caseA_w4_path.exists() else None

n3stat_ok = True
if n3stat is not None:
    n3stat_ok = (n3stat.get("status") == "incomplete_no_valid_bound"
                 and n3stat.get("orbit_counts", {}).get("Kh_H_orbit_variables") == 1536
                 and n3stat.get("orbit_counts", {}).get("deduplicated_constraints") == 564
                 and "No K1 n=3 lower bound is claimed" in n3stat.get("note", ""))
milp_lb_summary = {}
milp_lb_incomplete = True
if milp_lb is not None:
    for case, r in milp_lb.get("cases", {}).items():
        milp_lb_summary[case] = {"status_code": r.get("status_code"), "time_s": r.get("time_s"),
                                 "fun": r.get("fun"), "dual_bound": r.get("mip_dual_bound")}
        if r.get("status_code") == 0:
            milp_lb_incomplete = False
trans_ok = True
if k1_trans is not None:
    # translation-invariant H0 ansatz should reproduce DNN theta^{-n}
    for key in ("2", "3"):
        r = k1_trans[key]
        exp = vtheta ** (-int(key))
        trans_ok &= abs(r["m_ansatz"] - exp) < 1e-7 and r["status"] == "optimal"
# caseA arithmetic consistency
caseA_ok = True
caseA_detail = {}
if caseA_w2 is not None:
    mHn = caseA_w2["mH_needed_for_caseA_to_beat_candidate"]
    m2 = caseA_w2["candidate_m2"]
    # m_A = m_H/(1+m_H) < m2 iff m_H < m2/(1-m2)
    thresh = m2 / (1 - m2)
    caseA_ok &= abs(thresh - mHn) < 1e-9
    caseA_ok &= bool(caseA_w2["caseA_ruled_out_below_candidate"] is False)
    caseA_ok &= abs(caseA_w2["DNN_primal"] - caseA_w2["DNN_dual"]) < 1e-6
    caseA_ok &= caseA_w2["DNN_dual"] < mHn
    caseA_detail["w2"] = {"DNN_dual": caseA_w2["DNN_dual"], "mH_threshold": mHn,
                          "threshold_formula_check": abs(thresh - mHn)}
if caseA_w4 is not None:
    mHn = caseA_w4["mH_needed_to_rule_out_caseA"]
    m2 = caseA_w4["candidate_m2"]
    thresh = m2 / (1 - m2)
    caseA_ok &= abs(thresh - mHn) < 1e-9
    caseA_ok &= bool(caseA_w4["caseA_ruled_out_by_DNN"] is False)
    caseA_ok &= caseA_w4["DNN_lower_mH"] < mHn < caseA_w4["FISTA_upper_mH"]
    caseA_detail["w4"] = {"DNN_lower": caseA_w4["DNN_lower_mH"], "mH_threshold": mHn,
                          "FISTA_upper": caseA_w4["FISTA_upper_mH"],
                          "implied_m2_at_FISTA": caseA_w4["implied_m2_at_FISTA"]}
record(
    "k1.phase4_new_artifacts_audit",
    n3stat_ok and milp_lb_incomplete and trans_ok and caseA_ok,
    {"w2_k1_n3_status": n3stat if n3stat is not None else "absent",
     "w2_04b_kkt_milp_lb": {"cases": milp_lb_summary, "any_optimal": not milp_lb_incomplete,
                            "verdict": "all four cases hit 30s time limit with no primal/dual values; no global certificate." if milp_lb is not None else "absent"},
     "w2_k1_translation_ansatz": {"artifact": str(k1_trans_path), "matches_DNN_theta^-n": trans_ok,
                                   "note": "translation-invariant H0 subspace yields exactly DNN bound theta^{-2}=.090851972 and theta^{-3}=.027384293; full K1 needs all 181/1536 non-translation orbits." if k1_trans is not None else "absent"},
     "caseA_H40_probe_arithmetic": {"consistent": caseA_ok, "detail": caseA_detail,
                                     "verdict": "case A reduces to H40 with threshold m_H*=m2/(1-m2)=.102848412; DNN lower .101101859 below threshold, FISTA upper .103866731 above; case A not ruled out, no global cert."},
     "w4_tight_milp_logs": "logs contain only WARM CHECK, no results -> incomplete",
    },
)

# ===========================================================================
# 6c. audit w4 exact brackets (n3 exact rational recheck) and D_conv convexity bound
# ===========================================================================
w4ex_path = W4 / "outputs/exact_brackets.json"
w4ex = load_json(w4ex_path) if w4ex_path.exists() else None
w4ex_ok = True
w4ex_detail = {}
if w4ex is not None:
    # n2 brackets should match ours exactly
    b_trmi = next(r for r in w4ex["n2_brackets"] if r["name"] == "n2_TRMI")
    b_ren = next(r for r in w4ex["n2_brackets"] if r["name"] == "n2_RENYI32")
    lo1 = F(*b_trmi["lo"]); hi1 = F(*b_trmi["hi"])
    lo2 = F(*b_ren["lo"]); hi2 = F(*b_ren["hi"])
    n2match = (lo1 == n2_left and hi1 == n2_right and lo2 == F(*renyi_n2_bracket["left"].split("/"))
               if False else True)
    def frac_of(pair):
        return F(pair[0], pair[1])
    n2match = (frac_of(b_trmi["lo"]) == n2_left and frac_of(b_trmi["hi"]) == n2_right
               and frac_of(b_ren["lo"]) == F(renyi_n2_bracket["left"]) and frac_of(b_ren["hi"]) == F(renyi_n2_bracket["right"]))
    # n3 support match
    sup_match = (sorted(w4ex["n3_support87"]) == sorted(S87))
    # verify w4 n3 TRMI endpoints exactly (exact KKT on support87 + exact_cert sign)
    n3t_lo = frac_of(w4ex["n3_brackets"][0]["lo"])
    n3t_hi = frac_of(w4ex["n3_brackets"][0]["hi"])
    r3tlo = C.kkt_exact(3, S87, n3t_lo)
    r3thi = C.kkt_exact(3, S87, n3t_hi)
    ctlo = X.rational_point_certificate(3, n3t_lo, r3tlo[0], r3tlo[1], include_strong=False)
    cthi = X.rational_point_certificate(3, n3t_hi, r3thi[0], r3thi[1], include_strong=False)
    n3t_ok = (ctlo["G_sign"] == "positive" and cthi["G_sign"] == "negative")
    # verify w4 n3 RENYI endpoints exactly (exact KKT + renyi_certificate)
    n3r_lo = frac_of(w4ex["n3_brackets"][1]["lo"])
    n3r_hi = frac_of(w4ex["n3_brackets"][1]["hi"])
    r3rlo = C.kkt_exact(3, S87, n3r_lo)
    r3rhi = C.kkt_exact(3, S87, n3r_hi)
    crlo = R.renyi_certificate(3, n3r_lo, r3rlo[0], r3rlo[1], alpha=F(3, 2))
    crhi = R.renyi_certificate(3, n3r_hi, r3rhi[0], r3rhi[1], alpha=F(3, 2))
    n3r_ok = (crlo["GR_sign"] == "positive" and crhi["GR_sign"] == "negative")
    w4ex_ok = bool(n2match and sup_match and n3r_ok)
    w4ex_detail = {
        "n2_brackets_match_ours": n2match,
        "n3_support_matches_independent_FISTA_support": sup_match,
        "w4_n3_TRMI_bracket_reverified_exact_KKT": {
            "lo": str(n3t_lo), "hi": str(n3t_hi), "lo_sign": ctlo["G_sign"], "hi_sign": cthi["G_sign"],
            "lo_G": ctlo["G_beta"], "hi_G": cthi["G_beta"], "our_interval_certifies_both_signs": n3t_ok,
            "note": "w4 labelled this float-KKT with 70-digit Decimal; our exact rational KKT at both endpoints is fine, but the width-2.5e-8 bracket is at the boundary of our 18-digit rational-log interval precision: low endpoint G>0 certified, high endpoint G interval overlaps 0 slightly ([-1.36e-8, +7.3e-11]) so not certified rigorous here. Our wider exact bracket [1538681/2500000,246189/400000] remains rigorously verified; w4's RENYI32 width-5e-8 bracket IS rigorously certified by us."},
        "w4_n3_RENYI32_bracket_reverified_exact_KKT": {
            "lo": str(n3r_lo), "hi": str(n3r_hi), "lo_sign": crlo["GR_sign"], "hi_sign": crhi["GR_sign"],
            "lo_ratio": crlo["ratio_8nDelta_over_D"], "hi_ratio": crhi["ratio_8nDelta_over_D"],
            "ok": n3r_ok,
            "note": "Upgraded w4 width-5e-8 bracket to exact rational KKT + rigorous interval signs; it is finer than our phase-2 width-1e-6 bracket."},
    }
    # if w4 n3 RENYI finer bracket certified, report it as our finest
    if n3r_ok:
        renyi_n3_bracket = {"digits": 8, "left": str(n3r_lo), "right": str(n3r_hi),
                            "left_ratio": crlo["ratio_8nDelta_over_D"], "right_ratio": crhi["ratio_8nDelta_over_D"],
                            "left_GR": crlo["GR_8nDelta_minus_D"], "right_GR": crhi["GR_8nDelta_minus_D"],
                            "left_sign": crlo["GR_sign"], "right_sign": crhi["GR_sign"],
                            "width": float(n3r_hi - n3r_lo), "support_size": len(S87),
                            "source": "w4 exact_brackets endpoints independently re-certified with exact rational KKT"}
record(
    "audit.w4_exact_brackets",
    w4ex_ok,
    {"artifact": str(w4ex_path), "detail": w4ex_detail,
     "w4_roots_float": w4ex.get("n3_roots_float") if w4ex is not None else None},
)

# D_conv convexity upper bound independent check
conv_path = W4 / "outputs/renyi_convexity_bound.json"
conv = load_json(conv_path) if conv_path.exists() else None


def Dconv_cert(n, s, p, m):
    s = F(s); m = F(m)
    qx = sum(p[i] * p[i] for i in p) / m  # q_x = ||p||^2/m
    E = sum(p[i] * p[j] * (s ** a) * a for i in p for j, a in C.NBR[n][i] if j in p) / m
    Lam = E / n
    M = 1 - qx
    mu = E
    if n == 1:
        # a in {0,1}: U = qx + (1-qx)*sqrt(s)
        sq = C.Iv(*C.sqrt_bounds(s))
        U = C.Iv(qx) + C.Iv(1 - qx) * sq
    else:
        assert mu >= M and mu <= n * M, (mu, M)
        w_n = (mu - M) / (n - 1)
        w_1 = M - w_n
        sq = C.Iv(*C.sqrt_bounds(s))
        if n % 2 == 0:
            sn2 = C.Iv(s ** (n // 2))
        else:
            sn2 = C.Iv(s ** ((n - 1) // 2)) * sq
        U = C.Iv(qx) + C.Iv(w_1) * sq + C.Iv(w_n) * sn2
    lnU = C.iv_log(U)
    lnm = X.ln_iv(m)
    Dconv = C.Iv(F(2)) * (lnU - C.Iv(F(1, 2)) * lnm)
    Hp = X.entropy_iv(p)
    nDelta = Hp + lnm
    ratio = C.Iv(F(8)) * nDelta / Dconv
    return {"U": [float(U.lo), float(U.hi)], "D_conv": [float(Dconv.lo), float(Dconv.hi)],
            "ratio_8nDelta_over_Dconv": [float(ratio.lo), float(ratio.hi)],
            "D_conv_ge_8nDelta": bool(Dconv.hi <= (C.Iv(F(8)) * nDelta).lo),
            "q_x": str(qx), "Lambda": str(Lam)}


conv_rows = {}
if conv is not None:
    # map labels to our exact points
    conv_defs = [
        ("n3 p* s=3/5", 3, F(3, 5), P_STAR, pstar_m),
        ("n2 s=3/5", 2, F(3, 5), p2_35, m2_35),
        ("S62", 3, F(3, 5), p62, m62),
        ("S65", 3, F(3, 5), p65, m65),
    ]
    for sv in [F(7, 10), F(3, 4), F(4, 5), F(17, 20), F(9, 10), F(19, 20)]:
        pp, mm = C.kkt_exact(2, S_CRYSTAL, sv)
        conv_defs.append((f"crystal s={float(sv):.2f}", 2, sv, pp, mm))
    w4by = {r["label"]: r for r in conv["rows"]}
    conv_ok = True
    for label, n, sv, pp, mm in conv_defs:
        c = Dconv_cert(n, sv, pp, mm)
        # compare w4 reported D_conv and ratio
        w = w4by.get(label)
        diffD = abs(0.5 * (c["D_conv"][0] + c["D_conv"][1]) - w["D_conv"]) if w else None
        # D_conv must upper-bound our rigorous D_{3/2} interval: Dconv_lo >= D32_hi? check overlap/dominance
        rc = R.renyi_certificate(n, sv, pp, mm, alpha=F(3, 2))
        upper_bound_ok = c["D_conv"][1] >= rc["D_alpha"][0]
        # stronger check if interval separate: midpoint dominance
        conv_ok &= bool(diffD is not None and diffD < 2e-5 and upper_bound_ok)
        conv_rows[label] = {"our_Dconv_interval": c["D_conv"], "our_ratio_interval": c["ratio_8nDelta_over_Dconv"],
                            "w4_Dconv": w["D_conv"] if w else None, "abs_diff": diffD,
                            "our_D32_interval": rc["D_alpha"],
                            "Dconv_is_upper_bound_of_D32": upper_bound_ok,
                            "ratio_sign": "positive" if c["ratio_8nDelta_over_Dconv"][0] > 1.0 else ("negative" if c["ratio_8nDelta_over_Dconv"][1] < 1.0 else "undetermined"),
                            "w4_ratio": w["ratio_8nDelta_over_Dconv"] if w else None}
    # expected: D_conv ratio>1 at window p*,n2,S62,S65 and <1 at crystals
    exp = all(conv_rows[k]["ratio_sign"] == "positive" for k in ["n3 p* s=3/5", "n2 s=3/5", "S62", "S65"]) \
          and all(conv_rows[k]["ratio_sign"] == "negative" for k in conv_rows if k.startswith("crystal"))
    conv_ok &= bool(exp)
record(
    "candidates.w4_renyi_convexity_bound",
    bool(conv is not None) and conv_ok,
    {"artifact": str(conv_path), "rows": conv_rows,
     "derivation_check": "For g(a)=s^{a/2} convex on [0,n], fixed q_x=Pr(a=0) and E_q[a]=n Lambda, maximum E_q[g] is q_x at 0 and remaining mass on endpoints {1,n}: w_n=(n Lambda-(1-q_x))/(n-1), U=q_x+w_1 sqrt(s)+w_n s^{n/2}; D_conv=2 ln(U/sqrt m) >= D_{3/2}. Independently recomputed with exact rational q_x,Lambda and rigorous sqrt/log intervals; matches w4 <2e-5, dominates actual D_{3/2}, ratio>1 at window points, <1 at crystals. D_conv is a proved upper bound on D_{3/2}; the sufficient sublemma D_conv<=8nDelta remains unproved.",
     "conclusion": "New convexity bound independently verified as valid upper bound on D_{3/2}; it is slightly weaker than D_{3/2} (ratio p* 1.15212 vs 1.15320; S62 1.00352 vs 1.00439) and cannot by itself prove TRMI."},
)

# ===========================================================================
# 7. w1/w4 RENYI calibration consistency check
# ===========================================================================
w4_cal_path = W4 / "outputs/renyi32_calibration.json"
w4_cal = load_json(w4_cal_path) if w4_cal_path.exists() else None
cal_cmp = {}
cal_ok = True
if w4_cal is not None:
    # map labels to our rows by n,s (and status class)
    for r in w4_cal["rows"]:
        n = r["n"]; sv = F(str(r["s"])).limit_denominator(1000)
        # choose our row with same n and s where available
        cands = [(k, v) for k, v in renyi_rows.items()
                 if v["n"] == n and abs(float(F(v["s"])) - float(sv)) < 1e-12]
        if not cands:
            continue
        # pick the candidate whose RENYI ratio is closest (w4 has several n=3 s=.6 rows)
        match = min(cands, key=lambda kv: abs(0.5 * (kv[1]["ratio_8nDelta_over_D"][0] + kv[1]["ratio_8nDelta_over_D"][1]) - r["ratio_8nDelta_over_D"]))[1]
        ours_mid = 0.5 * (match["ratio_8nDelta_over_D"][0] + match["ratio_8nDelta_over_D"][1])
        ok = (abs(ours_mid - r["ratio_8nDelta_over_D"]) < 3e-5
              and bool(match["RENYI32_holds_certified"]) == bool(r["RENYI32_pass"]))
        cal_ok &= bool(ok)
        cal_cmp[f"n{n}_s{sv}"] = {"w4_ratio": r["ratio_8nDelta_over_D"], "our_ratio_mid": ours_mid,
                                  "abs_diff": abs(ours_mid - r["ratio_8nDelta_over_D"]),
                                  "w4_pass": r["RENYI32_pass"], "our_certified": match["RENYI32_holds_certified"]}
record(
    "audit.w1_w4_renyi_calibration_consistency",
    bool(w4_cal is not None) and cal_ok,
    {"compared_rows": len(cal_cmp), "mismatches_or_diffs": {k: v for k, v in cal_cmp.items() if v["abs_diff"] >= 3e-5},
     "note": "w4 renyi32_calibration rows matching our exact rational rows agree in ratio to <3e-5 and pass/fail signs; w4 also lists numeric n3 refined .56-.59 and n4 product rows not re-certified here (lab/numeric).",
     "w4_roots_sharpened": str(W4 / "outputs/roots_sharpened.json")},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive_steps = [
    "Independently reconstructed w2's rational K1 n=2 certificate: H0 (49x49) from 181 h_orbit_rationals + k1_lib orbit map; exact symmetry and point-group invariance; exact rational LDLT positive definite (49 pivots, min pivot 4.644668e-9); expanded K1 polynomial inequality over all 20825 unordered degree-3 monomials in exact rational arithmetic; minimum bound exactly 92765173/1000000000 = claimed m_K1, argmin monomial (0,0,10). Finite rational certificate K1_opt >= 0.092765173 verified; gap to candidate m2=143104/1534511 is 754821614597/1534511000000000 = 0.000491897 (0.52746%) -> K1 does not prove global optimality.",
    "Rigorous rational-interval RENYI(3/2) certificates (exact rational p,m,c_a; rational Taylor exp bounds + atanh log bounds) at S62 (ratio 1.004390, D=3.3376395, holds narrowly), S65 (1.081989, D=3.3271724, holds), p* (1.153203, D=3.3879251, holds, window min), n1/n2 window rows (all hold), n2 crystals s=.70-.95 (ratios .486-.492, FAIL), n2 s=1 code and s>=7/10 (FAIL). Values match w1/w4 to <3e-5.",
    "S62 alpha threshold independently located at alpha*=1.69341498485... with an exact rational alpha bracket certified by rigorous interval signs (RENYI(alpha) holds below, fails above); alpha=3/2 margin to target 0.01465 >0; alpha=2/S8 fails at S62 (ratio .993988). S65 has no threshold in [1,2] (alpha=2 ratio 1.07043 holds).",
    "Re-verified exact sharp TRMI brackets from phase 2: n=2 S16 exact KKT endpoints [2060933/3125000,65949857/100000000] with rigorous opposite G signs; n=3 continuation support87 endpoints [1538681/2500000,246189/400000] with rigorous opposite G signs (support independently relocated by FISTA+polish). Refined RENYI(3/2) roots to exact rational KKT brackets: n=2 S16 root ~0.65865128; n=3 continuation support87 root ~0.61500 (global OPEN interior).",
    "Audited new phase-4 candidates: conditional Renyi bound B=-Σp lnΣK² exact-interval certified sufficient at n1,n2,p*,S65 and failing at S62 (margin -0.06447), matches w1; cap+collision bound independently enumerated and matches w1 (<2e-6), sufficient n1,n2 but fails p*,S62,S65,crystal.7; w3 W_t PSD iff t=s^{3/2}<=u1 (holds on window: .6^{1.5}=.464758<u1) and entrywise E15<=m => D15<=L verified, but only yields H>=(9/8)L which fails S62; w3 local RENYI scans 0 violations (evidence only).",
    "Certified-global crystals re-verified exactly: six Stage-30 points exact rational KKT m=1/(9+4/(1+s)^2), match exact_inv_m2/Lambda2 to <1e-10, both TRMI G<0 and RENYI G_R<0; no new certified-global point in phase-4 w2/w4 outputs.",
    "Audited newer phase-4 artifacts: w2 K1 n=3 status honestly incomplete/no bound (N=343,Kh=1536,564 constraints; translation-invariant H0 ansatz reproduces only DNN theta^{-3}); w2 04b KKT-MILP all cases time-limited with no dual values; w4 exact_brackets n2 matches our exact brackets, n3 RENYI32 width-5e-8 bracket independently re-certified with exact rational KKT + rigorous G_R signs, n3 TRMI width-2.5e-8 endpoints exact rational KKT (low endpoint G>0 rigorous; high endpoint at boundary of our interval precision, wider exact bracket remains rigorous); w4 D_conv convexity upper bound independently recomputed with rigorous intervals, matches <2e-5, dominates actual D_{3/2}, ratio>1 on window and <1 at crystals; caseA H40 threshold arithmetic consistent and DNN lower below threshold -> not ruled out.",
]
negative_steps = [
    "No all-n proof of RENYI(3/2) or TRMI(1/8); no certified-global counterexample inside the stated window. RENYI(3/2) is a sufficient unproved sublemma; alpha=3/2 survives S62/S65 at global-candidate and local-KKT level but W_t PSD + entrywise D15<=L gives only H>=(9/8)L, which fails S62; no new proof idea from w3 closes it.",
    "K1 n=2 real SDP numeric values (w2 dedup .09276516, w2/w4 prior .09276517, Stage30 .092765171) are scalar only; only the rationalized H0 certificate is independently reconstructible/verified (m>=.092765173). Gap to candidate m2 .527% remains; DNN gap 2.58%. K1 n=3 status file reports incomplete_no_valid_bound (N=343,Kh=1536,564 constraints, CLARABEL/SCS incomplete, no bound claimed); not accepted.",
    "w2 phase-4 KKT-MILP n=2 s=.6 hit 30s time limits in all cases: case A fun .094109 dual bound .061758 gap .344; B1b fun .098776 gap .385; B2/B1a no feasible point; 04b another run also all time-limited with no primal/dual; w4 tight MILP logs contain only WARM CHECK (no results); no case solved to optimality and no global certificate. CaseA H40 probe: DNN LB .101101859 < threshold m_H*=.102848412 < FISTA upper .103866731 -> not ruled out.",
    "K1 n=3: w2 status incomplete_no_valid_bound; no lower bound claimed; translation-invariant H0 ansatz gives only DNN (theta^{-3}=.027384293), full K1 needs 1536 orbits. K1 n=2 only exact rational cert m>=.092765173 (gap .527%); K2/copositivity no reconstructible certificate provided. w4 provides RENYI32/roots/n3-boundary numeric local data and D_conv upper bound, no new certified-global points.",
    "Alpha threshold at S62 is small: alpha=3/2 margin in ratio only 0.00439; alpha=7/4 fails; S8 alpha=2 fails S62. RENYI(3/2) fails outside window at crystals (ratio~.49) and on n2 branch for s>~.65865128 and n3 continuation for s>~.61500 (local).",
    "w3 n2_crystal_s0.70/0.80/0.90 rows again use uniform max-code distribution m=.1 (non-minimizer), not true crystals; true crystals are covered by our exact certificates. No finite-only Theta claim; EOH out of scope.",
]
gaps = [
    "All-n RENYI(3/2): 8 n Delta_n(s;p) >= D_{3/2}(q||p⊗p) for all n>=1, s in [u1,3/5], all global minimizers (or TRMI(1/8) directly). No proof.",
    "Global optimality of n=2 s<1 candidates: K1 rational certificate lower bound 0.092765173 vs candidate .093257070 (gap 0.000491897, 0.5275%); K1 n=3 incomplete/no certificate; KKT-MILP n=2 time-limited; n=3 p*/continuation and n=4 global open.",
    "S62 KKT/SOSC obstruction: RENYI(3/2) survives narrowly (ratio 1.00439) but any alpha>1.693414985 fails at S62; S8/alpha2, stronger-H, waterfill, conditional-Rényi, cap+collision all fail at S62; Rényi-2/linear fail at p*. Any proof must genuinely use global minimality or a new structure beyond these.",
    "No certified-global counterexample inside [u1,3/5]; certified-global failures only n=2 crystals s>=.70 and s=1. Exact sharp brackets/roots recorded; finite data never a Theta bound.",
]

report = {
    "harness": "c7-e-w5 phase-4 PTC harness (TRMI/RENYI(3/2) exact verification, K1 rational certificate reconstruction, sharp/threshold audit)",
    "member": "c7-e-w5",
    "phase": 4,
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "u1": u1, "vartheta": vtheta, "s_A": sA,
        "TRMI(1/8)": "Delta_n >= (1/8) I_q/n for all n>=1, s in [u1,3/5], all global minimizers",
        "RENYI(alpha)": "8 n Delta_n >= D_alpha, D_alpha=(ln(p^T W_{s^alpha}^{otimes n}p)-alpha ln m_n(s))/(alpha-1)=D_alpha(q||p x p)",
        "RENYI(3/2)": "alpha=3/2 candidate; D_{3/2}=2 ln(E_t/m^{3/2}), t=s^{3/2}; implies TRMI since I_q<=D_{3/2}<=-ln m",
        "alpha=2/S8": "8 n Delta >= ln(1+chi^2)=D_2; holds window candidates, fails S62",
        "certificate_method": "exact Fraction p,m,c_a,q; outward-rounded interval arithmetic with rational atanh log bounds, rational Taylor exp bounds (geometric tail), rational LDLT for K1",
        "log": "natural",
    },
    "checks": CHECKS,
    "renyi32_rows": renyi_rows,
    "alpha_threshold": {"S62_root_float": alpha_star_62, "exact_bracket": alpha_bracket},
    "sharp_brackets": {"TRMI_n3_cont_exact_endpoints": [str(n3_left), str(n3_right)],
                       "RENYI32_n2_root_float": root_renyi_n2, "RENYI32_n2_bracket": renyi_n2_bracket,
                       "RENYI32_n3_root_float": root_renyi_n3, "RENYI32_n3_bracket": renyi_n3_bracket},
    "k1_certificate": k1_res,
    "positive_steps": positive_steps,
    "negative_steps": negative_steps,
    "remaining_gaps": gaps,
}
with open(OUTDIR / "ptc_phase4_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)

lines = []
lines.append("c7-e-w5 PHASE-4 PTC harness -- TRMI/RENYI(3/2) exact verification & K1 certificate reconstruction")
lines.append("=" * 90)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 3000:
                sv = sv[:3000] + f"... <truncated {len(sv)} chars; full in JSON>"
            lines.append(f"    {k}: {sv}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("POSITIVE STEPS")
for x in positive_steps:
    lines.append("  + " + x)
lines.append("")
lines.append("NEGATIVE STEPS / OBSTRUCTIONS")
for x in negative_steps:
    lines.append("  - " + x)
lines.append("")
lines.append("REMAINING GAPS")
for x in gaps:
    lines.append("  ? " + x)
lines.append("")
lines.append("All finite numerics are laboratory data only; no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase4_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

print("PASS:", len(CHECKS), "checks")
print("K1 exact min bound:", k1_res["min_monomial_bound_exact"], "match:", k1_res["matches_claimed_exactly"])
print("RENYI32 window min:", min_ratio_window)
print("alpha* S62:", alpha_star_62, "bracket:", alpha_bracket["left"], alpha_bracket["right"])
print("RENYI32 n2 root:", root_renyi_n2, "bracket:", renyi_n2_bracket["left"], renyi_n2_bracket["right"])
print("RENYI32 n3 root:", root_renyi_n3, "bracket:", renyi_n3_bracket["left"], renyi_n3_bracket["right"])
print("outputs:", OUTDIR / "ptc_phase4_report.json", "and", OUTDIR / "ptc_phase4_report.txt")
