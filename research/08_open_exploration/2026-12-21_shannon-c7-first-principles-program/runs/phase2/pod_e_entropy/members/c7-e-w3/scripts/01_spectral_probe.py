#!/usr/bin/env python3
"""Phase 2 (c7-e-w3): spectral probe of the p-reversible kernel K for TRMI.

For every candidate p (phase-0 n=1 exact weights, n=2 exact weights, n=3 p*,
S62/S65 local KKT, n=2 crystals) we build
  K_xy = p_y W_s^{ox n}(x,y)/m,  M = D^{1/2} K D^{-1/2} (symmetric),
and test exact spectral identities and candidate inequalities.

No Theta bound; lab data and exact algebraic identities only.
"""
import ast
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W1 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs"
W4 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4/outputs"
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"

Q = 7
S = 0.6
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def mat(q, off):
    M = np.zeros((q, q))
    for i in range(q):
        M[i, i] = 1.0
        M[i, (i + 1) % q] = off
        M[i, (i - 1) % q] = off
    return M


def W_tensor(d, s):
    W = np.array([[1.0]])
    for _ in range(d):
        W = np.kron(W, mat(Q, s))
    return W


def analyze(name, p, s, d, W=None):
    if W is None:
        W = W_tensor(d, s)
    idx = np.where(p > 1e-14)[0]
    ps = p[idx]
    k = len(idx)
    m = float(p @ (W @ p))
    K = (W[np.ix_(idx, idx)] * ps[None, :]) / m
    sq = np.sqrt(ps)
    M = (sq[:, None] * K) / sq[None, :]
    M = (M + M.T) / 2.0
    ev, evec = np.linalg.eigh(M)
    const = sq / np.linalg.norm(sq)
    ov = np.abs(evec.T @ const) ** 2
    const_idx = int(np.argmax(ov))
    # eigenvalue of the stationary eigenvector and the other eigenvalues
    lam_const = float(ev[const_idx])
    rest = np.delete(ev, const_idx)
    lam_max_rest = float(rest.max()) if len(rest) else float("nan")
    lam_min_rest = float(rest.min()) if len(rest) else float("nan")
    ones = [float(x) for x in ev if x > 1.0 - 1e-8]
    below = [float(x) for x in ev if x <= 1.0 - 1e-8]
    lam_max_below1 = max(below) if below else float("nan")
    H = float(-np.sum(ps * np.log(ps)))
    L = -math.log(m)
    nd = H - L                      # n * Delta_n
    Delta = nd / d
    # lambda (overlap) via exact formula from q: E[a]
    A = np.zeros_like(W)
    mask = W > 0
    A[mask] = np.log(W[mask]) / math.log(s) if s != 1.0 else 0.0
    Ea = float(p @ ((W * A) @ p)) / m
    Lambda = Ea / d
    Qj = ps[:, None] * K
    nz = Qj > 0
    Iq = float(np.sum(Qj[nz] * np.log(Qj[nz] / (ps[:, None] * ps[None, :])[nz])))
    qx = float(np.sum(ps * np.diag(K)))
    # identities
    trK = float(np.sum(np.diag(K)))
    trM = float(np.sum(ev))
    trM2 = float(np.sum(ev ** 2))
    chi2 = trM2 - 1.0
    ln1p = math.log(1.0 + chi2) if chi2 > 0 else float("nan")
    sum_d2 = float(np.sum(np.diag(K) ** 2))
    # Schur-Horn: H(p) >= H(pi), pi_j = m lambda_j
    pi = m * ev
    Hpi = float(-np.sum(pi[pi > 0] * np.log(pi[pi > 0])))
    rec = dict(
        name=name, d=d, s=s, k=k, m=m, H=H, L=L, Delta=Delta, nDelta=nd,
        Lambda=Lambda, Iq=Iq, qx=qx,
        TRMI_ratio=nd / Iq if Iq > 0 else None,
        Delta_over_Iq_per_n=Delta / (Iq / d) if Iq > 0 else None,
        chi2=chi2, ln1pchi2=ln1p,
        ratio_nDelta_over_ln1pchi2=(nd / ln1p) if (ln1p == ln1p and ln1p > 0) else None,
        Hpi=Hpi, schur_horn_bound=Hpi - L,
        schur_horn_slack=nd - (Hpi - L),
        id_traceK_equals_inv_m=trK - 1.0 / m,
        id_traceM_equals_inv_m=trM - 1.0 / m,
        id_traceM2_minus_qx_over_m=trM2 - qx / m,
        id_sum_d2_equals_qx_over_m=sum_d2 - qx / m,
        lam_const=lam_const,
        lam_max_rest=lam_max_rest,
        lam_min_rest=lam_min_rest,
        spectral_gap=1.0 - lam_max_below1 if lam_max_below1 == lam_max_below1 else None,
        num_eigenvalues_equal_1=len(ones),
        lam_max_below_1=lam_max_below1,
        num_eigs_k=k,
        ev=[float(x) for x in np.sort(ev)[::-1]],
    )
    return rec


records = []

# ---- n=1 exact global minimizers (phase-0 w4 weights) ----
with open(W4 / "n1_exact.json") as f:
    n1 = json.load(f)
for v in n1["results"]:
    mm = v["minimizers"][0]
    p = np.zeros(7)
    for i, w in zip(mm["support"], mm["weights_float"]):
        p[i] = w
    records.append(analyze(f"n1_s{v['s_float']:.3f}", p, v["s_float"], 1))

# ---- n=2 exact KKT rows (phase-0 w4) ----
with open(W4 / "n2_exact.json") as f:
    n2 = json.load(f)
for v in n2["results"]:
    p = np.zeros(49)
    for i, w in zip(v["support"], v["weights_float"]):
        p[i] = w
    records.append(analyze(f"n2_{v['name']}", p, v["s_float"], 2))

# ---- n=3 p*, S62, S65 (supports and weights from prior exact checker) ----
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
W3 = W_tensor(3, S)
D = 623985576
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / D
records.append(analyze("n3_pstar", pstar, S, 3, W3))
for nm in ["S62", "S65"]:
    supp = vals[nm]
    k = len(supp)
    WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343)
    p[supp] = sol[:k]
    records.append(analyze(f"n3_{nm}_localKKT", p, S, 3, W3))

# ---- n=2 crystals outside the window (certified global at s=.7,.8,.9,1) ----
with open(W4 / "alpha_n2.json") as f:
    al = json.load(f)
code = al["one_code_indices"]
pc = np.zeros(49)
pc[code] = 1.0 / len(code)
for sc in [0.7, 0.8, 0.9, 1.0]:
    records.append(analyze(f"n2_crystal_s{sc:.2f}", pc, sc, 2))

out = dict(
    identities={
        "trace_K_equals_1_over_m": "Tr K = sum_x K_xx = (1/m) sum_x p_x = 1/m",
        "trace_M2_ge_qx_over_m": "Tr M^2 = sum_ij p_i K_ij^2/p_j = sum_ij p_i p_j W_ij^2/m^2 >= sum_i p_i^2/m^2 = q_x/m (equality iff W is diagonal on supp p after weighting); in general chi2 = Tr M^2 - 1",
        "chi2_formula": "chi2(q||p x p) = sum_{j>=2} lambda_j^2 = Tr M^2 - 1",
        "schur_horn": "diagonal d_x=K_xx is majorised by eigenvalues lambda; phi=-t ln t concave => n Delta = m sum phi(d_x) >= m sum phi(lambda_j) = H(pi)-L",
        "Iq_vs_chi2": "I_q = D(q||p x p) <= ln(1+chi2) (standard)",
        "sufficient_spectral_TRMI": "if n Delta >= (1/8) ln(1+chi2), then TRMI(1/8) follows since I_q<=ln(1+chi2)",
    },
    records=records,
)
with open(OUT / "01_spectral_probe.json", "w") as f:
    json.dump(out, f, indent=1)

print("name                     k     m        nDelta   Iq      TRMIrat  chi2    nd/ln1p  SHbound  gap")
for r in records:
    print("%-24s %2d  %.6f  %.5f  %.5f  %s  %.4f  %s  %.5f  %s" % (
        r["name"], r["k"], r["m"], r["nDelta"], r["Iq"],
        ("%.5f" % r["TRMI_ratio"]) if r["TRMI_ratio"] is not None else "  nan",
        r["chi2"],
        ("%.5f" % r["ratio_nDelta_over_ln1pchi2"]) if r["ratio_nDelta_over_ln1pchi2"] is not None else "  nan",
        r["schur_horn_bound"],
        ("%.5f" % r["spectral_gap"]) if r["spectral_gap"] is not None else " nan"))
print("\nmax |traceK-1/m|", max(abs(r["id_traceK_equals_inv_m"]) for r in records))
print("min (TrM2 - qx/m):", min(r["id_traceM2_minus_qx_over_m"] for r in records))
print("max |sumd2-qx/m|", max(abs(r["id_sum_d2_equals_qx_over_m"]) for r in records))
print("min TRMI ratio among non-crystal:", min(r["TRMI_ratio"] for r in records if "crystal" not in r["name"]))
print("S62 nd/ln1pchi2:", [r["ratio_nDelta_over_ln1pchi2"] for r in records if r["name"] == "n3_S62_localKKT"])
