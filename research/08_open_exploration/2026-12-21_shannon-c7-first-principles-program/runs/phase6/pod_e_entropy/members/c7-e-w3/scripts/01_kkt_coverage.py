#!/usr/bin/env python3
"""Phase 6 (c7-e-w3): boundary-KKT support identities and off-support coverage.

For a KKT point p with support S, W_SS p_S=m1_S, p_S>0, and (Wp)_z>=m outside S:
  (1) (1+2s)^n = 1^T W p = m|S| + sum_{z notin S} (Wp)_z >= m|S| + m|S^c| = m 7^n
      => m <= m_unif := ((1+2s)/7)^n  (strict for boundary KKT).
  (2) p_y<=m on S => |S| >= 1/m >= (7/(1+2s))^n.
  (3) p_y<=m and (Wp)_z>=m for z outside S => necessary coverage
      cov(z):=sum_{y in S} W_zy >= 1  for every z outside S.
      With r_y=p_y/m<=1, sum_{y in S} W_zy r_y >= 1 (normalized coverage).
  (4) independent-pair support-stationary example S={0,2}, p=(1/2,1/2), m=1/2
      violates coverage (cov=0.6<1) and fails TRMI badly; this isolates what
      off-support coverage adds.

Outputs outputs/01_kkt_coverage.json.
"""
import ast
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
W1S = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"
sys.path.insert(0, str(W1S))
from entropy_lib import tensor_W, features
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
Q = 7


def mat(s):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = s
        M[i, (i - 1) % Q] = s
    return M


def coverage_stats(p, s, n, m=None, W=None, supp=None):
    if W is None:
        W = tensor_W(s, n)
    if m is None:
        m = float(p @ (W @ p))
    if supp is None:
        supp = np.where(p > 1e-12)[0]
    S = set(int(i) for i in supp)
    N = Q ** n
    outside = [z for z in range(N) if z not in S]
    m_unif = ((1.0 + 2.0 * s) / 7.0) ** n
    lb = (7.0 / (1.0 + 2.0 * s)) ** n
    # W_zy coverage, but only need columns S.  W is dense tensor; use rows outside.
    if outside:
        cov_vals = []
        off_vals = []
        for z in outside:
            cov = float(np.sum(W[z, list(S)]))
            cov_vals.append(cov)
            off_vals.append(float((W[z] @ p) / m))
        cov_min = min(cov_vals)
        off_min = min(off_vals)
        n_cov_fail = int(sum(1 for c in cov_vals if c < 1.0 - 1e-10))
        n_slack_fail = int(sum(1 for c in off_vals if c < 1.0 - 1e-10))
    else:
        cov_min = None
        off_min = None
        n_cov_fail = 0
        n_slack_fail = 0
    return dict(m=m, support_size=len(S), m_unif=m_unif, m_over_m_unif=m / m_unif,
                support_lb=lb, support_minus_lb=len(S) - lb,
                coverage_min=cov_min, normalized_slack_min=off_min,
                n_coverage_fail=n_cov_fail, n_slack_fail=n_slack_fail)


# ---------------- independent-pair contrast ----------------
s = 0.6
p_ip = np.zeros(7)
p_ip[[0, 2]] = 0.5
W1 = mat(s)
m_ip = float(p_ip @ W1 @ p_ip)
cs = coverage_stats(p_ip, s, 1, m=m_ip, W=W1)
H = float(-np.sum(p_ip[p_ip > 0] * np.log(p_ip[p_ip > 0])))
Delta = H + math.log(m_ip)
Iq = -math.log(m_ip)  # q is diagonal on 2-point support with prob 1/2 each: I_q=H(q||p x p)=ln2
Wt = mat(s ** 1.5)
E15 = float(p_ip @ Wt @ p_ip)
D15 = 2.0 * math.log(E15 / (m_ip ** 1.5))
independent_pair = dict(s=s, support=[0, 2], p=[0.5, 0.5], m=m_ip, H=H, Delta=Delta,
                        Iq=Iq, TRMI_ratio=Delta / Iq,
                        D15=D15, RENYI15_ratio=8 * Delta / D15,
                        coverage=cs)

# ---------------- n=1 exhaustive KKT coverage ----------------
def n1_scan(s):
    W = mat(s)
    rows = []
    for mask in range(1, 1 << Q):
        supp = [i for i in range(Q) if (mask >> i) & 1]
        k = len(supp)
        A = np.zeros((k + 1, k + 1))
        b = np.zeros(k + 1)
        A[:k, :k] = W[np.ix_(supp, supp)]
        A[:k, k] = -1.0
        A[k, :k] = 1.0
        b[k] = 1.0
        try:
            sol = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:
            continue
        pS = sol[:k]
        m = sol[k]
        if np.min(pS) < -1e-10 or m <= 0:
            continue
        p = np.zeros(Q)
        p[supp] = pS
        g = W @ p
        if np.min(g - m) < -1e-9:
            continue
        cs = coverage_stats(p, s, 1, m=m, W=W, supp=supp)
        f = features(p, s, 1)
        cs.update(mask=mask, support=supp, TRMI_ratio=f["Delta"] / f["Iq"])
        rows.append(cs)
    return dict(s=s, n=len(rows),
                min_m_over_m_unif=min(r["m_over_m_unif"] for r in rows),
                min_coverage_min=min([r["coverage_min"] for r in rows if r["coverage_min"] is not None] or [float("inf")]),
                max_m_over_m_unif=max(r["m_over_m_unif"] for r in rows),
                min_TRMI_ratio=min(r["TRMI_ratio"] for r in rows),
                n_coverage_fail=sum(r["n_coverage_fail"] for r in rows),
                n_slack_fail=sum(r["n_slack_fail"] for r in rows),
                rows=rows)


n1 = []
for s in [0.5549581320873712, 0.56, 0.58, 0.6]:
    rec = n1_scan(s)
    n1.append(rec)
    print("n=1 s=%.4f n=%d min m/m_unif=%.6f max=%.6f min cov=%.5f minTRMI=%.5f covfail=%d slackfail=%d" % (
        s, rec["n"], rec["min_m_over_m_unif"], rec["max_m_over_m_unif"], rec["min_coverage_min"],
        rec["min_TRMI_ratio"], rec["n_coverage_fail"], rec["n_slack_fail"]), flush=True)

# ---------------- n=2,n=3 same scan as phase5, now with coverage diagnostics ----------------
def kkt_scan(n, s, nrand, nsparse, seed, iters=4000):
    rng = np.random.default_rng(seed)
    W = tensor_W(s, n)
    N = 7 ** n
    starts = [rng.dirichlet(np.ones(N)) for _ in range(nrand)]
    for _ in range(nsparse):
        k = int(rng.integers(5, min(N, 250)))
        idx = rng.choice(N, size=k, replace=False)
        v = np.zeros(N)
        v[idx] = rng.dirichlet(np.ones(k))
        starts.append(v)
    res = {}
    for p0 in starts:
        p, _ = projected_gradient(W, p0, iters=iters)
        Sp, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-8 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, Sp)
        key = tuple(Sp)
        if key not in res or m < res[key]["m"]:
            res[key] = dict(m=float(m), p=pf, S=Sp, eig=float(lam[0]))
    rows = []
    for d in res.values():
        cs = coverage_stats(d["p"], s, n, m=d["m"], W=W, supp=d["S"])
        f = features(d["p"], s, n)
        cs.update(support_size=len(d["S"]), eig_tan_min=d["eig"], TRMI_ratio=n * f["Delta"] / f["Iq"],
                  RENYI15_ratio=None)
        rows.append(cs)
    # RENYI ratio separately only if desired (not needed for coverage); compute from features H/m via W_t skipped for speed
    return dict(n=n, s=s, n_KKT=len(rows),
                min_m_over_m_unif=min(r["m_over_m_unif"] for r in rows),
                max_m_over_m_unif=max(r["m_over_m_unif"] for r in rows),
                min_support_minus_lb=min(r["support_minus_lb"] for r in rows),
                min_coverage_min=min([r["coverage_min"] for r in rows if r["coverage_min"] is not None] or [float("inf")]),
                min_normalized_slack=min([r["normalized_slack_min"] for r in rows if r["normalized_slack_min"] is not None] or [float("inf")]),
                n_coverage_fail=sum(r["n_coverage_fail"] for r in rows),
                n_slack_fail=sum(r["n_slack_fail"] for r in rows),
                min_TRMI_ratio=min(r["TRMI_ratio"] for r in rows),
                rows=rows)


kkt = []
for n, s, nr, ns, seed in [(2, 0.6, 100, 160, 101), (3, 0.6, 25, 45, 202)]:
    t0 = time.time()
    rec = kkt_scan(n, s, nr, ns, seed)
    rec["wall_seconds"] = round(time.time() - t0, 2)
    kkt.append(rec)
    print("n=%d KKT=%d m/m_unif min %.6f max %.6f min support-lb %.4f min cov %.5f min normslack %.5f covfail %d slackfail %d minTRMI %.6f wall %.1fs" % (
        n, rec["n_KKT"], rec["min_m_over_m_unif"], rec["max_m_over_m_unif"], rec["min_support_minus_lb"],
        rec["min_coverage_min"], rec["min_normalized_slack"], rec["n_coverage_fail"], rec["n_slack_fail"],
        rec["min_TRMI_ratio"], rec["wall_seconds"]), flush=True)

# ---------------- selected phase-0 exact points (n1 branch, n2 S20, n3 p*, S62, S65) ----------------
def tensor_p_point(name, p, n, s):
    cs = coverage_stats(p, s, n)
    f = features(p, s, n)
    cs.update(name=name, support_size=int(cs["support_size"]), Delta=f["Delta"], Lambda=f["Lambda"],
              qx=f["qx"], Iq=f["Iq"], TRMI_ratio=n * f["Delta"] / f["Iq"])
    return cs


selected = []
# n1 branch A support {0,1,2,3,5}
su = 0.6
den = 5 - su - su * su
a = 1 / den; b = (1 - su) / den; c = (1 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
selected.append(tensor_p_point("n1_branch_A", p1, 1, 0.6))
# n2 S20 from phase0 w1 n2_minimizers
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
row = [r for r in n2rows if abs(r["s"] - 0.6) < 1e-12][0]
p2 = np.array(row["p"]); p2 /= p2.sum()
selected.append(tensor_p_point("n2_S20_phase0", p2, 2, 0.6))
# n3 p*, S62, S65
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
D = 623985576
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / D
selected.append(tensor_p_point("n3_pstar", pstar, 3, 0.6))
for nm in ["S62", "S65"]:
    supp = vals[nm]
    k = len(supp)
    W3 = tensor_W(0.6, 3)
    WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343); p[supp] = sol[:k]
    selected.append(tensor_p_point(f"n3_{nm}", p, 3, 0.6))

for r in selected:
    print("selected", r["name"], "k", r["support_size"], "m/m_unif %.6f" % r["m_over_m_unif"],
          "support-lb %.3f" % r["support_minus_lb"], "cov_min", r["coverage_min"], "normslack", r["normalized_slack_min"],
          "TRMI %.6f" % r["TRMI_ratio"])

identities = dict(
    offsupport_sum="(1+2s)^n = m|S| + sum_{z notin S}(Wp)_z",
    m_upper="m <= m_unif=((1+2s)/7)^n, strict for boundary KKT",
    support_lower="|S| >= 1/m >= (7/(1+2s))^n",
    coverage="for every z notin S: sum_{y in S} s^{a(z,y)} >= 1; equivalently sum_{y in S} W_zy r_y>=1 with r_y=p_y/m<=1",
    independent_pair="S={a,b} nonadjacent, W_SS=I2, p=(1/2,1/2), m=1/2: Delta=0, I_q=ln2, TRMI fails; coverage cov=s=.6<1 and slack (Wp)_z/m=.6<1",
    independent_pair_example=independent_pair,
)
out = dict(identities=identities, n1=n1, kkt_n2_n3=kkt, selected_points=selected)
with open(OUT / "01_kkt_coverage.json", "w") as f:
    json.dump(out, f, indent=1)
