#!/usr/bin/env python3
"""Phase 22 (c7-e-w3): collision moments, variance, and -ln truncation lower bounds.

For C_i in [1/3,1], z_i=1-E C_i, -ln x >= sum_{k=1}^K (1-x)^k/k.
B1=sum z_i - target (linear, fails at H)
B2=sum(z_i+z_i^2/2)-target (valid lower bound for R_J; min H +.04705)
K2=sum(z_i + (Var(C_i)+z_i^2)/2)-target = B2 + 1/2 sum Var(C_i)
   = sum[z_i + 1/2 E((1-C_i)^2)] - target <= R2 (NOT necessarily <= R_J:
   S62 K2=.250644 > R_J=.210745). Variance-expanded bound is for R2 only.
Also exact R_J, EC_i, EC_i^2, Var, E[(1-C)^k], pairwise Cov.
Outputs outputs/01_moment_bounds.json.
"""
import ast
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"


def mat(s):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0; M[i, (i + 1) % 7] = s; M[i, (i - 1) % 7] = s
    return M


def tensor_W(s, n):
    W = np.array([[1.0]])
    M = mat(s)
    for _ in range(n):
        W = np.kron(W, M)
    return W


def adj_mat(n):
    A1 = mat(1.0) - np.eye(7)
    A = np.zeros((7 ** n, 7 ** n))
    for ax in range(n):
        term = np.array([[1.0]])
        for j in range(n):
            term = np.kron(term, A1 if j == ax else np.ones((7, 7)))
        A += term
    return A


def analyze(name, p, s, n):
    p = np.asarray(p, dtype=float); p /= p.sum()
    W = tensor_W(s, n); A = adj_mat(n)
    m = float(p @ (W @ p))
    Ea = float(p @ ((A * W) @ p)) / m
    ln1s = math.log(1.0 / s)
    target = Ea * ln1s
    N = 7 ** n
    EC = np.zeros(n); EC2 = np.zeros(n); EC3 = np.zeros(n)
    Em1 = np.zeros((n, 5))  # E[(1-C)^k], k=1..4
    Enegln_ci = np.zeros(n)
    Cov = np.zeros((n, n))
    # arrays per x
    for x in range(N):
        px = p[x]
        if px <= 1e-16:
            continue
        K = (p * W[x, :]) / m
        if K.sum() <= 0:
            continue
        K3 = K.reshape((Q,) * n)
        # prefix masses and C arrays
        masses = []
        for i in range(n + 1):
            axes = tuple(range(i, n))
            mm = K3.sum(axis=axes) if axes else K3
            masses.append(np.asarray(mm).reshape(7 ** i))
        C = []
        for i in range(n):
            mi = masses[i]; mi1 = masses[i + 1].reshape(7 ** i, Q)
            ci = np.zeros(7 ** i)
            for pre in range(7 ** i):
                if mi[pre] > 1e-300:
                    qv = mi1[pre] / mi[pre]
                    ci[pre] = float(np.sum(qv * qv))
            C.append(ci)
        # enumerate y with K>0
        nz = np.where(K > 1e-18)[0]
        for yidx in nz:
            ky = float(K[yidx])
            digits = [(int(yidx) // (7 ** (n - 1 - t))) % 7 for t in range(n)]
            cv = []
            for i in range(n):
                pre = 0
                for t in range(i):
                    pre = pre * 7 + digits[t]
                cval = C[i][pre]
                cv.append(cval)
                EC[i] += px * ky * cval
                EC2[i] += px * ky * cval * cval
                EC3[i] += px * ky * cval ** 3
                yv = 1.0 - cval
                pw = 1.0
                for k in range(1, 5):
                    pw *= yv
                    Em1[i, k - 1] += px * ky * pw
                if cval > 0:
                    Enegln_ci[i] += px * ky * (-math.log(cval))
            for i in range(n):
                for j in range(i, n):
                    Cov[i, j] += px * ky * cv[i] * cv[j]
    Var = EC2 - EC * EC
    for i in range(n):
        for j in range(i, n):
            Cov[i, j] -= EC[i] * EC[j]
            if i != j:
                Cov[j, i] = Cov[i, j]
    z = 1.0 - EC
    R1 = float(np.sum(z) - target)
    B2 = float(np.sum(z + 0.5 * z * z) - target)
    halfvar = 0.5 * float(np.sum(Var))
    K2 = B2 + halfvar  # == sum E[(1-C)+(1-C)^2/2] - target
    # truncated using raw E[(1-C)^k]
    terms = [float(np.sum(Em1[:, k - 1]) / k for k in range(1, 5))] if False else None
    trunc = {}
    ssum = 0.0
    for k in range(1, 5):
        ssum += float(np.sum(Em1[:, k - 1])) / k
        trunc[k] = ssum - target
    RJ = float(np.sum(-np.log(EC)) - target)
    Eneg = float(np.sum(Enegln_ci))
    R2 = Eneg - target
    return dict(name=name, n=n, s=s, target=target, m=m, Ea=Ea, Lambda=Ea / n,
                EC=EC.tolist(), EC2=EC2.tolist(), Var=Var.tolist(),
                Em1={str(k): Em1[:, k - 1].tolist() for k in range(1, 5)},
                Cov=Cov.tolist(), Enegln_ci=Enegln_ci.tolist(),
                R1=R1, B2=B2, K2=K2, R_J=RJ, R2=R2,
                R_J_minus_K2=RJ - K2, K2_le_R2=bool(K2 <= R2 + 1e-12),
                K2_le_RJ=bool(K2 <= RJ + 1e-12), B2_le_RJ=bool(B2 <= RJ + 1e-12),
                trunc={str(k): v for k, v in trunc.items()},
                halfvar=halfvar, sumz=float(np.sum(z)),
                B2_minus_halfvar_B2=B2)


# candidates
su = U1; den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], dtype=float); p2 /= p2.sum()
p2_6 = np.array([r for r in n2rows if abs(r["s"] - 0.6) < 1e-12][0]["p"], dtype=float); p2_6 /= p2_6.sum()
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0
tree = ast.parse(LOW.read_text()); vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / 623985576.0
W3_6 = tensor_W(0.6, 3); pS = {}
for nm in ["S62", "S65"]:
    supp = vals[nm]; k = len(supp); WS = W3_6[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    pp = np.zeros(343); pp[supp] = sol[:k]; pS[nm] = pp

cases = [
    ("p1_n1", p1, U1, 1), ("p2_n2", p2, U1, 2), ("p1^2_n2", np.kron(p1, p1), U1, 2),
    ("p1^3_n3", np.kron(np.kron(p1, p1), p1), U1, 3),
    ("p1xp2_n3", np.kron(p1, p2), U1, 3), ("H_n3", pH, U1, 3),
    ("uniform_n1", np.ones(7) / 7, U1, 1), ("uniform_n2", np.ones(49) / 49, U1, 2),
    ("uniform_n3", np.ones(343) / 343, U1, 3),
    ("S62_n3_s.6", pS["S62"], 0.6, 3), ("S65_n3_s.6", pS["S65"], 0.6, 3),
    ("pstar_n3_s.6", pstar, 0.6, 3), ("S20_n2_s.6", p2_6, 0.6, 2),
    ("H_s.6_n3", pH, 0.6, 3),
]
rows = []
for nm, p, s, n in cases:
    r = analyze(nm, p, s, n)
    rows.append(r)
    print("%-16s n%d RJ %+.6f B1 %+.6f B2 %+.6f K2 %+.6f R2 %+.6f |z| %.6f halfvar %.6f %s" % (
        nm, n, r["R_J"], r["R1"], r["B2"], r["K2"], r["R2"], r["sumz"], r["halfvar"],
        "EC=" + str([round(v, 6) for v in r["EC"]])))
# HxH via additivity/double copies of H moments
H = [r for r in rows if r["name"] == "H_n3"][0]
HxH = dict(name="HxH_n6", n=6, s=U1, target=2 * H["target"], R_J=2 * H["R_J"],
           R1=2 * H["R1"], B2=2 * H["B2"], K2=2 * H["K2"], R2=2 * H["R2"],
           sumz=2 * H["sumz"], halfvar=2 * H["halfvar"],
           note="exact tensor/direct-sum copy of H moments; each level group duplicates")
rows.append(HxH)
out = dict(rows=rows,
           min_RJ=min((r for r in rows), key=lambda r: r["R_J"]),
           min_B2=min((r for r in rows), key=lambda r: r["B2"]),
           min_K2=min((r for r in rows), key=lambda r: r["K2"]),
           definitions=dict(B1="sum z_i - target, z_i=1-E C_i",
                            B2="sum(z_i+z_i^2/2)-target, z_i=1-E C_i; valid lower bound for R_J because -ln(1-z)>=z+z^2/2",
                            K2="sum E[(1-C)+(1-C)^2/2]-target = B2 + 1/2 sum Var(C_i); valid lower bound for R2 (E[-ln C_i]), NOT for R_J in general (S62 .250644 > R_J .210745; p2 .265648 > .234697; p* .301609 > .252734); at H Var=0 so K2=B2",
                            R1="linear only = B1; fails H -.037884",
                            truncK="sum_i sum_{k<=K} E[(1-C_i)^k]/k - target <= R_J"))
with open(OUT / "01_moment_bounds.json", "w") as f:
    json.dump(out, f, indent=1)
print("min RJ", out["min_RJ"]["name"], out["min_RJ"]["R_J"])
print("min B2", out["min_B2"]["name"], out["min_B2"]["B2"])
print("min K2", out["min_K2"]["name"], out["min_K2"]["K2"])
print("H moments EC", H["EC"], "Var", H["Var"], "Em1", H["Em1"], "trunc", H["trunc"])
