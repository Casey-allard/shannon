"""Phase-1 adversarial independent verification for TRMI / EOH.

Fresh implementation (does not import phase0 code):
  * builds W_s^{tensor n} neighbours directly;
  * n=1: exhaustively enumerates all 127 supports, solves exact rational KKT
    systems, and independently finds the global minimizer at s=3/5;
  * n=2: solves exact rational KKT on the support of the S20 candidate at
    s=3/5 and at 14/25, 29/50, 5/8, 13/20; checks positivity/off-support slack;
  * n=3: verifies the saved p* exactly from the prior checkpoint raw integers,
    and independently solves exact KKT for the local KKT witnesses S62/S65
    parsed from W6_C1.md;
  * evaluates Delta, Lambda, I_q, TRMI ratio and EOH ratio with 60-digit
    Decimal logarithms; exact rational KKT certificates are checked with
    fractions.Fraction.
All values are finite-n laboratory data; no Theta claim.
"""
import ast, json, math, os, re, itertools
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

getcontext().prec = 70
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[6]  # member/scripts -> project root is checked below
def find_root(p):
    for par in [p] + list(p.parents):
        if (par / "PLAN.md").exists() and (par / "research").exists():
            return par
    raise RuntimeError("root not found")
ROOT = find_root(HERE)
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
PHASE0 = ROOT / "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members"

def dln_frac(q):
    q = F(q)
    return Decimal(q.numerator).ln() - Decimal(q.denominator).ln()

def words(n):
    return [tuple((idx // (7 ** (n - 1 - t))) % 7 for t in range(n)) for idx in range(7 ** n)]

def neighbors(n):
    """For each state index, list (neighbor_index, a=# adjacent coordinates)."""
    N = 7 ** n
    ws = words(n)
    idx_of = {w: i for i, w in enumerate(ws)}
    nbr = []
    for x in ws:
        row = []
        for ds in itertools.product((-1, 0, 1), repeat=n):
            y = tuple((x[t] + ds[t]) % 7 for t in range(n))
            a = sum(1 for d in ds if d != 0)
            row.append((idx_of[y], a))
        nbr.append(row)
    return ws, idx_of, nbr

def solve_linear(A, b):
    """Exact Fraction Gaussian elimination, returns solution list or None."""
    k = len(A)
    M = [list(A[i]) + [b[i]] for i in range(k)]
    for col in range(k):
        piv = None
        for r in range(col, k):
            if M[r][col] != 0:
                piv = r; break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        # normalize pivot row
        M[col] = [v / pv for v in M[col]]
        for r in range(k):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                Mr = M[r]; Mc = M[col]
                for c in range(col, k + 1):
                    Mr[c] -= fac * Mc[c]
    return [M[i][k] for i in range(k)]

def kkt_solve(n, s, support, nbr):
    """Exact rational KKT solution on a fixed support.  Returns p dict, m or None."""
    k = len(support); pos = {x: t for t, x in enumerate(support)}
    # W_SS entries
    A = [[F(0)] * (k + 1) for _ in range(k + 1)]
    b = [F(0)] * (k + 1)
    for r, x in enumerate(support):
        for y, a in nbr[x]:
            if y in pos:
                A[r][pos[y]] += s ** a
        A[r][k] = F(-1)
    for c in range(k):
        A[k][c] = F(1)
    b[k] = F(1)
    sol = solve_linear(A, b)
    if sol is None:
        return None
    pvals = sol[:k]; m = sol[k]
    if any(v <= 0 for v in pvals):
        return None
    # off-support slack (only positive-weight neighbours matter; zero neighbours have slack -m)
    # Full Wp_x for all states: need all y in support with W_xy>0.
    supp_map = {support[t]: pvals[t] for t in range(k)}
    # compute Wp for all states using support membership
    N = len(nbr)
    off_min = None; on_res = F(0)
    # build a reverse lookup of support in row form: for each x, sum over y in support
    # using neighbor list of x
    for x in range(N):
        val = F(0)
        for y, a in nbr[x]:
            if y in supp_map:
                val += (s ** a) * supp_map[y]
        if x in supp_map:
            resid = abs(val - m)
            if resid > on_res: on_res = resid
        else:
            slack = val - m
            if off_min is None or slack < off_min: off_min = slack
    return {"p": {support[t]: pvals[t] for t in range(k)}, "m": m,
            "on_support_max_residual": on_res, "min_off_support_slack": off_min,
            "positive": True}

def stats(n, s, p, nbr, do_second_order=False):
    """Exact rational E, C1 etc and high-precision entropy ratios."""
    N = len(nbr); s = F(s)
    supp = sorted(p); supp_map = {x: p[x] for x in supp}
    m = sum(p[x] * p[y] * (s ** a) for x in supp for y, a in nbr[x] if y in supp_map)
    # rational moments
    E = sum(p[x] * p[y] * (s ** a) * a for x in supp for y, a in nbr[x] if y in supp_map) / m
    E2 = sum(p[x] * p[y] * (s ** a) * a * a for x in supp for y, a in nbr[x] if y in supp_map) / m
    VarA = E2 - E * E
    h = {x: sum(p[y] * (s ** a) * a for y, a in nbr[x] if y in supp_map) / m for x in supp}
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in supp)
    Vr = sum(p[x] * p[y] * (s ** a) * (a - h[x] - h[y] + E) ** 2
             for x in supp for y, a in nbr[x] if y in supp_map) / m
    C1 = 2 * Vh + E - Vr
    Theta = 2 * Vh - (VarA - E)
    # high precision logs
    Hp = -sum((Decimal(v.numerator) / Decimal(v.denominator)) * dln_frac(v) for v in p.values())
    lnm = dln_frac(m)
    Delta = (Hp + lnm) / Decimal(n)
    Lam = Decimal(E.numerator) / Decimal(E.denominator) / Decimal(n)
    lns = dln_frac(s)
    I = Decimal(n) * Lam * lns - lnm
    # direct H(q) check
    qsum = F(0); Hq = Decimal(0)
    for x in supp:
        for y, a in nbr[x]:
            if y in supp_map:
                q = p[x] * p[y] * (s ** a) / m
                qsum += q
                Hq -= (Decimal(q.numerator) / Decimal(q.denominator)) * dln_frac(q)
    I_direct = 2 * Hp - Hq
    ratio_trmi = (Decimal(n) * Delta) / I
    ratio_eoh = Delta / Lam.sqrt()
    out = {
        "n": n, "s": str(s), "support_size": len(supp),
        "m": str(m), "m_float": float(m),
        "E": str(E), "Lambda_str": str(E / n),
        "Lambda_float": float(Lam), "Delta_float": float(Delta),
        "H_float": float(Hp), "I_float": float(I),
        "I_direct_float": float(I_direct), "I_identity_abs_diff": float(abs(I - I_direct)),
        "Hq_float": float(Hq), "qsum_is_one": qsum == 1,
        "TRMI_ratio_Delta_over_I_over_n": float(ratio_trmi),
        "TRMI_margin_ratio_minus_1_8": float(ratio_trmi - Decimal(1) / Decimal(8)),
        "TRMI_holds": ratio_trmi >= Decimal(1) / Decimal(8),
        "EOH_ratio_Delta_over_sqrtLambda": float(ratio_eoh),
        "EOH_margin_ratio_minus_9_20": float(ratio_eoh - Decimal(9) / Decimal(20)),
        "EOH_holds": ratio_eoh >= Decimal(9) / Decimal(20),
        "C1": str(C1), "C1_float": float(C1), "Theta_float": float(Theta),
        "Vh_float": float(Vh), "VarA_float": float(VarA), "Vr_float": float(Vr),
    }
    if do_second_order:
        # floating eigenvalues on support (lab diagnostics)
        k = len(supp); S = supp
        Wss = np.zeros((k, k))
        for i, x in enumerate(S):
            for y, a in nbr[x]:
                if y in supp_map:
                    Wss[i, S.index(y)] = float(s ** a)
        lamW = float(np.linalg.eigvalsh(Wss).min())
        # tangent Hessian min eigenvalue W_SS restricted to sum-zero
        B = np.zeros((k, k - 1))
        for j in range(k - 1):
            B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
            B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
        lam_tan = float(np.linalg.eigvalsh(B.T @ Wss @ B).min())
        ps = np.array([float(p[x]) for x in S]); mf = float(m)
        Ssym = np.sqrt(ps)[:, None] * Wss * np.sqrt(ps)[None, :] / mf
        evK = np.linalg.eigvalsh(Ssym)
        out.update({"lam_min_W_on_support": lamW, "lam_min_W_tangent": lam_tan,
                    "lam_min_K_T": float(evK[0]) if k > 1 else None})
    return out

out = {"method": "fresh independent implementation; exact Fractions + 70-digit Decimal logs"}

# ---------- n=1 exhaustive exact global minimizer ----------
n = 1; ws, idx_of, nbr = neighbors(1)
n1_data = {}
for s in [F(14, 25), F(29, 50), F(3, 5), F(3, 5)]:
    pass
n1_cases = []
for s in [F(14, 25), F(29, 50), F(3, 5)]:
    best = None; n_kkt = 0
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            sol = kkt_solve(1, s, list(S), nbr)
            if sol is None: continue
            n_kkt += 1
            obj = sum(sol["p"][x] * sol["p"][y] * (s ** a) for x in sol["p"] for y, a in nbr[x] if y in sol["p"])
            if best is None or obj < best["m"]:
                best = {"S": list(S), "m": obj, "p": sol["p"], "off_min": sol["min_off_support_slack"]}
    st = stats(1, s, best["p"], nbr)
    st.update({"support": best["S"], "n_strict_kkt_candidates": n_kkt,
               "off_support_min_slack": str(best["off_min"])})
    n1_cases.append(st)
    print("n=1 s=%s global m=%s support=%s" % (s, best["m"], best["S"]), flush=True)
out["n1_exhaustive_exact"] = n1_cases

# ---------- n=2 exact KKT on supports from phase0 candidate lists ----------
n2_data = json.loads((PHASE0 / "c7-e-w1/outputs/n2_minimizers.json").read_text())
ws2, idx2, nbr2 = neighbors(2)
# map float s -> rational and locate entry
rat_map = {F(14, 25): "0.56", F(29, 50): "0.58", F(3, 5): "0.6", F(5, 8): "0.625", F(13, 20): "0.65"}
# note n2 list entries have s exactly 0.56 etc; use closest
n2_cases = []
for s in [F(14, 25), F(29, 50), F(5, 8), F(13, 20), F(3, 5)]:
    cand = min(n2_data, key=lambda e: abs(e["s"] - float(s)))
    support = cand["support"]
    sol = kkt_solve(2, s, support, nbr2)
    if sol is None:
        n2_cases.append({"n": 2, "s": str(s), "status": "no positive exact KKT on supplied support"})
        continue
    st = stats(2, s, sol["p"], nbr2)
    st.update({"support": support, "off_support_min_slack": str(sol["min_off_support_slack"]),
               "on_support_max_residual": str(sol["on_support_max_residual"])})
    n2_cases.append(st)
    print("n=2 s=%s m=%s supp=%d TRMIratio=%.8f EOHratio=%.8f" %
          (s, sol["m"], len(support), st["TRMI_ratio_Delta_over_I_over_n"], st["EOH_ratio_Delta_over_sqrtLambda"]), flush=True)
out["n2_exact_kkt"] = n2_cases

# ---------- n=3 saved p* (raw exact integers from prior checkpoint) ----------
ws3, idx3, nbr3 = neighbors(3)
prior = ROOT / "research/08_open_exploration/2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree = ast.parse(prior.read_text())
S87 = N87 = None
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id == "S87": S87 = ast.literal_eval(node.value)
        if node.targets[0].id == "N87": N87 = ast.literal_eval(node.value)
assert S87 is not None and N87 is not None and len(S87) == len(N87) == 87
Dcheck = sum(N87)
assert Dcheck == 623985576
pstar = {int(S87[i]): F(int(N87[i]), Dcheck) for i in range(87)}
assert sum(pstar.values()) == 1
# exact KKT check on saved p*
s = F(3, 5)
supp_map = pstar
mstar = sum(pstar[x] * pstar[y] * (s ** a) for x in supp_map for y, a in nbr3[x] if y in supp_map)
assert mstar == F(2218112, 77998197)
Wp = {}
for x in range(343):
    Wp[x] = sum((s ** a) * pstar[y] for y, a in nbr3[x] if y in supp_map)
on_res = max(abs(Wp[x] - mstar) for x in supp_map)
off_min = min(Wp[x] - mstar for x in range(343) if x not in supp_map)
assert on_res == 0 and off_min > 0 and off_min == F(1833619, 1949954925)
st3 = stats(3, s, pstar, nbr3, do_second_order=True)
st3.update({"support_size": 87, "m_check": str(mstar), "m_float": float(mstar),
            "on_support_max_residual": str(on_res), "min_off_support_slack": str(off_min),
            "note": "weights from raw exact checkpoint S87/N87; KKT residual/off-slack re-derived here"})
out["n3_pstar_exact"] = st3
print("n=3 p* m=%s Delta=%.12f Lambda=%.12f I=%.12f TRMIratio=%.8f EOHratio=%.8f" %
      (mstar, st3["Delta_float"], st3["Lambda_float"], st3["I_float"],
       st3["TRMI_ratio_Delta_over_I_over_n"], st3["EOH_ratio_Delta_over_sqrtLambda"]), flush=True)

# ---------- n=3 local KKT witnesses S62/S65 parsed from W6_C1.md ----------
w6 = (ROOT / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62 = json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`', w6, re.S).group(1))
S65 = json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`', w6, re.S).group(1))
kkt_cases = []
for name, S in [("S62", S62), ("S65", S65)]:
    sol = kkt_solve(3, s, S, nbr3)
    assert sol is not None, name
    st = stats(3, s, sol["p"], nbr3)
    st.update({"witness": name, "support_size": len(S), "m_float": float(sol["m"]),
               "m_gt_pstar_m": sol["m"] > mstar,
               "off_support_min_slack": str(sol["min_off_support_slack"]),
               "on_support_max_residual": str(sol["on_support_max_residual"]),
               "is_global": False,
               "global_reason": "m > m_pstar (p* is a strictly better feasible point)"})
    kkt_cases.append(st)
    print("n=3 %s m=%.12f TRMIratio=%.8f EOHratio=%.8f holds_TRMI=%s holds_EOH=%s" %
          (name, float(sol["m"]), st["TRMI_ratio_Delta_over_I_over_n"],
           st["EOH_ratio_Delta_over_sqrtLambda"], st["TRMI_holds"], st["EOH_holds"]), flush=True)
out["n3_local_kkt_S62_S65"] = kkt_cases

# sanity comparisons / assertions to recorded values
assert abs(out["n1_exhaustive_exact"][2]["m_float"] - 31 / 101) < 1e-15
assert abs(out["n2_exact_kkt"][4]["m_float"] - 143104 / 1534511) < 1e-15
assert abs(st3["Delta_float"] - 0.162790202898) < 2e-9
assert abs(st3["Lambda_float"] - 0.129620369) < 2e-8
assert abs(st3["I_float"] - 3.361389110) < 3e-8
assert abs(st3["C1_float"] - 0.395917720) < 2e-8
assert st3["TRMI_holds"] and st3["EOH_holds"]
for c in kkt_cases:
    assert not c["EOH_holds"], c
    # IMPORTANT independent finding: TRMI(1/8) HOLDS at S62 and S65.
    # Only EOH fails there; PHASE1_BRIEF's sentence "both fail ... S62/S65" is
    # not confirmed.  This matches phase0 w1 local_kkt_scan (0 TRMI violations
    # among 60 local KKT minima at n=3,s=0.6).
    assert c["TRMI_holds"], c
out["distinction_finding"] = {
    "statement": "At exact strict local KKT S62/S65 (n=3,s=3/5), EOH(9/20,1/2) FAILS but TRMI(1/8) HOLDS.",
    "S62_TRMI_ratio": kkt_cases[0]["TRMI_ratio_Delta_over_I_over_n"],
    "S65_TRMI_ratio": kkt_cases[1]["TRMI_ratio_Delta_over_I_over_n"],
    "S62_EOH_ratio": kkt_cases[0]["EOH_ratio_Delta_over_sqrtLambda"],
    "S65_EOH_ratio": kkt_cases[1]["EOH_ratio_Delta_over_sqrtLambda"],
    "brief_correction": "The phase0/phase1 summary sentence that both TRMI and EOH fail at S62/S65 is inaccurate; only EOH fails. The phase0 w1 local_kkt_scan recorded 0 TRMI(1/8) violations among all 60 local KKT minima at n=3,s=3/5."
}

with open(OUT / "01_independent_verification.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print("wrote", OUT / "01_independent_verification.json")
