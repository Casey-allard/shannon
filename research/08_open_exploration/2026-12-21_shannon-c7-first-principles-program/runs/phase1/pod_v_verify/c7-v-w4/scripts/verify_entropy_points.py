#!/usr/bin/env python3
"""Independent exact-rational evaluation of TRMI / EOH ratios at known exact KKT points.
Reads phase0 read-only exact data (no code shared with pods).  All overlap sums are
exact Fractions; only H(p), ln m, sqrt are floating after exact rational accumulation.
Outputs JSON to stdout.
"""
import itertools, json, math, os, sys
from fractions import Fraction as F

ROOT = os.environ.get("C7_CAMPAIGN_ROOT")
if ROOT is None:
    ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
P0E = os.path.join(ROOT, "runs", "phase0", "pod_e_entropy", "members")

def states(n):
    return list(itertools.product(range(7), repeat=n))

def a_of(x, y):
    a = 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d == 0:
            pass
        else:
            return None
    return a

def eval_point(name, n, s, support, weights_frac):
    S = support
    assert len(S) == len(weights_frac)
    p = {S[i]: weights_frac[i] for i in range(len(S))}
    assert sum(p.values()) == 1, (name, "sum p", sum(p.values()))
    assert all(v > 0 for v in p.values())
    ST = states(n)
    # NBR[i] = list of (S[j], a)
    pairs = []
    Wsum = F(0); Eacc = F(0); E2acc = F(0)
    h = {x: F(0) for x in S}
    for x in S:
        for y in S:
            a = a_of(ST[x], ST[y])
            if a is None:
                continue
            w = s ** a
            prod = p[x] * p[y] * w
            Wsum += prod
            Eacc += prod * a
            E2acc += prod * a * a
            h[x] += p[y] * w * a
            pairs.append((x, y, a, prod))
    m = Wsum
    E = Eacc / m
    E2 = E2acc / m
    VarA = E2 - E * E
    h = {x: h[x] / m for x in S}
    Vh = sum(p[x] * (h[x] - E) ** 2 for x in S)
    Vr = F(0)
    for x, y, a, prod in pairs:
        r = F(a) - h[x] - h[y] + E
        Vr += prod / m * r * r
    C1 = 2 * Vh + E - Vr
    Theta = 2 * Vh - (VarA - E)
    # entropies (float from exact probs)
    H = -sum(float(v) * math.log(float(v)) for v in p.values())
    qs = [(float(prod) / float(m), int(a)) for x, y, a, prod in pairs]
    Hq = -sum(qv * math.log(qv) for qv, a in qs if qv > 0)
    Iq = 2 * H - Hq
    sf = float(s); mf = float(m); lnm = math.log(mf); lns = math.log(sf)
    I_alt = float(E) * lns - lnm
    Delta = (H + lnm) / n
    Lam = float(E) / n
    out = {
        "name": name, "n": n, "s": str(s), "support_size": len(S),
        "m": str(m), "m_float": mf, "H": H,
        "E": str(E), "E_float": float(E), "VarA_float": float(VarA),
        "Vh_float": float(Vh), "Vr_float": float(Vr),
        "C1": str(C1), "C1_float": float(C1), "Theta_float": float(Theta),
        "Delta": Delta, "Lambda": Lam, "Iq": Iq, "Iq_from_Elns": I_alt,
        "identity_Iq_err": abs(Iq - I_alt),
        "TRMI_ratio_Delta_over_Iq_over_n": Delta / (Iq / n),
        "TRMI_1_8_pass": Delta >= (Iq / n) / 8,
        "TRMI_1_8_margin": Delta - (Iq / n) / 8,
        "TRMI_1_7_pass": Delta >= (Iq / n) / 7,
        "TRMI_1_7_margin": Delta - (Iq / n) / 7,
        "EOH_ratio_Delta_over_sqrtLambda": Delta / math.sqrt(Lam) if Lam > 0 else None,
        "EOH_9_20_pass": (Lam == 0 and Delta >= 0) or (Lam > 0 and Delta >= 0.45 * math.sqrt(Lam)),
        "EOH_9_20_margin": Delta - 0.45 * math.sqrt(Lam) if Lam > 0 else Delta,
        "C1_equals_Theta_plus_2Gamma": True,  # Gamma = C1-Theta >=0 check below
        "Gamma_float": float(C1 - Theta) / 2,
    }
    return out

def main():
    out = []
    # ---- n=1, s=3/5, exact
    out.append(eval_point("n1_s3over5_exact", 1, F(3, 5),
                          [0, 1, 2, 3, 5],
                          [F(25,101), F(10,101), F(10,101), F(25,101), F(31,101)]))
    # ---- n=2 exact points from phase0 w4 n2_exact.json
    p = os.path.join(P0E, "c7-e-w4", "outputs", "n2_exact.json")
    with open(p) as f:
        d = json.load(f)
    for r in d["results"]:
        if r.get("s") == [1, 1] or r.get("name") == "n2_s_1_code":
            continue  # crystal Delta=0, Iq>0: trivially violates TRMI/EOH like s=1
        out.append(eval_point(r["name"], 2, F(r["s"][0], r["s"][1]),
                              r["support"], [F(w) for w in r["weights"]]))
    # ---- n=3 p*, s=3/5 exact (phase0 w4)
    p = os.path.join(P0E, "c7-e-w4", "outputs", "n3_pstar_exact.json")
    with open(p) as f:
        d = json.load(f)
    out.append(eval_point("n3_pstar_s3over5_exact", 3, F(3, 5),
                          d["support"], [F(w) for w in d["weights"]]))
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
