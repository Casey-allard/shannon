#!/usr/bin/env python3
"""p99-w3 validator for any nested-F2 / single-low-coset candidate rate claim.

Usage:
  python3 06_validator.py                 # run built-in self-tests
  python3 06_validator.py --candidate X.json

Candidate JSON schema:
 {name, n, R_zero (str), R_min (str), q0:[...], qt:[...] (optional),
  claimed:{pstar (str), gamma (str), improved (bool), required_p (str)}}
If q0/qt are omitted, it validates only rate arithmetic against pstar/gamma.
The validator re-derives p* from q0,qt (exact rational/Decimal formula
 p* = max_k q0_k / (1 - (q_t,k - q0_k)) over q_t>q0), gamma, required p,
 and the comparison with the exact gamma21.
"""
from __future__ import annotations
import sys, json, argparse
from pathlib import Path
from decimal import Decimal, getcontext
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT = HERE.parent / "outputs"
getcontext().prec = 130
D = Decimal
e3 = json.loads((OUT/"03_n63_exact.json").read_text())
GAMMA21 = D(e3["gamma21"]); R21 = {c: D(e3["R21"][str(c)]) for c in range(7)}
P10 = {c: [D(x) for x in e3["P10"][str(c)]] for c in range(7)}
q21 = {c: [D(x) for x in e3["q21_zero"][str(c)]] for c in range(7)}
pstar21 = D(e3["pstar21"])

def pstar_from_q(q0, qt):
    best = D(0); bk = None
    for k, (a, b) in enumerate(zip(q0, qt)):
        if b > a:
            cand = a / (D(1) - (b - a))
            if cand > best: best, bk = cand, k
    return best, bk

def gamma_of(n, R0v, Rmin, p):
    delta = R0v - Rmin
    return (R0v - delta * p) / D(n), delta

def build_known():
    out = {}
    # n21
    out["n21"] = dict(n=21, R_zero=R21[0], R_min=R21[1],
                      q0=q21[0], qt=q21[1])
    # n42
    def q42(t):
        qy = q21[t]
        px = [sum(P10[t][a]*q21[(a-1) % 7][k] for a in range(3)) for k in range(21)]
        return qy + px
    R42_0 = R21[0] + sum(P10[0][a]*R21[(a-1) % 7] for a in range(3))
    R42_min = R21[1] + sum(P10[1][a]*R21[(a-1) % 7] for a in range(3))
    out["n42"] = dict(n=42, R_zero=R42_0, R_min=R42_min, q0=q42(0), qt=q42(1))
    # n63
    out["n63"] = dict(n=63, R_zero=D(e3["R63_zero"]), R_min=D(e3["R63_min"]),
                      q0=[D(x) for x in e3["q0"]], qt=[D(x) for x in e3["qt"]])
    return out

def validate_candidate(cand, known=None):
    checks = {}
    n = int(cand["n"])
    R0v = D(str(cand["R_zero"])); Rmin = D(str(cand["R_min"]))
    delta = R0v - Rmin
    checks["delta_positive"] = bool(delta > 0)
    # q-vector consistency
    if "q0" in cand and "qt" in cand and cand["q0"] is not None:
        q0 = [D(str(x)) for x in cand["q0"]]; qt = [D(str(x)) for x in cand["qt"]]
        checks["q_lengths_ok"] = bool(len(q0) == len(qt) == n)
        checks["q_in_01"] = bool(all(D(0) <= x <= D(1) for x in q0 + qt))
        pst, kstar = pstar_from_q(q0, qt)
        checks["pstar_computed"] = pst
        checks["pstar_kstar"] = kstar
        checks["lambda_at_kstar"] = qt[kstar]-q0[kstar] if kstar is not None else None
        # H(p*) fixed point check: max_k[(1-p)q0+p qt] - p = 0
        Hval = max([pst] + [(D(1)-pst)*a + pst*b for a, b in zip(q0, qt)])
        checks["H_fixed_residual"] = Hval - pst
        checks["H_fixed_ok"] = bool(abs(Hval - pst) < D("1e-100"))
    else:
        pst = None
    # claimed pstar
    claimed = cand.get("claimed", {})
    if "pstar" in claimed and pst is not None:
        cp = D(str(claimed["pstar"]))
        checks["claimed_pstar"] = cp
        checks["pstar_claim_ok"] = bool(abs(cp - pst) < D("1e-70"))
        if not checks["pstar_claim_ok"]:
            checks["pstar_claim_diff"] = cp - pst
        pst = cp if not checks["pstar_claim_ok"] else pst
    if pst is None:
        pst = D(str(claimed["pstar"])) if "pstar" in claimed else None
    if pst is not None:
        gamma, _ = gamma_of(n, R0v, Rmin, pst)
        checks["gamma_computed"] = str(gamma)
        checks["gamma_minus_gamma21"] = str(gamma - GAMMA21)
        checks["improves_on_gamma21"] = bool(gamma < GAMMA21 - D("1e-50"))
        if "gamma" in claimed:
            checks["gamma_claim_ok"] = bool(abs(D(str(claimed["gamma"])) - gamma) < D("1e-70"))
        preq = (R0v - D(n) * GAMMA21) / delta if delta > 0 else None
        checks["required_p"] = str(preq) if preq is not None else None
        checks["pstar_ge_required_p"] = bool(pst >= preq - D("1e-60"))
        checks["pstar_minus_required_p"] = str(pst - preq) if preq is not None else None
        if "improved" in claimed:
            checks["improved_claim_ok"] = bool(bool(claimed["improved"]) == bool(gamma < GAMMA21 - D("1e-50")))
    # known-structure exact checks
    if known and cand.get("name") in known:
        k = known[cand["name"]]
        checks["known_R_zero_ok"] = bool(abs(k["R_zero"] - R0v) < D("1e-55"))
        checks["known_R_min_ok"] = bool(abs(k["R_min"] - Rmin) < D("1e-55"))
        if "q0" in cand and cand["q0"] is not None:
            q0c = [D(str(x)) for x in cand["q0"]]; qtc = [D(str(x)) for x in cand["qt"]]
            checks["known_q0_ok"] = bool(all(abs(a-b) < D("1e-80") for a, b in zip(k["q0"], q0c)))
            checks["known_qt_ok"] = bool(all(abs(a-b) < D("1e-80") for a, b in zip(k["qt"], qtc)))
    # overall PASS: all boolean checks true
    info = {"improves_on_gamma21", "pstar_ge_required_p"}
    bools = [v for k, v in checks.items() if isinstance(v, bool) and k not in info]
    checks["PASS"] = all(bools)
    return checks

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=None)
    args = ap.parse_args()
    known = build_known()
    report = {}
    if args.candidate:
        cand = json.loads(Path(args.candidate).read_text())
        report[cand.get("name", "candidate")] = validate_candidate(cand, None)
    else:
        for name, k in known.items():
            pst, ks = pstar_from_q(k["q0"], k["qt"])
            gamma, delta = gamma_of(k["n"], k["R_zero"], k["R_min"], pst)
            cand = dict(name=name, n=k["n"], R_zero=str(k["R_zero"]), R_min=str(k["R_min"]),
                        q0=[str(x) for x in k["q0"]], qt=[str(x) for x in k["qt"]],
                        claimed=dict(pstar=str(pst), gamma=str(gamma), improved=bool(gamma < GAMMA21 - D("1e-50")),
                                     required_p=str((k["R_zero"] - D(k["n"])*GAMMA21)/(k["R_zero"]-k["R_min"]))))
            report[name] = validate_candidate(cand, known)
        # negative control: fabricated pstar > required p while q-vectors say otherwise
        k = known["n63"]
        forged = dict(name="n63_forged_pstar", n=63, R_zero=str(k["R_zero"]), R_min=str(k["R_min"]),
                      q0=[str(x) for x in k["q0"]], qt=[str(x) for x in k["qt"]],
                      claimed=dict(pstar="0.56000000000000000000000000000000000000000000000000",
                                   gamma=str((k["R_zero"]-(k["R_zero"]-k["R_min"])*D("0.56"))/D(63)),
                                   improved=True,
                                   required_p="0.55855022655594067435911318950524577065597277360780"))
        report["n63_forged_pstar_negative_control"] = validate_candidate(forged, known)
    print(json.dumps({k: {kk: (str(vv) if isinstance(vv, Decimal) else vv) for kk, vv in v.items()} for k, v in report.items()}, indent=1))
    (OUT/"06_validator_selftest.json").write_text(json.dumps({k: {kk: (str(vv) if isinstance(vv, Decimal) else vv) for kk, vv in v.items()} for k, v in report.items()}, indent=1, default=str))
    # exit 0 only if built-in known candidates PASS and forged fails it
    if not args.candidate:
        ok = all(report[n]["PASS"] for n in ("n21", "n42", "n63"))
        forged_fail = not report["n63_forged_pstar_negative_control"]["PASS"]
        print("SELFTEST", "PASS" if (ok and forged_fail) else "FAIL")
        sys.exit(0 if (ok and forged_fail) else 1)

if __name__ == "__main__":
    main()
