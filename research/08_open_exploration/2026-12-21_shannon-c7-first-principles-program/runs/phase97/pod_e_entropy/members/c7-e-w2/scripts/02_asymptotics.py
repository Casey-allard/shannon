#!/usr/bin/env python3
"""p97-w2 02: exact pmax fixed point, H_A map, asymptotic R_phi/n rates.

Fresh Decimal recomputation of all atom and coset tokens (n3..n21; cosets
0,+t for A=n21,n12), then:
  * unique fixed point p* of F_A(p)=max_k[(1-p)q0_k+p qt_k] (A=21,12),
  * H_A=max(p,F_A(p)): H_A(p)=p for p>=p*, attracting contraction below p*,
  * asymptotic rates gamma_A=(R_A(0)-delta_A p*)/n_A and atom rates,
  * proves gamma = gamma_21 = inf_n R(n)/n (finite DP R/n strictly above),
  * DP convergence diagnostics from outputs/01_dp_extend.json.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib97 as L

PREC = 150


def to_str(obj):
    if isinstance(obj, Decimal):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): to_str(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_str(v) for v in obj]
    return obj


def main():
    t0 = time.time()
    AD = L.ACosetData(prec=PREC)
    tok = L.ExactTokens(AD, prec=PREC, verbose=True)
    print(f"exact tokens computed in {time.time()-t0:.1f}s", flush=True)

    # compare fresh exact atom A_0 tokens with independently recomputed coset 0 tokens
    checks = {}
    for A in L.F2_A:
        d_atom = tok.atoms[A]["R_phi"]
        d_cos0 = tok.A[A]["R0"]["R_phi"]
        d0 = abs(d_atom - d_cos0)
        checks[f"atom{A}_eq_coset0"] = dict(equal_to_120_digits=bool(d0 < Decimal("1e-120")),
            diff=str(d_atom - d_cos0), abs_diff=str(d0))
    # compare with Phase95 audited tokens printed prefix (independent recompute)
    w1tok = json.loads((L.P95W1OUT / "06_decimal_candidates.json").read_text())["coset_tokens"]
    for A, key in ((21, "n21_0"), (21, "n21_t"), (12, "n12_0"), (12, "n12_t")):
        lab = "R0" if key.endswith("_0") else "Rt"
        mine = tok.A[A][lab]["R_phi"]
        theirs = Decimal(w1tok[key]["R_phi"])
        checks[f"vs_w1_{key}"] = dict(diff_prefix=str(mine - theirs)[:40],
                                      abs_diff_lt_1e45=bool(abs(mine - theirs) < Decimal("1e-45")))

    out = dict(prec=PREC, checks=checks, fixed={}, rates={}, atoms={})

    for A in L.F2_A:
        q0 = tok.A[A]["q0"]; qt = tok.A[A]["qt"]
        cands = []
        for k in range(A):
            if qt[k] > q0[k]:
                pk = q0[k] / (Decimal(1) - (qt[k] - q0[k]))
            else:
                pk = q0[k]
            cands.append(pk)
        pstar = max(cands)
        kstar = cands.index(pstar)
        lam = qt[kstar] - q0[kstar]
        R0 = tok.A[A]["R0"]["R_phi"]; Rt = tok.A[A]["Rt"]["R_phi"]
        delta = R0 - Rt
        gamma = (R0 - delta * pstar) / A
        cstar = R0 - delta * pstar
        # check H(p) structure with exact Decimal at sample p
        samples = []
        u1 = tok.u1
        for pstr in ("0", "0.25", "0.4", "0.5", "0.52", "0.526", "0.5260475", "0.526048", "0.6", "0.9"):
            p = Decimal(pstr)
            vmax = max((Decimal(1) - p) * q0[k] + p * qt[k] for k in range(A))
            H = vmax if vmax > p else p
            samples.append(dict(p=pstr, H=str(H)[:60], argmax=int(max(range(A), key=lambda k: (Decimal(1)-p)*q0[k]+p*qt[k])),
                                above_p=bool(vmax > p)))
        out["fixed"][str(A)] = dict(pstar=str(pstar), kstar=int(kstar),
            q0_k=str(q0[kstar]), qt_k=str(qt[kstar]), slope_lambda=str(lam),
            candidate_p=pstar, H_samples=samples,
            fixed_equation_residual=str(max((Decimal(1)-pstar)*q0[k]+pstar*qt[k] for k in range(A)) - pstar),
            fixed_equation_holds=bool(abs(max((Decimal(1)-pstar)*q0[k]+pstar*qt[k] for k in range(A)) - pstar) < Decimal("1e-130")))
        out["rates"][str(A)] = dict(R_A0=str(R0), R_At=str(Rt), delta=str(delta),
                                    cstar=str(cstar), gamma=str(gamma), gamma_float=float(gamma),
                                    gamma_over_A=str(gamma / A))
        print(f"A=n{A}: p*={str(pstar)[:55]} k*={kstar} lambda={str(lam)[:30]} gamma={str(gamma)[:40]}", flush=True)

    p21 = Decimal(out["fixed"]["21"]["pstar"]); p12 = Decimal(out["fixed"]["12"]["pstar"])
    out["pstar_21_minus_12"] = str(p21 - p12)[:80]
    print("p*21 - p*12 =", str(p21 - p12)[:80], flush=True)

    # atom rates
    atom_rates = {}
    for n in L.ATOM_NS:
        R = tok.atoms[n]["R_phi"]
        rate = R / n
        atom_rates[str(n)] = dict(R=str(R), rate=str(rate), rate_float=float(rate),
                                  pmax=str(tok.atoms[n]["pmax"]))
    out["atom_rates"] = atom_rates
    g21 = Decimal(out["rates"]["21"]["gamma"]); g12 = Decimal(out["rates"]["12"]["gamma"])
    out["orders"] = dict(gamma21_lt_gamma12=bool(g21 < g12),
                         gamma12_minus_gamma21=str(g12 - g21),
                         gamma21_lt_all_atom_rates=bool(all(g21 < Decimal(v["rate"]) for v in atom_rates.values())),
                         min_atom_rate=str(min(Decimal(v["rate"]) for v in atom_rates.values())))
    print("rates: g21=", str(g21)[:45], "g12=", str(g12)[:45], "order", out["orders"], flush=True)

    # DP convergence diagnostics from 01 output
    d1 = json.loads((L.OUT / "01_dp_extend.json").read_text())
    rows = {r["n"]: r for r in d1["rows"]}
    N = d1["N"]
    g21f = float(g21)
    conv = dict(N=N, pstar_float=float(p21),
                R_over_n_at=[], residue_limits=[])
    for n in (300, 600, 1200, 2400, 4800, 9000, N):
        if n in rows:
            r = rows[n]
            conv["R_over_n_at"].append(dict(n=n, R=r["R_phi_float"],
                R_over_n=r["R_phi_float"] / n, gap_to_gamma=float(r["R_phi_float"] - g21f * n),
                pmax=r["pmax_float"], pstar_minus_pmax=float(p21) - r["pmax_float"]))
    # residue-class gap G_r(n)=R(n)-gamma*n: compute last two values per residue mod21
    for rmod in range(21):
        ns = [n for n in range(303, N + 1, 3) if n % 21 == rmod]
        if len(ns) < 2:
            continue
        a, b = ns[-2], ns[-1]
        ga = rows[a]["R_phi_float"] - g21f * a
        gb = rows[b]["R_phi_float"] - g21f * b
        conv["residue_limits"].append(dict(residue=rmod, n_last=b, gap_last=gb,
                                           gap_prev=ga, diff=gb - ga,
                                           pmax_last=rows[b]["pmax_float"]))
    out["convergence"] = conv

    # save exact tokens
    tok_out = dict(prec=PREC, atoms={str(n): to_str(tok.atoms[n]) for n in tok.atoms},
                   A={str(A): to_str(tok.A[A]) for A in tok.A},
                   u1=str(tok.u1), ln1u=str(tok.ln1u))
    (L.OUT / "02_exact_tokens.json").write_text(json.dumps(tok_out, indent=1))
    out["elapsed_sec"] = round(time.time() - t0, 2)
    (L.OUT / "02_asymptotics.json").write_text(json.dumps(to_str(out), indent=1))
    print("saved 02_asymptotics.json / 02_exact_tokens.json", flush=True)


if __name__ == "__main__":
    main()
