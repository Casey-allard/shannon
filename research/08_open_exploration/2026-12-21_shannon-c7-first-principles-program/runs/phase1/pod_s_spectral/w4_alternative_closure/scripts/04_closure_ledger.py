#!/usr/bin/env python3
"""Phase 1 / w4: machine-readable closure ledger for alternative locally defined rho."""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "closure_ledger.json"
TH5, TH7 = math.sqrt(5.0), 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
VSC2 = 10.936722072597528
VSC3 = 36.51221922042966

ledger = {
  "worker": "c7-pod-s/c7-s-w4 (phase1)",
  "task": "task-55",
  "tree": "tree-6be26c8968d658d3",
  "theta_values": {"C5": TH5, "C7": TH7, "C7_sq": TH7**2, "C7_cubed": TH7**3, "G27": 9.0},
  "structural_theory": {
    "F_liminf_validity": "For any rho>=alpha, F_liminf(G)=liminf_n rho(G^n)^{1/n} >= Theta(G). Proof: each term >= alpha(G^n)^{1/n} and lim alpha(G^n)^{1/n}=Theta(G). No H2/H3 needed for validity.",
    "relative_gap_criterion": "If rho(G)<=f(G) for a multiplicative spectral point f with f(C7)=theta, then F_liminf(C7)=theta * liminf_n r_n^{1/n}, r_n=rho(C7^n)/theta^n in (0,1]. Strict <theta iff infinitely many n have rho(C7^n) <= (c theta)^n for some c<1 (exponential absolute deficit). In particular r_n -> 1 (even with subexponential deficit) implies F_liminf=theta.",
    "theta_tight_fixed_level": "Prior Bucket-27 theorem: for every fixed Lasserre/Terwilliger level k, rho_k(C7^n)/theta^n >= 1-O(k(3/7)^n) -> 1; with rho_k<=theta this gives F_liminf(rho_k)(C7)=theta. Fixed-level closures are useless regardless of H2/H3.",
    "finite_min_theorem": "If rho_i(C7^n)<=theta^n and liminf_n rho_i(C7^n)^{1/n}=theta for finitely many i, then rho=min_i rho_i has liminf_n rho(C7^n)^{1/n}=theta. Proof: for each eps>0 and each i, eventually rho_i(C7^n)>(theta(1-eps))^n; finite intersection; min too. Thus pointwise min of theta-tight closures cannot create a strict closure rate.",
    "local_redundancy_theorem": "For G=C7^n, n>=2, the uniform theta point has density (theta/7)^n<=(theta/7)^2<1/3 (certified by theta<10/3). Every odd cycle C of length L>=3 then has uniform sum L(theta/7)^n < L/3 <= (L-1)/2. Every clique has size <=2^n and uniform sum <=(2theta/7)^n<1. Hence all odd-cycle and clique inequalities are redundant on the uniform theta optimizer of every automorphism-invariant convex relaxation R with STAB<=R<=TH and value<=theta^n. The same holds for C5^n, n>=2, since (sqrt5/5)^2=1/5<1/3."
  },
  "candidates": [
    {
      "id": "RHO_OC",
      "name": "odd-cycle-closed theta body",
      "definition": "rho_OC(G)=max{sum x: x in TH(G), x(C)<=(|C|-1)/2 for every odd cycle C of G}",
      "validity": "PROVED: STAB(G) subset rho_OC; alpha<=rho_OC<=theta.",
      "monotonicity": "NOT established; not needed for the C7 closure evaluation.",
      "submultiplicativity": "NOT established; irrelevant because closure rate is exactly theta.",
      "values": {"C5": 2, "C7": 3, "C5_sq": TH5**2, "C7_sq": TH7**2, "C7_cubed": TH7**3, "G27": 9},
      "closure_rate_C7": TH7,
      "closure_rate_proof": "rho_OC(C7)=3=alpha; for n>=2 uniform theta point is feasible, so rho_OC(C7^n)=theta^n; liminf=theta.",
      "status": "KILLED (exactly theta-tight)",
      "kill_reason": "Odd-cycle cuts bite only at n=1; redundant for all n>=2 by local redundancy theorem."
    },
    {
      "id": "RHO_CLQ",
      "name": "clique-closed theta body",
      "definition": "rho_clq(G)=max{sum x: x in TH(G), x(C)<=1 for every clique C}",
      "validity": "PROVED: alpha<=rho_clq<=theta.",
      "values": {"C5": TH5, "C7": TH7, "C5_sq": TH5**2, "C7_sq": TH7**2, "G27": 9},
      "closure_rate_C7": TH7,
      "status": "KILLED (equals theta on C5,C7,C5^2,C7^2,G27 and all C7^n)",
      "kill_reason": "Uniform theta point satisfies every clique inequality since (2theta/7)^n<1 and (2sqrt5/5)^n<1."
    },
    {
      "id": "RHO_VSC",
      "name": "variable-split closure of theta body (prior rho, closure analyzed here)",
      "definition": "VSC(G)=intersection_v conv(TH(G) cap {x_v=0} union TH(G) cap {x_v=1}).",
      "validity": "PROVED (prior): alpha<=VSC<=theta.",
      "monotonicity": "not proved; not needed for F_liminf validity.",
      "submultiplicativity": "FALSE exactly at C5: VSC(C5)=2<sqrt5, VSC(C5^2)=5>4. H3 with finite C not proved; C5 forces C>=5/4 if H3 holds.",
      "values": {"C5": 2.0, "C7": 3.0, "C5_sq": 5.0, "C7_sq": VSC2, "C7_cubed_SCS_only": VSC3},
      "closure_rate_C7": {"certified_interval": [3.3175138406988007, TH7], "value_status": "open; recorded finite roots 3, 3.30707152517, 3.31751384070 rise toward theta"},
      "relative_gaps": {"n1": 0.0957501725, "n2": 0.0063772294, "n3": 0.0001386754,
                        "delta3_over_delta2": 0.0217453989},
      "status": "BEST FINITE-LEVEL CANDIDATE BUT NO USEFUL CLOSURE PROOF; evidence theta-tight",
      "kill_reason": "To get F<theta need VSC(C7^n)<=(c theta)^n for some c<1 infinitely often; recorded relative gaps shrink 46x from n=2 to n=3 and roots approach theta. Not proved theta-tight; no usable all-n bound."
    },
    {
      "id": "RHO_2",
      "name": "level-2 Lasserre/SOS bound (prior rho; closure analyzed structurally)",
      "definition": "rho_2 = level-2 Lasserre / degree-4 SOS upper bound on alpha.",
      "values": {"C5": 2.0, "C7": 3.0, "C5_sq": ">=5 (exact alpha=5)", "C7_sq": ">=10 recorded; finite-level values only",
                 "C7_4_recorded_root": 3.272087},
      "closure_rate_C7": TH7,
      "closure_rate_proof": "Prior Bucket-27 fixed-level theta-tightness: rho_2(C7^n)/theta^n -> 1; hence liminf root=theta.",
      "status": "KILLED as strict closure (theta-tight), independently of H2/H3",
      "kill_reason": "Fixed-level Lasserre/Terwilliger asymptotically theta-tight in ratio."
    },
    {
      "id": "RHO_MIN",
      "name": "pointwise min closure rho_min=min(theta, rho_clq, rho_OC, rho_2, VSC, H_f)",
      "definition": "pointwise minimum of cohom-monotone/known bounds; still >=alpha.",
      "laws": "validity PROVED (min of >=alpha); cohom-monotonicity holds for components that are monotone; closure rate <= minimum of component rates.",
      "values": {"C5": 2.0, "C7": 3.0, "C7_sq_upper": VSC2, "C7_cubed_upper": VSC3, "G27_upper": 7.0},
      "closure_rate_C7": "theta if all components have rate theta (proved for theta,rho_clq,rho_OC,rho_2,H_f; VSC open). Cannot be strictly below the best component; no new strictness.",
      "status": "NO NEW ENGINE; G27-repaired bookkeeping only",
      "reason": "Finite_min_theorem kills min of theta-tight closures; if VSC has strict rate it inherits VSC, otherwise theta."
    },
    {
      "id": "RHO_OC_AND_HF",
      "name": "G27-repaired hybrid min(rho_OC, H_f)",
      "definition": "rho_hyb(G)=min(rho_OC(G), H_f(G)).",
      "values": {"C5": 2.0, "C7": 3.0, "C5_sq": 5.0, "C7_sq": TH7**2, "C7_cubed": TH7**3, "G27_upper": 7.0},
      "closure_rate_C7": TH7,
      "closure_rate_proof": "For n>=2 rho_OC(C7^n)=theta^n < (7/2)^n=H_f(C7^n), so rho_hyb(C7^n)=theta^n; n=1 gives 3; liminf=theta.",
      "status": "KILLED (passes G27<=7 but still exactly theta-tight closure)"
    }
  ],
  "recommendation": "No locally defined rho considered here admits a useful strict closure below theta: new rho_OC/rho_clq are exactly theta-tight; fixed-level closures are theta-tight by prior theorem; finite min cannot improve on theta-tight components; VSC has genuine finite-level drops at n=2,3 but rises toward theta and its relative gap shrinks 46x (no exponential absolute deficit). If any closure is retained, keep only VSC as a numerical finite-level curiosity; do not quote roots as Theta bounds."
}
OUT.write_text(json.dumps(ledger, indent=2) + "\n")
print("wrote", OUT)
