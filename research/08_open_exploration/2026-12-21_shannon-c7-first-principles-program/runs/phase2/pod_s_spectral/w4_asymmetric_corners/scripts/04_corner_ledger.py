#!/usr/bin/env python3
"""Phase 2 / w4: machine-readable ledger of asymmetric corner candidates."""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "corner_ledger.json"
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
TH7B = 7.0 / TH7
TH5 = math.sqrt(5.0)

ledger = {
  "worker": "c7-pod-s/c7-s-w4",
  "phase": 2,
  "task": "task-61",
  "tree": "tree-6be26c8968d658d3",
  "focus": "convex-corner/asymmetric mechanisms beyond TH and killed leaky/angle corners",
  "constants": {"theta_C5": TH5, "theta_C7": TH7, "theta_C7bar": TH7B, "theta_G27": 9.0,
                "alpha_C5": 2, "alpha_C7": 3, "alpha_C7bar": 2, "alpha_G27": 6},
  "proved_structural": {
    "Kbar2_forcing": "For any corner functor satisfying C1 and C3, C(Kbar_m)=simplex {x>=0:sum x<=1} for all m; hence f(Kbar_m)=m. Any added point with coordinate sum>1 is an exact C3/validity violation.",
    "C_lambda_value": "For vertex-transitive G, max geo C_lambda(G)=max(1/theta(G), lambda*alpha(G)/n); f_lambda(G)=1/max(...).",
    "C_lambda_Kbar2": "C_lambda(Kbar2)=conv(simplex_2 union lambda*[0,1]^2); for lambda>1/2, (lambda,lambda) has sum 2lambda>1 and lies outside forced simplex; f_lambda(Kbar2)=1/lambda<2.",
    "C_lambda_incompatibility": "C5 tight holds for all lambda<=sqrt5/2; C7<theta requires lambda>7/(3theta)=0.7033; Kbar2 C3/validity requires lambda<=0.5; C7x C7bar product f(C7)f(C7bar)>=7 requires lambda<=7/(3theta) exactly (for lambda>0.5, f(C7)=7/(3lambda), f(C7bar)=7/theta). Thus the family cannot be a spectral point: any lambda lowering C7 violates x*y>=7 and Kbar2.",
    "tensor_root_value": "For vertex-transitive G, every point of D_k^A(G)={x:x^{otimes k} in C_theta(G^k)} or D_k^B(G)={x:x^{otimes k} in TH(Gbar^k)} has geo<=1/theta(G), and the uniform point attains equality, so sup geo over the set is 1/theta(G); if D_k is convex (open) its corner value is theta(G). For A: C1,C2-left,d-closed proved; convexity/C4/C2-right/C3 open. For B: C1,C4,d-closed proved; convexity/C2-left/C2-right/C3 open.",
    "single_corner_set_rigidity_false": "On C5, x=(0.8,0.4,0,0,0.4) is outside TH(C5) (two SDP solvers infeasible) and x^{otimes 2} lies in C_theta(C5^2) (two solvers optimal); conv(TH(C5) union {x}) has max geo=1/sqrt5 (two solvers) and is strictly larger with the same C5 value. Thus C5 tightness of a single convex corner does not force equality with TH(C5).",
    "claim_d_status": "Set-level claim is refuted for single convex corners; for C1-C4 corner functors it remains open. Kbar2 forcing is the minimal exact obstruction for all tested wrong-side/asymmetric operations."
  },
  "candidates": [
    {
      "id": "C_THETA", "name": "theta corner C_theta(G)=TH(Gbar)",
      "laws": "C1-C4 PROVED (prior).", "values": {"C5": TH5, "C7": TH7, "G27": 9.0},
      "closure_or_spectral_status": "known spectral point theta; baseline."
    },
    {
      "id": "C_LAMBDA", "name": "asymmetric enlargement conv(TH(Gbar) union lambda VP(G))",
      "definition": "C_lambda(G)=down-closed convex hull of TH(Gbar) and lambda*VP(G), 0<lambda<=1.",
      "laws": {
        "C1": "PROVED (lambda<=1 gives [0,1] at K1)",
        "C3": "FALSE for lambda>1/2; exact witness (lambda,lambda) in C_lambda(Kbar2) not in direct sum simplex",
        "validity_f>=alpha": "FALSE on Kbar2 for lambda>1/2 (f=1/lambda<2); also product x*y>=7 fails on C7 x C7bar for lambda>7/(3theta)",
        "C2_right/C4": "not needed: already killed by C3/Kbar2 and product constraint"
      },
      "values_at_lambda": "C5=sqrt5 (tight) for all lambda<=1; C7=7/(3lambda) for lambda>7/(3theta); C7bar=theta(C7bar); Kbar2=1/lambda (lambda>1/2); G27=9/(2lambda) (lambda>1/2).",
      "status": "KILLED",
      "kill_reason": "To get C7<theta need lambda>7/(3theta)=0.7033, which contradicts Kbar2 C3/validity (lambda<=0.5) and C7*C7bar product (lambda<=7/(3theta)). No lambda gives both C5-tight and a spectral-consistent C7 drop."
    },
    {
      "id": "TENSOR_ROOT_A", "name": "D_k^A(G)={x:x^{otimes k} in C_theta(G^k)}",
      "laws": {"down_closed": "PROVED", "convexity": "OPEN", "C1": "PROVED", "C2_left": "PROVED", "C4": "OPEN", "C2_right": "OPEN", "C3": "OPEN"},
      "values": {"C5": TH5, "C7": TH7, "G27": 9.0, "for_all_k": True},
      "status": "DEAD FOR VALUE (exactly theta); spectral-point status unresolved",
      "notes": "Strictly larger than TH(C5bar) on C5 numerically (script 02) but max geo unchanged =1/theta; would be a new spectral point distinct from theta only if C4/C2-right/C3 hold, still not below theta."
    },
    {
      "id": "TENSOR_ROOT_B", "name": "D_k^B(G)={x:x^{otimes k} in TH(Gbar^{boxtimes k})}",
      "laws": {"down_closed": "PROVED", "convexity": "OPEN", "C1": "PROVED", "C4": "PROVED", "C2_left": "OPEN", "C2_right": "OPEN", "C3": "OPEN"},
      "values": {"C5": TH5, "C7": TH7, "G27": 9.0, "for_all_k": True},
      "status": "DEAD FOR VALUE (exactly theta)",
      "notes": "Same value proof via theta(Gbar^k)=theta(Gbar)^k and theta(G)theta(Gbar)=n on vertex-transitive graphs."
    },
    {
      "id": "WRONG_SIDE_VP", "name": "C(G)=VP(G) (vertex-packing of G, wrong side)",
      "laws": "not a corner functor (C3/C4 fail; prior and Kbar2).",
      "values": {"C7_by_alpha_density": "7/3 < alpha(C7)=3 (invalid)", "Kbar2": "square, f=1<2"},
      "status": "KILLED (Kbar2 exact witness)"
    },
    {
      "id": "WRONG_SIDE_TH", "name": "C(G)=TH(G) (theta body of G instead of Gbar)",
      "laws": "not a corner functor (C3 fails at Kbar2).",
      "values": {"C7": "theta(C7bar)=2.1099<3 invalid", "Kbar2": "cube, f=1<2"},
      "status": "KILLED (Kbar2 exact witness)"
    },
    {
      "id": "ANTIBLOCKER", "name": "C(G)=C_theta(G)* (antiblocker of theta corner)",
      "laws": "C3 fails at Kbar2; not a spectral corner.",
      "values": {"Kbar2": "cube [0,1]^2, f=1<2", "C7": "n/theta=2.1099<3 invalid"},
      "status": "KILLED (Kbar2 exact witness)"
    }
  ],
  "recommendation": "No admissible asymmetric corner family beyond TH was found. Kbar2 is the minimal exact witness killing all wrong-side enlargements and C_lambda for lambda>1/2. Tensor roots are strictly larger at C5 but have exact value theta and unresolved C2-right/C3; C5-tightness of a single convex corner does not force TH (explicit numerical witness), but whether a full C1-C4 functor can be larger on C5 remains open. Claim 'C5 tight => equal TH on C5' is unproved for functors and false for single corners."
}
OUT.write_text(json.dumps(ledger, indent=2) + "\n")
print("wrote", OUT)
