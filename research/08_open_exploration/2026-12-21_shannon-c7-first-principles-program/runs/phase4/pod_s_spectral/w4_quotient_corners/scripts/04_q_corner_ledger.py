#!/usr/bin/env python3
"""Phase 4 / w4: machine-readable Q/Qbar asymmetric-corner ledger."""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "q_corner_ledger.json"
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THQ = TH7 ** 3 / 7.0
THQB = 49.0 / THQ

ledger = {
  "worker": "c7-pod-s/c7-s-w4", "phase": 4, "task": "task-68",
  "tree": "tree-6be26c8968d658d3",
  "target": "Q=Q_H=Q_{<(1,2,3)>}: normal Cayley graph on Z7^2, 49 vertices, 637 edges, 26-regular",
  "Q_constants": {"n": 49, "edges": 637, "degree": 26, "complement_degree": 22,
                  "alpha_Q": 4, "omega_Q": 8, "alpha_Qbar": 8,
                  "theta_Q": THQ, "theta_Qbar": THQB, "theta_product": 49.0,
                  "theta_Q2": THQ ** 2, "alpha_Q2_recorded_interval": [21, 23],
                  "fractional_clique_cover_Q": 6.125,
                  "theta_prime_Delsarte_equal_theta_on_Q_and_Q2": "prior phase2/3 exact/numerical"},
  "main_results": {
    "Kbar2_forcing": "Every corner functor with C1+C3 has C(Kbar_m)=simplex; wrong-side/antiblocker/VP-at-Kbar2 fail exactly.",
    "C_lambda_on_Q": "f_lambda(G)=1/max(1/theta(G), lambda alpha(G)/n). For Q: threshold lambda_Q=(1/theta(Q))/(alpha(Q)/n)=n/(alpha theta)=49/(4 theta(Q))=2.3482>1; so f_lambda(Q)=theta(Q) for all lambda<=1 (set may enlarge; at lambda=1 independent-set indicator 1_I is outside TH(Qbar)).",
    "C_lambda_on_Qbar": "threshold lambda0=(1/theta(Qbar))/(8/49)=theta(Q)/8=0.6520943; for lambda>lambda0 f_lambda(Qbar)=49/(8 lambda)<theta(Qbar). Kbar2 forbids lambda>0.5. Product constraint f(Q)f(Qbar)>=49 holds iff lambda<=theta(Q)/8: exactly the same threshold. Thus every lambda that changes Qbar violates product and/or Kbar2; no Kbar2-admissible lambda changes Q.",
    "wrong_side_ops_Q_Qbar": {
      "TH(G)": {"Q": THQB, "Q_valid_alpha4": True, "Qbar": THQ, "Qbar_valid_alpha8": False},
      "VP(G)": {"Q": 49 / 4, "Q_valid_alpha4": True, "Qbar": 49 / 8, "Qbar_valid_alpha8": False},
      "C_theta(G)*": {"Q": THQB, "Q_valid_alpha4": True, "Qbar": THQ, "Qbar_valid_alpha8": False},
      "note": "Qbar (alpha=8) is the binding side for every wrong-side/antiblocker operation; Q itself passes at alpha=4."
    },
    "tensor_roots": "For vertex-transitive Q,Qbar: sup geo of D_k^A/D_k^B sets =1/theta(G); if convex value=theta(G); Q=5.21675..., Qbar=9.39281...; no separation below theta.",
    "quotient_coset": {
      "covering": "pi: C7^3 -> Q is a 7-fold covering graph map (H=< (1,2,3)>, H intersect D3={0}); closed neighborhood maps bijectively; alpha^H(C7^{3n})=7^n alpha(Q^n).",
      "inequality": "Theta(C7)^3 >= 7 Theta(Q), i.e. Theta(Q) <= Theta(C7)^3/7; wrong direction for an upper bound on Q below theta(Q).",
      "theta_equality": "theta(C7)^3/7=theta(Q); theta(C7^3)/7=theta(Q).",
      "known_points_check": "theta and fractional clique cover satisfy f(Q)=f(C7)^3/7 (equality); fractional Haemers satisfies H_f(Q)<=49/8=H_f(C7)^3/7 (prior bounds).",
      "no_new_functional": "H-invariant code rate =Theta(Q) (unknown, not a computable bound); weighted theta on cover=theta(Q); no all-graph monotone multiplicative functional obtained."
    },
    "weighted_type_Q": "No P-dependent enlargement satisfying P1-P4 constructed; at uniform type the Kbar2 forcing and C_lambda thresholds apply; weighted-type coordinate belongs to w2."
  },
  "calibration_gates": {
    "C5": "theta(C5)=sqrt5; C_lambda(C5)=sqrt5 for all lambda<=1; Kbar2 forces lambda<=1/2; no change of conclusion from Phase 2.",
    "G27": "theta(G27)=9; C_lambda window [9/14,3/4] passes G27<=7 but violates Kbar2 and product; tensor roots give9>7; dead.",
    "C7_ladder": "alpha 3,10,33; theta 3.3177,11.0069,36.5173; C_lambda changes nothing Kbar2-admissible; Q-target theta(Q)=5.216754752740535."
  },
  "verdict": "No asymmetric/weighted-type/quotient corner mechanism produced a C1-C4 functor or a valid monotone multiplicative bound below theta(Q). All exact obstructions: Kbar2 forcing, lambda thresholds/product, Qbar alpha=8 killing wrong-side ops, covering inequality direction."
}
OUT.write_text(json.dumps(ledger, indent=2) + "\n")
print("wrote", OUT)
