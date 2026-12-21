# Phase-2 audit rubric — c7-v-w4 (Pod L priority Q_H; Pod E TRMI/EOH)

Ground truth: 3.2588407547461085 < Theta(C7) <= theta=3.3176672073940954;
alpha(C7)=3, alpha(C7^2)=10, alpha(C7^3)=33; alpha(G27)=6, theta(G27)=9.
No finite computation is a Theta(C7) proof. PV-CORR-WC5-01: weighted-C5 is NOT
a proof route. TRMI/EOH remain conditional unless all-n proved.

## Q_H priority (Pod L)
For each of the eight H=<(1,b,c)> <= Z7^3, bc=+-1 mod7
[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]:
- Q_H = Cay(Z7^3/H, S_H), S_H = canonical images of B_3\{0}; 49 vertices.
- Verify: adjacency construction (|S|=26, symmetric, 0 notin S, no loops,
  degree 26, connected), alpha(Q_H)=4 exact (MILP), theta(Q_H)=theta^3/7
  by CLARABEL SDP and/or abelian-Cayley LP, spectrum/Hoffman bound.
- Conditional theorem: R_3(A)=(7 Theta(Q_H))^{1/3}; if Theta(Q_H)=theta(Q_H)
  then R_3=theta => Theta(C7)=theta (since Theta<=theta). Verify lifting
  sizes/rate (coset size 7, lift 7^N|I| in C7^{3N}).
- Any claimed proof Theta(Q_H)=theta(Q_H): must give all-N lower bound/capacity
  (finite alpha(Q_H^N) not enough), or a spectral-point/multiplicative theorem
  with all laws. Finite alpha values, MILP incumbents, numerical SDP are lab data.
- Any claimed upper bound <theta(Q_H) (weighted clique cover/fractional
  chromatic/Haemers rank/umbrella defect/Delsarte): check direction, which bound
  (alpha vs Theta), normalization, and whether it proves Theta(Q_H)<theta(Q_H).
  A bound on alpha(Q_H^N) is not a bound on Theta(Q_H) unless multiplicative/all-N.
- Refutations must be exact or certified; numerical candidate lower/upper
  labelled.

## Pod E
- TRMI(1/8): all n>=1, s in [u1,3/5], all global minimizers; plus
  non-crystallinity. EOH(9/20,1/2): all n, s in [14/25,3/5], all global
  minimizers; plus Lambda>0. Check any new proof/all-n lemma for hidden finite-n
  or local-KKT assumptions. Local KKT point is not global; global optimality of
  p* (n=3,s=3/5), m_2(s<1) etc. requires certificate.
- Global counterexamples must be certified global (exact/interval/dual), not
  merely KKT. Local-KKT (S62/S65) refutes only all-KKT strengthening; EOH
  fails there, TRMI holds narrowly.
- Non-crystallinity: any revival needs a correct direction (m_n<1/alpha_n);
  the phase-1 U3 sign error must not reappear. Product-vs-code needs
  Theta<1/m_k(s)^{1/k} (upper bound on Theta), unavailable.
- Conditional Theta bounds: only conditional on all-n hypothesis +
  non-crystallinity; recompute integrals/roots if numbers change.
- Exact KKT/entropy/ratio values: independently recompute via exact Fractions.
- Weighted-C5 must remain labelled NOT A PROOF ROUTE; TRMI/EOH unaffected.
- Mixed-LM: prior conditional affineness only unless a genuine new all-d proof;
  d=6 alpha>=1121 prediction is prior conditional, not proved.

## New Pod L/E candidates
Apply phase-0/1 law tests: defined domain, normalization, monotonicity,
submultiplicativity/multiplicativity, calibration C5/G27/small C7, all-n
quantifier, prior-art duplication. Verdicts: VALID/PROVED FRAGMENT, CONDITIONAL,
REFUTED, OVERCLAIM, PRIOR_ART.
