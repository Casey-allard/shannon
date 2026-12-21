# Phase 9 lead notes — nonlinear u1-face collision bound

Pod `c7-pod-s`, task-93, tree-6be26c8968d658d3. Target: prove
||p||₂²≤7^{-2n/3} for all p∈P_n=ker R_n∩Δ at u1 (⇒H≥(2/3)nln7), or find
certified nonlinear counterexample; extend s>u1 if possible.

## Status
OPEN; no proof; no certified counterexample n≤4. Setup as Phase8:
P_n={p≥0,Σp=1,\hat p(ξ)=0∀ξ∈B^n\{0}}, B={0,±1,±2}; rank5^n−1; vertex
criterion support/rank/A_S p_S=b; p_x≤θ^{-n}. Targets: collision
7^{-2n/3} (n1 .273276,n2 .074680,n3 .0204082,n4 .00557706 corrected);
entropy floor: n1 1.29727,n2 2.59455,n3 ln49=3.89182,n4 5.18909.

## Evidence
- n1 all7 vertices: minH1.527638, max||p||².230851 <targets.
- n2 samples: w2 300 random minH2.9022/maxcoll.061334; w3/lead 1500-4000+
  minH2.8465342631 support21 nonuniform, max||p||².06317315631; w5 independent
  250 random maxcoll.0613628168 minH2.9121. All pass; no global cert.
- n2 stronger relaxations (w3): level-1 moment SDP .0908520328; PD
  autocorrelation LP .09085197228; pair majorization .0907952843; max atom
  .09085197228; all >target .0746797084. Qhull 24D/49-facet halfspace
  intersection not finished; no vertex list/certified extremum.
- n3: random LP vertices H≥4.43-4.48; w2 collision ascent 13 starts best
  .01432-.01562 H4.3485-4.4138; lead 60 sparse-objective LP trials
  support125 minH4.452426 maxcoll.014151<1/49; w5 checked lead point face
  residuals ~1e-14. Hyperplane p_H exact equality ||p_H||²=1/49=7^{-2},
  H=ln49=2ln7; vertex rank49; Fourier/W³ residual ~1e-17. Coset mixtures
  collision Σλ_i²/49≤1/49, H≥ln49 (w5 100 mixtures max.011823 minH4.805).
- n4 structured products pass target 7^{-8/3}=.00557705884: p1^4 coll.002840
  H6.1106; p2c^2 .003762 H5.8401; p2e^2 .003675 H5.8079.
- w2 random sparse supports: n2 sizes15-24 no feasible nonneg (size24
  residual.003, size25 residual1.2e-15 but feasible_nonneg0); n3 sizes21-100
  none (size125 residual5e-15). Random only; sparse vertices can be special
  (n2 LP found support21-25), so no nonexistence proof.

## Theory/proof attempts/obstructions
- w1/w4 null results: no SOS/polynomial/Fourier-positivity proof or
  counterexample. Linear max-atom/autocorrelation LP =θ^{-n} for n1-3,
  above target; need quadratic r=p*p̃/entropy/higher-order SOS beyond level1.
- Entropy subtlety at n3: floor ln49=3.89182 while (17/16)·3lnθ=3.8226; a
  point with H∈(3.8226,ln49) would refute stronger collision/entropy bound
  but still pass TRMI(1/16) entropy-gap route; H<3.8226 would threaten.
  None found.
- s>u1 not attempted; u1 floor face-specific; s>u1 needs H≥(17/16)L.

## Verdict
Collision bound/entropy floor OPEN; no counterexample n≤4; n3 hyperplane
attains equality; n2 global cert and n3 sparse support classification open;
s>u1 untouched. No finite-only Θ claim; corridor unchanged.


## w4 additional exact results
- n=1 collision bound proved analytically: p_x=(1/7)(1+2ρ cos(2π·3x/7−φ)); some angle within π/7 of π ⇒ ρ≤u1 ⇒ ||p||²≤(1+2u1²)/7=.2308510081<7^{-2/3}=.2732758833 (attained).
- Naive degree-2 PSD-multiplier/SOS impossible: C0−||p||²=p^T(−I+A^THA)p+const with −I+A^THA PSD fails on ker(A) (dim7^n−5^n=2,24,218) where quadratic=−||v||²<0; SCS infeasible n=1,2. Need copositive/higher-degree/entropy.
