# p101-w3 submission

**Outcome:** honest negative/partial. No valid D_B-specific proof of `max_ℓ P_B(ℓ(y)=±1) ≤ p*`;
no counterexample/candidate found.

**Withdrawn claim.** The earlier `01_fourier_certificate` (now
`01_WITHDRAWN_lee_subspace_lemma`) proves only a Lee-weight statement for the full F7-subspace
`W=span(D_B)`; it does NOT apply to the actual signed-ternary subset `D_B`, whose ternary Fourier
transform vanishes at s=±3. It is withdrawn from all Phase101 conclusions.

**D_B-specific (search, exact Decimal evaluation).** With `Z=1+2Σ_pairs u^{wt}` (zero row + factor 2
verified), best functionals found:
- n21: p1=0.496853494590833586… (coordinate j10; p2=p3=0), margin to p*=+0.0291940472…
- n24new: p1=0.498456634824082790… (a=e2+e13; p2=0.0632865452…, p3=0), margin +0.0275909070…
- n30new: p1=0.510190441133442721… (coordinate j22; p2=p3=0), margin +0.0158571007…
All `< p*=.526047541800843515…`; gains `G_A<δ_A p*` for both outer A=n21,n12.
Exhaustive support≤2, random supports 3/4/5 (up to 30k/15k/3.5k samples), and single/pair
coordinate hill found no higher value; n21 does not reproduce the brief's unsourced .5250/.5251.

**Not proved:** the maximum over all ℓ on W. No D_B-specific BnB/ILP/Fourier closure completed;
recommend w1/w2 rigorous BnB or a D_B-specific Fourier/LP certificate. No counterexample;
recurrence-only; not Theta; corridor unchanged. Validator 40/40 PASS.
