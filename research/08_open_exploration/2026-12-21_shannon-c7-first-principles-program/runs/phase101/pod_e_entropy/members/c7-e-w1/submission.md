# p101-w1 submission

**D_B-specific max_{ℓ∈W*} P_B(ℓ(y)=±1) vs p*=.5260475418008435153**

- **B=n21: RIGOROUS PROOF `max p_+ ≤ 0.52604748427 < p*`.** Complete exhaustive BnB over all t∈F7^13 (up to ± sign), 11,951,440 nodes,
  10,244,089 pruned, 0 leaves, complete=true. Minimum pruned bad mass 0.34627434183638106 exceeds theta21=1−1/Z21−p*=0.34627428430536112
  by 5.75e-8 (double rounding ≪1e-12). No counterexample.
- **B=n24new / n30new:** best found `p_+` = 0.4984566348240828 (a=e0+e13) / 0.5101904411334427 (a=e22); margins to p* = −0.02759 / −0.01586.
  Exhaustive ambient-support≤3 and pivot-support≤4 slices confirm the same best values; partial BnB (3.15M / 300k nodes) has no leaf
  counterexample but is NOT complete (no universal proof for these two B).
- No p_+>p*, so no candidate/rate change; no rank1 p-raise.
- Exact distributions (70+ digits) and G21/G12 for best candidates are in README and outputs/05_final_search.json:
  n21 (a=e10): p±1=.4968534945908336, p±2=p±3=0, G21=+.00029579490118986, G12=+.00176477157008452;
  n24new (a=e0+e13): p±1=.4984566348240828, p±2=.06328654520095441, p±3=0, G21=−.004699871858088, G12=−.004275135361907;
  n30new (a=e22): p±1=.5101904411334427, p±2=p±3=0, G21=+.000303734869063, G12=+.001812143007231.
- w5 FFT r=0 constant correction applied; Z=1+2Σpairs u^w used throughout. Recurrence-only, no Theta claim.
