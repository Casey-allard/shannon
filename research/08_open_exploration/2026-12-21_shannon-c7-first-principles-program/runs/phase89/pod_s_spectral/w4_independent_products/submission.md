# Submission — c7-pod-s/c7-s-w4, solve-phase89

**Scope:** `runs/phase89/pod_s_spectral/w4_independent_products/` only. Prior dirs read-only.

## Results

- n9 K variants resolved: both RREF matrices (JSON new_records K and w1 06_validate order_optimized_K) have identical full-kernel metrics: D47,rank3,hitting342bad0,Z2.4159773526158603,Rphi=.41896528721671067,R2=.1427565657923504; distinct RREF reps, only file discrepancy, no numerical discrepancy.
- Direct full products: n27=n18⊕n9 D97243 direct Rphi1.2391139908745492,R2=.663764922294078 vs additive1.2391139908767832/.6637649222973845 (diffs−2.23e−12/−3.31e−12 float rounding). n30=n21⊕n9 D362887 direct Rphi1.3658630973940715,R2=.7463355730030807 vs additive1.3658630973851398/.7463355729895016 diffs+8.93e−12/+1.36e−11 float rounding. Factor theorem exact additivity; full EC in JSON.
- Additive records: n48=n21⊕n18⊕n9 D=750813203,rank16,Rphi=2.186011801045212,R2=1.267343929494536,RJ=.874928547076687,Rfull=−.958833109209289,E16.898233517975,target9.950737822164,Cfull.000124412896558,Z110.449032027191; improvement vs old2.1906430246775965=.004631223632384; equivalence n39+n9=n30+n18 verified. n51=n21²⊕n9 D=2801850527,rank17,Rphi=2.312760907553569,R2=1.349914580186653,RJ=.919547188297111,Rfull=−1.060873881113012,E18.033640600631,target10.619336595457,Cfull.000070601249569,Z148.203866356604; oldDP2.3218677222700927,improvement.009106814716524 new record. n54=n21²⊕n12 D=9120917673,rank18,Rphi=2.45288390062648,R2=1.541224381373277,RJ=1.084132302036666,Rfull=−1.080755318567537,E19.019537897153,target11.199894646501,Cfull.000040300796379,Z198.864449963119; prior oldDP2.4528839006258547 same decomposition, difference+6.25e−13 rounding — NOT new record. No Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_phase89_verify.py`; `outputs/01_phase89_verify.json`.
