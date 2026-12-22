# Phase 81 submission — n27 order search: no genuine Rphi lower; block9↔11 R2 secondary gain

**Worker:** c7-s-w2 (timeline solve-phase81).

## Baseline full D27
K27=n21(D7721)⊕n6min; own full MITM D21=7721,D6=11,D27=84931,rank9,hitting
direct-sum theorem all7^9−1 nonzero/0bad. Direct D27:
**Rphi=1.2437452145139458,R2=.7755337971439156,RJ=.5620598867412401,
Rfull−.42000420806011984,Ea9.265642064456992,target5.456190130131173,
Cfull.006498486846214761,Z14.101930717569086** (assignment1.2437452145094772;
float). No Rphi≤0/no genuine lower found.

## Factorized exact order search (24.2s)
n6 all720 internal orders: min Rphi .2968474043464955 identity/[0,1,2,3,5,4] tie;
max.478948. n21 D7721 unique410 evals (210 swaps+120 random+80 SA with23
insertions/23 reversals): best Rphi .9468978101682062 at block9↔11 swapped
perm (vs .9468978101682346, −2.8e−14 rounding tie); bestR2
.3445814008316779/bestRJ .19162904081852794 at swap5↔12 perm
[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20],Rphi1.0415791604013327.

## Structured/direct D27
block identity: Rphi1.2437452145139458,R2.7755337971439156,RJ.5620598867412401.
n6-first [21..26,0..20]: Rphi1.2437452145138872,R2.7755337971440133,RJ
.5620598867414897 (pure rounding tie, no genuine change).
**block9–11 swap n6last [0..8,11,10,9,12..26]: Rphi1.2437452145139174
(rounding tie), R2=.775177348157035 genuine lower by.0003564489869, RJ
.5636482313751916**; D84931,rank9. 15 product interleavings factorized maxdiff0;
direct random interleave Rphi1.2437452145139236,R2.7755337971439067 invariant.
80 random full27 perms screened: best Rphi1.4016763069297 (worse). BestR2
factorized n27=.5165361907812414 at global perm
[0,1,2,3,4,12,6,7,8,9,10,11,5,13,14,15,16,17,18,19,20,21..26],Rphi
1.3384265647426905,RJ.33752006026859194 (tradeoff).

## Caveats
No genuine Rphi lower; R2 secondary gain only. n21 order search not exhaustive;
random global80; bestR2 factorized not direct; all numeric double; no exact
certificate; no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order.py`
- `outputs/01_order.json`, `02_best_candidates.json`, `03_summary.json`, `run.log`
