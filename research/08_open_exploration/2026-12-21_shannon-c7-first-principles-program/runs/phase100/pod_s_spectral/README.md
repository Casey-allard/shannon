# Pod S — Phase 100 (`c7-pod-s`, timeline solve-phase100, tree-6be26c8968d658d3)

Focus: independently attempt exact hyperplane-mass bounds and general rank≥2
F2 no-go (or counterexample) for outer A=n21/n12 over B=n21,n24new,n30new;
verify any map raising effective p>p*. **Recurrence-only, not Θ overclaim.**
Corridor unchanged.

**FINAL POSITIVE STRUCTURAL RESULT:** exact rigorous hyperplane bounds proven
for all B=n21,n24new,n30new: every nonzero linear functional on span(D_B) has
outside mass ≥ `.090918980026475` (min compatible residual) ≫ bad-mass budget
Bmax=.00499564577779. Hence **no linear effective-rank≥2 F2 map with outer
A=n21 over these B can raise effective p>p* or beat gamma21** (proof via
preimage of line span(t*) contained in hyperplane with outside>Bmax); A=n12
ruled out by Rmin/12=.0462947>gamma and B rates≥gamma. Certificates: w1 exact
residual dim2/48 funcs n21,n24new; n30new w1 branch146,total348342 funcs,48
survivors,min outside.09091898002647508,rigorous true; w4 independent
branch146,total projective58057,survivors8,min outside same,rigorous true;
w3 residual crosscheck same. w2 P1max searches .49685/.49846/.51019<p*=.52605
and explicit rank2 random/hillclimb all negative; no counterexample/no map
p>p*. Rank1 arbitrary functional P1 exact and nonlinear maps remain open.
w5 pass:true,audit_complete:true;all real docs/outputs present;w3 fallback docs;
recurrence-only;no Θ overclaim;corridor unchanged `3.2588407547461085 ≤ Θ(C7)
≤ 3.3176672073940954`.

Read: PHASE100_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_hyperplane_bounds/, w2_rank2_nogo/,
w3_certificate_attack/, w4_counterexample_search/, w5_phase100_audit/.
