# Pod S — Phase 98 (`c7-pod-s`, timeline solve-phase98, tree-6be26c8968d658d3)

Focus: independently search multi-coset/multi-column F2 maps and alternative A
factors for recurrence rate lower than `.04507545880914533`; structured coset
spectra where feasible; validate candidates. **Recurrence-only;no Θ(C7)
overclaim.** No D slicing;corridor unchanged.

**FINAL: no verified genuine recurrence rate lower.** Exact Phase97 baseline n21
single-column rate `.045075458809145327895062104727…`; target
`.04507545880914533` is rounded baseline, exact below rounded target by only
~2e−18 roundoff—not a new record. Ideal n21 bound R21min/21
`.045062022567057526` unachieved. Alternative A full spectra n3,n6,n9,n12,n15,n18,n24
minima baseline/no gain with Rmin/n>target; only n21 ideal below. **w2 n42
structured coset min1.892904489177364 at(a0,b=−t*) gives ideal rate
`.045069154504222955`<target but effective at p* `.04507587262524264`>target;
requires effective p≥.5552415911466334>p*=.52604754 — ideal-only, not feasible
recurrence improvement.** n63 lower-bound-only ideal.045066777/effective
.045073393 unconfirmed not record. Tested multi-cocol/multi-column maps: w1 A=n21
overB24 singlecol bestrate.04507628644>target, rank1/pair/random higher;
w3 explicit B=n21 .04507628644,B=n30new .0450759083>, iid patterns worse except
e0 tie;w4 independent bounds no lower;general rank≥2 incomplete. w5 pass:true,
audit_complete:true;all real outputs/docs present(w3 fallback);recurrence-only,
no Θ overclaim;corridor unchanged.

Read: PHASE98_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_n21_multimap_rate/, w2_alt_A_cosets/,
w3_rate_optimization/, w4_independent_rate_search/, w5_phase98_audit/.
