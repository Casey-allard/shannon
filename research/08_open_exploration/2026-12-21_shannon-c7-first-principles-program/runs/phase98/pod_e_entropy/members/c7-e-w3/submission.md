# c7-e-w3 Phase98 submission (FINALIZED)

**Verdict:** no improvement over `gamma21=0.045075458809145327895...`; theory + exact validation + bounds complete.

- Theory/checks: **PASS 86/86** (`resume_outputs/01_theory98.json`)
- Candidate validation: **PASS 18/18** (`resume_outputs/02_candidate_validation.json`)

## Key results
1. n3/n6 exact Q(u) full spectra: R0(n3)=0.1524906629536503..., R0(n6)=0.2968474043413580...; both have unique minimum at coset 0 (no below-baseline coset); Z constant exact in Q(u): Z3=-1+2u+4u^2, Z6=-47+28u+108u^2; hitting verified.
2. Exact n12/n21: p*=0.526047541800843515...; slopes .11333260925716318 (n21 k13) and .137172119833950295 (n12 k10); gamma21=0.045075458809145327895..., gamma12=0.046434984543479870008... .
3. Rank-1 fixed-direction theorem: p*=max_k a_k/(1-b_k+a_k); rate=(R_A(0)-delta p*)/nA; closure theorem verified per action: every old single-column action has increment >=gamma21 nA on p<=p*, min equality at n21,c=+-1.
4. Unconditional outer-A bound: any F2 step with outer A adds >=R_A,min regardless of source/U; if R_A,min/nA>=gamma21 (delta_A<=R_A(0)-gamma21 nA) A is rigorously excluded. Old n3,n6,n9,n12,n15,n18 excluded; n21 (delta .0005953>delta* .00031318) is the optimal exception. Thresholds for n24..n72 computed (e.g. n42 needs delta>.0003306 raw /.000628 at p*).
5. Multi-column mean-LP relaxation documented: n12 certifies .0462947; n21 gives .0450620 (cannot exclude optimal factor). Nested multi-column remains search-negative only.
6. Refuted w1 'IMPROVED' on B=n12: a*=(0,0,0,3,0,5,1) has exact +-1 mass 0.45388848535858323158... identical to coordinate j=10; exhaustive FFT max=coordinate gain .0002702162732868. Candidate n33 has n=33, rank=11, D=1,158,465, exact R=1.505715874184447617... = known secondary, worse than best n33 1.5042213188876499... .
7. Outer n42: R42(0,0)=1.8934998254350485577... exact; gamma42=0.0450758726252138389... > gamma21; required p=.5552415890... > p*.
8. No new record/rate -> no propagation; Phase97 closure N=10000 unchanged.

See README.md for theorem statements, files, reproduction, and limitations.
