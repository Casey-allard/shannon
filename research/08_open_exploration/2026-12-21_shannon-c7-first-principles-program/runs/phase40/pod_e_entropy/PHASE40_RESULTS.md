# PHASE 40 RESULTS — Pod E: local Grassmannian optimization of verified general n21 G=[I7|C14]; small local R2/Rphi improvement (R2 1.082→.9172), still far above n9/n21 minima; no drop toward/below n9 or ≤0

**Program:** Shannon C7 first-principles program · **Phase:** 40 (goal round 39)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-188`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **Verified seed G=[I7|C14]** (from Pod S w1, verified by w2/w3/w4/w5):
   rank7; 0 uncovered among78124 bad systematic vectors, hence all823542
   nonzero words hit; MITM D-trie **D=9533**; E[a]=8.334282935661;
   target=4.907747566648; C_full=.018688330383; R2 `1.082317860029`,
   Rphi `1.594580738673`, R_J `.786685063193`, R_full `−.927891573025`
   (allowed relaxation; H−L=2.058242447593). Matches Pod V values (w4 Rphi
   reported 1.594580776045, float diff).
2. **w2 12-plane local search:** seed +8 of94 hitting-feasible single-entry
   C edits (196 attempted) +2 random column permutations +1 of40 generator
   replacements hitting-feasible; D range9277–9567; per eval~1–1.6s.
   **Best colperm_0: D9533, R2 `.917220074911179`, Rphi
   `1.5648695686282537`** (improves seed R2 by .1651, Rphi by .0297).
   Still **far above n21 direct minima R2 `.050201623218`/Rphi
   `1.011856245252` and n9 minima `.006290758767`/`.429682791149`.**
   No R2/Rphi≤0; below_n9_R2/Rphi false. Coverage12 planes only; no full
   SA/tabu/multi-entry/restart sweep; no exact certificate.
3. **w4 independent partial:** 9 random multi-entry C14 edit trials,3 hitting
   candidates evaluated + original; **no R2 drop** (min original
   `1.082317860029`); best Rphi `edit_t9=1.584913430889` (tiny improvement
   vs1.594580738673, far above n21 direct1.011856/n9 .429682791); no ≤0.
   SA/tabu/perms/shears/triangular/generator replacements not completed;
   coverage9 trials/4 evals; no global-min claim.
4. **w3 systematic theory:** G rank7; bad universe `D^7\0` with D={0,±1,±2},
   `5^7−1=78124`; first7 I columns auto-cover745418 of823542; hitting iff all
   78124 bad covered by≥1 of14 C columns; verified0 uncovered. Coverage
   multiplicity histogram `{1:1678,2:7528,3:15696,4:19488,5:16700,6:10030,
   7:4658,8:1662,9:542,10:124,11:16,12:2}`; min1,max12,mean4.32228 ⇒ **1678
   bad vectors covered by exactly one column; hitting fragile under C edits.**
   Per-column bad coverage `[31250,31250,18750,31250,23750,22500,22000,
   22500,22750,22350,22350,22300,22350,22324]` vs random2/7~22321.
   Why high R2: G D9533 vs random expectation3^21/7^7~12700 and direct n21
   D3993–4563; E[a]=8.334282936,target4.907747567,R_J=.786685063 positive
   (no negative-Jensen cancellation); low-R2 n9/n21 crystals rely on shared
   line/block rows→deterministic late C_i=1,small D (n9 D39), optimized
   shears with high-collision/deterministic tails and negative R_J; generic
   dense C has no shared line/block/triangular algebra, so high collisions
   and no tail cancellation. Lowering would need structured tails/smaller D
   or reduce positive R_J; no obstruction proof. MITM K⊥ dim14 split10+11
   59049+177147,D9533,prefix trie.
5. **w5 PTC report PASS 2/2** exists (`general_G.rank_hitting_Dtrie`;
   `audit.phase40_inventory`), independently verifies G rank/hitting/D-trie
   and reports; docs status in ROSTER. w1 no deliverables at final.

## 1. Audit / missing

w2/w3/w4 docs present; w5 now delivered docs present; **w1 no README/submission/output at final.** Missing full SA/tabu/multi-entry/
restart/shear/column-permutation sweep; only12 w2 planes+4 w4 evals; no
drop toward n9 or ≤0; no proof local/global optimum; no all-n proof; no
R2/Rphi counterexample. w5 audit complete; w4 R_J flag recorded. No invalid support-E L; R_J/R_full
already refuted; H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or
Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7.
Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
