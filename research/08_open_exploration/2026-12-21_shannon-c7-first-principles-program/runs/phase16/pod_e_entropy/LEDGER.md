# LEDGER (Phase 16) — Pod E, task-117

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `refuted`, `conditional`, `unproved`, `lab`, `open`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-16 results | Status |
| :--- | :--- | :--- | :--- |
| I1 | **Proposed E Z identity** | `E Z=m^{-2}Σp_xp_y²W²` FALSE in general: p2 actual EZ=.617499500040 vs cand .612973524595 (diff .004525975445, ~.74%); w2 fails 43/51 (holds 8/51 p1,p1²,p1³,uniform n1-3,H u1,Hdef .6); w4 fails 11/22; other failures p1⊗p2 .4382624176 vs .4350501641; p2² .3813056326 vs .3757365419; S62 .6121031635 vs .6069009151; S65 .5945196897 vs .5897995414; p* .6525513127 vs .6459789194; S20 .6998449034 vs .6952839361; p1²⊗p2 .3110511776 vs .3087713215; K⊥ n4 +.00971960. Candidate=E_q[Σ_yK_x(y)²]=full-row collision=E_q[∏q_i(Y_i)], actual=E_q[∏C_i]. w3 n2 diff=C1E[c2]−E[q1c2]=−Cov(c2,q1). Actual>cand at failures so candidate-based R overestimates; not valid substitute | **refuted** |
| R1 | **Jensen collapse actual R_rep** | `R_rep=−ln E_q[∏C_i]−nΛln1/s≤R2`; all tested positive, no R_rep≤0. Min +.0812512111 H u1 (EZ .5878471828,R2 .08125121,gap0,c=.02708374); H×H .16250242; Hdef .16662106; S20 .20374654; p1 .20499990; BranchA .20850467; p* .22822529; S62 .23303594; S65-search .24186839; S65-orig .25151389; p2 .25355816; p1² .40999981; p1⊗p2 .45855807; p2² .50711632; p1³ .61499971; uniform n1/2/3 .70359941/1.40719882/2.11079823. w2 51 points any_R_rep_le_0=False; w4 22 points all positive; w1 29 rows positive | **lab positive; unproved uniform** |
| R2 | **Minima / Jensen gap** | Min R_rep per n: n1 p1 .20499990; n2 n2 S20 .6 .20374654 (u1 n2 LP_17 .25314334); n3 H u1 .08125121 (s=.6 Hdef .16662106). Gap R2−R_rep zero at H,Hdef,uniform,H×H; p1 .05896312; p2 .05791058; p1² .11792625; p1³ .17688937; p1⊗p2 .11687371; p2² .11582117; p* .11557578; S62 .05486544; S65 .06413093; S20 .05835098; p1⁴ .23585249 max; p1²⊗p2 .17583683. Hierarchy R_rep≤R2≤Rphi≤H−L | **lab** |
| T1 | **Tensor scaling** | q product; collision sequence concatenates; Z_{p⊗r}=Z_pZ_r independent ⇒ EZ multiplicative, R_rep/R2/Rphi/gap additive verified≤2.6e−14. H×H .16250242=2H; H³ .24375363; H⁴ .32500484; p1⁴ .81999961; p1⁵ 1.02499952; p1⁶ 1.22999942; p2² .50711632; p2³ .76067449; p1²⊗p2 .66355797; p1²⊗p2² .91711613; H⊗p1 .28625111; H⊗p2 .33480937; S20² .40749308; uniform linear | **proved additivity + lab values** |
| O1 | **Obstruction** | R_rep≤R2; Jensen gives upper bound E[−lnZ]≥−lnEZ only; R_rep≥cn needs UPPER bound E Z≤e^{−target−cn}. No connection q_x/PZ/KKT/support/global to E Z; C_i∈[1/3,1] gives Z≥3^{-n} only; C_full diagonal lower bound insufficient; E Z≠C_full. w3 recursion G_i=C_i·Σ_a[P_{i+1}/P_i]G_{i+1}; no simple two-replica formula | **obstruction** |
| C1 | **Conditional chain** | R_rep≥c n ⇒ R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; H c=.02708374→β≈.02258. If negative R_rep only this relaxation dies; R2/Rphi may survive | **conditional/unproved** |
| A1 | **Audit (w5)** | PTC PASS 5/5: core.constants; pilot.Rrep_and_identity; candidate_table.minima; audit.phase16_member_claims; audit.phase16_inventory. Independently enumerated actual E_q[∏C_i]; identity failure p2 confirmed; pilot R_rep verified; R_rep≤R2 all; all positive; tensor scaling; w1-w4 consistent | **audit PASS** |

## Verdict

- **Proposed identity E Z=m^{-2}Σp_xp_y²W² is FALSE at p2 and generic points**
  (candidate=full-row collision, actual=product sequential collisions; actual>
  candidate at failures, candidate-based R overestimates).
- **Actual Jensen collapse R_rep positive every tested point** (w2 51 + w4 22 +
  w1/w5/pilot); min +.0812512111 at H u1 (c=.02708374); tensor additive and
  positive for H^{⊗m},p1^k,p2^k,etc. No negative R_rep.
- **Uniform proof of R_rep≥c n or R2≥c n remains open; no certified
  counterexample.** If proved ⇒ positive weak TRMI and conditional Θ<θ; no
  unconditional Theta bound; corridor unchanged; EOH out of scope.
