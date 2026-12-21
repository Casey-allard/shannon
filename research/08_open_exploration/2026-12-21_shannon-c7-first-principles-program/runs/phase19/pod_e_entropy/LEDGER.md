# LEDGER (Phase 19) — Pod E, task-126

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `empirical`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-19 results | Status |
| :--- | :--- | :--- | :--- |
| T1 | **Bellman setup / V=1** | prefix u; M_i(u)=E[∏C_{i+j}|u]; target ρ³=exp(−3Λln1/s−3c), c=.02708374 (H margin); H u1 M0=.587847 all49 root, ratio1 saturation; H×H n6 ratio1 all24010 saturation; Hdef .918173, uniform .131395 pass. **V=1 FAILS** at others: p1 1.179327 (x5 wt.301417), p1²1.390813, p2 two-step1.152098, p1³1.640224 (7/125,prob.1591,x285 wt.027384), p1⊗p2 1.358701, S62 1.403641 (8/62,prob.2141), S65 1.418697 (10/65,prob.2598), p*1.322986 (13/87,prob.3617), S20 1.174041, p1⁴1.640224 (112/2000), p2²1.327009, S20²1.302272, p1⁶1.640224 (875), p1²⊗p2 1.505307. Weighted mean≤1; no negative. w4 c=0 p1 max1.512>1 so fails independent c | **V=1 false; H/H×H saturate** |
| T2 | **Path/cycle ratios** | C-path H/H×H1.0, Hdef .91817, uniform .13140,p1³1.64022,p1×p2 1.48765,S62 1.40364,S65 1.41870,p*1.32299,nonproduct n6 1.74768. K-path H1.26776,Hdef1.20261,H×H1.60722,nonproduct2.54648,p1³1.64022,p1×p2 1.454; pathwise >1 at H/H×H but root expectation C_full/T=1 saturation. No R_full≤0 or positive-prob cycle/path≥threshold; H×H block ratio product exactly1; p1³ repeated block ratio1.640 but expected/root .586403^m→0 and R_full=m*.615>0; nonproduct n6 R_full=.11489899>0,C_full=.26667963,Λ=.34156475 | **no counterexample** |
| A1 | **A/B operator distinction** | A with C_j=Σq_j² bounds E Z/R_rep only; B with path probs q_j(Y_j) bounds C_full/R_full. E Z vs C_full equal H/uniform/p1^k/H×H; p1⊗p2 .438262418/.435050164; S62 .612103164/.606900915; S65 .594519690/.589799541; p* .652551313/.645978919; p2 .617499500/.612973525. Lead C_full tower requires B/equivalent potential, not bare C-tower | **proved distinction** |
| P1 | **Potential/harmonic obstruction** | W_A=E[∏remaining C|π] A-harmonic; W_B=Csuf=Σ_suffix K²=E[∏remaining q_j(Y_j)|π] B-harmonic; scaling W/ρ^remaining gives T V=ρ³V exactly. Arbitrary-V normalized super-solution root≤1/terminal≥1 equivalent to E[Z]≤ρ^n or C_full≤ρ^n: LP/SOS not independent shortcut. w4 Csuf doesn't dominate M (max M/Csuf p1⊗p2 1.126,S62 1.267,S65 1.433,p*1.404,p1⁴2.742,p2²2.217/1.849,S20²2.082/1.712); V=E remaining product only ρ=1 identity; no strict V found | **obstruction** |
| O1 | **Open/missing** | prove uniform E[∏C]≤ρ^n (R_rep) or C_full≤ρ^n (R_full), or Bellman potential root≤1/terminal≥1, via global cross-coordinate/KKT/optimization; or positive-prob cycle/path product≥threshold violating R_full (none). No uniform proof; all tested R_full positive (H min .08125121,H×H .16250242) | **open** |
| C1 | **Conditional chain** | uniform R_full≥c n or R_rep≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; H c=.02708374→β≈.02258 | **conditional** |
| A2 | **Audit (w5)** | PTC PASS 4/4: independent prefix tree 13 candidates n3,4,6; H exact49 root; V=1 failure counts/prob; A/B root distinction; audit w1–w4. w1 16 candidates; w2 11 points+nonproduct; w4 13 rows | **audit PASS** |

## Verdict

- **V=1 three-step Bellman contraction false at many positive-probability
  prefixes** (worst M=1.640224 at p1³/p1⁴/p1⁶; also p1,p1²,p2,p1⊗p2,S62,S65,
  p*,S20,p2²,S20²,nonproduct n6); H u1 and H×H saturate exactly1; Hdef/uniform
  pass. Saturation not violation. V=1 false independent of c (p1 array).
- **No R_full≤0 and no positive-probability cycle/path violating R_full; all
  tested R_full positive.** A vs B: C_j collisions tower bounds E Z/R_rep, not
  C_full/R_full; full-row needs path-probability multipliers.
- **Arbitrary-V Bellman LP/SOS route circular:** canonical W_A/W_B harmonic,
  scaled potential equals target; no normalized strict potential found; V=1
  fails. Missing direct uniform proof/certified counterexample. If proved ⇒
  positive weak TRMI and conditional Θ<θ; no unconditional Theta bound;
  corridor unchanged; EOH out of scope.
