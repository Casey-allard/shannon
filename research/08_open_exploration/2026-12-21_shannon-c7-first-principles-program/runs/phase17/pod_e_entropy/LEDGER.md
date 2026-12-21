# LEDGER (Phase 17) — Pod E, task-120

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `conditional`, `unproved`, `empirical`, `open`, `negative`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-17 results | Status |
| :--- | :--- | :--- | :--- |
| J1 | **New valid R_J bound** | Jensen per level E[−lnC_i]≥−ln(E C_i) ⇒ R_J:=Σ_i−ln(E C_i)−nΛln(1/s)≤R2 valid; verified all rows (w1 32,w2 53,w4 22,w5 19); hierarchy R_rep≤R2≤Rphi≤H−L, R_J≤R2; R_J not ordered vs R_rep (p2 .23469653<.25355816; p* .25273391>.22822529; H/uniform/p1 equal) | **proved valid bound** |
| J2 | **R_J values/minute** | All positive; min +.0812512111 H n3 u1 (EC[.587847,1,1], R_J/n=.02708374). p1 .20499990; p2 .23469653; p1² .40999981; p1³ .61499971; p1⊗p2 .43969643; H .6 .16662106; uniform n1/2/3 .70359941/1.40719882/2.11079823; S62 .21074461; S65 .23244166; p* .25273391; S20 .19338871; BranchA .20850467; S65-search .22620079; p1⁴ .81999961; p2² .46939306; p1²⊗p2 .64469634; S20² .38677742; H×H .16250242; H³ .24375363; H⁴ .32500484; p1⁵ 1.02499952; p1⁶ 1.22999942; p2³ .70408959; H⊗p1 .28625111; H⊗p2 .31594774. w2 53 any_R_J/R2/Rphi/Rrep≤0 all False hierarchy true; w1 23+9 positive; w4 22 positive | **lab positive; unproved uniform** |
| J3 | **Tensor additivity** | R_J additive≤1e−12: H^{⊗m}=m*.08125121, p1^k=k*.20499990, uniform=n*.70359941; products positive linear | **proved additivity + lab** |
| P1 | **Per-coordinate margins** | Energy-weighted target_i=E[a_i]ln1/s, delta_i=−ln(E C_i)−target_i, sum=R_J. H [.381276,−.150012,−.150012]; Hdef [.47483,−.15410,−.15410]; S62 [.17993,.03920,−.00838]; S65 [.18942,.05580,−.01279]; p* [.11786,.08566,.04921]; p2 [.18722,.04748]; p1 .205; S20 [.14278,.05061]. Per-coordinate positivity false; 6 rows individual negative drift; equal-share margins also negative late | **negative pointwise** |
| P2 | **Prefix/grouped drift** | All prefix cumulative drift positive w4 (prefix nonpositive list empty; p2 minprefix .187221,H .081251,S62 .179926,S20 .142777); no potential/KKT proof; H levels2+3 grouped drift −.300024 negative ⇒ no termwise/grouped positive theorem | **empirical only** |
| RF | **Candidate R_full** | C_full=E[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W² (old candidate, EZ≠C_full); R_full=−ln C_full−target positive tests; aggregate R_full≤R2 all32 w1 rows but per-x fails p2 11/21 (x=4 .9101<.9889 etc), S20 6/20; w3 arbitrary-joint counterexample q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 gives E lnZ−lnC_full=−.056048 fail; structured q held candidates+3000 random V2 p but unproved. Not ordered vs R_J/R_rep. Unproved candidate only, NOT valid; not used | **unproved/not valid** |
| T1 | **Proof attempt** | Tried inductive slicing, coordinate-chain H(Y|X)=ΣEH(q_i), per-coordinate/prefix margins, potential/drift, KKT residuals W^{⊗n}p≥m1 verified ~1e−16, tensor additivity. No valid uniform bound/induction/counterexample. Obstructions: no pointwise per-coordinate (H deterministic levels), KKT no lower bound E C_i, Hessian/convexity fails at H, tensor only products vs nonlinear p2/S62/S65, R_J vs R_rep not ordered, H grouped drift negative. Invalid support-E L not used | **open** |
| C1 | **Conditional chain** | R_J≥c n ⇒ R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7; H c=.02708374→β≈.02258. All conditional/unproved | **conditional** |
| A1 | **Audit (w5)** | PTC PASS 5/5: per-level Jensen R_J≤R2; hierarchy; pilot R_J; tensor additive; audit w1–w3. No negative; per-coordinate fails H; no invalid support-E L | **audit PASS** |

## Verdict

- **New valid intermediate `R_J=Σ−ln(E C_i)−target≤R2`**: positive at every
  tested point; min `+.0812512111` at H u1 (`c=.02708374`); tensor additive,
  positive linear on products; no `R_J≤0`. Valid by Jensen per level.
- **No uniform inductive/coordinate-chain proof of R_J≥c n, R2≥c n, or
  R_phi≥c n; no certified counterexample.** Per-coordinate positivity fails;
  prefix sums positive empirically only; candidate `R_full` unproved/not valid.
  Invalid support-E L not used. If uniform R_J/R2 positive ⇒ positive weak
  TRMI and conditional Θ<θ; no unconditional Theta bound; corridor unchanged;
  EOH out of scope.
