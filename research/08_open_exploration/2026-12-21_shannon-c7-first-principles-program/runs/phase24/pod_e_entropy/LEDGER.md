# LEDGER (Phase 24) — Pod E, task-141

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `corrected`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-24 results | Status |
| :--- | :--- | :--- | :--- |
| B1 | **B1 wider samples/no negative** | No B1≤0 found; new sampled min B1 .1703205175864 at LP_1 (gauss_1) support25 (EC [.66397660,.84252001], target .3231828657,B2 .2391763521,R_J .2576833623); 22 points below prior .17877708. w4 800 distinct random LP vertices min .171582641566 at V125 support25 (B2 .256550332,R_J .287515917),5 vertices B1≤p2 .181092,300 mixtures min .248581728, rays min .186241073. w3 250 new LP vertices min .180068997 support22 mean .237160. p2 still min B2/R_J .2261146694/.2346965315 with B1 .1810922014; p1² B1 .3048044383; uniform .6544726661; S20 .1632417435 | **lab negative-coverage** |
| S1 | **Coverage/optimization** | w2 1488 points:290 variable-support LP vertices (120 Gaussian+90 sparse+80 max-atom supports21,23,24,25),575 edge points min .1703205,120 mixtures,400 boundary rays,deformed p2/LP_1; slopes at p2 .81052–1.12381 positive; SLSQP/Powell return p2 .181092–.2032 not LP_1. w4 800 vertices hist21:1,22:4,23:35,24:130,25:630; mixtures/rays as above; p2 min B2/RJ. Nonexhaustive | **lab** |
| C1 | **B1 concavity-like / w3 correction** | w3 rational formula EC1=m^-2ΣP_ab w(a,y1)²r_b(y1)², EC2=m^-1ΣP_ab w(a,y1)[Σw(b,y2)²P_{y1,y2}²]/r_b(y1),E[a] quadratic,B1=2−EC1−EC2−E[a]ln(1/u),m=θ^-2. 198 random vertex segments B1 concave-like 198/198 mid>avg, second diffs mean −.0929,−.0823,−.0938 nonlinear; no concavity theorem/full vertex enum. Targeted p2→uniform t=.01 B1 .19052087; p2→p1² t=.01 .18859312. Earlier w3 fixed-p2 EC-duplication bug B1 .292036566 flagged by w5; w3 corrected output p2 EC [.739722,.850667],B1 .181092201; w5/w2/w4 values unaffected | **empirical; corrected** |
| A1 | **Analytic/SOS status** | No rational/algebraic certificate,SOS/Handelman/Lasserre,interval B&B,dual/separation or concavity proof; explicit denominator formula recorded; vertex sampling nonexhaustive supports≤25; B1 fails H −.037884/H×H −.075768 not P2; B1≤B2≤R_J all tested. No proof/no counterexample | **open** |
| M1 | **Missing lemma** | exact proof B1≥0 on all P2 (then B2>0,R_J>0 on P2) via concavity/min-at-vertices theorem+complete vertex/extreme-point characterization or certified rational SOS/interval B&B; or certified P2 counterexample B1<0 (none). Even B1≥0 on P2 not all-n/window proof. Invalid support-E L not used | **open** |
| C2 | **Conditional chain** | uniform R_J≥c n (or B2/B1) ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; P2-only not uniform | **conditional** |
| A2 | **Audit (w5)** | PTC PASS checks core.constants; evaluator.B1_hierarchy; B1.vertex83_min; audit.phase24_member_claims; audit.phase24_inventory. Verified p2/p1²/uniform/p1/S20 B1; old min .17877708 verified; new minima .1703205176/.171582642 positive; no negative in 1488/800; w3 earlier fixed-p2 bug flagged and corrected in w3 output; no SOS/interval cert/counterexample | **audit PASS** |

## Verdict

- **B1 positive on all wider P2 samples; no B1≤0; new min `.1703205176`
  (LP_1 support25) below prior `.17877708`; no certified counterexample.**
  p2 remains sampled min B2/R_J `.2261146694/.2346965315` (B1 `.181092201`).
- **No exact proof B1≥0 on P2; no SOS/interval/concavity theorem; w3
  concavity-like 198/198 empirical and earlier fixed-p2 bug corrected.** B1
  fails H/H×H so P2 proof not global. Missing exact P2 proof/counterexample;
  no uniform/all-n proof; no unconditional Theta bound; corridor unchanged;
  EOH out of scope.
