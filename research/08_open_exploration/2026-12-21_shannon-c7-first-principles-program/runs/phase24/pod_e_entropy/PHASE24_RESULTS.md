# PHASE 24 RESULTS — Pod E: B1 positive on wider P2 samples (new min .1703205); no counterexample; no exact proof/SOS/interval cert

**Program:** Shannon C7 first-principles program · **Phase:** 24 (goal round 23)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-141`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Bottom line

1. **No B1≤0 found on P2; B1 remains positive on all wider samples. New sampled
   minimum `.1703205175864` at LP_1 (gauss_1) support25**, below prior
   `.17877708`: w2 1488 P2 points; LP_1 `EC=[.66397660,.84252001]`,
   target `.3231828657`, `B2=.2391763521`, `R_J=.2576833623`; 22 points below
   prior min `.17877708`. w4 800 distinct random LP vertices min
   `.171582641566` at V125 support25 (`B2=.256550332`, `R_J=.287515917`);
   5 vertices have B1≤p2 B1 `.181092`. No `B1≤0`/counterexample. **p2 remains
   sampled min B2/R_J `.2261146694/.2346965315`**, with B1 `.1810922014`.
2. **w3 B1 rational formula and concavity-like segments:** w3 derived/verified
   B1 rational formula, p2 EC=[.739722,.850667], B1 `.181092201`;
   `EC1=m^{-2}Σ P_ab w(a,y1)² r_b(y1)²`, `EC2=m^{-1}Σ P_ab w(a,y1)
   [Σ w(b,y2)² P_{y1,y2}²]/r_b(y1)`, E[a] quadratic, B1=2−EC1−EC2−E[a]ln(1/u).
   w3 added 250 random LP vertices min B1 `.180068997` support22, mean
   `.237160`, no negative. 198 random vertex segments B1 concave-like
   198/198 (mid>avg; second diffs mean −.0929,−.0823,−.0938; nonlinear);
   no concavity theorem; full vertex enumeration missing. Targeted
   p2→uniform t=.01 B1 `.19052087`; p2→p1² t=.01 B1 `.18859312`.
   SLSQP/Powell convex-hull runs return p2 B1 `.181092–.2032`, not sampled
   global LP_1 `.1703205`; B1 minimization differs from B2/R_J (p2 still min
   B2/R_J). (w5 audit flagged an earlier w3 fixed-p2 EC-duplication bug
   B1=.292036566; w3 corrected output now has p2 EC [.739722,.850667],
   B1 .181092201 and corrected p2 segments; w5/w2/w4 values unaffected.)
3. **Coverage:** w2 290 variable-support LP vertices (120 Gaussian+90 sparse
   k=1,2,3,5,8,12,20,30,49 +80 max-atom; supports21,23,24,25); 115 vertex pairs
   ×5 interpolation=575 edge points min `.1703205`; 120 random convex
   mixtures; 400 boundary rays from uniform in kerW2; deformed directions from
   p2/LP_1; slopes at p2 all positive `.81052–1.12381`. w4 800 vertices
   support histogram21:1,22:4,23:35,24:130,25:630; 300 mixtures min
   `.248581728`; rays p2→20 vertices t=.01/.05/.1/.25 min `.186241073`;
   p2 min B2/R_J; no negative. All nonexhaustive.
4. **Explicit formulas/status:** w4 recorded explicit P2 rational-in-(p,u1)
   formulas/denominators (m=θ^{-2}; EC_i rational; B1=2−EC1−EC2−E[a]ln(1/u1)).
   No rational/algebraic certificate, SOS/Handelman/Lasserre, interval B&B,
   dual/separation, or concavity proof. Vertex sampling nonexhaustive; support
   structure up to25 observed. B1 fails at n3 H `−.037884` and H×H `−.075768`
   but those are not P2; a P2-only proof is not a global H argument. B1≤B2≤R_J
   verified all tested.

## 1. Analytic/SOS obstruction and missing lemma

- w3: B1 rational formula; 250 new LP vertices min .180068997; 198 random vertex segments concave-like but concavity unproved; no low-degree SOS/tangent cert; vertex enumeration incomplete; earlier w5 fixed-p2 EC-duplication bug corrected in w3 output (p2 B1 .181092201). w4: no rigorous SOS/interval
  cert or positive certified lower bound, no dual/separation. w1/w2/w4
  numerical/lab only.
- **Missing lemma:** exact proof `B1≥0` on all P2 (then B2>0 and R_J>0 on
  P2), via concavity/min-at-vertices theorem + complete vertex/extreme-point
  characterization, or certified rational SOS/interval B&B; or certified P2
  counterexample `B1<0` (none). Even B1≥0 on P2 is not all-n/window proof.
  Invalid support-E L not used.
- If uniform R_J≥c n (or B2/B1) proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒
  conditional Θ<θ via Phase-7; all conditional/unproved; no unconditional
  Theta bound.
- w5 PTC harness PASS (report has checks core.constants; evaluator.B1_hierarchy;
  B1.vertex83_min; audit.phase24_member_claims; audit.phase24_inventory);
  report's old vertex83 min `.17877708` is superseded by w2 `.1703205176`
  (LP_1) and w4 `.171582642` (V125); no negative B1/B2/R_J. w1/w3/w5 docs present; w5 flagged earlier w3 fixed-p2 EC-duplication bug
  (now corrected in w3 output to B1 .181092201); w2/w4/w5 values unaffected.
  Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
