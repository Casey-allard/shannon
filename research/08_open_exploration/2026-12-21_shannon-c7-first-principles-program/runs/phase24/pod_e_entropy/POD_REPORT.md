# POD E REPORT — Phase 24 (goal round 23): B1 positive on wider P2 samples (new min .1703205); no counterexample; no exact proof/SOS/interval cert

**Program:** Shannon C7 first-principles program · **Phase:** 24 (goal round 23)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-141`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Outcome — B1 positive on all wider P2 samples, new lower min

`B1=Σ_i(1−E C_i)−target≤B2≤R_J≤R2≤R_phi`. **No `B1≤0` found.** New sampled
minimum **`.1703205175864` at LP_1 (gauss_1) support25** (w2), below prior
`.17877708`: `EC=[.66397660,.84252001]`, target `.3231828657`, B2
`.2391763521`, R_J `.2576833623`; 22 points below prior min. w4 800 random LP
vertices min B1 `.171582641566` at V125 support25 (B2 `.256550332`, R_J
`.287515917`); 5 vertices B1≤p2 `.181092`; 300 mixtures min `.248581728`;
rays min `.186241073`. w1 900 new LP vertices min B1 `.1725107027` support25
index370 (B2 `.25454354`, R_J `.28302427`); 1500 mixtures min `.18262228`;
100 lines concave-like min endpoint `.17251070`; 18 SLSQP starts same.
w3 250 new random LP vertices min `.180068997` support22, mean `.237160`, no
negative. **p2 remains sampled min B2/R_J `.2261146694/.2346965315`**, B1
`.1810922014`, EC `[.7397222878,.8506666526]`; p1² B1 `.3048044383`, B2
`.3890568830`, R_J `.4099998068`; uniform n2 B1 `.6544726661`, B2
`1.0602493856`, R_J `1.4071988216`; S20 s=.6 B1 `.1632417435`. B1 fails H n3
`−.037884`, H×H `−.075768` (not P2; P2 proof not global H).

## 2. Coverage/optimization

w2 1488 points: 290 variable-support LP vertices (120 Gaussian+90 sparse
k=1,2,3,5,8,12,20,30,49 +80 max-atom; supports21,23,24,25); 575 edge points
min `.1703205`; 120 mixtures; 400 boundary rays uniform+t v in kerW2;
deformed p2/LP_1; slopes at p2 all positive `.81052–1.12381`. SLSQP/Powell
convex hull return p2 B1 `.181092–.2032`, not LP_1 `.1703205`. w4 800
vertices support hist21:1,22:4,23:35,24:130,25:630; mixtures min `.248581728`;
rays min `.186241073`; p2 min B2/R_J. w3 250 LP vertices min `.180068997`;
198 random vertex segments B1 concave-like 198/198 (mid>avg; second diffs
mean −.0929,−.0823,−.0938 nonlinear); targeted p2→uniform t=.01 B1 `.19052087`,
p2→p1² `.18859312`. All finite nonexhaustive; no negative.

## 3. Analytic/SOS status, corrections, missing lemma, audit

w3 rational formula: `EC1=m^{-2}Σ P_ab w(a,y1)² r_b(y1)²`,
`EC2=m^{-1}Σ P_ab w(a,y1)[Σ w(b,y2)² P_{y1,y2}²]/r_b(y1)`, E[a] quadratic,
B1=2−EC1−EC2−E[a]ln(1/u), m=θ^{-2}. w5 flagged an earlier w3 fixed-p2
EC-duplication bug `B1=.292036566`; w3 corrected output now p2 EC
`[.739722,.850667]`, B1 `.181092201` and corrected p2 segments; w5/w2/w4
values unaffected. **No rational/algebraic certificate, SOS/Handelman/
Lasserre, interval B&B, dual/separation or concavity proof; vertex sampling
nonexhaustive (supports≤25 observed).** w3 concavity-like 198/198 empirical
only; full vertex enumeration missing.

**Missing lemma:** exact proof `B1≥0` on all P2 (then B2>0,R_J>0 on P2) via
concavity/min-at-vertices theorem + complete vertex/extreme-point
characterization, or certified rational SOS/interval B&B; or certified P2
counterexample `B1<0` (none). Even B1≥0 on P2 is not all-n/window proof;
invalid support-E L not used. If uniform R_J≥c n (or B2/B1) proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7; all conditional/
unproved; no unconditional Theta bound.

w5 PTC harness PASS (report checks: core.constants; evaluator.B1_hierarchy;
B1.vertex83_min; audit.phase24_member_claims; audit.phase24_inventory); old
vertex83 min `.17877708` superseded by w2 `.1703205176` LP_1 and w4
`.171582642` V125; no negative B1/B2/R_J; w1/w3/w5 docs present. Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
