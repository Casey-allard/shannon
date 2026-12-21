# PHASE 18 RESULTS — Pod E: direct search finds no R_J≤0 / R_full≤0 and no point below H; uniform proof still open

**Program:** Shannon C7 first-principles program · **Phase:** 18 (goal round 17)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-123`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; lab/exact where
marked.

## 0. Bottom line

1. **No `R_J≤0` or `R_full≤0` found; no point below H u1 (`+.0812512111`) found.**
   Known minimum of both remains H n3 u1. No certified counterexample; no
   uniform proof of positivity. Searches are non-exhaustive over P3 (dim218)
   and P6.
2. **Correction from Phase-17 synthesis recorded:** `R_full=−ln C_full−target`
   with `C_full=Σ_x p_x C_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²` **is a valid lower
   bound on `H−L`** (`H(Y|X)≥E_x(−ln C_x)≥−ln E_x C_x`); `R_full` and `R2` are
   **not ordered** in general. w3's Phase-17 arbitrary-joint “counterexample to
   R_full≤R2” was a sign error and is **retracted** (`E[−lnZ]=.368706>
   .312658=−ln C_full`, so `R_full=.312658≤R2=.368706`). All tested structured
   candidates satisfy `R_full≤R2` empirically only. R_full is valid as a
   lower bound on H−L, not necessarily ≤R2.
3. **Face optimization at n=3 (w2):** `W_3p=θ^{-3}1`, rank(W_3)=125,
   nullity/face dim=218=7³−5³; `p=H+Nz`. 98 points (15 base incl. H,uniform,
   interior .99H+.01uniform,p1³,p1⊗p2,10 random LP vertices +80 random convex
   mixtures) all min H. **Right slopes at H along `(1−t)H+tq`, t=1e−4, all
   positive:** R_J slopes `1.81757–2.19117` (LP_3 min, uniform max); R_full
   slopes `1.08918–1.22579` (LP_3 min, LP_2 max; uniform/p1³/p1⊗p2 ≈1.1863).
   Minimum along all tested full segments `t∈(0,1]` remains >H (R_J
   `.08143–.08147`, R_full `.08136–.08137`). SLSQP on convex hull of 10 base
   points: R_full `.0812512120` (above H), R_J `.0812612356` (iter-limit);
   Powell R_full `.0812512111` (=H). Interior nullspace projected-gradient of
   R_full: finite-diff gradient norm `9.1577` maxabs `1.66763`, line search
   reduces R_full `.09323800→.08173124` toward H boundary, never below;
   min p≈1.18e−6. No `R_J≤0/R_full≤0`, no below-H; not exhaustive.
4. **n=1/n=2 optimization (w1):** fast evaluator validated ≤1e−13. n1 SLSQP
   multistart: p1 min R_J=R_full `.2049999034`. n2 SLSQP multistart: p2 min
   R_J `.2346965315`, R_full `.2609146756`. n3 sampling (500 mixtures, lines,
   100 kernel directions) keeps H min `.0812512111`. No below-H/negative.
   w4: n2 60 distinct random LP vertices min R_J `.29334439` (LPvertex43;
   R_full `.26174244`), 80 mixtures min `.60897384`; n3 25 LP vertices min R_J
   `.48759280` (R_full `.45416616`); H mixtures all above H.
5. **n4–6 products/mixtures (w4):** n4 products: p2² R_J `.46939306`/R_full
   `.52182935`; p1⁴ `.81999961` both; p1²⊗p2 `.64469634/.67091448`; p1⁵
   `1.02499952`; S20² `.38677742/.42056996`. n6 R_full-only mixtures around
   H×H base `.162502423`: with coset t=.001/.01/.05/.25/.5 ⇒ `.163888/
   .176515/.235915/.586117/.865219`; with uniform t=.001/.01/.05/.25/.5/1 ⇒
   `.163222/.169894/.203830/.489126/1.192521/4.221596`; all ≥base. Tensor
   additivity verified: H×H=2H, p2² R_full=2×.26091468, p1⊗p2
   `.20499990+.26091468=.46591458`, p1⁵=5×.20499990. s=.6 known values
   positive: S62 R_J `.21074461`/R_full `.24157123`; S65-orig
   `.23244166/.25948500`; p* `.25273391/.23834819`; S20 `.19338871/.21028498`;
   Hdef `.16662106` both.
6. **w3 face rays:** H→uniform/p1³/p1⊗p2 convex rays increase; H→uniform
   t=.001 R_J `.083443`/R_full `.082439`; t=.01 `.103200/.093238`;
   t=.1 `.304255/.212640`. H→p1³ t=.001 `.083299/.082439`; t=.01
   `.101608/.093253`; t=.1 `.273893/.213107`; H→p1⊗p2 t=.001
   `.083182/.082439`; t=.01 `.100447/.093247`; t=.1 `.262730/.212292`.
   H boundary local min along tested rays (C=[.5878,1,1], no ordinary Hessian);
   R_full nonmonotone along H→p1³ but >H. Tensorization n3→n6: R_J/R_full
   additive on products, C_full multiplicative; if H minimizes P3 then H×H
   minimizes product subset P6, non-product P6 not covered (Phase-17 Pod S
   found none below H×H). Best caps `.02708374` for both at H/H×H.
7. **Obstruction/uniform proof:** no uniform proof of `R_J≥c n` or
   `R_full≥c n`. Per-level delta at H `(+.381276,−.150012,−.150012)`; S62/S65
   level3 negative; R_full has no per-level split; `C_i∈[1/3,1]`, `C_i=1`
   deterministic attained; no KKT/PZ/potential link; H boundary kink no
   ordinary Hessian. Missing lemma: prove uniformly on window global minimizers
   `R_J≥c n>0` or `R_full≥c n>0` (or R2/Rphi directly), or find certified
   counterexample. Any c>0 ⇒ `H−L≥c n` ⇒ `TRMI(c/lnθ)>0` ⇒ conditional
   `Θ<θ` via Phase-7. All conditional/unproved; no unconditional Theta bound.

## 1. Valid bounds / values summary

- Valid: `R_J=Σ_i−ln(E C_i)−target≤R2` (per-level Jensen);
  `R_full=−ln C_full−target≤H−L` (full-row Rényi-2 + Jensen, corrected);
  `R_rep≤R2≤R_phi≤H−L`. R_full not ordered vs R2 in general.
- Minimum known both R_J and R_full: H n3 u1 `.0812512111` (H×H `.16250242`;
  H s=.6 `.16662106`). R_J values from Phase 17; R_full values: p1
  `.20499990`; p2 `.26091468`; p1² `.40999981`; p1³ `.61499971`; p1⊗p2
  `.46591458`; H `.08125121`; uniform n1/2/3 `.70359941/1.40719882/2.11079823`;
  S62 `.24157123`; S65 `.25948500`; p* `.23834819`; S20 `.21028498`; H×H
  `.16250242`; n4 products above.
- w5 PTC harness **PASS 6/6 checks**: core.constants;
  evaluator.known_values_and_validity; R_full.non_ordering_witness;
  tensor.additivity; audit.phase18_member_claims; audit.phase18_inventory.
  Independently verified R_full validity/correction, known values, tensor
  additivity, w1–w4 positive/no-negative claims.

## 2. Status

**Direct search finds no falsification of R_J≥0 or R_full≥0 and no point below
H u1; no uniform proof.** Optimization coverage is finite/non-exhaustive over
the 218-dim P3 face and P6; H global minimizer over the full face remains
open. If `R_J` or `R_full` uniform positivity proved ⇒ positive weak TRMI and
conditional `Θ<θ`; negative would kill only that relaxation, not TRMI. Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*,
n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional Theta claim;
EOH out of scope.
