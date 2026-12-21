# BLOCKER (Phase 18) — direct search finds no R_J≤0/R_full≤0 and no below-H point; uniform proof open

**Task:** `task-123` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Status

**No `R_J≤0` or `R_full≤0` found; no point below H u1 `+.0812512111` found;
no certified counterexample; no uniform proof.** Searches finite/non-exhaustive
over P3 (dim218) and P6. Known minimum of both remains H n3 u1; H×H
`.16250242`; H s=.6 `.16662106`.

**Phase-17 correction:** `R_full=−ln C_full−target`,
`C_full=Σ_x p_x C_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²`, **is a valid lower
bound on H−L** via `H(Y|X)≥E_x(−ln C_x)≥−ln E_x C_x`; `R_full` and R2 are
**not ordered** in general. w3's Phase-17 arbitrary-joint “counterexample to
R_full≤R2” was sign-reversed and is retracted (`E[−lnZ]=.368706>.312658=
−ln C_full` ⇒ R_full=.312658≤R2=.368706). All tested structured rows satisfy
R_full≤R2 empirically, but validity is only R_full≤H−L. `R_J=Σ−ln(E C_i)−
target≤R2` valid by per-level Jensen. Both are valid search targets.

## 2. Direct optimization/search results (all positive; none below H)

- **w2 n3 face:** `W_3p=θ^{-3}1`; rank(W3)=125; nullity/face dim=218=7³−5³;
  `p=H+Nz`. 98 points = 15 base (H,uniform,interior .99H+.01U,p1³,p1⊗p2,10
  random LP vertices)+80 random convex mixtures. `any_RJ_le_0=False`,
  `any_Rfull_le_0=False`; min both H `.0812512111`. **Right slopes at H along
  (1−t)H+tq (t=1e−4) all positive:** R_J `1.81757–2.19117` (LP_3 min,
  uniform max); R_full `1.08918–1.22579` (LP_3 min, LP_2 max; uniform/p1³/
  p1⊗p2 ≈1.1863). Minimum along all tested full segments t∈(0,1] >H (R_J
  `.08143–.08147`, R_full `.08136–.08137`). SLSQP convex hull R_full
  `.0812512120` above H, R_J `.0812612356`; Powell R_full `.0812512111`=H;
  interior nullspace projected-gradient R_full `.09323800→.08173124` toward H
  boundary never below; finite-diff gradient norm `9.1577`, maxabs `1.66763`,
  min p≈1.18e−6.
- **w1 n1/n2:** fast evaluator validated ≤1e−13. n1 SLSQP multistart p1 min
  R_J=R_full `.2049999034`. n2 SLSQP multistart p2 min R_J `.2346965315`,
  R_full `.2609146756`. n3 sampling (500 mixtures, lines, 100 kernel
  directions) keeps H min `.0812512111`. No below-H/negative.
- **w4 LP/mixtures:** n2 60 distinct random LP vertices min R_J `.29334439`
  (LPvertex43; R_full `.26174244`); 80 mixtures min `.60897384`. n3 25 LP
  vertices min R_J `.48759280` (R_full `.45416616`). H mixtures with uniform/
  p1³/p1⊗p2 at t=.01/.05/... all above H (t=.01 R_J `.100447–.103200`,
  R_full `.093238–.093253`). n4 products: p2² `.46939306/.52182935`; p1⁴
  `.81999961` both; p1²⊗p2 `.64469634/.67091448`; p1⁵ `1.02499952`; S20²
  `.38677742/.42056996`. **n6 R_full mixtures around H×H base `.162502423`:**
  with coset t=.001/.01/.05/.25/.5 ⇒ `.163888/.176515/.235915/.586117/
  .865219`; with uniform t=.001/.01/.05/.25/.5/1 ⇒ `.163222/.169894/.203830/
  .489126/1.192521/4.221596`; all ≥base. s=.6 positive: S62 `.21074461/
  .24157123`; S65-orig `.23244166/.25948500`; p* `.25273391/.23834819`; S20
  `.19338871/.21028498`; Hdef `.16662106` both. Tensor additivity verified:
  H×H=2H, p2² R_full=2×.26091468, p1⊗p2=.20499990+.26091468, p1⁵=5×.20499990.
- **w3 rays:** H→uniform t=.001 R_J `.083443`/R_full `.082439`; t=.01
  `.103200/.093238`; t=.1 `.304255/.212640`. H→p1³ t=.001 `.083299/.082439`;
  t=.01 `.101608/.093253`; t=.1 `.273893/.213107`. H→p1⊗p2 t=.001
  `.083182/.082439`; t=.01 `.100447/.093247`; t=.1 `.262730/.212292`. H
  boundary local min along tested rays; R_full nonmonotone along H→p1³ but
  >H. Tensorization: R_J/R_full additive on products, C_full multiplicative;
  if H minimizes P3 then H×H product subset P6; non-product P6 not covered.

## 3. Obstruction / missing lemma / audit

- No uniform proof: per-level delta at H `(+.381276,−.150012,−.150012)`;
  S62/S65 level3 negative; R_full has no per-level split; C_i∈[1/3,1], C_i=1
  deterministic attained; no KKT/PZ/potential link; H boundary kink no ordinary
  Hessian. Best known caps `.02708374` for both at H/H×H.
- **Missing lemma:** prove uniformly on window global minimizers
  `R_J≥c n>0` or `R_full≥c n>0` (or R2/Rphi directly), via global
  cross-coordinate/potential/KKT/optimization certificate; or find certified
  counterexample `R_J≤0`/`R_full≤0` (none). Direct finite search no below-H
  point; H global minimizer over full 218-dim face/P6 remains open.
- Any c>0 ⇒ `H−L≥c n` ⇒ `TRMI(c/lnθ)>0` ⇒ conditional `Θ<θ` via Phase-7
  (H c=.02708374 gives β≈.02258). All conditional/unproved.
- w5 PTC harness **PASS 6/6**: core.constants; evaluator.known_values_and_
  validity; R_full.non_ordering_witness; tensor.additivity;
  audit.phase18_member_claims; audit.phase18_inventory. w5 report generated
  before w2 finished, but w2 docs/outputs are present and root uses w2 data.
- Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional
  Theta claim; EOH out of scope.
