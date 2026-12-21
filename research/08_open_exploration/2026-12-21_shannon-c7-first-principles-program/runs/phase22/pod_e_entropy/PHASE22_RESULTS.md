# PHASE 22 RESULTS — Pod E: R_J positive all wider tests; new valid mean-Taylor B2>0 min H +.04705; variance helps only R2

**Program:** Shannon C7 first-principles program · **Phase:** 22 (goal round 21)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-134`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Bottom line

1. **No negative `R_J` and no point below H `+.0812512111` found** in wider
   search/optimization. Known minimum remains H n3 u1 (`R_J/n=.02708374`;
   H×H `.16250242`; H s=.6 `.16662106`; p1 `.20499990`; p2 `.23469653`;
   S62 `.21074461`; S65 `.23244166`; p* `.25273391`; S20 `.19338871`;
   uniform n1/2/3 `.70359941/1.40719882/2.11079823`; BranchA `.20850467`).
   No uniform proof of `R_J≥c n`.
2. **New valid mean-Taylor lower bound `B2`:** for `x∈(0,1]`,
   `−ln x≥(1−x)+(1−x)²/2`. With `z_i:=1−E C_i`,
   **`B2:=Σ_i[z_i+z_i²/2]−target ≤ R_J`** valid. **B2 positive at all 16
   tested candidates; minimum H `+.047050743`**; H×H `.094101485`; Hdef
   `.113497399`; S20 `.189770421`; p1 `.194528442`; S62 `.204982353`; S65
   `.225526`; p2 `.226114669`; p* `.249404615`; p1³ `.583585`; uniform n1
   `.530125`, n3 `1.590374`; p1⁶ `1.167171`. Linear `T1=Σ(1−E C_i)−target`
   fails only at H `−.037884` (and H×H `−.075768`); passes Hdef `+.004528`,
   S62 `.168173`, p* `.219403`, p2 `.181092`, S20 `.163242`, uniform
   `.981709`. Minimum truncation order making B positive is K=2 at H/H×H,
   K=1 otherwise. At H `EC=[.587847,1,1]`, `Var=0`; quadratic **mean-curvature**
   term `½(.412153)²=.084935` flips linear failure to positive; higher terms
   sum to R_J `.081251` (B2 .047051, B3 .070388, B4 .077602).
3. **Variance/second-moment correction:** `Var(C_i)` nonzero at p2/S20/S62/
   S65/p* (e.g. p2 `[.042144,.036924]`, S62 `[.032358,.035445,.023520]`,
   p* `[.041501,.032433,.030474]`, p1 `.051377`), zero at H/H×H/Hdef/uniform.
   `T_K^mom=Σ E[(1−C_i)^k]/k−target` with `T_2^mom=B2+½ΣVar(C_i)` is valid
   for **R2 only**, NOT for R_J. **`B2+½ΣVar(C_i)≤R_J` is FALSE**:
   S62 `.250644>R_J .210745`; p2 `.265648>.234697`; S65 `.273428>.232442`;
   p* `.301609>.252734`; S20 `.227883>.193389`; p1 `.220217>.2049999`;
   w5 notes exceeds R_J at 13/19 rows. It satisfies `≤R2` all tested (w3/w4).
   So variance/second moments help R2 truncations, not the mean-only R_J
   lower bound; mean-only series is the valid R_J route.
4. **Moments/covariances:** H unique T1 mean negative. S62 Cov
   `(−.005692,−.008812,+.0005)`; S65 `(−.00917,−.004059,+.002018)`; p*
   `(+.009747,+.001275,+.007896)`; p2 Cov `−.011758`; S20 `−.007287`.
5. **Wider search/optimization (all no negative/below-H):** w1 n1 p1 min
   `.2049999034`; n2 p2 min `.2346965315` (17 starts); n3 H min `.0812512111`
   (1200 mixtures+200 kernel directions); products n4–6 positive H×H
   `.16250242`. w2 449 points: n3 120 random LP vertices+120 mixtures+80
   deformed-H directions `(1−t)H+tq`, t=1e−4..0.9; n2 80 LP+30 mixtures;
   other s Hdef R_J at .56/.57/.58/.59/.60 = `.090034/.108056/.126851/
   .146385/.166621`; n3 grid at .56/.58/.60 = `.431768/.280415/.252734`;
   n2 grid min `.19217031` at s=.60; nonproduct n6 λ=.8 R_J `.51496632`
   (/n=.08582772, EC `[.507745,.785630,.926380,.531042,.920563,.989483]`),
   λ=.5 `.74813596`. Nonexhaustive.
6. **Analytic obstruction (w3):** pointwise B2 never holds all prefixes: with
   p=Pr(adjacent|prefix), z≥2p(1−p), minimal-z `h(p)=2p(1−p)+½[2p(1−p)]²−
   p ln1/s<0` for `p>.75187` (u1), h(1)=−.58886. Deterministic-adjacent rows
   p=1 have z=0 while energy share positive; H levels i=2,3 have these with
   target share `.150012` each, paid only by i=1 z=.412153 term `.497063` vs
   total target `.450037`. KKT/coverage/support≤3 give no relation of
   E C_i/z_i to E[a]; H boundary; ordinary Hessian unusable. Exact missing
   lemma: global KKT/potential compensation bound `B2≥E[a]ln1/s+c n` (or
   `B2≥0`), e.g. prefix surplus `S_L=Σ_{i≤L}[z_i+z_i²/2−p_i ln1/s]≥φ(L)`
   (H prefix sums .347,.197,.047 empirical only). No uniform proof; no
   counterexample to R_J/B2.

## 1. Audit / missing lemma

- w5 PTC harness **PASS 5/5** (RJ.known_values_min; moments.truncated_ln_bounds;
  moments.mean_series_RJ_bound; audit.phase22_member_claims;
  audit.phase22_inventory): independent R_J min H `.0812512111` (per n
  `.027083737`); all 19 rows positive; no negative/below-H; tensor additive
  H×H `.162502422=2H`; B2 positive all rows min H `.04705074`; B2≤R_J≤R2;
  T_K^mom valid only R2 and exceeds R_J 13/19 rows (correction flagged).
- w1 moments/H special; w2 449-point wider search; w3 analytic obstruction
  and correction; w4 16 candidates moments/B2/correction.
- **Missing lemma:** prove `R_J≥c n>0` (or `B2=Σ[z_i+z_i²/2]−target≥c n`)
  uniformly via global KKT/potential/prefix compensation, since pointwise B2
  fails at deterministic-adjacent rows; or find certified-global counterexample
  `R_J≤0` (none). Invalid support-E L not used. If R_J≥c n proved ⇒
  H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (H R_J c=.02708374
  gives β≈.02258). All conditional/unproved; no unconditional Theta bound.
  Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
