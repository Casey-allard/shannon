# BLOCKER (Phase 22) — R_J positive all wider tests; mean-Taylor B2 positive min H +.04705; variance only helps R2; analytic proof missing

**Task:** `task-134` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. No negative R_J / no below-H point in wider search

Known minimum remains H n3 u1 **`R_J=.0812512111`** (`R_J/n=.02708374`;
H×H `.16250242`; H s=.6 `.16662106`; p1 `.20499990`; p2 `.23469653`;
S62 `.21074461`; S65 `.23244166`; p* `.25273391`; S20 `.19338871`;
uniform n1/2/3 `.70359941/1.40719882/2.11079823`; BranchA `.20850467`).
w1: n1 p1 min `.2049999034`; n2 p2 min `.2346965315` (17 starts); n3 H min
`.0812512111` (1200 mixtures+200 kernel directions); products n4–6 positive
H×H `.16250242`. w2 449 points no `R_J≤0`, no below-H: n3 120 random LP
vertices+120 mixtures+80 deformed-H dirs `(1−t)H+tq`, t=1e−4..0.9; n2 80
LP+30 mixtures; other s Hdef .56/.57/.58/.59/.60 R_J
`.090034/.108056/.126851/.146385/.166621`; n3 grid .56/.58/.60
`.431768/.280415/.252734`; n2 grid min `.19217031` at .60; nonproduct n6
λ=.8 R_J `.51496632` (/n=.08582772, EC `[.507745,.785630,.926380,.531042,
.920563,.989483]`), λ=.5 `.74813596`. Nonexhaustive; no counterexample.

## 2. New valid mean-Taylor B2 and moments

For x∈(0,1], `−ln x≥(1−x)+(1−x)²/2`. With `z_i=1−E C_i`,
**`B2:=Σ_i[z_i+z_i²/2]−target ≤R_J` valid. B2 positive all 16 tested; min H
`+.047050743`**; H×H `.094101485`; Hdef `.113497399`; S20 `.189770421`; p1
`.194528442`; S62 `.204982353`; S65 `.225526`; p2 `.226114669`; p*
`.249404615`; p1³ `.583585`; uniform n1 `.530125`, n3 `1.590374`; p1⁶
`1.167171`. Linear `T1=Σ(1−E C_i)−target` fails only at H `−.037884` and
H×H `−.075768`; passes Hdef `+.004528`, S62 `.168173`, p* `.219403`, p2
`.181092`, S20 `.163242`, uniform `.981709`. Minimum truncation order making
B>0 is K=2 at H/H×H, K=1 otherwise. At H `EC=[.587847,1,1]`, `Var=0`; quadratic
**mean-curvature** term `½(.412153)²=.084935` flips linear failure positive;
higher terms sum to R_J: B2 `.047051`, B3 `.070388`, B4 `.077602`, R_J `.081251`.

Moments: Var nonzero p2 `[.042144,.036924]`, S62 `[.032358,.035445,.023520]`,
S65, p* `[.041501,.032433,.030474]`, S20, p1 `.051377`; zero at
H/H×H/Hdef/uniform. Cov: p2 `−.011758`; S62 `(−.005692,−.008812,+.0005)`;
S65 `(−.00917,−.004059,+.002018)`; p* `(+.009747,+.001275,+.007896)`;
S20 `−.007287`.

**CORRECTION:** `T_K^mom=ΣE[(1−C_i)^k]/k−target` uses variance and is valid
for **R2 only, NOT R_J**. `T2^mom=B2+½ΣVar(C_i)` exceeds R_J at p1 `.220217>
.2049999`, p2 `.265648>.234697`, p1² `.440434>.4099998`, p1³ `.660651>
.6149997`, p1⊗p2 `.485865>.4396964`, S62 `.250644>.2107446`, S65 `.273428>
.2324417`, p* `.301609>.2527339`, S20 `.227883>.1933887`, BranchA `.223424>
.2085047`, p1⁴ `.880867>.8199996`, p2² `.531297>.4693931`, p1²⊗p2 `.706082>
.6446963` (13/19 rows w5). It satisfies ≤R2 all tested (w3/w4). So
**variance/second moments help R2, not mean-only R_J**; `B2+½ΣVar≤R_J` is
FALSE. At H Var=0 equal B2.

## 3. Analytic obstruction / missing lemma / audit

- Pointwise B2 never holds all prefixes (w3): p=Pr(adjacent|prefix),
  z≥2p(1−p), minimal-z `h(p)=2p(1−p)+½[2p(1−p)]²−p ln1/s<0` for `p>.75187`
  (u1), h(1)=−.58886. Deterministic-adjacent rows p=1 have z=0 while energy
  share positive; H levels i=2,3 have target share `.150012` each, paid only
  by i=1 z=.412153 term `.497063` vs total target `.450037`. KKT/coverage/
  support≤3 give no relation of E C_i/z_i to E[a]; H boundary; ordinary
  Hessian unusable.
- **Missing lemma:** global KKT/potential compensation bound
  `B2≥E[a]ln1/s+c n` (or `B2≥0`), e.g. prefix surplus
  `S_L=Σ_{i≤L}[z_i+z_i²/2−p_i ln1/s]≥φ(L)` (H prefix sums .347,.197,.047
  empirical only); or direct R_J≥c n; or certified-global counterexample R_J≤0
  (none). Invalid support-E L not used.
- w5 PTC harness **PASS 5/5** (RJ.known_values_min; moments.truncated_ln_bounds;
  moments.mean_series_RJ_bound; audit.phase22_member_claims;
  audit.phase22_inventory): independent R_J min H `.0812512111` (pern
  `.027083737`); all 19 rows positive; tensor additive H×H `.162502422=2H`;
  B2 positive all min H `.04705074`; K2 only R2 exceeds R_J 13/19 rows;
  no negative/below-H. w1 moments/H special; w2 449 points; w3 obstruction/
  correction; w4 16 candidates B2/K2.
- If R_J≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7
  (H c=.02708374→β≈.02258). All conditional/unproved; no unconditional Theta
  bound. Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
