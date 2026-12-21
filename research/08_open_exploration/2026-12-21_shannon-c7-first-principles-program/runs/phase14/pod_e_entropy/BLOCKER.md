# BLOCKER (Phase 14) — sequential scalar collision bound survives all tests; uniform proof missing

**Task:** `task-112` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Status — NOT dead; positive at all tested points

Definitions: `q_i(·)=Pr_q(Y_i=· | X=x, Y_{<i}=y_{<i})` (7-symbol conditional
rows, support `<=3`: `y_i in {x_i,x_i±1}`); chain rule
`H(Y|X)=Σ_i E H(q_i)` and `H−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s)` (verified
`<=7e−14`); `C_i=Σ q_i²`; `φ(C)=min Shannon entropy of a 7-symbol distribution
with collision C` (two-valued minimizers, `m<=7,k` enumeration;
`φ(1/7)=ln7`, `φ(.2)=ln5`, `φ(.5)=ln2`, `φ(1)=0`; `φ(C)>=−lnC>=1−C`).
`R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s)`; `R2=Σ_i E[−ln C_i]−nΛ_n ln(1/s)`.

**Pilot (all requested points) independently reproduced — all POSITIVE
(R_phi; Ephi, target, EH, gap, loss in PHASE14_RESULTS.md/json):** p1 n1
`+.32795693`; p2 n2 `+.43168535`; p1² `+.65591386`; p1³ n3 `+.98387080`;
p1⊗p2 n3 `+.75964228`; H n3 u1 `+.15249066` (**minimum; c=Rphi/n=.05083022**);
H s=.6 `+.19729846`; uniform n1/n2/n3 `+.73993289/+1.47986578/+2.21979867`.
H×H n6 `+.30498132 = 2*H`; H³ `+.45747199`; `H^{⊗m}=m*.15249066>0` all m≥1;
p1⁴ `+1.31182773`; p1⁵ `+1.639785`; p2² `+.86337070`; p1²⊗p2 `+1.08759921`.

**Wider coverage all positive (no R_phi<=0):** S62 `+.40748063`; **S65
`+.43965000`** (w1/w2/w5 exact KKT m=.02876547253323668; w4's `.42944103` is
an outlier with wrong/different support m=.028770445614 — do not cite w4 S65;
its min H u1 and all-positive conclusion unaffected); p* `+.48309750`; n2 S20
s=.6 `+.35922273`; S20² `+.71844545`; n1 BranchA `+.32912720`; K^perp n4
`+.94504581`. w2 76 points (30 n2 LP +10 mixtures, 15 n3 LP +8 mixtures, plus
products/pilot) all positive min H u1; w4 21 points all positive min H u1.
Product/tensor scaling exact: `q_{p⊗r}=q_p⊗q_r`, C_i sequence concatenates,
`R_phi` and `R2` additive; `φ` itself not additive.

## 2. Per-level collisions and bounds

Per-level `E C_i`: p1 `[.709737]` range `[.364666,1]`; p2 `[.739722,.850667]`;
p1³ `[.709737×3]`; p1⊗p2 `[.709737,.739722,.850667]`; H u1 `[.587847,1,1]`
ranges `[.587847,.587847],[1,1],[1,1]`, E H `[.744072,0,0]`, Eφ
`[.602528,0,0]`; H s=.6 `[.533161,1,1]`; uniform `.362994` all levels;
S62 `[.770136,.874110,.929762]`; S65 `[.759284,.856054,.932274]`; p*
`[.831871,.859100,.890986]`; n2 S20 `[.803039,.880569]`. Many conditional
collisions reach 1 (deterministic next symbol).

**Simple bound `φ(C)>=1−C` FAILS at H:** `Σ(1−E C_i)=.412153` vs target
`.450037` ⇒ `−.037884` negative, despite true `Rphi=+.152491`. Cannot prove
wildcard this way.

**Stronger Rényi-2 bound `φ(C)>=−ln C` PASSES all tested rows:** R2 values:
p1 `.263963`; p2 `.311469`; p1² `.527926`; p1³ `.791889`; p1⊗p2 `.575432`;
H u1 **`.08125121`** (min; `c2=.02708374`); H s=.6 `.166621`; uniform n1/2/3
`.703599/1.407199/2.110798`; S62 `.28790137`; S65 `.315645`; p* `.34380106`;
n2 S20 `.262098`. Min R2 positive at H u1. So a cleaner sufficient target is
**`Σ_i E[−ln C_i]>=nΛln(1/s)+c n`** (then `H(Y|X)>=Σ E H2(q_i)>=...`,
`H−L>=c n`). Still unproved. `φ(C)` is strictly above `−ln C` often (e.g.
`C=.588`: `φ=.60236` vs `−ln C=.53103`); exact φ is close to H(q_i) at
p1/p1³ (loss .00042/.00126), loses more at H (.14154) and uniform (.0067-.02).

**Best known uniform caps from H:** `c<=.05083022098` (φ), `c_2<=.02708373703`
(−ln C).

## 3. Obstruction / missing lemma

- **No pointwise per-coordinate proof (w3):** `q_i` support≤3, `C_i>=1/3`;
  w3 notes `C_i<=1−2p+2p²`, `−ln C_i>=g(p)=−ln(1−2p+2p²)`, but
  `g(p)<p ln(1/s)` for `p>p*` (`.7629` at u1, `.7899` at .6); at H n3 levels
  i=1,2 are deterministic adjacent (`C=1, φ=0, E_adj=.254749`) with the energy
  cost paid at i=0 (`Eφ=.602528`). **A global cross-coordinate/prefix argument
  is needed.**
- `C_i` can equal1; only the average/entropy-carrying levels can carry the
  bound. H u1 tightest: only level1 contributes `E H2=.531288` vs target
  `.450037`, margin `.081251`.
- **Missing lemma:** prove `R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s)>=c n>0` uniformly
  for all window global minimizers, or weaker
  `R2=Σ_i E[−ln C_i]−nΛln(1/s)>=c n`, or any weak entropy gap, using sequential
  conditional collision structure + KKT/global optimality; **or find a
  certified-global candidate with R_phi<=0** (none among tested).
- **If proved:** `R_phi>=c n` ⇒ `H−L>=c n` ⇒ `TRMI(beta=c/ln theta)>0` with
  `beta` positive (H c gives `.04239`; R2 c2 gives `.02258`) ⇒ conditional
  `Theta<theta` via Phase-7 integration. All conditional/unproved; no
  unconditional Theta bound. w5 PTC harness PASS 6/6 (pilot reproduced within
  6e−6, chain residual≤5.4e−14, φ bounds/enumeration checked, S65 outlier
  correction). Global certification unchanged: K1 n=2 `.092765173` gap
  `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH
  out of scope.
