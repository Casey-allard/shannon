# PHASE 14 RESULTS — Pod E: sequential full-row entropy / scalar collision bound survives all tests (unproved)

**Program:** Shannon C7 first-principles program · **Phase:** 14 (goal round 13)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-112`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

---

## 0. Bottom line

1. **Wildcard sequential full-row entropy / scalar collision bound is POSITIVE
   at every tested point and is NOT dead.** No `R_phi<=0` found among 76+21+
   pilot candidates (w2/w4/w1/w5). It remains **unproved uniformly**.
2. **Definitions tested:** `q_i(·)=Pr_q(Y_i=· | X=x, Y_{<i}=y_{<i})` is a
   7-symbol conditional row; chain rule `H(Y|X)=Σ_i E H(q_i)` and
   `H(p)−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s)` verified to `<=7e−14`. `C_i=Σ q_i²`;
   `φ(C)=min Shannon entropy of a 7-symbol distribution with collision C`
   (two-valued minimizers; `m<=7,k` enumeration; `φ(1/7)=ln7`, `φ(.2)=ln5`,
   `φ(.5)=ln2`, `φ(1)=0`; bounds `φ(C)>=−ln C>=1−C`). `R_phi=Σ_i Eφ(C_i)−
   nΛ_n ln(1/s)`. If `R_phi>=c n>0` uniformly then `H−L>=c n`, giving
   `TRMI(c/ln theta)>0` and conditional `Theta<theta` via Phase-7; no
   unconditional claim.
3. **Pilot values reproduced independently** (lead/w1/w2/w4/w5, agreement to
   displayed digits; w5 within 6e−6): table below. **Minimum R_phi is
   +.15249066 at H n3 u1 (`c=R_phi/n=.05083022`); next Hdef s=.6 +.19729846,
   H×H n6 +.30498132, p1 +.32795693, p2 +.43168535, p1³ +.98387080,
   p1⊗p2 +.75964228, uniform n1/2/3 +.73993289/+1.47986578/+2.21979867.**
   All positive.

| point | Ephi | target `nΛln(1/s)` | Rphi | EH | gap H−L | loss EH−Ephi |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| p1 n1 | .46581743 | .13786050 | **+.32795693** | .46623639 | .32837590 | .00041897 |
| p2 n2 | .66020421 | .22851886 | **+.43168535** | .67652935 | .44801049 | .01632514 |
| p1² n2 | .93163486 | .27572100 | **+.65591386** | .93247279 | .65675179 | .00083793 |
| p1³ n3 | 1.39745229 | .41358149 | **+.98387080** | 1.39870918 | .98512769 | .00125690 |
| p1⊗p2 n3 | 1.12602164 | .36637936 | **+.75964228** | 1.14276574 | .77638639 | .01674410 |
| H n3 u1 | .60252771 | .45003705 | **+.15249066** | .74407168 | .29403464 | .14154397 |
| H n3 s=.6 | .65960992 | .46231146 | **+.19729846** | .82138353 | .35907207 | .16177361 |
| uniform n1 | 1.04970262 | .30976973 | **+.73993289** | 1.05641799 | .74664826 | .00671537 |
| uniform n2 | 2.09940523 | .61953945 | **+1.47986578** | 2.11283598 | 1.49329652 | .01343074 |
| uniform n3 | 3.14910785 | .92930918 | **+2.21979867** | 3.16925396 | 2.23994478 | .02014611 |

## 1. Wider candidate coverage (all positive)

- **s=.6 candidates (w1/w2/w5 exact KKT supports):** S62 `Rphi=+.40748063`
  (Ephi .66529914, target .25781851, EH .67685482, gap .41903631, loss
  .011556); **S65 `Rphi=+.43965000`** (Ephi .70813756, target .26848756; correct
  exact KKT m=.02876547253323668); p* `+.48309750`; n2 S20 `+.35922273`;
  S20² `+.71844545`; n1 BranchA `+.32912720`; K^perp n4 `+.94504581`.
  **Correction:** w4's S65 row (`Rphi=.42944103`, m=.028770445614) is an
  OUTLIER using a different/wrong support/weights; w1/w2/w5 exact values agree
  on `.43965000`. w4's min remains H u1 and its all-positive conclusion
  unaffected; do not cite w4 S65.
- **u1 face/LP/random (w2 76 points):** p1, p2, p1², p1³, p1⊗p2, H, uniform,
  products plus n2 30 random LP vertices +10 mixtures, n3 15 random LP vertices
  +8 mixtures all Rphi>0; any_R_le_0=False; min overall +.15249066 H u1.
- **w4 21 points:** p1,p2,p1²,p1³,p1⊗p2,H,Hdef,uniform, S62,S65(outlier),p*,
  S20,S20²,K^perp, etc all positive; min H u1 .15249066, next H×H .30498133.
- **Product/tensor scaling exact/additive:** `q_{p⊗r}=q_p⊗q_r`, conditional
  `C_i` sequence concatenates, `R_phi` additive (and `R_2` too). Verified:
  H×H n6 `Ephi=1.20505542`, target `.90007410`, `Rphi=+.30498132`, EH
  `1.48814336`, gap `.58806927`, loss `.28308794 = 2×H`; H³ `+.45747199`;
  `H^{⊗m}` `Rphi=m*.15249066>0` for all m≥1; p1⁴ `+1.31182773`; p1⁵
  `+1.639785`; p1⁶ `+1.967742`; p2² `+.86337070`; p2³ `+1.295056`;
  p1²⊗p2 `+1.08759921`; p1²⊗p2² `+1.519285`; H⊗p1 `+.480448`; H⊗p2 positive.

## 2. Per-level collisions `E C_i` and ranges (w1,w4; exact-row support)

- p1 n1: `E C_1=.709737`, range `[.364666,1]`; E H=.466236, E φ=.465817.
- p2 n2: `[.739722,.850667]`, ranges `[.371973,.950817]`, `[.5,1]`; E H
  `[.448628,.227901]`; E φ `[.433916,.226288]`.
- p1³: `[.709737,.709737,.709737]`; p1⊗p2 `[.709737,.739722,.850667]`.
- H u1: `[.587847,1,1]` (ranges `[.587847,.587847],[1,1],[1,1]`); E H
  `[.744072,0,0]`; E φ `[.602528,0,0]`.
- H s=.6: `[.533161,1,1]`; E H/Eφ at level1 `.821384/.659610`.
- uniform n1–3: `E C_i=.362994` constant all levels; E H per level `1.056418`,
  E φ `1.049703`.
- S62: `[.770136,.874110,.929762]`, ranges `[.359681,1],[.395096,1],[.5,1]`;
  E H `[.376455,.194903,.105496]`; E φ `[.368142,.191660,.105496]`.
- S65: `[.759284,.856054,.932274]`; p* `[.831871,.859100,.890986]`; n2 S20
  `[.803039,.880569]`. Many conditional collisions reach 1 on prefixes with
  deterministic next symbol.

## 3. Proof attempts and obstructions

- **Simple bound `φ(C)>=1−C` is too weak at H:** `Σ(1−E C_i)=.412153` at H u1
  vs target `.450037` ⇒ gives `−.037884` NEGATIVE, despite true `Rphi=+.152491`.
  So `1−C` cannot prove the wildcard.
- **Rényi-2 bound `φ(C)>=−ln C` passes every tested row.** `R_2=Σ_i E[−ln C_i]
  −nΛln(1/s)` values: p1 `.263963`; p2 `.311469`; p1² `.527926`; p1³ `.791889`;
  p1⊗p2 `.575432`; H u1 **`.081251`** (min; `c2=.0270837`); Hdef `.166621`;
  uniform n1/2/3 `.703599/1.407199/2.110798`; S62 `.287901`; S65 `.315645`;
  p* `.343801`; n2 S20 `.262098`. All positive; min at H u1. Thus a cleaner
  sufficient analytic target is `Σ_i E[−ln C_i]>=nΛln(1/s)+c n` (then
  `H(Y|X)>=Σ E H2(q_i)>=...`, `H−L>=c n`). Still unproved; `φ` lies between
  `−ln C` and `H(q_i)` and is tight at p1/p1³.
- **No uniform lower bound on `Σ E φ(C_i)` or `Σ E[−ln C_i]` obtained.** C_i
  can be 1 at deterministic prefixes (H levels 2,3; ranges reach1 in most
  candidates), so per-level bounds are impossible; one must bound the average /
  entropy-carrying levels using the chain/KKT/global structure. H u1 is
  tightest with only level1 contributing: `E H2=.531288`, target `.450037`,
  margin `.081251`. Any proof must show at least this margin beyond `nΛln(1/s)`.
- **Why pilot is close:** `Eφ(C_i)` is very close to `H(q_i)` for p1/p1³
  (loss .00042/.00126) and p1⊗p2 (.0167), but loses `.14154` at H (where row
  atoms are far from the fixed-collision minimizer) and `.0067–.02` at uniform.
  Still positive at all tested points.
- **Support≤3 and pointwise obstruction (w3):** each conditional `q_i` is supported on at most 3 symbols (`y_i∈{x_i,x_i±1}`), so `C_i>=1/3`. w3 notes `C_i<=1−2p+2p²`, `−ln C_i>=g(p)=−ln(1−2p+2p²)`, but `g(p)<p ln(1/s)` for `p>p*` (`.7629` at u1, `.7899` at .6); at H n3 levels i=1,2 are deterministic adjacent (`C=1,φ=0`, `E_adj=.254749`) with the energy cost paid at i=0 (`Eφ=.602528`). Thus **no pointwise per-coordinate proof is possible; a global cross-coordinate/prefix argument is needed.** `φ(C)` is strictly above `−ln C` often (e.g. `C=.588`: `φ=.60236` vs `−lnC=.53103`). Best known uniform caps from H: `c≤.05083022098` (φ), `c_2≤.02708373703` (−ln C). Tensor additivity proved: `R_phi(p⊗r)=R_phi(p)+R_phi(r)`, `R_2` additive; `φ` itself not additive.
- If `R_phi>=c n>0` (e.g. c=.05083022 at H, or R2 c2=.0270837) were proved
  uniformly, then `H−L>=c n`, `TRMI(beta)` with `beta=c/ln theta>0` (H c gives
  beta .04239; R2 gives beta .02258) and conditional `Theta<theta` via Phase-7
  integration. All unproved/conditional; no unconditional Theta bound.

## 4. Audit / missing lemma

w5 phase-14 PTC harness **PASS 6/6 checks** (core.constants; φ enumeration
bounds; pilot values/Rphi; scaling H×H; member-claim audit; inventory). Chain
rule residual `<=5.4e−14`; exact φ enumeration `m<=7,k` checked; φ bounds
`>=−lnC>=1−C` on 241-pt grid; pilot independently reproduced within 6e−6.
Audit: w1/w2/w5 agree on S65 `.43965000`; w4 S65 `.42944103` outlier
(wrong/different support), all-positive conclusion unaffected.

**Missing lemma:** prove `R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s)>=c n>0` uniformly for
all window global minimizers (or weaker `R_2=Σ_i E[−ln C_i]−nΛln(1/s)>=c n`,
or any weak entropy gap), using the sequential conditional-collision structure
and KKT/global optimality. Or find a certified-global candidate with
`R_phi<=0` (none among 76+21+ pilot). Simple `1−C` bound fails at H; `−ln C`
and exact φ pass all tested. All Theta statements conditional/unproved; global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional Theta claim;
EOH out of scope.
