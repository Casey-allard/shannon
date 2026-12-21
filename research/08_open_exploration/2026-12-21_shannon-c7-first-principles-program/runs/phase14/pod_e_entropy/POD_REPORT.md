# POD E REPORT — Phase 14 (goal round 13): sequential full-row entropy / scalar collision bound survives all tests (unproved)

**Program:** Shannon C7 first-principles program · **Phase:** 14 (goal round 13)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-112`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

## Outcome

1. **The wildcard sequential scalar collision bound is POSITIVE at every tested
   point; it is NOT dead.** No `R_phi<=0` found among 76+21+pilot candidates
   (w2/w4/w1/w5). **No uniform proof obtained.**
2. **Definitions:** `q_i(·)=Pr_q(Y_i=· | X=x,Y_{<i}=y_{<i})` are 7-symbol
   conditional rows supported on `<=3` symbols; chain rule
   `H(Y|X)=Σ_i E H(q_i)` and `H−L=Σ_i E H(q_i)−nΛln(1/s)` verified residual
   `<=7e−14`. `C_i=Σq_i²`; `φ(C)=min Shannon entropy of a 7-symbol distribution
   with collision C` (two-valued minimizers; `m<=7,k` enumeration;
   `φ(1/7)=ln7,φ(.2)=ln5,φ(.5)=ln2,φ(1)=0`; bounds `φ>=−lnC>=1−C`).
   `R_phi=Σ_i Eφ(C_i)−nΛln(1/s)`. If `R_phi>=c n>0` uniformly then
   `H−L>=c n`, giving `TRMI(c/lnθ)>0` and conditional `Theta<θ` via Phase-7;
   all conditional/unproved.
3. **Pilot all positive** (reproduced lead/w1/w2/w4/w5; w5 within6e−6; table
   in root reports): p1 n1 `+.32795693`; p2 n2 `+.43168535`; p1² `+.65591386`;
   p1³ n3 `+.98387080`; p1⊗p2 n3 `+.75964228`; H n3 u1 `+.15249066` (**minimum;
   c=Rphi/n=.05083022**); H s=.6 `+.19729846`; uniform n1/n2/n3
   `+.73993289/+1.47986578/+2.21979867`.
4. **Wider coverage positive:** S62 `+.40748063`; **S65 `+.43965000`** (exact
   KKT m=.02876547253323668; w4 `.42944103` is an outlier with wrong/different
   support m=.028770445614 — do not cite; w1/w2/w5 agree); p* `+.48309750`;
   n2 S20 `+.35922273`; S20² `+.71844545`; n1 BranchA `+.32912720`; K^perp n4
   `+.94504581`. w2 76 points all positive; w4 21 points all positive min H u1.
5. **Tensor/product additivity (proved/verified):** `q_{p⊗r}=q_p⊗q_r`,
   conditional `C_i` sequence concatenates, `R_phi` and `R2` additive; `φ`
   itself not additive. H×H n6 `Ephi=1.20505542`, target `.90007410`,
   `Rphi=+.30498132`, EH `1.48814336`, gap `.58806927`, loss `.28308794=2×H`;
   H³ `+.45747199`; `H^{⊗m}=m*.15249066>0` all m≥1; p1⁴ `+1.31182773`; p1⁵
   `+1.639785`; p1⁶ `+1.967742`; p2² `+.86337070`; p2³ `+1.295056`;
   p1²⊗p2 `+1.08759921`; p1²⊗p2² `+1.519285`; H⊗p1 `+.480448`; H⊗p2 positive.
6. **Per-level `E C_i`:** p1 `[.709737]` range `[.364666,1]`; p2
   `[.739722,.850667]`; p1³ `[.709737×3]`; p1⊗p2 `[.709737,.739722,.850667]`;
   H u1 `[.587847,1,1]` ranges `[.587847,.587847],[1,1],[1,1]`, E H
   `[.744072,0,0]`, Eφ `[.602528,0,0]`; H s=.6 `[.533161,1,1]`; uniform
   `.362994` all levels (EH per level 1.056418, Eφ 1.049703); S62
   `[.770136,.874110,.929762]`; S65 `[.759284,.856054,.932274]`; p*
   `[.831871,.859100,.890986]`; n2 S20 `[.803039,.880569]`. Many conditional
   collisions reach 1 (deterministic next symbol).
7. **Proof obstructions:** simple `φ>=1−C` is too weak at H:
   `Σ(1−EC)=.412153<target .450037` ⇒ `−.037884` negative despite true Rphi
   `.152491`. **Rényi-2 bound `φ>=−lnC` passes all tested rows:** R2
   `=ΣE[−lnC_i]−target`: p1 `.263963`; p2 `.311469`; p1² `.527926`; p1³
   `.791889`; p1⊗p2 `.575432`; H u1 **`.08125121`** (min; `c2=.02708374`);
   H s=.6 `.166621`; uniform n1/2/3 `.703599/1.407199/2.110798`; S62
   `.28790137`; S65 `.315645`; p* `.34380106`; n2 S20 `.262098`. Cleaner
   sufficient target `ΣE[−lnC_i]>=nΛln(1/s)+c n` still unproved. φ strictly
   above −lnC often (C=.588: φ=.60236 vs .53103); φ close to H at p1/p1³
   (loss .00042/.00126), more loss at H (.14154)/uniform (.0067-.02).
   **w3 support/pointwise obstruction:** q_i support≤3, C_i≥1/3;
   `C_i<=1−2p+2p²`, `−lnC_i>=g(p)=−ln(1−2p+2p²)`, but `g(p)<p ln(1/s)` for
   `p>p*` (.7629 at u1,.7899 at .6); at H n3 levels i=1,2 deterministic
   adjacent (`C=1,φ=0,E_adj=.254749`) with energy cost paid at i=0
   (`Eφ=.602528`). **No pointwise per-coordinate proof possible; a global
   cross-coordinate/prefix argument is needed.** Best known caps from H:
   `c<=.05083022098` (φ), `c2<=.02708373703` (−lnC).

## Missing lemma / audit

**Prove `R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s)>=c n>0` uniformly** (or weaker
`R2=Σ_i E[−ln C_i]−nΛln(1/s)>=c n`, or any weak entropy gap) using sequential
conditional-collision structure + KKT/global optimality, or find a
certified-global candidate with `R_phi<=0` (none tested). If proved,
`TRMI(beta=c/lnθ)>0` (H c gives β=.04239; R2 c2 gives β=.02258) and
conditional `Theta<θ` via Phase-7. w5 PTC harness **PASS 6/6 checks**; pilot
reproduced within 6e−6, chain residual ≤5.4e−14, φ enumeration/bounds checked,
S65 outlier corrected to `.43965000`, tensor scaling verified. Global
certification unchanged: K1 n=2 exact rational `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional
Theta claim; EOH out of scope.
