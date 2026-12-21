# LEDGER (Phase 14) — Pod E, task-112

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `conditional`, `unproved`, `lab`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-14 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **Sequential chain rule** | `q_i(·)=Pr_q(Y_i·|X=x,Y_<i=y_<i)` 7-symbol conditional rows support≤3; `H(Y|X)=Σ_i E H(q_i)`; `H−L=Σ_i E H(q_i)−nΛln(1/s)` verified residual≤7e−14; `C_i=Σq_i²`; `φ(C)=min entropy 7-symbol given collision C` (two-valued minimizers m≤7,k enumeration; φ(1/7)=ln7,φ(.2)=ln5,φ(.5)=ln2,φ(1)=0; bounds φ≥−lnC≥1−C); `Rphi=ΣEφ(C_i)−nΛln(1/s)`, `R2=ΣE[−lnC_i]−target` | **proved definitions/chain** |
| S2 | **Requested pilot all positive** | Rphi: p1 n1 +.32795693; p2 n2 +.43168535; p1² +.65591386; p1³ n3 +.98387080; p1⊗p2 +.75964228; H u1 +.15249066 (min,c=.05083022); H s=.6 +.19729846; uniform n1/2/3 +.73993289/+1.47986578/+2.21979867. Ephi/target/EH/gap/loss in root tables; independently reproduced lead/w1/w2/w4/w5 (w5 within6e−6). No Rphi≤0 | **lab positive; unproved uniform** |
| S3 | **Wider coverage** | S62 +.40748063; S65 correct +.43965000 (w1/w2/w5 exact KKT m=.02876547253323668; w4 .42944103 outlier wrong/different support m=.028770445614; w4 min H and all-positive unaffected); p* +.48309750; n2 S20 .6 +.35922273; S20² +.71844545; n1 BranchA +.32912720; K^perp n4 +.94504581. w2 76 points all positive any_R_le_0 False; w4 21 points all positive min H u1. No negative anywhere tested | **lab negative-coverage** |
| S4 | **Tensor/product scaling** | q_{p⊗r}=q_p⊗q_r; conditional C_i sequence concatenates; Rphi and R2 additive under tensor products; φ not additive. H×H n6 Ephi1.20505542,target.90007410,Rphi+.30498132,EH1.48814336,gap.58806927,loss.28308794=2×H u1; H³ +.45747199; H^{⊗m}=m*.15249066>0 all m; p1⁴ +1.31182773; p1⁵ +1.639785; p1⁶ +1.967742; p2² +.86337070; p2³ +1.295056; p1²⊗p2 +1.08759921; p1²⊗p2² +1.519285; H⊗p1 +.480448; H⊗p2 positive | **proved additivity + lab values** |
| S5 | **Per-level E C_i** | p1 [.709737] range[.364666,1]; p2 [.739722,.850667] ranges[.371973,.950817],[.5,1]; p1³ [.709737×3]; p1⊗p2 [.709737,.739722,.850667]; H u1 [.587847,1,1] ranges[.587847,.587847],[1,1],[1,1] EH[.744072,0,0] Eφ[.602528,0,0]; H s=.6 [.533161,1,1]; uniform .362994 all levels EH1.056418 Eφ1.049703; S62 [.770136,.874110,.929762] ranges[.359681,1],[.395096,1],[.5,1]; S65 [.759284,.856054,.932274]; p* [.831871,.859100,.890986]; n2 S20 [.803039,.880569]. Many collisions reach1 (deterministic next symbol) | **lab exact rows** |
| S6 | **Simple bound 1−C** | φ(C)≥1−C too weak: Σ(1−E C_i)=.412153 at H vs target .450037 ⇒ −.037884 negative even though Rphi=+.152491. Cannot prove wildcard via 1−C | **negative bound** |
| S7 | **Rényi-2 bound −ln C** | φ(C)≥−lnC passes all tested: R2 p1 .263963,p2 .311469,p1² .527926,p1³ .791889,p1⊗p2 .575432,H u1 .08125121 (min,c2=.02708374),H s=.6 .166621,uniform n1/2/3 .703599/1.407199/2.110798,S62 .28790137,S65 .315645,p* .34380106,n2S20 .262098. Cleaner sufficient target ΣE[−lnC_i]≥nΛln(1/s)+c n unproved. φ strictly >−lnC often (C=.588 φ=.60236 vs .53103) | **lab positive; unproved** |
| S8 | **Obstruction / caps** | q_i support≤3 (y_i∈{x_i,x_i±1}), C_i≥1/3; w3: C_i≤1−2p+2p²,−lnC_i≥g(p)=−ln(1−2p+2p²) but g(p)<p ln(1/s) for p>p* (.7629 u1,.7899 .6); H levels i=1,2 deterministic adjacent C=1 φ=0 Eadj=.254749, energy cost paid at i=0 Eφ=.602528. No pointwise per-coordinate proof; global cross-coordinate/prefix argument needed. Caps c≤.05083022098 (φ), c2≤.02708373703 (−lnC) | **obstruction/bounds** |
| C1 | **Conditional chain** | Rphi≥c n>0 ⇒ H−L≥c n; R2≥c n⇒same; TRMI(beta=c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7; H c=.05083022→β=.04239; R2 c2=.02708374→β=.02258. All conditional/unproved | **conditional** |
| A1 | **Audit (w5)** | PTC harness PASS 6/6: constants; φ enumeration bounds; pilot/Rphi; scaling H×H; member-claim audit; inventory. Pilot reproduced within6e−6; chain residual≤5.4e−14; φ bounds≥−lnC≥1−C on241-pt grid; S65 outlier corrected to .43965000 | **audit PASS** |

## Verdict

- **Sequential full-row entropy scalar collision bound is NOT dead:** `R_phi>0`
  at every tested point (76+21+pilot), min `+.15249066` at H u1
  (`c=.05083022`); tensor products/additivity positive. No `R_phi<=0` or
  certified counterexample.
- **Uniform proof missing:** `φ≥1−C` fails at H; `φ≥−lnC` and exact φ pass all
  tested. `q_i` support≤3; `C_i` can be1; no pointwise per-coordinate argument;
  need global cross-coordinate/prefix bound on `ΣEφ(C_i)` or `ΣE[−lnC_i]`.
  Best known caps c≤.05083 (φ), c2≤.027084 (−lnC).
- If proved, gives positive weak TRMI and conditional Θ<θ; no unconditional
  Theta bound; corridor unchanged; EOH out of scope.
