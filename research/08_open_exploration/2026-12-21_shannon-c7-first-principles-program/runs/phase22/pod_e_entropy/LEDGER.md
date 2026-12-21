# LEDGER (Phase 22) — Pod E, task-134

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `corrected`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-22 results | Status |
| :--- | :--- | :--- | :--- |
| W1 | **Wider R_J optimization/search** | No R_J≤0, no below-H; min H .0812512111 (pern .02708374); H×H .16250242; Hdef .16662106; p1 .20499990; p2 .23469653; S62 .21074461; S65 .23244166; p* .25273391; S20 .19338871; uniform .70359941/.1.40719882/2.11079823. w1 n1 p1 .2049999034,n2 p2 .2346965315(17 starts),n3 H (1200 mixtures+200 kernel dirs); products n4–6 positive. w2 449 points: n3 120 LP+120 mixtures+80 deformed-H; n2 80 LP+30 mixtures; other s Hdef .56/.57/.58/.59/.60=.090034/.108056/.126851/.146385/.166621; n3 grid .56/.58/.60=.431768/.280415/.252734; n2 grid min .19217031 at .60; nonproduct n6 λ=.8 .51496632 (/n .08582772), λ=.5 .74813596. Nonexhaustive; no counterexample | **lab negative-coverage** |
| B1 | **Mean-Taylor B2** | −ln x≥(1−x)+(1−x)²/2; z=1−E C_i; B2=Σ[z+z²/2]−target≤R_J≤R2 valid; positive all16, min H +.047050743; H×H .094101485; Hdef .113497399; S20 .189770421;p1 .194528442;S62 .204982353;S65 .225526;p2 .226114669;p* .249404615;p1³ .583585;uniform n1 .530125,n3 1.590374;p1⁶1.167171. T1 linear fails only H −.037884,H×H −.075768; passes Hdef +.004528,S62 .168173,p* .219403,p2 .181092,S20 .163242,uniform .981709. H EC [.587847,1,1],Var0; quadratic mean-curvature .084935 flips; B2 .047051,B3 .070388,B4 .077602,R_J .081251. Min truncation order K=2 at H/H×H, K=1 otherwise | **proved valid; lab positive** |
| M1 | **Moments/covariances** | Var nonzero p2 [.042144,.036924], S62 [.032358,.035445,.023520], S65, p* [.041501,.032433,.030474], S20, p1 .051377; zero H/H×H/Hdef/uniform. Cov p2 −.011758; S62 (−.005692,−.008812,+.0005); S65 (−.00917,−.004059,+.002018); p* (+.009747,+.001275,+.007896); S20 −.007287. T_K^mom=ΣE[(1−C_i)^k]/k−target uses variance and is valid for R2 only, NOT R_J | **lab moments; correction** |
| C2 | **Variance correction** | T2^mom=B2+½ΣVar(C_i)≤R2 but NOT≤R_J; exceeds R_J at 13/19 rows: p1 .220217>.2049999,p2 .265648>.234697,p1² .440434>.4099998,p1³ .660651>.6149997,p1⊗p2 .485865>.4396964,S62 .250644>.2107446,S65 .273428>.2324417,p* .301609>.2527339,S20 .227883>.1933887,BranchA .223424>.2085047,p1⁴ .880867>.8199996,p2² .531297>.4693931,p1²⊗p2 .706082>.6446963. B2+½ΣVar≤R_J FALSE; variance helps R2 not R_J; at H Var0 equal B2 | **corrected/negative** |
| A1 | **Analytic obstruction** | Pointwise B2 never holds all prefixes: p=Pr(adjacent|prefix), z≥2p(1−p), h(p)=2p(1−p)+½[2p(1−p)]²−p ln1/s<0 for p>.75187(u1),h(1)=−.58886; deterministic-adjacent p=1 z=0 energy share positive; H levels2,3 target .150012 each paid only by i=1 z=.412153 term .497063 vs total target .450037. KKT/coverage/support≤3 no relation E C_i/z_i to E[a]; H boundary; Hessian unusable. Missing global KKT/potential compensation B2≥E[a]ln1/s+cn or prefix S_L≥φ(L) (H prefix sums .347,.197,.047 empirical). No uniform proof/counterexample | **obstruction/open** |
| K1 | **Conditional chain** | R_J≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; H c=.02708374→β≈.02258 | **conditional** |
| A2 | **Audit (w5)** | PTC PASS 5/5: RJ.known_values_min; moments.truncated_ln_bounds; moments.mean_series_RJ_bound; audit.phase22_member_claims; audit.phase22_inventory. Independent R_J min H .0812512111 pern .027083737 all19 positive; tensor H×H .162502422=2H; B2 min H .04705074; K2 only R2 exceeds R_J13/19 rows corrected; no negative/below-H | **audit PASS** |

## Verdict

- **No negative R_J/below-H found** in wider search/optimization (w1 n1–n6
  products; w2 449 points incl LP/mixtures/deformed-H/n6 nonproduct/other s;
  w4 16; w5 19). Min H `.0812512111`; no uniform proof.
- **New valid mean-Taylor B2≤R_J** positive all tested min H `+.047050743`;
  quadratic mean-curvature flips H linear failure; **variance/second moments
  valid only for R2, not R_J** (correction; 13/19 rows exceed R_J); pointwise
  B2 fails at deterministic-adjacent rows, missing global KKT/potential/prefix
  compensation. No counterexample; no unconditional Theta bound; corridor
  unchanged; EOH out of scope.
