# LEDGER (Phase 23) — Pod E, task-138

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `empirical`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-23 results | Status |
| :--- | :--- | :--- | :--- |
| E1 | **Exact p2 in Q(u1)** | W_{u1}^{⊗2}p2=θ^{-2}1 exact all49 states field u³−2u²−u+1=0, nonnegative sum1 support21 nonlinear vertex; EC0=(-77739/49)+(174760/49)u+(-62372/49)u², EC1=(2799/7)+(-6276/7)u+320u²; 70-digit EC0 .7397222877822244,EC1 .8506666526062364,target .22851885825988036,R_J .23469653145681188,B2 .22611466941223177,R2 .311468746; z[.2602777122,.1493333474],B1 .1810922014,Ea .3880682115385749,m .09085197228222656 | **exact/high-precision** |
| V1 | **Known P2 values** | p1² R_J .4099998068,B2 .3890568830,R2 .52792605; uniform n2 R_J 1.4071988216,B2 1.0602493856(=2×.5301246928),R2 same; p1 R_J .2049999034,B2 .194528442; S20 s=.6 .1933887094/.1897704214. All B1≤B2≤R_J≤R2≤R_phi | **verified** |
| S1 | **LP vertex/optimization search** | w1 1200 unique random LP vertices min p2 orbit R_J .234696531456815/B2 .226114669412235, next support24 .271052725/.252138412, histogram21:2,22:2,23:52,24:167,25:977; w4 150 LP p2=LPvertex108 min, 100 mixtures min .55902738/.50471093, rays min .24425550/.23492789; w3 100 LP min .278396/.253438,199 segments concave-like 199/199 no proof; w2 340 points 150 LP min .27683538/.25710358,120 mixtures>p2,70 deformed p2→q slopes R_J1.10379–1.55735/B2 1.02054–1.43369, SLSQP .2346965494/.2261146720, Powell p2. No below-p2/negative; nonexhaustive | **lab negative-coverage** |
| B1 | **B1 positive on P2 samples** | B1=Σ(1−EC)−target valid lower bound B1≤B2≤R_J; fails H −.037884,H×H −.075768; positive on all250 P2 samples w4: min vertex LPvertex83 .17877708, min mix .35418079, p2 .18109220,p1² .30480444,uniform .65447267,S20 .163242. If B1≥0 proved on P2 then B2=B1+½Σz²>0,R_J≥B2>0; unproved and cannot be global H argument | **empirical/open** |
| S2 | **P2 structure** | affine dim24, Vfull rank24,kernel25; p2 support21 rankE21 nonlinear vertex; p1² support25 rankE25 vertex; uniform support49 rankE25<49 nonvertex; membership/KKT residual<1e−9, forbidden Fourier~0 | **verified** |
| A1 | **Analytic/SOS status** | w3/w4: EC rational,target quadratic-over-m,R_J log-rational,B2 quadratic in rational z; no low-degree polynomial/SOS/tangent/Handelman/Lasserre or interval B&B certificate; concavity/min-at-vertices unproved; vertex enumeration incomplete; p2 boundary. No exact global P2 certificate; no counterexample | **open** |
| M1 | **Missing lemma** | exact proof R_J≥R_J(p2)=.2346965315 (or B2≥.226114669 or B1≥0) over all P2 via vertex/concavity or certified SOS/interval B&B; or certified P2 counterexample below p2/≤0 (none). Even n2 min not all-n/window proof. Invalid support-E L not used | **open** |
| C1 | **Conditional chain** | uniform R_J≥c n (or B2/B1) ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; n2 min alone not uniform | **conditional** |
| A2 | **Audit (w5)** | PTC PASS 5/5: core.constants; evaluator.known_values; P2.membership_KKT_vertices; audit.phase23_member_claims; audit.phase23_inventory. Independent evaluator verifies p2/p1²/uniform/p1/S20 values, membership/KKT/vertex, B1 observation; w1–w4 match; w3 submission present; no exact certificate/negative | **audit PASS** |

## Verdict

- **p2 exact in Q(u1); best sampled/optimized P2 point R_J `.2346965315`,
  B2 `.2261146694`; no below-p2/negative in 1200+150+100 LP vertices, mixtures,
  rays, 340 w2 points; no certified counterexample.**
- **B1 positive on 250 P2 samples (min vertex .17877708); if B1≥0 proved on
  P2 then B2/R_J>0**; B1 fails H/H×H, so proof must use P2 structure. No
  analytic/SOS/interval global proof; concavity-like 199/199 unproved.
- Missing exact P2 proof/counterexample; no uniform all-n proof; no
  unconditional Theta bound; corridor unchanged; EOH out of scope.
