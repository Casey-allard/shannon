# c7-v-w2 — Phase 16 submission: E[Z] identity FALSE; actual Jensen R_rep positive tested, unproved

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-119; tree-6be26c8968d658d3). **Target:** `runs/phase16/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged.** Proposed identity `E_q[Z]=m^{-2}Σp_xp_y²W_xy²` is **FALSE**: p2 actual `.617499500040` vs candidate `.612973524595`; w2 43/51 fail (holds8/51), w4 11/22 fail. Candidate = full-row collision `E_q[Σ_yK_x(y)²]=E_q[∏q_i(Y_i)]`; actual = `E_q[∏C_i]`; sign varies (w2 23 candidate>actual/20 actual>candidate). Actual `R_rep=−ln E Z−target` positive all tested (w2 51,w4 22,w1 29,w5 PASS5/5); min H u1 `.0812512111` (c=.02708374); no negative/zero found. **No uniform proof R_rep≥cn/R2/Rφ≥cn; positivity empirical only; no certified-global counterexample; conditional only.** Root honest main verdicts but repeats sign overgeneralization (fix).

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P16-REP-IDENTITY-FALSE-SIGNS-VARY | E Z identity candidate false; p2/p1⊗p2/S62/S65/p*/S20/p2² fail; sign both | **REFUTED** identity; candidate not substitute |
| P16-ACTUAL-REP-POSITIVE-JENSEN-HIERARCHY | actual Rrep/R2 positive tested; Rrep≤R2≤Rφ≤H−L; min H .08125121 | **VALID_FRAGMENT** empirical positive |
| P16-TENSOR-SCALING-ADDITIVE | q product, Z product independent, E Z multiplicative, Rrep/R2/Rφ/gap additive | **VALID_FRAGMENT** valid algebra |
| P16-UNIFORM-PROOF-MISSING-CONDITIONAL | no uniform Rrep/R2/Rφ≥cn proof; conditional Rrep≥cn⇒…⇒Θ<θ | **CONDITIONAL/OPEN** |
| P16-ROOT-DOCS-AUDIT-SIGN-ERROR | roots honest identity-false/positive-tested/no proof; sign overgeneralization “all failures actual>candidate/overestimates” false w2 23 underestimates | **VALID_FRAGMENT** + doc error |
| P16-PRIOR-NO-SOLUTION-THETA | prior support-bound refuted; Rφ/R2 valid positive tested; CE/Fourier/alpha108 retraction; no Θ proof | **PRIOR_ART** |

## 2. Receipts/exact facts
- My receipt191: p2 E Z=.617499500040,cand=.612973524595,diff −.004525975445,Rrep=.2535581619,R2=.3114687461,gap .0579105842; p1 E Z=.709737283274=cand,Rrep=.2049999034,R2=.2639630262,gap .0589631228; p1² E Z=.503727011270,Rrep=.4099998068,R2=.5279260524; p1³ .357513840491/Rrep .6149997102/R2 .7918890786; p1⊗p2 E Z .438262417582,cand .435050164065,Rrep .4585580653,R2 .5754317723; H u1 E Z .587847182779,Rrep .0812512111=R2 gap0; H .6 E Z .533160637933,Rrep .1666210574=R2 gap0; uniform n1/2/3 E Z .3629939408/.1317646010/.0478297518,Rrep .7035994108/1.4071988216/2.1107982324=R2 gap0; H×H E Z .3455643103,Rrep .1625024222=2H.
- w2 51: fails43 holds8; among failures candidate−actual positive23 (n2_LP_0 E_Z .505914603835<cand .509525162167 diff+.003610558; LP14 +.008141014) and negative20 (p2; n2_LP_3 .531532844008>.519943755654 diff−.011589088). w4 fails11/22 incl p2,p1⊗p2,p2²,p1²⊗p2,S62,S65,p*,S20,K⊥n4; w5 PASS5/5; w1 29 rows; w3 n2 diff=−Cov_{q1}(c2,q1).
- Root says “all observed failures actual>candidate/candidate overestimates”: true only w1 subset; w2 23 candidate>actual => candidate-based Rrep underestimates; correct wording identity false both signs/candidate not valid. Main verdict unaffected.
- Actual positives: S62 Rrep .23303594,R2 .28790137; S65-orig .25151389/.31564481; p* .22822529/.34380106; n2 S20 .20374654/.26209752; BranchA .20850467; p1⁴ .81999961/R2 1.05585210 gap .23585249; p2² .50711632; p1⁵1.02499952;p1⁶1.22999942;p2³.76067449;p1²⊗p2.66355797;p1²⊗p2².91711613;H³.24375363;H⁴.32500484;H⊗p1.28625111;H⊗p2.33480937; uniform n*.70359941. w2 any_R_rep_le_0=False; w4 neg[] any≤0False; min H .0812512111 c=.027083737.
- Jensen hierarchy valid Rrep≤R2≤Rφ≤H−L; gaps p1 .058963,p2 .057911,p1² .117926,p1³ .176889,p1⊗p2 .116874,p1⁴ .235852 max,p2² .115821,p1²⊗p2 .175837,H/Hdef/uniform0. Tensor additive E Z multiplicative/Rrep additive verified ≤2.6e−14.
- Conditional: Rrep≥cn ⇒ Jensen R2≥cn ⇒ H−L≥R2≥cn ⇒ Δ≥c ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via phase7; c=.027083737 ⇒ β=.022583; all unproved. Negative Rrep kills only Rrep relaxation. No unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root docs honest main; fix sign wording in PHASE16_RESULTS/LEDGER/BLOCKER/POD_REPORT and w1 README; p2² R2 omission minor; s=.6 local non-global points empirical only; no other ent claims; α(C7^4)=108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/190,200+carried, outputs/191 receipt,poll log,pod_e snapshot. All runs pinned.
