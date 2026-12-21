# c7-v-w2 — Phase 16 audit: E[Z] identity FALSE; actual Jensen R_rep positive tested, unproved uniformly

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-119; tree-6be26c8968d658d3). **Scope:** only `runs/phase16/pod_v_verify/c7-v-w2/`; target read-only `runs/phase16/pod_e_entropy/`. **Status:** FINAL. Audited Pod E PHASE16_BRIEF/RESULTS.md/json, LEDGER, BLOCKER, POD_REPORT, ROSTER, w1–w5.

## Bottom line

**No complete proof of Θ(C7); corridor unchanged `3.2588407547461085≤Θ≤θ=3.3176672073940954`; no unconditional Θ.** Proposed identity `E_q[Z]=m^{-2}Σ p_xp_y²W_xy²` is **FALSE**: p2 actual `E Z=.617499500040` vs candidate `.612973524595`; w2 43/51 fail, w4 11/22 fail. Candidate is full-row collision `E_q[Σ_yK_x(y)²]=E_q[∏q_i(Y_i)]`, actual is `E_q[∏C_i]`; sign of candidate−actual varies (w2: 23 positive/20 negative among failures). Actual `R_rep=−ln E Z−target` positive at all tested points (w2 51,w4 22,w1 29,w5 PASS5/5); min H u1 `+.0812512111` (c=.02708374). **Uniform proof of `R_rep≥cn`/R2/Rφ missing; no negative counterexample; conditional only.** Root honest on main verdicts but overgeneralizes sign.

## 1. Identity FALSE, both signs (my independent receipt 191; w1/w2/w3/w4/w5)
- Actual `E_q[Z]=Σ_x p_xΣ_yK_x(y)∏_i C_i(x,y_<i)` computed by prefix-tree DP. Candidate `m^{-2}Σp_xp_y²W²=Σ_xp_xΣ_yK_x(y)²=E_q[Σ_yK_x(y)²]=E_q[∏q_i(Y_i)]`, full-row collision, not `E_q[∏C_i]`.
- My independent values match pilot/w1/w2/w4/w5: p2 actual `.617499500040`, candidate `.612973524595` (cand−actual −.004525975445); p1 `.709737283274` both; H u1 `.587847182779` both; H .6 `.533160637933` both; uniform n1/2/3 `.3629939408/.1317646010/.0478297518` both; p1² `.503727011270`; p1³ `.357513840491`; p1⊗p2 actual `.438262417582` vs cand `.435050164065` (−.003212253517).
- w2 51 points: fails 43, holds 8 (p1,p1²,p1³,uniform n1-3,H u1,Hdef .6). w4 22: fails11/22 incl p2,p1⊗p2,p2²,p1²⊗p2,S62,S65,p*,S20,K⊥n4.
- **Sign varies:** among w2 43 failures, candidate−actual positive in **23** (e.g. n2_LP_0 E Z=.505914603835 < cand=.509525162167 diff +.003610558; n2_LP_14 +.008141014) and negative in **20** (p2 −.004525975; n2_LP_3 −.011589088). w3 n2: actual−candidate = −Cov_{q1}(c2,q1), so either sign. Candidate-based `−ln(cand)−target` **overestimates** Rrep when actual>candidate (w1's rows: p2,p1⊗p2,S62,S65,p*,S20,p2²,p1²⊗p2) but **underestimates** when candidate>actual (23 w2 LP/mixture failures). **Root PHASE16_RESULTS §0 item1/§2, LEDGER I1, BLOCKER, POD_REPORT say “all observed failures actual>candidate”/“candidate overestimates” — overgeneralized; true only for w1-tested rows, w2 refutes global. Fix wording: identity false with either sign; candidate not a valid substitute.** w1 README similar restriction.
- Equality cases: n=1; p1 powers; H/Hdef/uniform where C_i constant/deterministic; product of blocks with symmetric full-row equality; not general.

## 2. Actual R_rep and Jensen hierarchy (receipt 191)
`Z=∏C_i`; `R_rep=−ln E Z−target`; `R2=E[−lnZ]−target`; Jensen ⇒ `R_rep≤R2`; `H(q_i)≥φ(C_i)≥−lnC_i` ⇒ `R_rep≤R2≤Rφ≤H−L` valid.
- p1: EZ=.709737283274, Rrep=.2049999034, R2=.2639630262, Jensen gap .0589631228 (R2−Rrep).
- p2: EZ=.617499500040, Rrep=.2535581619, R2=.3114687461, gap .0579105842.
- p1² Rrep .4099998068,R2 .5279260524; p1³ .6149997102/.7918890786; p1⊗p2 .4585580653/.5754317723; H u1 EZ=.587847182779,Rrep=.0812512111=R2 gap0; H .6 EZ=.533160637933,Rrep=.1666210574=R2 gap0; uniform n1/2/3 Rrep=.7035994108/1.4071988216/2.1107982324=R2 gap0; H×H n6 EZ=.3455643103,Rrep=.1625024222=2H.
- Wider positive actual: S62 EZ .6121031635,Rrep .23303594,R2 .28790137; S65-orig EZ .5945196897,Rrep .25151389,R2 .31564481; p* EZ .6525513127,Rrep .22822529,R2 .34380106; n2 S20 EZ .6998449034,Rrep .20374654,R2 .26209752; BranchA .20850467; p1⁴ .81999961 (R2 1.05585210, max observed Jensen gap .23585249); p2² .50711632; p1⁵ 1.02499952; p1⁶1.22999942; p2³.76067449; p1²⊗p2.66355797; p1²⊗p2².91711613; H³.24375363; H⁴.32500484; H⊗p1.28625111; H⊗p2.33480937; uniform linear.
- w2 51 points `any_R_rep_le_0=False`, min H .0812512111; w4 22 rows neg[] any≤0False min H; w1 29 all positive; w5 PASS5/5. **No negative/zero Rrep found; no certified-global counterexample; positivity tested empirical only.** Min per n: n1 p1 .20499990; n2 S20 s=.6 .20374654 (local non-global; global u1 min LP_17 .25314334); n3 H u1 .08125121.
- Tensor scaling exact: `q_{p⊗r}=q_p⊗q_r`, Z=Z_pZ_r independent ⇒ E Z multiplicative, Rrep/R2/Rφ/Jensen gap additive; verified H×H=2H,H³,H⁴,p1 powers,p2 powers,p1²⊗p2 etc. φ/C tensor sequence concatenates; candidate multiplicative too.

## 3. Missing proof / conditional chain
No uniform proof of Rrep≥cn or R2/Rφ≥cn obtained; w3 analytic covariance/equality/tensor only, no lower bound on E Z. Jensen gap large p1⁴ .23585,p1²⊗p2 .17584,p1³ .17689; Rrep weaker than R2. Conditional only: Rrep≥cn ⇒ Jensen R2≥cn ⇒ H−L≥R2≥cn ⇒ Δ≥c ⇒ TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ via Phase7. H c=.027083737 ⇒ β=.022583; all unproved; negative Rrep would kill only Rrep relaxation, not R2/Rφ/TRMI. No unconditional Θ; global p*,n2 s<1,n4 open; K1 n2 lower .092765173 gap .000491897.

## 4. Root/artifact audit
Root PHASE16_RESULTS/LEDGER/BLOCKER/POD_REPORT honest on identity false, actual Rrep positive tested, Jensen hierarchy, no uniform proof/no counterexample, conditional only, no unconditional Θ, corridor unchanged. **Sign overgeneralization repeated in all root docs and w1 README; must correct (w2 23 candidate>actual -> candidate underestimates actual Rrep; w1 rows only actual>candidate).** Minor: root table p2² R2 “—” though w4 .62293749; root numbers w2 51/w4 22/w1 29/w5 PASS5/5 match; w5 report confirms p2 identity failure/pilot/Jensen/all positive; w3 theory checked. s=.6 S62/S65/p*/S20/Hdef local KKT non-global; u1 face LP vertices/mixtures global; positivity evidence only. No other phase16 pod entropy claims; α(C7^4)=108 never upper (only 108≤α≤112 Lean114). Prior support-bound refuted (phase15), phase14 Rφ/R2 valid positive tested unproved, CE/Fourier refutations, alpha finite closures unchanged.

## Receipts
`scripts/190_rep_indep.py` (my independent prefix-tree E Z + candidate + Rrep/R2); `scripts/200_build_submission_p16.py` → `submission.json` (6 entries: REFUTED×1, VALID_FRAGMENT×3, CONDITIONAL×1, PRIOR_ART×1; 6 doc issues); carried 150/60/03/04/poll. `outputs/191_rep_pilot.txt`, `phase16_poll.log`, `pod_e_snapshot_final.json`.
All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
