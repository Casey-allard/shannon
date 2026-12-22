# c7-v-w1 — Phase-48 independent exact verifier

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 48 (goal round 47), shared
task-214, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase48/pod_v_verify/c7-v-w1/`; phase0–47 and other pod dirs read-only.
Pinned env as assigned. Baseline docs `README_phase47_baseline.md`,
`submission_phase47_baseline.md`; phase47 hash baseline
`outputs/phase47_hashes_baseline.json`.

## Answer

**No R_phi≤0; no genuine continuous/H-periodic R_phi below n9 vertex
`.429682791149131`; no below n3 H `.152490662954` or n6 `.296847404346`;
no new R_phi record (n12 D141 `.569253308209` remains above n9); no
complete Θ(C7) proof/counterexample.** Corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108
NEVER upper** (authority108–112,Lean114).

Continuous coset-simplex optimization around C1 and other n9 planes found
best essentially vertex **q=δ0: R_phi .429682791149131, R2
.26145148765148174, R_J .20262957313767194, R_full −.047144442520557606**;
all interior/perturbed q tested higher; no dense343 SLSQP/PG/FW completed
in delivered outputs. **PodS w4 `below_n9_Rphi:True` is ~4.2e−15 strict-float
roundoff at effectively vertex q (weights [1,5.69e−15]), not a genuine drop.**
**E w2 late output is invalid/anomalous evaluator** (vertex R2 11.68/R_phi
11.95 vs true .26145/.42968; uniform 42.81/13.83 vs exact 6.3324/6.6594);
reject. E w4 vertex `.429682747353` is phi-grid error −4.38e−8 below true,
not genuine. **Brief wording “uniform q recovers crystal” FALSE:** q=δ0 is
crystal; uniform q=1/343 is global-uniform density R2 6.332394697065/
R_phi 6.659396019729. No R2 negative continuous q found; Phase46/47 R2
negative crystals remain valid finite witnesses. No global/all-n proof;
R_phi positivity unproved but all tested positive.

Own code/receipts: `outputs/continuous_own_audit.json`,
`scripts/audit_continuous_rphi_phase48.py` →
`outputs/continuous_rphi_phase48_audit.json`.

## 1. Face p_q and own independent arbitrary-p(q) evaluator

p_q(x)=q_{Kx}/|H|, x∈F7^9; K 3×9 rank3 hitting; H=K⊥ size7^6=117649;
syndrome quotient F7^3 size343; q∈Δ343. q=δ0 gives uniform p=1/|H| on H
(crystal C1 baseline). C1 K (Pod S convention):
[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]].
Own: rankK3; D9 all3^9=19683 offsets group into343 syndrome deltas;
D41 at delta0; weight sum all828.6802319472401. For every tested q support
row totals Σ_d q_{s+Kd}u^wt=Z0=7^6θ^-9=2.41597735261586 (min=max), so
P_s(d)=q_{s+Kd}u^wt/Z0 sums1; p≥0,sum1 ⇒ W1^⊗9 p=θ^-9 1, m=θ^-9. Every
q∈Δ343 is a genuine P9 face density (Fourier support⊂K; hitting kills
nonzero modes). Row transition is a q-dependent random walk on quotient:
P_s(d)=q_{s+Kd}W_d/Z0; target(q)=E_q[a]ln(1/u); own recursion over prefixes
for C_i, Ephi, Elog, EC; R2=ΣElog−target,R_phi=ΣEphi−target,
R_J=Σ−lnEC−target,R_full=−lnCfull−target with Cfull=Σ_s q_s Σ_d P_s(d)^2.

Own arbitrary-p(q) results:
- Vertex q=δ0: **R2 .26145148765148174, R_phi .429682791149131,
  R_J .20262957313767194, R_full −.047144442520557606**,
  E2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208,
  EC[.5332012186611765,.5596792489068705,.595346567129862,
  .8593039569545372,.9688964649833928,1,1,1,1] — matches known crystal
  /PodS w2/w5.
- Nearvertex k2 q[0]=.999944564010137,q[143]=5.543598986305924e−05:
  R2 .26160252405139484, **R_phi .43030610634104294**,
  R_J .202763534361305,R_full−.047120529417534085 — EXACT match PodS w1.
- Nearvertex k5 best q: R2 .26163909160288124, **R_phi .430301723918314**,
  R_J .20279689798307765,R_full−.047119600954458774 — matches PodS w1.
- Interior q=(.98,.02 on cosets0,143): R2 .315797091155,
  **R_phi .536053089244**; spread3 equal q R2 1.455781025821,
  R_phi1.766131767793. All positive above vertex; no dip tested.

## 2. Continuous optimization claims — no genuine drop

- **PodS w1:** all342 directional slopes from C0,C1 vertex positive
  (C1 min dR_phi8.9645,max13.3189; all_dRphi_positive True; min dR2
  1.9471); 104 multi_perturb candidates each plane none below vertex,
  any_Rphi_le0 False,any_R2_le0 False; best nearvertex R_phi .430301723918
  (own matches). `optimization:{}` empty — no completed SLSQP/PG/FW.
- **PodS w2:** SLSQP/local on9 planes C0–C4 + common shears; every
  best_R_phi at q={0:1} vertex. Global best R_phi
  .42968279113892316 (float equal vertex .429682791149131 ~e−11), R2
  .261451487651; `no_Rphi_below_target:True`, `no_Rphi_nonpositive:True`;
  ~3180 exact q evals, sparse supports only, no dense343 SLSQP/exhaustive
  all343 pairs. Other plane vertices .4771–.51643.
- **PodS w4:** best_global support[0,231],weights[.9999999999999943,
  5.686e−15] essentially vertex; R_phi .4296827911491268,R2
  .26145148765149795,R_J.20262957313768637,R_full−.04714444252055472,
  E2.901287858253729,target1.7084599282760133. **`below_n9_Rphi:True` is
  strict-float rounding artifact: lower than .429682791149131 by only
  ~4.2e−15 while q is vertex within1e−14; NOT genuine below-n9/new min.**
  Rphi_le0 False; NelderMead/sparse tests stay at vertex or above.
- **E w4:** only24 random/perturb evals; baseline vertex R_phi
  .429682747353 differs from true .429682791149 by −4.38e−8 (phi-grid/
  interpolation artifact, not a real drop). Dirichlet R_phi4.499–6.469;
  perturb R_phi C1 .624/.872/2.001 etc all above; min perturb R2 .1512>0;
  note: correct X-syndrome-averaged evaluator, random/perturb only, no
  completed SLSQP/PG/FW.
- **E w2 late output REJECTED:** reports C1 q=δ0 vertex R2
  11.680503842,R_phi11.952905309 vs true .261451488/.429682791; uniform
  R2 42.813683629,R_phi13.829056274 vs exact 6.332394697/6.659396020;
  min_Rphi10.1467. Contradicts own arbitrary-p evaluator,E w5,PodS w2/w4;
  invalid evaluator/parametrization artifact, not optimization evidence
  (its flags meaningless). E root says w2 missing at final; late file
  invalid.
- **E w5 PTC PASS2/2 baseline/inventory only:** independent C1 vertex
  R_phi .429683117055331 (slight phi-grid high), uniform q R2
  6.332394697064791,R_phi6.659396019728753; member claims audit pending.
  **E root:** evaluator verified; no SLSQP/PG/FW completed; w4 random24
  above; w1/w2 missing; w3 uniform numeric wrong; no below baseline/≤0;
  corridor unchanged.

## 3. Convention/theory corrections

- Brief “uniform q recovers crystal value” FALSE: q=δ0 crystal; uniform
  q=all343 weights1/343 is uniform on all F7^9 (interior of P9) with R2
  6.332394697064791,R_phi6.659396019728753. E w3 numeric
  R2_Rphi_uniform_q14.725263806 WRONG (ignores W weights), flagged by
  E root/E w5; use corrected values.
- Every q∈Δ343 valid P9 face; row law q_{s+Kd}W_d/Z0; target(q) q-dependent;
  R_phi≥R2≥RJ; trivial R_phi≥−target(q) (≈−1.708 δ0/−2.788 uniform),
  R_phi≤H−L≤.882103906; phi not concave,C(q) nonlinear/nonsmooth, no
  global convexity/concavity/smoothness proof; boundary KKT diagnostics
  only, not global sufficiency; q=δ0 tested local vertex min but global
  over all q/K unproved; no positivity theorem.

## 4. Verdict / carried

No R_phi≤0; no genuine R_phi below n9 vertex .429682791149131; no below
n3H .152490662954/n6 .296847404346; no new record (n12 D141
.569253308209 > n9); continuous q best essentially vertex .429682791149;
all tested q positive/above vertex. No dense343 completed optimization/
projected KKT certificate; no global/all-n proof; R2 negative crystals
Phase46/47 remain valid finite witnesses; continuous q R2 tested positive;
no Θ counterexample/bound; corridor unchanged; α(C7⁴)=108 never upper.

Carried: n9 C1 vertex R2+.261451487651,R_phi+.429682791149,RJ+.202629573138,
Rfull−.047144442521,E2.90128785825,target1.70845992828,D41; n9best R2
+.006290758767,R_phi+.516431574789; n12 R_phi record .569253308209 (D141
DP order) above n9; n12 R2 record negative −.098152577055 (D149 DP order)
with R_phi+.643255619926; Phase46 negative R2 swap6,11 −.0916543,R_phi
+.631184; R2 positivity refuted finite n12; R_phi positivity holds all
tested but unproved; R_phi≥R2≥RJ. Phase45 P5 structural min H×p2
R2 .392719957157/R_phi .584176013899; invalid w1 npy discarded; no P5 LP
vertex. Phase44 semigroup products matched R2 but n12 non-product refuted
lower bound; n9 b indecomposable/sheared; no KKT proof. Phase43/42 P4
corrected saved gaussian/sparse R2 .948095/.904328,R_phi1.160974/1.118162;
E w4 raw .215/.412 falsified missing u. Phase41 no P6 LP vertex; known n6
values corrected. Phase40 general n21 improvements vs seed only. Phase39
covering expected uncovered703.0674689. Phase38 mixtures positive/far
above n9. Phase33 late G3 interval cert R2≥.006262318627345616>0 local
only; Phase32–26 findings carried; α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase48.json`, `outputs/phase48_claim_audit.json`,
`outputs/continuous_rphi_phase48_audit.json`,
`outputs/continuous_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
