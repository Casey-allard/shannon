# Phase-1 audit rubric — c7-v-w4 (Pod L + Pod E)

Builds on the phase-0 rubric (`runs/phase0/pod_v_verify/c7-v-w4/scripts/AUDIT_RUBRIC.md`),
refreshed for phase 1.  Ground truth unchanged:
`3.2588407547461085 < Theta(C7) <= theta(C7) = 3.317667207394095392733...`;
`alpha(C7)=3, alpha(C7^2)=10, alpha(C7^3)=33`; `alpha(G27)=6, theta(G27)=9,
Theta(G27)<=7`; `Theta(C5)=sqrt5`.

## Global Phase-1 corrections that bind every verdict
- **PV-CORR-WC5-01:** the inherited implication "strict weighted-C5
  type gap `C(C5,P)<lambda(C5,P)` => `Theta(C7)<theta`" is **NOT established**
  (Step-19 gives `Theta(C7)^5 >= Theta_w(H6)`; D2 is a weighted-pentagon-only
  inequality).  A weighted-C5 gap is at best an independent open question and
  is **NOT A PROOF ROUTE** to the C7 upper bound without a new reduction.
  Any Pod E/S text still presenting it as a proof route is an OVERCLAIM/STALE
  and must be flagged.  TRMI/EOH are unaffected.
- **No finite/numerical statement is a Theta bound.** Conditional bounds
  (e.g. TRMI -> 3.3140073572, EOH -> 3.3165802608) are CONDITIONAL until the
  all-n global-minimizer inequality on the stated interval plus the interval
  entropy floor / non-crystallinity conditions are proved.

## Pod L — verdict tests
| id | requirement |
|---|---|
| L1 | L* = theta-tight block system: explicit m, disjoint independent versions A_a⊂Z7^m, conflict graph/weights, and a proof `R_m(A)=theta` (or a genuine all-n family with proved liminf rate). A finite code is not enough; check quantifiers: fixed-m existence is strictly stronger than `Theta=theta`; the growing-width "sequence" form is tautological. |
| L2 | Any new explicit witness: exact zero-conflict via `check_witness.py`; exact cardinality; rate bracket vs certified lower/rowdep/theta (no finite code = capacity proof). |
| L3 | D_7(m)/linear codes: check exact D_7 values/witnesses, theta upper `D_7(m)<=floor(m/(1-log_7 theta))` with `1/(1-log_7 theta)=2.606193906...`, counting `2.807...`, density threshold to reach theta is `delta >= 2.606193906` (prior-art Step-19 thread; any claim of new route/improvement must be labelled). |
| L4 | Perron no-go scope: only finite-state nonnegative integer/rational LINEAR transfer towers; growing-state/nonlinear/non-integer towers not excluded. No overclaim of ruling out all recursions. |
| L5 | Row-budget ceilings: arithmetic must match (`rho*N^{1/(mN)}`); distinguish proved ceiling for a fixed grammar from conditional/unverified actual-layout mixed-token claims. |
| L6 | Any finite-width screen / LP / obstruction: exact certificate or labelled numerical; direction of inequalities checked; prior-art duplication stated. |

## Pod E — verdict tests
| id | requirement |
|---|---|
| E1 | Statement of TRMI(1/8): `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all n>=1, s∈[u1,3/5], all global minimizers p. EOH(9/20,1/2): `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}` for all n>=1, s∈[14/25,3/5], all global minimizers p. Check exact quantifiers/definitions (natural logs, `a` adjacent only, `Lambda=E_q[a]/n`). |
| E2 | Finite exact calibration: independently recompute ratios at exact n=1, n=2, n=3 points (we have: n1 s=3/5 TRMI ratio 0.310747, EOH ratio 0.689267; n2 s=3/5 0.163601/0.468871; n3 p* 0.145288/0.452159). Finite checks = lab data, not proof. |
| E3 | Counterexamples: a local/non-global KKT point violating an inequality **kills only** the all-KKT-point formulation ("requires global minimality"), not the global-minimizer statement. A claimed GLOBAL counterexample requires a certified global minimizer (exact/interval/dual lower bound), not a multistart candidate. Check direction: lower-energy `m` is better for a minimizer of `p^T W p`; `m` larger than global minimum is non-global. |
| E4 | All-n proof attempts: inspect every lemma for hidden finite n, positivity/global-minimality assumptions, wrong chain-rule/symmetry steps; a new identity must hold for all n or be labelled finite. Conditional implications (R30-1 / integral floor / reverse envelope) must state every hypothesis (interval floor, non-crystallinity, global optimality) and yield only CONDITIONAL numeric bounds. |
| E5 | Global optimality of `p*` at n=3 / of `m_2(3/5)` is OPEN unless a certificate is supplied; a KKT point is not a global minimizer. |
| E6 | Sharp constants/intervals: verify recomputed worst finite ratios and any claimed improved constant/interval; a constant passing finite n only is not proved. Failures outside window (s=1 crystals: Delta=0, Iq=ln alpha_n>0, Lambda=0, m=1/alpha_n) must be acknowledged. |
| E7 | C1/SP/G2 chain and mixed-LM affineness: verify directions/endpoints; affineness under discrete convexity is at best a conditional equivalent reformulation with no strict-gap lever; all-d convexity unproved. |
| E8 | Weighted-C5: must be labelled NOT A PROOF ROUTE (PV-CORR-WC5-01); check no stale claim that `C<lambda => Theta(C7)<theta`. |
| E9 | Prior-art: C1/SP/G2 data, TRMI/EOH as new phase-0/1 candidates, mixed-LM from prior cycle20/21, weighted C5 from W-01/Step-19; any "new" label checked. |

## Verdict vocabulary
`VALID/PROVED FRAGMENT`, `CONDITIONAL`, `REFUTED`, `OVERCLAIM`, `PRIOR_ART`
(plus `MIXED` where a candidate has both valid and false sub-claims). Every
candidate in `submission.json` carries: id, pod, files, quoted claim, laws
checked, exact checks + outcomes, verdict, proof gaps, prior-art note.
