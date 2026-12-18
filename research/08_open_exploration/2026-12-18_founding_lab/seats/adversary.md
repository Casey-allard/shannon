# Adversarial audit — C7 founding laboratory (task-6)

**Seat:** adversary · **Task:** task-6 · **Tree:** tree-e66fae5b61591497 · **Date:** 2026-12-17
**Inputs:** README, QUESTIONS, all five seat reports, their check scripts and JSON outputs.
**Write scope:** this file and `checks/adversary/` only. No corridor movement claimed.

## 0. One-screen verdict

The five reports' negative claims survive independent adversarial checking. The certified corridor is unchanged.
Two required corrections do not alter their conclusions, and one quantifier needs a repair:

1. **Entropy §3 (theta corner):** the corner giving Marton's lambda / vartheta is **TH(C7-bar)** (or the θ-corner),
   not TH(C7). I verified numerically: exp H_{TH(C7)}(U) = 2.10991627 = 7/theta(C7), whereas
   exp H_{TH(C7-bar)}(U) = 3.31766720 = theta(C7). For C5 the two agree only because C5 is self-complementary.
2. **Stability §2 margin:** the script's lower check is `delta - lam2*eps` (n=1 exponent), not
   `delta - lam2**2 * eps` from the stated n=2 bound (2). `0.024053` is the former; the correct (2) margin
   is `0.0407063395`. The inequality still holds (upper margin 0.14933791); fix the script and number.
3. **W-1 quantifier:** `limsup_n t_k(n)^(1/n) < theta` controls the tail; the displayed equivalence
   `exists eps>0 forall n>=1` should read `exists eps>0 exists n0 forall n>=n0`. The implication to
   `Theta <= lambda_k < theta` is still sound.

Everything else I checked is accepted, including the operator-valued Delsarte no-go, the entropy collapses,
the gadget division/finite-alpha warnings, the R0 identity, the cubic norm bound, the rank-8 optimum, and
the well-definedness of W-1. No promoted claim duplicates a sealed result in the archive search I ran.

## 1. Reproduction ledger (all in `checks/adversary/`)

| item | rerun | result |
|---|---|---|
| entropy audit | `audit_entropy_rerun.py` (exit 0) | JSON identical to original |
| matrix Delsarte | `verify_matrix_delsarte_rerun.py` (exit 0) | all solver values identical; `max_abs_err=1.092e-7` |
| theta SDP / faces / rank-8 | `theta_sdp_solutions_rerun.py` (exit 0) | JSON identical to original |
| stability R0 / cubic | `stability_checks_rerun.py` (exit 0) | JSON identical to original |
| gadgets (exact alpha, slice DP, division) | `gadgets_rerun/run_all.sh` (exit 0) | all alpha and division JSON identical |
| wildcard exact calibration | `verify_wildcards_rerun.py` (exit 0) | JSON identical to original |

Independent checks (`independent_checks.py` -> `independent_checks.json`):

- **Theta-corner SDP** (uniform P, TH definition X=[[1,a^T],[a,diag a]] PSD, edge entries 0):
  C5 gives 2.23606798, C7 gives 2.10991627 (=7/theta), C7-bar gives 3.31766720 (=theta).
- **R0 bracket** recomputed over all 980 C7^2 10-codes: max |Q-delta| = 7.6e-16;
  eps in [0.0674556288, 0.0895421187]. For (2) with n=2: min (delta - lambda2^2 eps)=0.04070634;
  min (Lmax eps - delta)=0.14933791. The script's 0.02405324 is min(delta - lambda2 eps).
- **Rank-8 witness** rebuilt using the seat's kernel basis: trace 1.0000000000000018, objective
  11.006915699018126 vs theta^2 11.006915699018139, eig_min -6.5e-17, rank 8, max |edge|=4.09e-14;
  kernel basis orthonormality error 4.4e-16.
- **Cubic/no-rate:** theta=3.3176672073941 is a root of x^3+7x^2-49x+49 (residual 0.0; no rational root);
  roots -11.59179, 1.27413, 3.31767; the claimed absolute/relative lower bounds hold for n=1..8 against
  the nearest integer gaps.
- **Graph entropy minimax** (independent LP): exp max_P H = chi_f = 2.0 on P4, 2.5 on C5.
- **W-1 probes** (`w1_split_probe.py`, `w1_split_probe_n2.py`): a single-vertex split already gives
  C5: 2.0000000005 and C7: 3.000000001 (= alpha); at n=2 the single-vertex split gives
  11.0069157334592 (status optimal) vs theta^2=11.0069156990181 — no drop above solver tolerance.
  This is numerical and only one split family; not a proof that t_1(2)=theta^2.

## 2. Quantifier and direction audit (no fatal direction error found)

- **Finite-n alpha vs Theta.** The gadget report correctly warns that alpha(C7⊠H) is a *lower* slab
  (alpha <= Theta), so dividing the exact values 7,19,3 by L gives 3.1305,3.1667,3.0 < certified lower,
  hence cannot be an upper bound on Theta. I re-confirmed the exact values and the warning.
- **Supermultiplicativity vs multiplicativity.** The division lemma uses only
  Theta(C7⊠H) >= Theta(C7)Theta(H), giving Theta(C7) <= U/L for any upper bound U >= Theta(C7⊠H),
  L <= Theta(H). No equality/multiplicativity is assumed. W32.3's product inequality is used only for
  submultiplicative spectral points, not for Theta (the report explicitly warns).
- **Upper vs lower.** All SDP/LP duals in the matrix and Delsarte checks are true bounds (Theorem 1's
  scalar projections are feasible scalar dual kernels); the theta SDP is maximization with trace 1.
  The entropy SDPI calculation correctly yields a lower bound on M (vacuous), not an upper bound.
- **One split/relaxation vs all-n.** W-1 correctly separates a finite-n value from the all-n statement;
  only the tail quantifier above needs fixing. Stability correctly says a uniform gap Q_n>=c is not a rate
  and Theta=theta does not imply relative gap->0 (its example M_n=theta^n e^{-sqrt n} *is* supermultiplicative).
- **Bracketing identity.** The R0 identity in §2 is an equality (not an inequality of unproved direction):
  1 - M/theta^n = sum_{k notin Z_n} L(k) p_C(k); the spectral bracket lambda2^n eps <= Q <= Lmax eps follows.

## 3. Corrections required (details)

### C1 — `entropy.md` §3: theta body of the complement

The text says “Known corners: ... theta body -> theta” and then “For B=TH, Marton's probabilistic theta
lambda has ... lambda(C7,U)=log theta”. With the theta-body definition used in the repo (X_{ij}=0 on edges of G),
max_P H_{TH(G)}(P)=log(|V|/theta(G)); cycle8 records exp_TH(C7^2)=49/theta^2. Only TH(C7-bar) gives theta
on C7 (and C5 happens to coincide). Fix the bar / call it the theta corner. The archive note
`research/06_socratic_steps/socratic_step19_blackboard/blackboard/r3_literature_weighted_pentagon.md:68-82` explicitly
states Marton's lambda is the entropy w.r.t. TH(C7-bar). Conclusion (θ-corner reproduces theta exactly, no
strict gain) is unaffected.

### C2 — `theta-stability.md` §2 and `stability_checks.py` line 36

`spec_lo.append(delta-lam2*e)` should use `lam2**2 * e` for n=2 (the stated inequality (2) has lambda2^n).
The reported margin 0.0240532355 is min(delta - lam2 eps); the correct (2) lower margin is 0.0407063395.
All other margin/identity numbers match. Fix and re-run.

### C3 — `wildcards.md` §1 equivalence

`lambda_k<theta` is equivalent to a tail statement, not to `forall n>=1`. State
`exists eps>0, n0: t_k(C7^{⊠n}) <= (theta-eps)^n for all n>=n0`; finitely many early terms cannot be
absorbed into an arbitrary eps. The conditional theorem and its proof are otherwise sound.

### Minor wording (non-blocking)

- `entropy.md`: the Sibson value log(q/2) is the value at **uniform input**; the maximized Rényi capacity
  is only known to be >= alpha^*(G)=q/2 by Stage 14 (U1). Say “uniform-input lower bound”, not “capacity”,
  in the summary row. The conclusion (no sub-theta value) is unchanged.
- `matrix-delsarte.md` §4.2: the S29-A1.4 “<=7<10, <=21<33, <=98<108” values are projection-weight
  bounds in a twisted C*-quantisation, not upper bounds on Theta; the sentence “caps ... strictly below
  alpha” should not be read as a capacity bound (such a bound would contradict the certified lower bound).
- `matrix-delsarte.md` §1: “the operator-valued dual optimum is >= the scalar optimum” is correct but
  the proof shows equality; say so explicitly.

## 4. Seat-by-seat

### 4.1 matrix-delsarte — ACCEPTED

- **Theorem 1 is correct.** For feasible F and unit u, f_u(x)=u*F(x)u has Fourier transform
  u*Fhat(chi)u>=0 and f_u(x)<=-1 on allowed differences; the scalar Delsarte inequality gives
  |A|<=1+f_u(0) for every u, hence <=1+lambda_min(F(0))<=1+Tr F(0)/d. The scalar lift F=f I_d
  attains equality, and averaging (trace state) gives the same. The operator-system version follows
  because a self-adjoint element is positive iff all states are nonnegative. No hidden direction issue.
- **Block-PSD escape is exactly the blow-up.** B_d(G) = theta(G[Kbar_d]) = d theta(G):
  lower bound X_G⊗J_d/d; upper bound from an optimal G-dual M_G:
  `d M_G⊗I_d + J_N⊗(d I_d - J_d) >=0` (PSD because d I_d - J_d >=0). This is an exact proof, so
  the report's NUMERICAL table is safe (and the normalized value is theta). It is not a new bound.
- Trace/scalar projections, matrix dual/primal SDP values, and G27 calibration all rerun equal;
  max abs error 1.09e-7. Prior-art citations are close enough (Cycle16 S16.1, Step7, tracial NC); no
  missing duplicate found. Twisted-QFT wording caveat above.

### 4.2 entropy-scout — ACCEPTED after C1

- **Körner entropy = chi_f** is right (I independently checked the minimax identity on P4 and C5).
  On C7 it is 7/3 < alpha=3, correctly flagged as not an upper bound; chi_f is not multiplicative
  (5 vs 25/4 on C5^2). The complement entropy chi_f(Gbar)=alpha^*(G) is multiplicative under strong
  product (product clique covers; dual fractional-packing proof gives equality), values 5/2,7/2 and
  (q/2)^n are correct; the complement entropy is a valid spectral point but 3.5>theta.
- **Rényi/Sibson** uniform-input evaluation is correct for all orders (checked at 0.1..20, 1e-11):
  log(q/2). The Stage 14 U1 capacity lower bound >= alpha^* is the right direction; this is a collapse
  to 3.5, not a route below theta. The SDPI direction is correct and the bound is vacuous
  (Rmin=0.6725 for q=5, 0.1762 for q=7). Cube-smear beta=1 gives log(q/2).
- **Difference entropy falsifier is exact and correct:** on the C7^2 10-code H(D)=3.26569225>
  2 log theta=2.39852378 and H_2(D)=3.09224317>2.39852378; H(D)>=log M. The C5^2 diagonal code has
  I-I=I, H(D)=log 5, Ruzsa d_-=0. Difference min-entropy is alpha(G), not multiplicative, Fekete rate
  theta. No misstatement found beyond C1/wording.

### 4.3 gadgets — ACCEPTED

- The division lemma is correct and uses only supermultiplicativity; no hidden amplification is
  missed: no known spectral point has f(C7)<theta and Lovasz product gives equality at best. The
  finite-alpha warning is exactly right (I re-verified 7,19,3 and the comparisons).
- The all-n fractional-clique-cover product bound gives Theta(C7⊠H)<=3.5 Theta(H) (correct but weak).
- All exact alpha values, the G27 slice DP (2764 states, 24651 compat edges, optimum 19 with witness),
  Kneser values, division numbers and W32.3 window numbers rerun identically. The complement-sacrifice
  window is feasible (not contradictory); rational pair (3.3,70/33) works. No corrections required.

### 4.4 theta-stability — ACCEPTED after C2

- n=1 uniqueness, n=2 dual rank (101/101, 197/197), face dims (52,132), translation-invariant face dim 8
  and rank-9 vertex are all reproduced by the rerun. **Rank-8 optimum is confirmed numerically**:
  with the saved factor, trace 1.0000000000000018, objective 11.006915699018126, rank 8, edge residual
  4.09e-14. No prior rank-8 mention found; prior only rank-9 umbrella and rank-25 centre.
- R0 identity sign/factor is correct (derived and rechecked; see §2). The sharp scalar LP floor
  delta/Lmax=0.0256245579 and constant-eps example also reproduce.
- Fekete correction is right: Theta=theta only gives eta_n->0 and Q_n=1-e^{-n eta_n}; Q_n can stay ->1.
  The supermultiplicative example theta^n e^{-sqrt n} is valid. Linear log-gap condition for theta<theta is
  correctly necessary and sufficient.
- Cubic: minimal polynomial and conjugates correct; theta^n irrational for every n; norm lower bound
  1/(4(theta|theta3|)^n) and relative version decay with the stated constant 38.4577. No scalar/rank
  argument supplies a linear rate. C5^2 equality calibration support-in-Z2 is correct.
- Only required change is C2 (margin number/script).

### 4.5 wildcards — ACCEPTED as a candidate only

- **W-1 is well-defined.** TH(G) is compact convex, SC is an intersection of closed convex sets, P_n^k
  contains all 0/1 stable-set vectors, so alpha(C7^n) <= t_k(n) <= theta^n; t_k(n) is a genuine convex
  relaxation value (not assumed multiplicative). If limsup t_k(n)^{1/n}<theta then
  Theta=lim alpha^{1/n} <= limsup t_k^{1/n}<theta. No fatal logical issue beyond C3.
- Caution: the real obstacle is proving the uniform all-n statement; a finite drop t_1(2)<theta^2 is not
  enough. My probes: a single-vertex split already reaches alpha at n=1 (2 and 3); at n=2 it appears not
  to lower theta^2 (numerical only, so this suggests the one-variable disjunction is blind there).
  General splits, and multiplicativity/tensor composition, remain wholly open. The C5 odd-cycle remark is
  consistent with the n=1 probe.
- Prior art: my own FTS repeated the report's zero/irrelevant hits for split closure, split cut, theta body
  AND split. The closest archive object is the acknowledged Chvatal–Gomory closure candidate (FTC-2/CJ-5),
  a different relaxation with the same missing composition law. No duplicate sealed result found. W-2 is
  correctly labelled a conditional framework with no inequality/H_i.

## 5. Prior-art / duplication docs/notes

- I re-ran FTS for matrix-valued Delsarte (0), operator-system/tracial Delsarte (antecedents already cited),
  difference entropy (only the unrelated linear-code report), rank-8 theta (no prior; only rank-9 umbrella),
  and split closure (two false hits). No promoted claim was found already sealed.
- The only missing pointer that matters is the Marton/theta-body complement convention C1: cite
  `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r3_literature_weighted_pentagon.md:68-82` and the
  cycle8 value exp_TH(C7^2)=49/theta^2. All numerical/prior anchors otherwise check out.

## 6. Recommendation for the whiteboard

**FACT SHEET (safe; all PROVED unless tagged NUMERICAL)**

- Corridor unchanged: 3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= theta = 3.3176672073941.
- Operator-/matrix-valued two-point Delsarte no-go (Theorem 1) from trace/state projections; scalar
  lift attains; identical value theta on C5, C7, C7^2, G27. Block-PSD theta-SDP variant = theta(G[Kbar_d])
  = d theta(G) exactly (upgraded from NUMERICAL).
- Entropy collapses: exp max_P H = chi_f(G); complement entropy = alpha^* = chi_f(Gbar) multiplicative but
  3.5 on C7; theta-corner (TH of complement) gives theta exactly; Rényi/Sibson uniform value log(q/2)
  and capacity >=3.5; SDPI direction only gives vacuous lower bound; cube-smear fixed-beta -> log(q/2);
  difference-entropy falsifier at n=2 (H(D)=3.265692, H_2=3.092243 vs 2 log theta=2.398524);
  difference min-entropy=alpha.
- Gadget lemmas: supermultiplicativity division; Lovasz product equality; finite alpha quantifier warning;
  W32.3 window; exact alpha table (C7⊠C5=7, C7⊠G27=19, etc.) and G27 slice DP =19; complement-sacrifice
  window is nonempty and imposes no contradiction.
- Theta stability: R0 identity and spectral bracket (correct margin 0.040706), sharp LP floor, Fekete
  correction (Theta=theta does not give Q->0), cubic minimal polynomial/norm no-rate, n=1 uniqueness,
  face dims 52/132, rank-8 witness (NUMERICAL).

**CANDIDATE THEOREMS / OPEN PROGRAMMES (not facts)**

- W-1 split closure of TH(C7^n): definition and conditional theorem (if some fixed k has lambda_k<theta,
  then Theta<theta) are sound; existence of such k is open. Put t_1(2) and general splits on the to-do
  list; note the single-vertex n=2 probe was numerically blind.
- W-2 asymptotic-spectrum-distance pinch: framework only; no H_i.
- Any new convex-corner entropy (outside stable-set/theta/complement/VP/Haemers), nonlinear full-support
  W_{s0} SDPI, higher-order hierarchies: unexecuted candidates; must pass C5, W32.3 and the listed filters.

**Do not put on the fact sheet:** “operator-valued optimum > scalar”; block-PSD as a new all-n bound;
“theta body (without complement) gives theta”; the 0.02405 lower margin as a verification of (2); the
W-1 hypothesis `lambda_k<theta`; or finite-n alpha values as capacity upper bounds.

## 7. Artifacts

- This report: `research/08_open_exploration/2026-12-18_founding_lab/seats/adversary.md`
- Rerun scripts, outputs, independent checks: `research/08_open_exploration/2026-12-18_founding_lab/checks/adversary/`
  (`README.md`, `independent_checks.py|json`, `audit_entropy_rerun.py`, `verify_matrix_delsarte_rerun.py`,
  `theta_sdp_solutions_rerun.py`, `stability_checks_rerun.py`, `gadgets_rerun/`, `w1_split_probe*.py`).
