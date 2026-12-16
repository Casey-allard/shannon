# Step 22 · Wave 1 · seat spectral_architect (task-15)

Seat: spectral_architect (School I: spectral point architect, I-1/I-4) · anchor: wick /home/callard/shannon @ 110162c · date 2026-12-16.
Scope: weighted-pentagon fixed-type gap (H22-001) + admissibility-filtered spectral-point hunt (H22-015).
All work CPU-only on wick, <=8 threads, no commits, written only in this seat dir. Tags: [Proved]/[Numerical]/[Idea]/[Refuted].
Files: this README; 01..07b scripts; results/*.json (see §8). No running jobs.

## 0. One screen

- H22-001 (weighted-pentagon fixed-type gap) — **tested, no drop.** Marton's value at the theta-optimal type is
  **lambda(C5,p*) = 0.141752247105** nats, p* = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235),
  theta_w(P*) = 367.588557739 [Numerical; 3 formulations agree to 1e-10]; lambda(sigma p*) = 0.604266.
  The seeded first test (type-refined fractional Haemers at n=2,3) is **vacuous at p***: the nearest rational
  types P2=(1,0,0,0,1)/2 and P3=(2,0,0,0,1)/3 are at L1 0.4655 / 0.1322 from p*, are supported on the clique
  {0,4}, have lambda(Pn)=0, and their type classes are K2 / K3 with H_f^F=1 for all F. So (1/n)log H_f = 0 = lambda(Pn).
- Full n=2,3 type-class scan (50 types): every type-class graph is **Haemers-tight** H^F = H_f^F = alpha(T_P) for
  F in {F2,F3,Q}=R. 25/50 types tie (1/n)log alpha = lambda(P); 25/50 show a finite-n deficit 0.0959..0.3466 nats.
  None is a proof (finite-n deficits close in the limit, §3.3). **No escalation.**
- Structural reason the seeded n=2,3 test cannot see p*: the three small masses of p* sum to 0.03186; no rational
  type is near p* until n=23 (first lambda>0 nearest type: n=23, (16,1,0,0,6), lambda=0.12482; n=30
  (21,1,0,0,8) 0.10465; n=50 0.16344; n=60 0.14255; n=64 0.13562; no full-support nearest type for n<=64).
- H22-015 (mixed Lovasz-Motzkin Theta_mix) — **anchor computation only.** Independent active-set KKT reproduces
  Psi_{2,1}(C7;1) = 7+theta(C7) = 10.317667207394095 and the G1 gate Psi_{2,1}(C5) = 5.0 exactly; kernel validated
  on the record's (3,1) witness (34.724870885797). Affineness of theta -> log Theta_mix(theta): **undecided**:
  finite-d lower bounds sit 0.0105..0.0605 below the endpoint chord (all consistent with affine).
- Calibration: G1 PASS (lambda(C5,U)=log sqrt5 by dual formula; Psi_{2,1}(C5)=5); W32.3 window arithmetic verified;
  G27 and G0 NOT computed (flagged, §5). Corridor unchanged; nothing decisive for Theta(C7).

## H22-001 card

    H22-001  weighted-pentagon fixed-type gap (type-adaptive Vrana corner)   Owner: spectral_architect   State: tested
    Claim (exact): for P* = C5[359,19,8,8,348] and its theta-optimal type
      p* = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235), C(C5,p*) < lambda(C5,p*) = 0.1417522471,
      equivalently Theta_w(P*) < theta_w(P*) = 367.588557739, hence Theta(C7) < theta(C7) via Thm D2.
    Type: new spectral point (type-adaptive Vrana corner) / exact computation
    Assumption broken: A5 "the known spectral points exhaust the spectrum"; requires a genuinely new extreme
      point (A15: no mixture/interpolation of known points enters the window).
    Nearest prior: STEP21_SYNTHESIS §2 Bridge A (:89-94), §3 #1; spectral_synth/README.md S1 (:110-130);
      STEP19_BLACKBOARD_SYNTHESIS §4.6 (:216); r3_literature_weighted_pentagon.md §3a (:110-132);
      p* and 0.14175: r3_constructor.md:38,221.
    Why not sealed: C(C5,p) is open for every non-uniform full-support p (Tuncel et al. 2009;
      Charpenay-Le Treust-Roumy 2023/25). Not conic/SDP/SOS, not rank/submodular, not local/Fourier,
      not finite-certificate. HTS, theta*, minrk* are already >= theta_w on weighted C5: do not rerun.
    Path to Theta(C7): (1) C(C5,p*)<lambda => Theta_w(P*)<theta_w(P*) (Vrana G-join);
      (2) Step-19 Thm D2: Theta(C7) <= Theta_w(H6) <= 322 + Theta_w(Q); (3) Zuiddam => window spectral point.
    First test: type-refined fractional Haemers H_f^F(C5^{boxtimes n}[T_{P_n}]) at n=2,3, F in {F2,F3,Q}=R,
      P_n nearest rational types to p*; compare with e^{n lambda(P_n)} (correct) and lambda(p*) (as seeded);
      success = a uniform sequence of rates < lambda; kill = no type near p* / all values >= lambda(P_n).
    Calibration: W32.3 window non-empty (§5); G1 lambda(C5,U)=log sqrt5 & theta_w(1)=sqrt5 PASS;
      G27 NOT computed (flag); G0 not tested (uses exact zero conflict).
    Result / evidence: lambda(p*)=0.141752247105; p* above; n=2,3 nearest types degenerate (K2/K3, lambda=0,
      H_f=1, rate 0); 50-type scan H_f=alpha everywhere; 25 tie / 25 finite-n deficit; no drop (§3).
    Abandon if: F_{H_f}(C5,p*) >= lambda(p*) is shown, or the weighted-pentagon primal catches lambda;
      park the seeded n=2,3 test itself (it cannot resolve p*).

## H22-015 card

    H22-015  mixed Lovasz-Motzkin Theta_mix(theta)                    Owner: spectral_architect   State: tested (anchor)
    Claim (exact): with M_{d,k}=L_{u1}^{\otimes(d-k)} \otimes (I+beta A(C7))^{\otimes k}, u1=1/(2cos(pi/7)),
      Psi_{d,k}(C7;beta) = (min_{p in Delta} p^T M_{d,k} p)^{-1}, Theta_mix(theta) = lim_{k/d->theta} Psi_{d,k}(C7;1)^{1/d}:
      Theta(C7) <= Theta_COP(alpha_theta) <= Theta_mix(theta) <= theta(C7), Theta_mix(theta) >= theta^{1-theta} Theta^theta,
      and Theta(C7)<theta(C7) <=> exists theta in (0,1) with Theta_mix(theta)<theta(C7). Question: is theta -> log Theta_mix(theta) affine?
    Type: new spectral point (all-d upper-bound family, proportional-rank mixed kernel)
    Assumption broken: escapes the fixed-level seals: proportional rank k=theta d is not covered by fixed-r
      seals (Thm D20-2 breaks at r>=n/2) and no PSD+nonneg (DNN) dual can see it (<X_Lov^{\otimes d},M> = 1).
    Nearest prior: Stage 26 cycle 21 (CYCLE21_UR1PP_REPORT.md:15-41,70-71; CYCLE21_QUORUM_BLACKBOARD.md:29,73-74;
      Thm U21-1/2); spectral_synth/README.md S3 (:146-161); STEP21_SYNTHESIS:107.
    Why not sealed: "100% virgin" family; fixed-level conic/SDP/rank seals do not apply; no known non-DNN global bound.
    Path to Theta(C7): (1) Theta(C7)<=Theta_COP(alpha_theta)<=Theta_mix(theta) for every theta;
      (2) Theta<theta <=> exists theta Theta_mix(theta)<theta; (3) any all-d bound < theta gives Theta<theta
      and (non-constructively) a spectral point in the W32.3 window.
    First test: (a) active-set KKT on d=2 (49 dims) vs 7+theta and the C5 gate; (b) validate the kernel on the
      record's (3,1) KKT witness; (c) tabulate finite-d Psi^{1/d} against the endpoint chord.
    Calibration: G1 Psi_{2,1}(C5)=5 PASS; W32.3 window as above; G27 NOT computed (flag);
      G0: Motzkin-Straus bound uses exact zero constraints (M=0 on non-edges); no ghost test.
    Result: Psi_{2,1}(C7)=7+theta=10.317667207394095 [Numerical, active-set, support 12];
      Psi_{2,1}(C5)=5.000000; (3,1) witness reproduces 34.724870885797; finite-d roots below chord by
      0.0105..0.0605 -> affineness undecided; no drop (§4).
    Abandon if: affineness is proved (the family is then fixed by its endpoints), or an all-d bound Theta_mix(theta)>=theta.

## 2. Marton lambda at p* (H22-001 input)

Solved 3 ways — all agree [Numerical]:
- primal weighted-theta SDP (X>=0, tr X=1, X_ij=0 on cycle edges): theta_w = 367.5885577389; p*_i = sqrt(w_i)(X sqrt(w))_i/theta_w.
- theta-body SDP (H(q)+max sum q_i log x_i over Y>=0, Y00=1, Y_{i+1,i+1}=Y_{0,i+1}, Y edges=0): 0.141752247105.
- convex dual inf_s [log theta_w(e^s) - p*.s]: 0.141752247070.
Identities: lambda(p*)+lambda(sigma p*)-H(p*) = -3.6e-11 (sigma: i->2i is C5bar->C5 iso; H(p*)=0.7460183049);
p* is an optimizer of p -> lambda(p)+p.log w to 1e-9 (300 Dirichlet + 20 axis perturbations all below);
theta_w(P*) - 367.549380 = 0.039178 (certified LB 0.039157) (C23 needs 99.9893% of theta_w; the 1.1e-4 nat requirement matches 0.141752-0.14164).
G1 check: lambda(C5,U)=log sqrt5=0.804718956 (theta_w(1)=2.236067978; dual formula at s=0; 250 random s perturb
give f(s)>=f(0)). NOTE: the theta-body SDP solver fails numerically at uniform (returns -4.02): treat as solver
artefact (the point x=1/sqrt5 is in TH; all 50 rational types satisfy the splitting identity to 9e-11).

## 3. First test detail (H22-001): type-refined fractional Haemers, n=2,3

### 3.1 Object
Vrana's probabilistic refinement (Prop 3.4, arXiv:1903.01857): F_f(C5,P) = lim_n (1/n) log f(C5^{boxtimes n}[T^n_{P_n}]),
P_n -> P rational. For f=H_f^F this is the "type-refined fractional Haemers"; alpha <= H_f gives C(C5,P) <= F_{H_f}(C5,P).
So a sequence P_n->p* with rates (1/n)log H_f(T_{P_n}) < lambda(p*) uniformly would give C(C5,p*)<lambda(p*).
Definitions used: T_P^n = exact type class of P in C5^n; H^F = min rank of a fitting matrix (M_ii !=0, M_ij=0 on
non-edges); H_f^F = lim_k H^F(G^{boxtimes k})^{1/k} (Vrana refinement convention).

### 3.2 Numbers at n=2,3 (all 50 exact types enumerated)
Nearest rational type to p* (L1):
  n=2: (1,0,0,0,1)/2, L1=0.4655, type class = K2, lambda(P)=0, H^F=H_f=1, (1/n)log=0.
  n=3: (2,0,0,0,1)/3, L1=0.1322, type class = K3, lambda(P)=0, H^F=H_f=1, (1/n)log=0.
  n=4: (3,0,0,0,1) L1=0.0982; n=5: (4,0,0,0,1); n=6: (4,0,0,0,2); n=10: (7,0,0,0,3) L1=0.0655; ... all lambda=0.
  n=23: (16,1,0,0,6) L1=0.0606, lambda=0.12482 (first positive); n=30: (21,1,0,0,8) 0.10465;
  n=50: (35,1,1,0,13) 0.16344; n=60: 0.14255; n=64: (45,1,1,0,17) 0.13562.
Full scan (n=2,3): 50 types collapse to 5 (n,alpha,lambda) classes:
  (3,1,0) x15 equal | (2,1,0) x10 equal | (2,2,0.693147) x5 deficit 0.346574 |
  (3,3,0.636514) x15 deficit 0.270310 | (3,3,0.462098) x5 deficit 0.095894.
For every one: H_f^F(T_P)=alpha(T_P), i.e. these type-class graphs are Haemers-tight; field-independent:
  F2/F3 brute force for N<=6 (3^12 matrices; e.g. C6-type minrank 3 in F2 and F3), Q by explicit all-ones
  fitting matrices (rank 3) lifted from the F2 solutions; K2/K3/edgeless/3K2 all H=alpha.
Counts: 25 equality, 25 strict finite-n deficit (min 0.095894, max 0.346574).

### 3.3 Why this is NOT a drop
(1) The seeded comparison "(1/n)log H_f vs lambda(p*)" would read 0 < 0.14175 at the nearest types — a FALSE
    alarm: those P_n are not p*; their own Marton value is lambda(P_n)=0 (support {0,4} is a clique), and their
    type capacity is 0. Correct comparator is e^{n lambda(P_n)}: equality there.
(2) A strict finite-n deficit at some other type P (e.g. n=2 independent pair (1,0,1,0,0): alpha(T)=2,
    (1/2)log2=0.3466 < lambda(P)=log2) is NOT a proof of C(C5,P)<lambda(P): Vrana's F is the SUP over k of
    type-class values (Prop 3.3), and the k=1 value is only a lower bound on F. That example is asymptotically
    tight: T_{P^n} is edgeless of size ~2^n, so the rate tends to log2=lambda(P).
(3) To decide C(C5,p*)<lambda we would need a uniform-in-k exponential bound (limsup < lambda), or an
    n-uniform type-LP dual. At n=2,3 the exact alpha is already known (hence no LP can improve a type class),
    and no type at that n is near p* anyway. A D5 wr S_n type-LP we did not build: at n=2,3 its value cannot
    beat the exact alpha, so it cannot decide p* either.

### 3.4 What would change the verdict
Compute the limit F_{H_f}(C5,p*) with types at n ~ 100 (where full support and p* are resolved), or prove a
per-k bound. Alternatively a genuine fixed-type Delsarte-type LP at n where types approximate p*.

## 4. H22-015 first computation detail

Kernel (Stage-26 cycle-21 definitions, reimplemented independently): L_{u1} = I + u1 A(C7), u1 = 1/(2 cos(pi/7)) =
0.5549581321; M_{d,k}(beta) = L_{u1}^{otimes(d-k)} otimes (I + beta A(C7))^{otimes k}; Psi = 1/min_{p in Delta} p^T M p.
Validated: our apply_mixed equals an explicit Kron product for d=2 (1e-17); solving the KKT linear system
M_SS p = (1/psi) 1 on the record's d=3,k=1 witness support gives p>=0 and energy 1/34.724870885797 exactly.
New active-set KKT run (support/KKT iteration from random supports, 49 dims, 300 trials):
  Psi_{2,1}(C7;1) = 10.317667207394095 = 7+theta(C7)  (support 12)
  Psi_{2,1}(C5;1) = 5.000000000000000  (G1 gate)
Affineness table (recorded finite-d values; theta=k/d; chord = theta^{1-theta} Theta_lo^theta evaluated with
Theta_lo=3.2588407547461085):
  theta  d,k   Psi^{1/d}   chord     gap (chord-root)
  1/3    3,1   3.262473    3.297941  0.035469
  1/2    4,2   3.251156    3.288122  0.036966
  2/3    3,2   3.217794    3.278333  0.060539
  3/4    4,3   3.234720    3.273449  0.038729
  3/5    5,3   3.263354    3.282245  0.018892
  4/5    5,4   3.260007    3.270522  0.010515
Finite-d Psi^{1/d} are LOWER bounds on Theta_mix(theta), and Theta_mix >= chord always. Every finite root lies
below the chord (as it must); the table is consistent with affine but does not test it. Deciding affineness
needs the all-d limit (e.g. a transfer-matrix recurrence, as the record's 30-class DP for (2,1)_infty).

## 5. Calibration

| gate | status | evidence |
|---|---|---|
| G1 (C5) | PASS | lambda(C5,U)=log sqrt5=0.804718956 (dual formula; theta_w(1)=sqrt5); Psi_{2,1}(C5)=5.0; C5 mixed-kernel values stay 5^{d/2} per record |
| W32.3 | window verified | x in [3.2588407547, theta), y in (7/x, min(c,7/3)], c in [sqrt5,5/2]; x=3.30: y in (2.121212,2.236068]; x=Theta_lo: (2.148003,2.236068]; x=theta: lower 2.109916=theta(C7bar); strict xy>7 |
| G27 | NOT COMPUTED | no explicit candidate point constructed; any induced spectral point must give f(G27)<=7; flagged open |
| G0 | not tested | both mechanisms use exact zero conflict (M=0 on non-edges / type-class independence); no ghost run |
| corridor | consistent | lambda(p*)=0.141752 vs C23 requirement 0.14164 (1.1e-4); no claim of a drop |

Window arithmetic rows: x=3.2588407547 -> ymin 2.148003; 3.26 -> 2.147239; 3.265544 -> 2.143594;
3.27 -> 2.140673; 3.28 -> 2.134146; 3.30 -> 2.121212; 3.31 -> 2.114804; theta -> 2.109916.
No mixture enters: log-convex interpolation at vertex-transitive C7 gives the geometric mean >= theta.

## 6. Novelty vs prior (archive_search + ledger check)

- lambda(C5,p*) and p*: re-derivation of the record (r3_constructor.md:38,221; STEP19_BLACKBOARD_SYNTHESIS:216:
  0.14175; r3_literature_weighted_pentagon.md) — not new, confirmation to 1e-10 [Numerical].
- Type-refined fractional Haemers at n=2,3: no prior computation found; first explicit evaluation and first
  classification of the n=2,3 type-class graphs [Numerical]. Prior text: S1 sheet (spectral_synth:110-130),
  first-test sentence STEP21_SYNTHESIS:89-94. Queries: "type-refined fractional Haemers",
  "fractional Haemers weighted pentagon", "type class C5 strong product exact independence number".
- Vrana refinement formalism: arXiv:1903.01857 Prop 3.3-3.4 (refs/ in Step 21); classical.
- mixed LM Theta_mix: definition/theorems Stage 26 cycle 21 (Thm U21-1/2); our (2,1) anchor is a
  re-derivation [Numerical]; active-set solver is new code; affineness question still open (spectral_synth:146-161,
  STEP21_SYNTHESIS:107; "never asked").
- Verdict: new computations only; no new theorem; no refutation of the weighted-pentagon route beyond the
  n=2,3 test being vacuous.

## 7. Verdict and next step

- H22-001: tested; seeded first test negative/vacuous; route NOT refuted. Next: (i) compute the Vrana
  refinement F_{H_f}(C5,p*) at n~100 (type classes are large; need structure); (ii) a D5 wr S_n type-LP with
  fixed type at such n; (iii) weighted-pentagon primal alpha_w(P*^m) (record: 367, 134753, 49475407; m=5 is
  the first n where a gap at the C23 rate could show). What would make me abandon: F_{H_f}(C5,p*) >= lambda(p*).
- H22-015: anchor done; affineness open. Next: compute Psi_{6,3}, (4,1) beta=1 and the general-(r,k)
  odd-cycle K2 sharpening; a transfer-matrix recurrence for theta=1/2. What would make me abandon:
  affineness proved or an all-d bound Theta_mix(theta) >= theta.
- No running jobs. No commits.

## 8. Files (all in this dir)

  01_marton.py / results/01_marton.json        lambda(p*), p*, identities, nearest types
  02a_typeclasses.py / results/02a_typeclasses.json     n=2,3 type-class graph census (alpha)
  02b_type_lambdas.py / results/02b_type_lambdas.json   lambda(P) for all 50 types (splitting identity)
  03_minrank.py, 03b_brute6.py, 03c_inspect.py, 03d_qrank.py    H^F for type classes (F2,F3,Q)
  04_summary.py / results/04_summary.json      combined table, 25/25 equality/deficit split
  05_nearest_types.py / results/05_nearest_types.json   nearest rational types n=2..64 and their lambda
  06_theta_mix.py, 06b_diag.py, 06c_validate.py, 06d_activeset.py / results/06_theta_mix.json
  07_final_checks.py, 07b_uniform_gate.py / results/07_final_checks.json, 07b_uniform_gate.json
Reproduce: cd this dir; CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B 01_marton.py
(then 02a, 02b, 03, 04, 05, 06, 07). 06_theta_mix.py used naive FW (fixed values from 06d); use 06d for the
certified anchor. All numbers in the cards are in results/04_summary.json and results/07_final_checks.json.
