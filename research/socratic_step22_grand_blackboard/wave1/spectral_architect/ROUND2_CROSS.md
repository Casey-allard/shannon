# Step 22 · Round 2 · seat spectral_architect — ROUND2_CROSS

Seat: spectral_architect (task-15) · anchor 110162c · 2026-12-16 · Round-2 cross-pollination court.
Read: ROUND1_SYNTHESIS.md + all 8 Wave-1 READMEs. Wrote only this seat dir (README.md untouched).
New files: this file; w2_*.py, w2c_*.py; results/w2_summary.json, results/w2_passband_typeLP.json,
results/w2_fusion_typemix.json, results/w2_profile_better.json. Tags: [Proved]/[Numerical]/[Idea]/[Refuted].

## 0. One-screen

- ATTACK A1 (H22-006 pass-band; decisive). The central novelty claim "P_pass >= (theta/7)^d is NOT a
  Delsarte-relaxation consequence" is FALSE [Proved]: the inequality is a 2-line linear consequence of
  the Delsarte type-LP (pair the type law with the Lovasz dual h; the identity is just edge-zero +
  anchor). Numerically: min P_pass over the Q-psi type-LP feasible set = (theta/7)^d exactly for
  d=2..7 and all T; P_pass is CONSTANT = threshold on the whole (positive-dimensional) optimal face.
  So delta_d cannot be bounded from OA/type-level constraints. Also "the theta-optimal inner
  distribution has P_pass=0" is false: all LP optima have P_pass=(theta/7)^d.
- ATTACK A2 (H22-005 profile). The quoted "profile-optimized bound 21.975837" is NOT optimal:
  using their own P,D,s, the profile y=0.5 e_(V2,V3) + 0.5 e_(V3,V3)+ gives lambda=0.75,
  D_eff=10.666667 and bound 18.048229 (1.218x better). Their conclusion (cannot beat LP 11.0069)
  is unaffected. Branching / Gelfand data checked: all consistent.
- FUSION F1 (H22-006 x H22-001, C5 pass-band). Same LP-linearity holds for C5: min P_pass = (1/sqrt5)^d
  exactly for d=1,2,3; exhaustive over all independent sets: d=1 min 0.476393 (1.065x thr), d=2
  min = 0.2 = threshold, attained by a 5-set. C5 has ZERO pass-band excess at d=2 => a type-adaptive
  pass-band cannot supply the weighted-pentagon fixed-type gap.
- FUSION F2 (H22-015 x H22-001, type-adaptive mixed LM). The natural type-restricted mixed kernel
  fails its theta=0 endpoint test: max |theta0 - lambda(P)| = 0.3466 over all 50 n=2,3 types.
  The quadratic type-restricted Motzkin-Straus is not Marton's lambda.
- mixed-LM affineness: still UNDECIDED. A finite-d point cannot settle it (all finite-d Psi^{1/d}
  are lower bounds on Theta_mix(theta); a value below the chord is consistent with affine). No new
  d=4..6 value computed; no proof.
- Top-3 ranking (whole board): 1. H22-repTQ-1 (tracial n=4); 2. H22-005 / H22-CH-2 frame-profile
  E=std; 3. H22-015 (mixed-LM affineness). H22-006 downgraded (Delsarte restatement).

## 1. Attacks on other seats

### A1 — H22-006: the pass-band inequality is a linear Delsarte consequence [Proved]

Target: geometry_fourier/README.md §1 ("COROLLARY (II)", "Why this is not Delsarte-linear ... the
theta-optimal inner distribution has P_pass=0 ... the linear relaxation gives only 1.024-1.027x
threshold") and card H22-006 ("Assumption broken", "Why not sealed").

Derivation. Let h be the C7 Lovasz dual on Z7^d: h(0)=1; h(x)=c=1/(2cos(pi/7)) iff x has exactly
one coordinate +-1 and all others 0; h=0 on every other difference. Its Fourier transform is the
product hhat_m = prod_i hhat1(k_i) with hhat1(0)=2.109916, hhat1(+-1)=1.69198, hhat1(+-2)=0.75299,
hhat1(+-3)=0 (pass band m3=0; null band m3>0), and hhat_0=(7/theta)^d.
For ANY Q-psi type-LP vector a (a_0=1, edge-type a_t=0, Delsarte X_m=phi_m.a >= 0):

    sum_m hhat_m N_m X_m = sum_t a_t sum_m hhat_m K_m(t) = 7^d sum_t a_t h_t = 7^d a_0 = 7^d.

The middle equality is Fourier inversion for h. Since X_m>=0, hhat_m<=hhat_0 on m3=0, hhat=0 on m3>0:

    7^d = sum_{m3=0} hhat_m N_m X_m <= hhat_0 * 7^d * P_pass  =>  P_pass >= 1/hhat_0 = (theta/7)^d.

No actual-independence input is used beyond the LP constraints (a_edge=0, a_0=1, X>=0). So both
the identity (I) and Corollary (II) are Delsarte-LP consequences.

Numerics (w2_verify_passband_linear.py, w2_passband_typeLP.py, w2c_optface_range.py):
- identity on witnesses d=2,3,5: sum hhat N X = 49, 343, 16807 exactly; sum_t a_t h_t = 1.
- min P_pass over the Q-psi feasible set = (theta/7)^d exactly for every d=2..7 and every
  T=0..Tmax(d) (ratio 1.000000000): e.g. d=2 0.2246309326, d=3 0.1064643827, d=7 0.005372092.
  OA strength T changes nothing. (w2_summary.json.)
- the optimal face is positive-dimensional (random linear objectives range over gaps up to 8.7 at
  d=2 and 29.7 at d=3), yet P_pass is CONSTANT = threshold on it (min=max=threshold; d=2 both
  0.2246309326). Every LP optimum has P_pass=threshold>0.
- Therefore "the theta-optimal inner distribution has P_pass=0" is false for the type-LP; and the
  "linear relaxation min P_pass = 1.024x threshold" (w1_passband_linear_lp.py) comes from an
  under-constrained LP (only sum p=1, sum hhat p=1, p(0) fixed) -- weaker than Delsarte, so its
  minimum cannot prove that Delsarte does not imply the bound.

Consequence for the Round-2 question ("can delta_d be bounded from OA/type-level constraints?"):
NO. The type-LP already implies the full bound and admits equality on its optimal face; the
observed excess (e.g. witness d=2 P_pass 0.293624 vs 0.224631; P_max=0.730483 vs threshold
0.775369) is integrality content the LP cannot see. What survives of H22-006: the exact P_max
enumerations (d=1,2), the BCK relaxation, the d=7,10 witness profiles. Suggested ledger edit:
retract the "not a Delsarte consequence" claim; H22-006 = Delsarte restatement + finite-d data.

### A2 — H22-005: "profile-optimized bound 21.975837" is not optimal; 18.048229 achievable [Numerical]

Target: coding_hierarchy/README.md §3 table ("optimised profile bound 21.975837" for every 1-dim E)
and card H22-coding-hierarchy-1 ("profile-optimized ... equals 21.975837").

With their own n2_graph_results.json (triv: P 10x10, D=[4,4,4,8,8,8,1,4,4,4], s=0.3887395330,
bound=(1-s)/(dE(lambda-s))*D_eff, lambda=min_nu sum_omega P_{omega,nu} w_omega/w_nu):
- their weights are ~ e_9 ((V3,V3)+, self loop .5): lambda=.5, D_eff=4 -> 21.975837.
- take y = 0.5 e_5 + 0.5 e_9 ((V2,V3) D=8 and (V3,V3)+ D=4): lambda=0.75,
  D_eff=1/(0.25/8+0.25/4)=10.666667, bound=(1-s)/(0.75-s)*10.666667=18.0482291127.
  (random search first gave 19.727; 1-D pair optimisation gives t=0.5 exactly, same 18.048229.)
- so the quoted optimum is wrong by 1.218x; their optimize_bound (04_n2_graph.py:199-221) uses
  Nelder-Mead from rng.normal(0,1) starts and missed the boundary profile. We did NOT prove
  18.048229 is the global infimum (it is an upper bound on the min).
- Verdict unchanged: 18.05 >> 11.006916 = theta^2. "Scalar profile cannot beat LP" stands; correct
  the number.
- Checked independently with no error found: dim Ind_H^G(E)=49 for the four 1-dim E, 98 for E=std;
  mult>1 only at (V1,V2),(V1,V3),(V2,V3) (3 irreps) for E=std; E=triv mult<=1 (Gelfand).
- Hidden assumption (not an error; they flag it): an n=2 frame-profile bound <11.0069 would still
  not be an n-uniform bound; the "two-row D7-wreath lift" is unproved (the honeycomb q-ary two-row
  construction is for Hamming schemes; C7's cyclic adjacency is not one).

## 2. Fusions

### F1 — H22-006 x H22-001: C5 pass-band leakage at fixed type (first test: negative) [Numerical]

- Exact claim / cross-question: for C5 with the C5 Lovasz dual (h(0)=1, h(+-1)=1/(2cos(pi/5)),
  h else 0; hhat1(0)=sqrt5, hhat1(+-1)=1.381966, hhat1(+-2)=0), the pass band is m2=0 and
  P_pass >= (1/sqrt5)^d is again a Delsarte type-LP consequence; if a type-adaptive pass-band
  (weighted by p*) existed, could it give C(C5,p*)<lambda(p*)?
- Assumption broken: "the C7 pass-band excess delta_d>0 is a nonlinear resource transferable to
  the weighted-pentagon type problem / to a type-refined C5 bound".
- Nearest prior: H22-006 (geometry_fourier §1-3), H22-001 (my R1), Marton lambda, C5 gate.
- First test (w2_fusion_C5_passband.py): q=5 type-LP (correct N_t=Mult*2^{#nonzero}) gives the
  correct values sqrt5^d (d=1,2,3: 2.236068, 5, 11.18034) and min P_pass = (1/sqrt5)^d exactly
  (ratios 1.000000000; threshold 0.4472136, 0.2, 0.0894427). Exhaustive over all independent
  sets in C5^d: d=1 11 sets -> min P_pass 0.476393 (ratio 1.065, size 2); d=2 1411 sets ->
  min P_pass 0.2 = threshold exactly, attained by the 5-set
  S={(0,1),(1,3),(2,0),(3,2),(4,4)} (second coord = 2i+1 mod 5); max P_pass d=1 0.60, d=2 0.3753.
- Result: [Numerical] the C5 pass-band bound is tight at d=2 (zero excess, attained by an actual
  code). A type-adaptive pass-band therefore gives no gap for C(C5,p*)=lambda(p*). Fusion is a
  negative; the pass-band mechanism does NOT transfer to the weighted-pentagon route.
- Calibration: G1 C5 (theta=sqrt5, LP value correct); d=1,2 exhaustive; no over-kill.

### F2 — H22-015 x H22-001: type-adaptive mixed Lovasz-Motzkin (theta=0 endpoint test: negative)

- Exact claim: for a rational type P on C5^n the type-restricted mixed kernel
  Psi^P_{n,k} = (min_{x in Delta(T_P)} x^T (L_{u1(C5)}^{otimes(n-k)} otimes (I+A(C5))^{otimes k}) x)^{-1}
  should at theta=0 reproduce Marton's lambda(P): theta0(P) := -(1/n) log min_{x in Delta(T_P)}
  x^T L_{u1}^{otimes n} x  =? lambda(P), so that a type-adaptive Theta_mix interpolates
  lambda(P) -> C(C5,P) and could attack the weighted-pentagon gap.
- Assumption broken: "the mixed-LM quadratic Motzkin-Straus kernel has a type-adaptive lift whose
  theta=0 end is the entropy-type Marton lambda(P)".
- Nearest prior: H22-015 (my R1), H22-001 (Vrana lambda), Theta_mix (Stage 26 cycle 21).
- First test (w2_fusion_typemix.py): all 50 n=2,3 exact types, brute-force simplex minimum over
  all supports (N<=6). max |theta0 - lambda(P)| = 0.34657, mean 0.1627.
  Examples: independent-pair type (0,0,1,0,1) n=2: lambda=0.6931, theta0=0.3466 (=lambda/2);
  C6-type (0,0,1,1,1) n=3: lambda=0.4621, theta0=0.4081 (theta1=0.3662). FAIL.
- Result: [Numerical] the quadratic type-restricted kernel is NOT lambda; the naive fusion fails
  its endpoint test. A type-adaptive mix would need Vrana's theta-body/entropy corner (not a
  quadratic kernel); no such construction proposed here.
- Calibration: C5 uniform x=(1/5,...): x^T L x = 0.447214 = 1/sqrt5 -> theta0 = log sqrt5 = lambda(U); 50-type scan exact minima.

## 3. Updated disposition (after reading all seats)

- H22-001 (mine): STILL tested, no drop. Round 2 adds two negative fusions (F1, F2) and no new lead;
  pass-band and mixed-LM do not reopen the weighted-pentagon gap. Next: compute the Vrana refinement
  F_{H_f}(C5,p*) at n~100 (not started); or the weighted-pentagon primal alpha_w(P*^m).
  What would change the verdict is unchanged: a uniform family of rates < lambda(p*).
- H22-015 (mine): anchor only; affineness STILL OPEN. A finite-d value cannot settle it: all
  finite-d Psi^{1/d} are lower bounds and lie 0.0105..0.0605 below the chord (consistent with
  affine). Highest-value next: the missing d=6 mixed value (6,3) (117649-dim); if its root
  exceeded 3.288122 (the chord at theta=1/2) affineness would be refuted. Not computed; no
  certified d=4..6 improvement obtained. We did NOT find a proof of affineness.
- Other seats: see attacks; H22-006's non-Delsarte claim should be retracted; H22-005's 21.975837
  should be corrected to <=18.048229 (conclusion intact); branching data for H22-005 are correct.

## 4. Ranking — 3 most promising cards after Round 2 (one line)

1. H22-repTQ-1 (tracial n=4): the missing datum; exact B4/Wedderburn reduction is ready; Aitken
   3.312586 < theta, so a continued drop would prove Theta<theta.
2. H22-005 / H22-CH-2 (E=std frame-profile at n=2): the one untried matrix-valued calculation on
   the board; a finite positive needs an n-uniform lift to count.
3. H22-015 (mixed-LM affineness): virgin all-d family; cheap missing d=6 point; any non-affine gap
   would be new. (Then H22-023 holonomy, H22-024 growing-degree PS, H22-026 char-7.)

## 5. Files added this round

w2_passband_typeLP.py -> results/w2_passband_typeLP.json (Q-psi optimal-face P_pass, d=2..7, all T)
w2c_passband_diag.py, w2_verify_passband_linear.py, w2_verify_h.py, w2c_optface_range.py,
w2c_witness_feas.py  (checks for Attack A1)
w2c_profilecheck*.py, w2c_profile_pair.py, w2c_branch_check.py -> results/w2_profile_better.json
w2_fusion_C5_passband.py  (F1), w2_fusion_typemix.py -> results/w2_fusion_typemix.json (F2)
w2_make_summary.py -> results/w2_summary.json (normalised numbers quoted above)
No commits; CPU only; no running jobs.
