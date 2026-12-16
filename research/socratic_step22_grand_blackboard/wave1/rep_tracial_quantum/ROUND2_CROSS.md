# Step 22 — Round 2 cross-pollination court · seat rep_tracial_quantum

**Seat:** rep_tracial_quantum · **Round:** 2 · **Date:** 2026-12-16 · **Anchor:** 110162c
**Deliverable:** this file (README.md from Round 1 is unchanged); new scripts/JSON in this seat dir.
**Read:** ROUND1_SYNTHESIS.md + all 8 Wave-1 READMEs + the Round-2 files already on disk (16:38-16:45).
**Corridor:** 3.258840066218353 [Lean] <= 3.2588407547461085 [audited] < Theta(C7) <= vartheta = 3.3176672073940954 (unchanged).

## 0. One screen

- **Attack A1 (decisive, independent):** geometry_fourier H22-006's central claim "P_pass >= (theta/7)^d is
  not Delsarte-linear" is false. I solved the d=1 Delsarte type-LP explicitly: min P_pass over the LP-feasible
  set = (theta/7) exactly; the LP-max inner distribution (a2,a3)=(0.80193774, 0.35689587) has P_pass = threshold
  = 0.473952 (not 0). So H22-006 collapses to the Delsarte LP (same conclusion the other seats reached
  independently in their R2 files).
- **Attack A2:** spectral_architect H22-015 is a nonconvex QP: lambda_min(M_{2,1}) = -1.692 (lambda_min(I+A)
  = -0.802). Random-restart PGD reproduces 10.3176672073941 (anchor verified), but a uniform-start PGD lands
  at a local min Psi=7.741; active-set KKT is not a global certificate. Their "finite-d roots below the chord"
  table is not diagnostic for affineness: finite-d Psi^{1/d} are lower bounds and Theta_mix >= chord always,
  so "below chord" is automatic for any finite bound.
- **Fusion H22-F1 (new, tested): the pass-band identity extends verbatim to tracial moments.**
  sum_xi hhat(xi) rhohat2(xi) = 7^d rho1 for rho2(d)=tau(P0 Pd) [proved]. At the n=2 Tracial_NC optimum
  rhohat2 >= 0 on the pass band (min +3.50e-3), P_pass^tr = 0.267369 = 1.190x threshold (classical d=2 optimum:
  0.293624 = 1.307x). So the pass-band inequality survives at the tracial optimum (and is slack there).
- **Own card update:** n=4 feasibility is now settled *positively*: after B4 reduction the SDP has
  3,192 scalar variables (1+30+3,161), 38 distinct PSD blocks (19+19), svec 20,072 (dedup) / 103,297
  (with d copies) / 5.58M raw. Max block 60. No size obstacle; the missing piece is the explicit isotypic basis.
  Extrapolation: a_n = 3, 3.2095747, 3.2786391 -> root_4 predicted 3.301-3.304 (Tracial_NC(C7^4) ~ 118.8-119.1).
- **Accept extremal_additive A3:** the Aitken 3.3126 is a heuristic threshold, not a bound (recast the card's
  success line accordingly; n=3 was not re-verified by me).

## 1. Attacks

### A1 — H22-006: pass-band inequality is a Delsarte type-LP consequence [Proved + Numerical]

Target: geometry_fourier/README.md Sec 1 ("Why this is not Delsarte-linear"), H22-006 card; also
w1_passband_linear_lp.py. My script: r2_attack_passband_d1.py (results printed; d=1 exact).

d=1 Delsarte LP: variables a2,a3 >= 0 with a0=1, a1=0 (edges); Fourier fhat_j = 1 + 2 a2 cos(4 pi j/7)
+ 2 a3 cos(6 pi j/7) >= 0 (j=0..6); P_pass = (1/7)(fhat_0 + 2 fhat_1 + 2 fhat_2). Results (HiGHS):
  * max M = 1+2a2+2a3 = 3.317667207394 = theta, at a2=0.80193774, a3=0.35689587;
  * at that LP-optimal inner distribution P_pass = 0.473952458199 = (theta/7) exactly;
  * min P_pass over the whole LP-feasible set = 0.47395245819915655 = threshold (ratio 1.0000000000000002).
So:
  (i) P_pass >= (theta/7)^d is a linear consequence of the Delsarte type-LP constraints (+ the objective
      theta^d); no nonlinear/integrality input is needed;
  (ii) the Round-1 sentence "the theta-optimal inner distribution has P_pass = 0, i.e. P_pass(a*)=0" is false:
      the LP-max vertex has P_pass = threshold > 0 (complementary slackness only kills the nonzero pass-band
      frequencies, not the whole band);
  (iii) the "linear relaxation gives only 1.024-1.027 x threshold" number (w1_passband_linear_lp.py) comes from
      a weaker 3-constraint LP (p>=0, sum p=1, sum hhat p=1, p0=...), not from the Delsarte LP.
This is consistent with geometry_fourier's own r2_passband_oa.json (min P_pass = threshold for all d<=8, T),
with extremal_additive A1 and spectral_architect A1 (independent Round-2 results, same conclusion).
Verdict: H22-006's novelty claim is refuted; the residual content is the identity (I) -- which is just
the Delsarte dual evaluation sum_x h(x) w(x)=h(0)=1 -- and the observed excess delta_d of actual codes over
the LP minimum (i.e. the LP integrality gap). C5 gate is consistent (min = threshold).
Follow-up: H22-F1 (below) is the only non-redundant continuation of the pass-band idea: wrap it in the
tracial SDP, where no Delsarte-LP linearisation exists.

### A2 — H22-015: mixed-LM min is nonconvex; the affineness table cannot attest affineness [Numerical + logic]

Target: spectral_architect/README.md Sec 4, H22-015 card.

1. The QP is indefinite. M_{2,1} = L_{u1} (x) (I+A) with u1=1/(2cos(pi/7)). lambda_min(I+A) = 1-2cos(pi/7)
   = -0.801938; lambda_min(M_{2,1}) = -1.6920. So p^T M p is not convex and "min over p in Delta" is a
   nonconvex global optimization; the active-set KKT equation only certifies a local stationary point.
   Check (r2_attack_psi_restarts.py): a 60-random-start projected gradient finds min p^T M p = 0.09692113342
   -> Psi = 10.3176672073941 = 7+theta (matches their anchor; theta from L is 3.317667207394096), so the
   anchor is reproduced; BUT the same PGD from the uniform start lands in a local min Psi = 7.741 (root 2.78).
   => the value should be reported as "best known local min (random restarts)" and the KKT wording is not a
   certificate that 10.3177 is the global min. (Their 300-trial active-set search is evidence, not proof.)
2. The finite-d affineness table is not diagnostic. They state finite-d Psi^{1/d} are LOWER bounds on
   Theta_mix(theta), and Theta_mix(theta) >= chord (their Sec 4). Hence EVERY finite-d root is necessarily
   below the chord; the "gap (chord - root)" column (.0105-.0605) tests nothing about affine vs non-affine.
   Deciding affineness needs the all-d limit (they say so), so the table adds no Bayesian evidence.
3. Random-restart PGD at (3,2),(3,1),(4,2) reached only roots 3.1489, 3.2393, 3.1884, below their reported
   3.2178, 3.2625, 3.2512 (my PGD under-converges); no counterexample found, their values stand as
   attainable energies -- but "min over Delta" at d=3,4 is also nonconvex, so those roots are best-found local
   minima, not certified. (Their 06_theta_mix.py uses Frank-Wolfe on the same nonconvex objective.)
4. Endpoint: Theta_mix(1) is not numerically fixed in the README, so "log Theta_mix affine" has one free endpoint;
   the affine question as stated compares against the chord through (0, log theta) and (1, log Theta) using
   Theta_lo, not an independently computed Theta_mix(1).

### A3 — H22-CH-2: "the untried live calculation" still has no number [status attack]

coding_hierarchy's own Round-2 files (estd_dims.json, 08_estd_transfer.py, written 16:38) give only the
multiplicity data (m_omega=2 on (V1,V2),(V1,V3),(V2,V3), else 1; confirmed from estd_dims.json); no E=std
frame-profile bound exists in the seat dir as of 16:45. So the Round-1 "untried live calculation" is still
untried. Also the hidden assumption stands: even a value < 11.006916 at n=2 would be a fixed-n bound
(they agree) -- there is no n-uniform lifting for Thm 6.4; and the frame-profile certificate still only
uses the same two-point scalar data t(x,y) (a special instance of the 2-point PSD kernel F=(t-s)tr(PxPy)),
so the cycle16 "2-pt matrix SDP collapses to theta^n" seal is not obviously escaped. This is a warning
against counting H22-CH-2 as a route; do the n=2 calculation only as a negative screen.

## 2. Fusion

### H22-F1 — Tracial moments x pass-band identity (H22-repTQ-1 x H22-006)   State: tested, survived [Numerical]
Claim: for any tracial projection system P_v in (M,tau) on C7^d, set rho2(d)=tau(P0 Pd),
rhohat2(xi)=sum_d rho2(d) omega^{-xi.d}. Then
   (i)  [Proved, identity extends]   sum_xi hhat(xi) rhohat2(xi) = 7^d rho1     (same hhat as H22-006);
   (ii) [Conjecture]  rhohat2(xi) >= 0 for all xi in P_d.
If (ii) holds then P_pass^tr := sum_{P_d} rhohat2(xi)/(7^d rho1) >= 1/hhat(0) = (theta/7)^d, i.e. the
pass-band inequality is valid for tracial moments too.
Proof of (i): sum_xi hhat(xi) rhohat2(xi) = 7^d sum_x h(x) rho2(x) = 7^d (h(0) rho1 + sum_{x~0} 0)
= 7^d rho1, because h=0 off-edges and h(0)=1.
First test (run; r2_tracial_passband.py, r2_tracial_rho2_n1/n2.npy): at the exact n=2 Tracial_NC optimum
(10.301369623278243, Clarabel optimal):
   min_{xi in P_d} Re rhohat2 = +3.4956e-3 > 0;  P_pass^tr = 0.2673692; threshold = 0.2246309;
   ratio 1.19026.  n=1: min +0.043997, P_pass^tr=0.5191507, ratio 1.09536.
   identity residual |sum hhat rhohat2 - 7^d rho1| = 1.3e-11 (n=2), 1.8e-11 (n=1).
Classical comparison (geometry_fourier R1 table): d=1 optimum P_pass=0.519151 (same as tracial), d=2
optimum P_pass=0.293624 (ratio 1.307). So the tracial optimum satisfies the pass-band inequality and has
SMALLER excess over the threshold than the classical optimum (1.190 vs 1.307).
Status: first test survives; the inequality is slack at the n=2 optimum, so adding P_pass^tr >= threshold
does not cut Tracial_NC at n=2 and probably not at n=4 either (to be checked). The nonnegativity (ii) is
empirical (verified at the two optima only, not for arbitrary feasible moment vectors).
Assumption broken: "the pass-band inequality is a classical 0/1 phenomenon with no noncommutative analogue".
Nearest prior: H22-006 (identity, classical); Stage-29 Tracial_NC; no prior fusion.
Path to Theta(C7): if (ii) were proved for all tracial moments and some n=4/n=5 Tracial_NC optimum had
P_pass^tr < threshold, contradiction -> a new cut; otherwise it is a diagnostic only (as now, slack).
Calibration: W32.3 n/a; G1 not run (C5 tracial pass-band uncomputed); G27 n/a; G0 n/a.
Files: r2_tracial_passband.py. Verdict: [Numerical] small positive (identity proved; empirical inequality
holds at optima), not promoted.

## 3. Own card after Round 2 — H22-repTQ-1 (tracial n=4): feasibility settled, value still open

### 3.1 Accept the Round-2 attack (extremal_additive A3)
Accepted: Aitken 3.3126 is a heuristic, not a bound; "root_4 < 3.3126" was a success heuristic in the card,
not a claim. Revised success criterion: a certified upper bound on L_NC = lim Tracial_NC(C7^n)^{1/n}
(e.g. root_4 sufficiently far below theta plus an n-uniform/limit argument); the true status is
L_NC in [3.278639, 3.317667] (from a_3 and vartheta). n=3=35.24365683 was taken from Stage 29 and has NOT
been re-verified by me (accepted).

### 3.2 n=4 feasibility: after B4 reduction the SDP is SMALL (this is the new Round-2 result)
Exact orbit counts (r2_orbit_count2.py; canonicalisation under S3 x B4; "valid triples" = 0,x,y pairwise
non-adjacent = nonzero moment entries):
   n=2: 43 orbits; n=3: **423** orbits (matches the Stage-29 "423 triple orbits" exactly), n=4: **3,161**.
   (all-pair orbits incl. forced zeros: 66, 547, 3,635.)
Variables of the symmetry-reduced n=4 SDP: 1 (rho1) + 30 (rho2 orbits on A minus {0}) + 3,161 (triple orbits)
= **3,192 scalar variables**.
PSD constraints: B4 has 20 irreps; 19 occur in each permutation representation. Multiplicities m_lambda
(block sizes) for the anchored matrix on A (2321): 6,14,19,56,15,57,38,42,4,18,15,3,32,30,31,35,1,12,58;
for the bordered complement on {0} u V (2402): 6,15,20,60,15,60,40,45,4,18,15,3,32,30,36,36,1,12,60.
  * If the d_lambda identical copies of each block are retained: 103,297 svec entries (Round-1 number).
  * They are equal by Schur: x = (+)_lambda (B_lambda (x) I_{d_lambda}); one block B_lambda per irrep is enough:
    19 + 19 = 38 distinct PSD blocks, svec = 9,545 (anchored) + 10,527 (bordered) = **20,072**;
    max block size 60; raw (no symmetry) 5,580,684 -> 278x reduction.
Conclusion: **yes -- the svec 103,297 SDP is feasible; in the deduplicated form it is ~20k svec / 3.2k vars,
a small CLARABEL-size SDP.** The remaining work is purely basis construction: build the 20 B4 isotypic
bases (character table already in char_decomp.py; verify n=3 first: blocked n=3 svec = 7,019, 20+20 blocks,
max 27/30 matching Stage 29) and assemble the block matrices. No compute barrier is left.

### 3.3 Extrapolation / consistency of the tracial sequence (no contradiction)
a_n := Tracial_NC(C7^n)^{1/n} = 3.0000000, 3.2095747, 3.2786391 (n=1,2,3; n=2 corrected Round 1).
Deficits to theta: 0.317667, 0.108093, 0.039028; ratios 0.3403, 0.3611.
Deficits to Aitken L=3.312585957: 0.312586, 0.103011, 0.033947; ratios 0.32955, 0.32955 (exact geometric).
Predictions for n=4 (two extrapolations):
   * geometric-deficit to the Aitken limit: a4 = 3.30140  -> Tracial_NC(C7^4) = 118.793;
   * geometric-deficit to theta:               a4 = 3.30358  -> Tracial_NC(C7^4) = 119.107.
So the expected n=4 value is **118.8-119.1** (root 3.301-3.304). Trivial bracket: 108 (= alpha(C7^4),
quoted Stage 29) <= Tracial_NC(C7^4) <= 121.1522 (= theta^4); root_4 in [3.22371, 3.317667].
Consistency checks: Tracial_NC >= alpha for n<=3 (3=3, 10.30>10, 35.24>33); supermultiplicativity:
35.2437 >= 3*10.3014=30.904; also 35.2437 >= 10.3014^{1.5}=33.063 (numerically); no contradiction.
Reading: the n<=3 data are consistent with a limit at the Aitken value 3.312586 < theta (0.15% below) as
well as with theta; they do not decide. A computed Tracial_NC(C7^4) near 118.8-119.1 would confirm the
geometric-deficit regime; 108-115 would be a (positive) surprise; >=120.5 would argue for theta.

### 3.4 What is highest-value now
1. Assemble the 20,072-svec B4-block SDP (n=4) and solve; validate at n=3 first (predicted 35.243657).
   This is the single cheapest remaining datum that can lower the corridor (if L_NC<theta).
2. Do NOT spend more time on H22-006 (now Delsarte-redundant; only H22-F1's tracial extension survives).
3. H22-CH-2: run the E=std frame-profile at n=2 only as a negative screen, not as a route.

## 4. One-line ranking of the 3 most promising cards in the Round-1 board

**1. H22-repTQ-1 (tracial n=4; now 3,192 vars / 20,072 svec after B4) · 2. H22-001 (weighted-pentagon
fixed-type gap; only recognised open core, blocked to n>=23) · 3. H22-CH-2 (E=std frame-profile at n=2,
untried matrix-valued import; must pass an n-uniform test); honourable mention H22-015 (mixed LM affineness,
but a nonconvex global-min question).**

## 5. Files / jobs (new this round, seat dir)

- r2_attack_passband_d1.py     A1: d=1 Delsarte LP min P_pass = threshold; LP-max P_pass = threshold.
- r2_attack_psi_check.py, r2_attack_psi_restarts.py   A2: Psi anchor / theta / local-min PGD.
- r2_attack_thetamix_restarts.py (+ .log)   A2: random-restart PGD at (3,2),(3,1),(4,2), finished.
- r2_tracial_passband.py, r2_tracial_rho2_n1.npy, r2_tracial_rho2_n2.npy   H22-F1.
- r2_orbit_count.py, r2_orbit_count2.py   n=2,3,4 orbit counts (423 at n=3 matches Stage 29).
- No running jobs (the last one, r2_attack_thetamix_restarts.py, exited; log recorded above).
- No writes outside this seat dir; no commits; CPU only, <=8 threads.
