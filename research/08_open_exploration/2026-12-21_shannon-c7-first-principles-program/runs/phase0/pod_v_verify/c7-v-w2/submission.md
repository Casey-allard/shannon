# c7-v-w2 submission — independent adversarial audit of Pod S

**Worker:** `c7-v-w2` (Pod V, lead `c7-pod-v`; timeline `tree-6be26c8968d658d3`, shared `task-51`).
**Target (read-only):** `runs/phase0/pod_s_spectral/` — spectral-point / weighted-C5 / graph-limit / entropy-type upper bounds.
**Machine-readable ledger:** `submission.json` (25 audited entries; `audited_candidates` is compatible with Pod V's `build_ledger.py`).

**Snapshot:** 51 Pod S files at 2026-12-21T17:50:04Z (`outputs/pod_s_snapshot_1251.json`); later files read in place and listed in README §6. Pod S had **no** top-level `OBJECT.md` / `BLOCKER.md` / `POD_REPORT.md` at the time of writing; it had `LEDGER.md`, `CALIBRATION.md`, `ROSTER.json`, `lead/` probes, and workers `w1`–`w5`.

---

## 0. Bottom line

- **No Pod S candidate is a proved all-`n` monotone/multiplicative functional with a rigorous evaluation below `theta(C7)=3.3176672073940954`.** Zero solution claims; corridor unchanged (`3.2588407547461085 <= Theta(C7) <= theta(C7)`).
- **Valid fragments:** `w5` exact calibration certificates (theta(C5)=sqrt5, G27 7 vs 9, theta(C7) cubic bracket, alpha ladder, W32.3), `w3` Marton-lambda anchors, `w2` exact window arithmetic, `w4` collapse/norm/dichotomy theorems and the exact rank-10 integer sign-rank certificate for C7^2.
- **Conditional/open:** `w2` generic Fekete closure `F_2(G)=lim rho_2(G^n)^{1/n}` (Lasserre-2; hypotheses H2/H3 open; C5 forces C>=1.118 while finite-level n=1/n=4 need C<=1.106/1.057 -> only asymptotic sub-theta rho_2 can work); `w4` conditional (CB) `1+r_+(C7^{2k})<=11^k` => `Theta(C7)<=sqrt(11)<theta` (k=1 only; prior Track H; fragile 0.06% gap).
- **Killed/refuted:** lead `phi_t` quadratic functional (not spectral: L2 fails; L3 fails at t=0.75; t=0.6 value below certified Theta_lo; **L3 also fails at t=4/7 via G=C5[Kbar_2], phi(G)=4 but phi(G^2)>=20>16, verified independently from the Pod V lead's exact receipt**), lead leaky theta corner (over-kills C5), `w2` angle-threshold corner (C3 fails; C5 gate), power-projection corner (f(C5)<=1), Renyi corner (P3/C3 fails), `w4` nc-rank fitting (collapses to Haemers), all matrix-norm fitting (trivial n or nonmultiplicative), PSD box as spectral point (nonmultiplicative: 10>9).
- **Defects found in Pod S docs/outputs:** (1) `w1` `results.lambda` mislabels `H-lambda=lambda(C5bar,P)` as `lambda(C5,P)` for non-uniform P, and this **propagated into top-level `CALIBRATION.md`** (P2 lambda shown .789830 instead of record .759996); (2) `w1` "exact_certificates" are rounded numeric brackets, not exact certificates; (3) several `CALIBRATION.md`/`w2`/`LEDGER` slips (q/742 vs p*, `c<=7/3`, reversed cohom-order sentence, `52.6` vs `53.10`, `m_n` identification only n=1). Details in §3.

---

## 1. Method (sharing no code with Pod S)

1. **Rubric** (`README.md` §2): L0 well-definedness; L1 `F(G)>=alpha(G)`; L2 **cohomomorphism** monotonicity `hom(A->B) => F(Abar)<=F(Bbar)` (the correct covariance for upper bounds; plain hom direction fails for alpha: C5->K3, 2>1); L3 strong-product submultiplicativity; L3b disjoint-union additivity; L4 rigorous evaluation `F(C7)<theta`; L5 all-n closure (finite-level UB_n never a Theta bound); L6 spectral-point window/W32.3 + G27 hard gate `F(G27)>=6` (quality `<=7`); L6b complement-surplus consequence: any submultiplicative `F` with `F<=theta` pointwise has `F(C7)>=theta(C7)` (so a pointwise min below theta cannot beat theta on C7); L7 prior-art dedup.
2. **Independent exact calibrations** (`scripts/00_exact_calibrations.py`, stdlib `Fraction` intervals): alpha(C5)=2, C5^2=5, alpha(C7)=3, C7^2=10; theta(C7) rigorous bracket `[3.31766720739409537444, same]` from rational bisection of `8c^3-4c^2-4c+1=0`; theta(C7bar)=7/theta; own 27-lines **G27** (exact SRG(27,10,1,5), alpha=6, theta=9 exactly by positive/negative Hoffman bounds + theta*thetabar>=27, exact rational rank(I-A)=7 => Theta(G27)<=7<9); weighted C5 `q=(359,19,8,8,348)`: alpha_w=367 (maximizers {0,2},{0,3},{1,4}), diagonal alpha_w^2=134753, max(alpha_w,|q|/2)=371.
3. **Exact MILP + SDP** (`scripts/01_milp_and_theta.py`): HiGHS alpha(C7^2)=10, alpha_w^2=134753 and alpha_w^3=49475407 (both optimal), alpha(G27)=6 (alpha(C7^3) MILP not proven optimal in 20–300 s: incumbent 32/33 only; 33 is the record/Lean value); CLARABEL theta(C5,C7,C7bar,G27) and weighted theta_w=367.5885577937 in the recorded bracket; theta(C7)theta(C7bar)=7.0000000177.
4. **Executable rubric** (`scripts/02_laws_harness.py`, selftest passes): Lovasz theta passes L0–L3,L3b,L6; |V| fails L2; alpha fails L3 (`alpha(C5^2)=5>4`); finite-level guard returns `NOT A THETA BOUND` for alpha(C7)=3 quoted as Theta.
5. **Independent lambda checks** (`scripts/05_independent_lambda_checks.py`): U 0.8047189531 (=log sqrt5), P2 0.7599959542, p* 0.1417522466, q/742 0.1935231812; splitting identity residuals <=6.4e-9; Vrana G-join `lambda(p*)+p*.log q = log theta_w` residual 5.7e-10.
6. **Quadratic-functional audit** (`scripts/06`, `07`, `08`): exact global minimisation of `q_t(G)=min_{x in simplex} x^T(I+tA)x` by support enumeration for n<=14 (KKT interior candidates + tangent second-order condition + all boundaries), multi-start SLSQP for larger products; randomized L3 search over ~500 small graph pairs.
7. **Claim-by-claim verification** (`scripts/09_verify_pod_s_claims.py`, 36 checks, 0 failed) and independent integer-Gram verification of the w4 rank-10 sign-rank certificate (`outputs/10_w4_signrank_cert_check.txt`).

## 2. Verdict ledger (see `submission.json` for files/laws/checks per entry)

| id | Pod S object | verdict | decisive evidence |
| :--- | :--- | :--- | :--- |
| S0 | weighted-C5 reduction / constants | PRIOR_ART | recorded Step-19 D2 implication; alpha_w=367, 134753, 49475407, theta_w=367.5885577, lambda(p*)=0.141752247 all reproduced; missing strict gap open |
| S1 | type-refined fractional Haemers | PRIOR_ART | W-01 kill: H_f(C5)=5/2 != sqrt5; G-join log371-p*.logq=0.150990>lambda(p*) |
| S2 | fixed-type theta/Delsarte/HTS/theta*/minrank* | PRIOR_ART | theta_w-tight; finite-type limit e^lambda (Vrana Prop 3.4) |
| S3 | O_p/tracial/quantum/Renyi | PRIOR_ART | all known points >=theta (spectral_synth §2) |
| S4 | Vrana corner framework | PRIOR_ART | no concrete crossed corner |
| S5–S7 | F_t, C_loc, FRAC/QSTAB | PRIOR_ART | prior exact kills |
| **S8** | **lead phi_t quadratic functional** | **REFUTED** | exact `phi_{4/7}(C7)=201/61`, `phi_{0.6}(C7)=101/31<Theta_lo`; L2 fails K3~K1 (`phi(K3)=7/5`), P6->E3 (`phi(P6)=201/61>3`); L3 fails at t=0.75 (`phi(C5^2)=5>(15/7)^2`) and at t=4/7 via G=C5[Kbar_2]: `phi(G)=4`, `phi(G^2)>=20>16=phi(G)^2` |
| S9 | lead leaky theta corner | REFUTED | over-kills C5: f(C5)=5/(sqrt5+2.764 eps)<sqrt5 for eps>0 |
| S10A | noncommutative Haemers rank | PRIOR_ART | collapse theorem H_nc^F=H^F valid; C7 fractional 7/2>theta |
| S10B | unitary-invariant norm fitting | REFUTED | F(G)=||I_n||>=n (C5=5, C7=7) — trivial; Schatten power form = n |
| S10C | l_p->l_q norm fitting | REFUTED | exact nonmultiplicativity: 2->1 `11,11->129`; inf->1 `H2: 2, 2x2: 8`; F_root=sqrt7<alpha=3 trap |
| S10D | PSD box Phi_Box as spectral point | REFUTED | Phi_Box(C7)=3, Phi_Box(C7^2) in [10,11] (exact integer rank-10 Gram verified), 10>9 nonmultiplicative |
| S10E | conditional even-power box law (CB) | CONDITIONAL | implication valid; k=1 only; prior Track H; first test C7^4 <=121 |
| S10F | integer/half-integer dichotomy | PROVED_FRAGMENT | phi(C7)^2>=alpha(C7^2)=10 => phi(C7)>=4 (or 7/2 half-integer) |
| S11A | F_2 Lasserre-2 tensor-power closure | CONDITIONAL | generic Fekete closure proof valid; H2/H3 open; C>=1.118 vs finite-level C<=1.106/1.057 |
| S11B | angle-threshold corner C_t | REFUTED | C3 fails on K1+K1 (1+t>1); f(C5)=2.2333<sqrt5 at t=.001 |
| S11C | power-projection corner | REFUTED | C5^2 code projects to all-ones => f(C5)<=1<2 |
| S11D | Renyi corner entropy | REFUTED | P3/C3 mixing fails for alpha!=1 |
| S12A | w3 lambda anchors | VALID_FRAGMENT | matches record and my independent SDP to ~1e-8 |
| S12B | w1 weighted anchors | VALID_FRAGMENT | alpha_w ladder exact; theta_w correct; **lambda field mislabelled** |
| S12C | w1 "exact_certificates" | OVERCLAIM | rounded decimal brackets, no rational dual/PSD witness |
| S13A | w5 exact calibration | PROVED_FRAGMENT | all exact parts independently match (theta(C7) cubic bracket signs, C5 primal, G27 primal/dual, alpha ladder) |
| S13B | w2 window arithmetic | VALID_FRAGMENT | rational pi/cos/sqrt5 brackets + cubic roots match my calibrations |

## 3. Key exact findings and counterexamples

**S8 `phi_t(G)=1/q_t(G)`, `q_t(G)=min_{x in Delta} x^T(I+tA_G)x`.** L1 `phi_t>=alpha` holds for all real t (uniform x on a max independent set gives `q_t<=1/alpha`). But:
- `phi_t(K3)=3/(1+2t)`, `phi_t(K1)=1`; `K3` and `K1` are cohomomorphism-equivalent (no nonadjacent pair in K3), so any spectral point has `f(K3)=f(K1)=1`; at t=4/7 `phi=7/5 != 1`. Independently, `P6 -> E3` cohom (P6bar has 2-colouring {0,2,4},{1,3,5}) but `phi_{4/7}(P6)=201/61>3=phi(E3)` (reproduces lead's LEDGER witness).
- Exact values (support enumeration, independent of Pod S): `phi_{4/7}(C7)=201/61=3.295081967213` (support {0,1,2,3,5}, `x=(49,21,21,49,0,61,0)/201`); `phi_{4/7}(C5)=7/3`, `phi_{4/7}(C7bar)=140/61`; `phi_{0.6}(C7)=101/31=3.258064516129 < Theta_lo=3.2588407547461085` (so L3 must fail at t=0.6); `phi_{0.6}(C5)=25/11`; `phi_{0.75}(C5)=15/7`, `phi_{0.75}(C7)=22/7`; `phi_1=alpha` (Motzkin-Straus).
- **L3 at t=0.75:** `phi(C5^2)=5 > (15/7)^2=4.5918` exact -> explicit non-submultiplicativity (lead's kill reproduced).
- **L3 failure at t=4/7 (resolved, lead receipt independently verified):** earlier random screening (140 + 373 graph pairs |V|<=5, plus C5xC5, C5xC7, C7xC7, C5xK3/K4/K5, C7xK3/K5, C7^2xK2, C5^2xC5, C5^3) found no violation — a false negative of small-graph sampling. Pod V lead's exact receipt (`runs/phase0/pod_v_verify/lead/scripts/check_msquad47.py`, `lead/outputs/msquad47_counterexample.json`; prior `p1a-w1 partial_counterexample`) supplies G=C5[Kbar_2] (10 vertices): my independent exact `Fraction` check (`scripts/11_S8_L3_counterexample_check.py`, `outputs/11_S8_L3_counterexample_check.txt`) gives `q_{4/7}(G)=1/4` by exhaustive 1023-support KKT enumeration (368 interior candidates, 0 singular; witness support {0,1,4,5}, x=1/4), so `phi(G)=4`; the 20-point set `{((t,f),(2t,g)): t in Z5, f,g in {0,1}}` is exactly independent in G boxtimes G (0 edges among it), so uniform x gives `q(G boxtimes G)<=1/20`, `phi(G boxtimes G)>=20>16=phi(G)^2` (violation factor >=5/4). Thus L3 fails at t=4/7 independently of L2; the candidate is fully refuted.
- Minor precision note: `phi_t` is the n=1 member only of Track-33 `m_n(t)=min p^T(I+tA)^{tensor n}p`; `phi_t(G^n) != m_n(t)` for n>=2 since `I+tA_{G^n}=(1-t)I+t(I+A)^{tensor n}`.

**w4 rank-10 integer sign-rank certificate:** Vint 49x10 (scale 10^6); I rebuilt `G=Vint Vint^T` exactly: every non-edge entry `<= -16,348,207,668 < 0`, all diagonal entries positive, exact rank over Q = 10. Hence `r_+(C7^2)<=10`, `Phi_Box(C7^2)<=11`; with `alpha(C7^2)=10` the interval is [10,11] and nonmultiplicativity `10>9=Phi_Box(C7)^2` is exact. `Phi_Box(C5)=Phi_Box(C7)=3` via regular-polygon rank-2 Grams (nonedge inner products cos(4pi/5)<0, cos(4pi/7), cos(6pi/7)<0).

**w4 norm counterexamples:** `||A||_{2->1}^2=||B||^2=11`, `||A⊗B||^2=129` (ratio 1.03253); `||H2||_{inf->1}=2`, `||H2⊗H2||=8>4`. Verified by independent sign enumeration. The `l_inf->2` fitting `F=min||M||^2` equals n (C5=5, C7=7); `F_root=sqrt(7)=2.6458 < alpha(C7)=3` is **not** an alpha/Theta upper bound (normalization trap; only the squared F is valid, and trivial).

**w2 candidate A:** closure theorem proof checked (Fekete on `b_n=C rho(G^n)`; Lemma 3.2 strong product preserves cohom order; `F_rho>=Theta`; submultiplicativity). Hypotheses H2/H3 are open. Quantitative obstruction correct: C5 forces `C>=sqrt5/rho_2(C5)=1.118034`; n=1 needs `C<theta/3=1.105889` (incompatible); recorded C7^4 level-2+ root 3.272087 needs `C<(theta/3.272087)^4=1.0569` (incompatible). So only asymptotic sub-theta `rho_2(C7^n)^{1/n}` could work; prior record says constant-degree SOS converge to theta or >=3.2721.

**w2 candidate B:** exact C3 failure: on K1+K1 choose u1,u2 with `<u1,u2>=t` and `<ui,c>^2=(1+t)/2` (PSD Gram), giving `x1+x2=1+t>1`, while `C_t(K1)(+)C_t(K1)` is the simplex `x1+x2<=1`. Numeric C5 gate (w2 json): t=0 -> 2.2360680; t=0.001 -> 2.2333075<sqrt5; t=0.01 -> 2.2087661. So every t>0 violates normalization on C5.

### Late Pod S additions (read after the 12:50 snapshot; full entries in submission.json)

- **S10G w1 `04_lambda_dual_cert` (VALID_FRAGMENT):** Legendre dual `lambda(P)=inf_s[log theta_w(e^s)-P.s]`; U primal/dual 0.8047189562; p* primal 0.1417522467, dual at q 0.1417522472, record 0.1417522471; **P2 primal lambda = 0.7599959553**, matching record/w3/my 05 and contradicting Pod S `CALIBRATION.md`'s 0.7898300906 — w1's own correct output confirms the CALIBRATION-table defect. Purely numerical SDP anchors.
- **S10H w2 `04_monotonicity_submult_test` (VALID_FRAGMENT, empirical only):** rho_2 passes H2 on 201 cohom pairs among 18 graphs <=4 vertices (no violations, SDP tol 1e-5); H3 ratios ~1 on K2xK3, K2xP3, K2xC4, K2xC5, P3xP3, K3xP3. **Addendum:** C5xC5 is absent and forces `C >= rho_2(C5^2)/rho_2(C5)^2 >= alpha(C5^2)/4 = 5/4 = 1.25` (stronger than the 1.118 from C5 alone); with C>=1.25 the n=4 requirement C<1.0569 is still incompatible. H2/H3 remain open (not proved).
- **S12D w3 Candidate A — entangled/mixed test-state overlap bound `B_n(P,U)=-(1/n)log tau_n` (CONDITIONAL):** validity as finite-level upper bound is sound (product vectors of an independent set are orthonormal because independence in the strong product gives a distinct nonadjacent coordinate, where the u-factors are orthogonal; trace bound yields `tau_n<=1/alpha`). The upper asymptotic side `B_n <= lambda_U(P)` follows from the explicit rank-1 product test state `|c>^{tensor n}`. The claimed **collapse theorem** `lim_n B_n(P_n,U)=lambda_U(P)` needs the matching lower bound / product-state optimality; at snapshot it is only a script-docstring assertion with 6 variational-identity random checks (residual ~1e-15) and a partially written output (1.2 KB; finite-type calibrations incomplete). If true it merely recovers prior Marton lambda (no gap); if false `min_U B_n` could lie between `C(C5,P)` and `lambda(C5,P)` but would need an all-n limit proof — finite-level B_n are not Theta bounds.
- **S12E w3 Candidate B — Renyi-k purity family (CONDITIONAL):** `B_{n,k}>=B_n=B_{n,inf}` by norm monotonicity; only k=inf inherits validity directly; no numerics or all-n limit at snapshot.
- **S12F w1 `06_type_class_calibration` (VALID_FRAGMENT, laboratory):** theta(H_n(P))=alpha(H_n(P)) for all 120 exact types n<=4 (max diff 7e-11), all theta<=e^{n lambda}; consistent with prior H22-001/W-01. Finite-level only; fixed-type theta limit is e^lambda (Vrana Prop 3.4), so this is not evidence for C<lambda.
- **S12G w1 `05_calibration` — pinned `F_pin=min(F_theta,F_{H_f^F2})` (REFUTED for C7 strict branch):** w1's own W32.3 obstruction is valid and general (my rubric L6b): any submultiplicative upper bound `F` with `F(G)<=theta(G)` pointwise has `F(C7bar)<=theta(C7bar)=7/theta(C7)` and `F(C7)F(C7bar)>=alpha(C7 boxtimes C7bar)>=7`, forcing `F(C7)>=theta(C7)`. So a pointwise min below theta cannot beat theta on C7; it could only address the weighted-C5 fixed-type gap (needs `F_Hf(C5,p*)<lambda(C5,p*)` with margin `>=log(theta_w/367.54938)=1.066e-4`; prior W-01 uniform-C5 failure makes this unpromising). Also a pointwise min of two refinements is not automatically a spectral point/refinement (concavity/mixing P1-P4 and L3 not preserved). w1's finite tables (Schrijver theta'=theta on C5,C5bar,C7,C7bar,G27 within 7.2e-10; finite alpha 2,5,10 vs theta^m) are laboratory data.
- **S11E w2 `06_pullback_lp` (VALID_FRAGMENT, negative screen):** LP over 910 C5->C7bar cohomomorphism pullbacks maximises geometric mean to `1/sqrt5=0.4472135955` at uniform x; below-theta would need `1/theta=0.3014166092`; 0.4472>0.3014 so C5 pullbacks alone do not obstruct a below-theta point — genuinely new C2/C4 constraints are needed.
- **w2 `05_lasserre2_big.py`:** script only at snapshot (no output); no claim audited.
- **w3 `02_candidates_calibration.json`:** partially written at read time; pending completion.

## 4. Calibration-document defects (must fix; none changes the S0 reduction)

1. `CALIBRATION.md` §1: `lambda(C5,P2)` listed **0.7898300906** ("matches record .78983"). Record is **0.759996** (`memory/WORKING_STATE.md:25`). `0.7898300906 = H(P2)-lambda = lambda(C5bar,P2)`, caused by w1's summary-field bug. Correct `lambda(C5,P2)=0.7599959553` (w3 json, w1 `lambda_H22_edge_zero`).
2. `CALIBRATION.md` §1: `P*=q/742=(0.7009033385,...)` mislabels the theta-optimal type; `q/742=(0.4838274933,0.0256064690,0.0107816712,0.0107816712,0.4690026954)`.
3. `CALIBRATION.md` §3: `x<=f(C5)<=7/2; y<=f(C5)<=7/3` — c can be 5/2; correct `y<=min(c,7/3)`.
4. `w1 01_lambda_c5.json`: `results[*]["lambda"]` mislabelled for non-uniform P (P2 .789830, pstar .604266, qnorm .704378; correct .759996, .141752, .193523).
5. `w1 02_weighted_theta.json`: `exact_certificates` = rounded decimal brackets (e.g. lo 367.5885336578, hi 367.58930016); not rational dual certificates. Note w1's own `04_lambda_dual_cert.json` now gives the correct `lambda(C5,P2)=0.7599959553`, so Pod S is internally inconsistent; use 04 as canonical and fix CALIBRATION.md/01.
6. `w2 submission.md`: reversed cohom-order sentence (`hom(Hbar->Gbar)`; correct `hom(Gbar->Hbar)`); `5*Theta_lo^2=52.6...` should be `53.1002153`; `n/theta(G)=theta(G)` should be `n/theta(G)=theta(Gbar)` for the theta corner.
7. `LEDGER.md` S8: `phi_t` is the n=1 member only of the Track-33 `m_n(t)` family; `phi_t(G^n) != m_n(t)` for n>=2. And the t=4/7 kill is not an L3 refutation (see §3).

## 5. Files & reproduce

| file | purpose |
| :--- | :--- |
| `README.md` | rubric, calibrations, prior-art anchors, full candidate ledger, poll log |
| `submission.json` | 25 audited entries + doc_issues + calibration refs (lead-ledger compatible) |
| `scripts/00_exact_calibrations.py` | stdlib rigorous calibrations (C5, C7, G27, weighted C5, W32.3) |
| `scripts/01_milp_and_theta.py` | HiGHS MILP optima + CLARABEL theta/weighted theta |
| `scripts/02_laws_harness.py` | law harness + finite-level guard + selftest |
| `scripts/03_claim_scanner.py` | Pod S text/claim triage |
| `scripts/04_snapshot_pod_s.py` | evidence snapshot of Pod S |
| `scripts/05_independent_lambda_checks.py` | independent lambda/Vrana identity checks |
| `scripts/06_quadratic_phi_t_probe.py` | exact q_t support-enumeration + law scan |
| `scripts/07_phi_t_L3_counterexample.py`, `08_search_L3_at_4over7.py` | L3 counterexample searches |
| `scripts/09_verify_pod_s_claims.py` | 36 claim checks (0 failed) |
| `scripts/10_build_submission.py` | builds `submission.json` |
| `scripts/11_S8_L3_counterexample_check.py` | exact Fraction confirmation of `phi_t` L3 failure at t=4/7 (G=C5[Kbar_2]) |
| `scripts/12_w4_signrank_cert_check.py` | independent integer-Gram rank-10 check |
| `scripts/poll_pod_s.sh` | 20 s poller -> `outputs/pod_s_poll.log` |
| `outputs/*` | captured stdout/JSON for every script; snapshot; claim scan; sign-rank cert check |

All runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
