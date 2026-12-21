# c7-v-w5 Phase-7 submission — weak-TRMI claim audit + Pod E/S

**No complete proof; no weak-TRMI(beta>0) proved.** NO complete proof; corridor unchanged. Weak-TRMI implication is TRUE conditionally: any fixed beta>0 with nΔ_n>=beta I_q for all n>=1 and every global minimizer at all s∈[u1,3/5] implies Theta(C7)≤theta exp(−∫x_beta(s)ds/s)<theta; hypothesis unproved for every beta>0. Independent constants: beta1/16 conditional upper3.31414702 (w1 rigorous [3.31414604,3.31414805]), 1/32 3.31613606 (w1[3.31613567,3.31613648]), .05 3.31498102 (w1[3.31498030,3.31498179]), .005 3.31748375, .09 3.31215987; beta0=(2/3 ln7−lnθ)/lnθ=.081726557; lead .08196 typo; bound→theta as beta→0, any positive works, no smallest. Known caps: u1 hyperplane ratio .0934110919 => any uniform beta≤.0934110919; all-KKT β≤.116944948 at.6, uniform KKT≤.0934110919. Linear K family: rate k≤n/3 via Alon–Füredi; direct sums attain1/3 ratio .093411; general linear K ratio≥.081726557>1/16; cannot drive→0 or refute positive beta; w2 greedy n7 invalid4 bad. Nonlinear u1 face samples min ratio .093411; no ratio<; unproved. Entropy-floor H≥(2/3)nln7 unproved but holds all known window candidates equality hyperplane, fails outside s=.7; would imply TRMI(beta0=.0817266) and Theta≈3.31278. Pod S w2 proves beta1/16 on uniform-code u1 class; full open. No new exact interior s>u1 global counterexample; w4 numeric ties .5552-.57 uncertified. No beta>0 proof; no strict Θ bound.


## P7-WEAK-TRMI-IMPLICATION — VALID CONDITIONAL THEOREM (derivation/quantifiers verified; hypothesis unproved)

**Pod:** Weak-TRMI claim audit (lead phase7 reduction)  
**Claim:** If there exists a fixed beta>0 such that for all n>=1 and every global minimizer p of p^T W_s^{⊗n}p at every s in [u1,3/5], nΔ_n(s;p) >= beta I_q(p), then Theta(C7) <= theta exp(-∫_{u1}^{3/5} x_beta(s) ds/s) < theta, where x_beta(s) is the smaller root of G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s).

**Checks:**
- `derivation`: VALID conditional: (1) Envelope/derivative identity d/ds ln m_n(s)=nΛ_n(s)/s for a.e. s (m_n=min p^T W_s^{⊗n}p; W^{⊗n} entries s^a, derivative a s^{a-1}); m_n(1)=1/alpha(C7^n); integrate u1..1: (1/n)ln alpha_n = ln theta - ∫_{u1}^1 Λ_n(s) ds/s (Phase-0/1 formula). (2) s>=u1: m_n(s)>=m_n(u1)=theta^{-n} (DNN) => L_n/n<=ln theta. Product competitor m_n(s)<=m_1(s)^n => L_n/n>=L1(s). (3) Universal entropy upper Δ_n<=F_s(Λ)=h2(Λ)+Λln(2s). (4) Iq/n=L_n/n - Λ_n ln(1/s) >= L1(s)-Λ ln(1/s). (5) TRMI(beta): Δ_n>=beta Iq/n gives F_s(Λ)+beta Λ ln(1/s)>=beta L1(s). G_s(0)=-beta L1(s)<0; G_s concave; if any Λ∈[0,1] satisfies, smaller root x_beta(s)>0 exists and Λ>=x_beta(s) (above-level set interval). (6) x_beta(s)>0 on positive-measure window => integrate lower bound Λ_n(s)>=x_beta(s) over [u1,3/5]: (1/n)ln alpha_n<=ln theta-I_beta, I_beta=∫x_beta(s)ds/s>0; limsup alpha_n^{1/n}<=theta e^{-I_beta}<theta; Fekete gives Theta=lim alpha_n^{1/n} since alpha_n supermultiplicative.
- `quantifiers`: Need beta fixed independent of n,s; TRMI for ALL global minimizers (or at least every measurable selected minimizer) and ALL n>=1 and all s in a set of positive measure in [u1,3/5] (closed including u1 is what Pod E assumes). If only some minimizers, selection/envelope subgradient not guaranteed; if only KKT/local stationary, not valid (Phase6 KKT/SOSC refutation); if only s=u1 or endpoint, integral zero => no strict bound; if beta may depend on n or s->0, integral may vanish no uniform strict bound. Any positive constant beta>0 gives strict improvement, no matter how small; thickness of guarantee shrinks with beta. Limiting s=u1 boundary measure zero is okay if inequality holds a.e. interior and x_beta positive on interior.
- `scope`: Conditional theorem only. No proof of any positive beta uniform TRMI exists; Phase6 shows beta=1/8 false at u1 and all-KKT/SOSC false; Pod E/S phase7 attempt partial subcases only.

**Exact checks/outcomes:**
- Envelope/integration identity and F_s/L1/Iq formulas checked algebraically; constants independently reproduced
- Conditional implication true: any uniform beta>0 would prove Theta(C7)<theta; vacuous without proof of beta
- No finite-level shortcut; no beta>0 proved; no strict Theta bound now

**Verdict:** VALID CONDITIONAL THEOREM (derivation/quantifiers verified; hypothesis unproved)
**Proof gaps:** Hypothesis TRMI(beta) for some beta>0 on all-n/global minimizers window unproved; current known beta cap<=.0934110919
**Prior art:** Phase0/1 entropy programme carried
**Receipts:** outputs/weak_trmi_conditional_bounds.txt; outputs/prior_art_phase7.txt

## P7-BETA-CONSTANTS — VALID NUMERICAL/INTERVAL CONDITIONAL COMPUTATION; no unconditional bound

**Pod:** c7-v-w5 independent computation + Pod E w1/w5 rigorous conditional bounds  
**Claim:** Independently compute conditional Theta bounds for beta candidates and verify constants/roots; compare lead/w1 numbers.

**Checks:**
- `my_computation`: Using u1, sA, theta exact float; m1(s)=(1+s-s^2)/(5-s^2-s) on window (s<.6<sA), L1=-ln m1; F_s(x)=h2(x)+x ln(2s); G_s(x)=F_s(x)+beta x ln(1/s); root x_beta smaller; Simpson quadrature n=4000 in t=ln s: beta1/16 I=.001061606833 x(u1)=.013844438 x(.6)=.013367346 bound=3.3141470181; beta1/32 I=.000461618991 x=.006012018/.005820187 bound=3.3161360626; beta.05 I=.000809989247 x=.010558220/.010203745 bound=3.3149810207; beta.005 I=.000055299531 x=.000718537/.000698845 bound=3.3174837470; beta.09 I=.001661383199 x=.021684141/.020902265 bound=3.3121598670; beta.08 bound3.3129051514; beta.01 bound3.3172622205; all <theta, >0 integral.
- `w1 rigorous intervals`: w1 rigorous_conditional_integration.json: beta1/16 I in [.001061294,.001061901], Theta in [3.314146042,3.314148054] (my3.31414702 inside); 1/32 I[.000461493,.000461737], Theta[3.316135670,3.316136482] (mine3.31613606 inside); .05 Theta[3.314980295,3.314981792] (mine3.31498102 inside); .09 intervals etc; beta.005 w5 bound~3.3174937. w1/w5 use r0=277479/500000 slightly >u1 for rational lower integration; still positive and <theta; missing tiny [u1,r0] only weakens.
- `constants`: delta0=(2/3)ln7-ln theta=.098011545123484; beta0=delta0/ln theta=.081726557091927 (w1/w5 confirm; lead brief/earlier update quoted ~.08196 = TYPO; correct .081726557>1/16). Beta candidates 1/16,1/32,.05,.005,.09,.0817 all allowed by known u1 cap .0934110919 (except none exceed); they would each prove Theta<theta if TRMI(beta) proved. Bound tends theta as beta->0; no smallest positive beta; any beta>0 strictly improves conditionally.
- `known caps`: TRMI(1/8) false at u1 ratio .0934110919; any uniform beta closed window must <=.0934110919. At s=.6 boundary KKT/SOSC p_H ratio .116944948 (not global); all-KKT uniform cap<=.0934110919 via limit; global-minimizer beta open.

**Exact checks/outcomes:**
- my bounds match w1 rigorous intervals well inside; e.g. 1/16 3.31414702 in [3.31414604,3.31414805]; 1/32 3.31613606 in [3.31613567,3.31613648]; .05 3.31498102 in [3.31498030,3.31498179]
- conditionally all candidate beta give strict Theta<theta; no proof of any beta
- lead .08196 slip corrected to .081726557; known u1 cap beta<=.0934110919

**Verdict:** VALID NUMERICAL/INTERVAL CONDITIONAL COMPUTATION; no unconditional bound
**Proof gaps:** TRMI(beta) unproved for every beta>0; candidate bounds conditional
**Prior art:** entropy programme prior
**Receipts:** outputs/weak_trmi_conditional_bounds.txt

## P7-LINEAR-K-FAMILY — VALID PROOF/REDUCTION: linear K family cannot refute weak TRMI(beta) for beta<=1/16 nor drive ratio->0; max rate1/3; no all-face theorem

**Pod:** Lead addendum + Pod S w1/w5 + my independent verification  
**Claim:** Linear K<=F7^n with every nonzero codeword hitting {3,4}: p uniform on H=K^⊥ is global minimizer at u1; nΔ=(n−k)ln7−nlnθ, Iq/n=Λln u1+lnθ. Higher-rate K? Can ratio→0 refute any positive uniform beta?

**Checks:**
- `construction`: At u1 W1 eigenvalues zero at modes3,4; R_n=W1^{⊗n}−theta^{-n}J^{⊗n} PSD kernel = frequencies 0 or with some coordinate in{3,4}. If p uniform on K^⊥, Fourier support⊂K; every nonzero k∈K hits{3,4} => p∈ker R_n∩Δ => Wp=theta^{-n}1, global minimizer, m=theta^{-n}. H(p)=ln|K^⊥|=(n−k)ln7; ln m=−nlnθ => nΔ=(n−k)ln7−nlnθ. q formula gives Iq=n(Λln u1+lnθ), Λ=E_q[a]/n (derived and n3 exact matches Λ=.2547493, Iq=3.1477486). Valid for all such K.
- `rate_bound`: k<=n/3 PROVED: code generator columns g_j∈F7^k; hit property ∀m≠0 some m·g_j∈{3,4}; P(m)=∏_{j=1}^n((m·g_j)^2−9) degree2n over F7; P(0)=(−9)^n≠0; if m·g_j∈{3,4}, square=9 => factor0; so P vanishes on F7^k minus {0}; Alon–Füredi (grid F7^k nonzero at one point) degree>=k(q−1)=6k =>2n>=6k =>k/n<=1/3. Equivalent w3 reduced polynomial δ0 proof/Jamison-Brouwer-Schrijver; valid. Direct sums of K0=span(1,2,3) in blocks n=3 attain k/n=1/3 for every k (n=3m); w1/w2 verify k=1..5, n=9 k3 all nonzero messages covered; w3 n3 hyperplane check and n6 direct sum equality.
- `higher_rate`: Impossible: k/n>1/3 violates theorem. w2 Kcover_rate_search greedy k=3,n=7 rate.4286 candidate is NOT valid: I checked its 7 columns [(6,6,6),(5,5,5),(4,4,4),(6,6,5),(6,6,4),(6,6,3),(6,5,6)]; 4 nonzero messages (1,6,0),(2,5,0),(5,2,0),(6,1,0) have all coordinates in A (only value1,2,5,6, missing3,4) ⇒ bad count4/342. My exhaustive checks: no k=2,n=4; no k=3,n=5; no k=4,n=6 (and w2 n4 false); consistent k<=n/3. Maximum rate1/3.
- `ratio`: For uniform-code minimizers: numerator nΔ>=n[(2/3)ln7−lnθ]=nδ0>0. If Iq<=0 inequality trivial for any beta>0; if Iq>0, Iq/n<=lnθ ⇒ R=nΔ/Iq>=δ0/lnθ=.081726557091927>1/16. Direct sums n=3m: per block ratio .093411091947 (same as n3 hyperplane); Λ=.2547493. Therefore linear K^⊥ family has R bounded below .081726557, cannot drive R->0 and cannot refute any positive uniform beta; it only caps beta<=max actual ratio .0934110919 (attained direct sums/hyperplane, and any beta>.093411 already refuted). Higher-rate K would have nΔ<0 if k/n>.3837, but rate<=1/3 prevents this.
- `nonlinear`: Nonlinear/subgroup u1-face points not covered by Alon–Füredi; samples (w2 02_face_nonlinear n1/n2/n3, products, mixtures; w4 structured subgroups) min ratio .093411 at hyperplane, no lower ratio found; not exhaustive; ratio->0 from nonlinear points remains open but no evidence.

**Exact checks/outcomes:**
- Alon–Füredi proof valid; k<=n/3 exact; rate1/3 attained by direct sums; w2 greedy n7 invalid (4 bad msgs)
- formulas nΔ/Iq verified; linear family R>=.081726557>.0625, cannot refute positive beta or drive ratio0; caps beta<=.0934110919
- nonlinear u1 points/search open; no ratio<.093411 found

**Verdict:** VALID PROOF/REDUCTION: linear K family cannot refute weak TRMI(beta) for beta<=1/16 nor drive ratio->0; max rate1/3; no all-face theorem
**Proof gaps:** nonuniform u1-face ratio lower bound/ratio->0 open; Alon–Füredi only linear K
**Prior art:** Alon–Füredi classical; hit-code support prior phase7 lead/w1
**Receipts:** outputs/weak_trmi_conditional_bounds.txt

## P7-ENTROPY-FLOOR-CONJ — CONDITIONAL/OPEN CONJECTURE; proved only on uniform-code u1 subclass; no weak TRMI proof

**Pod:** Pod E w1/w3/w5 + Pod S w2/w3 attempt  
**Claim:** Sufficient entropy-floor conjecture H(p)>=(2/3)n ln7 for all global minimizers s∈[u1,3/5] ⇒ Δ>=delta0=.0980115451 and TRMI(beta0=.081726557) since Iq/n<=ln theta; equality at u1 hyperplane; would give Theta<theta conditionally.

**Checks:**
- `proof_status`: OPEN. Holds with equality at u1 n=3 hyperplane (H=ln49=(2/3)*3ln7); holds all known/list window candidates: p1 H/n1.5276, p2 1.4233, p1xp2 1.4581, n3 face nonlin samples min H/n1.297273 equality hyperplane, products min H=5.419>5.189, mixtures minH4.003>3.892, S62 H3.96863, p* H4.0484, S65~3.9986, n2 S20 2.7355>2.5945, n1 BranchA 1.5117>1.2973, n4 product 5.4709>5.1891. Fails outside window s=.7 crystal H/n1.2409<1.2973, s=.8 lower; shows window/global necessity. No proof for nonuniform u1 face or s>u1.
- `sufficient`: If H≥(2/3)nln7 then Δ=(H−L)/n≥(2/3)ln7−lnθ=δ0; Iq/n≤lnθ; so nΔ≥(δ0/lnθ) Iq=beta0 Iq, beta0=.081726557>1/16. Then conditional integration gives Theta bound ~3.31278 for beta0.
- `proved_subclass`: Pod S w2 proves H≥(2/3)nln7 for uniform u1 K^⊥ code minimizers via k<=n/3: H=(n−k)ln7≥(2/3)nln7; hence TRMI(1/16) on that subclass. Not full class. Pod S w1/w3/w5 agree; w5 audit PASS.
- `other_reduction`: Pod S w2: m>=theta^{-n} =>L<=nlnθ; KKT pmax<=m; m>=Σp² =>H>=L; Iq<=L; R≥H/L−1; H≥(1+beta)L suffices. For beta=1/16 need H≥17/16 L; entropy floor (2/3 ln7)/(lnθ)=1.0817>1.0625 stronger. All known candidates satisfy; proof missing.

**Exact checks/outcomes:**
- entropy floor holds all known window candidates, equality hyperplane; fails s=.7 outside; unproved
- if proved gives beta0=.081726557 and conditional Theta≈3.31278<theta
- uniform-code u1 subclass proved via Alon–Füredi; nonuniform/s>u1 open

**Verdict:** CONDITIONAL/OPEN CONJECTURE; proved only on uniform-code u1 subclass; no weak TRMI proof
**Proof gaps:** H≥(2/3)nln7 unproved; nonuniform face and s>u1 global minimizers open; no beta>0 proved
**Prior art:** entropy programme phase0-6; new phase7
**Receipts:** .../c7-e-w1/outputs/entropy_floor_candidate.json; .../c7-s-w2_beta_proof/README.md

## P7-PODE-BOUNDARY-AND-CAPS — VALID REFUTATION of TRMI(1/8), RENYI(3/2), all-KKT/SOSC universal beta>.116944948; exact u1 global; no s>u1 certified-global counterexample yet

**Pod:** Pod E phase6 exact + my verification + Pod S w4 KKT analysis  
**Claim:** Known exact counterexamples to TRMI(1/8) and RENYI(3/2) at s=u1,n=3 (global hyperplane) and KKT/SOSC at s>u1; caps on beta; scope.

**Checks:**
- `u1`: Already independently verified in Phase6: p=1/49 on H={x0+2x1+3x2=0}; exact W_{u1}^{⊗3}p=theta^{-3}1 all343 in Q(u), KKT/PSD global minimizer; Δ=.0980115451, Iq=3.1477486157, ratio .093411091947<1/8; RENYI ratio .71845<1; qx=.74525>theta^{-3/8}, Δ<lnθ/8, H<9/8*3lnθ. Receipts phase6 outputs/pod_e_boundary_counterexample_verify.txt/json.
- `s>u1 KKT`: Same p_H at s=.6: m=179/6125, Wp=m on all49 H, off-support min slack13/6125, tangent min eig .610781>0 strict SOSC; TRMI ratio .116944948<1/8, RENYI .90317<1; p_H not global at .6 (m_H>global). Pod S w4 01_kkt_analysis.json exact rational KKT at s=.56,.57,.58,.59,.6; phase6 exact.
- `caps`: Any uniform beta on closed [u1,3/5] for all global minimizers must be<=.093411091947 (u1 hyperplane). All-KKT/SOSC universal beta on (u1,.6] must be<=.116944948 (.6) and <=.0934110919 via limit u1+; global-minimizer TRMI(1/8) still OPEN on strict interior beyond p_H's global range.
- `w4_global_search`: Pod E w4 phase7 04_global_search.log numerical global search at s=.5552,.556,.56,.565,.57 reports global m equal to p_H m (tie=True) within ~1e-17, H/n1.297273, ratios .09353,.093924,.095906,.098416,.100961; this is numeric only, no JSON/certificate, could be local-search tie; if true p_H remains global a bit beyond u1, shrinking open proof interval; not certified. Phase6 exact only u1 global and .6 not global.

**Exact checks/outcomes:**
- u1 boundary global counterexample exact verified; cap beta<=.0934110919; KKT/SOSC beta cap<=.116944948 at .6; all-KKT uniform cap<=.0934110919 via limit
- w4 numerical tie at .5552-.57 suggest p_H global near u1; not certified; open global interval unknown
- no strict Θ upper from counterexample; TRMI/RENI open on remaining interior; beta>0 proof absent

**Verdict:** VALID REFUTATION of TRMI(1/8), RENYI(3/2), all-KKT/SOSC universal beta>.116944948; exact u1 global; no s>u1 certified-global counterexample yet
**Proof gaps:** global-minimizer interior counterexample for s>u1 not certified; weak beta proof open; conditional integration still valid if beta<=cap proved
**Prior art:** entropy phase0-6
**Receipts:** outputs/weak_trmi_conditional_bounds.txt; .../c7-s-w4_kkt_beta/outputs/01_kkt_analysis.json

## P7-PODS-AUDIT — VALID PARTIAL PROOFS/REDUCTIONS (Alon–Füredi, uniform-code subclass); OPEN for full weak TRMI; no new exact counterexample

**Pod:** Pod S w1/w2/w3/w4/w5 + Pod E w2/w3/w4/w5 phase7  
**Claim:** Audit Pod S/E phase7 proofs/claims: Alon–Füredi rate bound; uniform-code u1 TRMI(1/16); nonlinear face sampling; Pod S w5 audit PASS; w4 conditional integration; no full beta proof/counterexample.

**Checks:**
- `PodS_w1`: Alon–Füredi proof P(m)=∏((m·g_j)^2−9) degree2n, P(0)=(−9)^n≠0, vanishes F7^k minus {0}; =>2n>=6k rate<=1/3; direct sums k=1..5 n=3k verified all covered; ratio floor .081726557 (corrects lead .08196 typo); valid.
- `PodS_w2`: Reduction R≥H/L−1 etc verified; proves beta=1/16 on u1 uniform-code minimizer class via rate<=1/3; states exact missing entropy gap H≥(1+c)L for all global minimizers; nonuniform/s>u1 open. Valid partial.
- `PodS_w3`: Uniform u1 global minimizers rate<=1/3; R≥.081726557; nonuniform face random samples n2 60,n3 40 minR .58/.70; hyperplane .093411; s>u1 open; valid partial/numeric.
- `PodS_w4`: 01_kkt_analysis exact rational KKT pH at s=.56-.60, ratios .095906-.116945; valid KKT not global. 02_entropy_stationarity/scripts new not audited fully.
- `PodS_w5`: audit PASS: u1 exact hyperplane, Wp/Λ/ratio; hit-code bound; ratios; minor JSON boolean 'one_plus_2u1_equals_7_over_theta':false is numeric rounding artifact (identity (1+2u1)theta=7 true); no math impact.
- `PodE`: w2 linear_subgroups n3 8 lines all ratio .093411; nonlinear face n1/n2/n3/products/mixtures min ratio .093411 no lower; finite sampling only. w3 polynomial lemma valid; entropy checks window candidates all H≥(2/3)nln7, outside s=.7 fails. w1 rigorous intervals/known table; w4 conditional_integration.log initial assertion G(1) failure then later log lists bounds1/8,1/16,1/32; w4 global_search numeric ties; w4 conditional log now outputs intervals [3.31414533,3.31415563] for1/16 etc consistent w1 (slightly weaker). w5 report final says no weak-TRMI proof/counterexample found at run time, PASS; no new ratio below .093411.

**Exact checks/outcomes:**
- Pod S Alon–Füredi rate proof valid; uniform-code u1 class TRMI(1/16) proved; reduction valid; nonlinear samples min ratio .093411 no counterexample
- no full proof: nonuniform u1 face and s>u1 global minimizers open; no exact new counterexample ratio<.093411
- minor w5 boolean artifact; w4 numeric tie uncertified

**Verdict:** VALID PARTIAL PROOFS/REDUCTIONS (Alon–Füredi, uniform-code subclass); OPEN for full weak TRMI; no new exact counterexample
**Proof gaps:** full H entropy gap/TRMI(beta>0) unproved; nonlinear u1 face not exhausted; global interior unknown
**Prior art:** entropy programme prior; Alon–Füredi classical
**Receipts:** .../c7-s-w1_code_search/README.md; .../c7-s-w2_beta_proof/README.md; .../c7-s-w5_phase7_audit/outputs/phase7_audit.log

## P7-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior-art + hygiene  
**Claim:** Prior art/novelty and errata.

**Checks:**
- `prior`: Weak TRMI/entropy integration route is campaign-internal Phase0-5 Pod E; TRMI inequality not external published? (no prior external hit confirmed in archive); Alon–Füredi/Jamison–Brouwer–Schrijver classical extremal polynomial theorem; linear K hitting-code construction new finite; no prior K rate1/3 result for this exact problem found. Q~/Q_H etc carried prior.
- `hygiene`: lead earlier .08196 ratio typo corrected to .081726557 (w1/w5 flag); Pod S w5 JSON boolean one_plus_2u1=7/theta false artifact; Pod E w4 conditional integration log initially assertion G(1) failed at 15:44 then fixed outputs at15:46; w4 global_search log no JSON certificate (numeric only); w4 Kcover greedy n7 invalid 4 bad vectors not labeled as such in w2 output; root Pod E/S docs not present at final poll (only brief); no Pod T phase7 dir at poll; no pycache from me.

**Exact checks/outcomes:**
- prior art: Alon–Füredi classical; weak-TRMI route internal; linear K family new
- hygiene issues listed; no overclaim accepted except conditional clearly labeled
- root phase7 results absent at poll

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** classical extremal/entropy
**Receipts:** outputs/prior_art_phase7.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete proof; corridor unchanged. Weak-TRMI implication is TRUE conditionally: any fixed beta>0 with n\u0394_n>=beta I_q for all n>=1 and every global minimizer at all s\u2208[u1,3/5] implies Theta(C7)\u2264theta exp(\u2212\u222bx_beta(s)ds/s)<theta; hypothesis unproved for every beta>0. Independent constants: beta1/16 conditional upper3.31414702 (w1 rigorous [3.31414604,3.31414805]), 1/32 3.31613606 (w1[3.31613567,3.31613648]), .05 3.31498102 (w1[3.31498030,3.31498179]), .005 3.31748375, .09 3.31215987; beta0=(2/3 ln7\u2212ln\u03b8)/ln\u03b8=.081726557; lead .08196 typo; bound\u2192theta as beta\u21920, any positive works, no smallest. Known caps: u1 hyperplane ratio .0934110919 => any uniform beta\u2264.0934110919; all-KKT \u03b2\u2264.116944948 at.6, uniform KKT\u2264.0934110919. Linear K family: rate k\u2264n/3 via Alon\u2013F\u00fcredi; direct sums attain1/3 ratio .093411; general linear K ratio\u2265.081726557>1/16; cannot drive\u21920 or refute positive beta; w2 greedy n7 invalid4 bad. Nonlinear u1 face samples min ratio .093411; no ratio<; unproved. Entropy-floor H\u2265(2/3)nln7 unproved but holds all known window candidates equality hyperplane, fails outside s=.7; would imply TRMI(beta0=.0817266) and Theta\u22483.31278. Pod S w2 proves beta1/16 on uniform-code u1 class; full open. No new exact interior s>u1 global counterexample; w4 numeric ties .5552-.57 uncertified. No beta>0 proof; no strict \u0398 bound.",
 "key_findings": [
  "Weak-TRMI implication valid conditional; quantifiers all n/all global minimizers/all s closed window; fixed beta>0; selection issue noted",
  "beta candidates conditionally prove Theta<theta; my values inside w1 rigorous intervals",
  "beta0=.081726557, lead .08196 typo; u1 cap\u2264.0934110919; KKT cap\u2264.116944948 at .6, uniform KKT\u2264.0934110919",
  "linear K: rate\u2264n/3 proof valid; direct sums attain; ratio floor .081726557>.0625; no ratio\u21920; greedy n7 invalid",
  "nonlinear u1 face samples min .093411; no ratio below; finite not proof",
  "entropy-floor H\u2265(2/3)nln7 open, equality hyperplane, holds known candidates, fails outside window; would give beta0 and Theta<theta; proved only uniform-code u1 subclass via Pod S",
  "u1 global counterexample exact (Phase6 verified); s=.6 KKT/SOSC ratio .116944948 not global; interior global counterexample open",
  "no full weak TRMI proof; no complete proof; Pod T phase7 absent at poll; root phase7 docs absent"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/weak_trmi_conditional_bounds.txt",
  "outputs/prior_art_phase7.txt"
 ]
}
```
