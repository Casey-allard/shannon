# c7-v-w1 — Phase-12 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 12. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-108. **Write scope:** only
`runs/phase12/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase11_baseline.md`, `submission_phase11_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Carried exact **α(Q_H²)=21 (α(G′)=20 finite relation)** valid; no Phase12
counterexample; finite only. **Wildcard Fourier-width route REFUTED at n=1,2,3.**

## 1. Fourier-width equivalence/constants and counterexamples

Own `scripts/audit_fourier_width_phase12.py` →
`outputs/fourier_width_phase12_audit.json`. Unnormalized DFT, q=|Fp|²/||Fp||₂²,
natural logs. Parseval `||Fp||₂²=7^n||p||₂²`;
`H₂(q)=−ln(||Fp||₄⁴/(7^{2n}||p||₂⁴))`;
`H₂(p)+H₂(q)=ln(7^{2n}||p||₂⁴/||Fp||₄⁴)`; Rényi-2 uncertainty
`H₂(p)+H₂(q)≥n ln7`; Fourier-width `H₂(q)≤(n/3)ln7` ⇔ quartic
`Σ|Fp|⁴≥7^{5n/3}||p||₂⁴`; one-way implication ⇒ collision
`||p||₂²≤7^{-2n/3}` valid. Hypothesis false:
p1 n1 H₂(q)=.78615230>target.64863672; p2 n2 1.80688767>1.29727343;
p1² n2 1.57230459>target; p1³ n3 2.35845689>ln7=1.94591015;
p1⊗p2 n3 2.59303997>ln7; p2² n4 3.61377534>2.59454687. Quartic fails all
these; H n3 equality ln7 passes; uniform Hq0 passes. Rényi-2 sums:
p1 2.252135≥ln7; p2 4.568763≥2ln7; p1³ 6.756405≥3ln7; p1⊗p2 6.820899≥3ln7.
True collision bound holds at them and is not refuted.
Membership: max forbidden |Fp| on B^n\{0} ≤8.8e-17 (p2 tiny roundoff≤2e-15),
max |Wp−θ^{-n}1| ≤2.8e-16. Extreme-ray rank: p1,p2,p1³(T125),p1⊗p2(T105)
ranks B^n\{0}=4,20,124,104=T−1 and incl0=T; extreme rays of C3 already violate;
no all-pass enumeration possible. Pod E w1/w2/w3/w4 and Pod A w3 independently
confirm failures (Pod A random n3 LP vertices all R<1; its stored R=.4246 vs
recomputed .3722 inconsistency noted, both violate). Pod E PHASE12_RESULTS:
lemma false for every n≥1; collision bound open.

## 2. m=4 quotients theta/alpha

Own `audit_m4_phase12.py` → `outputs/m4_phase12_audit.json`; Pod L/S read.
360 independent lines/8 signed-perm orbits. Pod S w2: Lovász theta tight SIX
orbits (incl deg68 [0,1,1,2] 17.307456); Schrijver theta_prime tight FIVE;
w1 theta_delsarte=theta_prime. Degrees [62,80,68,80,72,74,76,78]; target
theta(C7)^4/7=17.3074561722. Exact alpha only degree62 graph: Pod L w4 type0
(rep[0,0,1,2]=w1 orbit7 rep[1,0,0,4]) α=10; own MILP kOptimal nodes1 time0.30s
witness10 independent. Theta-tight graphs only verified independent-set
lower bounds: own checks size15(deg78),15(deg80),14(deg80),14(deg76),15(deg72);
MILPs on theta-tight reps kTimeLimit dual~19; no exact alpha. Best lifted
codes m=15 size105 rate(105)^{1/4}=3.2010858729<certified lower3.2588407547;
no Θ improvement. Conditional α(C7⁴)=108 not used. No exact alpha/Theta claim.

## 3. Gibbs dual, n2 B&B, other

* Pod A: Gibbs `D_f(p)=H(p)+KL(p‖q_f)≥H(p)` is an UPPER bound; local potentials
  cannot give lower certificate. Best local D n3 4.58–4.71>ln49; n2 3.0–3.47
  >floor; no counterexample/no proof. Wildcard direction wrong.
* n2 rational B&B Pod A/V w4: 60 nodes LB=1/16=.0625, upper .091163/.092265/
  .093257, gaps .028663/.029765/.030757, budget exhausted; no global cert.
  K1 gaps/DNN lower still uncertified; nonproduct m2<m1² exact local KKT
  only, global open.
* Carried CE uniform-positivity refuted (Phase11); exact α(Q_H²)=21 valid;
  conditional weakTRMI intervals consistent upper<θ; boundary β≤.093411091947;
  linear-K ratio≥.0817265571; nonlinear open. No new Θ bound.

## 4. Receipts

`outputs/selftest_phase12.json`, `outputs/phase12_claim_audit.json`,
`outputs/fourier_width_phase12_audit.json`, `outputs/m4_phase12_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
