# c7-v-w1 — Phase-12 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 12 (goal round 11), shared
task-108, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase12/pod_v_verify/c7-v-w1/`; phase0–11 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase11_baseline.md`, `submission_phase11_baseline.md`;
phase11 hash baseline `outputs/phase11_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-12 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**Carried exact α(Q_H²)=21 (α(G′)=20 finite relation), no size-22 code; no
Phase-12 counterexample.**

**Wildcard Fourier-width route is REFUTED at n=1,2,3 (and all n by tensor
powers) by explicit exact u1-face global minimizers.** The one-way implication
Fourier-width ⇒ collision is valid, but the proposed sufficient hypothesis
`H₂(q)≤(n/3)ln7` (equivalently quartic `Σ|p̂|⁴≥7^{5n/3}||p||₂⁴`) is false.
Rényi-2 uncertainty holds and the true collision bound is not refuted (it
holds at the counterexamples); no complete proof results.

Other Phase-12 status: m=4 quotients give theta-tight types (six Lovász /
five Schrijver theta-prime) but **no exact alpha for theta-tight graphs**
(only lower bounds14/15; one non-theta-tight degree62 graph α=10 exact);
lifts rate3.201086 below certified lower3.2588407; no Θ improvement. Gibbs
variational local dual gives only loose **upper** bounds (direction cannot
certify a lower entropy floor). n=2 rational interval B&B remains weak
(LB=1/16, gaps~.03), no global n2 certificate.

---

## 2. Fourier-width lemma: equivalence, constants, counterexamples

`scripts/audit_fourier_width_phase12.py` → `outputs/fourier_width_phase12_audit.json`.
Conventions: unnormalized DFT `Fp(ξ)=Σ_x p_x exp(2πiξ·x/7)`,
`q_ξ=|Fp(ξ)|²/||Fp||₂²`, natural logs, `H₂(q)=−lnΣq²`.

Equivalence/constants (all verified algebraically in audit):
* Parseval `||Fp||₂²=7^n||p||₂²`; `Σq=1`; `q_ξ=|Fp|²/(7^n||p||₂²)`.
* `H₂(q)=−ln[||Fp||₄⁴/(7^{2n}||p||₂⁴)]`;
  `H₂(p)+H₂(q)=ln[7^{2n}||p||₂⁴/||Fp||₄⁴]`.
* Finite-group Rényi-2 uncertainty: `H₂(p)+H₂(q)≥n ln7`.
* Fourier-width target `H₂(q)≤(n/3)ln7` ⇔ quartic
  `Σ|Fp(ξ)|⁴ ≥7^{5n/3}||p||₂⁴` (since RHS =7^{2n−(n/3)}||p||⁴).
* Direction: Fourier-width ⇒ `H₂(p)≥(2n/3)ln7` ⇔
  `||p||₂²≤7^{-2n/3}`. This one-way implication is valid; converse not
  claimed. The hypothesis itself is false.

Independent counterexamples (own p1 exact weights support{0,1,2,3,5};
p2 stored exact u1 vertex; tensor products):

| point | n | H₂(p) | H₂(q) | target (n/3)ln7 | excess H₂(q) | H₂(p)+H₂(q) | ≥nln7? | quartic holds? |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|
| p1 | 1 | 1.46598276 | **0.78615230** | 0.64863672 | **+0.13751558** | 2.25213506 | yes | **NO** |
| p2 | 2 | 2.76187581 | **1.80688767** | 1.29727343 | **+0.50961424** | 4.56876348 | yes | **NO** |
| p1² | 2 | 2.93196552 | **1.57230459** | 1.29727343 | +0.27503116 | 4.50427011 | yes | **NO** |
| p1³ | 3 | 4.39794830 | **2.35845689** | ln7=1.94591015 | **+0.41254674** | 6.75640519 | yes | **NO** |
| p1⊗p2 | 3 | 4.22785926 | **2.59303997** | 1.94591015 | **+0.64712982** | 6.82089923 | yes | **NO** |
| p2² | 4 | 5.52375184 | **3.61377534** | 2.59454687 | +1.01922847 | 9.13752718 | yes | **NO** |
| H n3 | 3 | 3.89182030 | 1.94591015 | 1.94591015 | 0 (equality) | 5.83773045 | yes | yes |
| uniform n1 | 1 | 1.94591015 | 0 | .64863672 | pass | 1.94591015 | equality | yes |

Membership independently verified: max |Fp(ξ)| on forbidden `B^n\{0}`
≤8.8e-17 for p1,p1²,p1³,p1⊗p2; p2 had tiny normalization/FFT? p2 forbidden
residual was ≤1.8e-15 in PodE exact; own `max_forbidden` after clipping/normalizing
p2 displayed 0.0 at 1e-12 threshold (raw stored rounding <2e-15); own
max|W^⊗n p−θ^{-n}1| ≤2.8e-16 for all listed points. Thus all are exact
u1-face/global minimizers (modulo floating representation of stored p2).
Collision bound holds at them (norm² p1 .230851<.273276, p2 .063173<.074680,
p1³ .012303<.020408, p1⊗p2 exp(−4.22786)=.01456<.020408); Rényi-2 holds.
So p1 already refutes n=1; p1³/p1⊗p2 refute n=3; tensor powers refute all n.

**Extreme rays of C3:** p1 (n1), p2 (n2), p1³ (n3 support125), p1⊗p2 (n3
support105) satisfy the vertex/extreme-ray rank criterion independently:
complex rows B^n\{0} ranks = T−1 (4,20,124,104) and rows incl0 ranks = T
(5,21,125,105). Hence these are extreme rays of `C3={p≥0:supp(Fp)⊆S3}` and
already violate `H₂(q)≤ln7`/quartic; no all-pass enumeration can exist.
Pod E w2/w3/w4 and Pod A w3 independently reproduce failures (Pod E p1/p2/
p1³/p1⊗p2 values match ours; Pod A random n3 LP vertices all R<1, example
R≈.372/H2(q)=2.934; Pod A notes its stored R=.4246 vs recompute .3722
inconsistency, both violate). Pod E PHASE12_RESULTS headline: Fourier-width
lemma FALSE for every n≥1. True collision bound remains open; no proof.

---

## 3. m=4 quotient theta/alpha claims

`scripts/audit_m4_phase12.py` → `outputs/m4_phase12_audit.json`; read-only Pod L/S artifacts.

* 400 projective lines in F7⁴; 360 independent (no nonzero multiple in D4);
  8 orbits under signed coordinate perms: orbit sizes [24,32,32,32,48,48,48,96],
  degrees [62,80,68,80,72,74,76,78] (pod L w1 indexing).
* Pod S w2 resolution: **Lovász theta tight for SIX line orbits** including
  degree68 rep[0,1,1,2] (theta=17.3074561721846), while **Schrijver
  theta_prime tight for FIVE**; w1 theta_delsarte equals theta_prime.
  Non-tight [0,0,1,2] theta11.0069156990; [0,1,1,3] theta_prime16.576864,
  Lovász16.576864? Pod S summary lists non-tight [0,1,1,3] theta=16.576864;
  sixth Lovász-tight [0,1,1,2] theta_prime17.1801961276. Target
  theta(C7)^4/7=17.307456172184565.
* **Exact alpha:** only non-theta-tight degree62 graph (Pod L w4 type0
  rep[0,0,1,2] = Pod L w1 orbit7 rep[1,0,0,4], 343 vertices/10633 edges) has
  **α=10**; own independent HiGHS MILP **kOptimal, nodes1, time0.30s**,
  witness size10 independent; Pod L w4 kOptimal1.3s matches.
  Theta-tight graphs only lower bounds: own verification of Pod L w1 ILS sets
  gives independent sets size15 (orbit0 deg78),15 (orbit1 deg80),14 (orbit2
  deg80),14 (orbit4 deg76),15 (orbit6 deg72); Pod L w4/w3 MILPs on
  theta-tight reps hit `HighsModelStatus.kTimeLimit` (incumbents14/15,
  dual bounds19 etc). **No exact alpha claimed/proved for theta-tight
  graphs.** Best verified lifts to C7⁴ from m=15: size105,
  rate=(7*15)^{1/4}=3.2010858729 < certified C7 lower3.2588407547; no
  Θ(C7) improvement. No claim of theta-tightness of Theta(Q_H).
* Pod L w5 p12_summary conditional note "if alpha(C7^4)=108 retained" is
  conditional; not used here. No exact alpha/Theta bound.

---

## 4. Gibbs variational dual and n=2 interval B&B

* **Gibbs variational dual direction (Pod A PHASE12_RESULTS):** for any
  potential f, `D_f(p)=E_p[f]+logΣe^{-f}=H(p)+KL(p||q_f)≥H(p)`, equality at
  f=−log p. Thus `U_min(f)=logZ+min_{p∈P_n}E_p[f]` is an **upper bound** on
  min entropy; maximizing over f/loose local potentials gives no lower
  certificate. Pod A w1 local (1-/2-body) numerical best D n3: TI1 4.582913,
  TI2 4.710719, TI12 4.622710, full local 4.573196, all >ln49=3.891820;
  n2 values 3.00189–3.47355 >2.594547; at hyperplane all classes D=ln343.
  No D<ln49/counterexample found; no proof of floor. Wildcard direction wrong.
* **n=2 rational interval B&B (Pod A w2/w5, Pod V w4 probe):** 60-node
  budget, exact rational monotone-affine lower bound LB=1/16=.0625 at
  s=.56/.58/.60; candidate upper .091163/.092265/.093257; gaps
  .028663/.029765/.030757; budget exhausted; open boxes12. K1 intervals/gaps
  remain; DNN lower .090852 < candidates. No global n2 certificate; exact
  local KKT m2<m1² carries, global open. No nonproduct global counterexample.

---

## 5. Other carried status / files

Carried exact α(Q_H²)=21 (Phase9 own MILP/chain) valid; no Phase12
counterexample. Carried CE uniform-positivity refuted (Phase11); no new
positive entropy floor/weakTRMI proof. Conditional weak-TRMI intervals
consistent and upper<θ; boundary β≤.093411091947; linear-K ratio≥.0817265571;
nonlinear open. No new Θ bound.

```
c7-v-w1/
├── README.md, README_phase11_baseline.md, submission.md,
│   submission_phase11_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase12.py, audit_phase12_claims.py,
│           audit_fourier_width_phase12.py, audit_m4_phase12.py,
│           audit_weak_trmi_linear_K.py, audit_weak_trmi_conditional.py,
│           run_all.sh, build_certificates.py, selftest.py,
│           hash_manifest.py, check_hashes.py
└── outputs/ selftest_phase12.json/txt, phase12_claim_audit.json/txt,
    fourier_width_phase12_audit.json/txt, m4_phase12_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase11_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict asymptotic bound. Wildcard
Fourier-width lemma and quartic inequality are **FALSE at n=1,2,3** on exact
u1 global minimizers p1,p2,p1³,p1⊗p2,p1²,p2² (and tensor powers all n);
Rényi-2 uncertainty and collision bound still hold at them. m=4 quotient
theta-tight types identified (six Lovász/five Schrijver; no exact alpha for
theta-tight, only degree62 α=10 exact; lifts rate3.201<3.25884). Gibbs local
dual gives only upper bounds; n2 B&B LB1/16 no global cert. Carried
α(Q_H²)=21 exact; no Θ bound; corridor unchanged.
