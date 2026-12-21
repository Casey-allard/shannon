# c7-v-w5 (Phase 7) — audit of the weak-TRMI constant claim, Pod E/S proofs & counterexamples, linear-K family, prior art

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-87` |
| Campaign root | `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program` |
| Write scope ONLY | `runs/phase7/pod_v_verify/c7-v-w5/` (phase0–6 read-only) |
| Status | FINAL (15:47 ET); phase7 dirs Pod E/L/S/V present; **no Pod T phase7 dir at poll**; Pod E/S root results docs not present at final poll (briefs/worker READMEs present) |

Deliverables: this README, `submission.json`/`submission.md` (7 candidates),
`scripts/` (`common.py`, `prior_art_phase7.py`, `build_submission.py`),
`outputs/` (`prior_art_phase7.txt`, `weak_trmi_conditional_bounds.txt/json`).
Pinned env; no git/installs/pycache; only in-scope writes.

## 0. Bottom line

- **The weak-TRMI implication is TRUE, conditionally.** If there is a fixed
  `beta>0` such that for all `n≥1` and **every global minimizer** at **all**
  `s∈[u1,3/5]` (closed; or a.e. on a positive-measure subset), `nΔ_n≥beta I_q`,
  then `Θ(C7)≤θ exp(−∫_{u1}^{3/5} x_beta(s) ds/s)<θ`. Hypothesis is **unproved
  for every beta>0**. Any positive beta suffices; no smallest positive beta;
  bound tends to θ as beta→0.
- **Constants independently reproduced** (my Simpson vs w1 rigorous intervals):
  beta=1/16 → 3.31414702 (w1 [3.31414604,3.31414805]); 1/32 → 3.31613606
  (w1 [3.31613567,3.31613648]); .05 → 3.31498102 (w1 [3.31498030,3.31498179]);
  .005 → 3.31748375; .09 → 3.31215987; beta0=(2/3 ln7−lnθ)/lnθ=.081726557091927
  (lead's .08196 is a typo, corrected by w1/w5/me).
- **Known caps:** u1 hyperplane global ratio .093411091947 ⇒ any uniform beta
  on closed window ≤.0934110919; s=.6 KKT/SOSC ratio .116944948 ⇒ all-KKT/SOSC
  universal beta ≤.11694495, uniform over (u1,.6] ≤.0934110919 via limit.
  Global-minimizer beta remains open.
- **Linear K^⊥ family cannot drive ratio→0 or refute any positive beta.**
  Rate `k≤n/3` proved (Alon–Füredi); direct sums attain 1/3 with ratio
  .093411091947; general linear K with positive Iq has ratio
  `≥[(2/3)ln7−lnθ]/lnθ=.081726557>1/16`. The w2 greedy k=3,n=7 candidate is
  invalid (4 uncovered messages). Nonlinear u1 face points not covered;
  samples min ratio .093411; no ratio< found; unproved.
- **Entropy-floor conjecture `H(p)≥(2/3)n ln7`** is sufficient (gives
  `Δ≥.0980115451`, `TRMI(beta0=.081726557)`); holds all known window candidates
  with equality at u1 hyperplane; fails outside window s=.7; unproved. Pod S w2
  proves it/TRMI(1/16) only on the uniform-code u1 subclass.
- **No complete proof; corridor unchanged.** No new certified-global interior
  `s>u1` counterexample; u1 boundary counterexample exact (Phase6, re-checked).
  Pod T phase7 absent at poll; Pod E/S root docs absent at final poll.

## 1. Weak-TRMI implication: derivation and quantifiers

Definitions (natural logs): `W_s=I+sA(C7)`, `W_s^{⊗n}(x,y)=s^{a(x,y)}` if all
coordinates equal/adjacent else 0; `m_n(s)=min_{p∈Δ} pᵀW_s^{⊗n}p`;
`Δ_n=(H(p)+ln m_n)/n`; `q_{xy}=p_xp_yW_{xy}/m_n`; `Λ_n=E_q[a]/n`;
`L_n=−ln m_n`; `L1(s)=−ln m1(s)`; `I_q=2H(p)−H(q)=nΛ_n ln s+L_n`;
`I_q/n=L_n/n−Λ_n ln(1/s)`.

1. Envelope theorem: `d/ds ln m_n(s)=nΛ_n(s)/s` a.e. (derivative `a s^{a−1}`);
   `m_n(1)=1/α(C7^n)`. Integrating `s` from `u1` to 1:
   `(1/n)ln α_n = lnθ − ∫_{u1}^1 Λ_n(s) ds/s` (Phase-0/1 formula).
2. DNN: `m_n(s)≥m_n(u1)=θ^{-n}` for s≥u1 ⇒ `L_n/n≤lnθ`. Product competitor
   `m_n(s)≤m1(s)^n` ⇒ `L_n/n≥L1(s)` (⇒ `I_q/n≥L1(s)−Λ_n ln(1/s)`).
3. Universal entropy upper `Δ_n≤F_s(Λ_n)=h2(Λ_n)+Λ_n ln(2s)`.
4. Assume `TRMI(β)`: `Δ_n≥β I_q/n` for all n and every global minimizer.
   Combine: `G_s(Λ):=F_s(Λ)+βΛ ln(1/s) ≥ β L1(s)=(:rhs>0)`.
   `G_s(0)=0<rhs`; `G_s` concave (h2 concave + linear). If any Λ∈[0,1] satisfies,
   the smaller root `x_beta(s)>0` exists and `Λ≥x_beta(s)` (above-level set is an
   interval containing x_beta).
5. `x_beta(s)>0` on a positive-measure part of `[u1,3/5]` (here throughout for
   the tested beta), so `I_beta=∫ x_beta(s)ds/s>0`; then
   `(1/n)ln α_n≤lnθ−I_beta` for all n, `limsup α_n^{1/n}≤θe^{−I_beta}<θ`.
   Fekete gives `Θ=lim α_n^{1/n}` (α supermultiplicative).

**Quantifiers matter:** β must be a single constant independent of n,s. The
inequality must hold for **all global minimizers** (at least for every
measurable selected minimizer, so that the envelope derivative applies) and
for all n≥1, on a set of s of positive measure. KKT/local stationary is NOT
enough (Phase6 refuted all-KKT/SOSC at s∈(u1,.614]); a single s or endpoint
gives zero integral; β_n→0 or β(s)→0 does not give a fixed strict gain. The
closed window [u1,3/5] is fine; the value at the endpoint u1 has measure zero
and matters only via continuity/a.e. bounds. The implication is one-way
conditional; it is not a proof that such β exists.

## 2. Independent constants

`scripts` inline computation (saved `outputs/weak_trmi_conditional_bounds.txt`):
`u1=1/(2cos(π/7))=.5549581320873712`; `sA=(√5−1)/2=.618034>.6`; on window
`m1(s)=(1+s−s²)/(5−s²−s)`, `L1=−ln m1`; `h2` binary entropy;
`G_s(x)=h2(x)+x ln(2s)+βx ln(1/s)`; smaller root; integrate in t=ln s by
Simpson n=4000.

| beta | x_beta(u1) | x_beta(.6) | I_beta | θ exp(−I) | w1 rigorous interval |
|---:|---:|---:|---:|---:|---:|
| 1/16 | .013844438 | .013367346 | .0010616068 | **3.31414702** | [3.31414604,3.31414805] |
| 1/32 | .006012018 | .005820187 | .0004616190 | **3.31613606** | [3.31613567,3.31613648] |
| .05 | .010558220 | .010203745 | .0008099892 | **3.31498102** | [3.31498030,3.31498179] |
| .005 | .000718537 | .000698845 | .0000552995 | **3.31748375** | w5 ~3.3174937 upper |
| .09 | .021684141 | .020902265 | .0016613832 | **3.31215987** | w1 |
| .08 | .018742379 | .018076622 | .0014363939 | 3.31290515 | — |
| .01 | .001587362 | .001541633 | .0001220772 | 3.31726222 | — |

My values lie inside w1's rigorous intervals; w1 uses r0=277479/500000 slightly
>u1 for rational interval integration; omitting [u1,r0] only weakens the
lower integral; still strictly <θ. w1/w5 rigorous conditional bounds (their
r0/grid) are accepted as certificates of the same conditional statement.
Known ratios/caps: u1 hyperplane global `.093411091947`; p1 n1 `.30938`,
p2 n2 `.20646`, p1⊗p2 `.24026`, mixtures `.12965-...`, products `.14787+`,
S62 `.12729784` (KKT), p* s=.6 `.145288`; any uniform beta over closed window
must be ≤.0934110919; all-KKT/SOSC at .6 ratio .116944948 caps that class.
Lead's β0 .08196 corrected to `.081726557091927`; >1/16=.0625.

## 3. Linear K^⊥ family (lead addendum) — verified, no ratio→0

Construction: K≤F7^n linear dim k, property every nonzero k∈K has some
coordinate in {3,4} (zero modes of W1 at u1). p uniform on H=K^⊥ (size 7^{n−k}).
Fourier support of p⊂K; R_n=W1^{⊗n}−θ^{-n}J^{⊗n} PSD with kernel frequencies 0
or some coordinate {3,4}; hence p∈kerR_n∩Δ, Wp=θ^{-n}1, m=θ^{-n}, global
minimizer. Formulas:
`nΔ=(n−k)ln7−nlnθ`; `I_q=n(Λ ln u1+lnθ)`; Λ=E_q[a]/n. For n=3 hyperplane
k=1: nΔ=.294034635, Iq=3.147748616, Λ=.254749321, ratio .093411091947; matches
exact Q(u) computation. Direct sums in blocks of n=3: n=3m,k=m, same ratio
.093411091947 (Λ additive); m=2 n6 verified by w3 polynomial check.

Rate bound (valid, Alon–Füredi): generator columns g_j∈F7^k; hit property
∀m≠0 ∃j m·g_j∈{3,4}. `P(m)=∏_j((m·g_j)^2−9)` over F7 degree 2n;
`P(0)=(−9)^n≠0`; for m≠0 some factor0 (square=9), so P vanishes on F7^k\{0};
Alon–Füredi degree≥k(q−1)=6k ⇒ 2n≥6k ⇒ **k/n≤1/3**. (Equivalent w3 reduced
polynomial δ0 argument; Jamison–Brouwer–Schrijver.) Tight: direct sums attain
k/n=1/3 for every k (n=3k). My exhaustive checks n4 k2 / n5 k3 / n6 k4 none;
w2 n4 false. w2 greedy k=3,n=7 columns have **4 bad messages**
(1,6,0),(2,5,0),(5,2,0),(6,1,0) (all coordinates in A, no3/4) ⇒ invalid; do
not cite the .4286 rate.

Ratio consequence: `nΔ/n ≥ (2/3)ln7−lnθ=δ0=.098011545>0`. If Iq>0,
`Iq/n≤lnθ` (Λ≥0, ln u1<0) ⇒ `R=nΔ/Iq≥δ0/lnθ=.081726557>1/16`. Direct sums
have R=.09341109 (because Iq/n=1.049<lnθ). So linear K family **cannot refute
any positive uniform beta** (it is consistent with β≤1/16 etc.) and **cannot
drive ratio→0**; it only imposes β≤ actual max ratio .0934110919. Higher-rate
K (which would make nΔ<0 for k/n>.3837) is impossible by k/n≤1/3. Nonlinear u1
face points are not covered by Alon–Füredi; w2 sampled n1/n2/n3 face/products/
mixtures and w4 structured subgroups: min ratio .093411 (hyperplane), no
ratio→0; finite sampling, not proof.

## 4. Entropy-floor conjecture and Pod S/E phase-7 proof status

`H(p)≥(2/3)n ln7` for all global minimizers in window ⇒
`Δ=(H−L)/n≥(2/3)ln7−lnθ=δ0=.098011545` ⇒
`nΔ≥(δ0/lnθ)Iq=beta0 Iq`, beta0=.081726557, since `Iq/n≤lnθ`. Then
conditional integration gives Θ(C7)≤~3.31278<θ. It holds all known window
candidates: u1 hyperplane equality H=ln49=(2/3)3ln7; p1 H/n1.5276; p2 1.4233;
p1⊗p2 1.4581; products n4 H/n1.3549; n3 nonlinear face min H/n1.297273 equality;
n3 mixtures H/n1.3343; S62 H/n1.32288; p* s=.6 H/n1.34947; S65; n2 S20 1.3677;
n1 BranchA 1.5117. It **fails** at outside-window crystals s=.7 H/n1.24086,
s=.8 1.23379; window/global structure essential. **Unproved** for nonuniform u1
face and s>u1 global minimizers.

Pod S w2 reduction: global minimizer KKT `Wp≥m1`, `p_x≤m`, `m≥Σp²` ⇒
`H≥L`; `Iq≤L`; `R=nΔ/Iq≥H/L−1` (for positive Iq); sufficient entropy gap
`H≥(1+β)L`; for β=1/16 needs `H≥17/16 L`; entropy floor stronger (ratio
(2/3 ln7)/lnθ=1.08173>1.0625). Pod S w2 proves `H≥(2/3)nln7` on the u1
**uniform-code** subclass via k≤n/3; hence TRMI(1/16) there. Full class open.
Pod S w1/w3/w5 confirm rate bound/ratio floor; w2/w3/w5 audit PASS. Minor
artifacts: w5 JSON boolean `one_plus_2u1_equals_7_over_theta:false` is a
numeric-string artifact; identity `(1+2u1)θ=7` true. w4 conditional_integration
log initially had a failed assertion G(1) then later produced bounds
1/8,1/16,1/32 from rigorous grid; w1 intervals are sharper. w4 global_search
numeric log at s=.5552,.556,.56,.565,.57 reports global m equals p_H m
(tie=True), H/n=1.297273, ratios .09353/.093924/.095906/.098416/.100961.
This is uncertified numerical global search (no JSON/certificate); if true p_H
is global slightly beyond u1, shrinking the open proof interval; Phase6 only
proved exact u1 global and .6 not global. Not used as fact.

## 5. Known counterexamples and caps (Phase 6, re-checked)

u1 boundary p=1/49 on H={x0+2x1+3x2=0}: exact Q(u) Wp=θ^{-3}1 all343; W1 PSD
zero eigenvalue ⇒ global minimizer; Δ=.098011545123484; Iq=3.147748615734456;
R=.093411091947<1/8; RENYI D32=3.2740858587354964, ratio .718453084<1; qx=
.745250679>θ^{-3/8}=.637804667; Δ<lnθ/8=.149907736; H=3.891820< (9/8)3lnθ=
4.04750887. So TRMI(1/8), RENYI(3/2), LP/floors fail at u1. Same p_H at s=.6
is boundary KKT+SOSC (m=179/6125, off-support slack13/6125, tangent min eig
.610781>0) but NOT global; ratio .116944948<1/8; caps KKT class. No certified
interior global s>u1 counterexample found. Scope: s=u1 exact global; s=.6 KKT
only; interior global TRMI/RENI open (remaining interval may start above u1 if
w4 tie confirms).

## 6. Prior art / novelty / hygiene

Alon–Füredi (and Jamison–Brouwer–Schrijver hyperplane covering) classical
extremal polynomial results; linear K hitting-code construction for the u1
face is new finite linear-algebra construction; weak-TRMI integration route is
campaign-internal Phase0-5 Pod E (no external prior found). Q~, Q_H, H3 prior
status carried. Hygiene: lead ratio .08196 typo→.081726557; w5 boolean artifact;
w4 first conditional assertion failure fixed/weak bounds; w2 greedy n7 not
valid; Pod T phase7 dir absent at final poll; Pod E/S root docs not present at
final poll (briefs and worker README/submission present); no pycache from me.

## 7. Final answer

No complete proof. Weak-TRMI implication is valid conditional; no β>0 uniform
bound is proved; known bounds cap β≤.0934110919 (global u1) and all-KKT≤
.11694495 (uniform≤.0934110919). Linear K^⊥ family rate≤1/3, ratio floor
.081726557>1/16, cannot refute positive beta or drive ratio→0. Entropy-floor
conjecture open but holds all known window candidates; proved only uniform-code
u1 subclass. No new certified-global interior counterexample. Any future proof
of TRMI(beta>0) (e.g. β=1/16,1/32,beta0) would rigorously imply
Θ(C7)<θ via the verified integral formula.

## 8. Root cross-check (15:48 ET)

Pod E `PHASE7_RESULTS.md` (15:46) appeared after my worker-output audit and
matches: weak-TRMI implication conditional only; no beta>0 proved; w1 rigorous
conditional upper bounds 1/16 3.3141480544, 1/32 3.3161364819, .05
3.3149817923, .09 3.3121615592, .081732 3.3127793430, .005 3.3174837906 (all
<θ); beta0=.0817265570919272; linear K rate≤1/3; entropy/L2 floor open; w4
conditional numbers not used because own assertion G(1) failed (w1/w5 are
certified integration results); no new ratio<.0934110919; outside-window s=.7
crystal ratio .061471604<β candidates (window essential). Pod S root results
not present at final poll; Pod T phase7 dir absent. My independent constants
agree with w1 intervals; w4 later log showed bounds but root explicitly does
not use w4; my conditional numerical bounds stand and w1 rigorous intervals
are the certificate. No complete proof.
