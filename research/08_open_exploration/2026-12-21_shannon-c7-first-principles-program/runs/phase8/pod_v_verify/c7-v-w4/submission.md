# c7-v-w4 — Phase-8 independent audit: Pod S entropy-floor / weak-TRMI, u1 face, s>u1, linear-code sharpness, closure/H3

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-91`
**Window:** 2026-12-21 15:51–15:58 EST. Write scope: `runs/phase8/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 11 candidates (`S8-01..S8-10`, `ALL8-01`).

## 0. FINAL ANSWER

**No complete proof exists in the audited Pod S phase-8 material; no counterexample to the
entropy floor or weak-TRMI was found.** Corridor unchanged:
`3.2588407547461085 < Theta(C7) <= theta(C7)=3.3176672073940954`.

- **Entropy floor / collision target remains OPEN:** for `p∈P_n=ker R_n∩Δ` at `u1`, neither
  `H(p)≥(2/3)n ln7` nor the sufficient Rényi-2 target `∥p∥²≤7^{−2n/3}` is proved. No
  counterexample found in n=1–4 samples/searches; exact equality at the n=3 hyperplane.
- **Exact u1 face structure (VALID):** `W_u1` zero modes `{3,4}`; `R_n` kernel frequencies
  `{0}∪Z`; `P_n={p≥0,Σp=1: p̂(f)=0 ∀f∈B^n\{0}}`, `B={0,±1,±2}`, `dim ker=7^n−5^n+1`.
  Independent rank audit: n=2 24 constraints rank24, kernel25, affine24; n=3 124 rank124,
  kernel219, affine218. Pointwise `p_x≤θ^{-n}` ⇒ `H(p)≥n lnθ` proved (weaker than target).
- **Linear-code uniform subclass is sharp (PRIOR/VALID):** `k≤n/3`; `H=H2=(n−k)ln7≥(2/3)nln7`,
  equality at `k=n/3` direct sums; `R=.093411`, `TRMI(1/16)` proved there; cannot drive
  ratio→0. General nonuniform `P_n` not covered (n=2 has nonuniform support-21 vertices).
- **s>u1 separate:** global minimizers are not in the u1 face. Known candidates pass
  `H≥(17/16)L_n` (p* margin +.2659; S62 +.1972; S65 +.2282; n2 S20 +.2148; p_H KKT at .6
  +.1383). Outside-window n2 crystal s=.7 fails by −.004812. p_H is not global for s>.6
  (tie artifact corrected); no certified-global counterexample; global TRMI/entropy open.
- **Reductions valid but conditional:** `H≥(17/16)L_n ⇒ TRMI(1/16)`; phase-7 integration then
  gives conditional `Theta≤3.3141480544<θ`. `H≥(2/3)n ln7 ⇒ H≥(17/16)L_n` and
  `TRMI(beta0)`, `beta0=.081726557>1/16`. `H>=L_n+c n ⇒ beta≤c/lnθ`; beta=1/16 needs
  `c≥lnθ/16=.074953868`. All unproved for general global minimizers.
- **H3 unchanged:** universal `C` open, no upper `C`; rigorous lower `C≥1.444393409`
  (Paley13 exact cert), `C≥1.304518791` (w4 `rho2(Q)` cert) `>θ(Q)/4`, `C≥1.272187`,
  `C≥1.25`; H3 `F2(Q)<θ` route dead. No phase-8 H3 advance/overclaim.
- **Pod S root `PHASE8_RESULTS` absent at cutoff 15:56–15:57**; lead outputs, w1–w5
  READMEs/outputs, w5 audit present; w5 audit **PASS, discrepancies []**. Lead n2 candidate
  `H=2.90134566411291 > target 2.5945468654` (margin +.30680), maxp .08443≤θ^{-2}=.090852,
  Fourier residual 2.9e-15, W²p residual 5.1e-16; valid face point, not counterexample.
  All sample/open/conditional labels correct; no overclaim found. Pod E root corroborates
  (no proof/no certified-global violation; p_H non-global at s>u1).

### Key candidate verdicts
| id | object | verdict |
|---|---|---|
| S8-01 | entropy floor `H≥(2/3)nln7` / H2 collision target `∥p∥²≤7^{−2n/3}` | **OPEN / honest negative**; unproved, no counterexample; exact missing lemma |
| S8-02 | u1 face Fourier reformulation/dims; `H≥nlnθ` | **VALID PROVED/EXACT FRAGMENT**; stronger floor open |
| S8-03 | `H≥(17/16)L_n`/constant floors ⇒ TRMI(1/16)/β0; reductions | **VALID CONDITIONAL LEMMA/REDUCTIONS**; gap unproved; u1 face only |
| S8-04 | u1 face sampling n1–4 entropy/collision | **VALID FINITE LAB / negative search**; no violation; not proof |
| S8-05 | n2 nonuniform vertices, coset mixtures, atom/autocorr LP insuff. | **VALID COMPUTED/STRUCTURAL + negative relaxations**; floor open |
| S8-06 | linear-code uniform subclass sharpness | **PRIOR/VALID on subclass**; equality at n/3; not general |
| S8-07 | s>u1 global minimizers, entropy gap, p_H artifact | **VALID NEGATIVE/LAB + scope**; unproved; no certified counterexample |
| S8-08 | H3/closure follow-up | **PRIOR/OPEN**; no phase8 advance; phase6 rigorous lower bounds stand |
| S8-09 | Pod S docs/root/overclaim audit | **VALID DOC AUDIT**; no overclaim; root absent at cutoff |
| S8-10 | Pod E phase8 root corroboration | **PRIOR/CORROBORATION**; same open status |
| ALL8-01 | FINAL | **OPEN / no complete proof; no counterexample; no unconditional Theta bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| u1 face Fourier constraint ranks/dims | PASS: n2 `states49, freqs24, rank24, kernel25, affine24`; n3 `states343, freqs124, rank124, kernel219, affine218`; match w5 face_cert | `outputs/audit_face_dims.out` |
| u1 hyperplane exact equality (phase6 receipt) | Wp=θ^{−3}1 in Q(u) all343 x; p global; H=ln49, ∥p∥²=1/49=7^{−2}, ratio .093411091947, G_TRMI<0 at 1/8 | phase6 `audit_face_counterexample.out` (copied scripts) |
| phase7 weak-TRMI/linear-code receipts | conditional beta bounds (1/16 3.3141470181 etc.), delta0=.098011545123484, beta0=.08172655709, k≤n/3 direct sums, ratio≥.0817266 | phase7 `audit_weak_trmi.out`, `audit_hitting_codes.out` (copied scripts) |

## 2. Entropy-floor evidence and non-proofs
- n=1: all 7 vertices `H=1.527638>floor 1.297273`, collision .230851<.273276.
- n=2: random/adaptive LP vertices `minH=2.846534/2.901346/2.913449` >target `2.594547`;
  max collision `.063173/.060827/.06133` < `.0746797`. Lead adaptive candidate
  H=2.9013456641, maxp .08443≤θ⁻²; w5 audit residual checks PASS. No violation.
- n=3: random LP vertices 30–120 samples `minH=4.462745/4.478591/4.482582` >target
  `3.891820`; hyperplane uniform `H=H2=ln49=3.891820` equality, support49, collision
  `1/49=.020408163=7^{-2}` equality; random collision `.01331/.01596` below target.
- n=4: sampled products/hyperplanes minH5.419458>target; not full face.
- **Nonuniform extreme points exist** at n=2 (support21 unequal weights, minH≈2.846534);
  P_2 is not convex hull of uniform-code/subgroup distributions. Coset mixtures have
  `∥p∥²=(1/49)Σw_c²≤1/49`, `H=ln49+H(w)≥ln49`; no lower entropy than hyperplane.
- **Linear relaxations insufficient:** atom/autocorrelation LPs give `θ^{−n}` (n2 .090852,
  n3 .027384) > target `7^{−2n/3}` (.074680,.020408); M2 top-pair bound .090795>target.
  Collision floor needs quadratic factorizability `r=p*p`/nonlinear entropy structure.
- **No proof** of `H≥(2/3)nln7`, `∥p∥²≤7^{−2n/3}`, or `H≥(17/16)L_n` for general
  nonuniform u1 face or s>u1 global minimizers. All samples finite, explicitly labelled.

## 3. s>u1 and conditional chain
- `I_q=L_n−nΛln(1/s)≤L_n`; `H≥(17/16)L_n ⇒ nΔ=H−L_n≥L_n/16≥I_q/16 ⇒ TRMI(1/16)`.
  `H≥H2=L_n+ln(1/q_x)`; H2 floor `≥(17/16)L_n ⇔ q_x≤m_n^{1/16} ⇔ ∥p∥²≤m_n^{17/16}`.
  Constant floor `H≥(17/16)nlnθ=1.27421575n` ⇒ target; `H≥(2/3)nln7=1.29727343n` stronger
  ⇒ both target and TRMI(beta0=.081726557). Any `H≥L_n+c n` ⇒ `β≤c/lnθ`; β=1/16 needs
  `c≥lnθ/16=.074953868`. Valid but **unproved all-n**.
- Known window candidates pass: p* H=4.048400 vs17/16L=3.782531 margin+.265869; S62 +.197186;
  S65 +.228209; n2 S20 +.214796; p_H KKT s=.6 H=ln49 margin+.138275. Outside-window n2
  crystal s=.7 H=2.481728 vs17/16L=2.486540 margin−.004812 FAIL (window essential).
- p_H is boundary KKT/SOSC non-global at s>u1: at .5552/.556 p1⊗p2 has strictly lower
  energy than p_H (diff ~1.7e-6); earlier p_H tie artifact corrected in Pod E root; Pod S
  w4/w3 consistent. No certified-global counterexample; global optimality p*,n2 s<1 open.

## 4. Coverage
Polled phase8 dirs 15:51–15:58 EST. Pod S: lead outputs (npy candidates), w1 face_fourier,
w2 entropy_search, w3 extreme_face, w4 poly_uncert, w5 audit (PASS, discrepancies []) read;
root `PHASE8_RESULTS.md/json` not present at 15:56–15:57 cutoff. Pod E PHASE8_RESULTS read
for corroboration. Pod A absent. Anything later not audited.
