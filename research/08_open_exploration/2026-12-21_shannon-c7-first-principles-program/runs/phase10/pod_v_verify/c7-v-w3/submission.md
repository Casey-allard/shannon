# c7-v-w3 — Phase-10 independent adversarial audit: entropy-gap proof attempts/counterexamples (Pod S + Pod A)

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-99`
**Write scope:** `runs/phase10/pod_v_verify/c7-v-w3/` only; phase0–9 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 9 candidate verdicts, 7 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)=θ(C7)` / `Θ(C7)<θ(C7)` / entropy-gap/weak-TRMI exists after Phase 10; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
> **No proof and no certified counterexample** to `||p||²≤7^{-2n/3}`, `H≥(2/3)n ln7`, `H≥(17/16)L_n`, or `H≥L_n+c n (c>0)` for all window global minimizers. All known candidates pass; tightest is `u1` hyperplane n=3 with `c=(H−L)/n=.0980115451`, `H−(17/16)L=+.069173`.
>
> **New valid partial results:**
> - **Pod S w3:** n=2 max-atom fill-entropy `H(p)≥fill(θ^{-2})=2.4016489393521 > L_2=2.3985237751601` for all `p∈P_2` (I independently recomputed; analytically provable via `p_x≤θ^{-2}`), but **well below target `(17/16)L_2=2.5484315111` and entropy floor 2.5945468654**; insufficient for TRMI(1/16)/Θ.
> - **Pod A w3:** valid new Gibbs-coupling conditional-entropy identity `H(p)−L_n = H(Y|X)−nΛ_n ln(1/s) ≥ Σ_x p_x h(p_x/m_n)−nΛ_n ln(1/s)`; at the tightest `u1` hyperplane n=3 RHS `=+.117455861744>0` (actual gap .294034635; I verified algebra/numerics). **Uniform positivity for all global minimizers remains OPEN.**
> - **Pod A w2:** n=1 exact global minimizer closed form; n=2 non-product KKT candidates beat product for `s>u1`, all `c>0,gap17>0`, but **global n=2 optimality NOT certified** (DNN bracket gap ~3e-4).
>
> **Negative/corrected results:** copositive degree-2 `S+N` literal maximization is **unbounded/trivial** (w1/lead all runs; w5 audit), earlier lead "infeasible at target" is superseded; meaningful **minimal c** gives `≈θ^{-2}=.09085197228 > target .07467970837` (no collision cert). Naive degree-2 PSD multipliers impossible (`v^T(-I+Av)=-||v||²<0` on ker A); Delsarte/level-1/autocorrelation/pair-majorization/max-atom bounds all `≈θ^{-n}` above target; no higher-degree SOS/copositive proof. Allowed lines8 at n=3, 56 affine hyperplane cosets equality, mixtures span ≤55-dim of 218-dim face not exhaustive; max atom `θ^{-3}=.027384>1/49=.020408`, so `p_x≤1/49` is false and atom cap cannot prove target.

## 1. Pod S verdicts

| id | claim | verdict |
|---|---|---|
| P10-S1 | w3 n=2 max-atom fill-entropy `H≥2.40164894>L_2` | **VALID WEAKER BOUND / INSUFFICIENT**. `audit_p10_entropy.py`: M=θ^-2=.09085197228222658, k=11, r=.0006283049, Hfill=2.4016489393520914; >L2=2.398523775160116 by .003125164; <(17/16)L2=2.548431511108 by −.1467826. Entropy fill logic valid; analytic p_x≤θ^-2 makes it rigorous without LP dual; w3 LP numeric matches. No target/TRMI/Theta consequence. |
| P10-S2 | w2/w4 structural: allowed lines8,56 cosets, max atom n3, single swaps | **VALID PARTIAL / NOT EXHAUSTIVE**. Independent enumeration57 projective lines, exactly8 allowed; matches list `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`; F7² none per w1. 56 affine hyperplane cosets all H=ln49, collision=1/49 equality; mixtures collision≤1/49,H≥ln49; span≤55 of218 dim. Max atom θ^-3=.027384293>1/49=.020408; naive atom cap false; max-atom support125 vertex H4.5090215>floor3.89182,collision.01282238<1/49 passes. Single-swap 14406 supports0 feasible reported w2 (not independently re-run; count correct). No proof covering all vertices. |
| P10-S3 | w2/w4/lead counterexample searches n1..5 | **VALID NEGATIVE / SAMPLES ONLY**. No violation; n2 4000+ samples minH2.846534 maxcollision.063173<.0746797; n3 ascent H4.3485–4.448>floor3.89182 collision≤.01562<1/49 best p_H equality; n4 products collision.002840–.003762<.005577,H5.808–6.1106>5.1891; all window candidates pass H≥17/16L_n and qx≤m_n^{1/16}; min c=.0980115451; max qx ratio .9332. n2 global uncertified; w5 did not rederive all worker JSONs; my constants audit verified targets/margins. |
| P10-S4 | copositive degree-2 S+N attempt | **VALID NEGATIVE / CORRECTED**. w1 all6 CLARABEL/SCS runs `unbounded`, value∞; lead `copositive_n2.json` status unbounded. w5 audit: literal max c trivial (`M=−λbbᵀ,S=0,N=−I+λ11ᵀ`, λ≥1 gives c=λ); meaningful min c: SCS .0908519722814, CLARABEL .0908519729058 ≈θ^-2=.0908519722822, gap to target .0161723; SCS infeasible at .07468/.09, CLARABEL solver error; `.09095/1` optimal. No collision certificate; earlier "infeasible at target" superseded in Pod S PHASE10_RESULTS §3. |
| P10-S5 | SOS/relaxation obstructions | **VALID NEGATIVE / OPEN**. Naive degree-2 PSD multiplier impossible on ker A (`v^T(-I)v=-||v||²<0`, dim7^n−5^n nonzero). Level1 SDP .0908520328, autocorr LP .0908519723, pair majorization .0907952843, max atom .0908519723 all>target .0746797084; Pod A Delsarte LP .090851972(n2),.027384293(n3)>targets verified. No higher-degree SOS/copositive cert. |

## 2. Pod A verdicts

| id | claim | verdict |
|---|---|---|
| P10-A1 | w3 Gibbs-coupling CE identity + lower bound | **VALID NEW NONLINEAR PARTIAL BOUND / NOT UNIFORM**. Marginals of q_xy=p_xp_yM_xy/m equal p by KKT on support; I_q=nΛln s+L_n=2H(p)−H(q)=H(p)−H(Y|X); M_xx=1 gives conditional atom t_x=p_x/m; entropy with atom t≥h(t); averaging gives CE. Independent audit: t=.74525067896, h(t)=.56749290875, 3Λln(1/u1)=.45003704701, RHS=.117455861744>0; actual gap .294034635371; matches w3/w5. Rényi-monotonicity/marginal family only ≤L_n (trivial); max atom alone insufficient. Uniform positivity for all global minimizers/open; no proof. |
| P10-A2 | w2 n1 exact / n2 KKT nonproduct / DNN | **CONDITIONAL/PARTIAL (n1 exact, n2 not global)**. n1 unique support{0,1,2,3,5}, m1(s)=(1+s−s²)/(5−s−s²), p explicit; exact rational KKT enumeration127; c=.328–.331,gap17>0; reported valid exact n1 global. n2 KKT: s=.56 m.091162998<m1².09123726,c.215676,gap17.281657; .58 m.092265388<.09274170,c.197340; .60 m.093257070<.09420645,c.181535; u1 tie. All pass; n2 global NOT certified (DNN SCS lower bounds .09085207/.09085221/.09085115 slightly below candidate, gap~3.1e-4). No counterexample. |
| P10-A3 | w1 u1-face Delsarte LP/box-lines/vertex search | **VALID NEGATIVE/PARTIAL**. Delsarte LP bounds `.09085197228` n2 vs target`.07467970837`; `.02738429342` n3 vs target`.02040816327`; H2 bounds2.39852(n2),3.59779(n3) below floors2.59455,3.89182; insufficient. Allowed lines57 total8 allowed independently verified; n2 120 LP vertices minH2.846534 maxnorm².063173<target; p2 support21 residual1.5e-15; sparse reweighted-L1 partial n2 norm.054632/H3.008276, n3 norm.012202/H4.564556; no violation, samples/partial not proof. |
| P10-A4 | w4/lead searches + overall Pod A | **OPEN / CORRECT NEGATIVE STATUS**. w4 `any_violation False`, overall_violations[]; lead entropy_n1/n2 checks; w5 constants/candidates/n1 rational intervals all consistent. No proof any positive uniform beta/c>0; no certified counterexample; all tested window candidates n1..5 c>0,gap17>0; min c .0980115451 at u1 hyperplane n3; weak collision threshold .0218698 vs p_H collision .020408; no finite-only Theta claim. |

## 3. Independent receipts in `outputs/`
- `audit_p10_entropy.{json,out}` — θ/u1 constants, fill entropy bound, CE hyperplane RHS, Delsarte bounds vs targets, allowed lines count8.
- `audit_phase4_upper22.{json,out}` — phase9 exact α(Q²)=21 carried finite proof receipts.
- `phase10_pods_poll.log`; inherited H3 receipts.

## 4. Errata / scope notes
1. **Copositive S+N:** literal max unbounded trivial (w5 λ construction); earlier "infeasible at target" superseded by Pod S PHASE10_RESULTS §3; meaningful minimal c ≈θ^-2>.07468 weak; no collision cert.
2. **w3 n2 entropy bound H≥2.401648939>L2=2.398523775 but <(17/16)L2=2.548431511** and <2.594546865; valid weaker bound only; no TRMI(1/16)/Theta.
3. **Max atom n3 θ^-3=.02738429>1/49=.02040816:** pointwise atom cap p_x≤1/49 false; only p_x≤θ^-3; atom cap cannot prove collision target.
4. **Single-swap isolation / some w2/w4 numeric checks** reported by workers; not all independently re-run by me/w5 urgent wrap; allowed lines count/constants independent.
5. **Pod A w3 CE RHS positive at hyperplane only; uniformity open.** Rényi-monotonicity family ≤L_n; max atom alone insufficient. Not a proof.
6. **Pod A w2 n2 global not certified:** KKT candidates + DNN bracket gap~3e-4; KKT alone insufficient. n1 exact global reported.
7. **No finite-only Θ(C7) bound; corridor unchanged;** exact α(Q²)=21 phase9 is finite quotient result only; Θ(Q)=θ(Q) open; H3 constant open; theta-tightness/fractional Haemers open.

## 5. Bottom line
Both Pod S and Pod A report **no proof and no certified counterexample** to the entropy gap/collision floor; all known candidates pass with positive margin; min sampled c=.0980115451 at u1 hyperplane n3. Valid new pieces: Pod S w3 weaker n=2 max-atom entropy `H≥2.40164894>L2` (far below target17/16); Pod A w3 conditional-entropy CE lower bound RHS+.11745586 at tightest candidate (uniform positivity open); Pod A exact n1/KKT n2 candidates. Copositive degree-2 S+N fails/trivial; meaningful min c≈θ^-2 too weak; Delsarte/level1/autocorrelation/PZ/max-atom all insufficient. No higher-degree SOS/copositive proof; n2 global uncertified. **No complete proof of Θ(C7); corridor unchanged.**
