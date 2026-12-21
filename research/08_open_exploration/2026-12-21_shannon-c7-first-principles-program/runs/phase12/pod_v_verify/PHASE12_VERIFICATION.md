# PHASE12_VERIFICATION — Pod V independent audit (Phase 12 / goal round 11)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 12 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-108` (`solve-p12-v`)
**Date:** 2026-12-21. All Phase-12 Pod V writes under `runs/phase12/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of Shannon capacity of C7 exist in Phase-12 material? NO.** Certified corridor unchanged:
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

Phase-12 tested the fresh-eyes wildcard proposals in `WILDCARD_IDEAS_2026-12-21.md`:
1. **Fourier-width lemma/quartic lower bound REFUTED for every n≥1** at exact u1 global minimizers p1, p2, p1³, p1⊗p2 and tensor powers. Rényi-2 uncertainty and true collision bound still hold; true collision/entropy floor remain OPEN/unrefuted.
2. **Gibbs variational dual with local potentials is an UPPER bound on entropy; wrong direction for a lower-bound certificate.** Numerically all D>ln49, no counterexample found; no proof. The wildcard/root “maximize/squeeze” logic is refuted.
3. **m=4 independent-line quotients: actual EIGHT orbits; SIX θ-tight (five θ′-tight), not five.** θ values are numerical LP (not exact certificates). Exact α only non-tight type0=10; six tight α∈[14,17] or [15,17], exact open; α(Q_H²)≤299, no ≥300; θ-tightness OPEN; new lift105 rate3.201085873 below carried lower; no corridor movement.
4. **n=2 rational interval B&B:** per-box exact Fraction bound valid, but reported certified global LB=1/16=.0625 is **INVALID** (aggregation used max-seen LB rather than min over open leaves; true global LB from run is 0.0). No closure; n2 global still OPEN. Phase11 all-window rational lower m_rat=.0908519569864053 remains valid (separate).

**Ledger: 37 entries, 0 solution claims** = 9 lead-curated + w2 8 + w3 5 + w4 9 + w5 6 (w1 audits in `P12-W1-REPRO`). Classes `VALID_FRAGMENT=17`, `REFUTED=11`, `OVERCLAIM=4`, `OPEN=3`, `PRIOR_ART=2`. w3 final submission arrived 16:58 and is integrated (alpha and period-7 corrections below).

---

## 1. Fourier-width n=3 / quartic

- For p∈P_n=kerR_n∩Δ at s=u1, q_ξ=|Fp(ξ)|²/||Fp||₂², H2(q)=−lnΣq². Lemma H2(q)≤(n/3)ln7 for all nonnegative p∈P_n is equivalent to lower quartic Σ|p_hat|⁴≥7^{5n/3}||p||₂⁴. With Rényi-2 uncertainty H2(p)+H2(q)≥n ln7, Fourier-width ⇒ H2(p)≥(2/3)nln7 ⇒ collision ||p||₂²≤7^{-2n/3}; one-way valid but hypothesis false.
- **Counterexamples at exact GLOBAL minimizers:**
  - p1 n1 (exact, support5): H2(q)=.78615230 > target .64863672 (excess +.13752), Σq²=.45559442, H2(p)=1.465983; collision norm²=.230851≤.273276 passes.
  - p2 n2 (nonlinear vertex support21): H2(q)=1.80688767 >1.29727343 (+.50961), Σq²=.16416428, H2(p)=2.761876; norm²=.063173≤.074680 passes.
  - p1² n2 H2q=1.57230459>1.29727343; p1³ n3 support125 H2q=2.35845689>ln7=1.94591015 (+.41255), Σq²=.09456604, H2p=4.397948, norm²=.0123026≤.020408 passes; p1⊗p2 n3 support105 H2q=2.59303997>ln7 (+.64713), Σq²=.07479233, H2p=4.227859, norm²=.0145836≤.020408 passes; p2² n4 3.61377534>2.59454687; p1⁴ n4 3.14460919>.
  - Tensor p1^{⊗n} exact u1 global every n: H2q=n*.78615230>n*.64863672, Σq²=.45559442^n vs 7^{-n/3}, ratio .87152077^n→0. p2^{⊗m} worse. **No n≥1 survives; extreme-ray enumeration cannot help because p1,p2,p1³(T125),p1⊗p2(T105) are extreme rays (rank incl0=T; rank B^n\{0}=T−1=4,20,124,104) and already violate.**
- Membership verified: forbidden Fourier max≤8.8e−17 (p2 stored rounding≤2e−15), max|W^{⊗n}p−θ^{-n}1|≤2.8e−16. Rényi-2 sums hold: p1 2.252135≥ln7; p2 4.568763≥2ln7; p1³ 6.756405≥3ln7; p1⊗p2 6.820899≥3ln7; H equality ln7.
- n3 finite census nonexhaustive: 56 hyperplane cosets pass with equality H2q=ln7; Pod E w2 80 random HiGHS LP vertices all fail max2.92312809; w4 70 unique random LP vertices all fail max2.98210298 (Σq²=.05068613,R4=.3548029,norm²=.01361386≤1/49); with150 random mixtures74/220 fail. Pod A w3 saved LP vertex support125 residual~5e−12; w5 recompute from saved vector R=.37220079224<1,H2q=2.934231955>ln7,H2p=4.320675382>floor3.891820298,sum7.254907337≥ln343; 120/120 random LP vertices R∈[.3722,.4973]<1;56 cosets R=1; uniform R=7; mixtures≥4.93; earlier .4246/2.8025 stale; current vector-consistent values used.
- **Theory corrections:** H2(q)=−ln(||Fp||₄⁴/(7^{2n}||p||₂⁴)); H2p+H2q=ln(7^{2n}||p||₂⁴/||Fp||₄⁴). Correct Rényi-2 upper quartic is Σ|p_hat|⁴≤N||p||₂² (Pod E root wrote N||p||₂⁴ WRONG). No q-only linear width can imply collision: H2q≤C n ⇒ H2p≥(ln7−C)n needs C≤ln7/3=.648637, but p1^{⊗n} forces C≥.7861523 (p2≥.903444); best bound 1.159758n<1.297273n; q additive only on tensor products, H2(q) not convex. **True collision/entropy floor remains OPEN/unrefuted; no Θ(C₇) bound.**
- Other s=.6 points not u1 face (S62 3.5868,S65 3.5677,p* 3.2608) also >ln7; H at u1/s=.6 equality.

---

## 2. Gibbs variational dual

- D_f(p)=E_p[f]+logZ_f=H(p)+KL(p||q_f)≥H(p), equality f=−log p (constant offset). Thus U_min(f)=logZ_f+min_{p∈P_n}E_p[f]=min_p D_f(p)≥min H: **UPPER bound** on minimum entropy.
- If explicit D_f(p)<ln49 then some p has H(p)≤D_f(p)<ln49 (counterexample); U_min(f)≥ln49 gives NO lower certificate. Maximizing over f/inner max only loosens upper envelope. Even inf over all f U=minH, but restricting to local F raises U; inf_F U=ln49 only gives minH≤ln49 (already known p_H), **not** squeeze minH=ln49. Wildcard/root direction wrong; w1/w5 correct it.
- Numerics (w1 alternating inner LP HiGHS+L-BFGS): n3 best D ti1 4.582913354, ti2 4.710718805, ti12 4.622709863, full local1+2 non-TI 4.573196464, all >ln49=3.891820298. n2 best3.00189–3.47355>floor2.594546865. At global hyperplane p_H n3 every local class incl full12 gives D=ln343=5.8377304472 gap ln7 (f=0 optimal). Full local tight on p2(.56) D=H2.82645729 and p2⊗p1 D=H4.354095; TI tight on p1³ H4.582913; no class tight on p_H. No D<ln49 found; nonconvex/local not global-inf proof; direction prevents lower cert. ti1 naming site-dependent independent one-body (n×6 features) not shared TI; numerics unaffected.
- **No counterexample/no lower proof from Gibbs local potentials; nonlocal/global constraints required.** True entropy floors/weak TRMI open/unrefuted.

---

## 3. m=4 quotient θ/α

- Lines H≤F7^4 with no nonzero multiple in D4={0,±1}^4; Q_H=C7^{⊠4}/H 343-vertex Cayley graph. 400 lines, 360 admissible, 40 hit D4; 8 signed-permutation orbits sizes [24,32,32,32,48,48,48,96].
- **SIX Lovász θ-tight reps** θ=θ(C7)^4/7=17.307456172184565: (0,1,1,2) deg68, (0,1,2,3) deg80, (1,1,1,2) deg72, (1,1,1,3) deg78, (1,1,2,2) deg76, (1,1,2,3) deg80. **FIVE Schrijver θ′-tight** = same excluding (0,1,1,2) (θ′=17.180196128). Two non-tight both: (0,0,1,2) θ=θ′=11.006915699 deg62 (=θ(C7)²); (0,1,1,3) θ=16.576864043 deg74, θ′=15.367024989. Wildcard/lead “five θ-tight” is θ′ count; θ/θ′ mixup plus earlier asymmetric LP missing sin constraints. θ values numerical LP matching θ^4/7 to ~1e−13 (dual gaps≤3.2e−13, min eig≥−4.7e−17), NOT exact rational/algebraic certificates. Pod L w1 orbit5 value15.367024989 is θ′ mislabeled.
- Equality implication verified: for H with H∩D4={0}, coset lift allows lexicographic code; α^H(C7^{4n})=7^n α(Q_H^n); Θ(C7)^4≥7Θ(Q_H); hence Θ(Q_H)≤Θ(C7)^4/7≤θ(C7)^4/7=θ(Q_H) for six θ-tight H. **Any one of six θ-tight with Θ(Q_H)=θ(Q_H) would imply Θ(C7)=θ(C7);** contrapositive; sufficient one-way not necessary; OPEN all six; non-tight cannot force equality. No finite-only Θ(C₇) claim.
- **α intervals:** verified ILS sets (0,1,1,2)≥14,(0,1,2,3)≥14,(1,1,1,2)≥15,(1,1,1,3)≥15,(1,1,2,2)≥14,(1,1,2,3)≥15; upper all six α≤floor θ=17. Thus **α∈[14,17] for 0112,0123,1122 and [15,17] for 1112,1113,1123; exact α NOT certified for six θ-tight.** HiGHS MILP time-limit: (0,1,2,3) incumbent14 dual19 gap.357; (1,1,1,2) incumbent15 dual19 gap.2667; others incomplete; no independent set≥16 found; w5 independently verified ILS size15 for (1,1,1,2) deg72 and (1,1,2,3) deg80, size14 others. **Only exact α:** non-tight type0 (0,0,1,2) equivalent [1,0,0,4]: own MILP kOptimal nodes1 time0.30s α=10 (w1; Pod L w4 HiGHS kOptimal1.3s matches; witness10).
- **α(Q_H²):** θ(Q_H²)=θ(Q_H)²=299.548039152089 ⇒ α(Q_H²)≤299 (integer floor); memo target≥300 would contradict θ if θ correct. Product baseline 14²=196 or15²=225; no new Q_H² construction beyond products; no independent set in Q_H² (117649 vertices) computed. Thresholds α(Q_H²)≥260 beats certified C7 lower via quotient ((B^4/7)^2≈259.603); ≥290 gives √≥17.0294 close to θ(Q_H)=17.307456; no obstruction to theta-tightness found; Θ(Q_H)=θ(Q_H) OPEN all six. Pod S w3/Pod L w5 α searches analyzed only five reps missing tight (0,1,1,2).
- New finite lower: w5 verified independent sets size15 in (1,1,1,2)(S72),(1,1,2,3)(S80) lift to105 words in C7^4 verified, rate 105^{1/4}=3.2010858729436795; other tested types14 lift98 rate3.146346; Pod L w1 ILS also15 multiple types; all BELOW carried certified lower3.2588407547461085; no corridor movement. Inertia/Cvetković/Hoffman weak53–129 vs θ17; fractional clique cover343/α≥20.18; exact α open. Degrees/edges/spectra/inertia/nonisomorphism verified.

---

## 4. n=2 rational interval B&B

- Per-box exact rational relaxation valid: for rational box [l,u], M=W_s⊗W_s entrywise nonnegative; p=l+d,0≤d≤w=u−l,Σd=R=1−Σl; q(p)=lᵀMl+2dᵀMl+dᵀMd≥lᵀMl+2min(Ml)ᵀd; inner min exact rational fractional knapsack (sort rational costs, fill capacities); exact midpoint splits cover; pruning lb≥mstar valid; Fractions only no rounding.
- **Reported certified global LB=1/16=.0625 and gaps .028663/.029765/.030757 INVALID/OVERCLAIM.** w4 exact copy of w2 `bnb_n2.py` with diagnostics same 60-node budget: at s=.56/.58/.60 nodes60, open_boxes12, min_open_heap_LB=0.0, max_seen_LB=.0625, reported certified_global_LB=.0625. w2 code sets certified=max LB ever seen among generated boxes (`if float(lb)>float(certified): certified=lb`); for incomplete tree valid global LB is MIN over open leaves; open boxes with LB0 remain, so tree has NOT raised global LB above initial root0; true rigorous global LB from this run is **0.0**. w5 phase12_verification bound_validity/README statement LB1/16 valid/certified update can only understate false and missed; w2 README/JSON/root §0/§3 repeat; must retract/correct .0625 and gaps; w2 README open_boxes61 stale vs JSON12. Overall conclusion “no finite certificate/naive monotone box B&B too weak” remains TRUE and stronger (zero LB improvement). Separate Phase11 w5 exact rational all-window lower m2(s)≥m_rat=.0908519569864053 (w4 independently verified N≥0/Gram/identity) remains valid, NOT from this B&B.
- n2 global OPEN: exact rational strict-local KKT candidates s=.56 m=.0911629981345412, .58 .0922653877108960, .60 .09325707016762995; K1 lower .091080363(.56 float),.091954596(.58 float),.092765173(.60 exact rational prior); gaps 8.26e−5/3.11e−4/4.92e−4; DNN floats disagree~1e−6; no K2/exact interval global cert; no certified counterexample. n2 finite closure logically possible but naive box impractical49 dims; needs αBB/interval Hessian/rational K1–K2+support orbit. No Θ(C₇) bound.

---

## 5. Corrections register (`P12-CORR-REGISTER`)

1. Fourier-width lemma/lower quartic REFUTED every n≥1 at exact u1 global p1,p2,p1³,p1⊗p2,powers; Rényi-2 uncertainty/true collision bound hold; collision/entropy floor OPEN no certified counterexample. Correct Rényi-2 upper quartic Σ|p_hat|⁴≤N||p||₂² (Pod E root wrote N||p||₂⁴ WRONG). Pod A w3 vector metadata stale .4246/2.8025 vs current recompute R=.372200792,H2q2.934231955,H2p4.320675382; root uses recompute; 120/120 random LP vertices R<1;56 cosets equality. Pod E root p1 target typo .396850 vs correct .273276 minor. No q-only linear width can imply collision: need C≤ln7/3=.648637 but p1^{⊗n} forces C≥.7861523; best1.159758n<1.297273n.
2. Gibbs variational dual direction wrong: D_f=H+KL≥H UPPER bound; U_min≥minH; only explicit D<ln49 is counterexample; U≥ln49 no lower certificate; maximizing f/inner max invalid; inf_F U=ln49 only minH≤ln49 already p_H, NOT squeeze. Pod A w1/w5 correct; root PHASE12_RESULTS §1 lines73–75 and STATUS still repeat false squeeze sentence—must remove. Numerics best D n3 4.573196464–4.710718805 >ln49; p_H every local class D=ln343 gap ln7; n2 3.0–3.47>2.594547; no D<target/no counterexample/no proof. w1 ti1 naming site-dependent independent one-body not shared TI; numerics unaffected.
3. m=4 quotients: wildcard/lead five θ-tight WRONG; actual EIGHT line orbits; SIX Lovász θ-tight (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3) θ=θ(C7)^4/7=17.307456172184565; FIVE Schrijver θ′-tight excluding (0,1,1,2) θ′=17.180196128; non-tight (0,0,1,2) θ=θ′=11.006915699; (0,1,1,3) θ=16.576864043 θ′=15.367024989; Pod L w1 orbit5 value15.367024989 is θ′ mislabeled. θ values numeric LP not exact rational/algebraic cert. Equality implication verified; ANY ONE of six tight Θ(Q_H)=θ(Q_H)⇒Θ(C7)=θ(C7); contrapositive; OPEN all six. Exact α only non-tight type0=10 (own MILP kOptimal; Pod L w4 1.3s); tight six α∈[14,17] for 0112,0123,1122 and [15,17] for 1112,1113,1123; verified ILS witnesses14/15; MILP time-limit incumbent14/15 dual19; no set≥16 found; Pod S w3/Pod L w5 alpha searches only five reps missing tight(0,1,1,2); θ(Q_H²)=θ²=299.548039152⇒α(Q_H²)≤299 (300 impossible if θ correct); product baseline196/225; no Q² independent set computed; thresholds260 beats carried lower,290 close; θ-tightness OPEN. New finite lower size105 rate3.2010858729<carried3.2588407547 no corridor movement.
4. N=2 B&B: per-box exact Fraction bound valid; reported certified global LB=1/16=.0625 and gaps .028663/.029765/.030757 INVALID/OVERCLAIM. w2 code certified=max LB ever seen; w4 exact copy diagnostics at60 nodes open_boxes12 min_open_heap_LB=0.0 max_seen_LB=.0625 reported=.0625 at all s; valid global LB for incomplete tree is MIN over open leaves=0.0 (no improvement over root0). w2 README/JSON/w5 phase12_verification/root §0/§3 must retract; w5 missed aggregation bug; README open_boxes61 stale vs JSON12. Overall “naive box B&B too weak/no finite cert” remains true stronger. Phase11 rational all-window lower m_rat=.0908519569864053 remains valid separately. n2 global OPEN; K1 gaps8.26e-5/3.11e-4/4.92e-4; no certified counterexample; no Θ bound.
5. Carried alpha(Q_H²)=21 exact finite (four independent kInfeasible runs; alpha(G′)=20; no22-set); θ(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below θ(Q); one-way implication only; NO Θ(C₇) bound/corridor movement (3.2588407547461085≤Θ(C₇)≤ϑ(C₇)=3.3176672073940954). H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. Pod E/A/S roots complete (PHASE12_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); Pod L phase12 root docs absent at final poll (members only); Pod T phase12 absent; w1/w2/w4/w5 submissions present; w3 submission absent at final ledger build (m4 audit covered via w1/w5/Pod S root); binary hygiene flags: Pod S w3 wrote .npy binary outputs A_*.npy/ind_*.npy, Pod L compiled .bin aut_d4.bin/qgraph_m4.bin in member dirs (not used as proof); no Pod V pycache. **NO complete proof.**

---

## 6. Worker inventory (Phase 12)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 89 files README/submission/scripts/outputs; manifest sha256 `8a5c7eb0…` 85 files; ALL_PHASE12_SELFTESTS_PASSED, PHASE12_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Fourier-width refuted all n; m4 six θ-tight/five θ′-tight, type0 α=10 own kOptimal, lift105 rate3.201; Gibbs wrong; B&B no global cert; no proof |
| **c7-v-w2** | 8 entries (REFUTED×2, VALID_FRAGMENT×5, PRIOR_ART×1), README/submission/scripts/outputs, Pod E/A snapshots | Fourier refuted every n exact p1/p2/powers; upper quartic formula typo; Gibbs upper-bound direction exposed; n2 B&B weak (but initially accepted LB1/16 later invalidated by w4); roots honest except squeeze/typos |
| **c7-v-w3** | submission absent at final build; outputs/scripts in dir | m4 quotient audit covered via w1/w5/Pod S root; α searches only five reps missing tight (0,1,1,2); binary .npy hygiene flag |
| **c7-v-w4** | 9 candidates, README/submission/scripts/outputs | Gibbs wrong direction; Fourier n3 wide-margin refutation; rational box bound valid; **caught invalid B&B global LB1/16 (max-seen vs min-open-leaf; true0)**; n2 global open |
| **c7-v-w5** | 6 candidates, README/submission/scripts/outputs | Independent Fourier probe, m4 eight orbits/six θ-tight/α audit, Gibbs/B&B numerics, prior art/hygiene; flagged Pod A w3 stale metadata, root squeeze, Pod L θ′ mislabel, memo count |

w1/w2/w4/w5 submissions final and integrated. w3 submission not present at final ledger build (m4 audit covered via w1/w5/Pod S root). No Pod V `__pycache__`/`.pyc` remained.



---

## 7. ADDENDUM — w3 FINAL as CORRECTED (16:59) — alpha(C7^4)=108 overclaim RETRACTED

- **w3 submission arrived 16:58 (5 candidates) and is integrated; its claimed exact α=15 for three tight reps via “retained exact α(C7^4)=108” is INVALID and retracted here and in `P12-CORR-ALPHA108`.** Repo authority (`STAGE41_REPORT`, `CYCLE4_AUDIT_SYNTHESIS`, Phase0; `PHASE12_SYNTHESIS`) gives only **108≤α(C7^4)≤112** (Lean upper114); 108 is a lower bound/conjecture, **not exact**, and w3 proved no new exact upper α(C7^4)≤108. The earlier addendum text in this file is superseded by this section; ledger entry `P12-CORR-ALPHA108` records the retraction explicitly.
- **m=4 α, corrected:**
  - **(1,1,2,3): exact α=15** — w3 own HiGHS MILP `kOptimal15` 78.3s explicit15; this does **not** use α(C7⁴).
  - **(1,1,1,2),(1,1,1,3): 15≤α≤16** — verified independent sets give ≥15; upper via authoritative α(C7⁴)≤112 gives 7m≤112 ⇒ m≤16; θ alone gives ≤17. **NOT exact.**
  - **(0,1,2,3),(1,1,2,2),(0,1,1,2): 14≤α≤16** — verified14 sets, no15 witness; upper via α(C7⁴)≤112 gives ≤16; θ alone ≤17. **NOT exact.**
  - **Non-tight (0,1,1,3): 14≤α≤16** — w4 incumbent14; θ=16.576 gives ≤16; via112 ≤16; exact not computed.
  - **Non-tight type0 (0,0,1,2): exact α=10** (w3 own MILP kOptimal 0.07s; Pod L w4 1.3s).
  - No independent set ≥16 found for tight reps. Exact α open for all tight reps except (1,1,2,3). α(Q_H²)≤299/target≥300 impossible if θ correct unaffected; product baseline196/225; θ-tightness OPEN all six; θ values numerical LP not exact certificates. Pod S w4 `02_theta_lp` huge values rejected.
- **Period-7 diagnostic (wildcard computational 2) NOT REPRODUCED under natural quotient:** unique translation period subgroup of exact21-set g=(1,0,5,6) order7; Q'=Q_H²/<g> has343 vertices; S' image of (S0×S0)\{0} has312 distinct cosets, zero not in S', symmetric regular degree312, edges53508. **α(Q')=3 exact verified** (21-set decomposes into3 cosets; independent HiGHS MILP343 binary vars kOptimal3 ~12s, witness[12,256,342] independent). Lifting arithmetic valid θ(Q_H)²/7=3.887790021462994 ⇒ Θ(Q')≤3.887790021462994. **BUT independent Delsarte θ LP gives θ(Q')=3.3176672073941633, NOT wildcard6.168585526**; since θ=3.317667<3.887790, the θ upper is stronger and **no negative theta-tightness obstruction follows**. Wildcard value unreproduced/refuted under natural definition. α=3 part valid; lifting bound valid; θ wildcard value refuted/unreproduced.
- w3 deliverables complete: README.md, submission.json (5 candidates +8 errata), submission.md, scripts/outputs. All five workers integrated. No Pod V pycache.
