# PROOF ARCHITECT — SPRINT 3 IDEA TOURNAMENT AND MISSING LEMMAS

**Seat:** proof-architect · **Date:** 2026-12-17 · **Anchor:** current lab tree (dd2e436; lab untracked)
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 3.3176672073940954.

**Read (all files then present in seats/; plus the post-write sync below):** SEAT_BRIEF, WALL_AUTOPSY_DRAFT, TEST_LOG (through T-04), IDEAS;
field-probability, field-information, field-algebraic-geometry, field-analysis-dynamics, field-number-theory,
field-combinatorics, field-topology, field-tcs-optimization; cartographer; fresh-eyes-a; fresh-eyes-b.
**Post-write sync (T-04 + conjecturer, ~00:58–00:59):** after the first write, TEST_LOG T-04, seats/conjecturer.md (CJ-1…CJ-5) and checks/fp2_phi_check_out.json arrived; I read them and adopt: T-04 confirms the corrected FP-2 at the n=3 33-code .60 point (Φ₃=3.179799649, E=.433376298, margin 2.746423); the conjecturer's CJ-1…CJ-5 are recastings of FP-2/LC, AG-1, FC-1, FS-1, FTC-2, not new field-scout cards and not rescored. CJ-2 corrects AG-1's first test: the n=2 type-collapsed level-3 value is already recorded (Las₃(C₇²)∈[10,10.000025]≈α₂; averaging lossless), so the live AG-1 test is n=3; I fixed §4.5 accordingly. (`field-history-wildcard.md` was not in seats/ at write time; it is unscored.)

## 0. One screen

- **20 field-scout entries scored** (19 live cards + FP-1′; 6 axes, 1–5, max 30; no-go cards unscored). **Top 5:** FI-4 25, NT-1 24, FS-1 22, FP-2 22, AG-1 22 (ties broken Q → N → F). Next: FC-1, AG-2, FTC-2, AG-3 (22 each), FTC-1 (21). I write the exact missing lemma for the top 5 in §4.
- **T-01 confirmed** (one-line strengthening: uniform ∈ S(H) for *every* H via the diagonal theta-body matrix, so MH-1/CAR-4 is dead). **T-02 confirmed independently** by recomputing all four CSB rows from the saved minimisers on wick. **T-03 (FI-4) confirmed** arithmetically (3.541277690 > 3.496507561) and is accepted as a passed first test, not a proof.
- **Correction — FP-2 has a factor-n error.** The memo's sentence “equivalently Φ_n ≥ Λ_n = E_q[a]/n” is wrong: g_n″ = E_q[a] − Φ_n, so g_n″ ≤ 0 ⇔ **Φ_n ≥ E_q[a] = nΛ_n(s)**. All 10 printed points still pass the corrected (stronger) inequality; its smallest margin is .0375 (n=1,s=.56). So FP-2 survives only in the corrected form.
- **NT-1 order checked.** The live memo reads D_pc ≤ D_HN at all three occurrences (lines 13,44,50); I found no occurrence of D_HN ≤ D_pc in the live file. The correct inclusion is D_pc ≤ D_HN because every count profile is an HN profile (α_ξ = |z(ξ)|² = N(z(ξ))). A reversal, if it appeared in a draft, is wrong.
- **Calibration gates all pass** (selftest PASS; values in §1.6); no scored card supplies a multiplicative Φ, so W32.3 is not triggered; no ghost statistic; no C5/G27 over-kill.
- No corridor move. No new all-n bound is claimed. No ledger edited.

---

## 1. Audit — trust nothing; what I checked myself

### 1.1 T-01 — CONFIRMED [proved] (MH-1 / CAR-4 / KILL-1 gone)

Let θ(H) = max{1ᵀx : x ∈ TH(H)}. Take X = (θ(H)/|V|)·I_{|V|}: X⪰0, X_ij = 0 on every edge, X_ii = x_i, and x = (θ(H)/|V|)·1 ∈ TH(H) with 1ᵀx = θ(H).
Then H(q) + Σ_v q_v log x_v = Σ_v q_v log(x_v/q_v) ≤ log Σ_v x_v ≤ log θ(H), with equality iff q = x/θ(H).
So uniform ∈ S(H) for **every** graph H (not only vertex-transitive ones), and at H = C₇^⊠k the law q_k = u^{⊗k} (u uniform on Z₇) is permutation invariant, has π_{k−1}q_k = u^{⊗(k−1)}, and lies in S(C₇^⊠k). The MH-1 consistency system is therefore feasible at every k; no finite-k infeasibility can prove Θ<θ.
The recorded SDP numbers agree (CLARABEL/SCS min eig −7.5e−10/−3.5e−12 at k=1; −1.4e−10/−2.3e−11 at k=2; negative control 1.01θ/7 infeasible). The proof is the diagonal matrix above, independent of those numerics.
**Consequence:** MH-1, CAR-4, KILL-1 are removed from the tournament. Any future local-limit obstruction must impose a condition that uniform^k violates (field-probability §1).

### 1.2 T-02 — CONFIRMED independently: CSB is dead; FP-1 has no new content left

I read all four rows of checks/csb_test_out.json and, on wick CPU, recomputed E, Vh, E Var(a|X), Var, Θ_n and the CSB slack from the saved minimisers (`phase3/m1-sp5/sp5_locmin_{dir1,sparse500}_*.npy`; `/tmp/p1proof_code33_{0.600,0.620}.npy`).
Every quoted digit matched: E,Vh,EVar,Θ = (1.020514869, .261082198, .890835738, .390761329) dir1; (.975397007, .304580408, 1.107387331, .172590084) sparse500; (.433376298, .149796581, .485975258, .097197620) n3 .60; (.364637491, .141933459, .433817120, .072753831) n3 .62.
CSB violations/support = 136/1438, 293/1168, 19/66, 17/56; min slack = −1.37038, −1.85947, −.45736, −.45384; identity errors ≤3.1e−10. The pointwise inequality is false, not marginal.
**FP-1 is therefore reduced to the identity** Θ_n = E + Var_q(h) − E_q[Var_q(a|X)] = 2Var_p(h) − (Var−E), which is lc-proof §3(c) restated; I score this residual as FP-1′ (total 19). The CSB conjecture is not a usable lemma and is not carried further.

### 1.3 T-03 — CONFIRMED (arrived during reading): FI-4's first falsifier passed

T-03 (TEST_LOG lines 42–59) appeared after my first read. I verified .5(2.364627509784391 + 2.364036770604435 + 2.353891098822171) = 3.5412776896 > log 33 = 3.4965075615, margin +.0447701281; the per-pair CLARABEL/SCS values agree to <1e−6, and Λ₂ = H + max_x Σ q log x (values 2.364627509, 2.364036771, 2.353891099).
This is a passed first falsifier only: FI-4 remains [Idea], not proved.

### 1.4 NT-1 inequality order — corrected direction checked

All occurrences in the live field-number-theory.md are `D_pc ≤ D_HN` (lines 13, 44, 50); I could not find the reported reversed occurrence (searched all lab .md files and regex HN/pc both orders). The correct direction is the one the memo has: putting a norm condition on the Delsarte values is a **relaxation** of the count-vector relaxation; count profile z(ξ)=Σ_a n_a ζ^{ξ·a}, α_ξ=|z(ξ)|²=N_{L/K}(z(ξ)) satisfies every HN condition, hence D_pc ≤ D_HN. I also checked that the product profile γ_{(ξ,η)}=α_ξβ_η satisfies the Delsarte equations, so D_HN is supermultiplicative; D_HN ≤ θⁿ is the ordinary Delsarte LP bound. The all-n limit L_HN therefore exists (Fekete for supermultiplicative sequences).

### 1.5 FP-2 scaling — a factor-n error, corrected here

With g_n(β)=log m_n(e^{−β}) and L(s)=log m_n(s): g_n′(β) = −sL′(s) = −E_q[a], and using the Phase-5 envelope identity (log m_n)″ = −Φ_n/s²,
**g_n″(β) = E_q[a] − Φ_n(s)**, so g_n″≤0 ⇔ **Φ_n(s) ≥ E_q[a] = nΛ_n(s)**, not Φ_n ≥ Λ_n = E_q[a]/n. The memo's display at field-probability §FP-2 line 81 is off by the factor n between its two sides.
I re-checked the 10 printed (Λ_n=E/n, Φ_n) pairs: all satisfy Φ_n > nΛ_n. Corrected margins Φ−E: n=1 .56/.58/.60 = .0375/.0555/.0750; n=2 u1/.56/.58/.60 = 2.067/2.675/.745/1.013; n=5 dir1/sparse/product = 1.694/2.648/2.101. Smallest .0375 at n=1,.56. So the numerical verdict of FP-2 stands after correction; only the stated equivalence was wrong and must be fixed before promotion.

### 1.6 Calibration gates — all checked (wick CPU, calibration_suite selftest PASS)

| gate | check | verdict |
|---|---|---|
| C5 | θ(C₅)=√5=2.2360679775; α(C₅²)=5=θ(C₅)² (attained at n=2); nonlinear keyed-flat C₅⁴ witness size 25; a universal strictness theorem would over-kill C5. | PASS — no scored card asserts a graph-independent bound; top 5 are C7-specific and claim no C5 value. |
| G27 | ϑ(G₂₇)=9.0000000924 (CLARABEL); Haemers rank(I−A)=7 ⇒ Θ(G₂₇)≤7<9; Las₂(G₂₇ⁿ)/9ⁿ=.6667/.5262/.4887 at n=1..3; 9 not proved (Conj L∞). | PASS / not-applicable — no scored card targets G₂₇; re-check if a universal all-n bound is claimed. |
| W32.3 | 7/θ=2.1099162642 < Φ(C̄₇) ≤ √5=2.2360679775; must have f(C₇)f(C̄₇)≥7. | Not triggered: no scored card supplies a multiplicative Φ. |
| G0 / A38-3 | no flat-random ghost witness is used; T-03 uses the certified zero-conflict 33-code (support 66), T-02 known minimisers. | PASS — no ghost statistic. |
| suite | `calibration_suite.py --selftest` on wick: status PASS, vartheta_C5 2.2360679793, vartheta_C7 3.3176672104, vartheta_C7comp 2.1099162676, vartheta_G27 9.0000000924, Haemers rank 7, C5⁴ flat size 25, corridor [3.2588407547461085, 3.317667207394096], window [2.1099162642,2.2360679775]. | PASS |

(Gate logic for candidates: only an actual all-n numeric bound <θ for C7 triggers G1/G27. No live card gets there; I verified this individually for the top 5 in §5.)

---

## 2. Scoring rubric

Six axes, 1–5 each, total /30 (no weights); ties broken by Q → N → F. Definitions:

- **N — novelty vs ledger.** 5 = new object/mechanism not in ledger; 3 = new reformulation of an existing open object; 1 = restatement of a closed family or identity.
- **Q — all-n quantifier.** 5 = explicit ∀n (or ∃ε∀n) statement implying Θ<θ or Θ=θ; 4 = all-n relaxation but a composition law is missing; 3 = all-n object, no known implication; 2 = per-type/per-d only; 1 = qualitative.
- **S — specificity.** 5 = exact lemma with variables and quantifiers; 3 = one definition/quantifier missing; 1 = slogan.
- **F — first-test feasibility.** 5 = already executed or a named small LP/SDP; 3 = heavier but tractable; 1 = blocked.
- **C — calibration.** 5 = all gates explicitly addressed and pass; 3 = partly; 1 = unaddressed.
- **R — risk, HIGHER = SAFER.** 5 = low risk of vacuity / over-kill; 1 = high risk of vacuity / false lead.

Priority = total. Scores are my judgement; the evidence is the seat memo and my audit in §1.

## 3. THE TOURNAMENT — all live field-scout cards, scored

| ord | id | one-line claim | N | Q | S | F | C | R | total |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | **FI-4** | fractional-cover block-Marton; T-03 passed | 4 | 5 | 4 | 5 | 4 | 3 | **25** |
| 2 | **NT-1** | Hasse-norm relaxation D_HN; n=2 M=11 test | 5 | 4 | 4 | 4 | 5 | 2 | **24** |
| 3 | **FS-1** | non-monotone polynomial cohomomorphism + spectrum connectedness | 5 | 5 | 4 | 3 | 3 | 2 | **22** |
| 4 | **FP-2** | Φ_n ≥ E_q[a] (second concavity in β; corrected) | 4 | 5 | 4 | 4 | 3 | 2 | **22** |
| 5 | **AG-1** | level-3 type-limit SDP (n-uniform Lasserre) | 3 | 5 | 4 | 3 | 4 | 3 | **22** |
| 6 | FC-1 | K-flat design obstruction (R0 equality) | 5 | 4 | 4 | 4 | 3 | 2 | 22 |
| 7 | AG-2 | PSD sign-rank Box-θ (Φ_Box(C₇²)≤11<θ²) | 5 | 4 | 4 | 4 | 3 | 2 | 22 |
| 8 | FTC-2 | Chvátal–Gomory closure (non-conic hierarchy) | 5 | 4 | 3 | 4 | 4 | 2 | 22 |
| 9 | AG-3 | θ-face affine-hull → nonuniform exchangeable θ-design | 4 | 3 | 4 | 5 | 3 | 3 | 22 |
| 10 | FTC-1 | θ-ceiling via symmetric SOS stories (L∞) | 4 | 5 | 4 | 2 | 4 | 2 | 21 |
| 11 | NT-3 | L_pc Fekete limit; D_pc(7,3) CP-SAT | 2 | 4 | 4 | 3 | 4 | 3 | 20 |
| 12 | CAR-2 | symmetry-broken θ-ceiling search (d=2,3 QP) | 3 | 3 | 4 | 4 | 3 | 3 | 20 |
| 13 | CAR-1 | fixed-level Lasserre ceiling Conj L∞; τ(3) | 2 | 5 | 4 | 1 | 4 | 3 | 19 |
| 14 | FP-1′ | residual LC identity only (CSB killed by T-02) | 1 | 5 | 4 | 1 | 4 | 4 | 19 |
| 15 | TC-3 | homological connectivity amplification η_n | 4 | 3 | 4 | 3 | 3 | 2 | 19 |
| 16 | FI-3 | weighted-type Marton gap | 4 | 2 | 3 | 4 | 3 | 2 | 18 |
| 17 | TC-2 | Fadell–Husseini index of Ind(C₇ⁿ) | 5 | 2 | 3 | 3 | 2 | 2 | 17 |
| 18 | FS-3 | S-adic/JSR non-Perron construction | 4 | 3 | 2 | 3 | 2 | 2 | 16 |
| 19 | CAR-3 | SDPI nonlinear inequality (never written) | 3 | 4 | 1 | 2 | 2 | 1 | 13 |
| 20 | FC-4 | infinite-state Bratteli code flow (A-card) | 2 | 3 | 2 | 2 | 2 | 2 | 13 |

**How the top 5 was cut.** Two cards lead on total (FI-4, NT-1). At 22 there are eight cards: FS-1, FP-2, AG-1 (Q=5) then FC-1, AG-2, FTC-2 (Q=4) and AG-3 (Q=3). The Q=5 three fill places 3–5; the rest are the next tier in §5. (Within the Q=5 group the N tie-break orders FS-1, FP-2, AG-1.)
**Not scored (pure no-go / context)**: FP-3, FI-1, KILL-1, FS-2, NT-2, FC-2, FC-3, TC-1, TC-4, FTC-3, CAR-4 — see §6. `field-scout` screened items (Arikan list bound etc.) are likewise unscored.

### Machine-readable score-table block

```csv
id,N,Q,S,F,C,R,total,ord,tier
FI-4,4,5,4,5,4,3,25,1,TOP5
NT-1,5,4,4,4,5,2,24,2,TOP5
FS-1,5,5,4,3,3,2,22,3,TOP5
FP-2,4,5,4,4,3,2,22,4,TOP5
AG-1,3,5,4,3,4,3,22,5,TOP5
FC-1,5,4,4,4,3,2,22,6,NEXT
AG-2,5,4,4,4,3,2,22,7,NEXT
FTC-2,5,4,3,4,4,2,22,8,NEXT
AG-3,4,3,4,5,3,3,22,9,NEXT
FTC-1,4,5,4,2,4,2,21,10,NEXT
NT-3,2,4,4,3,4,3,20,11,NEXT
CAR-2,3,3,4,4,3,3,20,12,NEXT
CAR-1,2,5,4,1,4,3,19,13,NEXT
FP-1p,1,5,4,1,4,4,19,14,NEXT
TC-3,4,3,4,3,3,2,19,15,NEXT
FI-3,4,2,3,4,3,2,18,16,NEXT
TC-2,5,2,3,3,2,2,17,17,NEXT
FS-3,4,3,2,3,2,2,16,18,NEXT
CAR-3,3,4,1,2,2,1,13,19,NEXT
FC-4,2,3,2,2,2,2,13,20,NEXT
```

---

## 4. TOP 5 — the exact missing lemma, proof attempt, quantifier order, hidden assumption, nearest prior, pre-registered falsifier

### 4.1 FI-4 — Fractional-cover block-Marton (rank 1, total 25)

**Missing lemma (L-FI-4).** For every n≥1, every independent C⊆Z₇ⁿ, every finite fractional cover {(B_j,α_j)}_{j∈J} of [n] (B_j⊆[n], α_j>0, Σ_{j:i∈B_j}α_j=1 for every i∈[n]), with q_j the B_j-marginal of the uniform law X on C and Λ_B(q):=H(q)+max_{x∈TH(C₇^B)}Σ_v q_v log x_v:

> **log|C| ≤ Σ_j α_j Λ_{B_j}(q_j).**

Equivalent weighted form (the form the proof needs): for all weights w_j>0 on Z₇^{B_j}, writing θ(G,w):=max_{x∈TH(G)}Σ_v w_v x_v and w(x):=∏_j w_j(x_{B_j})^{α_j},

> **θ(C₇ⁿ,w) ≤ ∏_j θ(C₇^{B_j},w_j)^{α_j}.**

This is equivalent: take w_j near the inf in Λ_B(q)=inf_{w>0}[logθ(C₇^B,w)−Σq log w]; then Σ_{x∈C}w(x) ≤ |C|·e^{Σ_jα_j⟨q_j,log w_j⟩} ≤ exp(Σ_jα_j logθ(C₇^{B_j},w_j)), and conversely. (The θ-body is taken with TH(C₇^B) as in the record; if w has zeros, use the positive support.)

**Quantifier order (write this literally).** ∀n≥1 ∀independent C⊆Z₇ⁿ ∀J ∀(B_j,α_j) ∀w_j>0: the displayed inequality. All variables are finite; there is no limit in the lemma. The limit Θ enters only after the union bound Λ_B(q)≤|B|logθ (from max_qΛ_B=|B|logθ): RHS≤Σ_jα_j|B_j|logθ=n logθ, i.e. Θ≤θ; strictness would need a new output.

**Proof attempt (why it might follow).** The partition proof (r6_branchA Thm A1.3(a), lines 142–155) is: for a partition and any w_j>0, Σ_{x∈C}∏_B w_B(x_B) ≤ α_{⊗w_B}(C₇ⁿ) ≤ θ(C₇ⁿ,⊗w_B) ≤ ∏_Bθ(C₇^{B},w_B); Jensen gives log|C|≤Σ_B[logθ(C₇^{B},w_B)−⟨q_B,log w_B⟩]; inf over the w_B. The fractional case needs exactly the weighted-theta Hölder inequality above. Natural attempts: (i) dualise the weighted θ SDP and combine the block PSD matrices with Hölder/Brascamp–Lieb for α_j∈[0,1]; (ii) for rational α_j replicate the cover M times to reach a partition — I did not find a splitting of overlapping blocks that preserves |C| (shared coordinates cannot be made disjoint without losing the entropy); (iii) use log-convexity of w↦logθ(G,w) in log w and interpolation. None is carried out.

**Hidden assumption (load-bearing).** That θ(G,w) obeys the fractional strong-product Hölder inequality for overlapping blocks — equivalently that the block-Marton proof survives fractional covers. Also: extending θ(G,w) from product weights to arbitrary w with exponent weights; the θ-body and weighted-θ duality are valid for arbitrary nonnegative w (record definition); zero q_j entries only shrink the support (no loss); infimum in Λ may be a limit (ε-argument). The equality-case analysis (iid uniform θ-design) shows the iid law satisfies all block faces, so the inequality can be tight and cannot alone prove Θ<θ (hence Q=4, not 5).

**Nearest prior.** r6_branchA Thm A1.3(a) (block-Marton; lines 142–155; proof at 144–150); cycle15_sift Thm S15.1 (Shannon entropy-splitting/list duals; all 3.5); phase0 IT README IT-8 (hypergraph entropy, never executed); no archive hit for overlapping/fractional block-Marton (field-information §2 FI-4); T-03 is the first test.

**Pre-registered falsifier.** (a) T-03 already passed: n=3, 33-code, three pair blocks α=1/2: .5ΣΛ₂=3.5412776896 > log33=3.4965075615, margin +.0447701281. (b) Next, fixed in advance: n=4, a known 108-code, six pair blocks α=1/2 — compute 1/2Σ_{i<j}Λ₂(q_ij) by CLARABEL and SCS; if < log108=4.682131227 the inequality is FALSE and FI-4 is killed. (c) Any independent C⊆C₇ⁿ and fractional cover at n≤5 with RHS<log|C| kills it. (d) Also falsify the weighted form directly by random w_j (cheaper SDP). I will not treat the T-03 pass as evidence for the weighted Hölder input.

### 4.2 NT-1 — Hasse-norm relaxation D_HN (rank 2, total 24)

**Missing lemma (L-NT-1).** Let K=Q(ζ₇)⁺, L=Q(ζ₇)=K(√−7). For n≥1 an HN profile of size M is a family (α_ξ)_{ξ∈Z₇ⁿ∖{0}}⊂K_{≥0} with: α_{−ξ}=α_ξ and α_{kξ}=σ_k(α_ξ) for k∈(Z/7)^×; α_ξ totally positive (or 0); α_ξ∈N_{L/K}(L^×) for α_ξ>0 (equivalently (α_ξ,−7)_v=+1 at every place v of K, Hasse); 0≤α_ξ≤M²; and a₀:=(7ⁿM)⁻¹Σ_ξα_ξ=1, a_d:=(7ⁿM)⁻¹Σ_ξα_ξζ^{−ξ·d}=0 for d∈{−1,0,1}ⁿ∖{0}, a_d≥0, a_d≤1. Set D_HN(7,n):=max M over HN profiles. The all-n missing lemma is

> **∃ε>0 ∀n≥1: D_HN(7,n) ≤ (θ−ε)ⁿ**  (equivalently lim_n D_HN(7,n)^{1/n}<θ).

Its finite first leaf (the pre-registered n=2 test) is: **∀HN profiles at n=2, M≤10** (D_HN(7,2)≤10).

**Quantifier order.** ∃ε>0 ∀n≥1 ∀(α_ξ)_{ξ∈Z₇ⁿ∖{0}} ∀M: [HN-profile conditions] ⇒ M≤(θ−ε)ⁿ. The finite leaf: ∀α satisfying the n=2 HN conditions: M≤10. (The relaxation is D_pc≤D_HN≤θⁿ: count profiles are HN profiles, and the ordinary Delsarte LP gives the upper bound. D_HN is supermultiplicative by γ_{(ξ,η)}=α_ξβ_η, which I checked, so L_HN=lim D_HN^{1/n} exists.)

**Proof attempt (why it might follow).** The only route I see is local-global thinning of the θ-optimal Delsarte face. At n=2 that face is 28-dimensional (affine; dual support 12 characters), so one can parametrise α_ξ from a 28-dim family. The Hasse condition is purely local: for every inert prime 𝔮 (and all places) ν_𝔮(α_ξ) even; at n=2 there are 8 projective classes. A proof would: (i) write α_ξ(a) on the face, (ii) evaluate the Hilbert symbols (α_ξ,−7)_v on a finite set of places, (iii) show they cannot all be +1, or show a parity obstruction; (iv) hope the n=2 obstruction tensors to all n via D_HN's supermultiplicativity. This is not a proof, only the exact skeleton. The alternative is to prove that HN actually equals D_pc (no cut), which would kill the card.

**Hidden assumption (load-bearing).** That the Hasse-norm admissibility is NOT already implied by Galois covariance + the Delsarte LP face (if it is, D_HN=D_pc and the card dies). That the norm condition is a genuine restriction of code Fourier values: for a code z(ξ)=Σ_a n_aζ^{ξ·a}, α_ξ=|z(ξ)|²=N_{L/K}(z(ξ)), so codes⊆HN—this is proved. Hasse's norm theorem applies because L/K is a quadratic cyclic extension. The ∄-ε uniform decay step is wholly open. **Also: the correct direction is D_pc≤D_HN, not the reverse** (the live memo has it right at lines 13,44,50; a reversed draft is wrong).

**Nearest prior.** phase0 number-theory-deep W5 line 25 (“Hasse–Minkowski … untested”); proof-architect2 W4 README 14–19; phase1 idel-higher; phase2 arithmetic-mechanism; round8 α−2; D_pc literature (D_pc(7,2)=10, D_pc(7,3)∈{33..36}). No prior computation of D_HN.

**Pre-registered falsifier.** n=2, M=11: parametrise the 28-dim Delsarte optimal face, for each sampled/optimised point form α_ξ=Σ_d a_dζ^{ξ·d} and test the local norms (all inert primes |N𝔮|≤10⁴: even valuation) then exact Hilbert symbols at all places. **If one admissible point exists, NT-1 is refuted on the spot.** Also kill D_HN if D_HN(7,2)=11, or if D_HN(7,n)=D_pc(7,n) for n≤3 with no uniform inequality, or if HN is implied by the LP. (The experimenter's checks/_nt1_*.py files appeared at write time; no result yet.) **C5 gate:** D_HN(C₅²)≥5=θ² automatically since count profiles are norms, so a pass at C5 is not evidence for a C7 cut.

### 4.3 FS-1 — Non-monotone polynomial cohomomorphism on the connected spectrum (rank 3, total 22)

**Missing lemma (L-FS-1).** Let Δ(𝒢) be the graph asymptotic spectrum (Vrana) and K:={f(C₇):f∈Δ(𝒢)}. There exist p,q∈ℕ[x] and a finite, valid graph-preorder derivation proving

> ∀f∈Δ(𝒢): p(f(C₇)) ≤ q(f(C₇))

such that, with S:={x≥0:p(x)≤q(x)} and C_θ the connected component of S containing θ: **C_θ∩[0,θ)=∅**.

**Quantifier order.** ∃p ∃q ∃(finite preorder derivation): [∀f∈Δ(𝒢): p(f(C₇))≤q(f(C₇))] ∧ [C_θ∩[0,θ)=∅]. This is an existential over finite syntactic certificates, evaluated by a universal over f. Not ∀p; the existence is the whole content. The implication to Θ=θ: connectedness (Vrana) makes K an interval; θ∈K (Lovász point), K⊆C_θ, so K∩[0,θ)=∅ and min K=Θ (Strassen–Zuiddam), giving Θ=θ.

**Proof attempt (why it might follow).** All earlier certificates are monotone in the scalar x=f(C₇) and thus give a pointwise lower bound; connectedness is the one global device that lets a non-monotone inequality cut. The recorded k=2 “Probe CS-4 Part C” cohomomorphisms give 3.000; lift them to k=4,5,6 by SAT/ILP over the graph-preorder relation, translate each derivation to a scalar p,q∈ℤ[x], root-isolate the component of S at θ. Why it might follow: the graph preorder has genuine polynomial inequalities (e.g. from θ, from α(C₇)=3) not of the form f(C₇)≥a; if a derivation happens to be quadratic and separates [0,θ) from θ, connectedness finishes. No existence proof and no computation yet; this is a search-backed proposal, not a mechanism with a proof.

**Hidden assumption.** (i) Vrana connectedness for the graph asymptotic spectrum (cited as existing), plus continuity of f↦f(C₇); (ii) θ∈K via the Lovász spectral point and Θ=min K (Strassen–Zuiddam); (iii) the *existence* of p,q with the component property — unproved, and the actual missing input; (iv) the cited Wigderson–Zuiddam §9 theorems are for asymptotic rank (max), not graph Shannon capacity (min) — the argument above uses only connectedness, so a separate min-side theorem is not needed, but this must be written; (v) a sound graph-preorder proof must actually be available for the p,q.

**Nearest prior.** Vrana 2021 connectedness; Vrana–Zuiddam arXiv:2611.34664 §7.1; Wigderson–Zuiddam survey §9 Thms 9.2–9.3; stage37/new_processes §6.1, reverse_engineering Process IV; lit_scout README line 173 (“no C₇ instance”); the checkpoint file has no C7 instance.

**Pre-registered falsifier.** Run the degree≤6 SAT/ILP lift. Pre-register: (i) if every sound candidate (p,q) has C_θ∩[0,θ)≠∅ (must contain the known corridor lower endpoint 3.25884075 if it is in K), the candidate fails; (ii) if the exhaustive sound search finds no (p,q) with the separating property at degree≤6, the finite programme is demoted; (iii) if the min-side statement is proven equivalent to a spectral point (Face I), the route adds no new type; (iv) any produced p,q falsified by a valid f∈Δ with p(f)>q(f) is invalid. The first concrete check is recovering the k=2 Probe CS-4 polynomials and verifying them on the known spectrum.

### 4.4 FP-2 — Quenched second concavity in β: Φ_n(s) ≥ E_q[a] (rank 4, total 22, after correction)

**Missing lemma (L-FP-2).** Fix n≥1, s∈[u₁,.60], u₁=1/(2cos(π/7))=.554958132. Let p∈Δ be a KKT minimiser of m_n(s)=min_{p∈Δ}pᵀW_s^{⊗n}p, W_s=I+sA(C₇); q_{xy}=p_xp_yW_s(x,y)/m_n(s), a(x,y)=# coordinates adjacent, E=E_q[a], h(x)=E_q[a|X=x], and let Φ_n(s) be the Phase-5 envelope quantity: (log m_n)″(s)=−Φ_n(s)/s², equivalently Φ_n=2⟨u,(K|_T)^{−1}u⟩−(Var_q(a)−E) (lc-proof §3). Then

> **∀n≥1 ∀s∈[u₁,.60] ∀p∈argmin (indeed every KKT point): Φ_n(s) ≥ E_q[a] = nΛ_n(s).**

Equivalently g_n(β):=log m_n(e^{−β}) satisfies g_n″(β)≤0 on [log(1/.60),log(1/u₁)].

**Quantifier order.** ∀n ∀s∈[u₁,.60] ∀p (KKT): Φ_n(s;p)≥E_q[a]. This is a universal over the minimiser set, not ∃; the threshold is fixed by n,s. (The memo stated the weaker, wrong Φ_n≥Λ_n=E/n; the correct threshold is nΛ_n=E.)

**Proof attempt (why it might follow).** Let L(s)=log m_n(s), E(s)=sL′(s). Then the lemma is exactly (sL′)′(s)≤0 (since Φ=−s²L″). Differentiate the KKT system twice in s: the derivative E′(s) is a quadratic form in the response of p_s; a proof needs its sign. A direct sign-definite calculation is not available; the spectral identity Φ=Θ+2Σ_jc_j²(1/λ_j−1) only makes it stronger than LC (Φ≥E≥? not implied by Θ≥0). Possible route: show p_s is monotone in likelihood-ratio order in s (log-supermodular W_s) so E(s) is decreasing; this would be exactly an FKG-type statement that FP-3 showed fails pointwise. The annealed Prékopa–Leindler lift is dead at n=1 (FS-2). No proof engine; the inequality is a genuine strengthening, not a consequence of LC.

**Hidden assumption.** (i) Φ_n is defined: K|_T invertible and a differentiable branch (at s=u₁ the minimiser is singular/non-unique; use a limit or exclude u₁); (ii) the inequality is asserted for all KKT points, not just global minimisers — this is stronger and unverified; (iii) the equilibrium uses the KKT condition (a purely marginal argument can fail: field-analysis §3.1 C₁ witness −.24); (iv) the exact scaling correction above; (v) a pass at 10 points is numerical only.

**Nearest prior.** phase5/lc-proof §1–3 (envelope identity, Φ, Θ), lc-proof §4.7; PHASE5_SYNTHESIS; R30-1 Stage 30 beat2; m1-lc; field-probability §FP-2; no archive hit for concavity in log s / quenched cgf (per the seat memo).

**Pre-registered falsifier.** (a) Already checked (corrected): all 10 listed points satisfy Φ>E; correct margins: n=1 .56/.58/.60 = .0375/.0555/.0750; n=2 u1/.56/.58/.60 = 2.067/2.675/.745/1.013; n=5 dir1/sparse/product = 1.694/2.648/2.101 (smallest .0375). (b) **T-04 (post-write):** the lead independently rebuilt K at the n=3 33-code .60 point: Φ₃=3.179799649, E=.433376298, Θ=.097197620, ⟨u,K⁻¹u⟩=1.691097595, six λ=1 components; margin 2.746423 → pass. (c) Next untested: the same n=3 .62 branch (not tabulated). If Φ<E at ANY KKT point, FP-2 is dead. (d) Also test all saved n≤5 KKT points. (e) If Φ≥E is shown equivalent to LC or to a tautology, it is not a new lemma.

### 4.5 AG-1 — Level-3 type-limit SDP (rank 5, total 22)

**Missing lemma (L-AG-1).** Let Las_t(C₇ⁿ) be the level-t Lasserre (degree-t SOS) upper bound on α(C₇ⁿ) and L_t:=lim_n Las_t(C₇ⁿ)^{1/n} (exists: ⊠-supermultiplicative). The missing lemma is **L₃<θ**, i.e.

> **∃ε>0 ∃N ∀n≥N: Las₃(C₇ⁿ) ≤ (θ−ε)ⁿ.**

Its n-uniform (type-limit) form, from AG-1/Step-23 R2: after averaging over the wreath product, a level-3 moment sequence is indexed by 25 pair types and 172 triple types (B_n=Z₂≀S_n orbits of (Z₇ⁿ)³); the type-limit SDP is the n-independent system in those variables. The missing lemma is that this system has value <θ (equivalently β₃:=lim_n(max over S_n-invariant degree-3 pseudoexpectations)^{1/n}<θ).

**Quantifier order.** ∃ε>0 ∃N ∀n≥N: Las₃(C₇ⁿ)≤(θ−ε)ⁿ. **Calibration correction (conjecturer CJ-2):** the n=2 type-collapsed level-3 value is already known, Las₃(C₇²)∈[10,10.000025]≈α₂ (τ(2)=3; averaging is lossless), so the live first test is **n=3**.

**Proof attempt (why it might follow).** Symmetrise (averaging is valid because the Lasserre SDP is convex) to the type algebra. The n=2 type-collapsed value is already recorded as α₂ (Las₃(C₇²)∈[10,10.000025], τ(2)=3) and is not a new test. The live test is n=3: first the pair-type-only LP must return θ³=36.517283 (calibration; C5 returns 5), then add the 3-point flag block (172 triple types). If the n=3 value is <θ³ (ideally =33), extract an SOS certificate and use the type structure constants to lift it uniformly in n. Why it might follow: level 1 is θ-tight (Delsarte) and level 2 is known >θ (L₂≥3.27208497 unconditional), so the level-3 3-point block is the first PSD block not implied by pair data, and the n²-scaled deficit is increasing (L∞ is a conjecture). Nothing is proved; no certificate is known.

**Hidden assumption.** (i) the type-limit reduction is faithful (convex averaging gives this); (ii) 172+25 types enough (they should be, as orbits); (iii) the level-3 optimum is strictly below θ — this is not implied by L₂<θ and contradicts the general expectation Conj L∞; (iv) the limit exists and the type structure constants really are n-independent (they are, by the partition/Schur–Weyl basis); (v) no over-claim: finite n=2 values never decide an all-n limit (S41-1).

**Nearest prior.** Step-23 representation_theorist R2 (README 42–51; no computation); theta-rank README 11–15,38–65; A41-1; Q-ψ (pair-type); FTC-1 is the proof-complexity/all-T version of the same type algebra (merge them, do not double-count).

**Pre-registered falsifier.** (a) Calibration: pair-type-only LP at n=3 must give θ³=36.517283 and C5 must give 5; otherwise the reduction is wrong. (b) If the n=3 level-3 type SDP equals θ³ and its dual is supported only on pair types (the 3-point block adds no cut), demote this finite-level branch (the n=2 value 10=α₂ is already known and is NOT a new drop). (c) **Kill if an all-n degree-3 pseudoexpectation with value θ^n e^{o(n)} exists (proves L₃=θ), or if Conj L∞ is proved.** (d) Degree-3 SOS certificate value ≥θ^n likewise kills L₃<θ.

---

## 5. Next tier — missing lemmas in one line (orders 6–15)

| ord | id | exact missing lemma | pre-registered falsifier |
|---:|---|---|---|
| 6 | FC-1 | No sequence of independent S_n⊆Z₇ⁿ with card(S_n)=θ^{n−o(1)} and D_n:=(7ⁿ·card(S_n))⁻¹Σ_{k∈K_n∖{0}} abs(Ŝ_n(k))²→0 (K_n={0,±1,±2}ⁿ); equivalently no Rao-type bound c^n>θⁿ for K-flat sets. | n=3 exact-K-flat SAT (sizes 7,14,21,28; n=2 has none); or D_n→0 along a θ-rate sequence. |
| 7 | AG-2 | liminf_n Φ_Box(C₇ⁿ)^{1/n}<θ, Φ_Box=1+r₊ (PSD sign-rank); need a secant/catalecticant rank lower bound. | settle Φ_Box(C₇²)∈{10,11}; n=3 rank 37; C5 must not be over-killed. |
| 8 | FTC-2 | ∃ fixed r: lim_n cg_r(C₇ⁿ)^{1/n}<θ (r-th Chvátal–Gomory closure); needs a ⊠-composition law for cg_r. | n=2, rank-1 CG closure LP; if =θ²=11.006915699 no drop; C5 must be 5. |
| 9 | AG-3 | inf_k ε_k>0, ε_k:=max{c: uniform+cT_k∈P_k}, T_k=Σ_{i<j}cos(3(θ_i−θ_j)); gives a nonuniform exchangeable θ-design (no bound). | k=2 radius SDP; C5 gives c₂=0; ε₂=0 or ε_k→0 kills. |
| 10 | FTC-1 | L_T=θ for all fixed T via rational symmetric SOS ‘stories’ (or find T with L_T<θ). | T=2 type-symmetric level-2 calibration must reproduce 10.00102–10.01098 / 33.96868–34.02903; if no forcing story, demote. |
| 11 | NT-3 | L_pc<θ (or =θ); L_pc=lim D_pc(7,n)^{1/n}; exact next object D_pc(7,3)∈{33..36}. | CP-SAT D_pc(7,3); if 36 the n=3 tooth is gone; an attaining profile kills. |
| 12 | CAR-2 | ∃d≤5, q≥0: max_{a∈LP}⟨K(q),a⟩<θ^dΔ(q) (unrestricted θ-ceiling counterexample). | d=2/3 symmetry-broken QP; expected no violation. |
| 13 | CAR-1 | ∃t: L_t<θ; else Conj L∞ (L_t=θ all t). | τ(3) (blocked 15,444²) / all-n pseudo-moment family. |
| 14 | FP-1′ | the LC identity alone: Θ_n=2Var_p(h)−(Var−E)≥0 all n; no new lemma beyond LC. | any point with Θ_n<0; none known. |
| 15 | TC-3 | amplification η_n≥(θ−ε)ⁿ (lower bound only → can prove Θ=θ, not Θ<θ). | ABZ ψ(C₇²)≠6; if ψ stays at (7/3)ⁿ scale, demote. |

Remaining orders 16–20: FI-3 (weighted-type Marton gap; no all-n arrow), TC-2 (FH index of Ind; no inequality), FS-3/FC-4 (S-adic/Bratteli construction; no bound), CAR-3 (SDPI inequality never written; collision version tautological).

## 6. No-go context (unscored, checked only for consistency)

- **FP-3** conditional negative dependence / real-rootedness — refuted (CNA at n=5 sparse500: EVar 1.10739>E .97540; 12/20 conditional pgfs non-real at n=2,.60).
- **FI-1 / KILL-1 / CAR-4 (MH-1)** — vacuous, T-01 proof in §1.1; MH-2's defect sweep also dies (dist(uniform,P_k)=0).
- **FS-2** annealed Prékopa–Leindler — dead at n=1 (tangent Hessian −2.07…−2.35; negative eigenvector tangent to simplex).
- **NT-2** height/norm gap — proved no-go (Liouville 38.457⁻ⁿ vs θⁿ−α_n=o(θⁿ); 3.649 vs 1.199 exponent).
- **FC-2** autocorrelation moment inequalities — do not cut the n=2,3 Delsarte type-LP (θ², θ³ unchanged); **FC-3** all 127 type-union Turán inequalities at n=2 — only the tautological ω=α₂ moves it to 10.
- **TC-1** Borel-equivariant cohomology Krull dimension = linear-code dimension k_n (lower-bound side; no upper bound); **TC-4** Lefschetz character is virtual, not a spectral object.
- **FTC-3** communication-complexity rectangle family all ≥3.5; none give a multiplicative upper bound <θ.
- **Arikan list bound** screened: k-uniform hypothesis fails; at k=1 it is only the Shannon 3.5 bound. **CSB** (part of FP-1) refuted by T-02 (§1.2).
- All other screened lanes (Delsarte LP, θ/θ′, Q-ψ, fixed-level Lasserre, tracial NC, mixed-LM, bias, SDPI, arithmetic Smith/valuation, topology, etc.) are in WALL_AUTOPSY and are not re-opened here without a named assumption.

## 7. Calibration-gate checklist for the top 5 (detailed)

| top card | C5 gate | G27 gate | W32.3 | G0 / A38-3 |
|---|---|---|---|---|
| FI-4 | no C5 claim; only C₇^n inequality; any generalisation must respect Θ(C5)=√5 (attained) | no claim; must be re-checked only if universalised | no Φ | T-03 uses exact 0-conflict 33-code (support 66), not a ghost |
| NT-1 | D_HN(C₅²)≥5=θ² automatically (count profiles are norms); no over-kill | n/a (ζ₇-specific) | no Φ | no numeric witness |
| FS-1 | natural negative control: a valid polynomial cohomomorphism must not prove Θ(C5)<θ; any that does is unsound | G27 (7<9) is the positive control, must stay valid | no Φ | proof-level only |
| FP-2 | C7-specific inequality; no universal all-n bound | n/a | no Φ | tested only on exact minimisers, no ghost |
| AG-1 | must give 5 at n=2 level 3; pair-LP calibration θ²=11.006916 | must stay ≥7 (and level-2 value 9 at n=1) | no Φ | no numeric witness |

All 20 scored entries: **no card asserts an all-graph all-n numeric bound <θ**, so none triggers G1/G27/W32.3. None uses a flat random ghost. This is a check, not a claim that a future bound would pass.

## 8. Adversarial / fusion notes (all 11 memos read)

- **Adversarial — field-probability FP-2 (new error):** the factor-n slip in the Φ_n≥Λ_n equivalence (§1.5). After correcting it to Φ_n≥E_q[a], the conclusion survives. Any quote of FP-2 must use the corrected threshold; the 10-point margin is n times smaller than the memo's. Also **adversarial — FP-1**: T-02 removes CSB; only the identity survives.
- **Adversarial — field-number-theory NT-1 order:** the live memo has D_pc≤D_HN at 13,44,50 and I found no reversal; the inclusion is justified because a count profile is an HN profile. I also verified D_HN supermultiplicativity; the card's C5 control is automatic and not evidence.
- **Fusion — field-combinatorics FC-1 × field-number-theory NT-1:** at the exact K-flat locus α_ξ=0 for ξ∈K_n∖0, and 0 is a norm; hence HN is automatically satisfied there (field-combinatorics line 149). NT-1 cannot cut an exact K-flat design; conversely FC-1 says an approach via exact design may have to leave the HN locus. Run independently.
- **Fusion — field-algebraic-geometry AG-1 × field-tcs-optimization FTC-1:** same type algebra. AG-1 is the n=2/3 computational face (172 triple types); FTC-1 is the all-T symmetric-SOS ‘story’ proof of the same θ-ceiling. Merge them into one programme; do not double-count.
- **Fusion — FI-4 × AG-1:** FI-4 is the all-n overlapping-block entropy inequality; T-03's three pair blocks are the n=3 fractional cover. The dual of a level-3 type SDP might supply the weighted-theta Hölder input (L-FI-4w). No proof; record as one block-moment programme.
- **Adversarial — field-analysis FS-1:** the connectedness argument is valid only after the existence of (p,q); the existence is the whole lemma. Wigderson–Zuiddam §9 is the asymptotic-rank (max) side; the reduction here needs only Vrana connectedness, but the min-side statement must be written. No C7 instance yet.
- **Adversarial — field-analysis §3.1 C₁ witness vs LC/FP-2:** C₁=−.24 at n=2,s=.5 for a symmetric joint q proves no purely marginal argument can give Θ_n≥0; any proof of FP-2 must use KKT complementarity. This blocks the ‘no-KKT’ hope (FS-2).
- **Adversarial — field-topology TC-3 / TC-2:** connectivity/indices are lower-bound or object-only; they can at most prove Θ=θ, not Θ<θ. **AG-2/FTC-2:** the finite n=2 beats are not asymptotic; no composition law. **FC-1:** K-flatness is an exact equality condition only, since R0 gives D_n≤δ_n/(λ₀^{n−1}λ₂).
- **Fusion — field-information FI-1 (MH-1) and the rest:** the iid uniform θ-design kills any block-local local-limit obstruction; any future consistency condition must be nonlocal. The collision-probability inequality (fresh-eyes-a #10) is, via Motzkin–Straus, exactly the target α_n≤θⁿ (field-combinatorics §5), not an independent lemma.

## 9. Uncertainty / reproducibility

- I did not rerun the T-01 SDPs; I re-derived the proof (diagonal X) and read the recorded JSON. I did run the calibration selftest on wick CPU: `cd /home/callard/shannon && CUDA_VISIBLE_DEVICES="" .venv/bin/python -B scripts/calibration_suite.py --selftest` → PASS (numbers in §1.6).
- I did re-run the T-02 arithmetic independently on wick from the saved minimisers (values match to all quoted digits); I verified T-03's arithmetic. No new SDP was run for this memo.
- I did not run the NT-1 n=2 test; the experimenter's checks/_nt1_*.py scripts were appearing at write time and had no output. I did not run the n=4 FI-4 falsifier.
- I could not confirm the lead's statement that NT-1 has D_HN≤D_pc somewhere: the live file has only the correct order. If a stale draft had the reversal, it should be corrected. I found no `field-history-wildcard.md` in seats/; if it arrives after this memo, it must be scored separately.
- Errors I made/recorded: my first file assembly hit a JS `export` syntax error (no content effect); otherwise all claims are as quoted. No ledgers edited.
- No claim in this memo is a new theorem; all tags remain those of the seat memos (Idea/Conjecture/Numerical) except the corrected statements marked proved.

## Appendix A — Legacy fresh-eyes cards (36), disposition only (not field-scout cards; not scored)

**fresh-eyes-a:** #1 box-free linear codes → linear-code lane (cap 7^{3/5}=Conjecture L); #2 Fourier-sparse box kernel → uncertainty/Delsarte strength-blind; #3 multiplicative strengthened relaxation → no instance (AG-1/AG-2 are realisations); #4 symmetry-reduced SOS → CAR-1/AG-1; #5 stability of θ proof → no quantified lemma; #6 torus lattice packing → B1; #7 Markov greedy → lower-bound only; #8 hard-core cavity/1RSB → closed (field-probability §3); #9 sofic/Perron → corrected scope, see FC-4/FS-3; #10 collision probability → tautology (Motzkin–Straus); #11 stationary zero-error source → uniform^k local limit (T-01) blocks it; #12 adaptive covering-array columns → construction; #13 amalgamate unequal blocks → construction; #14 polynomial/slice-rank → closed H_f=3.5; #15 round orthonormal representation → equality route only; #16 noncommutative independence SDP → tracial NC lane, no all-n bound; #17 number-field unit codes → killed (Stage39 T3-2); #18 dual without explicit family → CAR-1 / Conj L∞.

**fresh-eyes-b:** #1 torus cube packing → same as A6; #2 brick-wall phase → lower-bound; #3 cyclotomic quotient/norm → NT-1; #4 linear subgroup → closed; #5 symmetry-reduced Lasserre → CAR-1/AG-1; #6 matrix-product theta → no composition law; #7 independence-polynomial zeros → Lee–Yang closed; #8 hidden-state Markov entropy → uniform^k kills; #9 renormalization fixed point → no lemma; #10 pushdown grammar → FC-4; #11 non-Perron → corrected scope H6; #12 Bratteli → FC-4; #13 challenge/feedback → feedback capacity 3.5>θ; #14 affine-mixture rounding → no; #15 orthonormal tensor rounding → A15 duplicate; #16 non-product fractional clique cover → Delsarte LP = θⁿ; #17 slice-profile max-plus → no; #18 polynomial P over F7 → no.

---

**Bottom line for the lead.** Promote FI-4, NT-1, FS-1, FP-2 (corrected), AG-1; correct the FP-2 scaling in any quote; fix the NT-1 direction statement in record; record T-03; retire FP-1 → FP-1′; do not re-admit MH-1/CAR-4. No bound moved.