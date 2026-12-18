# OPERATION C₇ CRASH — Phase 2 · seat `fresh-eyes2` (task-54)

**Seat:** fresh-eyes2 · 2026-12-16 · anchor origin/main `01cd173` · wick CPU only · no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase2/fresh-eyes2/README.md`
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Read.** Phase A: CHARTER, PHASE2_BRIEF, SEED + problem statement only. Phase B: PHASE0/1_SYNTHESIS, phase0/{fresh-eyes-generalist, proof-architect2, red-team}, phase1/{bias-sdp, itgap-proof, rigidity-bound, idel-higher}, ledgers; Phase-2 memos **proof-architect3** and **rigidity-mechanism** (the only two written at write time; fusion in §6) plus scratch probes of bias/entropy/arithmetic seats.
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. **Files:** this README; scratch scripts `/tmp/fe2_*.py` (§8).

## 0. One screen

1. **Phase A first-principles result [Proved].** No finite n can attain θ: θ³+7θ²−49θ+49=0 with conjugates 1.2741, −11.5918; if θ^k∈Z, all conjugates would have modulus θ, contradiction. So θ^n∉Z and α_n<θ^n for every n. **Θ=θ is necessarily an infinite-limit phenomenon** (contrast C₅: α(C₅²)=5=θ² is attained at n=2). A finite witness can only prove Θ<θ.
2. **New numerics (§3.1): support-conditional θ-SDP.** All 980 d=2 optima have a top character ℓ whose level-support {ℓ·x:x∈C} is a **cyclic interval of length 3 or 4** in Z₇ (588 length-3, 392 length-4; 14 masks = all 7+7 cyclic intervals; all top chars in the single D₇≀S₂ orbit of (1,3)). θ restricted to that union of levels = **10.441033**, beating bias-conditioned 10.53544 (orbit (1,3)) / 10.68493 (all-orbit) and < θ²=11.00692. Imposing the exact level counts (profile-conditional SDP) adds nothing: all 140 (ℓ,profile) pairs give 10.441033. At d=3 the chiral 33-code's support-conditional θ is **36.080747** (196 vertices) < θ³=36.517283 and < bias-conditioned 36.2405.
3. **But support condensation is not an all-n statement [Refuted].** The d=3 low-bias 33-code (M_all=.54596, bias-mechanism SA witness) has top support **5**; the d=5 367-code has top support **6** (ℓ=(0,3,1,6,6), profile [0,4,53,126,122,59,3], bias .6649). Only *bias magnitude* survives — and it dies as a separator at d=3 (proof-architect3).
4. **The IT-GAP molecule is biased (§3.3).** p*₂(s) has top Fourier coefficient .591009 at s=u₁ in the same (1,3)-orbit as all 980 optima, rising to .638763 at s=.60 and .654700 at s=.62; p*₁ has .554958 at character 3. The 'order parameter' is already present in the 49-vector molecule.
5. **Synthesis (§2).** The one untried composition I rate is conditional (bias/support) constraints × Lasserre-2 (Card F2): the two almost-tight relaxations have never been intersected.
6. **Cards (§4).** F1 conditioned-θ ladder (honest kill: support fails at d=3); F2 conditional Lasserre-2 [Idea, unrun].
7. **Fusion/attack (§6).** Accept proof-architect3's M_all-multiplicativity correction and its d=3 killing of the bias separator; add two attacks: θ-face attraction (R-1) is not support contraction (support grows), and bias-conditioned IT-GAP has no all-n bias lower bound at d=3.
8. **No corridor move.**

## 1. Phase A (pre-reading) — naive questions first, agenda second

Phase A read CHARTER + PHASE2_BRIEF + SEED only. Questions, in order:
- (N1) *Is there a finite n with α_n=θⁿ?* **No** — §0.1 [Proved]. This is the most load-bearing naive fact: it forbids 'capacity attained' and forces any Θ=θ proof to be an infinite construction.
- (N2) *Is the optimum a product?* No: α₂=10>3². *Additively decomposable?* 588/980 at d=2, no lift (record).
- (N3) *Is one character enough?* Measured in §3: a single-character statistic strictly cuts θ but leaves a gap (10.441 vs α₂=10). Not sufficient.
- (N4) *Compression/shifting?* (Phase-0 FE-6) untested in the record; not pursued here.
- (N5) *Lattice / geometry of numbers?* L∞ cube packing in (R/3.5Z)ⁿ; lattice packings saturate ~3.21 ≪ 3.2588.
- (N6) *Duality with C̄₇?* θ(C̄₇)=7/θ; W32.3 window (2.1099, √5]; no new point.
- (N7) *Finite-state transfer/DP?* NonPerronBarrier: fixed bounded state cannot reach θ.
- (N8) *Entropy/CS gap?* R30-1 exact; entropy–energy inequality tautological; LC/interval missing.
- (N9) *Is the answer a non-algebraic limit?* Conjecturer 40% there; no handle.
- (N10) *What would make this easy?* §5.
- (N11) *Is the top-character level profile a short object?* Main new probe of this seat (§3).
- (N12) *Does the n=2 IT-GAP minimiser look like an optimum?* Yes in bias orbit (§3.3).

## 2. Synthesis matrix and untried compositions

| method | supplies | missing amplifier / closure |
|---|---|---|
| bias (all-character) | d=2 cuts 10.535 (orbit (1,3)), 10.685 all-orbit; d=3 orbit-only 36.2405; M_all max-multiplicative ⇒ Θ_δ Fekete | BU_δ (all-n cap) + BD_δ (rate→θ dichotomy); BD_δ contradicted at d=3 (33-code .546) |
| θ-SDP / SOS | θ^n (exact, tautological ceiling) | none: type-averaged ceiling θ-tight d≤4 |
| DNN / copositive | θ^n (CT-A all d,k) | must leave the DNN cone |
| entropy-gap / coupling | R30-1 identity ∀n; Δ_n(s); Λ_n(s) | LC (log-concavity) or interval/integrated IT-GAP |
| IDel / count-vector | D_pc(7,2)=10; D_int(7,3)∈{35,36}; L_ID exists | all-n integer inequality L_ID<θ |
| θ-rank | AG-1 ∀-bookkeeping | TR-A (uniform degree) or TR-B (L_T<θ) |
| homology / Hodge | χ, Betti, Lefschetz | no bound |
| representation theory | orbit reductions; character-conditional relaxation | every symmetric relaxation θ-tight |
| number theory | Galois norm lower bound; cyclotomic count vectors | exponential weakness θ^{−O(n)} |
| physics / stat-mech | (Λ, bias) order parameter; freezing s_c≈.60 | no proof |
| flag algebra / local limits | E5 block-Marton local limits [Proved] | localization of bias; β_k→1 likely |

**Untried compositions (ranked):**
- **U1 [Idea] Conditional Lasserre-2 × bias/support conditioning** (= Card F2). Bias-conditioned θ (level 1) is almost tight at d=2 (10.535→10); Lasserre-2 almost tight (10.0128→10); nobody intersected them. Cheap at n=2 (49 vars), then n=3 (ILas₂(C7³)∈{33,34}; Las₂(C7³)^{1/3}≤3.2514).
- **U2 [Numerical, this seat] Support-conditional θ on cylinder subgraphs** (§3.1): 10.441033 / 36.080747. Profile adds nothing beyond support — the θ-SDP sees only the support mask.
- **U3 [Idea] Bias × IT-GAP.** IT-GAP minimisers are biased (.591, same orbit as optima; §3.3); a bias-conditioned entropy-gap bound (Δ_n≥c only on {M_all≥δ}) is untried; n=2 is a 49-var problem (proof-architect3 F1).
- **U4 [Idea→Refuted] Profile-conditional structural dichotomy**: 'near-extremal ⇒ some character has short level-support'. Support 5 at d=3, 6 at d=5 kills it.
- **U5 [Idea] count-vector = bias profile.** N̂(ξ)=|z(ξ)|² is squared Fourier bias, so D_pc is a bias-profile *integer* relaxation; 'bias × arithmetic' is not a fusion (follows from definitions; no archive hit).
- **U6 [Proved] 'no finite attainment' as a screen**: candidates must be infinite-limit mechanisms; finite witnesses can only give Θ<θ.

## 3. New numerics (this seat)

### 3.1 Support-conditional θ-SDP at d=2 = 10.441033 [Numerical]

For independent C⊂C₇², pick a top character ℓ (max |Ŝ(ℓ)|), n_a=|{x∈C:ℓ·x=a}|, A={a:n_a>0}.
Over the **980 optima**: (i) top ℓ is always in the D₇≀S₂ orbit of (1,3) (raw sorted types (1,3):490, (3,6):245, (1,4):245 — one orbit); (ii) A is always a **cyclic interval of length 3 or 4** (588 length-3, 392 length-4; the 14 masks are exactly the 7+7 cyclic intervals); (iii) the 4 distinct (ℓ,A) classes mod Aut(C₇²) give the same induced-subgraph θ.
If diag X is supported on A, rows outside A vanish, so the θ-SDP equals θ(C₇²[ℓ⁻¹(A)]) — the θ of the union of |A| parallel lines (28 vertices).
**Value: 10.441033** (CLARABEL; all four classes identical) < θ²=11.0069157. Compare bias-conditioned 10.53544 (orbit (1,3)) / 10.68493 (all orbits); α₂=10 — residual gap .441.
**Profile conditioning adds nothing:** impose X_xx≤n_a/10 for the actual counts; all 140 (ℓ,profile) pairs from the 980 codes give the same 10.441033.
At d=3: chiral 33-code has top ℓ=(1,1,3), profile [0,7,12,11,3,0,0], |A|=4; support-conditional θ (196 vertices, 1274 edges) = **36.080747** (CLARABEL optimal, 230 s) < θ³=36.517283 and < bias-conditioned 36.2405.
**Reading:** the level-support mask is a cheaper, stronger conditional statistic than |p̂|; neither closes the gap (10.441 vs 10; 36.081 vs 33).

### 3.2 Support condensation fails at d=3 and d=5 [Refuted as an all-n dichotomy]

- d=3 chiral 33-code support 4; d=3 bias-SA low-bias 33-code (M_all=.54596, bias-mechanism `min_0`) has top ℓ=(3,6,6), profile [4,8,11,6,4,0,0], **support 5**; d=3 max-bias 33-code (M_all=.76573) support 4, ℓ=(1,1,3), profile [2,12,14,5,0,0,0].
- d=5 367-code: top ℓ=(0,3,1,6,6), profile [0,4,53,126,122,59,3], **support 6**, bias .6649.
- d=2: support 3–4 for all 980. So s≤4 fails at d=3; no bounded-support normal form.
- Survives: bias magnitude .56–.77 for d≤7 (but d=3 33-code .546 ⇒ no clean constant lower bound); top-orbit *type* is not stable either (rigidity-mechanism §2.2: (3,1)→(1,1,3)→(1,1,1,3)→(3,0⁵)→(3,1,0⁵)).

### 3.3 The IT-GAP minimiser is biased in the optima's orbit [Numerical; entropy-mechanism probe]

p*₂(s) from `phase1/itgap-proof/minimizers_grid.npz`: max_{ℓ≠0}|p̂(ℓ)| = **.591009** at s=u₁, **.638763** at s=.60, **.654700** at s=.62; argmax orbit is (1,3) — the same orbit as all 980 optima. p*₁(u₁) bias .554958 at character 3. p*₃=p₁⊗p₂ and p*₄=p₂⊗p₂ have bias .591009 (two-coordinate-block marginal is the max).
**Reading:** the 'magnetic moment' is not an integrality artefact — the entropy-gap molecule carries it; the two surviving programmes look at the same orbit. (Numerical orbit coincidence; not a theorem.)

### 3.4 No finite attainment [Proved]

θ³+7θ²−49θ+49=0; conjugates 1.2741, −11.5918. If θ^k=m∈Z then every conjugate would be a root of x^k−m, hence modulus θ; but |−11.5918|≠θ. So θ^n∉Z, α_n<θ^n. Contrast C₅: θ²=5=α(C₅²) attained at n=2. (Verified polynomial/roots numerically; degree-3 minimal polynomial from the record.)

## 4. Mechanism cards

### F1 — Conditioned-θ ladder with a support-dichotomy [Idea; all-n dichotomy Refuted]
**Exact claim.** ∃s,ε,η>0: (i) every independent C⊂C₇ⁿ with |C|≥(θ−ε)ⁿ has a character ℓ with |supp n(ℓ)|≤s; (ii) ∀n∀ℓ∀A⊂Z₇, |A|≤s: θ(C₇ⁿ[ℓ⁻¹(A)])≤(θ−η)ⁿ. Then Θ<θ.
**Quantifiers.** ∀n∀C; ∃s,ε,η; limit over n.
**Old no-go broken.** (a) 'only a spectral point or an n-uniform SDP can prove Θ<θ' (A8); (b) the type-averaged θ-ceiling — a symmetry-broken conditional θ-SDP is outside the type-LP family; (c) the θ-face affine hull — one character's level mask is sharper than any type-averaged statistic.
**Why a mechanism (not an invariant).** It splits the proof into a structural dichotomy (a ∀n statement about where near-extremals live in the dual) plus a finite list of conditional θ values (explicit induced-subgraph numbers). The first is the amplifier. This is the two-obligation lemma with σ(C)=min_ℓ|supp n(ℓ)|.
**Nearest prior.** bias-conditioned θ-SDP; Bragg/AMR; hyperplane/slice counting; Q-ψ type-LP; θ-ceiling. No archive hit for support-mask conditioning.
**Path to Θ.** Above; conditional subgraphs are cylinders of codimension ≤s.
**First test (executed).** d=2: 10.441033<θ²; d=3 chiral support: 36.080747<θ³; both beat bias conditioning.
**Kill criterion — met.** d=3 33-code support 5; d=5 367-code support 6. **Exact claim (i) is [Refuted].** Residue: the conditional numbers are a cheap certificate generator (d=2 gap .441 vs .535 bias; d=3 gap .17). Live follow-up: support profile of *near*-extremal (not only exact-optimum) codes — unknown.

### F2 — Conditional Lasserre-2 [Idea; first test unrun]
**Exact claim (target).** Add the linear diagonal constraint |p̂(ℓ)|≥δ (or support⊂A) to the degree-2 Lasserre SDP for C₇ⁿ. If the value equals α(C₇ⁿ) for all n (δ=.7115 at d=2; .7077 at d=3), define L₂^bias:=lim_n (value)^{1/n}; L₂^bias<θ plus the conditional θ-rank dichotomy would close Θ<θ.
**Old no-go broken.** The Lasserre ceiling L_T=θ concerns type-averaged Lasserre (averaging destroys the bias condition). Bias-conditioned level-1 cuts θ at d=2 and at the observed orbit d=3; level-2 alone is 10.0128 at d=2 (θ²=11.0069) and ILas₂(C7³)∈{33,34} (Las₂(C7³)^{1/3}≤3.2514). Neither alone reaches α at d=2: the conjunction is untried.
**Why a mechanism.** Two almost-tight relaxations are complementary (10.535, 10.0128, α=10). If the conjunction is exact at d=2,3 one gets a conditional θ-rank theorem (τ_bias(n)≤2 i.o. ⇒ Θ=L₂^bias) — a new D-schema with an added non-symmetric statistic.
**Nearest prior.** bias-sdp BC_diag; rigidity-bound level-2 Lasserre; θ-rank/AG-1; Q-ψ.
**Path.** conditional Lasserre (Las_T + bias) → D-schema → Θ.
**First test.** n=2: solve Las₂ + BC_diag((1,3),.7115): is the value 10? n=3: Las₂+bias →33? [not computed here — lead: no more computations].
**Kill criterion.** level-2+bias still >10 at d=2, or >33 at d=3.
**Also untried (U3, one line):** bias-conditioned IT-GAP Δ_n≥c on {M_all≥δ}; n=2 is 49-var.

## 5. What would make this easy? (the naive answer)

1. **Attained finite value** — impossible for Θ=θ (§3.4); a finite gadget can only prove a value <θ.
2. **A product law** — false; truth: M_all max-multiplicative, α supermultiplicative, no submultiplicative upper.
3. **A one-character structure theorem** — dead (§3.1): best conditional θ at d=2 is 10.441>10.
4. **'All near-extremals are biased' (BDC)** — fails d=3 (33-code .546) and d=5 (support 6).
5. **A finite-state potential / DP** — NonPerronBarrier.
6. **Compactness proof of Θ=θ** — needs an explicit approximating sequence; no construction engine (r6_branchA).
7. So *the* easy theorem, if it exists, is an **all-n amplifier** (LC, uniform degree, all-n integer inequality, or a new spectral point); everything else is bookkeeping.

## 6. Fusion / adversarial attack (read: proof-architect3, rigidity-mechanism)

**Agreements.** (i) Accept proof-architect3's correction: M_all(C×D)=max(M_all(C),M_all(D)); the Phase-1 'powers become unbiased' sentence is false — do not use it. (ii) Their d=3 killing of the bias separator matches my probe: θ-face max bias at d=3 (.7435–.7534) exceeds the chiral 33-code .7077; the two 33-code witnesses .54596/.76573 have top supports 5 and 4. (iii) PA3's C2 (IT-GAP+LC) is the only lane with an exact all-n identity + proved implication; agree it is closest to a proof.
**Attack on R-1 (θ-face attraction).** D/δ decreasing across d is confounded by δ (PA3's point); my support data add: if θ-face attraction were a support-contraction phenomenon, top-character support would shrink with n; it grows (4→5 at d=3, 6 at d=5). R-1 cannot be upgraded by a support dichotomy.
**Attack on bias-conditioned IT-GAP (PA3 §5 F1 / my U3).** The n=2 molecule is biased (.591→.639; same (1,3)-orbit), so bias-conditioned Δ is a genuine 49-var problem; but it must (a) hold for all minimisers — the uniform minimiser has bias 0 and Δ=.7466 at n=1 (larger Δ, so n=1 gives no contradiction), and (b) survive d=3 where the bias hypothesis has no universal lower bound (33-code .546). My support-conditional θ (36.081) is a cheaper d=3 cut than bias-only but still leaves .17.
**Attack on PA3 C1 (bias-rate spectral pair).** Θ_δ Fekete is valid, but BD_δ needs δ≤.546 (d=3 witness), while the θ-face can have bias .7534, so a θ-face/bias separator cannot supply BU; an integrality input is needed (as PA3 says).
**Fusion I would run (not run).** Use the support mask, not |p̂|, as the conditioning statistic in the two-obligation scheme: σ(C)=min_ℓ|supp n(ℓ)|. d=2: σ=3–4 for all optima; d=3: 4 (chiral) / 5 (low-bias). The d=3 conditional number 36.081 is the best d=3 conditional number I know (θ³=36.517; bias 36.2405) — but σ has no lower bound.

## 7. If I could make one bet...

I would bet the first true theorem in this lane is an analytic amplifier on the 49-variable n=2 molecule (LC₂ / log-concavity inherited from the coupling family, or a bias-conditioned Δ bound), not another SDP. Probability any specific current lead closes Θ: low. The most under-explored single object is p*₂(s): one should study the s-trajectory from u₁ (θ-face world) to 1 (codes) — bias and Δ both move along it, and it is the only place the two worlds meet continuously. Second bet: a new spectral point outside the DNN cone (copositive level ≥2), not a refinement of θ.

## 8. Honest negatives, files

- Support condensation: dead as all-n (d=3 support 5, d=5 support 6). Profile conditioning beyond support: no effect (10.441033 for all 140 pairs).
- Bias as n-uniform separator: dead at d=3 (33-code .546; θ-face .7534) — consistent with PA3.
- My Phase-A hunch 'one-character statistics could close d=2' was wrong: residual .441 vs α=10.
- No new spectral point, no construction, no corridor move.
- Scratch (wick `/tmp`): `fe2_support.py` (masks/profiles), `fe2_support2.py` (support θ and α via CP-SAT: all 10.441033, α=10), `fe2_profile2.py` (140 profile SDPs), `fe2_top_prof.py` (d3/d5 top profiles), `fe2_d3_support_sdp.py` (36.080747), `fe2_diag.py` (p3/p4 tensor check), `fe2_finebias.py` (minimiser bias). All numbers above are re-derivable from these; no data file was written to the repo.

## 9. Addendum: the other five Phase-2 memos (landed after this README was written)

Read after writing: bias-mechanism, entropy-mechanism, arithmetic-mechanism, wild-mechanism, red-team3 (one-screen + key sections).
- **bias-mechanism** confirms M_all max-multiplicative; d=3 SA 33-code bias range [.54596,.76573] with all top types ±(1,1,3); bias price curve is smooth (red-team3 E2), so 'separator' language should be read as a conditional cut only — same for my support-conditional θ (§3.1): it is a conditional SDP, not an equality separator.
- **entropy-mechanism** supplies the strongest new lane: a [Proved] quantitative H₂ diagonal-deficit inequality Δ_n ≥ η_n/n (min .14164 on the n≤4 grid), an exact Sturm proof of n=2 log-concavity on both support phases (s*=.563546176), P1 block saturation verified at n=6, and the minimiser bias .555/.591/.639. Their EM-4 = my U3 (bias-conditioned IT-GAP). My §3.3 adds that the minimiser's top orbit is the optima's orbit (1,3).
- **arithmetic-mechanism**: D_pc is supermultiplicative, not submultiplicative ⇒ L_pc exists; D_pc(7,3)∈{33,34,35,36} stays open (the n=2 tooth disappears from every convex relaxation at n=3). So my U5 identity (count vector = bias profile) is right but the n=3 evidence is negative.
- **wild-mechanism**: W1 Θ_δ phase diagram (=PA3 C1), W2 LC as a general-graph theorem, W3 = my U3. Their 'Fourier support full (48/48)' is the full *Fourier* support; my statistic is the *level* support (image of one character) — different objects, no contradiction. Their negative |C−C| bound (225 at n=3, 8575 at n=5) agrees that additive structure is dead.
- **red-team3**: the θ-face bias contrast mixes objective values (θ²-relaxation vs α₂ code) — my §3.1 comparisons are inside the same conditional-SDP family and only claim conditional cuts, not separators. Its d=3 observation (all saved 33-codes top type ±(1,1,3)) is consistent with my support-5 witness (top ℓ=(3,6,6) ~ ±(1,1,3)).
- **Unique to this seat**: the no-finite-attainment lemma (§3.4), the top-character level-support census / support-conditional θ numbers (§3.1–3.2), the d=3 support-conditional 36.080747, and the support-failure witnesses (d=3 support 5; d=5 support 6).
