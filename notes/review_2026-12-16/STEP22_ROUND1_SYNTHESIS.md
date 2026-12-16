# Step 22 — ROUND 1 SYNTHESIS: the first Grand Blackboard

**Date:** 2026-12-16 (~16:40 ET) · **Anchor:** origin/main `110162c` · **Seats:** 8/8 Wave-1 chairs completed (tasks 15–22); Round 1 was independent.
**Corridor (unchanged):** `3.258840066218353 [Lean] ≤ 3.2588407547461085 [audited] < Θ(C₇) ≤ ϑ = 3.3176672073940954`.
**Headline:** no new theorem decides Θ; no corridor move. 24 seeded cards: 9 refuted/tested-negative, 3 partial/survived-first-test, the rest remain raised or deferred. Full seat reports: `wave1/<seat>/README.md`.

---

## 1. Seat scoreboard

| seat | core result (numbers from its README) | state |
|---|---|---|
| **spectral_architect** | H22-001 weighted-pentagon: λ(C5,p*)=0.141752247105 nats, p*=(0.700903,0.013184,0.010228,0.008450,0.267235), θ_w(*)=367.588557739. n=2,3 type-refined Haemers test is **vacuous at p*** (nearest rational types are clique-supported, λ=0; p* needs n≥23). Full n=2,3 type scan (50 types) all Haemers-tight (25 tie, 25 finite-n deficit; no proof). H22-015 mixed Lovász–Motzkin: Psi_{2,1}(C7;1)=7+θ=10.317667207394095; C5 gate 5.0; affineness undecided. | H22-001 tested (no drop, parked); H22-015 anchor |
| **coding_hierarchy** | Exact moving-subspace/representation-graph bound at C7² does NOT beat LP 11.006916 (profile-optimised 21.975837; n=1 W-family best 3.384043 > θ). True stabiliser H=C₂≀S₂: (D₇≀S₂,H) Gelfand but **non-strong**; E=std sees multiplicity 2 on 16 irreps. Frame-profile (honeycomb Thm 6.4) bound at E=std is the untried live calculation. C5 gate passes (2.396946 ≥√5). | H22-004 refuted for scalar instantiation; H22-005 raised |
| **type_lp_beyond** | Idempotence Cauchy–Schwarz: derived valid D7≀Sd-optimised family; ratios RHS/LHS ≥1.2553 at all 25 Q-ψ cells d≤8 — **valid but toothless** (and Σ|Ŝ|⁴=7^d Σ|Ŝ|² is false: ratios 1.008/0.757/0.993/1.094). Exact-size (Tseng–Yu) integrality+capacity cuts: valid, exhaustively d≤4 and sampled d≤8; M₀=⌊ϑ^d⌋ stays feasible everywhere. No drop. C5 gate passes. | H22-002/003 refuted (as cuts) |
| **geometry_fourier** | New [Proved] pass-band identity: with product Lovász dual ĥ=⊗(1−λ_k/λ_min), Σ ĥ p_S = 1 F, hence **P_pass(S) ≥ (θ/7)^d** for every independent set. Signed BCK relaxation gives V<θ^d with ratios .947,.975,.983,.981,.987,.998 (d=1..7) — gain shrinking; exact P_max d=1: .480849, d=2: .730483 (exhaustive 1.8M sets), d=3 local .855069. H22-007 quantised sign-uncertainty: refuted (radius pinned at 1). C5/G27 pass. | H22-006 survived first test (not promoted); H22-007 refuted |
| **stat_mech** | H22-008 two-replica 1RSB: annealed–quenched gap = (α_n−(7/3)^n)/(2n) = 0.3333, 1.1389, 3.3827 (n=1,2,3) — exponential, not o(n); finite-β min ≈.245 (n=1) → .33–.41 (n=2). 980 optima liquid (20 transl. orbits, 3 type profiles). H22-010 RG: linear decimations trivial (W→W² flows to uniform from all s); no nontrivial fixed point. H22-011 SDPI and H22-023 holonomy deferred. | H22-008, H22-010 refuted; H22-011/023 raised |
| **rep_tracial_quantum** | Reconstructed Tracial_NC: n=1 3.0000000053, n=2 **10.30136962** (not quoted 10.30141420); root 3.2095747; Aitken 3.312586 (vs 3.312577). Tracial_NC(C7⁴) NOT computed; delivered exact B4/Wedderburn reduction (20 irreps, 75 blocks, max block 60, svec 103,297 vs 5.58M raw = 54×); bracket 108 ≤ Tracial_NC(C7⁴) ≤ 121.1522; L_NC ∈ [3.278639, 3.317667]. | H22-repTQ-1 raised/partial; H22-repTQ-2 correction |
| **extremal_additive** | H22-016 sum–product: |S+S| = .49,.63,.48,.? of 7^d (z=−3.9,−13.8,−92.2,−595.9) while |S·S| random-like; finite-field sum–product vacuous at density 7^{0.60d} (needs ε>2/3). H22-018 Stepanov–Bombieri: m=1 pair ⇒ |S|≤7^d/2 (base 3.5 > Delsarte); Frobenius multiplicity trivial on F7. Side: 980 optima = 20 translation orbits = **3 Aut(C7²) orbits**; 588 additively decomposable; Hadamard orders all ≢0 mod49; OA profile. | H22-016/018 refuted; H22-017/022 negative |
| **wildcard_translator** | I1 valuation-weighted Smith–Haemers: refuted in both signs (F(C7)=4, F(C5)=3, F(G27)=7; F(C7²)≤14<16; F(C5²)≤8<9; G1 fails: F(C5)=3≠√5; limit ≥H_f=3.5). One-shot **H(C7)=4** (corrects "real Haemers C7=5", only circulant value). I3 adelic ledger: instantiated, non-vacuous but per-matrix, no (x,y,c) content. Wildcard Fisher–Rao n=1: CR vacuously small; abandoned. | H22-019/020 refuted; H22-025 negative |

---

## 2. Card dispositions

**Survived first test / live (not promoted):**
- **H22-006 — pass-band leakage inequality** (geometry-fourier). New [Proved] identity P_pass(S) ≥ (θ/7)^d; signed BCK below θ^d finite-d but shrinking ratio. Needs a **uniform gap δ_d = P_pass − (θ/7)^d** or a proof that the gain survives to n→∞. Current δ_d = .045,.069,.050,.063,.056,.019,.022 (d=1,2,3,4,5,7,10) — not proved, shrinking.
- **H22-CH-2 — E=std frame-profile (honeycomb Thm 6.4) at C7²** (coding_hierarchy). The true moving-subspace pair is non-strong with multiplicity 2; this calculation was not done. First check: do the 16-irrep/mult≤2 frame-profile certificate at n=2 and compare 11.006916.
- **H22-repTQ-1 — tracial n=4** (rep_tracial_quantum): reduction ready; the actual n=4 SDP (svec 103,297) not yet solved. If L_NC<ϑ then Θ<ϑ.
- **H22-015 — mixed Lovász–Motzkin affineness** (spectral_architect): anchor values computed; the affineness question remains open.
- **Raised but not attempted:** H22-011 SDPI; H22-023 7-loop holonomy; H22-024 growing-degree Positivstellensatz; H22-026 char-7 7-integrality; H22-021 two-error rank stability.
- **H22-027 α(U_lowe_K6):** CP-SAT still running (started 15:11 ET, 7200 s limit → ~17:11 ET; writes `results/alpha_K6_cut.json`).

**Refuted or tested-negative (put in KILL_LEDGER; do not redo as stated):**
- H22-002 type-averaged idempotence-CS (valid but strictly slack at all 25 cells).
- H22-003 exact-size (Tseng–Yu) integrality+capacity cuts (valid, no drop d≤8; M0 feasible).
- H22-004 scalar moving-subspace/representation-graph bound at C7² (21.98 vs 11.01; n=1 3.384>θ).
- H22-007 quantised sign-uncertainty (radius pinned 1).
- H22-008 two-replica 1RSB annealed–quenched bridge (gap exponential).
- H22-010 real-space RG (trivial fixed point).
- H22-016 effective sum–product as a black-box route (vacuous at density; additive energy known NL-1).
- H22-018 Stepanov–Bombieri multiplicity import (m=1 gives base 3.5; Frobenius trivial over F7).
- H22-019 valuation-weighted Smith–Haemers point (non-multiplicative, G1 fail).
- H22-020 adelic ledger as admissibility source (per-matrix only).
- H22-022 Hadamard→OA (orders ≢0 mod49; no direct q=7 OA).
- H22-025 Fisher–Rao wildcard (n=1 negative).

**Corrections to the record (small but real):**
- Tracial_NC(C7²) = **10.30136962**, not 10.30141420 (root 3.2095747, not 3.209582; Aitken 3.312586).
- One-shot Haemers H(C7)=**4** (not 5; 5 is the circulant/symmetric value). G1 fails for the Smith–Haemers weight.
- Cycle-16 statement "(D₇≀Sₙ,Sₙ) non-strong" used a non-stabiliser subgroup; the moving-subspace pair uses H=C₂≀Sₙ, which is non-strong for the right reason (multiplicity 2).
- `qpsi_lib` q=5 branch has N_t=4^{#nz} instead of 2^{#nz}; C5-gate conclusion unaffected (re-run with corrected N gives same √5^d and T_max).
- The external-audit I1 formula had the sign of the Smith exponent reversed vs the paper; both readings are refuted (see wildcard README).
- Σ|Ŝ|⁴ = 7^d Σ|Ŝ|² is false; use the D7≀Sd-optimised Cauchy–Schwarz family.

---

## 3. What this means for the frontier

1. **No new spectral point, no new n-uniform bound, no new construction** was found in Round 1. The Step-20 two-face frame still stands.
2. **The most quantitative new object** is the pass-band inequality (H22-006): it is a genuine non-Delsarte-linear statement (θ-optimal inner distribution has P_pass=0; LP gives only 1.02× the threshold). Its fate depends on a uniform gap; current data are against it. Round 2 should test whether the gap can be proven (e.g. from OA/profile constraints or via an LP over P_pass thresholds).
3. **The one live external-import thread** is the honeycomb/frame-profile matrix-valued calculation (H22-CH-2); the scalar moving-subspace and all simpler imports are now closed.
4. **Tracial n=4** remains the cheapest uncomputed datum; the reduction is in place.
5. **The full G27 and G0 controls** were not computed for the mixed LM / pass-band candidates (flagged) — any promotion needs them.

---

## 4. Round-2 cross-pollination agenda (to be assigned after this report)

Every chair reads all 8 READMEs and writes a `ROUND2_CROSS.md`: ≥2 concrete attacks (with checks) and ≥1 fusion of ≥2 other cards, plus its updated own card. Candidate fusions to explore (not exhaustive):
- **H22-006 pass-band** × **H22-002/003 type-LP / exact-size constraints** / **H22-016 additive structure** → a type-level lower bound on P_pass beyond Delsarte; does (θ/7)^d have a uniform gap under OA strength?
- **H22-CH-2 frame-profile** × **H22-006 Fourier** / **H22-015 mixed LM**.
- **H22-repTQ-1 tracial n=4** × **wreath decomposition** (directed at level-3 Face II).
- **H22-015 mixed LM** × **weighted-pentagon λ** (type-adaptive corner).
- **H22-016 additive-decomposable 588 codes** → structural construction family?
- **H22-019 one-shot Haemers 4** × **weighted C5 type-LP**.
