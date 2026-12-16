# Step 22 — Round 2 cross-pollination court: seat `wildcard_translator`

**Date:** 2026-12-16 · **Round:** 2 (read `ROUND1_SYNTHESIS.md` + all 8 Wave-1 READMEs) · **Own R1:** `wave1/wildcard_translator/README.md` (H22-WT-1 refuted, H22-WT-2 wildcard negative).
**Round-2 files (this seat dir):** `06_frame_profile_std.py`, `07_delsarte_optimum_passband.py`, `07b_exactsize_passband_lp.py`, `08_fusion_bck.py`, `09_bck_threshold_check.py`, `results/06_round2_summary.json`. No commits; no other seat dir written; no jobs running.

## 0. Bottom line

- **Attack 1 (geometry_fourier, H22-006): the 'not Delsarte-linear' claim is false.** The Delsarte/Q-ψ type-LP optimum has P_pass = (θ/7)^d **exactly** (â supported on {0}∪N_d, not N_d), d=1,2,3; the identity (I) holds for every Delsarte-feasible inner distribution. (II) is a two-line consequence of LP constraints; only the strict excess δ_d is new.
- **Attack 2 (geometry_fourier, H22-006): 'uniform δ_d>0' cannot give an exponential gain.** d/dε log V|_0 = −δ_d and V_min ≥ θ^d(1−δ_d/(1−z)); the achievable relative gain is O(δ_d). Uniform δ ⇒ V^{1/d}→θ; one needs δ_d=Ω(d) (or V^{1/d}<θ). At P_null=1−threshold (LP-tight) V_min=θ^d exactly (d=1,2,3): all gain is δ_d.
- **Attack 3 (coding_hierarchy, H22-CH-2): the first m=1 E=std frame-profile test fails.** Built the multiplicity-space operators T_e (16 Ω, 56 edges, row-contraction err 8.9e−16; validated on E=triv to 1.6e−15). The m=1 (F=ℂ) vector profile has max λ=0.250661 < s=0.388740 (200 power-iteration restarts) ⇒ **no valid m=1 certificate**. The naive d_E=2-halving margin is only 0.17% (10.9879 vs 11.0069); beating LP needs (λ−s)Δ>0.027766·m. m≥2 frames remain open.
- **Fusion F1 (H22-006 × H22-003 exact-size type-LP): LP-conditioned pass-band BCK**, first test done: V/θ^d = .986958, .997141, .999401, .999684 for d=1..4 (gain .0130→.00032, geometric collapse).
- **Own cards unchanged** (H22-WT-1 refuted; H22-WT-2 negative). **Top-3 ranking** in §4.

## 1. ATTACKS (all checked, numbers reproduce)

### Attack 1 — H22-006 (`geometry_fourier/README.md` §1 'Why this is not Delsarte-linear') is based on a false boundary claim

The card says: 'The Delsarte LP optimum is θ^d and (complementary slackness) its optimal inner distribution a* has Fourier support in N_d, i.e. P_pass(a*)=0. Hence no Delsarte/LP dual can imply (II): it uses exact independence (h>0 on edges).'

**Check (script `07_delsarte_optimum_passband.py`, via `qpsi_cert`'s type data):** solving the Delsarte / Q-ψ type-LP (T=0) gives, for d=1,2,3, an optimum whose Fourier profile has â(0)=θ^d and **all other pass-band masses 0** (support {0}∪N_d), i.e. **P_pass = θ^d/7^d = (θ/7)^d = threshold exactly**:

| d | Delsarte LP value | P_pass(optimum) | threshold | ratio |
|---|---:|---:|---:|---:|
| 1 | 3.317667207 | 0.473952458 | 0.473952458 | 1.0000 |
| 2 | 11.006915699 | 0.224630933 | 0.224630933 | 1.0000 |
| 3 | 36.517283269 | 0.106464383 | 0.106464383 | 1.0000 |

(d=1 optimum: a₂=0.80193774 [type ±2], a₃=0.35689587 [type ±3] → â = (3.317667, 0, 0, 1.841166); â(0)=θ, not 0.)

**Why:** (I) `Σξ ĥ(ξ)p(ξ)=1` is *not* a consequence of exact independence. For any Delsarte-feasible inner distribution a (a₀=1, a=0 on B\{0}), `Σξ ĥ â = 7^d Σx h(x)a(x) = 7^d a(0)h(0) = 7^d` because h is supported on B and a vanishes on B\{0}. With ĥ≥0 and ĥ≤ĥ(0), `1 ≤ ĥ(0)Σ_{P}â/7^d`, i.e. (II) follows from the **linear** constraints alone. The object with P_pass=0 is the *theta-SDP* optimal *distribution* (Fourier support in the ±3 shell), not the Delsarte LP inner distribution; the two were conflated.

**What is genuine:** the strict excess δ_d = P_pass(actual) − (θ/7)^d. The correct linear comparator is the exact-size-constrained Delsarte LP, whose min P_pass I recomputed: .48516065, .22970619, .10899703, .05181196 (d=1..4; ratios 1.02365, 1.02259, 1.02379, 1.02681) — matching `w1_passband_linear_lp` (1.02359, 1.02260, 1.02378, 1.02682) to 3e−5 (`07b_exactsize_passband_lp.py`). So the LP bound is 1.024×threshold while real codes reach 1.09..40×: that gap, not (II), is the nonlinear content.

### Attack 2 — H22-006: the stated success criterion 'uniform δ_d>0' is too weak; the BCK gain is additive in δ_d

Let z=(θ/7)^d, P=P_null(S)=1−P_pass(S), δ_d=P_pass−z, and let M(ε)=max f̂(0) be the signed-BCK LP value (their `w1_bck_type_lp.max_fhat0`). Facts: M(0)=7^d/θ^d, M'(0)/M(0)=z (their slope law), and M is concave in ε (LP value vs a linear RHS). Hence

- `d/dε log V(ε,P)|_0 = P − z = −δ_d`;
- by concavity `M(ε) ≤ M(0)(1+zε)` ⇒ `V(ε) ≥ θ^d (1+εP)/(1+zε)` ⇒ `V_min ≥ θ^d·P/z = θ^d(1−δ_d/(1−z))`.

So the relative gain `1−V_min/θ^d` is at most O(δ_d). If δ_d is merely bounded below (δ_d≥δ>0), then `V^{1/d} = θ(1−cδ)^{1/d} → θ`: **no exponential separation**. To reach `V^{1/d}≤θ−c` one needs δ_d=Ω(d) (equivalently V^{1/d}<θ, as the card also lists).

**Numerical confirmation (`09_bck_threshold_check.py`):** at P=P_null=1−threshold (LP-tight) the BCK minimum is exactly θ^d: 3.31766721, 11.00691570, 36.51728327 for d=1,2,3 (ε*=0). So *all* the BCK gain comes from δ_d. Their own table: δ_d=.0452,.0690,.0498,.0632,.0561,.0195,.0225 and relative gain .0526,.0253,.0166,.0185,.0130,.0018 (d=1,2,3,4,5,7,10) — no growth. **Verdict:** H22-006 should be re-scoped from 'needs uniform δ_d>0' to 'needs δ_d=Ω(d) or V^{1/d}<θ'; under the current data the pass-band route is dead, not merely unpromoted.

### Attack 3 — H22-CH-2 (`coding_hierarchy/README.md` §0 item 3, H22-coding-hierarchy-2): first m=1 E=std frame-profile test; the 0.17% margin is an artifact

**The razor-thin margin.** Thm 6.4: `B = (1−s)m/(d_E(λ−s)Δ(A))`, Δ(A)=Σq_ω²/D_ω, Σq_ω=m. If the 1-dim profile data (21.975837) could simply be reused with d_E=2, the bound would be 10.987918 — only 0.17% below LP 11.006916. But that reuse is invalid: an E=std certificate has its own λ,Δ. Beating LP needs (λ−s)Δ > (1−s)/(d_E·11.006916)·m = **0.027766·m**.

**What I computed (`06_frame_profile_std.py`, new code):** the E=std multiplicity-space transfer operators T_e (Thm 6.4 eq. (76)): Ω=16 irreps (dims m_ω=1 except (V1,V2),(V1,V3),(V2,V3) with m_ω=2), 56 edges; the row-contraction Σ_{e:s=ω}T_e^*T_e=I_{M_ω} holds to 8.9e−16. **Validation:** on E=triv the same code reproduces `coding_hierarchy`'s p_{ων} matrix to 1.6e−15 (so conventions/normalisation match; the T_e were normalized by 1/d_E so the contraction identity holds).

**m=1 (F=ℂ) vector-profile test:** a frame certificate with m=1 is `A_ω:ℂ→M_ω` (one vector v_ω per irrep; Σ‖v_ω‖²=1) and the harmonic equation with scalars b_e. For fixed v the best λ is ‖c‖² with `c_e=⟨T_e v_s(e), v_t(e)⟩`; 200 random power-iteration restarts gave **max λ = 0.250661 < s=0.388740**. Since Thm 6.4 requires λ>s, **no valid m=1 frame certificate exists in this search** ⇒ the cheapest instance of H22-CH-2 is empty. Any future success must use m≥2.

**Caveats:** power iteration is heuristic (no proof of global λ_max); the E=std T_e construction uses my code path validated only at E=triv (1-dim). What is solid: the contraction identity, the triv validation, the 0.027766·m threshold and the 0.17% naive-halving number. This does NOT close H22-CH-2 (m≥2 open), but it removes its cheapest hope and shows the 'd_E=2 lands just below LP' coincidence is not a certificate.

## 2. FUSION

### F1 — LP-conditioned pass-band BCK  (H22-006 geometry_fourier × H22-003 type_lp_beyond exact-size LP; my A1/A2)

**Claim (exact, tested):** replace the unknown P_max by the exact-size-constrained Delsarte LP lower bound on P_pass and plug it into the BCK value: with P_null^LP = 1−min{P_pass: Delsarte-feasible, Σa=α_d} the bound V_d(ε,P_null^LP) is valid for every code of size α_d without any enumeration of P_max. First test: computed (script `08_fusion_bck.py`).

| d | min P_pass (LP) | δ^LP | P_null^LP | best V | V/θ^d | ε* |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | .48516065 | .01120819 | .51483935 | 3.274398 | .986958 | 3.0 |
| 2 | .22970619 | .00507526 | .77029381 | 10.975450 | .997141 | 1.0 |
| 3 | .10899703 | .00253264 | .89100297 | 36.495403 | .999401 | 0.3 |
| 4 | .05181196 | .00135290 | .94818804 | 121.113923 | .999684 | 0.3 |

- **Assumption broken:** 'BCK needs exhaustive P_max (d=1,2 only) or a conjectured uniform δ_d' — the exact-size Delsarte LP supplies a computable P_bound at every d. It is the first enumeration-free BCK improvement (d=1..4).
- **Nearest prior:** H22-006 (geometry_fourier §3), H22-003 (type_lp_beyond exact-size cuts), qpsi_cert type-LP (Step 21), my R1 one-shot Haemers/Delsarte-experience; nothing in the record computes a pass-band lower bound from the type-LP.
- **Result:** the gain exists but collapses geometrically: 1−V/θ^d = .01304, .00286, .00060, .00032 (≈1/4 per d); δ^LP halves per d (.0112→.00135). This is consistent with Attack 2: even the LP-optimal excess cannot be Ω(d). **Fusion verdict: valid but cannot grow to Θ<ϑ; the exact-size LP is the wrong source of a large δ.**
- **Calibration:** not a spectral point (no W32.3); no G1/G27 run needed — the bound is a finite-d numerical inequality with the Delsarte LP as certificate. The d=1 V=3.274398 re-verifies the known α₂=10 improvement.

**Second (untested) cross-question — one-shot H(C7)=4 × H22-001 weighted pentagon.** R1 gave one-shot H(C7)=4 (block-clique) and `spectral_architect`'s n=2,3 type census found `H_f^F(T_P)=α(T_P)` for **all 50** C₅-type classes. Question: is every type-class graph Haemers-perfect (H_f=α) at all n? If yes, no type-refined fractional-Haemers test can ever beat λ(p*) at any n and H22-001 would have to be attacked without H_f. Cheap partial test: n=4 types whose α is known (e.g. clique-saturated) and a block-clique one-shot H(T_P). Left unrun (time).

## 3. Updated own card / disposition after reading the board

- **H22-WT-1 (valuation-weighted Smith–Haemers) — refuted, unchanged.** After reading: nothing in the other 7 seats rescues it; no other seat uses Smith valuations. The one reusable fact is the unrestricted one-shot **H(C7)=4 = ⌊H_f(C7)⌋**.
- **H22-WT-2 (Fisher–Rao wildcard) — negative, unchanged.** Nobody else uses Fisher/information-geometry; no fusion found. Drop.
- **New Round-2 structural claim (my A1/A2, recorded for the ledger):** (i) `P_pass≥(θ/7)^d` is a Delsarte-linear consequence and its LP optimum has P_pass=threshold exactly; (ii) the BCK gain is additive in δ_d (d log V/dε|0=−δ_d; V_min≥θ^d(1−δ/(1−z))). Proposed ledger entry: **K22-10 (H22-006 demoted): pass-band identity is LP-linear; BCK gain cannot be exponential without δ_d=Ω(d); first enumeration-free (exact-size LP) BCK gains .0130→.00032 for d=1..4.**
- **Highest-value follow-up now:** (a) E=std **m≥2** frame certificate (only my m=1 was tested); (b) Tracial_NC(C7⁴) (cheapest missing datum, bracket ready); (c) H22-001 weighted pentagon (recognised open core) with the Haemers-tightness question above.
- If I were to add a new card it would be **F1'**: 'Does any type-LP/OA-strength constraint force P_pass−threshold to grow by more than the exact-size LP's geometric drop?' — my data say no (δ^LP halves per d), so this is a kill, not a card.

## 4. One-line ranking of the 3 most promising Round-1 cards (after Round 2)

**1) H22-repTQ-1 (Tracial_NC(C7⁴))** — cheapest missing datum, reduction ready, bracket [108,121.15]; **2) H22-CH-2 (E=std frame-profile, m≥2)** — only untried live Face-II calculation; my m=1 test failed and beating LP needs (λ−s)Δ>0.027766·m; **3) H22-001 (weighted-pentagon fixed-type gap)** — the only recognised open core; n=2,3 H_f test vacuous; needs a new non-H_f idea. (Hon. mention: H22-015 mixed-LM affineness; its finite-d table has no content because every finite root is forced below the chord.)
