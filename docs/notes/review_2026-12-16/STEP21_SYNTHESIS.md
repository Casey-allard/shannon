# Socratic Step 21 — massive closure & synthesis (2026-12-16, evening)

**Anchor:** `origin/main` = `bb2c0583495cc95abd3dc270462d2bb3309b81dc`; wick checkout clean at this commit.
**Campaign dir:** `research/06_socratic_steps/socratic_step21_breakthrough/`. **7 seats** wrote their own subdirs: `qpsi_cert`, `multiframe_alpha`, `char7_d1`, `face2_level3`, `construct_synth`, `spectral_synth`, `lit_scout`. Read each seat's `README.md` for scripts and numbers; this file is the lead's synthesis.

**What this was.** One sitting of a "massive search and closure" round after the Step-20 reduction (two faces; Q-Ψ), intended to (a) close the cheap loose ends, (b) search for a new mechanism by cross-pollination rather than re-running sealed families, (c) synthesize. All work is on wick (CPU only; the 4090 was busy with an unrelated UOR job). No pre-existing source file was touched; all new files live in this directory plus a state addendum.

---

## 0. One-screen outcome

| item | outcome |
|---|---|
| **Q-Ψ** (symmetrised Delsarte type-LP + OA strength) | **CLOSED at LP level: strength-blind for d=1..12.** All 54 feasible cells equal ϑ^d (max relative deviation 3.0e-13), dual-verified to ≤8.6e-9; `T_max(d) = 0,1,1,2,3,3,4,4,5,6,6,7` (=⌊0.6d⌋ here); status-4 boundary cells resolved INFEASIBLE by exact rational Farkas certificates (d=11,T=7; d=12,T=8). C5 gate passes (d≤11). The task's literal "primal OA" formula is **refuted** as a derivation; the correct projected formulation spans the same rows as the spectral constraints. ⇒ no Delsarte-level MR lever; the growing-strength OA blueprint is LP-consistent. |
| **char-7 D1 at n=3** | **NEGATIVE** (no char-7 rank rise at n=3). Correct bracket is [9.33651, 10.3939]. Only char-7 effect is on non-optimal Z7^n circulants (raises their rank). Next: test 7-integrality of Step 1's `O_idem(C7³) ≤ 35966/979` certificate. |
| **α(U_lowe_K6–8)** | **UNRESOLVED.** No 368-set: ILS 5.75e9 iterations (KMAX 3) / 1.7e8 (KMAX 8), targeted repair 764 runs, all plateau at 367; clique LP 377.55 (odd-cycle tight, 11 valid α≤367 cuts do not move it). CP-SAT left running to ~17:11 ET (will write `results/alpha_K6_cut.json`); t=1 subproblem running. No exact kill yet. |
| **Face II level 3** | First numbers: Las₃⁺(C7²)=10=α, Las₃⁺(C7³) sparse 34.194→34.118→34.110 (still above full level-2 ≈34.0), G1 C5²=5 pass. **G27 control impossible by brute force** at n≥2 (G27² has 37,772,649 level-3 states); no n-uniform ansatz. Unsealed but control-blocked. |
| **Constructive synthesis** | 5 mechanism sheets; 3 probes: keyed-coset OA census (d4 exhaustive best 105<108; d5 sampled 343<367); Q-Ψ block-product optimum is **indecomposable** at high T; exact optima' low-weight Fourier mass collapses with d (**OA-like**: wt1 4.9e-2→1.4e-4, wt2 0.747→2.2e-3, d=2..5). |
| **Spectral synthesis** | Admissibility filter for window points (machine-checked); 3 candidate sheets (S1 weighted pentagon, S2 tracial n=4, S3 mixed Lovász–Motzkin); new negative imports (θ_α ≥ ϑ for all α; many others screened). |
| **Literature** | No new sub-ϑ claim; public lower record still 6.99e-9 below C23; new route retirements; 2026 mechanisms to import: honeycomb representation hierarchy, higher-order Delsarte, exact-size integrality/capacity cuts. |

**No new theorem decides Θ(C₇) in this round.** The corridor is unchanged: `3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954`.

---

## 1. What was closed — detail

### 1.1 Q-Ψ: the Delsarte type-LP is strength-blind (`qpsi_cert/README.md`)

- **Independent re-derivation** (new code, exact `Z[α]` Krawtchouk DP): types `t=(n₀,n₁,n₂,n₃)`, `λ_i(j)` (λ_i(0)=2, λ_0(j)=1, λ_i(j)=2cos(2πij/7)), all degrees 0..d; validation exact (Σ_m K=7^d δ; orbit-weighted symmetry `N_t K_m(t)=N_m K_t(m)`; brute character sums d≤3 ≤4.1e-14). The pilot's naive `Mult(d;m)K_t(m)=Mult(d;t)K_m(t)` check was false; the orbit-weighted identity is the correct one.
- **Grid d=1..12**: 54 optimal cells, all value = ϑ^d (max |V/ϑ^d−1| = 3.01e-13). LP residuals ≤~1e-9; best dual bounds θ^d+8.6e-9.
- **Boundary**: `T_max(d)=0,1,1,2,3,3,4,4,5,6,6,7`; the two HiGHS status-4 cells are **exactly infeasible** via rational Farkas certificates verified in Q(α) (d=11,T=7: 353 targets; d=12,T=8: 443 targets); d=12,T=9,10 infeasible by monotonicity; ≤10 boundary cells HiGHS status-2.
- **Correction:** the LP boundary is strictly below the Rao OA bound at every d (e.g. d=12 LP 7 vs Rao ~9; d=10 6 vs 7; d=8 4 vs 7). It is an LP-only wall; `⌊0.6d⌋` is empirical for d≤12.
- **The "primal OA" strengthening is refuted.** OA strength T does **not** force difference-type counts to `Mult(d;t)·2^w/7^w`: `W={(i,2i)}` is OA(7,2,7,1) and independent in C7² but has zero weight-1 difference counts. The literal LP is infeasible at T=1 every d (e.g. t=(d−1,1,0,0) is an edge type with a=0, formula forces 2d/7>0). The *correct* projection constraints have the same row space as the spectral constraints (stack rank equal) and the same optimum → no sharper type-level primal-OA LP exists.
- **C5 gate**: tmax(C5)=0,1,1,2,2,2,3,4,4,4,5,5; all feasible values = (√5)^d for d≤11. C5 d=12 shows ratio 1+1.465e-6 (HiGHS tolerance issue; unresolved, d≤11 clean).
- **Caveats**: optimal-cell values are numerical LP results (no exact primal/dual certs in Q(α) for T>0; only boundary infeasibilities are exact); no analytic reason for strength-blindness; d≥13 untested; prior art is from archive search, not re-fetched online (Rao 1947; Delsarte 1973; Bierbrauer–Gopalakrishnan–Stinson 1998; Levenshtein; stage16 build_orbit_system; cycle30; gen21 W2-1).

**Consequence.** The Delsarte-level (linear, 2-point) relaxation cannot see marginal realizability. Any contradiction from MR must be **nonlinear or higher-order** — i.e. a Face-II object. The "growing-strength OA" Branch-A blueprint survives every Delsarte-level necessary condition.

### 1.2 char-7 D1 at n=3: negative (`char7_d1/README.md`)

- **Corrected record brackets.** The honest n=3 fractional-Haemers bracket is `[9.33651, 10.3939]`: 6853/734 = 9.33651 is Step 1's lower bound, 9.39281 = ϑ̄³ is only a threshold, and the actual char-free upper bound is the fractional clique cover 343/33 = 10.3939. Tube-peeling gives `H_f^F ≥ (7/6)·2³ = 28/3` in every field. Seat Ω's "integer minrank ≥10" is unsourced (r6: 8≤minrk≤15).
- **The only char-7-specific effect is in Z7^n-circulant fits** (ζ7=1, F7[Z7^n] local ring; filtration `m^k`; exact F7 linear algebra): n=2 char-0 circulant min 7 vs F7 ranks min 15; n=3 F7 ranks fall to 139 (sampled) vs 343 at k=0; but these circulants are non-optimal (general minrank n=2 = 5 in every field, 5-colouring), so this cannot move H_f.
- F11 generic controls: random circulants full rank (49 on Z7², 340-343 on Z7³). n=1: H_f=7/3 all fields; n=2 minrank 5 all fields (cited).
- Char-0 n=2 7-support circulant has all coefficients v_π(c_i)=−4 (π=1−ζ7): 7-adic non-integrality at an optimum, yet F7 has an equal/better non-circulant object → "p-necessity" has no tooth here.
- **Exact next test:** recover/re-prove Step 1's `O_idem(C7³) ≤ 35966/979` (H_f ≥ 6853/734) — its scripts are not on disk. If the certificate is 7-integral, the same bound holds over F7 → H_f^{F7}(C̄7³) ≥ 9.3365 → no n=3 rise at 7. If not, rerun that inequality over F7 (det B7=2 invertible there). A negative at n=3 is weak evidence only and does not kill D1.

### 1.3 α(U_lowe_K6–8): unresolved; all evidence says 367 (`multiframe_alpha/README.md`)

- Graphs: U_lowe_K6 n=1946 m=19922 (deg 7..37); K7 2266/27850; K8 2583/36980. U6 connected; U6=U5∪F6, V6 = U6\U5 is 304 independent vertices (no twins, no dominance, no deg≤2, no non-identity affine automorphism).
- **Witness trap:** `witness_k5_367.json` is independent in C7⁵ but only 79/367 of its words lie in U6 (288 missing) → cannot seed U6. Valid U6 seeds: I_tandon, X_tandon, `m2/alpha_U_lowe_K5_mis.txt` (367, verified).
- **No 368:** ILS (C++, plateau) KMAX=3: 5.75e9 iterations, 394.6M accepted moves; KMAX=8: 1.70e8/135.8M; all best 367. Targeted V6 force-insert repair (764 runs): all 367. No (1,2)-swap.
- **LP/cuts:** clique LP(U6)=377.5474 (K4 369, K5 372.50); 11 valid α≤367 induced-subgraph cuts leave it unchanged; LP optimum satisfies all odd-cycle inequalities; greedy clique cover 479; partition slice 89 (useless); HiGHS MILP dual 376.96 at 476 s, killed.
- **CP-SAT** 7 workers (prefix cuts, hint 367, 7200 s, started 15:11 ET, PID 482706): at wrap-up best 367, dual bound 379; it will write `results/alpha_K6_cut.json` on finish (~17:11 ET). t=1 subproblem (at most one V6 vertex, ≥368) 1 worker, 900 s: running at wrap-up.
- **Not closed:** no exact proof, K7/K8 not attempted.

### 1.4 Face II level-3: first data; G27 control is the blocker (`face2_level3/README.md`)

- **Independent rerun** of gen22 G22-S2: `Las₃⁺(C7³) ≤ 34.194152` (root 3.245767; primal 34.080497; K=167; 28,354 vars; nnz 6.81M; 83 s). Record 34.189941 is within 4e-3 ADMM noise.
- **New sparse ladder**: add 2-packing-triangle orbits: (1 orb) 34.194152 → (2) 34.117527 → (3) 34.110352 → (8 orbs; K=243; 87,571 vars; 300 s cap) 34.129649 (convergence-limited, not a plateau). Still above full level-2 (~34.0, [33.9687, 34.0290]).
- **C5 gate PASS** (fresh full level-3 C5² in [4.998698, 5.000660] = 5 = (√5)²). C7² full level3 fresh UB 10.010273 → Las₃⁺(C7²)=10=α.
- **Census wall:** C7³ full level3 has K=15,444 states (1+158+15,285; 406 G3-orbits) — 92× the sparse 167; C7⁴ level2 1,161. **G27² level3 = 37,772,649 states** (729 + 221,616 pairs + 37,550,304 triples) → brute-force G27² control impossible; only vacuous n=1 (Las₃(G27)=6). Level-2 floors: L∞⁺≥7.10597, L∞^signed≥7.30987.
- **No n-uniform ansatz**; natural tensor-power ansatz infeasible at n=2 (3²=9<α(C7²)=10); exact dual constraints, T1–T5 validation recipe and 3 candidate classes (type-polynomial, Christoffel–Darboux/MRRW kernel, orbit-sparse) in README §5.
- Caveat: new numbers are ADMM dual evaluations (same engine as gen21/22), no independent dual-solver cross-check; sandwich ~1e-2.

### 1.5 Construction probes and mechanisms (`construct_synth/README.md`)

- **P1 keyed-coset census** (S=L+K, keyed max |L|·α(Γ_L)): d=4 exhaustive over all 3,651 subspaces (1,472 edge-free; 18 orbits): best **105 < 108** (hist 49:664, 70:24, 98:624, 105:160). d=5 sampled: 25 [5,3]₇ codes all quotient complete → 343; six [5,2]₇ max 343 < 367. Keyed coset-OA does not approach the record.
- **P2 Q-Ψ block-product test**: reimplemented type-LP; V=ϑ^d for T≤Tmax. Minimal block sizes to reach the optimum grow with T (T=0: 1; T=3: d=6,7; T=4: d=10..12); bounded blocks ≤6 explain only T≲d/4. ⇒ high-T strength-blind optimum is **indecomposable** (not just product-fake). The OA blueprint must be genuinely non-product.
- **P3 Fourier/OA profile of exact optima** (10,33,108,367): exact strength 0, but low-weight mass collapses: wt1 4.90e-2→1.01e-2→1.85e-4→1.37e-4; wt2 0.747→0.241→0.0262→0.00224 (d=2..5); conservation ΣwQ/(ϑ^d|S|)=1 to 3e-12. Optima are converging to growing-strength OAs.
- **Mechanisms:** M1 keyed coset-OA (only exact loss functional; small-n ceiling negative); M2 nonlinear algebraic OA (Kerdock/Gray; strength beyond Singleton 1−R=0.384 vs Rao 0.64); M3 idempotence-closure / cancellation spectral design (+ [Proved] additively-closed supp(Ŝ) ⇒ subgroup ⇒ keyed); M4 weighted-pentagon fixed-type corner; M5 polymorph defect-charge extrapolation (32 367-codes line (20+t,550−4t,10−t), peeling I6=3·367+8 …).

### 1.6 Spectral candidates and the admissibility filter (`spectral_synth/README.md`)

- **Filter (machine-checked, `screen_candidates.py`)**: for f∈Δ(𝒢), x=f(C7), y=f(C̄7), c=f(C5): x∈[3.2588407547,ϑ), y∈(7/x, min(c,7/3)], c∈[√5,5/2] ⇒ y>θ(C̄7)=2.1099163 and **xy>7** (strict complement surplus). G1-tight (c=√5) forces W32.3's triple crossing; window at x=3.30 is y∈(2.121212,2.236068]. No mean/interpolation of known points enters (geometric-mean collapse).
- **New [Proved] negative:** the Oct-2026 Petz–Rényi continuum `θ_α` (Mghirbi–Douglas 2610.20775) is in the *entanglement-assisted* spectrum, but α↦θ_α is nondecreasing with θ₀=ϑ and θ≤θ_α≤α*=3.5 on C7 ⇒ every member ≥ϑ; none enters the window. Same screen kills tracial Schatten-Lp (→ϑ), tracial Haemers (3.5), Vrana interpolation, Körner entropy, O_p, tensor/support/quantum functionals, etc. (full ledger §2).
- **Candidates** (all [Idea]): **S1 weighted-pentagon fixed-type gap** — prove C(C5,p*)<λ(C5,p*) for a non-uniform type (equivalently Θ_w(C5;p*)<ϑ_w(C5;p*)); Thm D2 then gives Θ(C7)<ϑ directly; P*=C5[359,19,8,8,348], ϑ_w=367.58856, α_w=367/134753/49475407 (99.84–99.87% of ϑ_w; need 99.9893%); first test: type-refined fractional Haemers H_f^F(C5^⊠n[T_p]) n=2,3 (do NOT rerun HTS). **S2 tracial asymptotic point** — Tracial-NC roots 3.000, 3.209582, 3.278639; Aitken Δ² 3.312577 ∈ [Θ_lo,ϑ); n=4 missing datum. **S3 mixed Lovász–Motzkin Θ_mix(θ)** — "virgin"; Θ(C7)<ϑ ⟺ ∃θ Θ_mix(θ)<ϑ; first: d=4..6 + affineness. S4 framework only (Vrana convex-corner functor).

### 1.7 Literature scout (`lit_scout/README.md`)

- No 2024–2026 source claims 3.2588<Θ(C7)<3.3177 (Tao page’s only upper bounds: 7/2, ϑ). New public lower record NW2026-9a >3.258840747759352… is 6.99e-9 below C23. No public entry beats C23.
- Retirements: no ninth private pair for the PS 367-code (Oktiabrev); EA θ_α all ≥θ; C5/C7 not coordinate-view graphs; higher-order Delsarte lifting is free; θ′ not a general Θ bound; no universal finite-prefix regularity. Weighted pentagon, char-7, linear/Davenport remain open.
- Imports worth testing: **honeycomb representation hierarchy** (Gay–Jeronimo–Liu 2608.20287) → Face II; **higher-order Delsarte dual LP** (2501.04854) → Face-II dual template; **exact-size integrality/capacity cuts** (Tseng–Yu 2612.18146; Zenodo 23599648) → finite-d type-LP.

---

## 2. Synthesis — the bridges that survived (and what they combine)

### Bridge A — weighted pentagon: a type-adaptive spectral point (S1 + Thm D2)
The only candidate that is an acknowledged open core in the literature **and** has a direct logical path to Θ(C7)<ϑ:
  - Step 19 Thm D2: `Θ(C7) ≤ Θ_w(H6) ≤ 322 + Θ_w(Q)` via the P*=C5[359,19,8,8,348] sandwich;
  - Vrana's type-adaptive capacity: if C(C5,p*)<λ(C5,p*), then Θ_w(P*)<ϑ_w(P*) and a new spectral point in the W32.3 window follows.
What is missing: a strict weighted-pentagon gap. First test: type-refined fractional Haemers (or a D5≀S_n type LP) at n=2,3 around p*. Numbers: at m=3, α_w(P*^m)=49,475,407 is 99.87% of ϑ_w, needing 99.9893%.

### Bridge B — the strength-blind OA blueprint and its missing construction
Q-Ψ (strength-blind) says every Delsarte-level condition is consistent with growing-strength nonlinear OAs. The exact optima show the same tendency (wt1, wt2 mass collapse with d), and the high-T LP optimum is indecomposable. The bottleneck is a **construction**, not a bound:
- **B1 (cheap):** add the missing *nonlinear* constraints to the type-LP: the type-averaged **idempotence Cauchy–Schwarz** (Ŝ∗Ŝ=7^dŜ is quadratic, invisible to LP) at d≤8; if the value drops, MR becomes a linear lever. (If it stays, record it.)
- **B2:** add the 2026 **exact-size integrality/capacity cuts** (Tseng–Yu) to the q-ary type-LP; they are linear and valid for exact |S|.
- **B3:** analyse the exact small-d optima (type laws) and find an algebraic OA (Kerdock/Gray/AG code) beyond Singleton; the keyed-coset obstruction is measured negative (105/343).
**This is the most "mechanism-like" direction**, because it pairs the Step-20 LP hardness with the new 2025–26 coding-theory toolkit.

### Bridge C — Face II via representation hierarchies
Face II is the only constructive dual target; level 3 is the first uncapped level (level 2 A41-4 cap ≥7.31 on G27). Its blocker is the **G27 positive control** (37.77M level-3 states at G27²) and the absence of an n-uniform ansatz. The 2026 honeycomb representation hierarchy (Gay–Jeronimo–Liu) and higher-order Delsarte dual lifting (2501.04854) are the natural imports: a D7≀S_d representation-diagram hierarchy would be the first explicit n-uniform object. Cheapest first step: reproduce the honeycomb level-1 inequality on a small binary instance, then write the D7≀S₂ 2-party transfer for C7²; check whether it can beat level 2 at n=2. Kill: if the D7 wreath representation graph only has trivial/low irreps at low depth.

### Bridge D — tracial / mixed-Lovász–Motzkin
- **S2 (tracial n=4)**: Tracial_NC roots 3.000, 3.209582, 3.278639 are all <ϑ and rise toward it (Aitken 3.312577); a tracial limit <ϑ would prove Θ<ϑ. Computing Tracial_NC(C7⁴) (B4, 2401 vertices) is the single missing datum. Cheap first try; extend B3/Wedderburn.
- **S3 (mixed Lovász–Motzkin)**: entirely untested family; Θ(C7) ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ and Θ_mix(θ) ≥ ϑ^{1−θ}Θ^θ; Θ<ϑ ⟺ ∃θ Θ_mix(θ)<ϑ. First test: d=4..6 values and "is θ↦log Θ_mix(θ) affine?".

### Smaller concrete closures still worth doing
- `α(U_lowe_K6)`: wait for CP-SAT (result lands ~17:11 ET: `results/alpha_K6_cut.json`); if still open, restart with the 11 valid cuts or the t=1,2 decomposition.
- char-7: verify 7-integrality of Step 1's `O_idem(C7³)≤35966/979` certificate; if integral → no n=3 rise, close D1 at n=3.
- (Q-ψ) d≥13 untested; no need unless the above gives a lead.

---

## 3. Ranked next moves

1. **S1 weighted pentagon type-LP** (recognised open core; direct Θ<ϑ path). Type-refined fractional Haemers or D5≀S_n type-LP at n=2,3 around P*; strict gap or record negative.
2. **B1/B2 — nonlinear/exact-size strengthenings of Q-Ψ** (cheap): idempotence Cauchy–Schwarz; Tseng–Yu exact-size cuts. If either drops → MR lever; if not, close LP-strength fully.
3. **S2 tracial n=4** — cheapest missing data point; Aitken 3.3126.
4. **Face II unblock** — G27 control symmetry reduction + honeycomb import; no ansatz yet.
5. **Finish α(U_lowe_K6)** exact; K7/K8 only if K6=367.
6. **char-7 7-integrality check** of the Step-1 certificate.
7. **S3 mixed Lovász–Motzkin** — most untouched; d=4..6 + affineness.

(Do not: re-derive sealed families; rerun HTS for weighted C5; redo Q-ψ grid except as validation; run the ≥10-day [13,8]₇ DFS; chase sub-C23 finite trophies.)

---

## 4. Files

| dir | contents |
|---|---|
| `00_BRIEF.md`, `00_REVIEW/` | campaign brief + the Step-20 review pack (REVIEW_AND_INGESTION_PLAN, STATE_SYNTHESIS, ATTACK_PLAN, GITHUB_AUDIT, INGESTION_AUDIT + Q-ψ pilot) |
| `qpsi_cert/` | README 151 lines; qpsi_lib.py, qpsi_exact.py, 01_validate.py..06_primal_oa.py; results/01_validation.json .. 07_extra_checks.json |
| `char7_d1/` | README; s1..s9 scripts; results.json |
| `multiframe_alpha/` | README; 01..21 scripts; results/ (logs, json, adj_K6.npy) |
| `face2_level3/` | README; scripts/; results/ (census, ladder, C5/C7² runs) |
| `construct_synth/` | README; probe_keyed*.py, probe_lp_blockproduct.py, probe_optima.py + JSON |
| `spectral_synth/` | README; screen_candidates.py; results_screen.json; refs/ |
| `lit_scout/` | README, SEARCH_LOG, SOURCES_FETCHED, summary.json |
| `STEP21_SYNTHESIS.md` | this file |

All work was CPU-only; no existing source files were modified. CP-SAT job may write one more file after this report is committed.