# OPERATION C₇ CRASH — Phase 5 · seat `red-team5` (task-72): audit, verified numbers, falsifiers

**Seat:** red-team5 · 2026-12-16/17 · anchor origin/main `4ab9c35` · wick, CPU only, no commits · `research/operation_c7_crash/phase5/red-team5/README.md`
**Read:** PHASE5_BRIEF; PHASE4_SYNTHESIS; phase1/itgap-proof; phase3/{m1-lc,m1-sp5,m1-global-cert,phase3-redteam,theta-rank}; phase4/{m1-lc,phase3-redteam}; phase5/{m1-lc,theta-rank} and in-flight seat probes as posted.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ = 3.3176672073940954. Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. ‘my check’ = independent code `/tmp/rt5` on wick. No corridor move.

## 0. ONE SCREEN

1. **Two in-flight Phase-5 errors found and fixed after message.** E1: the phase-5 `m1-lc` ‘exact ANOVA’ (E[r|X]=0; Var_q(a)=2Var_p(h)+2⟨u,Ku⟩+Var_q(r)) is false; retracted its (I)+(II)⇒CS route; correct identity is Var_q(a)=2Var_p(h)−2⟨u,Ku⟩+Var_q(r). E2: ‘P1 fails at s=.62’ is an artefact of a stale n=1 local minimum; the true n=1 change is a first-order transition at exactly s=1/φ=.6180339887; at .62 P1 still holds in value (m₃=m₁m₂ to 7e−18), while the minimiser is not a product. Neither error moves the corridor.
2. **Everything else I recomputed matches**: the envelope–response identity, n=2 Φ/Θ/CS terms, the corrected conditional constants (3.307251 P3 / 3.306710 interval at c=.181535; 3.310107 / 3.309808 at c=.14164), the theta-rank block inventory, and the Phase-5 corrected covariance identity.
3. **LC/P1 is a conditional chain, not a proof.** Global optimality of the n=2 branch (K2 dual gap 1.35e−4 at .60), the worst-case-over-argmin Δ₂≥c (24-dim u1 face), and SP for all n are all still open; every n≥3 ‘LC/P1’ datum is evaluated at the product point (or two non-global n=5 plateaux), so it is not independent evidence.
4. **This Phase 5 also unmasks a boundary:** with the correct n=1 branch, LC/P1 may extend past .60 to 1/φ=.618034; the conditional P3 bound at s₀=.62 with c=Δ₂(.62)=.157282 would be 3.30570 (vs 3.30725 at .60). Untested at n≥4; flagged for the LC/P1 seats.
5. **5 fooling modes (§5), 5 untested assumptions (§6), 12 concrete falsifiers (§7).**

## 1. INDEPENDENT CHECKS THAT PASS (‘my check’, /tmp/rt5)

### 1.1 Envelope–response identity and n=2 terms

I rebuilt W_s^{⊗2} (49×49) and q=p_x p_y W_xy/m from scratch, h=(W∘a)p/m, K_xy=p_yW_xy/m, and inverted K|_T after symmetrising `K̃=diag(√p) K diag(1/√p)` (the raw K is not symmetric; `eigvalsh(K)` gives spurious negatives; use the similarity). Results reproduce Phase 4 exactly:

| s | m₂ | E | VE | Var_p(h) | ⟨u,Ku⟩ | ⟨u,K⁻¹u⟩ | Φ₂ | Θ₂ | CS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| u₁* | .090851972 | .388068 | .016223 | .095851 | .033380 | 1.235787 | 2.455352 | .175480 | 33.93 |
| .58 | .092265388 | .329373 | .013062 | .091027 | .040671 | .543360 | 1.073657 | .168992 | 31.19 |
| .60 | .093257070 | .299809 | .016338 | .093672 | .048860 | .664502 | 1.312665 | .171005 | 21.98 |

(*stored u1 row, s rounded to 6 dp.)  (log m₂)″=−Φ₂/s² reproduced by central differences: .60 −3.646290 vs −3.646289 (rel 4e−7); .58 −3.191610 vs −3.191610; u1 −7.97248 vs −7.97246. Symmetric K spectra: .60 min .002496 max 1 (mult 1), .58 min .005889, u1 min .01117; no negative eigenvalue, so K|_T∈(0,1] on these branches. n=1 .60: Φ₁=.305038, Θ₁=.165951. Θ⇒CS⇒Φ verified (CS ratios above).

### 1.2 Conditional-bound arithmetic [Numerical]

With Λ(s₀)=F_{s₀}^{-1}(c), F_s(x)=h₂(x)+x ln(2s), and the corrected P3 factor (1−u1/s₀) (Phase-3 audit):
- c=.181535: x=.04188780, I=.00314451 → **Θ≤3.307251**; interval ∫F_s^{-1}(c) ds/s=.00330802 → **3.306710**.
- c=.14164: 3.310107 (P3) / 3.309808 (interval).  s₀-scan: .60 is best (e.g. .5993→3.307354, .5963→3.307792); no hidden better s₀ in the data.
- At s=.62 on the corrected n=1 branch: Φ₁=.090473, Φ₂=.719376, Φ₃=.809848 (block sum), Θ₁=.090473, Θ₂=.169007, Θ₃=.259480; interval bound .00387861→3.304824. Reproduced with the spectral K inverse (a pᵀv=0 bordered solve gives Φ₂=.287 — wrong; see §4).
- K2-gap robustness: at the K2 dual lower bound m₂=.09312228 (instead of candidate .09325707), Δ₂ would fall only .181535→.180878 (x→.0416896: P3 3.307300, interval 3.306762) *if the same entropy*. To kill Δ₂≥.18 this way needs a minimiser with H<2.733842 at that m. The value gap alone is harmless; an entropy-drop candidate is the danger. [Numerical]

### 1.3 θ-rank count check (read-only) [Numerical]

From `l3_c73_reduction.json`: 65 blocks; Σd=308880=20·15444; Σd²=2.107e9; Σd³=1.757e13; each χ-orbit’s dims sum to 15444; orbit sizes sum to 343; only the [1,2,3] orbit (|H|=1) carries a 15444 block. I brute-counted C₇³: 4459 edges, 54194 non-adjacent pairs =158·343, 5,242,755 independent triples =15285·343 ⇒ K=1+158+15285=15444 ✓. I did not re-derive the character multiplicities m_ρ (only their consistency sums) nor re-run any Las₂/Las₃ SDP.

## 2. ERRORS FOUND (both accepted by the authors)

### E1 [Refuted → corrected] Phase-5 m1-lc ‘ANOVA decomposition’

With q(x,y)=p_xp_yW_xy/m, h=E_q[a|X], E=E_q[a], r:=a−h(X)−h(Y)+E, the claim E_q[r|X]=0 is false: **E_q[r|X]=E−(Kh)(x)**; at n=2, s=.60, max|Kh−E|=.2953 (Kh∈[.0628,.5952]). Numerically Cov(h(X),r)=Cov(h(Y),r)=−⟨u,Ku⟩=−.048860; **Var_q(r)=.226525** (not .03108). Correct identity (verified to 3e−15):
   **Var_q(a)=2Var_p(h)−2⟨u,Ku⟩+Var_q(r)**,  not +2⟨u,Ku⟩.
The report’s Var(r) column was the residual `Var−2Var(h)−2Kuu` of the assumed identity (their script sets rr=Var−2varh−2Kuu; no r is built); ‘verified to 1e−15’ was arithmetic consistency with a false premise. Consequences: the two-inequality route (I) Var(r)≤E & (II) ρ≤.618 ⇒ CS is withdrawn, and (I) actually FAILS at the n=5 sparse500 plateau (true E−Var(r)=−.18065, not +.5258); n=2 margins are only .073–.109 (not .24–.27). The corrected sufficient condition δ:=Var(r)−E≤2Var(h) ⇒ CS holds at all reported KKT points; ρ values unchanged. m1-lc rewrote its README after my message. [my check]

### E2 [Refuted as stated] ‘P1 fails at s=.62’ (Phase 1 → repeated in Phases 2–5)

At .62 the stored `p1_0.620000` (support {1,2,3,4,6}) has m₁=.309240164, H=1.503815, Δ₁=.330178 — it is only a local minimum. Exhaustive support search over all 127 subsets plus 100 random PG give the global n=1 minimum on **support {0,1,3,5}: m₁=.309160305, H=1.358027, Δ₁=.184132** (W_S≻0; Wp−m≥0, max .074). With this m₁,
- m₁·m₂(.62)=.029098808008 = recorded p₃ value .029098808007 to 7e−18 (m₂=.094122070344, KKT resid 1.6e−14);
- Δ₃=.1662318 =(Δ₁+2Δ₂)/3 exactly; the quoted ‘product .2149’ was (Δ₁_old+2Δ₂)/3;
- the stored p₃ is KKT (on-support resid 1.1e−13, complement slack 7.9e−5) but **not a product** (unfolding singular-value ratio .313).
The n=1 branch crossover is exactly **s=1/φ=.6180339887499** (branch m₁=(1+s−s²)/(5−s−s²) for s<1/φ, (1+s)/(2(2+s)) for s>1/φ). Continuing the .62 p₃ upward (warm PG) gives m₃/(m₁m₂)=1.0000000 through .65 (.66: +1e−7, .67: +2e−7), d²log m₂=−1.9…−2.6 and d²log m₃=−2.1…−2.7 for .622–.645 (concave), and slopes drop across .618. Downward it meets product at 1/φ (at .618 ratio 1.0000045; at .617 1.00013). So: P1‘s **value** equality holds at .62 (with a non-product minimiser); the record’s reason for the [u1,.60] window is invalid, and **LC may extend to 1/φ**. If extended, s₀=.62 with c=Δ₂(.62)=.157282 gives x=.034446, I=.0036136 → Θ≤**3.30570** (conditional). Not yet tested at n≥4 or off-grid; handed to lc-proof/p1-proof/root.

## 3. ATTACK ON THE LC/P1 EVIDENCE (what is still not proved)

1. **The chain has ≥4 unproved links, not one.** (A) global optimality of the n=2 branch on [u1,.60] (K2 dual .09312228 at .60 vs candidate .09325707; gap 1.35e−4; .56 gap 3.61e−5; K2 fails); (B) LC (all n) or P1; (C) SP: ∃s₀,c ∀n Δ_n(s₀)≥c with Δ_n=min over *all* minimisers; (D) the entropy–slope arithmetic (P3). Phase-5 has produced no proof of any; the corridor is unchanged. ‘LC/P1 is THE bottleneck’ is a strategy statement, not a theorem — even granting it, the corridor does not move until (A) and (C) are closed.
2. **‘SP n≤5 computed’ overstates it.** SP is a ∀n lower bound on the *minimum over argmin*. What exists is the value at the found point: Δ₁=.3284/.3305, Δ₂=.2240/.1815, Δ₄=.1815, Δ₅=.2113/.2383 (u1/.60). There is no lower bound over p with pᵀW^{⊗n}p≤m; `SP_sub` at n=2,.60 (min H s.t. pᵀW₂p≤m_c) was only screened by SLSQP (103 starts, min H 2.735529≥2.735466). At u1 the argmin face is 24-dimensional and stored H=2.846534 is the smallest of only 300 sampled vertices (H∈[2.916,3.100]) — worst-case Δ₂=.224005 is unproved.
3. **Testing LC at the product point is testing P1.** For n≥3 the only exact KKT point evaluated is p₁⊗p₂^{...}; Φ=additivity of n=1,2, so no independent evidence. The two n=5 plateau points are non-global (duals slack −7.1e−7 / −2.4e−6) and m₅ is 4.66e−5/4.99e−5 above product: a negative Φ there could only refute the local-branch inequality, not LC. At .60 all 8 random n=5 starts land +4.65e−5…+5.44e−5 above m₅ and never find p₅ (basin narrow). Same for n=6,7: only product KKT.
4. **P1 at n≤6 is local.** All tests are KKT/Hessian at p₁⊗p₂^{...}; second order is automatic (W_S≻0 ⇒ tensor PD). λ_min^tan at n=5 falls ×2 per +.02 s (2.704e−4 at .60), and no global lower bound exists at n=5–7. n=7 is FISTA only.
5. **Smoothness/end point.** Exact LC₂ Sturm covers two phases on (u1,.60) and is conditional on (A). At the phase cusp s*=.563546176 I find left slope .6180434 vs right .6177595 (concave; numeric, not exact Sturm). At u1 all 28 complement dual slacks are 0 (24-dim face) — the branch is non-smooth, n=1 LC is [Proved] for all graphs but the n=2 Sturm branch starts at a non-smooth point.
6. **Numerical conditioning is adequate but not free.** K|_T smallest eigenvalue .002496 (.60,n=2), .0112 (u1), 1.25e−5 / 9.09e−5 (n=5 plateaux): cond(K̃) up to ~4e5, yet ⟨u,K⁻¹u⟩ is stable (FD agreement 1e−7…1e−6 at the Φ margins used). No Newton-certified interval arithmetic; all Σ, eig, solves are float64.
7. **Margins shrink with n.** CS ratio: 22–38× (n=2) → 7.09× (n=5 dir1) → 2.41× (n=5 sparse500); Θ 0.165–0.175 (n=2), .173/.391 (n=5 plateaux); δ-margin 2Var(h)−δ .26 at n=2 → .43 (sparse500). No new inequality margin was measured at n≥6. These are the *only* non-product KKT points in existence; the trend is one more reason to demand a proof rather than ‘no counterexample’.

## 4. OTHER PHASE-5 SEATS: WHAT SURVIVES AUDIT (posted 23:58–00:06 ET)

- **mechanism-hunter** — four cards, none a bound. **MH-1 EXCH-θ** (exchangeable θ-design consistency: if the P_k meet the consistency polytope trivially at finite k then Θ<θ) is the only new *test*, but it is [Idea] and its own text concedes the Λ_k definition (theta body inside Λ_k) is not recovered and its guess gives Λ₁(uniform)=0≠logθ; I could not verify any number. It becomes a claim only if E5’s block-Marton necessity is written with its almost-all/limsup quantifiers + compactness; otherwise the consistency condition is a construction target, not an obstruction. Calibration: C₅ must be consistent (θ-tight code exists), G₂₇ not overkilled. Falsifiers: recover Λ; is P₁={uniform}? solve max{Λ₂(q): π₁q uniform}: <2logθ would give Θ<θ; if feasible go to k=3. **MH-2** (Λ-defect) is conditional on MH-1. **MH-3** PROFILE-DP has no state-space estimate (likely infinite — its own kill). **MH-4** is self-refuted (D-bincount mean 2.8653 vs uniform 5·4/7=2.857; no lever). The no-go digest matches Phases 0–4; no error found.
- **proof-architect5** — quantifier normal form + Theorem F, and independent reproduction of E2. I verified its .62 Φ/Θ numbers (Φ₁=.090473, Φ₂=.719376, Φ₃=.809848; Θ₁=.090473, Θ₂=.169007, Θ₃=.259480) and the .62 interval bound .00387861 → 3.304824. Its T={1ᵀv=0} warning is correct: a pᵀv=0 bordered solve gives Φ₂=.287 at .62 instead of .719 (pitfall is real). Two slips: (i) its (O) as displayed reads ‘… ∧ Δ_n(s₀)≥c ⇒ Θ≤θ exp(−c(1−u1/s₀))’ — missing F_{s₀}^{-1}: at c=.1815 that formula gives 3.2726, not 3.30725 (its quoted numerics and (O′) are right: there c is a Λ-bound). (ii) its (T)-failure uses the n=5 dir1 plateau (near-KKT, non-global), which it labels correctly. Theorem F is conditional on G2 and P1 only — correct as stated. No new mechanism.
- **lc-proof** — spectral form + truncation hierarchy. I verified the algebra: Φ_n=Θ_n+2Σ_{j≥1}c_j²(1/λ_j−1) and Φ_n=Θ_n+2Σ_{m≥1}⟨u,(I−K)^m u⟩; C_m↑Φ_n; C₁=Θ_n+2(V_h−⟨u,Ku⟩)=2V_h+E−Var_q(r)=m1-lc’s δ≤2V_h condition. I recomputed C₁ from the table: .26063 (n=2 .60), .62036 (dir1), .42851 (sparse500), .65314 (product point) — matches. Identities Θ=2⟨u,Ku⟩+E−Var(r) and Θ=2V_h+Σμ_i²−2Σ_{i<j}Cov_q(a_i,a_j) are correct; the support-formula log-concavity proof for arbitrary symmetric A_S is correct (sum of log-convex terms). I did not re-run the n=2 support-formula 32/66 failure or the lumpability numerics. No error found; no new proof (C₁ is the same δ≤2V_h already recorded, C_m is its monotone hierarchy).
- **theta-rank, m1-lc** as in §1.3 and E1. **Not posted by 00:07**: p1-proof, lc-adversary (still running; their /tmp probes are pre-claims: n=5 search at .62 with corrected p1; 33-code continuation from .62). No claim to audit yet.
- **Overall**: no new mechanism passed the calibration standard. The only new object is MH-1 (needs definition recovery + a finite SDP before it is falsifiable), plus the E2 window extension (LC/P1 may hold to 1/φ).

## 5. FIVE WAYS WE’RE FOOLING OURSELVES (Phase 5)

**F1 — Arithmetic consistency with an assumed identity passed off as verification (the ANOVA episode).** `Var(r)` was *defined* as Var−2Var(h)−2Kuu then reported as verified to 1e−15; the actual residual has E_q[r|X]=E−Kh(x)≠0 and Cov(h(X),r)=−Kuu. The whole (I)+(II)⇒CS chain came from the wrong sign. Whenever a new ‘decomposition’ appears, demand the actual residual and its orthogonality test, not a residual-of-formula column.
**F2 — Calling LC/P1 ‘THE bottleneck’ while three other gates stay open.** Global n=2 optimality (K2 gap 1.35e−4), worst-case-over-argmin Δ₂≥c, and SP all-n remain. Conditional numbers 3.307251/3.306710/3.310107 are not bounds; even a complete LC/P1 proof leaves the corridor unchanged until (A) and (C) close. Do not let the vocabulary of progress (‘the bottleneck’) substitute for a corridor move.
**F3 — Treating evaluations at the product point as LC evidence.** At n≥3, Φ/Θ are computed at p₁⊗p₂^{...} (additivity, i.e. only n=1,2), or at two non-global n=5 plateaux. This tests the product branch, not LC. Random searches never reach the product basin (all +4.65e−5…+5.44e−5 above at .60) — so ‘no counterexample’ is about a neighbourhood, not an all-n statement. This repeats Phase-3 F3 but Phase 5 added no non-product minimiser.
**F4 — Data-selected window and a stale branch: the .62 boundary was wrong.** The whole [u1,.60] window was justified by ‘P1 fails at .62’, which came from using a local (not global) n=1 minimum. The true n=1 transition is exactly s=1/φ; with the correct m₁, P1 value holds at .62 and LC likely extends to 1/φ (conditional bound ~3.30570). A boundary you did not recompute with the global minimiser is not a boundary. Re-do all .60–.62 boundary claims (n≥4 untested).
**F5 — Margin inflation from n=2 to n=5.** CS margins 22–38× (n=2) → 7.09× → 2.41× (n=5); λ_min^tan ×2 per +.02; only the product is KKT at n≥6. Comfortable n=2 margins do not imply all-n truth, and no non-product point at n≥6 exists to measure. Demand the inequality at an n≥6 minimiser or a proof, not a table of n=2 numbers.

## 6. FIVE UNTESTED ASSUMPTIONS (Phase 5)

**U1 — Worst-case Δ over ALL minimisers.** Δ_n is a min over argmin; P1 value equality does not imply Δ_{2k}=Δ₂. At u1 the optimal face is 24-dimensional (H from 2.8465 to 3.100 sampled); at n≥3 entropy-minimality among minimisers is assumed. A lower-H minimiser at the same m kills SP immediately.
**U2 — Global optimality of the n=2 branch (and n≥3).** All LC₂ Sturm, Δ₂, SP inputs are conditional on the candidate being the global minimiser. K2 fails (dual gap 1.35e−4 at .60). No Phase-5 seat touched this gate; no copositive/SPN certificate, no branch-and-bound. K2-gap robustness says only the *value* part survives (Δ₂→.180878 if H unchanged).
**U3 — P1/LC on the continuum and beyond .60.** Checked only at 4–7 s values, n≤6/7, with local methods. The correct window boundary is now 1/φ (E2), not .60; no n≥4 evidence in (.60,1/φ), no proof in s. P1‘s minimiser-product form already fails at 1/φ while value equality persists — which statement is being used where must be stated explicitly.
**U4 — Smoothness / non-degenerate K on the global branch.** Φ_n=2⟨u,(K|_T)^{-1}u⟩−VE assumes K|_T≻0 and differentiability. At u1 zero dual slack (24-dim face); at s* a kink (concavity there only numerically verified); min eig K can be 1e−5 (n=5). If K|_T has a zero mode, Φ is defined only by a limit; no proof it is.
**U5 — KKT-locality of all evidence.** All Φ,Θ,CS evaluations are at stationary/local points; no global minimiser at n≥3 is certified, and a global minimiser could sit on a different support (indeed p₃(.62) did). Stress tests show CS/Theta fail for arbitrary p (sparse; dense Dirichlet fails (II)), so KKT is essential and untested at the global n≥3 minimiser. (Also: no Phase-5 mechanism has yet been tested against C₅/G₂₇/W32.3.)

## 7. CONCRETE FALSIFIERS (cheap → expensive; all currently unobserved)

| # | test (exact) | cost | if found |
|---|---|---|---|
| T1 | n=2 global: any p∈Δ with pᵀW(.60)^{⊗2}p < .09325707017 (or K3 degree-10 SOS or copositive cert) | cheap–moderate | kills (A), hence LC₂/Δ₂/SP |
| T2 | SP_sub n=2 .60: any p with pᵀW₂p≤.09325707017 and H(p)<2.7354658 | cheap SLSQP | kills Δ₂≥.18 / SP (103 starts: none) |
| T3 | u1 face: a minimiser with H<2.846534 or η<.304658 (LP vertices; min concave at vertex) | cheap | kills Δ₂(u1)=.224005 |
| T4 | P1 n=5/6/7: any p with pᵀW_s^{⊗n}p < m₁m₂^{⌊n/2⌋} at s∈[u1,.60] | moderate | kills P1 (all starts ≥ product so far) |
| T5 | LC: any (global) minimiser/KKT point with Φ_n<0 i.e. (log m_n)″>0 (a non-product point at n≥5) | moderate | kills LC; only product points tested |
| T6 | Θ or CS: any KKT point with Θ_n<0 or CS<1 (new KKT point) | cheap eval | refutes sufficient route only (CS min 2.41× at sparse500) |
| T7 | exact rational one-sided Sturm at s*=.563546176 (left slope ≥ right) and at 1/φ | moderate | kills LC₂ (currently only numeric) |
| T8 | LC beyond .60 on corrected n=1 branch: d²log m_n<0 at .622–.645 for n=2,3 (seen); need n=4,5 and endpoint .618 | cheap–moderate | if holds: conditional bound →3.30570; if fails: window ends |
| T9 | θ-rank: 423-dim B₃-trivial type relaxation or χ=0 10-block relaxation at n=3 (≤3042) | moderate | value 33 ⇒ τ(3)=3; >33 inconclusive |
| T10 | K3 at .60 or rationalised K2 dual | expensive | closes global-optimality gate if ≤.09325707 |
| T11 | worst-case Δ at n=5: any KKT point (not plateau) with Φ₅<0; polish the 2 plateaux to exact KKT | cheap | defines the n=5 LC test properly |
| T12 | boundary check of the n=1 transition exactly 1/φ (algebraic identity) and whether p₃(.62) is an orbit-average of products | cheap | fixes the correct window and P1 statement |

## 8. REPRO (wick, /tmp/rt5)

`verify_core.py`,`verify_core2.py` (envelope identity, K spectrum, FD); `verify_anova2.py`,`check_anova_orth.py` (E1); `verify_bounds.py`,`scan_s0.py` (conditional arithmetic, s₀ scan); `check_m1_62.py`,`inspect_62*.py`,`support_cross.py`,`continuation_p1*.py`,`continue_down.py`,`lc_beyond62*.py` (E2, correct n=1 branch, LC .62+); `verify_trank2.py`,`count_states.py` (θ-rank inventory); `check62resid.py`.
Files: only this README written; no commits; CPU only. The two corrected Phase-5 READMEs (m1-lc, and the E2 note sent to lead/p1-proof/lc-proof/lc-adversary) supersede their pre-audit text.
