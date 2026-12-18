# OPERATION C₇ CRASH — PHASE 4 SYNTHESIS: K2 FAILS TO CLOSE; A41-1 CLOSED; τ(2)=3 STANDS

**Date:** 2026-12-16 ~23:50 ET · **Anchor:** origin/main 8600bba · **Seats:** k2-rescue (m1-global-cert), m1-lc, theta-rank, phase3-redteam, wild-fallback.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 1. K2 (Parrilo level-2, degree-8 SOS) does NOT close the n=2 global-optimality gate

**Corrected K2** (after an equality/inequality row swap was found and fixed — see §4):

| s | candidate m₂(s) | DNN | K1 | K2 dual bound | gap (cand−dual) |
|---:|---:|---:|---:|---:|---:|
| .56 | .091162998 | .090851972 | .091080357 | .091126866 | 3.61e−5 |
| .58 | .092265388 | .090851972 | .091954625 | .092158753 | 1.07e−4 |
| .60 | .093257070 | .090851972 | .092765171 | .093122280 | 1.35e−4 |

- The valid direction is: dual-feasible point ⇒ **K2* ≤ .09312228** at .60 (dual block min eig −3.2e−13, λ_ineq≥−6.4e−22, normalized Σλ·mult4=1.000000009). The SCS primal .093126284 violates an inequality by 5.68e−4 ⇒ it is not a feasible lower bound. So **gap ≥1.35e−4** at .60.
- Chain at .60: DNN .090851972 → K1 .092765171 → K2 ≤.09312228 → candidate .093257070; gaps 2.405e−3 → 4.92e−4 → 1.35e−4. K2 removes ~73% of the K1 gap and still stops short.
- SCS times 741–836 s; status optimal (.56) / optimal_inaccurate (.58,.60); CLARABEL .60 SolverError after ~10 min. No level-2 SOS certificate exists for m>~.0931223; the K2 dual pseudo-moment is the exact obstruction (not a realizable measure). Next gate: K3 (degree 10/12) or a non-SOS argument. K3 value is unknown (3.5e−5 extrapolation is unfounded).
- Audit catch: Phase-3 k2_solve.py had the 4324 type-(1,1,1,1) rows (where c≥0 slack belongs) as EQUALITIES and the other 1201 as inequalities — swapped. Fixed k2_solve_s.py (is4 ≤; non-is4 =). Pre-fix values (.60 .093125091 etc.) are a different sound cone K2′ and are not K2; qualitative verdict unchanged.

## 2. A41-1 CLOSED for C7⁴ ⇒ L₂ ≥ 3.27208497 unconditional

- Direct Fourier Cholesky (no Q): all 35 full 1161×1161 moment blocks have min raw eig 1.32665e−11, min certified lb 6.61135e−12 (eps=0, 183 blocks); bordered 1162×1162 block lb 4.59e−12; N y₁=114.63 certified. Leakage δ_b ~1.9e−15 (2500× below margin).
- ⇒ **L₂ ∈ [3.27208497, θ]** unconditional; the AG-1 corollary becomes unconditional: τ(n)=2 infinitely often ⇒ Θ=L₂≥3.272085; any proof of Θ<3.272085 forces τ(n)≥3 eventually.
- τ(3) is not computable with present methods: level-3 C7³ has 15,444 states; the trivial-stabilizer χ-orbit gives a 15,444² complex block (3.8 GB, ~3.7e12 flops/eigh); NT-4 type-Lasserre n=5 has ~10^7 variables — not attempted. τ data stay (2,3,≥3,≥3). No uniform τ bound, no L_T<θ.

## 3. All-n M1 / LC round 2 — no counterexample, exact reductions

- T-LC-5 evaluated: product p₅ has Φ₅=5.17807 (u1) / 2.93036 (.60), Θ₅=.51204/.50794; two non-product n=5 near-KKT plateaux also Φ₅=2.71512/3.62268, Θ₅=.39076/.17259 — all positive. n=7 (823,543 states) no value below product; n=6 unchanged. No LC counterexample.
- New negative: E[Var(a|X)]≤E_q[a] is FALSE (n=5 sparse500: .97540 vs 1.10739); the 3-support-component structure is a drop artefact (u1 has 2 comps 13+8; .58 has 3 because dropping state 48 splits the 13-comp).
- Sharpest single algebraic target: 2Var_p(h)² ≥ (Var−E)⟨u,Ku⟩ (margin 22–38× at n=2; 7.09×/2.41× at n=5 plateaux) — unproved. Exact reduced inequality still Φ_n=2⟨u,(K|_T)^{-1}u⟩−(Var−E)≥0 ⇔ LC; sufficient Θ_n=2Var_p(h)−(Var−E)≥0.
- P1 remains [Numerical] n=3–6; second-order is automatic; no global proof.

## 4. Other Phase-4 results

- **Wild fallback:** K2 degree ladder DNN→K1→K2 gaps .002405/.000492/.000132, ratios .204→.268; SP_sub (entropy-constrained reformulation) at n=2,.60: no feasible p with H<H*=2.735466 by 103-start SLSQP; CS criterion; killed shortcuts. If K2 fails ranked: K3/tighter K2 → θ-rank close A41-1 → O(C7) complement gate → D_pc(7,3) → mixed-LM Ψ76 → Branch A.
- **Red-team corrections:** weak-duality direction in k2-rescue was reversed (only K2*≤.0931223 is certified); orientation issue confirmed; m1-lc sign typo (Φ1/Φ2 are Ψ); “any n=5 KKT with Φ<0” must be a GLOBAL minimiser; “CS stronger than Θ” reversed (Θ⇒CS); K3≈3.5e−5 is 3-point extrapolation not a bound.
- **Phase-3 red-team corrections adopted:** conditional Θ≤3.31011 (c=.14164), 3.30725 (c=.181535); interval 3.30972/3.30671; DNN frozen θ⁻²; u1 face 24-dim; homology β6=125,β7=392.

## 5. Where this leaves the programme

- **M1:** n=2 global optimality remains OPEN; K2 fails by 1.35e−4. The n=2 gate has resisted DNN, K1, K2, KKT shifts, KKT-MILP. All-n LC/P1 remain unproved; no counterexample. M1 is not dead but the next step is either K3 (expensive; no bound) or a different certificate idea.
- **θ-rank:** A41-1 is now closed (a real milestone: L₂≥3.27208497 unconditional); τ(3) is blocked by a 15,444² block.
- **No corridor move.** No bias/arithmetic/Face-I route.
- **Recommendation:** stop the SOS degree ladder at K2 unless a cheaper certificate idea appears; put the next effort into (a) proving the all-n LC/P1 inequality (the actual bottleneck; finite gates are not the proof) and (b) a new mechanism / θ-rank representation-reduced τ(3) idea. Open a fresh mechanism court if both stall.
