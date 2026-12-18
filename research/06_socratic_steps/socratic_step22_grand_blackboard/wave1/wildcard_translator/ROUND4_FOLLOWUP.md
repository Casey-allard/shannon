# Step 22 — Round 4 follow-up: seat `wildcard_translator`

**Date:** 2026-12-16 ~17:35 ET · **Round:** 4 (read `ROUND3_SYNTHESIS.md`, updated ledgers/blackboard, `coding_hierarchy/ROUND3_DEEP.md`, `spectral_architect/ROUND3_DEEP.md`; checked the n=4 tracial job).
**New files (this seat dir):** `10_theta_ceiling_sdp.py`, `11_affine_prediction.py`, `12_theta_ceiling_search.py`, `results/07_round4_summary.json`. No commits; no other seat dir written; no new long job started.
**Status of the running job I checked (not mine):** `rep_tracial_quantum/r3_n4_run.py` PID 1034847 alive at 17:30 ET (15.7 GB, 624% CPU, started 17:12); `r3_n4_result.json` not written yet, log ends at 'blocks built 25.6s'. Left running, not touched.

## 0. Bottom line

1. **θ-ceiling attack: the q-independent LP-witness proof route is impossible (SDP-infeasible).** The scalar C7² θ-ceiling inequality is (∗) `∀q≥0: max_{a∈LP} qᵀG diag(a)Gᵀq ≥ θ² qᵀ diag(1/D) q` (G_{ωt}=g_ω(t), D_ω=dim V_ω; coding_hierarchy R3). A natural sufficient certificate is one LP-feasible `a` with `G diag(a)Gᵀ ⪰ θ² diag(1/D)` (then (∗) holds for all q at once). CVXPY/CLARABEL: **infeasible**; max over a∈LP of λ_min(G diag(a)Gᵀ−θ²diag(1/D)) = **−3.28323** (at the LP optimum a*: −4.36336). By minimax, no linear-in-a / averaged-over-vertices argument can prove (∗): a proof must use an `a(q)` that genuinely depends on q (their LP-vertex route is the right shape). No counterexample q found: 20,000 Dirichlet samples min 11.0899; DE min 11.00703; the three attaining profiles e_(triv,V1), e_(triv,triv)+, e_(V3,V3)+ give θ² exactly. So θ-ceiling stays [Numerical], and the cheap proof idea is closed.
2. **mixed-LM affineness: a new sharp, falsifiable consequence.** If f(θ)=log Θ_mix(θ) is affine then f(1/2)=(logθ+logΘ)/2, i.e. **Θ = Θ_mix(1/2)²/θ**. The θ=1/2 lower-bound sequence (2,1),(4,2),(6,3) = 3.2121126, 3.2510340, 3.2723437 (spectral_architect R3) Aitken-extrapolates to 3.298128 ⇒ **implied Θ ≈ 3.278704**. Consistent with the corridor (Θ_lo=3.258841; chord_lo at 1/2 =3.288122 < 3.298128 < θ). **Falsifiable:** if any future lower bound on Θ exceeds 3.2787, affineness is false; if Θ is pinned to a different value, affineness is false. All non-extrapolated cells give implied lower bounds ≤3.24962<Θ_lo (consistent).
3. **No new out-of-field mechanism this round** (two concrete attacks instead; nothing out-of-field survived the earlier kills).

## 1. θ-ceiling attack — detail and numbers

**Setup (coding_hierarchy R3, reproduced from their data).** `ty` = 10 orbital types at C7²; `a` runs over the Delsarte LP polytope P = {a: a_i0=1, a_edge=0, a≥0, φa≥0}; G_{ωt}=g_ω(t) (10×10 spherical-function matrix from their `get_phi('triv')`); D_ω = dim V_ω = (4,4,4,8,8,8,1,4,4,4). Then K_t(q)=(qᵀG)_t² and Σ_t a_t K_t(q)= qᵀ G diag(a) Gᵀ q. Their sharpened bound is `B_sharp(q)=Δ(q)^{-1} max_{a∈P} qᵀG diag(a)Gᵀq`, Δ=Σ q_ω²/D_ω; the θ-ceiling conjecture at C7² is equivalent to

(∗)  for all q≥0:  max_{a∈P} qᵀ G diag(a) Gᵀ q ≥ θ² qᵀ diag(1/D) q.

**What I tested (script `10_theta_ceiling_sdp.py`).** A sufficient condition for (∗) that would avoid the q-dependent LP: ∃a∈P with `M(a):=G diag(a) Gᵀ − θ²diag(1/D) ⪰ 0`. Solving `max_{a∈P, t} t s.t. M(a) ⪰ tI` (CVXPY 1.9.3 / CLARABEL):
- status **optimal, t* = −3.2832271 < 0** ⇒ `M(a)⪰0` is infeasible.
- at the Delsarte LP optimum a* (LP value 11.006915699=θ²): λ_min(M(a*)) = −4.3634.
- (check: with a fixed a* the LMI is feasible exactly at t=−4.3634, so the SDP is well-posed; a sign slip in an earlier draft was caught by this check.)

**Interpretation.** A convex combination of LP vertices is LP-feasible, so 'average over vertices' is the same SDP and is also excluded. By LP/SDP minimax there is a probability distribution μ over profiles q such that E_{q∼μ} qᵀM(a)q<0 for every a∈P: the obstruction is a *mixture* of q's, which is why no single q defeats all a. Hence any proof of (∗) must use a q-dependent a(q) (exactly their 'enumerate LP vertices and verify a finite collection of quadratic forms' route); the cheap one-witness route is closed.

**No counterexample (script `12_theta_ceiling_search.py`).** Rebuilt Gom/Dvec and B_sharp(q): the three θ²-attaining profiles e_(triv,V1), e_(triv,triv)+, e_(V3,V3)+ reproduce B_sharp=11.006916 exactly; 20,000 Dirichlet(0.4) random q → min 11.08990; differential evolution (bounds ±6 on logits, maxiter 60, popsize 15) → min 11.00703 at q≈e_(triv,triv)+. **No q with B_sharp(q)<θ² found**; consistent with R3's claim. Caveats: the SDP result is about the scalar C7² family only, and infeasibility of a *sufficient* condition does not refute (∗); `Gom` was rebuilt from `coding_hierarchy`'s own data (LP value and three attaining profiles match to 1e−15).

## 2. mixed-LM affineness — a sharp consequence (script `11_affine_prediction.py`)

Let θ=k/d, f(θ)=log Θ_mix(θ); f(0)=log θ, f(1)=log Θ, and f(θ)≥(1−θ)logθ+θlogΘ = chord(θ) (theorem). 'Affineness' means equality. Consequence at θ=1/2:

    f(1/2) = (logθ + logΘ)/2  ⇒  Θ_mix(1/2) = sqrt(θΘ)  ⇒  Θ = Θ_mix(1/2)^2 / θ.

The θ=1/2 diagonal lower bounds from spectral_architect Round 3:

| (d,k) | Ψ_{d,k} | Ψ^{1/d} |
|---|---:|---:|
| (2,1) | 10.3176672074 | 3.2121126 |
| (4,2) | 111.708451 | 3.2510340 |
| (6,3) | 1227.873077 | 3.2723437 |

Aitken Δ² on these three: **3.2981280** ⇒ **Θ_implied = 3.2787039**. (chord_lo at 1/2 using Θ_lo is 3.2881224; θ=3.3176672; so the extrapolation is inside the allowed window.)

- **Falsifiable prediction:** affineness ⇒ Θ≈3.2787 (via this 3-term Aitken estimate; heuristic, no error bar). Any future lower bound Θ_lo>3.2787 kills affineness. Conversely a matched upper bound Θ<3.2787 would also kill it.
- Other cells give weaker implied lower bounds (affineness ⇒ Θ ≥ them): θ=1/4: 3.1810; 1/3: 3.1958; 1/2: 3.2276 (from (6,3) only); 2/3: 3.2458; 3/4: 3.2075; 5/6: 3.2496. All ≤ Θ_lo=3.25884 (consistent, as they must be).
- This also explains the R3 'consistency': finite-d lower bounds always sit below the chord, so *no* finite-d lower-bound computation can refute affineness; only an upper bound on Θ or a proof of f≤chord can.
- **Why this matters for the decision:** if affineness were proved, Θ would be computable from the θ=1/2 limit (an all-d object still open), and the corridor's lower end could be tested against 3.2787. A cheap next datum: Ψ_{8,4} (7⁸ states; would add a 4th term to the θ=1/2 sequence and shrink the Aitken error).

## 3. Disposition / next

- **θ-ceiling**: now 'numerically true for the scalar C7² family, single-witness proofs excluded (SDP infeasible, t*=−3.28323), no counterexample q'. To finish it one needs the q-dependent LP-vertex argument (or a structured m≥2 frame against it). Lower priority than tracial n=4.
- **affineness**: stays open; new prediction Θ≈3.2787 (from θ=1/2 Aitken). If tracial n=4 or any other route sharpens Θ_lo past 3.2787, affineness dies.
- **Round-4 ranking of live items (unchanged):** 1) tracial n=4 (running; read `r3_n4_result.json` when it lands); 2) mixed-LM affineness (now with a falsifiable prediction); 3) θ-ceiling/frame-profile (weakened further); char-7 7-integrality and α(U_lowe_K6) remain unattempted/inconclusive.
- No new out-of-field mechanism survived; no files outside this seat dir touched.
