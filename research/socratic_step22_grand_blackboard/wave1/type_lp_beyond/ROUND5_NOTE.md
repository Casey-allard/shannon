# Step 22 Round 5 — `type_lp_beyond` ROUND5_NOTE

**Seat:** type_lp_beyond (task-17) · 2026-12-16 · anchor `a88fca1`/`110162c` · wick CPU only ≤8 threads, no commits.
**Read:** ROUND4_SYNTHESIS; `coding_hierarchy/ROUND4_FOLLOWUP.md` + `ROUND3_DEEP.md`; `spectral_architect/ROUND4_FOLLOWUP.md`;
`wildcard_translator/ROUND4_FOLLOWUP.md`; `rep_tracial_quantum/ROUND5_TRAcial.md`; `char7_probe/ROUND4.md`; ledgers/blackboard.
**New files:** `r5_oa_ceiling.py`, `r5_oa_ceiling_opt.py`, `r5_oa1_info.py`, `r5_oa1_ceiling_more.py`,
`r5_exactsizelp.py`, `r5_mixedlm_sym.py` (+ `results/r5_*.json`). README/ROUND2_CROSS untouched.

## 0. Headline

- **OA strength does NOT break the θ-ceiling at d=2.** Take the θ-ceiling's LP-sharpened scalar family
  `B_sharp(q)=D_eff(q)·max_{a∈P0}⟨K(q),a⟩` (coding_hierarchy R4: min=θ² via 138 vertices + DNN) and add the
  Q-ψ OA(1) cell equalities → polytope `P1`. P1 has **13 vertices** (vs 138), a **unique LP-optimal vertex**
  (sum = θ² = 11.006915699); `min_{q≥0} B_sharp^{OA1}(q) = θ²` exactly (NM/DE; 200 random q min 11.0275; local
  perturbations around e0,e6,e9 do not decrease). So the θ-ceiling persists for the OA-sharpened profile family.
- **Exact-size LP vertices:** P0∩{Σa=11} has 37 vertices, P0∩{Σa=10} has 45; min_q B_sharp = 11 and 10 exactly
  (attained at q=e6 where K≡1) — the profile family just returns M; no improvement.
- **The vertex-enumeration no-go is family-specific, not automatic.** For P0 the copositive PSD-mixture DNN
  certificate exists. The same ansatz over P1's 13 vertices is **SDP-infeasible** (CVXPY/CLARABEL). So the
  OA(1) θ-ceiling statement is numerical-only so far — no certificate of the same shape.
- **Mixed-LM cross:** the D7≀S2-symmetrised mixed-LM kernel is type-invariant; its Motzkin–Straus identity
  `⟨a,K_sym⟩=1` is **LP-implied** (min=max=1.0 over P0). No LP-sharpened mixed-LM cut arises from it.
- **General no-go answer:** LP-vertex enumeration reduces “∀q: LP-sharpened bound ≥ LP value” to finitely many
  quadratic inequalities over vertices. It is a per-family finite certificate; it needs the bound to be
  *linear in the pair-law a* and cannot see nonlinear constraints (idempotence CS, exact-size integrality).
  It is not a universal theorem: a different profile family can still beat the LP.

## 1. OA(1)-sharpened θ-ceiling at d=2 (the computation)

Setup (coding_hierarchy R3/R4 data): ty = 10 orbital types; P0={a≥0, a_edge=0, a_{i0}=1, φa≥0};
G=10×10 spherical-function matrix; D=(4,4,4,8,8,8,1,4,4,4); K_t(q)=(qᵀG)_t²; Δ(q)=Σ q_ω²/D_ω;
`B_sharp(q)=max_{a∈P0}⟨K(q),a⟩/Δ(q)`; min_{q≥0} B_sharp(q)=θ² (R4).

New: Q-ψ OA(1) cell (d=2,T=1) = P1:=P0∩{X_6=X_7=X_8=0} (weight-1 Fourier types). We enumerated P1 exactly:

- 3 independent OA equalities → dim 4; active-set enumeration over C(16,4) tight sets → **13 vertices**.
- max Σa over P1 = **11.006915699018128** = θ² (linprog agrees; vertex check matches LP on random q to 4e-16).
- **unique LP-optimal vertex**: index 10 = `[1.1448,1.4276,0,2.5724,3.7172,0,0,1.1448,0,1.0]` (this is P0's vertex 126);
  all other 12 vertices have Σa ≤ 10.2276. (P0 had 4 LP-optimal vertices.)
- `min_{q≥0} B_sharp^{OA1}(q)` where B_sharp^{OA1}(q)=max_{v∈V(P1)} qᵀG diag(v) Gᵀ q / Δ(q):
  * 2000 random Dirichlet q: min **11.02746** (ratio 1.00187);
  * 31-start Nelder–Mead (softmax) → **11.006915699018117 = θ²** (at e9=(V3,V3)+);
  * differential evolution (500 iters) → 11.00691677 ≈ θ² (q=e6); single types e0,e6,e9 all give θ²;
  * local perturbations (200 each, eps 1e-4..1e-1) around e0/e6/e9 never go below θ² (min ratios 1.0000017+).
  * active vertex at e0/e6/e9 is the unique optimal vertex 10.
- Signed q: NCQP min drops to 0.00128 (vs 1.4142 for P0) — q≥0 remains essential (as in R4).

**Conclusion:** adding OA(1) (the only other feasible Q-ψ cell at d=2) does not let the LP-sharpened scalar
moving-subspace family beat θ². So Q-ψ strength does not break the θ-ceiling at d=2.

## 2. Does the θ-ceiling vertex argument give a general no-go for LP-sharpened families?

Formally, for a fixed family of bounds that are **linear in the inner distribution a** and quadratic in a
profile q (the moving-subspace shape): |C| ≤ c(q)⟨K(q),a_C⟩, K(q)≥0, the LP-sharpened bound is
`B(q)=c(q)·max_{a∈P}⟨K(q),a⟩`. Since a polytope attains its linear max at a vertex,

    ∀q: B(q) ≥ Λ   <=>   (∗)  min_{q≥0} max_{v∈V(P)} c(q)⟨K(q),v⟩ ≥ Λ.

For P0, (∗) with Λ=θ² was certified numerically by coding_hierarchy R4: a mixture λ over 4 LP-optimal vertices
with M=Σλ(A_v−θ²Dinv)=P+N (P⪰0, N≥0). We tested the same ansatz over P1's 13 vertices: CVXPY/CLARABEL
**infeasible**. So the no-go for the OA(1) family is numerical-only; a different (q-dependent) proof would be
needed. Limits of the method: it certifies only profile families linear in a; it has nothing to say about
nonlinear constraints (idempotence CS, exact size); and per-family (∗) may be false (a genuinely new
profile inequality could beat θ²).

## 3. Exact-size LP vertices

P0^{M}:={a∈P0: Σa=M}. Enumerated vertices (affine dim 6, C(16,6) tight sets):
| M | vertices | min_q B_sharp over P0^M | attained |
|---|---:|---:|---|
| 11=⌊θ²⌋ | 37 | **11.000000** | q=e6 (K≡1) |
| 10=α₂ | 45 | **10.000000** | q=e6 |

So on the exact-size slices the profile family just returns M (no improvement; expected, q=e6 gives K_t≡1).
The exact-size vertex sets exist (37/45 vertices) if anyone wants a non-θ² LP-sharpened analysis.

## 4. Mixed-LM cross (quick check)

The mixed-LM kernel M_{2,1}=L⊗Q (u1=1/(2cos π/7)) is NOT D7≀S2-invariant (it splits coordinates).
Symmetrise: M_sym=(L1Q2+Q1L2)/2 — type-invariant (err 0), valid kernel (diag 1, 0 on non-edges).
- Its type-kernel K_sym (10 values) satisfies **⟨a,K_sym⟩=1 on the whole Delsarte LP feasible set**
  (min=max=1.000000, d=2) — the mixed-LM Motzkin–Straus identity is an LP consequence.
- A type-symmetric minimisation of pᵀM_sym p is a nonconvex 10-dim QP; our multistart returned local values
  ≥1/α₂ (best 0.10218; the 10-code gives ≤0.1) — no new bound obtained.
- No LP-sharpened mixed-LM formulation emerged: the mixed-LM bound is a nonconvex QP, not a linear functional
  of a; its only LP-checkable identity is already implied. (Mixed-LM affineness status unchanged: open.)

## 5. Disposition / next

- No new bound, no corridor move; tracial n=4 still the only direct lever (ROUND5_TRAcial: SCS eps=1e-4
  value 121.5245 is infeasible; CLARABEL PID 1034847 still running at 1:39 h; tight SCS running).
- H22-CH-2 θ-ceiling: extends through the Q-ψ OA(1) polytope at d=2 (numerical); d=3 G-matrix not available;
  the DNN certificate does not transfer to P1 (SDP infeasible) — that is the concrete open certificate gap.
- Answer to the round-5 question: no LP-sharpened Q-ψ/OA family (profile q, exact-size vertices, OA(1))
  proves anything beyond θ² at d=2; the vertex-enumeration no-go is real but family-specific.
- Next: (i) d=3 type-LP vertex enumeration (20 vars) to see whether an OA-sharpened face drops the LP value;
  (ii) an exact rational/SOS certificate of (∗) for P1; (iii) nothing further on θ-ceiling at d=2.

## 6. Files (this round)

`r5_oa_ceiling.py` (helpers, probe: T=0/1 singles+random), `r5_oa_ceiling_opt.py` (P1 vertex enum 13 + NM/DE min),
`r5_oa1_info.py` (13 vertices/unique optimum, DNN infeasible, signed-q), `r5_oa1_ceiling_more.py` (local perturb +
global search), `r5_exactsizelp.py` (exact-size vertices 37/45), `r5_mixedlm_sym.py` (sym mixed kernel, LP identity),
`results/r5_oa_ceiling_probe.json`, `r5_oa_ceiling_opt.json`, `r5_oa1_vertices_info.json`, `r5_oa1_ceiling_more.json`,
`r5_exactsizelp.json`, `r5_mixedlm_sym.json`, `r5_summary.json`.