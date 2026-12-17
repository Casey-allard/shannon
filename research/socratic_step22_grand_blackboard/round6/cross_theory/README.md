# Round 6 — cross-track theory: what a mechanism must look like now

**Seat:** cross-theory (task-25) · 2026-12-16 · anchor `40f205e` · CPU only, no commits, solver PIDs untouched.
**Read:** ROUND6_BRIEF, ROUND1–5, BLACKBOARD, all three ledgers, all Round-5 seat notes, key R3/R4 notes.
**Wrote:** only `round6/cross_theory/` (this file, `ct1`–`ct4` scripts, `ct_results.json`).
**Corridor (unchanged):** 3.2588400662 [Lean] ≤ 3.2588407547 [audited] < Θ(C7) ≤ θ = 3.3176672074.

## 0. Verdict (one screen)

1. **[Proved + Numerical] DNN-θ ceiling for the mixed-LM family (CT-A).** Let X be a θ-optimal
   Lovász-SDP solution for C7 (X⪰0, tr X=1, X_ij=0 on edges). Then Z=X^{⊗d}/θ^d is dual feasible
   for the DNN copositive-max SDP of *every* mixed-LM kernel M_{d,k}=L^{⊗(d−k)}⊗Q^{⊗k}, with
   ⟨M_{d,k},Z⟩=θ^{−d}. Hence λ_DNN(M_{d,k}) := max{λ: M_{d,k}−λJ∈PSD+Nonneg} ≤ θ^{−d} for all d,k:
   the DNN cone can never certify a mixed-LM gain below θ^d. [Numerical] equality at d=1,2, all k
   (5 cells, λ_DNN=θ^{−d} to ≤2e−6 relative).
2. **Meta-structure = one cone, three ceilings.** The same DNN cone that certifies the θ-ceiling
   (d=2,3) is θ-tight on the whole mixed-LM row. The θ-ceiling is a property of the DNN cone, not
   of the moving-subspace family. Both escapes from θ (mixed-LM quadratic state; tracial degree-3
   moments) live strictly outside the abelian/DNN ladder.
3. **Ledger refinement (new).** Tracial n=4 cannot lower the Θ upper bound: Tracial_NC is
   ⊠-supermultiplicative (S29-A1.5), so L_NC=sup_n TN_n^{1/n} ≥ a3=3.278639 and any a4 is a new
   *lower* bound for L_NC. n=4 is a diagnostic (limit 3.3126 vs θ), not a corridor move.
   Also: A12 is false for mixed-LM; A11, A4, A17 need rewording (see §2).
4. **Decision tree §3.** Only live routes to Θ<θ are all-d limit theorems (tracial L_NC<θ; mixed-LM
   affineness/limit) plus the all-or-nothing char-7 lemma M2. No finite-d datum lowers the corridor.
5. **Cross-track tests:** CT-A done below; **CT-B** (tracial↔mixed-LM finite-n race + 3.278704 razor);
   **CT-C** (degree-2 DNN-state truncation of tracial = θ^d; gain is purely 3-point/noncommutative).

---

## 1. Meta-structure: one cone, three ceilings

### 1.1 CT-A: DNN-θ ceiling for the mixed-LM family  [Proved + Numerical]

Setup (R4–R5): L=I+u1·A(C7), u1=1/(2cos π/7), Q=I+A(C7), M_{d,k}=L^{⊗(d−k)}⊗Q^{⊗k},
Ψ_{d,k}=1/min_{p∈Δ} pᵀM_{d,k}p = 1/cp(M_{d,k}) (copositive max cp(M)=min_{p∈Δ}pᵀMp).
The DNN relaxation of cp: λ_DNN(M)=max{λ: M−λJ=P+N, P⪰0, N≥0} (PSD+entrywise-nonneg = the cone
that certifies the θ-ceiling: Σλ_v(A_{a_v}−θ^d D^{−1})∈DNN at d=2,3).

**Theorem (DNN-θ ceiling).** For every d,k: λ_DNN(M_{d,k}) ≤ θ^{−d}.
*Proof (3 lines).* θ-SDP: X⪰0, trX=1, X_ij=0 on edges, ⟨J,X⟩=θ (take the returned optimum: X≥0
entrywise, min 8.6e−16; circulant: diag 1/7, |d|=2 0.1146, |d|=3 0.051, |d|=1 0); ⟨A,X⟩=0, so
⟨L,X⟩=trX+u1⟨A,X⟩=1 and ⟨Q,X⟩=1. Then Z:=X^{⊗d}/θ^d has Z⪰0, Z≥0, ⟨J,Z⟩=1 and
⟨M_{d,k},Z⟩=θ^{−d}⟨L,X⟩^{d−k}⟨Q,X⟩^k=θ^{−d}. Weak duality: λ=λ⟨J,Z⟩≤⟨M_{d,k},Z⟩=θ^{−d}. ∎
(Numerical check: X from CVXPY/CLARABEL, θ=3.31766720739426, mineig −4.8e−9, min entry 8.6e−16, ⟨L,X⟩=1 to 1e−13,
⟨M,Z⟩/θ^{−d}=1+2e−13 on all 5 cells.)

**Numerical equality (d≤2, all k; CLARABEL, status optimal):**
- d=1: (1,0) 0.30141660617, (1,1) 0.30141660668   vs 1/θ=0.30141660917
- d=2: (2,0) 0.09085195046, (2,1) 0.09085194903, (2,2) 0.09085178128   vs 1/θ²=0.09085197228
→ λ_DNN=θ^{−d} to solver tolerance (cells in order (1,0),(1,1),(2,0),(2,1),(2,2));
true cp=1/Ψ is 1/θ, 1/3, θ^{−2}, 1/(7+θ)=0.096921, 1/10.
**DNN cannot distinguish k: it is θ-tight on the entire mixed-LM row.**

**Consequence.** (i) 'LP-sharpened profile ceiling' and 'mixed-LM gain' are two faces of one cone;
(ii) any mechanism beating θ must produce a certificate **outside** the DNN cone — a genuine
copositive (non-DNN) certificate, or a noncommutative moment/SOS object, and an all-d limit;
(iii) DNN is a screening oracle: if a candidate kernel has λ_DNN=θ^{−d}, no DNN proof sees its gain.

### 1.2 The ladder (all three tracks on one axis)

    abelian deg-2 (Delsarte LP, θ^d) = LP-sharpened scalar profiles (θ-ceiling d≤3: θ^d)
      = 'DNN state' relaxation of mixed-LM (CT-A: θ^d)        [all convex/abelian rungs stop at θ]
    ⊂  classical mixed-LM (rank-one state p, nonconvex min): Ψ_{d,k} < θ^d
    ⊂  tracial degree-3 noncommutative moment SDP: TN_n < θ^n (n=2,3)
    ⊂  ...  α_d

- Abelianization of the tracial moment SDP is the Delsarte SDP (θ^d); its gain is noncommutativity.
- Mixed-LM and tracial are now the only known rungs below θ; both are all-d limit questions.
- **What a new mechanism must look like:** (a) not linear in the inner distribution after any
  scalar profile (θ-ceiling); (b) not in PSD+Nonneg (CT-A); (c) noncommutative or genuinely
  nonconvex; (d) all-d with a limit theorem (⊠-supermultiplicativity: finite n gives only lower
  bounds on the limit); (e) if a copositive-kernel family: first check λ_DNN=θ^{−d}, then the
  proof must use a non-DNN COP certificate (Parrilo level ≥2) or a global QP bound.

---

## 2. ASSUMPTION_LEDGER v2 — Round-6 additions / revisions  (old A1–A18 not repeated; see original)

| id | assumption | state after R6 |
|---|---|---|
| A19 | θ-ceiling: ∀q≥0 max_{a∈LP}⟨K(q),a⟩ ≥ θ^d Δ(q) | [Numerical] d=2,3; d≥4 open; per-d only, not an all-d theorem |
| A20 | raw honeycomb ceiling reduces to c(q)≥LPmax(q) | [Numerical] only; no proof (unchanged) |
| A21 | 'the DNN/copositive cone can certify a bound strictly below θ^d' | **[Refuted]** CT-A: λ_DNN=θ^{−d} on all five d≤2 mixed-LM cells; DNN certifies only the LP value |
| A22 | 'θ-ceiling is a moving-subspace accident' | **[Refuted/broadened]** same cone θ-tight on mixed-LM row ⇒ DNN-cone fact |
| A23 | mixed-LM affineness of θ↦log Θ_mix(θ) | open; (L_int)+(E′) sufficient; falsifiers: Θ_lo>3.278704 or L_NC<3.278704 |
| A24 | (L_int) k↦logΨ_{d,k} convex, 0≤k≤d−1 | d≤5 yes; d=6 only endpoint fails (need Ψ66≥1213.590; have 1109); law vs data open |
| A25 | 'found Ψ values are global' | **[Refuted]** (6,5) was a local opt (1202.26) → 1217.58 by tensor; all values are KKTs only |
| A26 | 'affineness ⇒ Θ=Aitken 3.278704' | [Idea/conditional]: needs affineness + all-d Θ_mix(1/2) + Θ_mix(1)=Θ; Aitken is 3-point, not a bound |
| A27 | 'finite-d mixed-LM can refute affineness' | **[Refuted]** only a new Θ_lo>3.278704 (or a pinned Θ<3.278704) can |
| A28 | 'TN_4 lowers the Θ upper bound' | **[Refuted]** S29-A1.5 ⇒ L_NC=sup a_n≥a3; TN_4 raises a lower bound for L_NC only |
| A29 | 'Aitken 3.3126 (tracial) is the limit' | **[Refuted]** 3-point extrapolation, not a bound (K22-31) |
| A30 | 'L_NC<θ would prove Θ<θ' | [Proved conditional] Θ≤L_NC; needs an all-n upper bound L_NC<θ (S29-Tracial-Mult) |
| A31 | 'D₇≀S_n symmetry reduction is lossless' (A12) | **[Refuted for mixed-LM]** p*(2,1) is not class-constant (15-point support); type-symmetrized kernel gives min energy ≥1/α₂ (bound ≤10; no gain); LP/tracial fine |
| A32 | 'any all-n bound is 2-point-type or spectral' (A11) | **[Refuted]** mixed-LM (quadratic state), tracial (deg-3 nc moment) are all-d SDP/QP families, neither |
| A33 | 'growing-level Lasserre dead because fixed-level is' (A4) | **[Refuted as logic]** non sequitur; tracial is a growing-n family |
| A34 | 'θ-ceiling all-d would close the frontier' | **[Refuted]** kills only scalar-profile linear-in-a families; no bound on Θ |
| A35 | 'char-7 is a live escape; M2 is the only missing lemma' | open: M2 ⇔ H_f^F(C7²)≤35966/2937=12.245829 / O_idem(C7²)≤10276/979 / 4-fold rank≤48 |
| A36 | 'every escape from θ must leave the DNN cone' | [Idea, CT-A] |

Old ledger: A12, A11, A4 get the revisions above; A17 is softened — both escapes use exact
zero-conflict constraints (0 on non-edges) with continuous weights; A2/A3/A6/A7/A10/A13–A16/A18
unchanged (no new test this round).

---

## 3. Decision tree to Θ(C7)

Corridor 3.2588407547 < Θ ≤ θ. A corridor move = an all-d argument. Branches are independent.

**L (lower bound).** No live track (OA/additive/sum-product constructions closed).
  Trigger: Θ_lo>3.278704 ⇒ affineness dead. Thresholds α_d≥ceil(3.278704^d): α5 379, α6 1243,
  α7 4074 … (α4 116 but Lean α4≤114). STATUS: dormant.

**U1 (tracial; n=4 in flight).** Gate: 38 block min-eigs, 31 eq residuals, rho2≥0 → then value;
  a4=TN4^{1/4}. Tracial is ⊠-supermultiplicative ⇒ L_NC:=lim a_n=sup a_n ≥ max(a3,a4), a3=3.278639.
  **So n=4 cannot lower the corridor; it is a diagnostic of the limit.**
  - a4≈3.30 (Aitken 3.3126, extrap 118.8–119.1): sequence trails; no proof.
  - a4>3.31: limit likely θ ⇒ tracial route dead for Θ<θ.
  - if L_NC<3.278704: affineness dead (razor: a3 is 6.5e−5 below 3.278704).
  - **Only win:** an all-n upper bound L_NC<θ (submultiplicative tracial valuation / S29-Tracial-Mult;
    or TN_n≤c·r^n, r<θ).

**U2 (mixed-LM affineness).** Prove (L_int) + (E′) ⇒ affineness ⇒ Θ_mix(θ)=θ^{1−θ}Θ^θ,
  Θ=Θ_mix(1/2)^2/θ. Θ_mix(1/2) is still an all-d limit (d=2 3.2121, d=4 3.2510, d=6 3.2723;
  Aitken 3.2981), so a limit theorem is still required.
  - Obstruction: d=6 endpoint: need Ψ66≥1213.590, have 1109 (1109-code). Exits: (i) L_int false at
    k→d; (ii) Ψ66 suboptimal (+9.4% needed); (iii) E′ false.
  - Falsifiers: Θ_lo>3.278704, or L_NC<3.278704. Refuting affineness alone gives no bound on Θ.
  - DNN cannot help (CT-A): proofs need true COP certificates / global QP bounds (Ψ are local-KKT).

**U3 (θ-ceiling; conditional no-go — not a route to Θ).** d=2,3 certified [Numerical]; d=4 open
  (35 types, G4 eigenmatrix, LP=θ⁴, cutting-plane over LP vertices); exact rational P,N in Q(ζ7)
  and link c(q)≥LPmax(q) open. If all-d: scalar LP-sharpened moving-subspace family permanently
  dead. A counterexample (some q with B_sharp(q)<θ^d) would be a non-DNN copositive profile witness.

**U4 (char-7; all-or-nothing).** Needs M2: H_f^F(C7²)≤35966/2937 or O_idem(C7²)≤10276/979 or a
  4-fold fitting rank≤48. With 7-integral weights ⇒ decides char-7 at n=3 (expected: no rise → door
  closes; rise → new spectral-point candidate). α(U_lowe_K6) 367..377: not a lever.

**U5 (new mechanism).** Screen: (i) not linear in inner distribution after scalar profiles; (ii) not
  DNN/abelian (CT-A); (iii) not fixed-level abelian SDP (sealed); (iv) not a non-char-7 spectral
  point (sealed); (v) all-d with a limit theorem; (vi) calibrate G1/C5, G27, W32.3, G0. The only
  known escapes are exactly U1 and U2.

---

## 4. Cross-track tests / fusions (3)

- **CT-A (done, above).** DNN-θ ceiling: λ_DNN(M_{d,k})=θ^{−d} for all d≤2,k; ≤θ^{−d} for all d,k
  [Proved]. Fusion of θ-ceiling (same cone, same constant) and mixed-LM. Outcome: DNN is blind to
  mixed-LM gains; a mechanism must leave DNN.
- **CT-B (proposed, when TN4 lands): escape race + the 3.278704 razor.** Compare a4=TN4^{1/4} with
  the d=4 mixed-LM roots (4,3) 3.234720, (4,2) 3.251034, (4,1) 3.282965 and with 3.278704. n=2:
  tracial stronger (10.3014<10.3177); n=3: mixed-LM stronger (34.7249<35.2437); predict n=4 mixed-LM
  still stronger (a4≈3.30). If a4>3.278704 the tracial falsifier of affineness is dead; if a4<3.278704
  the razor stays live (needs the limit). Test is cheap and decides which escape leads.
- **CT-C (proposed): degree-2 DNN-state truncation of the tracial SDP.** Drop the 3-point matrix M
  from the n=2 tracial SDP, keep rho2 and 2-point PSD+nonneg constraints → expect exactly θ²=11.0069
  (= Delsarte / CT-A 'DNN state'). Then add constraints one at a time (cyclic A3; 3-point PSD) to
  locate which constraint carries the 10.3014 gain. Claim to test: all tracial gain is in the
  3-point/noncommutative structure, none in degree-2 PSD+nonneg data (consistent with CT-A).

---

**Files:** `ct1_dnn_mixedlm.py` (DNN feasibility cells), `ct2_dnn_relax_value.py` (λ_DNN d=1,2),
`ct3_dnn_ceiling_all_cells.py` ((2,0),(2,2)), `ct4_theta_witness_check.py` (proof witness X),
`ct_results.json` (all numbers). Raw outputs: `run.log`.
