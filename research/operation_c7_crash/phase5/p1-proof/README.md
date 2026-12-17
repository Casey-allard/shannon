# OPERATION C₇ CRASH — Phase 5 · seat `p1-proof` (task-68): P1 is false at s=.60; boundary s_c=.5956882

**Seat:** p1-proof · 2026-12-17 · anchor origin/main `4ab9c35` · wick CPU only, no commits.  
**Read:** PHASE5_BRIEF; PHASE3/4 syntheses; phase3/4 `m1-lc` READMEs; phase1 `itgap-proof`; red-team5 message.  
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.  
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

## 0. One screen

1. **[Numerical, high confidence] P1 block saturation fails inside the recorded window.** At s=.60 there is an
   n=3 strict KKT point (support 66, λmin(W³_S)=.0460, on-support gap 4.1e−11, off-support slack ≥5.71e−5) with
   **pᵀW^{⊗3}p = .028604639494582744 < m₁(.60)·m₂(.60) = .02862345718016364** (candidate block),
   relative gain **6.57e−4**. The point is a deformation of a 33-code (all 33 code words remain in its support);
   we followed this branch from s=1 down.
2. **[Numerical] The true P1 boundary is s_c ≈ .5956882059** (bisection bracket [.595688204765, .595688207150]).
   Below it the block branch is lower; above it the 33-code branch is lower. Since s_c < .60, the whole [u₁,.60]
   window recorded in Phases 1–4 **is not a P1 window**.
3. **[Proved] The record's .62 argument used a stale n=1 minimiser (its conclusion is nevertheless true).**
   n=1 has a first-order transition at s=φ⁻¹=(√5−1)/2=.6180339887: for s∈[u₁,φ⁻¹] the optimal support is the
   5-set {1,2,3,4,6} with m₁=(1+s−s²)/(5−s−s²); for s∈[φ⁻¹,1] it is the 4-set {0,1,3,5} with
   m₁=(1+s)/(2(2+s)). At .62 the true m₁=.3091603053, so m₁m₂=.029098808007 = the stored p3 value to 1e−15
   (and Δ₃=(Δ₁+2Δ₂)/3 with the corrected Δ₁=.184132): that stored point is NOT a P1 counterexample. P1 still
   fails at .62, because the 33-code branch gives .028978109 < .029098808 (row s=.62, §2). The grid's
   p1_0.620000 is the stale 5-set branch (m₁=.309240164).
4. **[Numerical] No LC counterexample is produced.** Slopes of log m₃ along the new branch stay decreasing
   (.60→.70). But Δ₃(.60) at the new point is **.13209** (H=3.95046), not the P1 value .23120, so the
   Phase-1–4 IT-GAP floor at .60 (c=.1815, Δ₃=.2312) does not survive: observed floor at .60 is .1321.
5. **[Negative] The natural tensorization proof routes die** (§4): PSD fails (eigs), SPN (PSD+nonneg) is
   infeasible at .58/.60 (CLARABEL SDP), COP is not closed under ⊗ (Horn H⊗H: min over simplex −0.5).

## 1. Exact n=1 phase diagram (fixes the record) [Proved]

Exhaustive enumeration of all 127 supports for n=1 (for each S: p_S ∝ W_S⁻¹1>0 and (Wp)_{Sᶜ}≥m; global min
over supports), on a 100-pt grid over [u₁,1], gives exactly two phases plus a tie at s=1:

| s-range | support | p | m₁ |
|---|---|---|---|
| [u₁, φ⁻¹] | {1,2,3,4,6} (P₄ + isolated) | (0,a,b,b,a,0,c), a=m/(1+s−s²), b=a(1−s), c=m | (1+s−s²)/(5−s−s²) |
| [φ⁻¹, 1] | {0,1,3,5} (one edge + 2 isolated) | p₀=p₁=1/(2(2+s)), p₃=p₅=(1+s)/(2(2+s)) | (1+s)/(2(2+s)) |
| s=1 (tie) | independent 3-set {0,2,4} | uniform | 1/3 = (1+s)/(2(2+s)) |

The two m₁'s are equal iff s³−2s+1=0 ⇔ s=φ⁻¹ in [0,1] (exact algebra). At .62 exhaustive search gives
m₁=.309160305 (support {0,1,3,5}, H₁=1.358027, Δ₁=.184132); the stored p1(.62) has m₁=.309240164.
Check: m₂(.62)=.094122070344, m₁m₂=.029098808007 = stored p3(.62) value; the stored p3 is a KKT point of the
same value but not a product. (It is not optimal: the 33-code branch gives .028978109 at .62, §2.)

## 2. A 33-code branch beats the block at s=.60 [Numerical]

Decoded line 1 of `search/upper/c7_cube_33_orbits.txt` (7 hex 49-bit slice masks, popcounts
5,4,5,4,5,5,5=33; verified 0 adjacent pairs in C₇^{⊠3}); p=uniform on the 33 words gives pᵀW^{⊗3}p=1/33 at
s=1 (so m₃(1)=1/33 < 1/30=m₁m₂). Continued s downward by FISTA (projected gradient, η=1/(2(1+2s)^n));
all rows converged (KKT as below):

| s | code-branch value | block m₁m₂ | code−block | nnz |
|---:|---:|---:|---:|---:|
| 1.00 | .03030303 | .03333333 | −3.030e−3 | 33 |
| .90 | .03015899 | .03241739 | −2.258e−3 | 35 |
| .80 | .03000244 | .03144410 | −1.442e−3 | 35 |
| .70 | .02979967 | .03038754 | −5.879e−4 | 42 |
| .62 | .02897811 | .02909881 | −1.207e−4 | 56 |
| .60 | .02860464 | .02862346 | **−1.882e−5** | 66 |
| .59 | .02838673 | .02836558 | +2.115e−5 | 74 |

At .60: Σp=1, p≥0, nnz 66, all 33 code points still in the support; on-support max|W³p−v|=4.05e−11;
min off-support (W³p−v)=5.71e−5; min eig of the 66×66 support Hessian W³_S is .046036 (>0). So it is a strict
KKT local minimum. Independent dense check (343×343) reproduces v=.028604639494582744; red-team5 independently
reproduced KKT/eig/value and reported Φ₃=3.1798, Θ₃=.0972, CS=2.67, Δ₃=.132092 (also verified the .62 branch
value .028978109 < .029098808, eigmin .03118, off-slack 8.29e−5).
Boundary: bisection between .59 and .60 (FISTA continuation of both branches) gives
s_c=.5956882059 (bracket .595688204765–.595688207150); at .595 code−block=+2.8e−6, at .5975 −7.66e−6.

## 3. What exactly is refuted; the n=2 caveat

P1 as stated: m_n = m₁^{n mod2} m₂^{⌊n/2⌋}. Our comparison uses the best-known n=2 candidate
m₂^cand(.60)=.093257070168 (Phase-2 rational branch; Phase-4 K2 dual lower bound .093122280, gap 1.35e−4).
Namely: m₃(.60) ≤ .02860463949 < m₁(.60)·m₂^cand(.60)=.02862345718.

- [Numerical] **If the true m₂*(.60) ≥ .09319576** (= v/m₁, i.e. at most 0.0658% below the candidate), then
  **P1 is false at s=.60**. (Then block = m₁m₂* ≥ .028623... > v for all m₂*≥.09319576.)
- If m₂*(.60) < .09319576 then this point is consistent with P1; the K2 lower bound .09312228 does not exclude
  that. So the unconditional statement is: there is an explicit strict KKT point strictly below the candidate
  block value, and the recorded 'P1 on [u₁,.60]' has no support.
- [Proved] Record corrections: the .62 argument (stale n=1; blamed stored p3=.0290988, which equals the
  corrected block m₁m₂) is invalid, but P1 does fail at .62 via the 33-code branch (.028978109 < .029098808);
  'P1 n≤7, s≤.60 no counterexample' is invalid (random starts miss the 33-code basin: 30 random Dirichlet
  FISTA starts at s=1 all returned 1/30, not 1/33); 'Δ₃(.60)=.2312', 'min_{n≤4}Δ_n(.60)=.181535' are
  unsupported (new Δ₃=.13209); P1⇒LC cannot be used on [u₁,.60].
- [Numerical] The P1 window shrinks to at most [u₁,.5956882] (assuming candidate m₂); the boundary is a
  first-order branch crossing (see §4).

## 4. Proof routes audited — all negative; no proof of P1

- **PSD tensorization:** at .60 λmin(W−m₁J)=−.08116 (×2), λmin(W⊗²−m₂J)=−.17856. So W^{⊗n}≽m_nJ fails; at u₁
  both are PSD (that is the m_n(u₁)=θ^{−n} endpoint).
- **SPN = PSD + entrywise nonneg:** SPN⊂COP is closed under ⊗, and if W−m₁J and W⊗²−m₂J were SPN then
  expanding (mJ+A)^{⊗k} would prove P1. CLARABEL feasibility for A−P≥0, P≽0 is INFEASIBLE for both
  A=W−m₁J and A=W⊗²−m₂J at .58 and .60. Route dead.
- **COP tensorization:** the copositive cone is NOT closed under Kronecker product: Horn matrix H∈COP
  but min_{x∈Δ} xᵀ(H⊗H)x=−0.5 (x=.25 on (0,1),(1,3),(2,0),(3,2)). So no general copositivity tensorization.
- **Symmetry:** Aut(p₂(.60)) is exactly {id, R}, R=(0 5)(1 4)(2 3) (14 distinct images under D₇×D₇⋊S₂; the
  transpose average has value +.00207 higher). The optimum breaks vertex transitivity: a symmetry-broken dimer.
- **'Second order is automatic'** confirmed (support Hessians >0 at block and code points): the P1 failure is
  a remote-branch (first-order) transition, invisible to local/Hessian analysis.
- n=1 done exactly; n=2 global optimality still the K2 obstruction (gap 1.35e−4); no global n=3 certificate.

## 5. LC / implications

- [Numerical] No LC counterexample: finite-difference slopes of log m₃ along the code branch are decreasing
  from .60 to .70 (d log m₃ from .706 down to .155, all consecutive differences <0). LC across s_c not certified
  (the branch switch gives a downward kink, which concavity allows).
- The reduction LC⇐P1 must be restricted to [u₁,.5956882] (assuming candidate m₂), or redone with the new
  lower envelope; the Phase-3/4 claim 'LC reduces to n=1,2 on [u₁,.60]' is void.
- IT-GAP floor: Δ₃(.60)=.13209 (H=3.95046), vs .23120 for the block product. Any observed c at .60 must use
  .1321, not .1815. (This weakens the P3/conditional route; does not kill LC.)
- [Idea] The 33-code branch is a P1-violating competitor for all s∈(.595688,1] at n=3; it is also the first
  candidate for improved n=5,7 values (m₅ ≤ .02860464·.09325707 = .002667585 < block .00266934).
- Next tests: (i) close m₂*(.60) from below at ≥.0931958 (K3 dual / rigorous certificate) to make P1 false
  unconditionally; (ii) re-run n=5,7 P1 tests seeded from the 33-code branch; (iii) recheck LC at n=3 near s_c
  and whether the LC window can be extended using the corrected branch.
