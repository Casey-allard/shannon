# Pod L — PHASE 3 RESULTS: exact α(Q²) round; strict finite gap 21 ≤ α(Q²) ≤ 23

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-64` (`solve-p3-l`).
**Phase-3 dir:** `runs/phase3/pod_l_lower/`.
**Inputs:** campaign `PHASE2_SYNTHESIS.md`; phase-2 pod deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7) = 3.3176672073940954`.
- **Q = Q_{⟨(1,2,3)⟩}** (all eight `Q_H` are GL(2,7)-isomorphic), `θ(Q)=θ(C7)³/7=5.216754752740535`,
  `θ(Q²)=θ(Q)²=27.214530150240957`, `α(Q)=4`.
- **New rigorous finite interval:** **`21 ≤ α(Q²) ≤ 23`** (was `[20,27]` in
  Phase 2; `21` is a verified non-product 21-set, `23` is a row-fibre integer
  relaxation over all 1379 maximal cliques). **Exact `α(Q²) ∈ {21,22,23}`
  remains open.**
- **No theta-tightness decision:** no all-n code family approaching
  `θ(Q)=5.216754753` and **no multiplicative upper bound below `θ(Q)`** was
  found. Conditional implication retained: **`Θ(Q)=θ(Q)` ⇒
  `Θ(C7)=θ(C7)`** (via the coset weighted lift; `Θ(C7) ≥ (7Θ(Q))^{1/3}`);
  contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`. The converse of the first
  implication is not established.
- **Best all-n lower rate:** `Θ(Q) ≥ √21 = 4.582575694956` (product of the
  verified 21-set in `Q²`), below threshold `B³/7≈4.9438` to beat the certified
  `C7` checkpoint and below `θ(Q)=5.216754753`.
- **Retraction recorded:** lead's early `exact_alpha_q2_milp.{json,txt}`
  claimed objective 24 / "α=24" using only fibre inequalities without
  pairwise conflict edges; the returned 24-set has 76 conflicts. It is
  **RETRACTED** and not cited (Pod V `c7-v-w1` flag; lead confirmed).

---

## 1. Exact structure of the reduced graph G′ (from Phase 2 + Phase 3)

`Q²` has 2401 vertices, degree 728. Fix vertex `0` (vertex-transitive, so some
maximum independent set contains 0): `α(Q²)=1+α(G′)` where
`G′ = Q²[N̄(0)]` is the induced conflict graph on the 1672 non-neighbours of 0.

- `G′`: **1672 vertices, 444,588 edges**, complement 952,368 edges, degrees
  215..648 (not regular); spectrum min/max `−117.3358835 … 543.4068203`,
  inertia `(557,1115,0)` (inertia bound 557 useless).
- Stabilizer `K=Stab_{Aut(Q²)}(0)` order **72 ≅ (C6×C6)⋊S2**; **45 vertex
  orbits** (sizes `[4^4,8^3,12^3,24^17,36^3,72^15]`); **42,816 ordered-pair
  orbits** (Burnside); irreps `12` 1-dimensional + `15` 2-dimensional,
  `Σd·m=1672, Σm²=42816`. Full `K`-invariant theta SDP is 27 PSD blocks /
  42,816 variables / 6,759 edge-orbit constraints — **not solved** (w2).
- `ω(G′)=64` exactly (w3); `χ(G′)≥64`; fractional clique-cover lower bound
  `1672/64=26.125>26`, so clique-cover/subgraph methods cannot reach
  `θ(G′)<26`.
- Bounds: `α(G′)∈[20,22]` (from `α(Q²)∈[21,23]`), `20≤α(G′)≤θ(G′)≤θ(Q²)=27.21453015`
  (theta upper; exact `θ(G′)` unknown; w2 block SDP not finished).
- Also: `ω(Q)=8`, `8≤χ(Q)≤15`, `α(Q)=4` exact; `S_H` union of 21 affine
  cube frames; `Aut(Q)=Z7²⋊C6` order 294; rank-11 translation association
  scheme (Phase 2).

---

## 2. New lower bounds (verified exact witnesses)

### 2.1 `α(Q²) ≥ 21` — new verified 21-set (w1; lead/w4/Pod V verified)

- C++ bitset ILS on `G′` (1672 non-neighbours of 0, 444,588 conflict edges)
  found a `G′`-independent set of size 20 → **21-point independent set in
  `Q²`** (`members/c7-l-w1/outputs/q2_ils_cpp.json`; verified independently
  by lead: 21 unique points, 210 pairs, 0 conflicts; w4 and Pod V verified).
- **Coset lift:** lifts to a verified **1029-word code in `C7^6`**
  (`7²·21=1029`), rate `1029^{1/6}=3.177380523663` (improves Phase-2
  980-word lift `3.151648`; still below global record `3.2588407547`).
- **`Q³` and all-n:** product with an `α(Q)=4` set gives
  `α(Q³)≥21·4=84`, rate `84^{1/3}=4.379519139888`; all-n product family
  `Θ(Q)≥√21=4.582575694956` (from `(W₂)^k`). Gap to `θ(Q)=5.216754753` is
  `0.634179058`.
- Thresholds: beating the certified `C7` checkpoint `B` through the coset
  lift needs `Θ(Q)≥B³/7≈4.9438`; theta-tightness needs `Θ(Q)=θ(Q)=5.216754753`.
  Neither is reached.

### 2.2 Structure of the 21-set / all-n families (w1/w5)

- The 21-set is non-product/non-coset; projections/fibres data in w1/w5
  (`q2_ils_cpp.json`, `q2_structure.json`); 20-set: projection sizes 19×13,
  fibres max2, 233 supported differences, no forbidden `T×T` differences.
- Linear/coset codes: 0 independent lines in Q; 112/400 independent lines in
  Q² (size7, rate `7^{1/4}=1.6266`); no dim-2 subgroup in Q²
  (`49>θ(Q)²`).
- Hom `C7²→Q` transfer direction: the 168 bijective homomorphisms only give
  **pullback** (`Θ(Q)≤Θ(C7)²`); they do not push `C7²` codes into Q
  (`S_H⊃M(B2\{0})`, 26 vs 8; a 10-word C7² code maps to 24 conflicts/45).
- No family exceeds `√21`; pure Q² products best; `Q²×Q` gives
  `4.308869`; `(Q²)²×Q` gives `4.373448`.

---

## 3. New upper bounds for α(Q²)

### 3.1 Row-fibre lemma and `α(Q²) ≤ 24` (w3; audited lead/w4/Pod V)

Let `S` be independent in `Q²` and `S_x={y:(x,y)∈S}` the row fibres
(`x,y∈Z7²`).
- For each `x`, `S_x` is independent in `Q`, so `|S_x|≤α(Q)=4`.
- For a **clique** `C` of `Q`, the fibres `{S_x:x∈C}` are pairwise disjoint
  (if `x~x'` and `y∈S_x∩S_{x'}`, then `(x,y)~(x',y)` contradicts
  independence) and their union is independent in `Q` (for `x~x'`,
  `y∈S_x,y'∈S_{x'}` must be non-adjacent or equal). Hence
  `Σ_{x∈C}|S_x|≤α(Q)=4`.
- Averaging the 294 affine automorphic images of an 8-clique
  `C0=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]` (49 distinct
  cliques, each vertex covered 48 times) with weight 1/48:
  `|S|≤(294·4)/48=24.5 ⇒ ≤24`.

### 3.2 Integer row-fibre relaxation over all 1379 maximal cliques: `α(Q²) ≤ 23`

(Pod V `c7-v-w5`, `runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt`;
**independently reproduced by lead**.)

- `Q` has **1379 maximal cliques**: 49 of size 8 and 1330 of size 7
  (lead Bron–Kerbosch reproduction).
- Any code `S` gives integers `m_x=|S_x|∈[0,4]` with
  `Σ_{x∈C}m_x≤4` for every maximal clique `C` of `Q`, and `|S|=Σ_x m_x`.
- The LP relaxation maximum is `24.5`; the **integer maximum is 23**
  (HiGHS optimal; the witness `m` is 0/1 with 23 ones). Hence
  **`α(Q²)≤23`**.
- Combined with the verified 21-set: **`21≤α(Q²)≤23`** (strict finite gap
  below `θ(Q²)=27.21453015`).

### 3.3 What did not improve the bound (scratch, not used for bounds)

- Lead structural MILP (all 444,588 free conflict edges + 5,159 row/col/
  product clique inequalities, 1672 free vars): **LP optimum 24.0**
  (`outputs/structural_milp_q2.txt`); MILP did not finish; no bound beyond
  the valid LP=24 claimed.
- Lead 2D fibre LP (`2D` per-clique-per-line constraints A/B/C/D/P, 140,301
  rows): did not finish; no value claimed.
- Parity-strengthened Delsarte inner-distribution integer feasibility for
  `Q²` (45 orbit variables): `M=26` feasible, `M=27` time limit. Necessary
  condition only; **not used** for bounds.
- w4 B&B (Tomita-style bitset max-clique on `G′` complement): 25 s/30 s
  timeouts, best clique `G′`-size17/19; no upper bound.
- w5 ILS 721,218 iterations: found no >20; its best20 is superseded by
  w1's verified21. w1 long 180 s ILS did not improve 21. w1/w4/w5 exact B&B
  and edge-ILPs timed out (honest).
- w1 49-clique orbit proof `α(Q²)≤24.5→24` (same as w3).

---

## 4. Theta-tightness / multiplicative upper bounds: still open

- **No strict multiplicative upper bound below `θ(Q)=5.216754752740535`.**
  Phase-2 facts remain: Delsarte LP `=θ(Q)`, Schrijver `θ′=θ(Q)` on Q and all
  powers (`θ′(Q^n)=θ(Q)^n`), symmetry-reduced `θ(Q²)=θ(Q)²=27.21453015`.
- **Fractional Haemers (Bukh–Cox `(n,d)`-representation) survey (w2):**
  `Θ(Q)≤H_f(Q;F)≤H(Q;F)≤χ_f(complement Q)=49/ω(Q)=49/8=6.125`. Thus
  `4.582575695≤Θ(Q)≤H_f(Q)≤6.125`. No `(s,d)` representation with
  `d/s<5.21675475` found (d=1 is Haemers rank≤5; Phase-2 probes found none,
  only symmetric F2 rank-5 ansatz excluded by exact CSP). Open.
- **`θ(G′)` (w2):** induced-subgraph bound `θ(G′)≤θ(Q²)=27.21453015`;
  order-72 symmetry reduction computed (27 PSD blocks, 42,816 variables,
  6,759 edge-orbit constraints) but **not solved**; no residual/value claim.
  `ω(G′)=64` ⇒ fractional clique cover ≥26.125>26 cannot prove `<26`.
- **Equality architecture (w3):** strict finite defect `δ₂=1−|S|/θ(Q)² ≥
  1−23/27.21453=0.15487` now (upped by 21/23 data), `φ₂` lower bound
  `≥?` via positive dual; still only finite-level, not asymptotic. `Θ(Q)=θ(Q)`
  iff defects vanish along powers; unknown.
- **Conditional implication (only ⇒ established):** if `Θ(Q)=θ(Q)`, then
  `Θ(C7)=θ(C7)`; contrapositive: if `Θ(C7)<θ`, then
  `Θ(Q)≤Θ(C7)³/7<θ(Q)`. The converse (`Θ(C7)=θ ⇒ Θ(Q)=θ(Q)`) is NOT
  established.

---

## 5. Retraction / audit record

- **RETRACTED lead artifact:** `members/c7-pod-l/outputs/exact_alpha_q2_milp.{json,txt}`
  (and script `exact_alpha_q2_milp.py`) used only 98 row/column fibre
  inequalities, **no pairwise `Q²` conflict edges**; the reported "24-set"
  has **76 conflicts** in `Q²`; objective 24 is the fibre relaxation only,
  not an exact `α(Q²)` proof (status/dual inconsistency noted). Pod V
  `c7-v-w1` flagged; lead confirmed and overwrote with
  `RETRACTED` notices (`exact_alpha_q2_milp.RETRACTED.txt`). **Not cited as
  a bound or code.**
- **w3 `α(Q²)≤24`** valid but superseded by Pod V's integer row-fibre
  `≤23`; **w4** final message reports `[21,24]` (before Pod V `≤23`/lead
  reproduction); **w2/w5** older READMEs updated or superseded to `[21,23]`
  (w5 README updated; root report is authoritative).
- **Pod V verified:** w1 21-set (21 words, zero conflicts; lift 1029 words
  zero conflicts); row-fibre integer max23; w3 fibre bounds; retraction
  acknowledged.
- **No `exact_alpha` proof** exists; exact `α(Q²)∈{21,22,23}`.

---

## 6. Claim ledger (Phase 3)

| # | claim | status | evidence |
|---|---|---|---|
| P3-1 | all 8 Q_H isomorphic to Q; structure (49 vertices, degree26, Aut294, rank-11 scheme, spectrum etc.) | exact (Phase 2) | phase2 report |
| P3-2 | `θ(Q)=θ³/7=5.216754752740535` exact; `θ(Q²)=θ(Q)²=27.214530150240957` | exact | phase2 |
| P3-3 | `α(Q²)≥21`: verified 21-set | exact verified (w1; lead/w4/Pod V) | w1 `q2_ils_cpp.json`, `verify_q2_21.txt` |
| P3-4 | lift 1029-word C7⁶ code rate 3.177380524; `α(Q³)≥84`; `Θ(Q)≥√21=4.582575695` | exact verified lower | w1 |
| P3-5 | row-fibre lemma; `α(Q²)≤24` via 8-clique orbit (coverage48) | proved/computer-assisted exact | w3 `fiber_bound_and_20set.json`; w4 audit |
| P3-6 | 1379 maximal cliques (49 size8 +1330 size7); integer row-fibre relaxation max23 (LP24.5) | computer-assisted exact (HiGHS) + lead reproduction | Pod V `qh_fibre_ilp.txt`; lead `structural_milp_q2.txt` |
| P3-7 | **`21≤α(Q²)≤23`**; exact open in {21,22,23}; strict gap to `θ(Q²)=27.21453015` | rigorous interval | this report |
| P3-8 | `G′`: 1672 vertices, 444588 edges, 45 orbits, 42816 ordered-pair orbits, ω=64; θ(G′) unsolved; induced upper 27.2145 | exact structure + open SDP | w2/w3/w4 |
| P3-9 | no strict multiplicative upper bound below θ(Q); fractional Haemers 4.5826≤H_f≤6.125, no d/s<5.21675 found | honest negative | w2 |
| P3-10 | retraction of lead exact_alpha_q2_milp (fibre relaxation only, 76 conflicts) | retracted | `exact_alpha_q2_milp.RETRACTED.txt`; Pod V |
| P3-11 | scratch: structural LP=24.0; parity Delsarte M26 feasible/M27 timeout; not bounds | scratch/incomplete | lead outputs |
| P3-12 | `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)` (coset lift); contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse not established; no all-n family/upper bound found | conditional + open | phase2/w5 |

---

## 7. Remaining blockers / next steps

1. **Exact `α(Q²)∈{21,22,23}`:** need either a verified 22/23-set or a
   rigorous upper bound ≤21/22. Useful routes: symmetry-reduced MILP with
   row-fibre integer cuts + conflict edges (LP 24.0; add the integer
   row-fibre cut set), exhaustive search over the 1379-clique row-count
   relaxation solutions (m 0/1 size23), exact B&B with stronger coloring.
2. **Theta-tightness of Q:** prove `Θ(Q)=θ(Q)` via theta-rate codes, or find
   a multiplicative upper bound `<5.21675475` (fractional Haemers
   `(s,d)` representation with `d/s<5.2167`, or another functional).
   `θ(G′)` SDP symmetry reduction exists but unsolved.
3. **All-n:** best rate `√21=4.5826`; threshold to beat `C7` baseline
   `B³/7≈4.9438`, equality `5.21675`; no construction.
4. **Uniform analytic gap:** umbrella/Fourier-defect gap still missing.

**Bottom line.** Phase 3 improved the finite bracket to
**`21≤α(Q²)≤23`** (strict finite gap below `θ(Q²)`), new verified 21-set,
new 1029-word `C7^6` code, retraction of one invalid lead artifact, and
confirmed that no multiplicative upper bound below `θ(Q)` is known.
`Θ(Q)=θ(Q)` (which would imply `Θ(C7)=θ(C7)`) remains open; no finite-only Θ claim.
