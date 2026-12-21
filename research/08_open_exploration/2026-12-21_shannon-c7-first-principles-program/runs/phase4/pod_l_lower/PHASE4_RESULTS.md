# Pod L — PHASE 4 RESULTS: rigorous `21 ≤ α(Q²) ≤ 22`

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-66` (`solve-p4-l`).
**Phase-4 dir:** `runs/phase4/pod_l_lower/`.
**Inputs:** campaign `PHASE3_SYNTHESIS.md`; phase-3 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- **New rigorous finite bound:** **`21 ≤ α(Q²) ≤ 22`** (was `[21,23]` in
  Phase 3; exact value open in `{21,22}`). Equivalently
  `α(G′)∈[20,21]` for `G′=Q²[N̄(0)]` (1672 vertices).
  The upper bound **22** is a genuine new theorem proved by a
  row-fibre/integrality/orbit/homomorphism chain, independently reproduced
  by w3 and lead (and w1's CSP UNSAT).
- **No 22-set was constructed** (targeted search/min-conflicts/ILS failed);
  exact `α(Q²)∈{21,22}` remains open.
- **Theta-tightness of Q remains open.** No multiplicative upper bound below
  `θ(Q)=5.216754752740535`; no theta-rate family; `θ(G′)` block SDP not
  solved. Only the one-way conditional `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` holds
  (converse not established).
- **Finite defect improved (w3):** `δ₂ ≥ 1−22/27.21453015=0.1916083108`,
  `φ₂ ≥ 0.00421115351` (finite only).
- **Best all-n lower rate unchanged `√21=4.582575695`** (Phase 3 verified
  21-set; lift 1029-word `C7⁶` code rate `3.177380524`). Even if
  `α(Q²)=22`, pure Q²-block products give only `√22=4.690416`; `√23=4.795832`
  before; all below `θ(Q)=5.216754753`. Threshold to beat certified `C7`
  checkpoint via Q is `B³/7≈4.9438`.

---

## 1. Proof of `α(Q²) ≤ 22` (new upper bound)

Let `Q=Q_{⟨(1,2,3)⟩}` (all 8 `Q_H` isomorphic), `S` its 26-element
connection set, `S0=S∪{0}`, and `A=Z7²\S0` the 22 nonedges. For a code
`S_code⊂Q²=Q⊠Q` (independent set), write row fibres
`S_x={y:(x,y)∈S_code}` for `x∈Z7²`.

### Step 1 — row-fibre integer relaxation has maximum 23

`Q` has **1379 maximal cliques**: 49 of size8 and 1330 of size7 (w1/w3/w4/w5/lead
Bron–Kerbosch agree). For every maximal clique `C` of `Q`, the fibres
`{S_x:x∈C}` are pairwise disjoint (if `x~x'` is an edge of `Q` and
`y∈S_x∩S_{x'}`, then `(x,y)~(x',y)` contradicts independence) and their
union is independent in `Q`; hence `Σ_{x∈C}|S_x|≤α(Q)=4`. Setting
`m_x=|S_x|∈{0,…,4}`:

- `Σ_{x∈C}m_x≤4` for every maximal clique `C`, and `|S_code|=Σ_x m_x`.
- Integer maximum of `Σm_x` under these constraints is **23**
  (LP relaxation 24.5; HiGHS optimal; Pod V `c7-v-w5`, reproduced by lead).
  (The simpler bound using only the 49 size-8 clique translates gives
  `|S|≤24.5→24`; all1379 cliques improve it to23.)

### Step 2 — every size-23 solution is 0/1

By vertex-transitivity of `Aut(Q)` (order 294) on `Z7²`: if an optimal
integer solution `m` had `m_x≥2` for some `x`, an automorphism sends `x→0`.
Lead MILP with `m_0≥2` (clique constraints, `m_i∈[0,4]` integer) gives
maximum `Σm_i=22` (and `m_0≥3→19`, `m_0≥4→16`; `m_0≥0/1→23`). Hence **no
size-23 solution has any `m_x≥2`**; every optimal solution is the indicator
of a support `S0⊂Z7²` of size 23 with `|S0∩C|≤4` for every maximal clique
`C` (equivalently `ω(Q[S0])≤4`). (w3 independently proved this via binary
`z_x` with `2z_x≤m_x`, optimum 0.)

### Step 3 — all supports are one `Aut(Q)`-orbit of size 147

Aut(Q)=Z7²⋊C6 has order 294. Lead took the representative
`S0=(0,1,2,3,5,11,13,15,16,18,20,21,24,26,28,31,33,36,37,39,41,46,48)`;
its orbit has **147 distinct supports** (stabilizer size2), every one
satisfies the clique constraints. Adding no-good cuts
`Σ_{x∈S0'}m_x≤22` for all 147 supports together with binary `m∈{0,1}^{49}`,
`Σm=23` and the clique constraints gives **HiGHS infeasible**
(`outputs/verify_support_orbit.json`: orbit size147, status2 infeasible).
w3 independently obtained the same (initial orbit147, then infeasible).
Thus the 147 supports are **all** 0/1 size-23 supports.

### Step 4 — no support lifts: homomorphism `Q[S0]→complement(Q)` infeasible

For a 0/1 row support `S0` (one point per row, none elsewhere), a code is a
function `f:S0→Z7²`. For distinct `x,x'∈S0`:
- if `x−x'∉S` (non-adjacent rows), `(x,f(x))` and `(x',f(x'))` are
  automatically non-adjacent in `Q²` (first coordinate already not
  adjacent-or-equal) — no constraint;
- if `x~x'` (edge of `Q[S0]`, difference in `S`), the two words are
  adjacent in `Q²` iff `f(x)−f(x')∈S0=S∪{0}`; independence requires
  `f(x)−f(x')∉S0`, i.e. `f(x)−f(x')` is one of the **22 allowed nonedge
  differences** `A` (nonzero, distinct from `S`).

Hence a 0/1 lift exists iff there is a graph homomorphism
`f:Q[S0]→Q̄` where `Q̄=Cay(Z7²,A)` is the complement of `Q`
(23 vertices in domain; 128 edges, degrees `(12^8,11^10,10^5)`, 204
triangles, 101 K4s; max degree12). Exhaustive arc-consistency + MRV
backtracking:
- **Lead:** C++ solver (`scripts/csp_hom.cpp`) and an independent Python
  implementation both report **INFEASIBLE** for the representative `S0`:
  1128 search nodes; initial AC does not reduce; domains 49.
- **w3:** independent search with WLOG `f(S0[0])=0` reports infeasible in
  **23 nodes** (script `supports_and_hom.py`).
- **w1:** `csp_fast_rep` UNSAT nodes24.
- w5/w1 min-conflicts/forward checking over all supports found no hom.

Since all supports are Aut(Q)-translates and `Aut(Q)` preserves adjacency
and non-adjacency, infeasibility for the representative rules out every
support. Therefore **no 23-point independent set exists**:
`α(Q²)≤22`.

### Step 5 — lower 21 and final interval

Phase-3 verified 21-point independent set (w1 `q2_ils_cpp.json`, lead/w4/PodV
verified; lift 1029-word `C7⁶` code; `α(Q³)≥84`; `Θ(Q)≥√21`) gives
`α(Q²)≥21`. Hence:

```
21 ≤ α(Q²) ≤ 22,   α(G′)∈[20,21],   exact α(Q²) ∈ {21,22} open.
```

No 22-set was found (w5: 26 supports × min-conflicts/forward checking, no
hom; w1/w5 ILS from 21-set; support MILP timed out). `21` stays the
certified lower bound.

---

## 2. Other Phase-4 results / checks

- **Finite defect (w3):** for independent `S⊂Q²`,
  `δ₂=1−|S|/θ(Q)² ≥ 1−22/27.21453015=0.19160831076`;
  with `μ_max2=1238.266…`, `φ₂(S)≥0.00421115351`. Finite-level only.
- **`G′` theta attempt (w2):** full adapted orthonormal isotypic bases for
  `G′` under `G0=(C6×C6)⋊S2` (order72) built: 27 irreps (12 1d + 15 2d),
  1672 orthonormal columns, `max|BᴴB−I|=6.36e−14`, `Σd·m=1672`,
  `Σm²=42816`; edge-orbit cache 444,588 edges, 6,759 edge orbits.
  Matrix-free log-det barrier for dual theta SDP only reached a
  dual-feasible point with y≈1915 (block min eig ~244), useless; optimization
  stalled. **No `θ(G′)<26` or value.** Bounds stay
  `20≤α(G′)≤θ(G′)≤θ(Q²)=27.21453015`.
- **Fractional Haemers (w2/w5):** `Θ(Q)≤H_f(Q;F)≤H(Q;F)≤χ_f(complement Q)=49/8=6.125`;
  no `(s,d)`-presentation with `d/s<5.21675475` found; only symmetric F2
  rank-5 ansatz was excluded in Phase 2. Open.
- **Static support-lift MILP (w5):** one support, 1127 binary variables,
  169,367 constraints, timed out 25 s solver / 70 s wall; no certificate.
- **Structural limits:** no theta-tightness proof/refutation; no
  multiplicative upper bound below θ(Q); `ω(G′)=64`, fractional clique
  cover ≥26.125>26 blocks clique-cover `<26`; `ω(Q)=8`, `χ(Q)∈[8,15]`.
- **Retraction from Phase 3 retained:** lead `exact_alpha_q2_milp` remains
  RETRACTED; no invalid value cited. Pod V note on w1 `qh_rowlp.json`
  `lp_bound=23` field: true LP=24.5, ILP opt=23; w1 asked to fix; not cited
  as LP.

---

## 3. Claim ledger (Phase 4)

| # | claim | status | evidence |
|---|---|---|---|
| P4-1 | row-fibre integer relaxation over 1379 maximal cliques max 23 (LP24.5) | exact HiGHS (Pod V; lead/w5/w3 reproduced) | PodV `qh_fibre_ilp.txt`; lead `verify_support_orbit.txt` |
| P4-2 | every size-23 relaxation solution is 0/1 | exact (lead m0≥2→22; w3 binary z optimum0) | lead MILP; w3 `supports_and_hom.json` |
| P4-3 | all 0/1 size-23 supports = one Aut(Q)-orbit of size147 | exact (lead orbit+cuts infeasible; w3 same) | `verify_support_orbit.json`; w3 |
| P4-4 | no support lifts: no hom Q[S0]→complement(Q) | exact exhaustive CSP (lead C++/Python1128 nodes; w3 23 nodes; w1 24 nodes) | `csp_hom_result.txt`; w3; w1 `csp_fast_rep.txt` |
| P4-5 | **`21≤α(Q²)≤22`**, exact open in {21,22}; α(G′)∈[20,21] | rigorous | this report |
| P4-6 | finite defect δ₂≥0.19160831, φ₂≥0.00421115 | proved finite (w3) | w3 README |
| P4-7 | G′ irreps bases exact (27 irreps, 1672 columns, error6.36e-14); θ(G′) unsolved; bounds 20≤α(G′)≤θ(G′)≤27.21453 | w2 exact bases + stalled barrier | w2 README |
| P4-8 | no multiplicative upper bound <θ(Q); fractional Haemers √21≤Θ(Q)≤H_f≤6.125 | negative search | w2/w5 |
| P4-9 | no 22-set found; exact remains {21,22} | honest negative search | w1/w5 |
| P4-10 | one-way conditional Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7); converse not established | proved conditional | Phase3/Phase4 |

---

## 4. Remaining blockers / next steps

1. **Exact `α(Q²)∈{21,22}`:** find a verified 22-set, or prove ≤21. Note
   a 22-code cannot have row support size23 (already excluded); its row
   counts `m` sum to22, can be 0/1 or include 2s/3s/4s; enumerate/classify
   size-22 row-fibre solutions and test lifts analogously (fewer cliques
   constraints; likely many orbits). Exact B&B/MILP or structured search.
2. **Theta-tightness of Q:** no multiplicative upper bound `<θ(Q)`;
   fractional Haemers open; `θ(G′)` block SDP unsolved; theta-rate family
   not found. `Θ(Q)=θ(Q)` would imply `Θ(C7)=θ(C7)`.
3. **Uniform Fourier-defect gap** remains analytic obligation.
4. **Audit:** Pod V to verify the `α(Q²)≤22` chain (row-fibre, 0/1, orbit147,
   CSP infeasibility) and w1/w4 independent reproductions.

**Bottom line.** Phase 4 proves **`21≤α(Q²)≤22`** (new upper22 by a complete
finite proof chain; lower21 verified). No 22-set, no theta-tightness proof/
refutation, no multiplicative upper below θ(Q), no finite-only Θ claim.
