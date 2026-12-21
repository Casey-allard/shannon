# Pod L — PHASE 5 RESULTS: exact `α(Q²)∈{21,22}` target; 75 size-22 orbit lifts all UNSAT (partial)

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-73` (`solve-p5-l`).
**Phase-5 dir:** `runs/phase5/pod_l_lower/`.
**Inputs:** campaign `PHASE4_SYNTHESIS.md`; phase-4 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- **Rigorous finite interval unchanged:** **`21 ≤ α(Q²) ≤ 22`**
  (`α(G′)∈[20,21]`); exact `α(Q²)∈{21,22}` **still open**.
- **No 22-set found; no proof of `α(Q²)≤21`.** The direct exhaustive route was
  partially completed: **75 distinct `Aut(Q)`-orbits** of size-22 row-fibre
  integer patterns were tested and **all lift CSPs are UNSAT** (w3: 67 orbits;
  w1: 44 orbits, union 75 distinct; intersection 36; w1 independently
  audited all 67 w3 orbits). But the orbit enumeration **did not reach
  infeasibility**, so untested orbits remain and `α≤21` is **not proved**.
- **Theta-tightness of Q remains open.** No new multiplicative upper bound
  below `θ(Q)=5.216754752740535`; no theta-rate family; `θ(G′)` SDP
  unsolved; fractional Haemers only bracketed. H3 (Pod S) remains open;
  if `ρ₂(G⊠H)≤C ρ₂(G)ρ₂(H)` with `C<θ(Q)/4=1.3041887`, then
  `Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)` — refutes the equality route for Q, not a C7 upper bound.
- **One-way conditional only:** `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)`; converse not
  established. No finite-only Θ claim.

---

## 1. Phase-5 finite work on `α(Q²)∈{21,22}`

### 1.1 Structural reduction of size-22 row-fibre patterns (w1/w3/w4/w5)

For any 22-code `S⊂Q²`, row counts `m_x=|S_x|` satisfy `Σ_{x∈C}m_x≤4`
for all 1379 maximal cliques `C` of Q and `Σm=22`. Since `Aut(Q)` is
vertex-transitive and `m_0≥3` gives row-fibre maximum 19, `m_0≥4` gives 16
(Phase-5 MILPs), **no size-22 pattern has `m_x≥3`**. Hence every size-22
`m` has entries in `{0,1,2}`; w1 additionally checked all-`{0,2}` patterns
are infeasible, so at least one row has value 1 and WLOG `m_0=1`.
Equivalently `m=u+w` with `u_x=[m_x≥1]`, `w_x=[m_x≥2]`, `w≤u`, `u_0=1`.

A lift for a pattern `m` is a graph homomorphism `H_m→complement(Q)`:
expand row `x` into `m_x` twins; distinct twins of the same row are adjacent
in `H_m`; copies in rows `x≠x'` are adjacent iff `x~x'` in Q. Target
`complement(Q)` has edges exactly the 22 allowed nonedge differences `A`.

### 1.2 Partial exhaustive enumeration (all tested orbits UNSAT)

- **w3 (lead-recommended route):** MILP enumerates `Aut(Q)`-orbits of
  `m∈{0,1,2}^{49}`, `Σm=22`, clique constraints, `u_0=1`, with no-good cuts
  over the full orbit (all 294 `Aut(Q)` images). For each orbit it runs
  exhaustive AC+MRV backtracking for `H_m→complement(Q)`.
  Result at lead-deadline wrap: **67 distinct orbits**, all lifts **UNSAT**,
  no node-limit hit (limit 200,000; max nodes 27,953). Pattern counts:
  61 binary `(rows_with_1=22)`, 3 with one `m_x=2`, 2 with three `m_x=2`,
  1 with two `m_x=2`. Enumeration `completed=false` (MILP still feasible
  when stopped); remaining orbits unclassified. Files:
  `members/c7-l-w3/outputs/m22_enumerate.json`, `enumerate_m22_log.txt`,
  `scripts/enumerate_m22.py`.
- **w1 (independent):** own orbit enumeration (binary `q,r` formulation)
  logged **44 distinct orbits** before wrap, all lifts UNSAT; canonical
  comparison with w3: intersection 36, union **75 distinct orbits**; w1-added
  8 new orbits also UNSAT. w1 audited **all 67 w3 orbits** with its fast
  49-bit AC-3+MRV CSP: all UNSAT (66 in 23–41 nodes; one hard orbit ~32.8k
  nodes). (`members/c7-l-w1/outputs/compare_orbits.json`,
  `audit_w3_orbits.json`, `enum_orbits_m012.txt`.)
- **w4 audit:** independently implemented expanded-domain lift CSP,
  retested 36 logged w3 orbit reps all UNSAT, checked the w3 formulation
  (`u,w` nesting, `w≤u`, `m=u+w`, `Σm=22`, clique rows, `u_0=1`, exact
  assignment no-good cuts over all 294 images) as sound/complete conditional
  on completion; audited the lead nonextendable support and 21-set lower.
  Files `members/c7-l-w4/outputs/phase5_audit.*`, `w3_enum_audit.*`.
- **w5:** 12 `Aut(Q)`-orbits of 22-support removals from the 147 size-23
  supports, plus 22 additional random binary orbits and 11 patterns with
  `m_x≥2`; all tested no lift (heuristic min-conflicts/forward checking;
  not certificates). Files under `members/c7-l-w5/outputs/`.

### 1.3 Lead checks and the non-extendability gap

- Deleting any one vertex from the representative size-23 support gives 23
  binary size-22 supports; C++ AC+MRV hom test gives **UNSAT for all 23**
  (`members/c7-pod-l/outputs/test22_subsets.txt`).
- **Not all size-22 binary supports are subsets of size-23 supports.** Lead
  example
  `S0=[0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47]`
  is clique-feasible, size22, not contained in any of the 147 size-23
  supports, and its `Q[S0]→complement(Q)` hom is **UNSAT**
  (`hom_support.cpp`/`hom_nonextend_test.txt`). Thus Phase-4's 12 removal
  orbits are only a subclass; the remaining 61 binary orbits in w3's list
  are mostly this new kind.
- No lift SAT was found; no `M22_FOUND`/22-set exists in any output. If
  `α(Q²)=22`, pure Q²-product rate is `√22=4.690415760`; if 21,
  `√21=4.582575695`; both `<θ(Q)=5.216754753`. A hypothetical 22-set would
  lift to a 1078-word `C7⁶` code, rate `1078^{1/6}`; none constructed.

### 1.4 What would settle it

Finish the exhaustive orbit enumeration (resumable `enumerate_m22.py`:
67/unknown orbits done, remaining unclassified) and confirm all remaining
lifts UNSAT ⇒ `α(Q²)≤21` ⇒ exact **21**; or find one SAT lift ⇒ verified
22-set ⇒ exact **22**. Currently: **75 distinct orbits all UNSAT, partial
coverage only; rigorous interval `[21,22]` unchanged**.

---

## 2. Theta-tightness / H3 context (w2 + Phase-4 synthesis)

- **No strict multiplicative upper bound below `θ(Q)=5.216754752740535`.**
  `θ(Q)=θ(C7)³/7`; `θ(Q²)=27.214530150240957`; θ = Schrijver θ′ =
  Delsarte LP on Q; `θ(complement Q)=9.392812643580513` (product49).
- **`θ(G′)`:** still in `[20,27.214530150240957]`, unsolved (Phase-4
  adapted bases for 27 irreps/1672 columns/6759 edge orbits; barrier only
  weak feasible y≈1915).
- **Fractional Haemers:** `√21=4.582575695 ≤ Θ(Q) ≤ H_f(Q;F) ≤ 6.125`
  (`χ_f(complement Q)=49/8`); no `(s,d)`-presentation with `d/s<5.21675`
  found. `G_p` best explicit Q value 6.398402 > θ(Q) (Phase 4).
- **H3 conditional (Pod S; open):** if
  `ρ₂(G⊠H) ≤ C ρ₂(G)ρ₂(H)` with `C < θ(Q)/4 = 1.3041887` (e.g. `C≤5/4`),
  then `Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)`, refuting `Θ(Q)=θ(Q)` (and hence the
  conditional equality route to C7), **not** proving `Θ(C7)<θ(C7)`.
  `C=1` is false; `C≥5/4` forced; observed sup ratio 1.25.
- **All-n rates:** at best `√22=4.690415760` (if 22), currently certified
  `√21=4.582575695`; threshold to beat certified C7 checkpoint via coset
  lift `B³/7≈4.9438`; equality `θ(Q)=5.216754753`. No theta-rate family.
- **Conditional one-way:** `Θ(Q)=θ(Q)` ⇒ `Θ(C7)=θ(C7)` via
  `Θ(C7)≥(7Θ(Q))^{1/3}`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse
  NOT established.

---

## 3. Claim ledger (Phase 5)

| # | claim | status | evidence |
|---|---|---|---|
| P5-1 | size-22 row-fibre patterns have `m_x∈{0,1,2}`, at least one `1`; WLOG `m_0=1` | exact ILP + transitivity | w1/w3/w4 |
| P5-2 | all 23 deletions from representative size-23 support: hom UNSAT | exact finite check | lead `test22_subsets.txt` |
| P5-3 | non-extendable binary size-22 support exists; its hom UNSAT | exact example | lead `hom_nonextend_test.txt`; w4/w5 |
| P5-4 | w3 exhaustive orbit enumeration of size-22 m: 67 orbits, all lifts UNSAT (max nodes27,953; no limit hit); `completed=false` | partial exhaustive | w3 `m22_enumerate.json` |
| P5-5 | w1 independent: 44 orbits, union with w3 =75 distinct orbits, all lifts UNSAT; audit of all67 w3 orbits UNSAT | partial exhaustive/audit | w1 `compare_orbits.json` |
| P5-6 | w4 audit: formulation sound/complete conditional on completion; 36 reps retested UNSAT | audit | w4 `w3_enum_audit.json` |
| P5-7 | **`21≤α(Q²)≤22` unchanged; exact open {21,22}; no22-set, no proof α≤21** | honest open | this report |
| P5-8 | theta-tightness open: no multiplicative upper <θ(Q); fractional Haemers √21≤Θ(Q)≤H_f≤6.125; θ(G′) unsolved | negative/open | w2 README |
| P5-9 | H3 conditional: C<1.3041887 ⇒ F₂(Q)≤5<θ(Q) refutes equality route (not C7 upper); H3 open; C=1 false, C≥5/4 forced, ratio1.25 | cited conditional | Pod S Phase4; w2/w5 |
| P5-10 | one-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established | proved conditional | Phase3–5 |
| P5-11 | no invalid value cited; prior retractions (Phase3 lead exact_alpha_q2_milp) retained; w5 heuristic lift tests not exhaustive | audit | w4/lead |

---

## 4. Remaining blockers / next steps

1. **Exact `α(Q²)∈{21,22}`:** resume exhaustive orbit enumeration of size-22
   row-fibre patterns `m∈{0,1,2}`, `Σm=22`, `u_0=1`; 67 (w3) / 44 (w1) done,
   union75 distinct, all UNSAT; remaining orbits unclassified. All UNSAT ⇒
   `α=21`; any SAT lift ⇒ verified 22-set (`α=22`, lift to 1078-word
   `C7⁶` code). Alternative: direct MILP/B&B on `G′` with row-fibre cuts.
2. **Theta-tightness:** no multiplicative functional `<θ(Q)`; fractional
   Haemers open; `θ(G′)` 27-block SDP unsolved; H3 open (C<1.3041887 would
   refute equality route for Q); theta-rate family absent.
3. **Uniform Fourier-defect gap** remains analytic obligation.

**Bottom line.** Phase 5 reduced size-22 patterns to `{0,1,2}` and showed 75
distinct `Aut(Q)`-orbits (all lifts UNSAT) — substantial partial exhaustive
coverage but not a proof of `α≤21`; no 22-set. Rigorous interval stays
**`21≤α(Q²)≤22`**. No theta-tightness decision; no finite-only Θ claim.
