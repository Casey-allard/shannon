# Pod L — PHASE 6 RESULTS: resumed size-22 orbit enumeration PARTIAL; `21 ≤ α(Q²) ≤ 22` unchanged

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-79` (`solve-p6-l`).
**Phase-6 dir:** `runs/phase6/pod_l_lower/`.
**Inputs:** campaign `PHASE5_SYNTHESIS.md`; phase-5 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- **Rigorous finite interval unchanged:** **`21 ≤ α(Q²) ≤ 22`**
  (`α(G′)∈[20,21]`). **Exact `α(Q²)∈{21,22}` is OPEN.**
- **No 22-set found; NO proof of `α(Q²)≤21`.** The resumed exhaustive
  `Aut(Q)`-orbit enumeration of size-22 row-fibre patterns did **not** reach
  MILP infeasibility/status2. At the lead-deadline wrap the canonical
  cross-source union is **88 distinct orbits, all lifts UNSAT** (partial
  coverage only). Several runs were still finding new orbits when stopped;
  enumeration is incomplete.
- **Retraction preserved:** w3's `m22_resume_final.json` briefly reported
  `completed:true`; Pod V audit showed this was a HiGHS **time-limit
  (status1)** misclassified as complete by `completed:(status!=0 or x is None)`.
  w3 corrected to `completed=false`, `last_status=3`; README/submission
  retracted the completion claim. Never cite it as `α≤21`.
- **Theta-tightness/H3 open.** No new strict multiplicative bound below
  `θ(Q)=5.216754752740535`; H3 corrected statement below. No finite-only Θ claim.

---

## 1. Resumed orbit enumeration: what was achieved, what remains

Phase-5 state: 75 distinct `Aut(Q)`-orbits of size-22 row-fibre patterns
`m∈{0,1,2}^{49}`, `Σm=22`, clique constraints (`Σ_{x∈C}m_x≤4` for all
1379 maximal cliques), WLOG `m_0=1`, all lifts UNSAT; enumeration incomplete.

### 1.1 Canonical known set and methods

- **Lead** built canonical `members/c7-pod-l/outputs/known_orbits75.json`
  from w3 P5 (67) + w1 P5 (44); canonical intersection36 → **75 distinct
  orbits** (orbit sizes 294×63, 147×11, 98×1 → 20,237 images). Built resumed
  MILP (u=[m≥1], w=[m≥2], w≤u, Σm=22, u0=1, no-good cuts for all orbit
  images). Fixed an initial sign error (`w_i−u_i≤0`); after the fix the model
  found genuine new orbits; lead discovered new orbits beyond75 (w1 canonical
  sources `leadp6=2`, `leadlast=1`), all lifts UNSAT (23 nodes).
- **w1** resumed MILP seeded with all75 known orbits (initial 8,996 cuts) and
  incrementally added cuts for all `m_0=1` images under full `Aut(Q)` (order
  294). It found **11 new orbits** (labels76..86), all lift UNSAT by fast
  AC-3+MRV (23 nodes, ~0.5–0.9 s each); last MILP status0/new orbit86, next
  solve interrupted by deadline. Cross-source canonical union built by w1 at
  wrap: **88 distinct orbits** (`members/c7-l-w1/outputs/final_union_orbits.json`:
  w3p5 67, w1p5 44, w3p6all 76, w4p6new 6, w1p6new 11, leadp6 2, leadlast 1
  → union88), all lifts UNSAT.
- **w4** independently seeded all accessible known orbits (84 canonical at
  start), ran its own highspy MILP with cuts for all images with `u_0=1`;
  reached its own **known_orbits=90**, cuts10,691, new6, elapsed137 s, all
  lifts UNSAT, `completed=false` (count is its own accounting; canonical
  cross-source union is88). Enumeration incomplete.
- **w3** resumed from75, found one new orbit (#76) lift UNSAT, then hit its
  120 s time limit; only **76 orbits** partial. After Pod V audit it retracted
  the erroneous `completed:true`; `completed=false`, `last_status=3`
  (timeout), `any_limit_hit=false` only refers to lift node limits, not MILP.
  Its `test_remaining_log.txt` exhibits a further valid orbit beyond76.
- **w5** collected **145 unique feasible patterns** from all sources and ran
  exhaustive AC+MRV lift CSP on each: **all UNSAT** (total 43,793 nodes, max
  40,097, 10.3 s, no witness). This is exhaustive for the 145 collected
  patterns, **not** a canonical complete orbit enumeration; no `α≤21` claim.
- **Lead C++ raw DFS prototypes** (`dfs_m22.cpp`, `dfs_count.cpp`) did not
  finish (naive pruning weak; 67M nodes in 27 s without reaching solutions);
  not used for any claim. Binaries deleted.

### 1.2 Coverage summary at wrap

| source | orbits/patterns | lift status |
|---|---|---|
| Phase5 canonical union (w3 67 + w1 44) | 75 distinct orbits | all UNSAT |
| w1 Phase6 resumed MILP | +11 new orbits (labels76..86) | all UNSAT (23 nodes) |
| w4 Phase6 independent partial | own count known_orbits=90, new6 | all UNSAT |
| w3 Phase6 | 76 partial (1 new) | UNSAT; timeout; completion retracted |
| lead Phase6 | new orbits beyond75 (leadp6 2 + leadlast1) | UNSAT |
| w5 Phase6 | 145 collected patterns exhaustive CSP | all UNSAT |
| **canonical cross-source union at wrap** | **88 distinct orbits** | **all UNSAT** |

**No MILP run reached infeasibility (status2).** The last solves were
interrupted at lead deadline; coverage is **partial**. Therefore the exact
`α(Q²)` remains **open in {21,22}**; the rigorous interval is still
**`21 ≤ α(Q²) ≤ 22`**. No 22-set witness exists in any output.

---

## 2. Theta-tightness / H3 context (w2, corrected)

- `θ(Q)=θ(C7)³/7=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` still unsolved (27-block SDP); θ=θ′=
  Delsarte LP; `θ(complement Q)=9.392812643580513` (product49).
- `G_p` best explicit Q value 6.398402>θ(Q); fractional Haemers
  `√21≤Θ(Q)≤H_f(Q;F)≤49/8=6.125`; no `(s,d)` presentation with
  `d/s<5.21675` found. No new strict multiplicative functional below θ(Q).
- **Corrected H3/ρ₂ statement (Phase-5 synthesis/Pod S; H3 open):**
  `ρ₂(Q)≤4.0065661` is a numerical SDP residual, **not** exact PSD. Exact
  Phase-5 disjunction: **`ρ₂(Q)≥4.0987803` OR H3 with `C≤5/4` fails.**
  Universal `C≥5/4`; if `ρ₂(Q)=4` exactly then `C≥21/16=1.3125`;
  numerically `C≥1.3082015837`; proved size-dependent
  `ρ₂(G⊠H)≤min(|G|/ρ₂(G),|H|/ρ₂(H))·ρ₂(G)ρ₂(H)`.
  Conditional arithmetic: H3 with `C≤5/4` would imply
  `ρ₂(Q)≤4.0987803` and `F₂(Q)≤(5/4)·4.0987803=5.123475375<θ(Q)` — refutes
  the equality route for Q only, **not** `Θ(C7)<θ`. More generally
  `C<θ(Q)/4.0987803=1.2727578379` suffices. Universal finite H3 remains open.
- **Rates (finite conditional):** if `α=21`: `α(G′)=20`, `Θ(Q)≥√21=4.582575695`,
  lift 1029 words in `C7⁶` rate3.1773805237, `α(Q³)≥84`, `α(Q⁴)≥441`,
  `δ₂=0.2283533875`. If `α=22`: `α(G′)=21`, `Θ(Q)≥√22=4.690415760`, lift
  1078 words rate3.2021115724, `α(Q³)≥88`, `α(Q⁴)≥484`,
  `δ₂=0.1916083108`; then `θ(G′)≥21` (so a proof `θ(G′)<21` would settle22
  out). All finite only.
- **One-way conditional only:** `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` via
  `Θ(C7)≥(7Θ(Q))^{1/3}`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse
  NOT established.

---

## 3. Claim ledger (Phase 6)

| # | claim | status | evidence |
|---|---|---|---|
| P6-1 | canonical Phase5 known set =75 distinct Aut(Q)-orbits size-22 | exact canonicalization | lead `known_orbits75.json`; w1 |
| P6-2 | w1 resumed MILP: +11 new orbits (76..86), all lift UNSAT; last MILP status0 orbit86, next interrupted | partial | w1 `resume_log.txt`, `resume_state.json` |
| P6-3 | w4 independent: own known_orbits90/cuts10691/new6, all lifts UNSAT, completed=false | partial (own count) | w4 `full_known_status.json` |
| P6-4 | w3 only76 partial; earlier completed:true retracted (timeout status1 misclassified); corrected completed=false,last_status3 | retracted/corrected | w3 `m22_resume_final.json`; PodV audit |
| P6-5 | w5 145 collected patterns exhaustive lift CSP all UNSAT (43,793 nodes); not canonical exhaustive | partial heuristic/exhaustive-for-set | w5 `exhaustive_csp.json` |
| P6-6 | canonical cross-source union at wrap =88 distinct orbits, all lifts UNSAT | partial only | w1 `final_union_orbits.json` |
| P6-7 | **rigorous 21≤α(Q²)≤22 unchanged; exact open {21,22}; no22-set; no proof α≤21; enumeration incomplete** | honest open | this report |
| P6-8 | theta: no new multiplicative upper<θ(Q); θ(G′) unsolved; fractional Haemers bracket; H3 corrected disjunction, universal C≥5/4, if ρ2=4 then C≥21/16, numeric C≥1.30820158; size-dependent bound | open/negative | w2 `phase6_audit.json` |
| P6-9 | finite rates/lifts for α=21 vs22; one-way conditional Theta(Q)=theta(Q)⇒Theta(C7)=theta | exact conditional/proved one-way | w2/w1 |

---

## 4. Remaining blockers / next steps

1. **Finish exhaustive `Aut(Q)`-orbit enumeration** (resume w1/w4 saved state
   and cuts; canonical union88 tested all UNSAT at wrap). Need HiGHS
   **status2 infeasible** with all orbits included and all lifts UNSAT ⇒
   `α(Q²)≤21` ⇒ exact21; any SAT lift ⇒ verified22-set ⇒ exact22. Check no
   timeout is misread as completion. Remaining orbit count unknown; w1/w4
   were still finding new orbits when stopped.
2. **Theta-tightness:** no multiplicative functional `<θ(Q)`;
   fractional Haemers open; `θ(G′)` 27-block SDP unsolved; H3 open;
   theta-rate family absent.
3. **Uniform Fourier-defect gap** remains analytic obligation.

**Bottom line.** Phase 6 advanced the resumed orbit enumeration from75 to a
canonical union of **88 distinct size-22 orbits, all lifts UNSAT**, but did
not exhaust the orbit space (no MILP infeasibility; no22-set). Rigorous
interval stays **`21≤α(Q²)≤22`**; exact value open. Theta-tightness/H3 open.
No finite-only Θ claim; w3 `completed:true` retraction preserved.
