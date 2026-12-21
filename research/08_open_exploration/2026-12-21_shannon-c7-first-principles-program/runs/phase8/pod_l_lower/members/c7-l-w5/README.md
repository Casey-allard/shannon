# c7-l-w5 — Phase 8: penalty SA escape search for new size-22 row-fibre patterns

Worker `c7-l-w5`, Pod L, Phase 8. Read `PHASE7_SYNTHESIS.md` and phase-7
outputs. Wrote only under this member directory; no git/installs/subagents/
binaries; Python `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** Escape known locally maximal size-22 row-fibre patterns to find
any **new feasible `m∈{0,1,2}^49`, `Σm=22`** (clique-feasible) or 22-set.
**Outcome:** no new feasible pattern/orbit found by 2.24M SA steps or MILP
sampling; no SAT lift. `21 ≤ α(Q²) ≤ 22` unchanged; no `Θ(C7)` claim.

## 1. Known orbit closure

`scripts/escape_search.py`, `outputs/escape_search.json`,
`outputs/p8_summary.txt`, `outputs/milp_sample_check.json`:

- Lead `known_union_all.json` = **90 size-22 orbits**. Their raw `Aut(Q)`-orbit
  images (Aut order 294) = **23,912 distinct encoded patterns**.
- All **171/171** known collected patterns from the phase-7 loader lie in
  these raw images — so the canonical 90 is orbit-closed over all known
  patterns (phase-6 extras and 20 earlier random patterns are not new orbits).
- `Q` data/maximal cliques: 49 vertices, 1379 maximal cliques; penalty
  `P(m)=Σ_C max(0, Σ_{x∈C}m_x − 4)`.

## 2. Penalty local search / simulated annealing

`scripts/escape_search.py`:

- State `m∈{0,1,2}^49`, `Σm=22`. Moves: unit transfer `i→j` (`m_i>0`,
  `m_j<2`). Penalty delta computed with bit operations on clique incidence
  masks: `Δ = #(C∈C_j\C_i: S_C≥4) − #(C∈C_i\C_j: S_C≥5)`, maintained via
  `A4/A5` threshold bitsets over 1379 cliques.
- Chains start from known patterns perturbed by 1–6 random unit moves
  (75%) or from random capacity-2 compositions (25%); SA temperature
  `T:1.2→0.03`, 2500 steps/chain; when `P(m)=0` the encoded pattern is
  checked against the 23,912 raw known images; new ⇒ exhaustive lift CSP.
- **Run result (`SA_BUDGET=45 s`):** **914 chains, 2,237,132 steps**; best
  penalty 0 reached (only known feasible patterns visited); **0 new feasible
  patterns**, `new_patterns.json = []`, no SAT lift (`found_sat=false`).
- Additional MILP random-objective sampling: 5 feasible patterns from 11
  trials within 25 s; all 5 lie in raw90 (known) and all are exhaustively
  UNSAT via the phase-7 AC-3+MRV `H_m→complement(Q)` CSP (nodes 23–55,505).
- **Conclusion:** no new feasible size-22 pattern or orbit was found; the
  canonical90 raw set was not escaped by this search. Known orbit enumeration
  remains incomplete (sibling phase-7 MILPs hit time limits with 0 new
  orbits), so `α(Q²)∈{21,22}` remains open.

## 3. Rates / theta context (concise)

- If `α(Q²)=21`: pure Q²-product rate `√21=4.582575695`; if 22:
  `√22=4.690415760`; both `<θ(Q)=5.216754753`; product families capped at
  `√22`; `θ(Q²)=27.214530` far above finite bounds.
- H3 route remains rigorously closed (Phase-6 synthesis): exact PSD
  certificates `U1=4.06288159`, `U2=4.01221759` bound `ρ₂(Q)`; with
  `α(Q²)≥21`, any H3 constant forces `C≥21/U²` and
  `Cρ₂(Q)≥21/U2=5.234013>θ(Q)`; universal finite H3 open.
- `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` one-way remains the open equality target.

## 4. Files / reproduce

- `scripts/escape_search.py` → `outputs/escape_search.json`, `escape_search.log`,
  `new_patterns.json` (empty), `milp_sample_check.json`
- `outputs/p8_summary.txt`, `README.md`, `submission.json`

Run with `SA_BUDGET=45 CHAIN_STEPS=2500 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/escape_search.py`.
