# c7-l-w5 — Phase 9: a=#twos ≥ 4 feasibility search and normalized binary MILP

Worker `c7-l-w5`, Pod L, Phase 9. Read `PHASE8_SYNTHESIS.md` and phase-8
outputs. Wrote only under this member directory; no git/installs/subagents/
binaries; Python `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** Search feasible size-22 row-fibre patterns with
`a=#{x:m_x=2} ≥ 4` (none known) by penalty SA/MILP/constructive methods; help
binary `a=0` by the 49-var binary model with normalization `u0=1,u1=0` and
no-good cuts for raw known images satisfying both. **Outcome:** no feasible
`a≥4` pattern found; binary normalized MILP timed out with no solution; no
lift CSP triggered; no 22-set. `21 ≤ α(Q²) ≤ 22` unchanged; no `Θ(C7)` claim.

## Results

`scripts/p9_search.py`, `outputs/p9_search.json`, `outputs/p9_search.log`,
`outputs/p9_summary.txt`:

- **Known raw set.** `Aut(Q)`-orbit images of the canonical90 patterns =
  **23,912** encoded patterns (base-3), reproduced here.
- **Part A — SA/penalty local search with `a≥4`.** State
  `m∈{0,1,2}⁴⁹`, `Σm=22`, `a=#{m_x=2}≥4` enforced on every move; penalty
  `Σ_C max(0,Σ_{x∈C}m_x−4)` over all 1379 maximal cliques; unit transfers
  `i→j`, exact delta via clique-incidence bitsets (`A4/A5` masks); chains from
  random `a=4..10` states, `T:1.3→0.03`, 2000 steps/chain, 20 s budget.
  **Result: 130 chains, 244,097 steps; best penalty 20 (never reached 0);
  0 feasible `a≥4` patterns found.**
- **Part B — MILP feasibility with `a≥4`.** Variables `y_i` (twos), `z_i`
  (ones), `m=2y+z`, `y+z≤1`, `Σm=22`, `Σy≥4`, 1379 clique rows
  `Σ_C m≤4`. 5 random-objective trials within 15 s (3 s limit each):
  **no feasible pattern found** (no solution/incumbent).
- **Part C — binary `a=0` normalized MILP.** 49 binary vars, 1379 clique
  rows, `Σu=22`, `u0=1`, `u1=0`, plus **7,107 no-good cuts**
  `Σ_{i∈S}u_i≤21` for all raw known orbit images with `u0=1,u1=0`.
  3 random-objective trials within 18 s (6 s limit each): **all HiGHS
  Status 13 Time limit reached, no primal solution**; no new binary support
  found. (This normalization covers only patterns admitting a raw image with
  `u0=1,u1=0`; non-exhaustive.)
- **Lift handling.** Any penalty−0 feasible pattern would be checked against
  the 23,912 raw known images and, if new, tested by the phase-7 exhaustive
  AC-3+MRV `H_m→complement(Q)` CSP; if SAT, 22-set verification (231 pairs)
  and C7⁶ lift would follow. **None was found**, so no CSP/witness was
  triggered (`found_sat=false`, no witness files).

## Rates / theta context (concise)

- If `α(Q²)=21`: pure Q²-product rate `√21=4.582575695`; if 22:
  `√22=4.690415760`; both `<θ(Q)=5.216754753`; product families capped at
  `√22`; `θ(Q²)=27.214530` far above finite bounds.
- H3 route remains rigorously closed (Phase-6 synthesis exact PSD `U1,U2`
  force `Cρ₂(Q)≥5.234013>θ(Q)`); universal finite H3 open.
- `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` one-way remains the open equality target.

## Files / reproduce

- `scripts/p9_search.py` → `outputs/p9_search.{json,log}`
- `outputs/p9_summary.txt`, `README.md`, `submission.json`

Env budgets used: `SA_BUDGET=20 MILP_A4_BUDGET=15 BIN_BUDGET=18`.
