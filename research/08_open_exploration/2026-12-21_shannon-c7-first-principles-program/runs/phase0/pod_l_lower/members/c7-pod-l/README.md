# c7-pod-l — Pod L lead member (all-n lower-bound / equality architecture)

**Role:** lead of Pod L (`c7-pod-l`, 6 agents: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-48`; campaign
`2026-12-21_shannon-c7-first-principles-program`, pod dir
`runs/phase0/pod_l_lower/`.

## Objective

Find an all-`n` construction giving `liminf α(C7^⊠n)^{1/n} ≥ θ(C7)`, or an
all-`n` structural theorem forcing `Θ(C7)=θ(C7)` (equality branch of
DIAGNOSIS.md §1B/§1C). Try to understand whether the newest row-dependent
substitution mechanism can be iterated to close the gap (it cannot merely by
re-encoding; see below).

## Lead contributions

1. **OBJECT.md** — exact construction family: *versioned block products*
   (`A = (A_1,...,A_s)` disjoint independent block codes in `C7^m`; looped
   conflict graph `H_A`; `R_m(A)=sup_N (max_{W indep H_A^⊠N} Σ_w∏|A_{w_j}|)^{1/(mN)}`).
   Proved: block separation & weight formula (Lemma 1.3), universality
   `sup_{m,A}R_m(A)=Θ(C7)`, renormalization monotonicity
   `R_{mN}(B)≤R_m(A)` (Lemma 2.1), no single-version θ-tightness (3.1),
   Perron obstruction (Prop 3.3: `θ` has conjugate in `(−12,−11)`, so not the
   spectral radius of any nonnegative integer matrix), irrationality of all
   `θ^d` (Lemma 3.4). The single open lemma is the existence of a θ-tight
   block system (`R_m(A)=θ`).
2. **CALIBRATION.md** — exact rational enclosure of `θ` (60-digit exact
   truncation), exact `floor(θ^d)` for `d≤10`, exact small codes `α_1=3`,
   `α_2=10` (verified; HiGHS MILP optimum 10), C5 pentagon control
   `R_1(Z5)=√5`, block-system base identities B1–B7, and the external
   preprint's price/rate numbers.
3. **BLOCKER.md** — the single missing lemma `L★` and the exact status of
   every attempted route.
4. **LEDGER.md / ROSTER.json / POD_REPORT.md/json** — pod ledger, roster,
   final report (written after the five worker reports).

## Exact functions / identities proved here

- `R_m(A) := sup_{N≥1} (max_{W indep. H_A^⊠N} Σ_{w∈W} ∏_j |A_{w_j}|)^{1/(mN)}`.
- `R_m(A) ≤ θ(C7)`; `R_1(singletons ↦ Z7) = Θ(C7)`; `R_1(singletons ↦ Z5) = √5`.
- `θ` cubic `x^3+7x^2−49x+49`; roots `3.3176672073940953927…`,
  `1.2741266790…`, `−11.5917938864…`.
- `θ` is not a Perron number.

## Files

| path | purpose |
|---|---|
| `scripts/lead_analysis.py` | exact lead calibration: θ brackets/roots/floor table, C7^2 M10 + MILP, C5 pentagon, block-system base identities B1–B7 |
| `outputs/lead_analysis.json` | captured exact output |
| `outputs/lead_analysis.err` | stderr (empty) |

Run:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/lead_analysis.py > outputs/lead_analysis.json
```

## Status

**Definition-first phase complete.** Missing lemma: `L★` (θ-tight block
system). No finite witness is claimed as a capacity proof; `Θ(C7)` remains
open.
