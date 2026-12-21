# POD_REPORT.md — Pod A Phase 1 (`c7-pod-a`, task-54)

| Field | Value |
|---|---|
| Pod | `pod_a_algebraic` (`c7-pod-a`) |
| Campaign / phase | `2026-12-21_shannon-c7-first-principles-program`, Phase 1 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-54` |
| Headcount | 6 (lead + c7-a-w1..w5; same roster as Phase 0) |
| Status | Phase 1 complete — no sub-θ bound; G_p open; Θ_box prior-art + new finite C₇⁴ rank-146 result |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` (unchanged) |

## Verdict

**Target 1 (PSD box power law; Θ_box prior art).** Acknowledged as Stage-27 /
Stage-18 prior art. New exact computation: `\barχ(C₇³)=49`; explicit integer
strict Gram `V∈Z^{2401×146}` proves **`r_+(C₇⁴)≤146` (`Φ_box≤147`,
root `147^{1/4}=3.4820 > θ`)**; target `r_+(C₇⁴)≤120` not reached.
Truncations/optimization at rank≤120 fail to produce a strict Gram (not a
proof of infeasibility). Proved the block-simplex/clique-cover factorized lift
family can **never** certify `Θ_box<θ`: `ρ=lim \barχ(C₇^b)^{1/b} ∈
[3.5, 49^{1/3}≈3.659]` and `limsup Φ_box(C₇^n)^{1/n}≤ρ`. Aut-symmetric
minimal ranks n=2,3,4 = 16,74,448; explicit wreath rank-16 matrix refutes a
recorded "floor 24". Lower bound audit: only `r_+≥α−1` (`r_+(C₇⁴)≥107` from
prior α(C₇⁴)=108). Missing: non-factorized compression / power law.

**Target 2 (G_p Schatten-p block functional).** Corrected the false Phase-0
claim `G_p≥n^p`. Exact d=2 clique witness `N_7` gives
`G_p(C₇)≤3.5·2^p` with rigorous rational intervals (`3.512151` at p=1/200,
`3.548858` at p=1/50, `3.751207` at p=1/10, `4.020444` at p=1/5,
`4.949747` at p=1/2 — all >θ). No d-representation with
`Σσ_i(M)^p/d<θ` was found in block-circulant d=1..5,7, general d=2 multistart
L-BFGS (lead), 7000-sample d=2 / 1500-sample d=3 Monte Carlo, differential
evolution, PSD weighted fractional-clique polytopes (d=2,4), and seeded basin
searches. Rigorous window `3.2588407547461085 ≤ G_p(C₇) ≤ 3.5·2^p`.
Missing: proof `G_p≥θ` / `G_p≥H_f`, or explicit sub-θ representation.

**`c7-a-w3`** delivered late: lower-bound screen (only `α−1`; Forster bound
useless; inertia gives independence upper bound not rank lower bound; trace/
fractional collapse), reconstruction of `V₄₁`/rank-10 witnesses, and lift
bounds n=1..6 with roots 3, 3.316625, 3.476027, 3.522737, 3.579938, 3.594249.
The rank-constrained SDP at ranks 107..120 was **not run** (heavy
~2.6–2.9×10⁵ variables); Phase-2 item.

## Member outputs

- `c7-pod-a` (lead): `PHASE1_RESULTS/BLOCKER/LEDGER`, `ROSTER.json`, this
  report; `scripts/gp_d2_search.py` (56-param general d=2 multistart L-BFGS),
  `scripts/gp_spectral_relax.py` (spectral relaxation diagnostic),
  `scripts/clique_cover_search.py`.
- `c7-a-w1`: exact m₃=49 cover, integer rank-146 C₇⁴ witness, truncation /
  k=120 optimization probe.
- `c7-a-w2`: prior-art audit, Aut-symmetric ranks 16/74/448, explicit
  wreath rank-16 matrix, all-n lift-rate theorem `ρ∈[3.5,49^{1/3}]`,
  lower-bound audit.
- `c7-a-w4`: G_p definition/laws/correction, exact N_q certificate, interval
  certificates, all G_p searches, theorem attempt.
- `c7-a-w5`: independent verification of m₃=49, rank-146 witness, G_p
  candidates/prior-art, sibling rechecks (w1,w2,w4 PASS; w3 absent).
- `c7-a-w3`: **no deliverables received**.

## Artifacts

`PHASE1_RESULTS.md`, `PHASE1_BLOCKER.md`, `PHASE1_LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md`, `POD_REPORT.json`, `STATUS.md`, and member dirs
`agents/{lead,c7-a-w1..w5}/`.
