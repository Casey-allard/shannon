# c7-v-w3 — Phase-3 independent adversarial audit of Pod L (Q_H upper bounds / theta-tightness)

**Auditor:** `c7-pod-v/c7-v-w3` · **tree** `tree-6be26c8968d658d3` · **shared task** `task-65`
**Target:** `runs/phase3/pod_l_lower/` (`c7-pod-l`, `c7-l-w1..w5`)
**Write scope:** `runs/phase3/pod_v_verify/c7-v-w3/` only; phase0–2 read-only.
**Env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
**Machine-readable ledger:** [`submission.json`](submission.json) — 9 candidates, 8 errata/scope notes.

> ## FINAL ANSWER
> **No complete proof and no equality.** Pod L phase 3 does **not** prove `Theta(Q)=theta(Q)` and gives **no all-n multiplicative upper bound below**
> `theta(Q)=theta(C7)^3/7=5.216754752740535`. The **Theta(C7) corridor is unchanged**:
> `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
>
> **What it does prove:** the rigorous **finite** bounds **`21 <= alpha(Q^2) <= 23`**, strictly below
> `theta(Q^2)=27.214530150240957`; a verified 21-set lifting to a 1029-word independent code in `C7^6`
> (rate `3.177380523663`); `Theta(Q) >= sqrt(21)=4.582575694956` by products; exact algebraic
> `theta(Q)=theta(C7)^3/7=-35+98y-42y^2` for all eight `H` (independently field-verified in `Q(y)`);
> `theta(Q^2)=theta(Q)^2`; and an honest negative/open status for `theta(G')` and fractional Haemers.
> The finite gap is **level n=2 only** and must not be promoted to an all-n `Theta(Q)` bound
> (`alpha` is supermultiplicative: product of independent sets; e.g. `alpha(C5^2)=5>4=alpha(C5)^2`).
>
> **One logical overclaim in root/w3:** `Theta(Q)=theta(Q) <=> Theta(C7)=theta(C7)` (and w3's "iff").
> Only `Theta(Q)=theta(Q) => Theta(C7)=theta` and its contrapositive `Theta(C7)<theta => Theta(Q)<theta(Q)`
> are proved (coset lift `Theta(Q)<=Theta(C7)^3/7`). The reverse implication is **not proved**; replace `<=>`/`iff` by `=>`/`if...then`.

## 1. Deliverables audited

Root `PHASE3_RESULTS.md` (13,032 bytes; 14:27 rev), `members/c7-pod-l/{README.md,submission.json,scripts,outputs}`,
`members/c7-l-w1..w5/{README.md,submission.json,scripts,outputs}`. Poll log `outputs/pod_l_phase3_poll.log`.

## 2. Per-candidate verdicts (details in `submission.json`)

| id | claim | verdict |
|---|---|---|
| L-P3-1 | `alpha(Q^2)>=21` explicit 21-set; lift 1029-word `C7^6` code rate 3.177380523663; `alpha(Q^3)>=84`; `Theta(Q)>=sqrt(21)=4.582575695` | **VALID / EXACT**. Independently verified 21 distinct points, 210 pairs, 0 conflicts; lifted 1029 distinct words, 0 conflicts in `C7^6`; rate matches. Still below threshold `B^3/7~4.9438` and `theta(Q)`. |
| L-P3-2 | Row-fibre lemma; `alpha(Q^2)<=24` via 294 Aut images/coverage48; integer row-fibre ILP over all 1379 maximal cliques gives upper **23** | **VALID / COMPUTER-ASSISTED EXACT, FINITE LEVEL ONLY**. Independently: `alpha(Q)=4` MILP optimal; Aut=49×6=294; C0 8-clique; 294 images cliques; coverage each vertex48 → `|S|<=294*4/48=24.5` →24. Independent Bron–Kerbosch: 1379 maximal cliques `{8:49,7:1330}`; independent HiGHS ILP `max sum m_x` with `sum_{C}m<=4` is optimal **23.0** (integral m, sum23, satisfies all cliques); size8-only gives 24. Hence rigorous **21<=alpha(Q^2)<=23**. Finite gap only — alpha supermultiplicative, so no `Theta(Q)<=sqrt(23)` or `sqrt(24)` follows. |
| L-P3-3 | Lead early `exact_alpha_q2_milp` claiming `alpha=24`/24-set RETRACTED (only 98 fibre inequalities, no Q² conflict edges; 24-set has 76 conflicts) | **REFUTED artifact / RETRACTION CORRECT**. Independently confirmed structure and 76-conflict finding from Pod V w5; size8-only ILP optimum 24 vs all-clique 23. Root no longer cites old artifact. |
| L-P3-4 | G'=Q²[N̄(0)]: 1672 vertices, 444588 edges, 45 orbits, 42816 ordered-pair orbits, ω=64, fractional clique cover ≥26.125; `alpha(G')∈[20,22]`; `theta(G')` SDP reduction (27 PSD blocks, 42816 vars, 6759 constraints) **not solved**; no `theta(G')<26`/value claimed | **VALID EXACT STRUCTURE / OPEN SDP**. w2 honestly reports no value; w3/w4 audit matches counts. `alpha(Q²)=1+alpha(G')` by vertex-transitivity; `[20,22]` follows from `[21,23]`. `1672/64=26.125` is a lower bound for fractional clique cover (hence an obstruction for that upper-bound route), **not** an upper bound on `theta(G')`. Nothing here bounds `Theta(Q)` below `theta(Q)`. |
| L-P3-5 | Fractional Haemers: `sqrt(21)<=Theta(Q)<=H_f(Q;F)<=H(Q;F)<=chi_f(complement Q)=49/8=6.125`; no `(n,d)` presentation with `n/d<5.21675475`; d=1 rank≤5 probes negative; open | **VALID NEGATIVE / OPEN**. Inequalities and `49/8` are correct for vertex-transitive Q with ω=8. No presentation below θ produced; no strict all-n bound. |
| L-P3-6 | Exact `theta(Q)=theta(C7)^3/7=-35+98y-42y^2` in `Q(y)` for all 8 H; `theta(Q²)=theta(Q)²`; Delsarte LP = θ, Schrijver θ'=θ on Q and powers; complement θ=49/θ; fractional clique cover 49/8 | **VALID / EXACT ALGEBRAIC θ + NUMERICAL SCREENS**. Independently field-verified w1 phase-2 primal/dual certificates for all 8 H with own `Q(y)` arithmetic (`y³=y²+2y−1`): x0=1/49, all 49 primal Fourier eigenvalues ≥0, primal objective `(-35,98,-42)`; all 49 dual eigenvalues ≥0, dual objective target; dual stationarity `Σ_k y_k·2cos(k·d)=−98` for all 11 nonedge reps; `Σ y_k=49 c0`. **ALL EIGHT CERTIFIED**. Identity checked exactly in `Q[y]`. Own CLARABEL SDP θ=5.2167547527836655, θ'=5.216754752750511; Delsarte LP=5.216754752740532; Fourier LP θ=5.216754752740542; complement θ=9.392812643580514, θ·θ̄=49. Q²: independent orbit Fourier LP θ=27.214530150240986, θ'=27.214530150240968; full Delsarte LP (2401 chars/836 pairs)=27.214530150240744; θ(Q)²=27.214530150240957 — equal within ≤3e-13. θ'=θ exact equality at Q is only numerical (~1e-11); no separate exact θ' certificate, irrelevant to θ exactness. |
| L-P3-7 | Conditional equality retained as `Theta(Q)=theta(Q) <=> Theta(C7)=theta(C7)`; root lines 22–23, 205; w3 A1 "iff" | **CONDITIONAL forward/contrapositive VALID; "iff"/"<=>" reverse OVERCLAIM**. Coset lift gives `Theta(Q)<=Theta(C7)^3/7`; if `Theta(Q)=theta(Q)` then `Theta(C7)>=(7Theta(Q))^{1/3}=theta`, so `Theta(C7)=theta`; contrapositive `Theta(C7)<theta ⇒ Theta(Q)<theta(Q)`. Reverse `Theta(C7)=theta ⇒ Theta(Q)=theta(Q)` is not proved; root lines 164–165 and w2 README state only correct directions. Fix root/w3 wording. No equality or strict all-n bound proved. |
| L-P3-8 | Scratch/incomplete: structural MILP LP=24.0 no MILP bound; 2D fibre LP unfinished; Delsarte M26 feasible/M27 timeout; w1/w4/w5 B&B/ILP timeouts; w4 [21,24] before upper23 | **VALID HONEST INCOMPLETE / NO CLAIM**. No scratch value used in root bounds. w4 and w2 worker docs still state `[21,24]` / `alpha(G')∈[20,23]`: stale; root `[21,23]` / `[20,22]` authoritative. |
| L-P3-9 | Overall: corridor unchanged; no all-n family approaching θ(Q); no multiplicative upper bound below θ(Q); finite interval 21..23; no finite-only Θ claim | **OPEN / CORRECT OVERALL NEGATIVE STATUS** (modulo iff wording). Best `Theta(Q)` bracket: `sqrt(21)=4.582575695 <= Theta(Q) <= theta(Q)=5.216754753`; equality and strict multiplicative gap both open. `Theta(C7)` corridor unchanged; no complete proof. |

## 3. Independent receipts (`outputs/`)

- `exact_theta_identity.out` — exact polynomial reduction `theta(C7)^3/7 = -35+98y-42y^2` in `Q[y]/(y^3-y^2-2y+1)`.
- `exact_theta_certificates_verified.json/.out` — all 8 H: independent `Q(y)` verification of Pod V w1 primal/dual certificates (`all_eight_certified: true`; target triple -35,98,-42; min eigenvalues exactly 0; dual stationarity true).
- `qh_core_check.out` — Q invariants/spectrum, direct θ/θ′ SDP, Delsarte LP, θ(C7) identities.
- `qh_fourier_indep.json` — Fourier LP Q/Q², θ/θ′/complement; Q² orbit reduction (6 linear aut, 66 orbits, 728 S2, 364 reps): θ=27.214530150240986, θ′=27.214530150240968.
- `qh_delsarte_q2.json` — full-space Delsarte Q=5.216754752740532, Q²=27.214530150240744.
- `audit_fiber_bound.json/.out` — α(Q)=4 MILP optimal, clique8, Aut294, coverage48, bound floor(24.5)=24.
- `audit_alpha_q2.json/.out` — independent maximal clique enumeration 1379, ILP optimum23, size8-only24, 21-set independent, lift 1029 words/0 conflicts/rate3.1773805236628263.

## 4. Errata / scope notes

1. **Root `PHASE3_RESULTS.md` lines 22–23 and 205 + w3 A1**: `Theta(Q)=theta(Q) ⇔ Theta(C7)=theta(C7)` / "iff" is wrong; only `⇒` and contrapositive. Replace with `if ... then` (or supply reverse proof).
2. **Stale worker docs**: w4 submission/README and w2 README/submission say `[21,24]` / `alpha(G')∈[20,23]`; superseded by all-clique ILP **upper 23** (root `[21,23]`, `alpha(G')∈[20,22]`). w2 `gprime_structure.json` `bounds_context` also stale.
3. **Finite-only scope**: `alpha(Q²)<=23` (and `<=24`) are finite n=2 bounds; `alpha` is supermultiplicative, so they do not bound `Theta(Q)`. Root correctly avoids promotion; keep it that way.
4. **w2 fractional clique cover 26.125**: lower bound for fractional clique cover/that method, not an upper bound on `theta(G')`; w2 wording is heuristic and does not claim a θ(G') value.
5. **Retraction correct**: lead `exact_alpha_q2_milp` 24 is invalid (only fibre inequalities; 24-set has 76 conflicts); old artifact not cited. Independently confirmed.
6. **θ′ exactness**: θ′ matches θ numerically (Q ~1e-11, Q² ~1e-14) and is multiplicative, but I located no separate exact `Q(y)` θ′ certificate; only θ exact value is field-certified. No gap beyond solver tolerance.
7. **Carried phase-2 facts** (spectrum, Aut, association scheme, S_H frames): consistent with my independent Q invariants; phase-3 exact θ certificate is based on Q's Fourier LP and is independent of those structural details.

## 5. Bottom line for Pod V / root

- **Complete proof / equality? NO.** `Theta(Q)=theta(Q)` is open; no multiplicative upper bound below `theta(Q)`; no fractional Haemers presentation below θ; `theta(G')` unsolved.
- **Strict bound?** Only **finite-level**: `21 <= alpha(Q²) <= 23 < theta(Q²)=27.214530150240957`. No strict all-n `Theta(Q)` bound. This finite gap does not refute `Theta(Q)=theta(Q)` and does not prove `Theta(C7)<theta`; it only sharpens finite code data and narrows the equality-branch candidate.
- **Theta(C7):** corridor unchanged; no complete proof.
