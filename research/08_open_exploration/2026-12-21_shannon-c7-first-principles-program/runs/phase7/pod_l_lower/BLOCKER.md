# Pod L — PHASE 7 BLOCKER: α(Q²)∈{21,22}; all MILPs time out at 90-orbit cuts; H3 route closed

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-86`.
**Status:** rigorous **`21 ≤ α(Q²) ≤ 22`** unchanged (`α(G′)∈[20,21]`);
exact open `{21,22}`. Canonical union of all accessible phase5/6 sources =
**90 distinct orbits**; no new phase7 orbit; all90 lifts UNSAT; every MILP
ended in timeout/stop, **never HiGHS status2 Infeasible**. No22-set; no
proof `α≤21`. H3 route rigorously dead; theta-tightness open; no finite-only
Θ claim.

## 1. Remaining lemma(s)

> **Q★-finite.** Decide `α(Q²)∈{21,22}`. After adding exact-assignment cuts
> for all `u0=1` images of the 90 known orbits, the 98-binary MILP
> (1379 clique rows, sum22, u0=1;10,691 cuts) is either infeasible or has
> further orbits; HiGHS times out. Need an exact status2 certificate or a
> SAT lift/new orbit/22-set.

> **Q★-asymptotic.** Decide `Θ(Q)=θ(Q)=5.216754752740535`; positive ⇒
> `Θ(C7)=θ(C7)` (one-way). H3 route is dead for every C (see below);
> fractional Haemers/new multiplicative functional remain.

> **H3.** Universal finite H3 open; exact PSD certificates
> `ρ₂(Q)≤U1=4.0628815876049171`, `≤U2=4.0122175913084609` plus
> `α(Q²)≥21` force any H3 constant `C≥21/U2²=1.304518790972>θ(Q)/4` and
> `Cρ₂(Q)≥21/U2=5.234013241329>θ(Q)`; thus H3⇒F₂(Q)<θ(Q) is dead for all
> constants. This does **not** prove `Θ(Q)<θ(Q)`.

## 2. Established / negative results

| id | statement | evidence |
|---|---|---|
| P7-1 | canonical union of all accessible phase5/6 orbit sources = **90 distinct size-22 orbits** (294×73,147×16,98×1; 23,912 raw images) | lead `known_union_all.json`; w1/w3/w4 |
| P7-2 | all 90 known lifts UNSAT independently confirmed (w3 max153 nodes); w5 171 patterns exhaustive CSP all UNSAT (335,601 nodes,max45,497,23.7s) — not orbit coverage | w3/w5 outputs |
| P7-3 | w1 LP relaxation with all90 cuts = **24.1538461538**; not decisive | w1 `lp_with_cuts.*` |
| P7-4 | all phase7 MILPs (w1,w3,w4,lead; random/zero objective) ended in `kTimeLimit`/stop, **never status2 Infeasible**; no new orbit; no22-set | logs w1/w3/w4/lead |
| P7-5 | lead symmetry-broken `Stab_Aut(Q)(0)` lex-leader model (588 vars,10,691 cuts; all90 orbits have lex-valid m0≥1 image) timed out at100s test cap; no certificate | lead `p7_sym_run.txt` |
| P7-6 | lead random-objective 49-integer-var sampling:87 trials,30 feasible,0 new orbits (suggestive only); raw greedy/MCMC no new orbits (MCMC 0 accepted single-unit moves) | lead outputs |
| P7-7 | **rigorous 21≤α(Q²)≤22; exact open {21,22}; no proof α≤21; no22-set** | this report |
| P7-8 | H3 route dead for every constant via U1,U2 and α≥21; universal finite H3 open; no new multiplicative upper<θ(Q); θ(Q)=θ′=Delsarte LP; θ(G′)∈[20,27.21453015] unsolved; fractional Haemers √21≤Θ(Q)≤H_f≤6.125, no d/s<5.21675 | w2 `phase7_summary.json`; Phase6 synthesis |
| P7-9 | finite rates α21/α22 (√21=4.582575695 / √22=4.690415760; lifts1029/1078 words; α(Q³)≥84/88; α(Q⁴)≥441/484; δ₂=0.2283533875/0.1916083108); one-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established | w1/w2 |

## 3. Blockers / next steps

1. **Exact α(Q²)∈{21,22}:** need to decide the 90-orbit cut model. Current
   certified state is partial (all90 known orbits UNSAT; no status2
   infeasibility; no new orbit). Routes: stronger symmetry-breaking/cutting
   planes, different exact solver/custom search, or find new feasible orbit
   (would need lift test; SAT ⇒22-set).
2. **Theta-tightness:** H3 route closed; fractional Haemers / θ(G′) SDP /
   new multiplicative functional open; theta-rate family absent.
3. **Uniform Fourier-defect gap** analytic obligation.
4. **Caveat:** finite `α(Q²)≤22<27.2145=θ(Q²)` not asymptotic.

**Bottom line.** Phase 7 reached canonical90 orbits (all UNSAT) and stalled
on MILP timeouts; exact value open in{21,22}; no proof21; theta-tightness
open; H3 route dead; no finite-only Θ claim.
