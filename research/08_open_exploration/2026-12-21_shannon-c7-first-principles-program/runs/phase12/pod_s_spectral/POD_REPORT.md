# Pod S — POD_REPORT (Phase 12)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-105` |
| Phase | 12 — m=4 theta-tight quotient graphs Q_H=C7^{⊠4}/H |
| Write scope | `runs/phase12/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-12 complete |

## Verdict
360 admissible lines (H∩D4={0}, D4={0,±1}^4) / 8 signed-permutation orbits;
simple quotient Cayley graphs Q_H on 343 vertices with degrees 62,68,74,80,72,
78,76,80 (π not injective generally). **SIX θ-tight reps** — (0,1,1,2),
(0,1,2,3), (1,1,1,2), (1,1,1,3), (1,1,2,2), (1,1,2,3) — all θ=
17.3074561721845=θ(C7)^4/7; **FIVE θ′-tight** (same excluding (0,1,1,2));
non-tight θ: (0,0,1,2)=11.006915699, (0,1,1,3)=16.576864043. **Memo "five
theta-tight" is corrected to six θ-tight; five is the θ′ count**; lead early
values 17.180196128/15.367024989 are θ′ values (theta/theta′ mix plus missing
sin constraints in asymmetric LP). Equality implication verified via exact
coset lift even without injectivity: if any one of six θ-tight Q_H has
Θ(Q_H)=θ(Q_H), then Θ(C7)=θ(C7). Theta-tightness OPEN. α(Q_H) only
[14,17]/[15,17] from explicit witnesses/MILP incumbents and θ upper; exact α
open. α(Q_H²)≤299; no construction beyond products (196/225). w5 computation
pass True, overall audit pass False pending memo correction.

## Key results
- w1: 360 lines/8 orbits; degrees/edges/spectra/inertia all distinct (no
  isomorphic reps); six θ-tight; explicit primal X certs; equality proof; m3.
- w2: θ and θ′ LP all 8 reps (HiGHS optimal, gaps≤3.2e-13); six θ-tight/five
  θ′-tight; θ(Q_H²)=θ(Q_H)²; coset-cover verification; numerical not exact.
- w3: explicit independent sets F0112 14,A0123 14,B1112 15,C1113 15,D1122 14,
  E1123 15; α≤17 by θ; MILP A/B time-limit incumbents14/15 dual19; open exact.
- w4: coset lift/equality implication, α(Q²)≤299=θ², thresholds ≥260/290/300,
  product baseline, no new Q² construction; theta-tightness open.
- w5: independent LP primal/dual, six vs five correction, lead error/degree
  corrections, pass False for memo, computation pass True.

## Blockers
Theta-tightness Θ(Q_H)=θ(Q_H) for one of six (⇒Θ(C7)=θ); exact α(Q_H);
α(Q_H²) lower; structure/clique/chromatic; exact algebraic θ; memo/lead
corrections. Corridor unchanged; no finite-only C7 claim.

Files: PHASE12_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_lines_graphs/, w2_theta_quotients/,
w3_alpha_quotients/, w4_tightness/, w5_phase12_audit/.
