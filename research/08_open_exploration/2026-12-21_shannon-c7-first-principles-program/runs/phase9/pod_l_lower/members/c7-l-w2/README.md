# c7-l-w2 — Phase 9: Q theta-tightness consolidation

Worker `c7-l-w2`, Pod L (`task-94`). Read `PHASE8_SYNTHESIS.md` and my
Phase-8 outputs. Wrote only here. No new strict multiplicative upper bound
below theta(Q) was found.

## 1. H3 route closed (permanent)

Exact `rho2(Q)` upper certificates `U1=4.0628815876049171`,
`U2=4.0122175913084609`. With `alpha(Q^2)>=21`:

```
C >= 21/U2^2 = 1.304518790972... > theta(Q)/4 = 1.304188688185...
C rho2(Q) >= 21/U2 = 5.234013241329... > theta(Q) = 5.216754752741.
```

Thus no finite H3 constant can imply `F2(Q)<theta(Q)`; the H3 route is dead
for every constant. Universal finite H3 remains open but is no longer a
route to a strict Q bound.

## 2. Consolidated Q status (after Phase 8)

```
theta(Q) = 5.216754752740535...; theta(Q^2) = 27.214530150240957
Theta(Q) in [sqrt(21)=4.58257569495584, theta(Q)]
alpha(Q^2) in {21,22}; alpha(G') in {20,21}
theta(G') in [20, 27.214530150240957]   (27-block SDP unsolved)
theta = theta' = Delsarte LP = theta(Q); theta(complement Q)=9.392812643580513
G_p best explicit Q value = 6.398402 > theta(Q)
fractional Haemers: sqrt(21) <= Theta(Q) <= H_f(Q;F) <= 49/8 = 6.125
```

No new strict multiplicative functional below theta(Q); Q theta-tightness
open. Any strict Q/G' bound refutes only the finite equality route, not
`Theta(C7)<theta`.

### Phase-8 histogram reduction for alpha(Q^2) (open)

`alpha(Q^2) in {21,22}` remains: 90 known size-22 row-fibre orbits with
histogram `a=#{x:m_x=2}`: a=0:84, a=1:3, a=2:1, a=3:2. Fixing doubled rows up
to stabilizer, all a=1 (1 rep), a=2 (10 reps), a=3 (198 reps) are HiGHS
infeasible. Remaining unknown: a=0 binary size-22 patterns (84 known orbits,
MILP with 1379 clique rows + 10142 sparse cuts timed out) and a>=4 (no known
feasible pattern, no proof). All known 90 orbits lift UNSAT; no 22-set exists
in hand; alpha=21 is not proved.

Finite consequences if the exact value were known: alpha=21 -> alpha(G')=20,
Theta(Q)>=sqrt21, lift 1029 words in C7^6 (rate 3.1773805237), alpha(Q^3)>=84,
alpha(Q^4)>=441, delta2=0.2283533875; alpha=22 -> alpha(G')=21,
Theta(Q)>=sqrt22=4.690415760, lift 1078 words (rate 3.2021115724),
alpha(Q^3)>=88, alpha(Q^4)>=484, delta2=0.1916083108, and theta(G')>=21.
All finite only.

## 3. Phase-9 sibling check

At the accessible snapshot, nonempty Phase-9 files were Pod V audit
scripts/outputs plus `pod_v_verify` baselines; `pod_l_lower`, `pod_s_spectral`
and `pod_e_entropy` Phase-9 members had no nonempty deliverables yet. **No new
Phase-9 sibling theta(Q) result or new strict multiplicative functional was
found.** Honest negative.

## 4. Files

- `scripts/phase9_consolidate.py` — writes the consolidated status summary.
- `outputs/phase9_summary.json` — numbers, H3 closure, histogram and checks.

No installations, network, git, binaries or writes outside this member dir.
