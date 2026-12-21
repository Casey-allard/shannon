# c7-l-w2 — Phase 8: Q theta-tightness consolidation

Worker `c7-l-w2`, Pod L (`task-90`). Read `PHASE7_SYNTHESIS.md` and my
Phase-7 outputs. Wrote only here. Consolidation only; no new strict
multiplicative upper bound below theta(Q) was found.

## 1. H3 route closed (permanent status)

Exact Phase-6 `rho2(Q)` upper certificates: `U1=4.0628815876049171`,
`U2=4.0122175913084609`. With `alpha(Q^2)>=21`:

```
C >= 21/U1^2 = 1.272187033114... > 5/4,
C >= 21/U2^2 = 1.304518790972... > theta(Q)/4 = 1.304188688185...
C rho2(Q) >= 21/U2 = 5.234013241329... > theta(Q)=5.216754752741.
```

So no H3 constant can imply `F2(Q)<theta(Q)`; the H3 route is dead for every
finite `C`. Universal finite H3 remains open but is no longer a route to a
strict Q bound. (Phase-7 also proved weak TRMI survives and linear-code `u1`
family has `R>=0.081726557...`; not a Q theta-tightness result.)

## 2. Consolidated status

```
theta(Q) = 5.216754752740535...; theta(Q^2)=27.214530150240957
Theta(Q) in [sqrt(21)=4.58257569495584, theta(Q)]
alpha(Q^2) in {21,22}; alpha(G') in {20,21}
theta(G') in [20, 27.214530150240957]   (27-block SDP unsolved)
theta = theta' = Delsarte LP = theta(Q)
theta(complement Q)=9.392812643580513, product 49
G_p best explicit Q value = 6.398402 > theta(Q)
fractional Haemers: sqrt(21) <= Theta(Q) <= H_f(Q;F) <= 49/8 = 6.125
```

No new strict multiplicative functional below theta(Q); Q theta-tightness
remains open. Any strict Q/G' bound refutes only the finite equality route,
not `Theta(C7)<theta`.

## 3. alpha(Q^2)=21 vs22 finite consequences (unchanged)

| quantity | alpha=21 | alpha=22 |
|:--|:--:|:--:|
| alpha(G') | 20 | 21 |
| Theta(Q) >= | sqrt21=4.582575695 | sqrt22=4.690415760 |
| lift C7^6 size / rate | 1029 / 3.1773805237 | 1078 / 3.2021115724 |
| alpha(Q^3) >= | 84 | 88 |
| alpha(Q^4) >= | 441 | 484 |
| delta_2 | 0.2283533875 | 0.1916083108 |

All finite only. If alpha=22 then theta(G')>=21, so theta(G')<21 would settle
alpha=21; no 22-set found; Phase 7 reports 90 canonical size-22 row-fibre
orbits with all tested lifts UNSAT but no infeasibility proof.

## 4. Phase-8 sibling check

As of the accessible Phase-8 snapshot, `pod_l_lower` members have no
nonempty deliverables yet and `pod_s_spectral` has only
`lead/outputs/n2_extreme_best.npy`; the rest are Pod V audit scripts and an
entropy brief. **No new Phase-8 sibling theta(Q) result or new strict
multiplicative functional was found.** Honest negative.

## 5. Files

- `scripts/phase8_consolidate.py` — writes the status/arithmetic summary.
- `outputs/phase8_summary.json` — consolidated numbers and checks.

No installations, network, git, binaries or writes outside this member dir.
