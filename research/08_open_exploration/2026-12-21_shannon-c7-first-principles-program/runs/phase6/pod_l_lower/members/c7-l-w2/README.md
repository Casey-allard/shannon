# c7-l-w2 — Phase 6: H3 correction, Q theta-tightness consolidation, alpha=21/22 audit

Worker `c7-l-w2`, Pod L (`task-79`). Read `PHASE5_SYNTHESIS.md` and my
Phase-5 README/outputs. Wrote only here. No heavy Pod A/S searches duplicated.

## 1. Q_H status consolidation (after Phase 5)

```
theta(Q) = 5.216754752740535... = theta(C7)^3/7
Theta(Q) in [sqrt(21), theta(Q)] = [4.58257569495584, 5.216754752740535]
alpha(Q^2) in {21,22}  (rigorous interval; exact value open)
alpha(G')  in {20,21},  G'=Q^2[Nbar(0)] (1672 vertices)
theta(Q^2) = 27.214530150240957
theta(G')  in [20, 27.214530150240957]  (value open; 27-block SDP unsolved)
theta = Schrijver theta' = Delsarte LP = theta(Q)  (Phase 2-3)
theta(complement Q) = 9.392812643580513, product = 49
G_p best explicit value on Q = 6.398402 > theta(Q) (Phase-4 synthesis)
fractional Haemers bracket: sqrt(21) <= Theta(Q) <= H_f(Q;F) <= 49/8 = 6.125
```

No new strict multiplicative functional below `theta(Q)` was found in this
round; `theta/theta'/Delsarte` are equal, `G_p` above, fractional Haemers
only bracketed. Q theta-tightness remains **open**.

## 2. H3 for rho_2 — corrected Phase-5 statement (cite Pod S / synthesis)

The Phase-4 claim that `C<=5/4` settles Q rigorously is **withdrawn**: the
upper bound `rho2(Q)<=4.0065661` is a **numerical SDP residual**, not an
exact PSD certificate. The exact Phase-5 statement is the disjunction

```
rho2(Q) >= 4.0987803   OR   H3 with C<=5/4 fails.
```

Facts:
- universal lower bound from C5^2: `C >= 5/4`;
- if `rho2(Q)=4` exactly then `rho2(Q^2)>=alpha(Q^2)>=21` and H3 gives
  `21 <= rho2(Q^2) <= C rho2(Q)^2 = 16 C`, hence `C >= 21/16 = 1.3125`;
- numerically, the 21-point Q^2 code plus numerical `rho2(Q)` bound gives
  `C >= 1.3082015837...` (`21/(4.0065661^2)`);
- new proved **size-dependent** bound (Pod S):
  `rho2(G⊠H) <= min(|G|/rho2(G), |H|/rho2(H)) * rho2(G) rho2(H)`,
  linear in vertex counts, not a universal constant;
- universal finite H3 remains **OPEN**; no unbounded-ratio falsifier found.

Conditional consequence using the exact disjunction: if H3 holds with
`C<=5/4`, then `rho2(Q)<=4.0987803`, and therefore

```
Theta(Q) <= F2(Q) <= C rho2(Q) <= (5/4)*4.0987803 = 5.123475375 < theta(Q)=5.21675475274.
```

So H3 with `C<=5/4` alone (without exact `rho2(Q)=4`) would refute the
equality route `Theta(Q)=theta(Q)` and hence the conditional implication to
C7; **it would not prove `Theta(C7)<theta`**. H3 is unproved; this is a
conditional note only. (More generally H3 with
`C < theta(Q)/4.0987803 = 1.2727578379...` suffices.)

## 3. Audit: consequences of alpha(Q^2)=21 vs 22

| quantity | if alpha(Q^2)=21 | if alpha(Q^2)=22 |
|:--|:--:|:--:|
| alpha(G') | 20 | 21 |
| Theta(Q) lower `sqrt(alpha)` | sqrt(21)=4.582575695 | sqrt(22)=4.690415760 |
| lift to C7^6 (49*alpha words) | 1029 words | 1078 words |
| lift rate `(49 alpha)^{1/6}` | 3.1773805237 | 3.2021115724 |
| `(7 Theta(Q))^{1/3}` lower | 3.1773805237 | 3.2021115724 |
| alpha(Q^3) >= 4*alpha(Q^2) | 84 | 88 |
| alpha(Q^4) >= alpha(Q^2)^2 | 441 | 484 |
| finite defect `delta_2=1-alpha/theta(Q)^2` | 0.2283533875 | 0.1916083108 |

- `delta_2` is finite-level only; no Theta proof.
- If `alpha(Q^2)=22`, then `alpha(G')=21` and therefore `theta(G')>=21`; a
  proof `theta(G')<21` would settle `alpha(Q^2)=21`. Conversely a 22-point
  code in Q^2 would settle `alpha=22` and raise the Q/C7 lower bounds to the
  values in the table (still far below the certified C7 lower bound).
- The 22-vs-21 question has no further theta consequence beyond these
  monotone bounds; theta(G')'s upper range is unchanged.

## 4. Files

- `scripts/phase6_audit.py` — computes the lift/theta/defect/H3 numbers.
- `outputs/phase6_audit.json`, `outputs/phase6_audit_stdout.txt`.
- Referenced Phase 2-5 artifacts live under the corresponding member dirs.

No installs, network, git, binaries or writes outside this member dir.
