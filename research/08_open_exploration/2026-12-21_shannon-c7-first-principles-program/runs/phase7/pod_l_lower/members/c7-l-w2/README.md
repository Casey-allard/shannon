# c7-l-w2 — Phase 7: H3 closure and Q status consolidation

Worker `c7-l-w2`, Pod L (`task-86`). Read `PHASE6_SYNTHESIS.md` and my
Phase-6 outputs. Wrote only here. Consolidation only; no new strict
multiplicative upper bound below theta(Q) was found.

## 1. H3 route is rigorously dead (Phase-6 exact certificates)

Exact interval/rational PSD upper certificates for `rho2(Q)`:
`U1=4.0628815876049171...` (25 Fourier blocks, exact rational LDL) and
`U2=4.0122175913084609...` (independent rebuild).

With the verified 21-set, `alpha(Q^2)>=21` gives `rho2(Q^2)>=21`. If H3 is
`rho2(G⊠H)<=C rho2(G)rho2(H)`, then `21 <= rho2(Q^2) <= C rho2(Q)^2`, so

```
C >= 21/U1^2 = 1.272187033114... > 5/4,
C >= 21/U2^2 = 1.304518790972... > theta(Q)/4 = 1.304188688185....
```

Stronger: `C rho2(Q) >= 21/U2 = 5.234013241329... > theta(Q)=5.21675475274...`.
Therefore any H3 constant already forces the H3 bound `C rho2(Q)` (hence the
H3-derived bound on `F2(Q)`) to be **above theta(Q)**:

```
H3 with any finite C  =>  F2(Q) <= C rho2(Q)  but  C rho2(Q) >= 21/U2 > theta(Q),
```

so the route `H3 => F2(Q)<theta(Q)` is dead, not merely the `C<=5/4` case.
(With U1 alone: `C rho2(Q)>=21/U1=5.168745273 < theta`, so U2 is the
certificate that kills the general-H3 route.)
Universal finite H3 remains open; larger certificates (e.g. Paley13 gives
`C>=1.44439340876`, numerical others) do not change this conclusion.

## 2. Consolidated Q status (after Phase 6)

```
theta(Q) = 5.216754752740535... = theta(C7)^3/7
Theta(Q) in [sqrt(21), theta(Q)] = [4.58257569495584, 5.216754752740535]
alpha(Q^2) in {21,22}          (rigorous; exact value open)
alpha(G')  in {20,21}; theta(Q^2)=27.214530150240957
theta(G')  in [20, 27.214530150240957]   (27-block SDP still unsolved)
theta = Schrijver theta' = Delsarte LP = theta(Q)
theta(complement Q)=9.392812643580513, product 49
G_p best explicit Q value = 6.398402 > theta(Q)
fractional Haemers: sqrt(21) <= Theta(Q) <= H_f(Q;F) <= min(H(Q;F),49/8=6.125)
```

No new strict multiplicative functional below theta(Q) was found; Q
theta-tightness remains open. The H3 disjunction of Phase 5 is superseded by
the stronger exact statements above (the H3 route is closed completely).

## 3. Finite consequences of alpha(Q^2)=21 vs 22 (from Phase 6 audit)

| quantity | alpha(Q^2)=21 | alpha(Q^2)=22 |
|:--|:--:|:--:|
| alpha(G') | 20 | 21 |
| Theta(Q) >= sqrt(alpha) | sqrt21=4.582575695 | sqrt22=4.690415760 |
| lift C7^6 size (49*alpha) | 1029 | 1078 |
| lift rate | 3.1773805237 | 3.2021115724 |
| alpha(Q^3) >= 4*alpha | 84 | 88 |
| alpha(Q^4) >= alpha^2 | 441 | 484 |
| finite defect delta_2 | 0.2283533875 | 0.1916083108 |

All finite only. If alpha(Q^2)=22 then theta(G')>=21, so theta(G')<21 would
settle alpha(Q^2)=21; a 22-point code settles the other side. Neither is
known; no 22-set has been found and the 22-row-fibre orbit lifts are UNSAT
on the (incomplete) orbits tested (Phase-6 synthesis).

## 4. Bottom line

- H3 cannot refute Q theta-tightness with any constant; universal H3 open.
- No strict multiplicative upper bound below theta(Q): theta/theta'/Delsarte
  equal theta; G_p explicit 6.398>theta; fractional Haemers bracket
  [sqrt21,6.125].
- Q theta-tightness remains open; no finite result is a Theta(C7) proof.
- Any strict Q/G' bound would refute only the finite equality candidate,
  not prove Theta(C7)<theta.

## 5. Files

- `scripts/phase7_consolidate.py` — writes the arithmetic/status summary.
- `outputs/phase7_summary.json` — consolidated numbers and H3 closure.
- Referenced Phase 2-6 artifacts live under the corresponding member dirs.

No installs, network, git, binaries or writes outside this member dir.
