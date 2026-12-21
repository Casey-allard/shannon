# p1f-w3 — Round 2 / PO-2 stand-down: `P2-W22-MS-QUAD-47` refuted by monotonicity

**Status:** `refuted` / killed. **Stand-down** per lead notice (gate v7; PO-2 moot).
**Assigned task:** ORD-5 → PO-2 analytic/structured-family attack + Vrana axiom checks.

## Verdict (exact, rational)

Object: `phi(G) = 1/q(G)`, `q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x`.

`P6 <= Kbar_3` in the co-homomorphism order: the map `bar(P6) -> K3 = bar(Kbar_3)`
with colour classes `{0,1}, {2,3}, {4,5}` (colours `0,0,1,1,2,2` on P6 vertices
`0..5`) is a graph homomorphism — every edge of `bar(P6)` joins different
colours. Conversely `Kbar_3 <= P6` because `{0,2,4}` is an independent 3-set of
P6, i.e. a triangle in `bar(P6)`. Thus P6 and `Kbar_3` are co-homomorphism
equivalent, so Vrana monotonicity requires

`phi(P6) = phi(Kbar_3) = 3`.

But the exact rational vector `x = (61,0,49,21,21,49)/201` (sum 1) satisfies
`x^T (I + (4/7) A_P6) x = 61/201`, so

`phi(P6) = 1/q(P6) >= 201/61 = 3.2950819672... > 3 = phi(Kbar_3)`,

contradicting monotonicity. The candidate is killed.

## Reported PO-2 values confirmed (exact rational feasible vectors)

| graph | rational witness `x` | `x^T M x` | `phi >=` |
|---|---|---|---|
| P6 | `(61,0,49,21,21,49)/201` | `61/201` | `201/61 = 3.295081967...` |
| C7 | `(61,0,49,21,21,49,0)/201` | `61/201` | `201/61` |
| Cbar7 | `(0,0,0,21,49,49,21)/140` | `61/140` | `140/61 = 2.295081967...` |
| Kbar_3 | `(1/3,1/3,1/3)` | `1/3` (exact minimum of `sum x_i^2`) | `3` |

The three values match the PO-2 reported numbers `P6=201/61`, `C7=201/61`,
`Cbar7=140/61`. Deterministic projected-gradient minima in `output.json`
(`numeric_cross_check`) agree (`q(P6)=q(C7)=61/201`, `q(Cbar7)=61/140`).
The rational witnesses are exact `fractions.Fraction` computations and alone
suffice for the refutation (`phi(P6) >= 201/61 > 3`).

## Files

- `script.py` — short exact verification + deterministic numeric cross-check.
- `output.json` — exact fractions, witness vectors, homomorphism checks, verdict.
- `submission.json` — campaign status record (`status: refuted`, `variant: killed`, `stand_down: true`).

No further PO-2 submultiplicativity or structured-family search was run after
the lead stand-down notice. Earlier transcript-side exploration (not shipped as
artifacts) found the same P6/C7 value `201/61` and confirmed P6 and C7 share the
minimizer support `P4 sqcup K1`; no counterexample to submultiplicativity was
observed on the few checked pairs before stand-down.
