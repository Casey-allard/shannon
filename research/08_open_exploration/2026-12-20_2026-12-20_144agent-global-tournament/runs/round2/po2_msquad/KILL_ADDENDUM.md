# PO-2 KILL ADDENDUM — `P2-W22-MS-QUAD-47` refuted by gate v7

**Verdict: `refuted` / `killed` as a Vrana spectral point.** Root checkpoint
19:20 EST (gate v7); search stopped. Round-1 artifacts untouched.

Object: `phi(G)=1/q(G)`, `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`.

## Failing check

Shared verifier `GATE_VERSION 2026-12-20-v7` on a copy of the frozen candidate:
`gate0.monotonicity.P6_le_Kbar_3` fails, observed `P6=3.295081967213115`,
`Kbar_3=3.0`. This is the only failed check; `P3_le_Kbar_2`,
`C4_le_Kbar_2`, and `P6_le_C7` pass.

## Exact rational certificate

- Exhaustive KKT/support enumeration over all supports (`fractions.Fraction`):
  `q(P6)=61/201`, `q(Kbar_3)=1/3`, so
  `phi(P6)=201/61=3.2950819672131146...` and `phi(Kbar_3)=3`.
- Witness `x=(61,0,49,21,21,49)/201`, `sum x=1`, gives
  `x^T(I+(4/7)A_{P6})x=61/201` exactly.
- Co-hom order: `G<=H` iff there is a hom `bar(G)->bar(H)`; monotonicity
  requires `phi(G)<=phi(H)`.
  - `P6<=Kbar_3`: `bar(P6)->K3`, vertex map
    `0->0,1->0,2->1,3->1,4->2,5->2`; all 10 edges of `bar(P6)` join
    different colours.
  - `Kbar_3<=P6`: independent 3-set `{0,2,4}` in P6.
  - Hence P6 and Kbar_3 are co-homomorphism equivalent; monotonicity forces
    `phi(P6)=phi(Kbar_3)=3`, contradicted by gap `18/61`.
- Validity is intact: `alpha(P6)=3 <= 201/61=phi(P6)`. The failed axiom is
  co-homomorphism monotonicity (Vrana P4), not validity.

## Reproduction files

- `runs/round2/refutation_audit/contrib/p2-w22/reproduce.py` (sha256
  `551603ad...89e9a4bf`), `output.json` (`31fbbf65...a8f9f`),
  `gate_result_v7.json` (`9b20cfdb...d26f8da`), `candidate_copy/`.
- `runs/round2/po2_msquad/contrib/p2-w22/{script.py,output.json,README.md,submission.json}`.
- Independent confirmations: `p1f-w1` (exact support enumeration),
  `p1f-w3` (exact witness + hom check + Cbar7 value).
