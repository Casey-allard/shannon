# `p1f-w1` — Round 2 / PO-2 **stand-down**: exact refutation of `P2-W22-MS-QUAD-47`

**Status: `refuted` / `killed` — PO-2 stood down on lead notice (gate v7 cold rerun).**

## Kill (exact, reproducible)

Object: `phi(G) = 1/q(G)`, `q(G) = min_{x∈Δ(V)} x^T (I + (4/7) A_G) x`.

- Exact exhaustive KKT/support enumeration (`Fraction` arithmetic, all `2^n−1` supports, all systems non-singular):
  - `q(P6) = 61/201`, so `phi(P6) = 201/61 = 3.295081967…`
  - `q(Kbar_3) = 1/3`, so `phi(Kbar_3) = 3`
  - `q(C7) = 61/201` (`phi=201/61`), `q(Cbar7)=61/140` (`phi=140/61`), `q(C5)=3/7` (`phi=7/3`), `q(P3)=q(C4)=1/2` (`phi=2`), `q(Kbar_m)=1/m` (`phi=m`).
- **Vrana co-homomorphism monotonicity violates:** `P6 ≤ Kbar_3` in the co-hom order, because the complement of `P6` maps homomorphically to the complement of `Kbar_3` (`= K3`) by the proper 3-colouring of `bar(P6)` given by the vertex partition into the three edges of a perfect matching of P6:

  `f = {0→0, 1→0, 2→1, 3→1, 4→2, 5→2}` (colour classes `{0,1}`, `{2,3}`, `{4,5}`).

  All 10 edges of `bar(P6)` map to distinct K3-colours. Equivalently `P6` is 3-colourable? — the verified hom is on the complement, as required for the co-hom order.
- Monotonicity would require `phi(P6) ≤ phi(Kbar_3)`, but `201/61 > 3` (gap `18/61`). Hence `phi` is **not** a Vrana spectral point/monotone functional.
- Note: `alpha(P6)=3 ≤ 201/61 = phi(P6)`, so the **validity** inequality `phi ≥ alpha` is not what fails; the failing check is **co-homomorphism monotonicity (Vrana P4)**. This is exactly the gate-v7 kill.

## Exact values reproduced

| G | q(G) | phi(G) | minimizer support |
|---|---|---|---|
| P3 | 1/2 | 2 | [0,2] |
| C4 | 1/2 | 2 | [0,2] |
| C5 | 3/7 | 7/3 | [0,1,2,3,4] |
| P6 | 61/201 | 201/61 = 3.2950819672 | [0,1,2,3,5], weights `49/201, 21/201, 21/201, 49/201, 61/201` |
| C7 | 61/201 | 201/61 | [0,1,2,3,5] |
| Cbar7 | 61/140 | 140/61 = 2.2950819672 | [0,1,2,3] |
| Kbar_2 / Kbar_3 / Kbar_4 | 1/2, 1/3, 1/4 | 2, 3, 4 | uniform |

## What this is / is not

- This is a short **stand-down verification** of the already-known gate-v7 kill, not a counterexample to global submultiplicativity `q(G⊠H) ≥ q(G)q(H)`. No submultiplicativity search result is claimed; the exploratory search was stopped on the lead's order and removed.
- All writes are inside `runs/round2/po2_msquad/contrib/p1f-w1/`; no commits; environment `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`.

## Files

- `script.py` — exact support-enumeration q values + co-hom map verification; exits 0.
- `output.json` — full machine-readable output (SHA-256 printed by script: `90cdee76d990a9561ec93ca3ea227a4080b060dd67da27365f87ff04f8c3d74e`).
- `logs/standdown.log` — captured run log.
- `submission.json` — campaign-vocabulary submission (`status: refuted`, `stand_down: true`).
