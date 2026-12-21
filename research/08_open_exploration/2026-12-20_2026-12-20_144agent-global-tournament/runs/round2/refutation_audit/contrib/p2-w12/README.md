# p2-w12 — independent refutation audit of `P2-W22-MS-QUAD-47`

**Task (ROUND 2 redirect):** independently verify the co-homomorphism certificate
`P6 <= Kbar_3`, and compute `phi(P6)` and `phi(Kbar_3)` for `P2-W22-MS-QUAD-47` from its exact
rational definition; confirm `phi(P6)=201/61 > 3=phi(Kbar_3)`.

**Verdict: REFUTED / KILLED as a Vrana spectral point.** The co-homomorphism monotonicity
requirement fails strictly; exact gap `18/61 = 0.2950819672...`.

## 1. Co-homomorphism certificate `P6 <= Kbar_3`

`bar(P6)` has vertex set `{0,1,2,3,4,5}` and edge set (non-edges of the path `P6`):
`(0,2),(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,4),(2,5),(3,5)`.

Colour map `bar(P6) -> K3`:
`{0,1} -> 0`, `{2,3} -> 1`, `{4,5} -> 2`.

Every one of the 10 edges has distinct endpoint colours:

| edge | colours | edge | colours |
|---|---|---|---|
| (0,2) | 0,1 | (0,3) | 0,1 |
| (0,4) | 0,2 | (0,5) | 0,2 |
| (1,3) | 0,1 | (1,4) | 0,2 |
| (1,5) | 0,2 | (2,4) | 1,2 |
| (2,5) | 1,2 | (3,5) | 1,2 |

The colour classes are `{0,1}`, `{2,3}`, `{4,5}`; each is an edge (clique) of `P6`, hence an
independent set of `bar(P6)`. Therefore this is a proper 3-colouring of `bar(P6)`, i.e. a graph
homomorphism `bar(P6) -> K3`, which is the gate-v7 certificate for the co-homomorphism relation
`P6 <= Kbar_3` (equivalently the trivial homomorphism `Kbar_3 -> P6`). Co-homomorphism
monotonicity for an upper-bound functional requires `phi(P6) <= phi(Kbar_3)`.

## 2. Exact rational values of MS-QUAD

Definition:
`M_t(G) = I + (4/7) A_G`, `q(G) = min_{x in Delta(V)} x^T M_t(G) x`, `phi(G) = 1/q(G)`.

### `q(Kbar_3) = 1/3`, `phi(Kbar_3) = 3`

`A_{Kbar_3}=0`, so `M_t(Kbar_3)=I_3` and
`q = min_{x in Delta_3} sum_i x_i^2 = 1/3` by Cauchy–Schwarz, attained at `(1/3,1/3,1/3)`.
Hence `phi(Kbar_3)=3`.

### `q(P6) = 61/201`, `phi(P6) = 201/61 = 3.2950819672131146...`

All arithmetic was performed over `fractions.Fraction`. The script enumerates all 63 nonempty
vertex supports of the simplex; no principal submatrix of `M_t(P6)` is singular. On each support
`S` it solves the exact KKT system `M_SS x = lambda 1`, `1^T x = 1`, keeps nonnegative `x` and
off-support multipliers `(Mx)_i >= lambda`, and evaluates `x^T M_t(P6) x` exactly. There are only
three feasible stationary candidates:

| support | value | minimizer `x` |
|---|---|---|
| (0,1,2,3,5) | **61/201** | `(49/201, 21/201, 21/201, 49/201, 0, 61/201)` |
| (0,2,3,4,5) | **61/201** | `(61/201, 0, 49/201, 21/201, 21/201, 49/201)` (reverse) |
| (0,1,2,3,4,5) | 251/826 | `(33/118, 5/118, 21/118, 21/118, 5/118, 33/118)` |

Every global simplex minimum lies in the relative interior of some face `S` and satisfies these
exact KKT stationarity conditions on the smallest containing face (boundaries have smaller
supports and are enumerated separately). Every feasible KKT candidate value is at least the
global minimum and the global minimum is among them, so the global minimum equals the minimum
over the three feasible candidates: `q(P6)=61/201`, attained by the first row (verified directly:
`x^T M_t(P6) x = 61/201`). Therefore `phi(P6)=201/61`.

## 3. Strict monotonicity violation

`(201/61) - 3 = (201 - 183)/61 = 18/61 = 0.2950819672... > 0`, i.e. integer check
`201 > 183`. Thus

```
phi(P6) = 201/61 > 3 = phi(Kbar_3)   while   P6 <= Kbar_3
```

This is a proof-level refutation of co-homomorphism monotonicity for `P2-W22-MS-QUAD-47`
(independent of the separate submultiplicativity question). Gate v7 records it as
`gate0.monotonicity.P6_le_Kbar3` failure.

## 4. Reproduction and files

```bash
cd runs/round2/refutation_audit/contrib/p2-w12
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

- `script.py` — self-contained exact-rational audit (no imports from other evaluators).
- `output.json` — exact captured output with all edge/colour pairs, KKT candidates, exact
  fractions and verdict.
- `submission.json` — machine-readable submission.
- `README.md` — this note.

No Round-1 artifacts or other contrib directories were modified; no `__pycache__` or binaries
were created.
