# p2-w13 — refutation audit: exact support enumeration for `P2-W22-MS-QUAD-47` (`P6` vs `Kbar_3`)

**Verdict (proof-level, exact rational arithmetic): `REFUTED`.** The Round-1 candidate `P2-W22-MS-QUAD-47`, with
`q(G)=min_{x∈Δ}x^T(I+(4/7)A_G)x` and `φ(G)=1/q(G)`, violates co-homomorphism monotonicity on the verified relation `P6 <= Kbar_3`:

- `q(P6) = 61/201`, hence `φ(P6) = 201/61 = 3.2950819672131146…`;
- `q(Kbar_3) = 1/3`, hence `φ(Kbar_3) = 3`;
- strict violation: `201/61 > 3`, margin `18/61 = 0.29508196721311475…`;
- explicit homomorphism `bar(P6) → K3 = bar(Kbar_3)`: `0,1 ↦ 0`, `2,3 ↦ 1`, `4,5 ↦ 2` (colour classes `{0,1}`, `{2,3}`, `{4,5}`).

This reproduces and independently confirms the gate **v7** failure `gate0.monotonicity.P6_le_Kbar3` reported in `ROUND2_REDIRECT.md`; `P2-W22-MS-QUAD-47` is not a Vrana spectral point. (It also passes the `P6 <= C7` relation only by equality: `φ(P6)=φ(C7)=201/61`.)

All work after the redirect is only in this directory: `runs/round2/refutation_audit/contrib/p2-w13/`. No Round-1 file was modified, no other agent's evaluator was imported, and no search was continued.

## Exact support-enumeration proof of the two values

With `t=4/7`, `M_t(G)=I+tA_G` has diagonal entries `1` and edge entries `4/7`. For a nonempty support `S⊆V(G)`, an interior stationary point on the face `Δ_S` satisfies

`M_{SS} x_S = λ 1_S`, `∑_{i∈S} x_i = 1`.

For every nonempty `S` of `P6` (63 subsets) and `Kbar_3` (7 subsets), the principal submatrix `M_{SS}` is nonsingular (0 singular cases, checked over `Fraction`). Hence:

1. Every global minimizer `x*` (which has positive coordinates on its own support `S*`) is one of the enumerated stationary candidates.
2. Conversely every enumerated candidate with `x_S>0` is a feasible point of the simplex.

Therefore `q(G) = min{λ : M_{SS}x=λ1, ∑x=1, x>0}` exactly.

### `P6` (path vertices `0-1-2-3-4-5`)

- 63 nonempty supports enumerated; 0 singular principal submatrices; 49 positive stationary candidates.
- Minimum at support `S* = {0,1,2,3,5}`, with
  `x* = (49/201, 7/67, 7/67, 49/201, 0, 61/201)`.
- Exact objective: `x*^T M x* = 61/201`; stationarity gradient `M x*` equals `(61/201)1` on `S*`.
- KKT outside: at vertex `4`, `(M x*)_4 = 440/1407 > 61/201 = 427/1407`; all other coordinates are in the support. Thus `x*` is a local (and by exhaustion global) minimizer.
- `q(P6) = 61/201 = 0.3034825870646766…`, `φ(P6) = 201/61 = 3.2950819672131146…`.

### `Kbar_3` (three isolated vertices)

- 7 nonempty supports enumerated; 0 singular principal submatrices; 7 positive stationary candidates.
- Minimum at full support `{0,1,2}` with `x* = (1/3,1/3,1/3)`.
- Exact objective `= 3·(1/9) = 1/3`; no outside coordinates.
- `q(Kbar_3) = 1/3`, `φ(Kbar_3) = 3`.

### `C7` context (equality check)

The same exact enumeration on `C7` (127 nonempty supports, 0 singular, 92 positive stationary candidates) gives `q(C7)=61/201` and `φ(C7)=201/61`, with the same minimizer support `{0,1,2,3,5}` and weights `(49/201,7/67,7/67,49/201,0,61/201)`. Thus `P6 <= C7` holds with equality (`201/61 <= 201/61`); the strict refutation is specifically `P6 <= Kbar_3`.

## Explicit homomorphism verification `bar(P6) → K3`

- `bar(P6)` has 10 edges; `P6` has 5 edges.
- Map: `f(0)=f(1)=0`, `f(2)=f(3)=1`, `f(4)=f(5)=2`.
- Colour classes: `{0,1}`, `{2,3}`, `{4,5}`; every same-colour pair is an edge of `P6` (a clique of `P6`), hence an independent pair in `bar(P6)`. Therefore all 20 ordered edges of `bar(P6)` map to edges of `K3` (the script explicitly checks every ordered pair; `hom_edges_preserved=true`, `all_verified=true`).
- Since `K3 = complement(Kbar_3)`, this is a graph homomorphism `bar(P6) → bar(Kbar_3)`, i.e. the Vrana co-homomorphism relation `P6 <= Kbar_3`. Monotonicity would require `φ(P6) <= φ(Kbar_3)`, which fails: `201/61 > 3` (exact margin `18/61`).

## Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p2-w13
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` is self-contained, uses only Python standard-library `Fraction`, runs in ~0.1 s, and prints the full exact certificate/checks captured in `output.json`. No `__pycache__` is produced.

## Files

- `script.py` — exact support enumeration (`P6`, `Kbar_3`, `C7` context), quadratic evaluation, KKT check, explicit hom verification, strict inequality.
- `output.json` — exact captured stdout.
- `submission.json` — machine-readable verdict.
- `README.md` — this note.
