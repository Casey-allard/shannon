# p2-w01 — Round-2 refutation audit: exact `P6 > Kbar_3` co-homomorphism violation of `P2-W22-MS-QUAD-47`

**Agent:** `p2-w01` (pod `pod2_vrana`, subteam `twisted_tensor`; Round-2 workstream `refutation_audit`)
**Status:** `refuted` (exact rational arithmetic + explicit graph homomorphism; not numerical, not a finite-gate scan)
**Verdict:** `P2-W22-MS-QUAD-47` is **not** a Vrana spectral point. Its own exact
values give `phi(P6) = 201/61 = 3.2950819672... > 3 = phi(Kbar_3)`, while the
explicit homomorphism `P6bar -> K3 = bar(Kbar_3)` forces every spectral point to
satisfy `phi(P6) <= phi(Kbar_3)`.

Files in this directory:

* `script.py` — self-contained exact-`Fraction` reproduction (0.08 s)
* `output.json` — exact captured stdout of `script.py`
* `README.md` — this note
* `submission.json` — machine-readable submission

## 1. Object and exact definitions

The frozen Round-1 candidate `P2-W22-MS-QUAD-47` defines, for a finite graph `G`,

```
q_t(G)      = min_{x in Delta_{V(G)}} x^T (I + t A_G) x,      t = 4/7,
phi(G)      = 1 / q_t(G).
```

Here `Kbar_3` is the edgeless graph on 3 vertices, `P6` is the path
`0-1-2-3-4-5`, and `K3 = bar(Kbar_3)` is the complete graph on 3 vertices.
No Round-1 evaluator is imported; the computation below is an independent
clean-room reproduction using exact rational arithmetic only.

## 2. Exact values (complete proof, not a local minimum)

**`Kbar_3`.** `A = 0`, so `q_{4/7}(Kbar_3) = min_{x in Delta_3} sum_i x_i^2 =
1/3` at `x = (1/3,1/3,1/3)` (Cauchy–Schwarz). Hence `phi(Kbar_3) = 3`.

**`P6`.** For every nonempty face `S of Delta_6` (support of `x`) the exact KKT
system

```
M[S,S] x_S = lambda * 1,      sum(x_S) = 1,      M = I + (4/7) A_{P6}
```

is solved over `Q` by exact Gauss–Jordan elimination. There are `2^6 - 1 = 63`
nonempty faces and **zero singular systems**. Retaining only solutions with
`x_S >= 0` and comparing their exact objective values gives the global minimum

```
q_{4/7}(P6) = 61/201,       phi(P6) = 201/61 = 3.2950819672131146...
```

The minimum is attained at exactly two supports/points:

```
x*  = (49, 21, 21, 49,  0, 61)/201    (support {0,1,2,3,5})
x** = (61,  0, 49, 21, 21, 49)/201    (support {0,2,3,4,5})
```

Both are verified in `script.py` by direct exact evaluation
`x^T M x = 61/201`. The KKT verification in `output.json` confirms
`(M x*)_i = 61/201` on the support and `(M x*)_off >= 440/1407 > 61/201` off
the support. (`script.py` also checks the optional fact `q(C7) = 61/201`, so
`phi(P6) = phi(C7)` — equality, so the `P6 <= C7` co-hom relation is not
violated by this functional; the strict failure is at `P6 <= Kbar_3`.)

Because all face KKT systems are nonsingular and all faces are enumerated, a
minimum on every face is either the unique feasible stationary point or lies on
the boundary, which is covered by a lower-dimensional face. Hence
`q(P6)=61/201` is the exact global minimum over the simplex.

## 3. Explicit co-homomorphism `P6bar -> K3`

Take the colour map

```
0 -> 0,  1 -> 0,  2 -> 1,  3 -> 1,  4 -> 2,  5 -> 2
colour classes: {0,1}, {2,3}, {4,5}.
```

* `P6` edges: `{01,12,23,34,45}`. Therefore `bar(P6)` has the 10 edges
  `{02,03,04,05,13,14,15,24,25,35}`.
* Each colour class is an edge of `P6`, hence an independent pair in `P6bar`;
  the map is a proper 3-colouring of `P6bar`.
* All 10 edges of `P6bar` map to distinct colours (checked edge-by-edge in
  `output.json -> homomorphism_certificate.edge_image_checks`).
* `K3` is complete, so assigning the three colours 0,1,2 to the three vertices
  of `K3` makes this a graph homomorphism `P6bar -> K3 = bar(Kbar_3)`.

## 4. Monotonicity violation

Vrana (P4) / Zuiddam's spectral-point axiom (S3) states that if there is a
graph homomorphism `Hbar -> Gbar`, then `f(H) <= f(G)` for every spectral
point `f`. With `H = P6` and `G = Kbar_3`, the homomorphism above forces

```
phi(P6) <= phi(Kbar_3).
```

But the exact values are

```
phi(P6) = 201/61 = 3.2950819672131146...   >   3 = phi(Kbar_3),
difference = 201/61 - 3 = 18/61 = 0.2950819672131147... > 0.
```

This is the gate-v7 failure `gate0.monotonicity.P6_le_Kbar3`; it is an exact
proof-level refutation of `P2-W22-MS-QUAD-47` as a Vrana spectral point (the
underlying `phi >= alpha` validity and finite product checks are irrelevant
once co-homomorphism monotonicity fails).

## 5. Reproduction

From the campaign root
`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament`:

```bash
AG=runs/round2/refutation_audit/contrib/p2-w01
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error "$AG/script.py" > "$AG/output.json"
```

`script.py` is deterministic, uses only Python's standard library (`fractions`,
`itertools`, `json`), performs no imports from any agent evaluator, runs in
about 0.08 s, and leaves no `__pycache__`. `output.json` is the exact captured
stdout of that command.

## 6. Scope and hygiene

* Round-1 artifacts are frozen and were only read (for the definition and to
  compare the rounded value `201/61`); nothing outside
  `runs/round2/refutation_audit/contrib/p2-w01/` was modified during this
  redirected task.
* Prior to the redirect, exploratory (non-proof-level) PO-1 scratch scripts
  were written under `runs/round2/po1_closedwalk_fcc/contrib/p2-w01/`; those
  were stopped when the redirect arrived, are not part of this submission, and
  produced no proof-level PO-1 claim.
* No commits/pushes, no GPU use, no subagents.
