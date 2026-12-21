# Refutation audit · p2-w08 — exact MS-QUAD violation at `P6 <= Kbar_3`

**Agent:** `p2-w08` (Pod 2, `pod2_vrana`) · **Workstream:** `refutation_audit`
**Assigned reproduction:** independent exact check of the `P2-W22-MS-QUAD-47`
co-homomorphism failure `P6 <= Kbar_3`.
**Also finalized:** PO-1 C7 tensor-closure counterexample at
`runs/round2/po1_closedwalk_fcc/contrib/p2-w08/` (unchanged, complete).

## 0. Verdict — REFUTED (exact rational arithmetic)

For the frozen Round-1 object `P2-W22-MS-QUAD-47`,
```
phi(G) = 1/q(G),    q(G) = min_{x in Delta(V(G))} x^T (I + (4/7) A_G) x,
```
we independently obtain with exact `Fraction` arithmetic:
```
q(P6)     = 61/201   =>  phi(P6)     = 201/61 = 3.2950819672131146...
q(Kbar_3) = 1/3      =>  phi(Kbar_3) = 3
phi(P6) - phi(Kbar_3) = 18/61 = 0.2950819672131147... > 0.
```
The explicit homomorphism `bar(P6) -> K3` is
`f = (0,0,1,1,2,2)` (colour classes `{0,1}`, `{2,3}`, `{4,5}`), so
`P6 <= Kbar_3` in the co-homomorphism order. Co-hom monotonicity would require
`phi(P6) <= phi(Kbar_3)`, which is false: **strict violation**.
Certificate: [`script.py`](script.py) → [`output.json`](output.json).

## 1. Exact computation of `q(P6) = 61/201`

Let `P6` have vertices `0-1-2-3-4-5`. Then
`M = I + (4/7) A_{P6}` has diagonal entries `1` and off-diagonal entries `4/7`
on the five path edges. `q(P6) = min_{x>=0, sum x=1} x^T M x`.

**Explicit minimizer**
```
x* = (49/201, 21/201, 21/201, 49/201, 0, 61/201)
```
(`sum = 1`, all entries nonnegative). Direct rational evaluation gives
```
x*^T M x* = 61/201.
```
The gradient `M x*` equals `61/201` at the five support vertices
`{0,1,2,3,5}` and equals `440/1407` at vertex 4, where
`440/1407 = 440/1407` vs `61/201 = 427/1407`, so `(M x*)_4 >= 61/201`:
satisfies KKT for the nonnegative simplex.

**Global optimality by exact face enumeration.** Any global minimizer of the
quadratic on the compact simplex is either a vertex `e_i` or lies in the
relative interior of some face `S ⊆ {0,...,5}` and satisfies the KKT equations
`(M x)_i = c (i∈S)`, `Σ_{i∈S} x_i = 1`, `(M x)_j >= c (j∉S)`.
`script.py` enumerates all `2^6-1 = 63` nonempty supports in exact Gaussian
elimination over `Fraction`:

- all 63 faces are nonsingular (`singular_faces = 0`);
- 49 nonnegative stationary points are found across all faces;
- every one has `q = x^T M x >= 61/201` (the three KKT points have
  `q ∈ {61/201, 61/201, 251/826}`, and `251/826 > 61/201`);
- the minimum over all stationary points **and** the six vertices (`q=1`) is
  exactly `q(P6) = 61/201`.

Hence `phi(P6) = 1/q(P6) = 201/61`.

## 2. Exact computation of `q(Kbar_3) = 1/3`

`A_{Kbar_3}=0`, so `M=I_3` and `q(Kbar_3)=min_{x∈Δ_3} Σ_i x_i²`.
By Cauchy–Schwarz `Σ_i x_i² >= (Σ_i x_i)²/3 = 1/3`, with equality at
`x=(1/3,1/3,1/3)`. Hence `q(Kbar_3)=1/3` and `phi(Kbar_3)=3`.

## 3. Explicit homomorphism `bar(P6) -> K3`

`bar(P6)` has the 10 edges `{ij : |i-j|>1}`:
`02,03,04,05,13,14,15,24,25,35`.
Define
```
f(0)=f(1)=0,   f(2)=f(3)=1,   f(4)=f(5)=2.
```
Each colour class `{0,1}`, `{2,3}`, `{4,5}` is an edge (a clique) of `P6`,
so no edge of `bar(P6)` lies inside a class; every edge of `bar(P6)` joins
two different classes, whose images are two distinct vertices of `K3`, hence
adjacent in `K3`. All 10 edges are checked explicitly in `script.py`. Thus
`f` is a homomorphism `bar(P6) -> K3`, i.e. the co-hom relation `P6 <= Kbar_3`.

## 4. Monotonicity violation

Vrana's co-homomorphism monotonicity (P4 / corner axiom C3) requires
`P6 <= Kbar_3 => phi(P6) <= phi(Kbar_3)` for a spectral point. Instead
```
phi(P6) = 201/61 = 3.2950819672131146... > 3 = phi(Kbar_3),
```
with excess `18/61 ≈ 0.2950819672`. This is exactly the
`gate0.monotonicity.P6_le_Kbar3` failure recorded for gate v7. Together with
the killed PO-1 tensor closure, this confirms both Round-1 provisional tables
are proof-level dead.

## 5. Finalized PO-1 counterexample (unchanged)

The C7×C7 tensor-closure counterexample remains finalized in
`runs/round2/po1_closedwalk_fcc/contrib/p2-w08/` (`submission.json`, `script.py`,
`verify_counterexample.py`, `output.json`, `README.md`; `status: refuted`):
`C(C7)⊗C(C7) ⊄ C(C7⊠C7)` with `b*_v=2(w-1)` on `{0..4}`, `b*_v=5-4w` on `{5,6}`,
`w=19^3·51^{-2.23}∈(1,7/6)`, independent 10-set
`J={(0,0),(0,5),(1,2),(2,5),(3,0),(3,2),(4,4),(5,1),(5,6),(6,3)}`, and
`Σ_J b*_u b*_v = 1+4(w-1)² = 1.018240169987... > 1`.

## 6. Reproduction and files

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p2-w08
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

- `script.py` — exact rational KKT/face enumeration, Cauchy–Schwarz `Kbar_3`,
  hom verification, monotonicity verdict; writes `output.json`.
- `output.json` — exact captured certificate.
- `submission.json` — contract record.
- `README.md` — this note.
