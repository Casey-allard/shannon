# p2-w20 — refutation audit: exact rational MS-QUAD certificates on `P6` and `Kbar_3`

**Agent:** `p2-w20` · **Pod:** `pod2_vrana` · **Workstream:** `runs/round2/refutation_audit/` · **Status:** `proved (written proof + exact rational arithmetic)`.

**Object (Round-1 frozen candidate `P2-W22-MS-QUAD-47`, not modified):**
`q(G) = min_{x in Delta(V)} x^T (I + (4/7) A_G) x`, `phi(G) = 1/q(G)`.

**Verdict:** `q(P6) = 61/201`, `phi(P6) = 201/61`; `q(Kbar_3) = 1/3`, `phi(Kbar_3) = 3`.
The explicit homomorphism `bar(P6) -> K3` given by `0,1 -> 0`, `2,3 -> 1`, `4,5 -> 2` certifies the co-homomorphism relation `P6 <= Kbar_3`, which forces `phi(P6) <= phi(Kbar_3)` for any Vrana-co-hom-monotone spectral point. Instead
`phi(P6) - phi(Kbar_3) = 201/61 - 3 = 18/61 = 0.295081967213... > 0`,
so `P2-W22-MS-QUAD-47` **fails gate v7 check `gate0.monotonicity.P6_le_Kbar3`** and is refuted as a Vrana spectral point. This is a proof-level refutation, not a numerical observation.

## 1. Exact KKT / support certificate for `P6`

Vertices `0-1-2-3-4-5`, `t=4/7`, `M = I + (4/7) A_{P6}`. Support `S = {0,1,2,3,5}` and
```
x* = (49, 21, 21, 49, 0, 61) / 201 = (49/201, 7/67, 7/67, 49/201, 0, 61/201),
sum(x*) = 1,  x* >= 0.
```
Exact KKT stationarity/dual check (`M x*`):
```
M x* = (61/201, 61/201, 61/201, 61/201, 440/1407, 61/201),
lambda = 61/201,
440/1407 - 61/201 = 13/1407 > 0  (inactive vertex 4 dual-feasible),
x*^T M x* = 61/201.
```
Full support enumeration (all `2^6-1 = 63` nonempty subsets, exact `Fraction` Gauss–Jordan solves of `M_S x = lambda 1, sum x = 1`): 63 nonsingular systems, 49 positive interior stationary points, 3 full KKT candidates:
* support `{0,1,2,3,5}`, `lambda=61/201`;
* support `{0,2,3,4,5}`, `lambda=61/201`;
* full support `{0,1,2,3,4,5}`, `lambda=251/826=0.303874... > 61/201=0.303482...`.
Minimum over full KKT candidates: `61/201`. (`output.json:P6_certificate.support_enumeration` has all candidates.)

### Exact rational DNN global lower-bound certificate (no enumeration needed)

Let `q=61/201`, `J` the all-ones `6x6` matrix, `w=13/147`, and `N = w(E_{1,4}+E_{4,1}) >= 0`.
Set `P = M - q J - N` (exact rational entries in `output.json:P6_certificate.DNN_global_lower_bound_certificate.P_matrix`). Exact symmetric elimination over `Q` gives nonnegative pivots
```
[140/201, 4071/6860, 1282/4071, 18605/62818, 0, 0],
```
with exact reconstruction `P = sum_k d_k v_k v_k^T` (rank 4; rational factors stored in `output.json`). Hence `P` is PSD over `R` and `N` is entrywise nonnegative, so for every `x >= 0`
```
x^T M x - q = x^T (M - q J) x = x^T P x + x^T N x >= 0.
```
At `x*`: `P x* = 0` and `x*^T N x* = 0`, so equality holds. Therefore `q(P6)=61/201` is the exact global minimum on the simplex, and `phi(P6)=201/61=3.295081967213115...`.

## 2. Exact certificate for `Kbar_3`

`M = I_3`. For `x in Delta_3`,
`x^T M x - 1/3 = sum_i (x_i - 1/3)^2 >= 0`, with equality iff `x = (1/3,1/3,1/3)`.
Thus `q(Kbar_3)=1/3` and `phi(Kbar_3)=3`. Exact support enumeration (7 nonempty subsets, one full KKT candidate at `lambda=1/3`) confirms the same value.

## 3. Explicit co-homomorphism `P6 <= Kbar_3`

A co-homomorphism `P6 <= Kbar_3` is a graph homomorphism `bar(P6) -> K3`. Map
```
f: {0,1,2,3,4,5} -> {0,1,2},   f = (0,0,1,1,2,2).
```
Colour classes `{0,1}`, `{2,3}`, `{4,5}` are edges of `P6`, hence independent sets in `bar(P6)`; therefore no edge of `bar(P6)` has both endpoints in the same class. `K3` is complete, so every edge of `bar(P6)` maps to an edge of `K3`. Explicitly all 10 edges `(0,2),(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,4),(2,5),(3,5)` of `bar(P6)` map to distinct colours. `output.json:cohomomorphism` records the full edge-by-edge verification.

## 4. Monotonicity violation and gate v7

`phi(P6) = 201/61 = 3.295081967213115...`, `phi(Kbar_3) = 3 = 183/61`.
Required by the verified co-homomorphism: `phi(P6) <= phi(Kbar_3)`.
Observed: `201/61 > 183/61`, excess `18/61 = 0.2950819672131147... > 0`.
So **`gate0.monotonicity.P6_le_Kbar3` FAILS** (strictly; not a rounding artifact). Consequently `P2-W22-MS-QUAD-47` is killed as a Vrana spectral point. No claim is made here about the separate strong-product submultiplicativity question; the redirect stopped that search.

## Files and reproduction

* `script.py` — pure-stdlib exact `Fraction` computation (no shared-code imports), runtime ~0.1 s, deterministic, writes `output.json`.
* `output.json` — complete exact rational certificate: KKT supports, all 49 positive candidates, DNN `P,N` matrices and PSD factors, `Kbar_3` certificate, homomorphism edge checks, exact monotonicity margin.
* `script_stdout.txt` — captured stdout summary.
* `submission.json` — machine-readable summary.

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p2-w20
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

No Round-1 files modified; no `__pycache__`; no commits; no agents spawned. Reference for the gate: `checks/verify_candidate.py` `GATE_VERSION = 2026-12-20-v7`; redirect: `runs/round2/pod2_vrana/ROUND2_REDIRECT.md`.
