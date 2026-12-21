# p2-w14 — Asymmetric slot-weighted degree-3/4 polynomial cones

**Agent:** `p2-w14` · **Pod:** `pod2_vrana` · **Subteam:** `polynomial_cones` · **Status:** `killed` (no gate-passing candidate)

## 1. Closed assumption being broken

Bucket 6 closes higher-degree polynomial/tensor cones by the **diagonal-positivity vs slot-misalignment dichotomy**: unsymmetrised tensor-PSD cones force positive diagonals on non-edges (`T_kii >= c > 0`, `T_ijij >= c > 0`); symmetrised SOS cones cancel diagonals via `S_d` permutations but blow up negatively on misaligned slot pairings in `T ⊗ T`; Gårding/Lorentzian cubics have the wrong Hessian signature. Bucket 14 closes clique-supported 3-tensor functors (`T_G^{(3)}(c)`).

Here we test a genuinely different object: the **non-SOS slot-weighted degree-4 cosquare cone** and the **asymmetric-slot degree-3 cubic cone**, placed inside the *exact dual-corner characterisation of the Lovász theta corner* on the Vrana side. No SOS Gram matrix, no `S_d` slot symmetrisation, no scalar 3-tensor strong-product functor, no fixed-level Lasserre/Terwilliger SDP and no degree-2 RLT/Shor LP appear. The endpoint/auxiliary (0-row), diagonal, edge and non-edge **monomial slots are given unequal weights**. We also tested the natural sparse-support sign-pattern/PSD variants.

### Exact theta dual corner (calibration)

For a graph `G` with vertex set `V`, the Vrana theta corner `C_theta(G) = TH(G)^∘` has the exact representation

```
b ∈ C_theta(G)  <=>  ∃ symmetric M on {0} ∪ V(G) with
    M ≽ 0,   M_00 <= 1,   M_ij = 0  for every non-edge {i,j} of G,
    2 M_0i + M_ii = -b_i   for all i ∈ V(G).
```

For vertex-transitive `G` the uniform point `b = c·1` has radius
`c_theta(G) = 1/theta(G)`, i.e. `C5: 0.4472135955 (1/sqrt5)`, `C7: 0.3014166086 (1/3.3176672074)`,
`Cbar7: 0.4739524551 (1/2.1099162642)`. The SDP was independently solved with CLARABEL and matches these values to `<1e-9`.

## 2. Families tested

### Family A — degree-4 slot-weighted cosquare corner

```
C_r(G) = { b >= 0 : ∃ symmetric M on {0} ∪ V(G),
           M_00 <= 1,  2 M_0i + M_ii = -b_i,  M_ij = 0 on non-edges,
           Q_M(x) := sum_{a,b} w_ab M_ab x_a^2 x_b^2 >= 0  for all x >= 0 }
```

with slot weights `w_00 = 1`, `w_0i = w_i0 = w_0` (auxiliary/endpoint slot), `w_ii = w_d` (diagonal slot),
`w_ij = w_e` (edge slot), `w_ij = w_n` (non-edge slot; annihilated by the hard zero constraints), and `r = w_d / w_0^2`.
This is `W ∘ M ∈ COP` (copositive matrix cone), a non-SOS polynomial cone with sparse support `{x_a^2 x_b^2}`.

**Exact reduction (proved).** Edge entries of `M` are unconstrained, so they can always be chosen to give nonnegative
edge-slot contributions; hence copositivity reduces to supports `{0} ∪ I` with `I` independent in `G`.
For such a support, writing `y_a = x_a^2` (so `y >= 0` is arbitrary),

```
Q = y_0^2 + 2 w_0 a y_0 S + w_d d sum_{i∈I} y_i^2,   S = sum y_i,  a = M_0i, d = M_ii.
```

Minimising over `y_i >= 0` gives `w_d d >= |I| w_0^2 a^2` for every independent `I`, i.e. `w_d d >= alpha(G) w_0^2 a^2`.
With `d = -c - 2a`, `c = -(2a+d)`, maximising `c` gives `a = -w_d/(alpha w_0^2)`, `d = c = w_d/(alpha w_0^2)` and

```
c_r(G) = r / alpha(G),       phi_r(G) = 1/c_r(G) = alpha(G) / r,       r = w_d / w_0^2.
```

**Exact thresholds of the gate on this family.**

| Gate-v5/v6 condition | Equivalent condition on `r` | boundary |
|---|---|---|
| Gate 2: `phi(C5) >= sqrt5` | `2/r >= sqrt5` | `r <= 2/sqrt5 = 0.8944271910` |
| Gate 3: `phi(C7) < vartheta(C7)` | `3/r < vartheta(C7)` | `r > 3/vartheta(C7) = 0.9042498275` |
| Gate 1: `phi(C5^2) <= phi(C5)^2` | `5/r <= 4/r^2` | `r <= 4/5 = 0.8` |
| Gate 1: `phi(C7^2) <= phi(C7)^2` | `10/r <= 9/r^2` | `r <= 0.9` |
| Gate 1: `phi(C7×Cbar7) <= phi(C7)phi(Cbar7)` | `7/r <= 6/r^2` | `r <= 6/7 = 0.8571428571` |
| Complement duality `phi(C7)phi(Cbar7) >= 7` | `6/r^2 >= 7` | `r <= sqrt(6/7) = 0.9258201` |
| Gate 3: `phi(Cbar7) > vartheta(Cbar7)` | `2/r > 2.1099162642` | `r <= 0.9479049164` |
| Gate 0: `phi(C7) >= 3.2588400662` | `3/r >= 3.2588400662` | `r <= 0.9205729459` |

The Gate-2 interval `(0, 0.8944271910]` and the Gate-3 interval `(0.9042498275, ∞)` are **disjoint**
(gap `0.0098226365`). At the maximally calibrated member `r = 4/5 = 0.8` (where `phi(C5^2)=phi(C5)^2=6.25` is tight)
**all Species-2 gate-v6 checks pass except the target inequality `gate3.C7_below_vartheta`**:
`phi(C7) = 3.75` vs `vartheta(C7) = 3.3176672073940954` (excess `+0.4323327926`).

Values at `r = 0.8` (also the candidate `P2-W14-SLOTCOP-R080`):

| key | `phi(G)=alpha(G)/0.8` | key | `phi(G)` |
|---|---:|---|---:|
| Kbar_2 | 2.5 | P3 | 2.5 |
| Kbar_3 | 3.75 | C4 | 2.5 |
| Kbar_4 | 5.0 | P6 | 3.75 |
| C9 | 5.0 | Pet | 5.0 |
| C5 | 2.5 | C7 | 3.75 |
| Cbar7 | 2.5 | C5_sq | 6.25 |
| C7_sq | 12.5 | C7_x_Cbar7 | 8.75 |

Minimal poset values at `r = 0.8`: `K2: 1.25`, `P6: 3.75`, `C5: 2.5`, `C7: 3.75`, `Cbar7: 2.5`, `C9: 5.0`, `Pet: 5.0`.
Note `phi(K2)=1.25 < Theta(K2)=2` (and `phi(Kbar_2)=2.5 > phi(K2)`), so this corner is not even a sound
all-graph upper bound: relaxing the PSD cone destroys the `K2` normalization as in Bucket 6.

### Family B — degree-3 asymmetric-slot cubic cone

Same corner constraints with the cubic slot form `p_M(x) = sum_{a,b} M_ab x_a^2 x_b >= 0` for all `x >= 0`
(two asymmetrically weighted vertex slots: squared endpoint vs endpoint). Exact maximisation gives
`a = -1/alpha`, `d = 1/alpha`, `c = 1/alpha`, i.e. **`phi(G) = alpha(G)`**.
Values: `C5=2`, `C7=3`, `Cbar7=2`, `C5_sq=5`, `C7_sq=10`, `C7×Cbar7=7`, `Kbar_m=m`, `P3=2`, `C4=2`, `P6=3`, `C9=4`, `Pet=4`.
Gate failures: `gate0.known_lower_bound.C7` (3 < 3.25884), `gate1.submultiplicative.C5_sq` (5>4),
`gate1.submultiplicative.C7_sq` (10>9), `gate1.submultiplicative.C7_x_Cbar7` (7>6), `gate2.C5` (2<sqrt5),
`gate3.Cbar7_above_vartheta` (2<2.10992), `complement_duality` (6<7).

### Family C — freeing non-edge slots destroys validity (exact witness)

Same degree-4 cosquare cone but with non-edge entries of `M` free. Taking `M = [[1, -1^T], [-1, J]]`
(`J` all-ones) gives `2 M_0i + M_ii = -1`, so `c = 1`, and

```
Q_M(x) = x_0^4 - 2 x_0^2 sum x_i^2 + (sum x_i^2)^2 = (x_0^2 - sum x_i^2)^2 >= 0
```

for every `x` and **every graph**. Hence `c >= 1`, `phi <= 1`, which violates `gate0` on `Kbar_2` (`phi(Kbar_2) <= 1 < 2`)
and validity: with `b = (1,1)` the independent set `I = {1,2}` of `Kbar_2` has `b(I) = 2 > 1`.

### Family D — sparse-support clique-local PSD cone (exact witness)

`M_ij = 0` on non-edges and `M[{0} ∪ C] ≽ 0` for every clique `C` of `G`.
The matrix `M_00=1, M_0i=-1, M_ii=1, M_ij=1` on edges is `v v^T` with `v=(1,-1,-1,...)` on every clique block
(the matrix `M ≽ 0` itself is NOT required, only clique blocks), giving `c = 1` for every graph.
The singleton block `{0,i}` is `[[1,a],[a,d]] ≽ 0`, forcing `d >= a^2` and `c = -(2a+d) <= -2a-a^2 <= 1`;
thus `c(G) = 1`, `phi(G) = 1` exactly. This is invalid (`Kbar_2`: `phi=1<2`, `b(I)=2>1` for `I={1,2}`).

### Family E — coefficient sign-pattern cones (trivial obstruction)

A pure coefficient sign-pattern cone on the quartic monomials (nonnegative coefficients on clique-supported slots,
negative allowed on 0-row slots) either forces `a >= 0` (incompatible with `c>0` because `c=-(2a+d)`) or leaves the
0-row entries unconstrained, making `c` unbounded and `phi -> 0` (invalid). No finite non-trivial value exists.

## 3. Gate results (shared verifier, actual version `2026-12-20-v6`)

The shared verifier was updated to v5 (14 keys: `Kbar_2..4, P3, C4, P6, C9, Pet, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7`)
and then to v6 (tighter relative strict margin / lower-bound epsilon; same 14-key schema). Both candidates emit all 14 keys.

| candidate | output | gate version | passed | failed checks |
|---|---|---|---|---|
| `P2-W14-SLOTCOP-R080` | `alpha(G)/0.8` | 2026-12-20-v6 | **false** | `["gate3.C7_below_vartheta"]` |
| `P2-W14-CUBIC-ALPHA` | `alpha(G)` | 2026-12-20-v6 | **false** | `gate0.known_lower_bound.C7`, `gate1.submultiplicative.C5_sq`, `gate1.submultiplicative.C7_sq`, `gate1.submultiplicative.C7_x_Cbar7`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` |

For `P2-W14-SLOTCOP-R080`: `phi(C7)=3.75`, gate requires `< 3.3176672064` (v6 relative margin) → margin `-0.4323327926`; `phi(Cbar7)=2.5 > 2.1099162652` → margin `+0.3900837358`; `phi(C5)=2.5 >= 2.2360679775`; product `9.375 >= 7`.

## 4. Kills and smallest falsifying witnesses

1. **Family A, all `r>0` (analytic).** `phi_r(G)=alpha(G)/r`.
   - Gate 2 vs Gate 3: `r <= 2/sqrt5 = 0.8944271910` and `r > 3/vartheta(C7) = 0.9042498275` cannot both hold (gap `0.0098226365`). Smallest witness: `C5` maximum independent set `I={1,3}` (support `{0,1,3}`) gives `c <= r/2`; `C7` maximum independent set `I={1,3,5}` (support `{0,1,3,5}`) gives `c = r/3`.
   - Gate 1 at `r in (0.8, ...]`: `phi(C5^2)=5/r > 4/r^2=phi(C5)^2`, excess `(5r-4)/r^2`. Smallest witness: independent 5-set of `C5^2` (`{(i,2i mod 5)}`). At `r=0.8` this is exactly tight (`6.25=6.25`).
   - Gate 3 only at `r<=0.8`: `phi(C7)=3/r >= 3.75 > vartheta(C7)` (witness `I={1,3,5}`).
   - Structural: `phi(K2)=1/r < 2 = Theta(K2)` for `r>0.5`; the PSD relaxation is not a sound all-graph upper bound.
2. **Family B (exact).** `phi(G)=alpha(G)`; kills above (`C5=2<sqrt5`, `C7=3<3.2588400662`, `Cbar7=2<2.1099162642`, `C5^2=5>4`).
3. **Family C (exact witness).** `M=[[1,-1^T],[-1,J]]` gives `c=1`, `phi<=1`; falsifier `Kbar_2`, `I={1,2}`, `b=(1,1)`, `b(I)=2>1`.
4. **Family D (exact witness).** `M_0i=-1, M_ii=1, M_ij=1` on edges gives `c=1`, `phi=1`; falsifier `Kbar_2`, `I={1,2}`, `b(I)=2>1`.

## 5. Evidence classification

- **Proved (written proof, checked numerically):** Family A reduction `c=r/alpha`, thresholds and no-go; Family B `c=1/alpha`; Family C explicit square identity and `c=1`; Family D exact `c=1`; Family E triviality. The theta dual-corner characterisation was verified numerically on C5/C7/Cbar7.
- **Numerical:** gate values on all 14 gate graphs (independence numbers by exact MILP, HiGHS); copositivity of the `r=0.8` slot-weighted quartic certificates on C5/C7/Cbar7 was verified by exact algebraic reduction plus multi-start Frank-Wolfe over the simplex (`Q_min = 0` at independent-set supports; `min >= -2e-18`). The prior cutting-plane prototypes agree with `c=r/alpha`.
- **Killed:** every tested slot-weighted degree-3/4 polynomial-cone corner, including the sparse-support and sign-pattern variants.

## 6. Files and reproduction

```
runs/round1/pod2_vrana/agents/p2-w14/
  script.py                  research script (all families, exact + numeric evidence, writes output.json)
  output.json                captured analysis output
  README.md, submission.json this report / machine-readable summary
  candidates/P2-W14-SLOTCOP-R080/{manifest.json,evaluate.py,output.json,gate_result.json}
  candidates/P2-W14-CUBIC-ALPHA/{manifest.json,evaluate.py,output.json,gate_result.json}
```

Commands (from the campaign root):

```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error runs/round1/pod2_vrana/agents/p2-w14/script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w14/candidates/P2-W14-SLOTCOP-R080/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w14/candidates/P2-W14-SLOTCOP-R080/gate_result.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w14/candidates/P2-W14-CUBIC-ALPHA/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w14/candidates/P2-W14-CUBIC-ALPHA/gate_result.json
```

Evaluator runtimes: 2.2 s (`SLOTCOP-R080`) and 3.0 s (`CUBIC-ALPHA`); `script.py` ~18.5 s; all deterministic, no `__pycache__`.
