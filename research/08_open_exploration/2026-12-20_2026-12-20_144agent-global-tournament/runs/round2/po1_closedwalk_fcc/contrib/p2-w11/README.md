# p2-w11 — Round 2 PO-1: exact refutation of global tensor closure

**Verdict (proof-level): REFUTED.** For the frozen Round-1 object
`P2-W04-CLOSEDWALK-FCC`, the required global closure
`C(G) ⊗ C(H) ⊆ C(G ⊠ H)` is **false**. The explicit counterexample is
`G = H = C7` with the exact algebraic vectors below. Reported immediately to
`pod2-vrana` and `pod2-vrana/p2-w04`; lead independently verified the big-int
bounds and identities.

## 1. Object and counterexample

For a graph `G`, `N(G)=I+A_G`, `c_j(v,G)=(N(G)^j)_{vv}`,
`w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23)`, and
`C(G)=D_{w(G)} QSTAB(G)^∘ ∩ STAB(G)^∘`.

Take `G = H = C7`. Integer matrix powers give `c4(v)=19`, `c5(v)=51` for every
vertex, hence

```
w = 19^3 * 51^(-2.23) = 6859 * 51^(-223/100),   w^100 = 6859^100 / 51^223,
w = 1.0675280867... .
```

Exact big-integer comparisons certify

```
133441/125000 = 1.067528 < w < 1067529/1000000 = 1.067529 < 6/5,
```

in particular `1 < w < 6/5`. Define

```
L = 2(w-1) > 0,        H = 5 - 4w = 1 - 2L > 0,
b = c = (H, L, L, L, L, L, H) ∈ R^7   (indices 0..6; high at adjacent 0,6),
```

with the exact identities `H + 2L = 1` and `H + (5/2)L = w`.

### Membership `b ∈ C(C7)` (exact)

1. **STAB(C7)^∘:** every independent set `I ⊆ V(C7)` has at most one of the
   adjacent high vertices `{0,6}` and `|I| ≤ 3`, so
   `Σ_{i∈I} b_i ≤ H + 2L = 1` (all 128 subsets enumerated exactly; rational
   interval upper bounds certify each inequality; equality on e.g. `{0,2,4}`).
2. **QSTAB(C7)^∘:** with `y = b/w`, the explicit edge-cover certificate
   `λ_e ≥ 0` on cycle edges `e={i,i+1}` is
   `w λ_{0,6} = 6 - 5w > 0` and `w λ_e = w - 1 > 0` for the other six edges.
   It satisfies `Σ_e λ_e = 1` and `Σ_{e∋i} λ_e = b_i / w` for every vertex `i`.
3. `b ≥ 0`. Hence `b ∈ C(C7)` and `c=b ∈ C(C7)`.
   (Moreover `b` is the mixed extreme vertex of `C(C7)`; the active lifted
   constraint matrix has rank 14 in `(b,λ)` space — numeric support check.)

### Violation on `C7 ⊠ C7` (exact)

Let

```
J = {(0,2),(0,5),(1,0),(2,2),(2,4),(3,6),(4,1),(5,3),(5,5),(6,0)}.
```

`J` is an independent set of size 10 in `C7 ⊠ C7` (checked pairwise by exact
adjacency). Its composition is `HH:1, HL:2, LH:2, LL:5`, so its weight is

```
Σ_{(i,j)∈J} b_i c_j = H^2 + 4HL + 5L^2 = 4w^2 - 8w + 5 = 1 + 4(w-1)^2.
```

Since `w > 1.0675 > 1`, this is **strictly greater than 1** (exact rational
lower bound `3977500481/3906250000 = 1.018240... > 1`, margin
`71250481/3906250000`). Therefore `b ⊗ c ∉ STAB(C7⊠C7)^∘ ⊇ C(C7⊠C7)`.
So `C(C7) ⊗ C(C7) ⊄ C(C7⊠C7)` and PO-1's global closure requirement is
refuted. The scalar 14-key gate table is numerically unaffected; the
tensor-closure proof route is dead as stated.

## 2. Closed-walk weights / trace-eigenvalue test

`N(G⊠H)=N(G)⊗N(H)`, so `c_j((u,v))=c_j(u)c_j(v)` and `w` is tensor-multiplicative.
For vertex-transitive graphs `c_j=Tr(N^j)/n`; for C7 the data are

```
N(C7) eigenvalues: 3, 2.24698(x2), 0.554958(x2), -0.801938(x2)
Tr N^4 = 133 (c4=19),  Tr N^5 = 357 (c5=51),  w = 1.0675280867...
```

The natural trace/eigenvalue criterion `w_v ≤ 1`, equivalently
`c4^3 ≤ c5^(223/100)` / `(Tr N^4)^3 ≤ ...`, **fails exactly at C7**:

| graph | c4 | c5 | exact w>1? | w |
|---|---:|---:|---|---:|
| C5 | 19 | 53 | no | 0.9797733303 |
| C7 | 19 | 51 | **yes** | 1.0675280867 |
| Cbar7 | 93 | 451 | no | 0.9696950022 |
| C3 | 27 | 81 | yes | 1.0918668996 |
| C4 | 21 | 61 | no | 0.9668794996 |
| Pet | 34 | 118 | no | 0.9421930033 |

The closure defect is *exactly* `4(w-1)^2`, vanishing at `w=1`; the special
C7 `w>1` is certified by the big-integer comparison `6859^100 > 51^223`
(equivalently `19^300 > 51^223`). Hence the closed-walk trace data do **not**
yield a sufficient inequality for closure: at the explicit pair the true maximum
weighted independent-set value is `1.018240169987 > 1`, so no valid
trace/eigenvalue upper bound on that weighted independence number can be `≤ 1`.
Over sampled extreme vertices of `C(G)` (LP vertex enumeration), the worst
weighted independent set on products was:

| product | worst weight (sampled extremes) |
|---|---:|
| C5⊠C5 | 0.9599557787 |
| C5⊠C7 | 0.9797733303 |
| C5⊠Cbar7 | 0.9500813017 |
| **C7⊠C7** | **1.0182401700 (violation)** |
| C7⊠Cbar7 | 0.9696950022 |

(The scan is numerical support only; the C7⊠C7 refutation above is exact and
does not depend on the scan.)

## 3. Files / reproduction

All files under
`runs/round2/po1_closedwalk_fcc/contrib/p2-w11/`:

- `script.py` — consolidated runner (calls the two scripts below, emits `output.json`).
- `verify_counterexample.py` — exact int/Fraction certification of the C7×C7
  counterexample; no floating point in any proof step; emits
  `output_counterexample.json`.
- `spectral_trace_probe.py` — trace/eigenvalue table and scan summary; emits
  `spectral_trace_output.json`.
- `explore_vertices.py`, `test_pair_closure.py`, `decode_counterexample.py` —
  vertex enumeration / MILP pair scan / decoding diagnostics.
- `output.json` — exact captured consolidated output.
- `submission.json` — machine-readable summary.

Reproduce (from repo root):

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/po1_closedwalk_fcc/contrib/p2-w11
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

No blockers. Only files inside this contrib directory were written; Round-1
artifacts are untouched; no commits/pushes; no `__pycache__`.
