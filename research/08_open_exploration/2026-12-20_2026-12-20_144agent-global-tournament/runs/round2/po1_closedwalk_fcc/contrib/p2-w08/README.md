# PO-1 · p2-w08 — weighted fractional clique/independence cover interpretation and exact closure refutation

**Agent:** `p2-w08` (Pod 2, `pod2_vrana`) · **Workstream:** PO-1 `po1_closedwalk_fcc`
**Object:** frozen Round-1 `P2-W04-CLOSEDWALK-FCC`
(`N(G)=I+A_G`, `c_j(v,G)=(N(G)^j)_{vv}`, `w_v(G)=c4(v,G)^3 c5(v,G)^(-2.23)`,
`C(G)=D_{w(G)} QSTAB(G)^° ∩ STAB(G)^°`, `phi(G)=1/max_{b∈C(G)} min_v b_v`).

## 0. Verdict — REFUTED (exact explicit counterexample, proof level)

**`C(C7) ⊗ C(C7) ⊄ C(C7 ⊠ C7)`.** There is an explicit vector `b* ∈ C(C7)`
such that `b* ⊗ b* ∉ C(C7 ⊠ C7)`. This refutes the PO-1 closure axiom for the
frozen candidate; no global closure proof can exist. Exact certificate:
[`script.py`](script.py) / [`verify_counterexample.py`](verify_counterexample.py)
→ [`output.json`](output.json).

**Status:** `refuted` (exact integer/rational arithmetic + written proof).

## 1. Weighted fractional clique/independence cover interpretation

Let
- `QSTAB(G) = {x≥0 : x(C)≤1 ∀ cliques C}` and
  `QSTAB(G)^° = down-closure conv{1_C : C clique of G}`.
  Explicitly, `a ∈ QSTAB(G)^°` iff there are clique weights `λ_C≥0` with
  `Σ_C λ_C ≤ 1` and `a_v ≤ Σ_{C∋v} λ_C`.
- `STAB(G)^° = {b≥0 : b(I)≤1 ∀ independent sets I of G}`.

Then, with `(D_w a)_v = w_v a_v`,
```
C(G) = { b ≥ 0 : ∃ λ ∈ Δ(cliques of G),  b_v ≤ w_v Σ_{C∋v} λ_C,  and  b(I) ≤ 1 ∀ I∈I(G) }.
```
This is the weighted fractional-clique-cover corner intersected with the
fractional independent-set packing corner.

### 1.1 Exact product inequality needed for `C(G)⊗C(H) ⊆ C(G⊠H)`

Because `N(G⊠H)=N(G)⊗N(H)`, `c_j((u,v),G⊠H)=c_j(u)c_j(v)` and
`w_{(u,v)}(G⊠H)=w_u(G)w_v(H)` (checked on all gate graphs; the closed-walk
counts are integers and `c4,c5` for C7 are 19 and 51).

Let `b∈C(G)`, `c∈C(H)`. Membership of the pure tensor `b⊗c` in `C(G⊠H)` splits
into two independent conditions:

1. **`D_w QSTAB(G⊠H)^°` part — automatic.**
   Choose `λ` for `b` and `μ` for `c`. Since products of cliques are cliques,
   `Λ_{C×D}=λ_C μ_D` has `ΣΛ = (Σλ)(Σμ)≤1` and
   `(b⊗c)_{(u,v)} = b_u c_v ≤ w_u w_v (T_G λ)_u (T_H μ)_v = w_{(u,v)}(T_{G⊠H}Λ)_{(u,v)}`.
   So the `D_w QSTAB°` component is tensor-closed.

2. **`STAB(G⊠H)^°` part — the only non-trivial condition.**
   For every independent set `J ⊆ V(G⊠H)`:
   ```
   Σ_{(u,v)∈J} b_u c_v ≤ 1.                             (★)
   ```
   Product independent sets `I×K` give only `b(I)c(K)≤1`; non-product
   independent sets `J` (e.g. the size-10 codes in `C7⊠C7`) are not controlled.

**Exact criterion:** `C(G)⊗C(H) ⊆ C(G⊠H)` iff (★) holds for all
`b∈C(G)`, `c∈C(H)` and all independent sets `J` of `G⊠H`. Since (★) is
multilinear in `(b,c)` and both corners are polytopes, it suffices to test
maximal vertices of `C(G)` and `C(H)`. A sufficient (stronger) covering
condition is that every independent set `J` can be fractionally dominated by
product independent sets `I×K` with total weight ≤1; any failure of (★) is an
explicit obstruction to both.

## 2. Explicit counterexample on `(G,H)=(C7,C7)`

On `C7`: `c4(v)=19`, `c5(v)=51` for every vertex, so
`w = 19^3 · 51^{-2.23} = 1.0675280867251489...`.
Exact big-integer checks (`script.py`):

- `w > 1` ⇔ `6859^100 > 51^223`;
- `w < 7/6` ⇔ `6859^100 · 6^100 < 7^100 · 51^223`;
- `w < 6/5` ⇔ `6859^100 · 5^100 < 6^100 · 51^223`.

Hence `1 < w < 7/6 < 6/5` (exact rational interval `(1, 7/6)`).

Define the witness vector
```
b*_v = 2(w-1)   for v ∈ {0,1,2,3,4}   (a = 0.135056173450...)
b*_v = 5-4w     for v ∈ {5,6}         (h = 0.729887653099...)
```

**Step A: `b* ∈ C(C7)`.**
Take edge weights `λ_e = (w-1)/w` for the six edges `e ≠ (5,6)` and
`λ_{(5,6)} = 6/w - 5`. Since `1<w<6/5`, all `λ_e>0`; also
`Σ_e λ_e = 6(1-1/w)+(6/w-5) = 1`. For every vertex `v`,
`w Σ_{e∋v} λ_e = b*_v` (exact polynomial identities: `2w(1-1/w)=2(w-1)`,
`w((1-1/w)+(6/w-5))=5-4w`). Thus `b* ∈ D_w QSTAB(C7)^°`.
For `STAB(C7)^°`: an independent set `I` of `C7` has at most 3 vertices; `5` and
`6` are adjacent so `I` contains at most one heavy vertex. Every independent set
satisfies `Σ_{v∈I} b*_v ≤ 1`: with one heavy vertex and two light vertices the
sum is `h+2a = (5-4w)+4(w-1) = 1`; with three light vertices it is
`3a = 6(w-1) < 1` (because `w<7/6`); all smaller sets are bounded by these.
All 29 independent sets were checked with exact affine arithmetic. Hence
`b* ∈ C(C7)`.

**Step B: explicit independent set `J` of `C7⊠C7`.**
```
J = {(0,0),(0,5),(1,2),(2,5),(3,0),(3,2),(4,4),(5,1),(5,6),(6,3)}
```
All 45 pairs are non-adjacent in the strong product (exact adjacency check:
`|J|=10=α(C7⊠C7)`).

**Step C: the product violates the STAB constraint.**
In `J` there are 5 `LL`, 2 `LH`, 2 `HL`, 1 `HH` pairs (`L={0..4}`, `H={5,6}`),
so
```
Σ_{(u,v)∈J} b*_u b*_v = 5a² + 4ah + h² = 4w² - 8w + 5 = 1 + 4(w-1)² > 1,
```
because `w>1`. Numerically this is `1.0182401699870369...` (excess
`0.018240169987...`).

Therefore `b*⊗b*` is in `C(C7)⊗C(C7)` (pure tensor of an element of `C(C7)`)
but violates the independent-set constraint for `J` defining `STAB(C7⊠C7)^°`,
hence `b*⊗b* ∉ C(C7⊠C7)`. This proves
**`C(C7)⊗C(C7) ⊄ C(C7⊠C7)`**.

Consequently the frozen `P2-W04-CLOSEDWALK-FCC` corner fails Vrana's tensor
closure (C2 / P2 axiom) already at `(C7,C7)`, and its finite-gate pass cannot be
upgraded to a spectral point.

## 3. Small-graph exploration performed (support only)

`explore.py` builds `C(G)` by LP (`max q·b` over the extended clique-weight /
`b` formulation), samples vertices with random and structured objectives, and
maximises `b⊗c(J)` over independent sets of `G⊠H` via exact MILP (HiGHS).
Weights found:

| G | c4 | c5 | w |
|---|---:|---:|---:|
| Kbar_2,3,4 | 1 | 1 | 1 |
| P3 | 9 / 17 | 21 / 41 | 0.82068879 / 1.24405266 |
| C4 | 21 | 61 | 0.96687950 |
| P6 | 9 / 18 / 19 | 21 / 46 / 51 | 0.82068879 / 1.14252984 |
| C5 | 19 | 53 | 0.97977333 |
| C7 | 19 | 51 | 1.06752809 |
| Cbar7 | 93 | 451 | 0.96969500 |
| C9 | 19 | 51 | 1.06752809 |
| Pet | 34 | 118 | 0.94219300 |

Random-edge-vertex products gave no violation on
`C5×C5, C7×Cbar7, C7×C5, Cbar7×Cbar7, C4×C7, C4×C5, C5×Cbar7`
(max `b⊗c(J) ≤ 0.98`). Enumerating all 0/1-objective vertices of `C(C7)`
exposed the STAB-binding vertex `b*` above, which yields the `C7×C7` violation.
These finite tests are support/diagnostic only; the proof is the exact
certificate of §2.

## 4. Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/po1_closedwalk_fcc/contrib/p2-w08
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Outputs exact certificate to stdout and `output.json`; exits 0 iff every exact
assertion passes. `script.py` and `verify_counterexample.py` are identical
self-contained copies; `explore.py` / `explore_results.json` are the earlier
small-graph LP/MILP exploration.

## 5. Files

- `script.py`, `verify_counterexample.py` — exact counterexample verifier.
- `output.json` — exact captured certificate.
- `explore.py`, `explore_results.json` — small-graph LP/MILP exploration.
- `submission.json` — contract record.
- `README.md` — this report.
