# c7-a-w3 Phase 12 — Fourier-width lemma at n=3: explicit counterexample

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-107.
**Write scope:** `runs/phase12/pod_a_algebraic/agents/c7-a-w3/`.

**Verdict (one paragraph).** The wildcard Fourier-width route is **refuted at
n=3**. The missing bound `H2(q) ≤ (n/3)ln7` (for `n=3`: `H2(q)≤ln7`, equivalent
to the quartic inequality `Σ_ξ|\hat p(ξ)|^4 ≥ |G|^{5/3}||p||_2^4`, i.e.
`R(p)=Σ_h c_p(h)^2/(49(Σp²)^2) ≥1`) **fails** on a concrete vertex of the
rational cone `C_3={p≥0: supp(Fp)⊆S_3}` (a feasible point of
`P_3=ker R_3∩Δ`, Fourier vanish on `B^3\{0}`, support 125): LP vertex with
`R=0.42460007 <1`, hence `H2(q)=ln(7/R)=2.80251772 > ln7=1.94591015`.
The Rényi-2 uncertainty inequality itself is **not** violated:
`H2(p)+H2(q)=7.19767663 ≥ ln343=5.83773045`; the counterexample has
`H2(p)=4.39515891 > (2/3)ln7=3.89182030`, so the direct collision/entropy floor
is untouched. Thus `H2(q)≤(n/3)ln7` is false already at n=3 and cannot be used
to prove the u1 entropy floor. All 56 hyperplane cosets give equality `R=1`,
uniform gives `R=7`, random convex coset mixtures give `R≥1` — but the LP
vertices of `P_3` (support 125) all give `R∈[0.372,0.497] <1`. Finite
enumeration therefore **finds a counterexample**, not a certificate.

---

## 0. Definitions and equivalence

`G=Z7^n`, `N=7^n=343` at n=3, `B={0,±1,±2}={0,1,2,5,6}`,
`P_n={p∈Δ_n: \hat p(ξ)=0 ∀ξ∈B^n\{0}}` (Fourier support in
`{0}∪S_n`, `S_n`=modes with some coordinate `±3`). For `p∈P_n`:
`q_ξ=|\hat p(ξ)|²/||\hat p||₂²`, `H2(q)=−ln Σ_ξ q_ξ²`.
Using unnormalized Fourier `||\hat p||₂²=N S2` with `S2=Σ_x p_x²`:
\[
H2(q)=-\ln\frac{\sum_\xi|\hat p(\xi)|^4}{N^2 S2^2}
\ \le\ \frac{n}{3}\ln7 \iff
\sum_\xi|\hat p(\xi)|^4 \ge N^{5/3} S2^2 .
\tag{*}
\]
By Plancherel `Σ_ξ|\hat p(ξ)|^4 = N Σ_h c_p(h)^2` where
`c_p(h)=Σ_x p_x p_{x+h}`. At n=3, `N^{5/3}=16807=49·343`, so (*) becomes
\[
R(p):=\frac{\sum_h c_p(h)^2}{49\,S2^2}\ \ge\ 1
\qquad\Longleftrightarrow\qquad H2(q)\le\ln7 .
\tag{Q}
\]
Equality holds on the 56 uniform hyperplane cosets (support 49): `c(h)=1/49`
on the 49-point subgroup H, 0 elsewhere ⇒ `R=1`; uniform has `R=7`.

---

## 1. Explicit counterexample to the wildcard bound at n=3

`P_3` is the polytope `A p=b` (`A`: 125×343 matrix: row sum=1 plus cos/sin
Fourier rows for the 62 conjugate pairs in `B^3\{0}`; rank 125), `p≥0`.
Solving `linprog` with a random linear objective (`scripts/phase12_fourier_width.py`,
HiGHS) returns vertices with **support 125** (the basic feasible support size).
Every one of 120 random LP vertices has `R<1`: `R∈[0.3722,0.4973]`.
The saved counterexample (`outputs/phase12_counterexample.json`, vertex from
seed 20261221) has:

| quantity | value |
|---|---:|
| support size | 125 |
| constraint residual `max|Ap−b|` | `5.3e−12` |
| `S2=Σp²` | `0.01233691973` |
| `H2(p)=−ln S2` | `4.39515891` |
| `R=Σc²/(49 S2²)` | **0.42460007 < 1** |
| `H2(q)=ln(7/R)` | **2.80251772 > ln7=1.94591015** |
| `H2(p)+H2(q)` | `7.19767663 ≥ ln343=5.83773045` |
| `(2/3)ln7` | `3.89182030` |

Thus (*) / (Q) / `H2(q)≤(n/3)ln7` is **FALSE** at n=3 (by a wide margin
`H2(q)−ln7=0.8566`). The Rényi-2 uncertainty `H2(p)+H2(q)≥lnN` still holds;
the counterexample is spread out (`H2(p)` is larger than `(2/3)lnN`), so it
does not contradict the u1 collision/entropy floor. It only kills the
Fourier-width sufficient condition.

Other tested points (`outputs/phase12_fourier_width.json`):

| family | count | `R` range |
|---|---:|---|
| 56 uniform hyperplane cosets (8 lines × 7 cosets) | 56 | `0.9999999999999994 .. 0.9999999999999998` (equality `R=1`; feasibility dev `1.2e−15`) |
| uniform on all 343 points | 1 | `7.0` |
| random convex mixtures of uniform+56 cosets | 200 | min `4.928` |
| random LP vertices of `P_3` | 120 | min `0.3722`, max `0.4973`; all `<1`, support 125 |

The 56 hyperplane cosets are the only rays on which equality `R=1` was found;
all sampled full-support vertices violate `R≥1`.

---

## 2. Finite enumeration / certification status

* The counterexample is an explicit feasible point of `P_3` (float feasibility
  residual `5.3e−12`, rational LP basis over the algebraic Fourier rows) and
  refutes the universal wildcard inequality at n=3. It is **computer-assisted
  (numerical LP)**; exact algebraic-arithmetic certification of the vertex is
  not needed for the refutation margin (R differs from1 by 0.575, H2(q) by
  0.857).
* No finite enumeration can certify the wildcard inequality at n=3 because it
  has a counterexample. The proposed implication
  `H2(p)+H2(q)≥ln7` + `H2(q)≤(1/3)ln7` ⇒ `H2(p)≥(2/3)ln7` remains logically
  valid, but its second hypothesis is false.
* The still-open direct targets are unchanged: strong collision
  `||p||²≤7^{−2n/3}`, weak collision `q_x≤m_n^{1/16}`, or entropy gap
  `H≥(17/16)L_n` / `H≥L_n+c n`. The n=3 hyperplane coset still attains equality
  of `H2(p)=L_n`? (for p_H, `H2(p)=ln49=3.8918=(2/3)ln7` — strong collision
  equality, and `H2(q)=ln7` equality, `R=1`). The violating LP vertices have
  smaller `H2(p)`? Actually `H2(p)=4.395 >3.892`, so they satisfy the strong
  collision bound `||p||²≤7^{−2n/3}` (S2=.012337<1/49=.020408) and have
  larger entropy; only the Fourier-width sufficient bound fails.

---

## 3. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase12_fourier_width.py
```

Artifacts: `outputs/phase12_fourier_width.json` (+ `.run.log`),
`outputs/phase12_counterexample.json` (explicit `p` vector and diagnostics).
No finite-level/conjectural value is claimed as an unconditional Θ bound.
