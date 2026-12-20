# C7^3 extension analysis: what the Mergen preview does and does not give

**Author:** cube-analyst (task-10, tree `tree-b790fff5a1364df6`)
**Date:** 2026-12-20
**Scope:** only this file was written. CPU arithmetic only; no GPU.
**Primary sources:** [`../sources/paper_preview.txt`](../sources/paper_preview.txt),
[`../sources/paper_page.html`](../sources/paper_page.html),
[`source_status.md`](source_status.md).

## 0. Bottom line

1. The only accessible public source is a **4-of-25-page preview** plus the author's
   HTML abstract. It contains no proof, no lemma statements, no definitions, no Lean
   artifact and no code link (confirmed in [`source_status.md`](source_status.md)).
   The author's page calls it a *Verified Note Preprint* and says the full manuscript
   is pending institutional review; "Lean 4 verified" is therefore a claim we cannot
   check from any public artifact.
2. The preview states **no upper bound on `alpha*(C7^3)`**. Its higher-power theorem
   has the stated hypothesis `k >= 3` and `odd n >= 6k`; at `(n,k)=(7,3)` one has
   `7 < 18 = 6*3`, so the theorem does **not** apply. For fixed `n=7` the theorem
   applies to **no** `k >= 3`, since `6k >= 18 > 7`.
3. Even if one formally substitutes `(7,3)` into the displayed inequality:
   `theta(C7)^3 - (6/25)*7/8 = 36.517283269183725... - 0.21
   = 36.307283269183725... > 36`.
   So a variant with the *same stated constant* would still not certify `< 36`.
4. The sharpest consequence of the public material for the cube is still the
   general Beigi/Duan-Severini-Winter bound `alpha*(C7^3) <= floor(theta(C7)^3) = 36`.
   With the Lean-certified `alpha(C7^3) = 33` one gets
   `alpha*(C7^3) in {33,34,35,36}`. The target `< 36` means proving
   `alpha*(C7^3) <= 35`; equivalently excluding the single integer 36.
5. The phrase **"single-coordinate trace-norm alternation fails at C7^3" is not in
   the preview or in any accessible source** (the lead independently confirmed it
   appears only in the mission prompt). Treat it as an *unverified claimed
   observation*, not as a statement by the author. What is publicly true is only
   this: the single-coordinate estimates reported in the preview
   (i) do not cover `(7,3)` by hypothesis, (ii) even when extrapolated give only
   `36.307... > 36`, and (iii) the list of nine exact-rational certified exclusions
   does **not** include `C7^3` (it does include `C9^3`, where `9 < 18` too, so the
   absence of `C7^3` is informative but not conclusive).
6. A **two-coordinate variant is a plausible conditional research route but is not
   supported by any stated theorem in the preview**. The cleanest sufficient
   statement inside the preview's toolkit is:
   > If `alpha_*^frac(C7^2) < 72/7 = 10.285714...` (for example if the two-coordinate
   > trace-norm argument extends fractionally and proves
   > `alpha_*^frac(C7^2) <= 10`), then Proposition 2 gives
   > `alpha*(C7^3) <= (7/2)*alpha_*^frac(C7^2) <= 35 < 36`.
   The preview proves only the integer statement `alpha*(C7^2) = 10`; it proves no
   upper bound on `alpha_*^frac(C7^2)` below `theta(C7^2)`, and `alpha*` is not
   submultiplicative, so the integer value cannot be substituted into the product bound. No explicit
   counterexample to a sufficiently strong two-coordinate trace-norm inequality is
   known; the obstruction is that every available lifting route either needs this
   unknown fractional bound or provably cannot reach `< 36`.

---

## 1. What the accessible preview states

Exact statements used below (quotes/paraphrases from the 4-page preview and the HTML
abstract; the formula is identical in both, so it is not a PDF-extraction accident):

* **Theorem 1(a)** (intro): a "trace-norm alternation criterion for any
  entanglement-assisted zero-error code on `C_n^k` (`k >= 2`, odd `n >= 5`) and on
  asymmetric products `C_{m1} \boxtimes C_{n1}` (`5 <= m1 < n1` odd)", under
  arbitrary shared states and general POVMs. **No form of the criterion is printed
  in the preview.**
* **Theorem 1(b):** `alpha*(C_n^{\boxtimes 2}) <= (n^2 - 9)/4` for all odd `n >= 7`,
  giving `alpha*(C7^{\boxtimes 2}) = 10` and `alpha*(C9^{\boxtimes 2}) = 18`.
* **Theorem 1(c):**
  `alpha*(C_n^{\boxtimes k}) <= theta(C_n)^k - (6/25) n^{k-2}/2^k`
  for all integers `k >= 3` and odd `n >= 6k`.
* **Theorem 1(d):** nine exact-rational certified strict improvements over
  `floor(theta(G))`:
  `C9^3, C25^3, C101^3, C13^4, C17^4, C15^5`,
  `C5 \boxtimes C7^2, C9 \boxtimes C19, C7 \boxtimes C37`.
  **`C7^3` is not among them, and no `C7^k` (`k>=3`) appears at all.**
* **Proposition 2:** for all finite simple graphs `G,H` and integer `r>=1`:
  `alpha*(G \boxtimes H) <= chi_bar_f(G) * alpha_*^frac(H)`,
  `alpha*(r H) <= r * alpha_*^frac(H)`,
  `alpha_p(G \boxtimes H) <= chi_bar_f(G) * alpha_p(H)`.
  Here `chi_bar_f` is the fractional clique cover number and `alpha_*^frac` is a
  fractional relaxation with `alpha* <= alpha_*^frac <= theta`.
* **Proposition 1 (chains):**
  `alpha <= alpha_q <= alpha_p <= beta* <= alpha_*^frac <= theta` and
  `alpha_q <= alpha* <= alpha_*^frac <= theta`.
  Note what is *not* there: no inequality between `alpha*` and `alpha_p`, `beta*`.
* The preview is careful about the fractional consequences: it says that
  "establishing the single-graph bound `alpha_*^frac(C5) < sqrt(5)` would lift ...,
  while `alpha_*^frac(C_{2k+1}) = k` would determine `alpha*(C_n^2) = floor(n(n-1)/4)`".
  This is conditional language; no proof of either fractional statement is claimed
  in the preview.
* The stated method ingredients are: a unitary Cauchy-Schwarz estimate, a
  Powers-Stormer inequality for "generically indefinite clique remainders", and a
  Hamming-distance decomposition of the Lovasz Gram slack retaining within-clique
  cross terms. These are names only in the preview; no equation, operator `R_B`,
  dimension `d_B`, or "halved clique-defect" step is available to audit.

The context papers named by the lead, arXiv:1810.00744 (Li-Zuiddam, quantum
asymptotic spectra) and arXiv:2403.10985 (Meiburg, zero-error unitary capacity),
contain neither the words "trace-norm alternation" nor "Powers-Stormer", and give
no bound on `alpha*(C7^3)` or on odd-cycle games beyond background. They do not
supply the missing criterion.

---

## 2. Exact numbers for `C7` and `C7^3`

Let `theta_n = theta(C_n) = n cos(pi/n)/(1+cos(pi/n))`. For `n=7`:

```
theta_7 = 7 cos(pi/7)/(1+cos(pi/7)) = 3.31766720739409539273320829807238137...
```

Exact algebraic certificates (all checkable in rational arithmetic):

* `cos(pi/7)` is the root in `(0,1)` of `8 c^3 - 4 c^2 - 4 c + 1 = 0`.
* Substituting `c = t/(7-t)` gives the cubic
  `f(t) = t^3 + 7 t^2 - 49 t + 49 = 0`.
* `f(3.31766720739409) < 0 < f(3.31766720739410)` and `f' > 0` on this interval,
  so `theta_7` is isolated there. This gives rigorous rational bounds for every
  decimal quoted below.

Consequences (60-digit Decimal evaluation; last digits rounded):

| quantity | value |
| :--- | :--- |
| `theta_7` | `3.317667207394095392733208298072381...` |
| `theta_7^2` | `11.006915699018135570956813719403584...` |
| `theta_7^3` | `36.517283269183725247229510569721602...` |
| `theta_7^4` | `121.152193205291892002350091657177702...` |
| `floor(theta_7^3)` | `36` |
| `delta_3 := theta_7^3 - 36` | `0.517283269183725247229510569721602...` |
| `delta_3 / theta_7^3` | `0.0141654368...` (1.4165%) |
| `D_(7,3) := (6/25) * 7^(3-2) / 2^3 = 21/100` | `0.21` |
| formal RHS at `(7,3)` | `36.307283269183725247...` |
| `D_(7,3) / delta_3` | `0.4059671...` (only 40.6% of the required deficit) |

Integer values:

* `alpha(C7^3) = 33`, pure-kernel Lean 4 certified:
  `alpha_c7_pow3` / `alpha_c7_pow3_le` in `ShannonC7/AlphaC7Cube.lean`
  (recorded in `RESULTS.md`, row `d=3`). Hence `alpha*(C7^3) >= alpha(C7^3) = 33`.
* Beigi (arXiv:1002.2488) and Duan-Severini-Winter: `alpha*(G) <= theta(G)` for
  every finite graph `G`, hence `alpha*(C7^3) <= theta_7^3 < 37`, and since
  `alpha*` is an integer, `alpha*(C7^3) <= 36`.
* Therefore `alpha*(C7^3) in {33,34,35,36}`; the desired bound `< 36` is
  equivalent to `alpha*(C7^3) <= 35` and to excluding the single value `36`.

Adjacent quantities that are **not** bounds on `alpha*` (see §7.2 H8):

* `alpha_q(C7^3) in [33,35]` (`NPA-(1+AB)` outer relaxation; real bracket
  `[35.243079, 35.245592]`); `Tracial_NC(C7^3) = 35.243657`; these bound the
  *projective/tracial* quantum independence number `alpha_q`, which sits **below**
  `alpha*` in the preview's chain, so they do not improve 36.
* `Las_2^+(C7^3)` type values, `alpha_p(C7^3)`, `beta*(...)` likewise have no
  stated comparison placing them above `alpha*`.
* A previously recorded non-SDP vector-field bound `alpha(C7^3) <= 36.358303`
  (Stage 26 Cycle 19, classical `alpha`) is also above 36 and is not an `alpha*`
  bound.

---

## 3. Calibration of the square theorem: it is exactly a one-unit floor sharpening

For odd `n >= 7`, write `t_n = tan^2(pi/(2n))`. Since
`cos(pi/n) = (1 - t_n)/(1 + t_n)`,

```
theta_n = n cos(pi/n)/(1+cos(pi/n)) = (n/2)(1 - t_n).
```

Then `theta_n < n/2`, and

```
theta_n^2 - (n^2-5)/4 = (n^2/4) [ (1-t_n)^2 - (1-5/n^2) ]
                      = (n^2/4) [ 5/n^2 - (2 t_n - t_n^2) ].
```

For `n >= 7`, `t_n <= t_7` (tan increasing on `(0, pi/14)`), and
`g(t) = 2t - t^2` is increasing on `(0,1)`. Numerically (and checkable with
rational bounds on `cos(pi/7)`),

```
t_7 = 0.05209508360168702...,
g(t_7) = 0.10147626946790729... < 5/49 = 0.10204081632653061... <= 5/n^2.
```

Hence `(n^2-5)/4 <= theta_n^2 < n^2/4`. Since `(n^2-5)/4` is an integer for odd `n`,
and `n^2/4 = (n^2-5)/4 + 5/4`,

```
floor(theta_n^2) = (n^2-5)/4 = (n^2-9)/4 + 1,
```

so **Theorem 1(b) is exactly the statement
`alpha*(C_n^2) <= floor(theta(C_n)^2) - 1` for odd `n >= 7`.**

Checks:

* `n=7`: RHS 10, `floor(theta_7^2)=11`, and `alpha(C7^2)=10` (Hales), so the bound
  is exact and does **not** over-kill.
* `n=9`: RHS 18, `floor(theta_9^2)=19`, `alpha(C9^2)=18`, exact.
* `n=11`: RHS 28, while the Hales lower bound is `floor(11*10/4)=27`; the theorem
  is not known to be tight there.
* The `n >= 7` hypothesis is load-bearing: at `n=5` the same formula gives
  `(25-9)/4 = 4 < 5 = alpha(C5^2)`, and at `n=3` it gives `0 < 1 = alpha(C3^2)`.
  So the square formula is not a universal inequality and cannot be extrapolated
  below its stated range.

No power `k >= 3` of `C7` follows from this; in particular the square bound gives
nothing for `C7^3` beyond what is already known.

---

## 4. The higher-power theorem at `(n,k)=(7,3)` and near it

### 4.1 It does not apply

Theorem 1(c): for all integers `k >= 3` and odd `n >= 6k`. Since `n` is odd and
`6k` is even, the condition means `n >= 6k + 1`.

* At `k=3`: need odd `n >= 19`.
* `(n,k)=(7,3)` has `7 < 18`, so it is outside the quantifier. For fixed `n=7`,
  `6k >= 18 > 7` for every `k >= 3`: the theorem makes **no** statement about any
  `C7^{\boxtimes k}`, `k>=3`.
* The nine exact-rational certified exclusions do not include `C7^3` or any
  `C7^k`, `k>=3`.

### 4.2 Formal substitution is not enough

The conclusion "polynomial deficit below `theta^k`" is a real-valued statement;
its deficit at `(7,3)` is

```
D_(7,3) = (6/25) * 7^(3-2) / 2^3 = (6/25)*(7/8) = 21/100 = 0.21,
theta_7^3 - D_(7,3) = 36.307283269183725... > 36.
```

So even a variant that proved the displayed inequality at `(7,3)` would only
improve the real upper bound from 36.517283... to 36.307283...; because
`alpha*` is an integer, the best integer bound remains `<= 36`. To rule out 36 one
needs a **deficit greater than**

```
delta_3 = theta_7^3 - 36 = 0.517283269183725247... .
```

### 4.3 What a same-shape two-coordinate variant would have to achieve

Suppose a variant proves, at `(n,k)=(7,3)`,

```
alpha*(C7^3) <= theta_7^3 - c * 7 / 8          (same n^{k-2}/2^k shape, constant c).
```

Then it certifies `< 36` iff `theta_7^3 - 7c/8 < 36`, i.e.

```
c > c* := 8( theta_7^3 - 36 ) / 7 = 0.5911808790671145682622977939675...
```

The displayed constant is `c = 6/25 = 0.24`, so the constant would need to improve by
a factor

```
c* / (6/25) = 2.463253662779644... .
```

Equivalently, the reported single-coordinate deficit `0.21` covers only
`0.21 / delta_3 = 40.60%` of the required gap. A variant that only drops or relaxes
the threshold `n >= 6k` but keeps `c = 6/25` is insufficient.

### 4.4 The `n >= 6k` hypothesis cannot simply be deleted

The formula is **false** outside its stated domain. Take `(n,k)=(5,4)`. It satisfies
`k >= 3` and `n=5` odd, but `n=5 < 24=6k`. Then

```
theta(C5) = sqrt(5),  theta(C5)^4 = 25,
D_(5,4) = (6/25) * 5^2 / 2^4 = 6/16 = 0.375,
RHS = 25 - 0.375 = 24.625 < 25 = alpha(C5^4) <= alpha*(C5^4)
```

because `alpha(C5^2)=5` gives `alpha(C5^4) >= 25`, while `theta(C5)^4=25` gives
`alpha*(C5^4) <= 25`. This is an explicit contradiction. Therefore `n >= 6k` is
doing real work: any "variant" aimed at `(7,3)` must be a genuinely different
estimate, not just a relabelling or hypothesis removal. (The square formula also
fails at `n=5`, as noted in §3.)

Similarly, for `k=3` the formula is *numerically consistent* at `n=7`
(`36.307 > 36 > 33`) but gives no integer improvement; at `n=19` it gives
`theta(C19)^3 - 0.57 = 839.835... - 0.57 = 839.265...` (still `> 839=floor`), and
only from larger `n` does it cross integer thresholds. The nine certified cases
`C9^3, C25^3, C101^3, ...` are exactly the kind of additional rational
certificates that are needed when the uniform theorem does not apply or does not
cross the floor.

---

## 5. The "single-coordinate trace-norm alternation fails at C7^3" claim

**Provenance.** The phrase occurs only in the mission prompt (lead confirmed on
2026-12-20 that it is not in the preview or in any accessible source found).
It should be recorded as an unverified claimed observation, not attributed to the
author.

**What can be stated unconditionally from the public preview:**

1. The strongest *analytic* single-coordinate consequence stated in the preview,
   Theorem 1(c), gives nothing at `(7,3)` (hypothesis fails); formally substituting
   gives `36.307... > 36` (§4).
2. The strongest *certified* single-coordinate evaluations listed in the preview
   (Theorem 1(d)) do not include `C7^3`. Since `C9^3` is listed and also has
   `9 < 18`, the authors do apply exact-rational certificates outside the
   asymptotic range when they succeed; the omission of `C7^3` is therefore evidence
   that the single-coordinate certificate did not produce a strict floor
   improvement at `(7,3)` (or was not attempted), but the preview does not state
   that it failed.
3. The introduced Theorem 1(a) criterion is *claimed* for every `k>=2`, odd
   `n>=5`, including `k=3,n=7`; no evaluation of it at `(7,3)` is reported. Thus the
   preview does not say "the criterion fails at `C7^3`", only that its displayed
   consequences fall short.

**Verdict.** If "single-coordinate trace-norm alternation fails at `C7^3`" means
"the single-coordinate estimate supplied by the preview does not exclude a
36-message code at `C7^3`", this is **correct as an inference from the public
numbers**: the deficit it gives is `0.21`, only 40.6% of the required `0.517283...`,
and its hypothesis also fails. If it is meant as a statement about the author's
unpublished criterion (e.g. that the criterion is infeasible/vacuous at `(7,3)`),
it is **not verifiable from the accessible material**. The only honest label is
*unverified claim consistent with the public data*.

---

## 6. Two-coordinate variants: rigorous conditionals and explicit obstructions

The target is `alpha*(C7^3) <= 35`. Below are the precise statements one would need,
all expressed in terms of quantities appearing in the preview.

### 6.1 The fractional product-reduction route (the only product inequality in the preview)

Proposition 2 gives, with `G=C7`, `H=C7^2`,

```
alpha*(C7^3) <= chi_bar_f(C7) * alpha_*^frac(C7^2) = (7/2) * alpha_*^frac(C7^2).
```

Here `chi_bar_f(C7) = 7/2`: the fractional clique cover LP has optimum `7/2`
(weight `1/2` on each of the 7 edges; dual is the fractional independent set
`alpha_f(C7)=7/2`). Consequently:

> **Conditional C1 (fractional two-coordinate bound).**
> If a two-coordinate trace-norm argument proves
> `alpha_*^frac(C7^2) < 72/7 = 10.2857142857...`, then
> `alpha*(C7^3) <= floor((7/2) alpha_*^frac(C7^2)) <= 35 < 36`.
> In particular, `alpha_*^frac(C7^2) <= 10` would suffice.

What the preview actually supplies about `alpha_*^frac(C7^2)`:

* `alpha*(C7^2) = 10` (Theorem 1(b) at `n=7`) and
  `alpha*(G) <= alpha_*^frac(G)`, so `alpha_*^frac(C7^2) >= 10`: **lower** bound only.
* `alpha_*^frac(G) <= theta(G)`, so `alpha_*^frac(C7^2) <= theta_7^2 = 11.006915699...`.
* No upper bound below `11.0069...` is stated. The preview treats
  `alpha_*^frac(C_{2k+1}) = k` as a statement that "would determine" the square
  bounds, i.e. it is not proved there; `alpha_*^frac(C7^2)` is **unknown** from the
  preview. Plugging the trivial upper bound gives only
  `(7/2)*11.0069... = 38.524...` (integer floor 38), worse than the known 36.
* The inequality direction matters: `alpha*(C7^2)=10` does **not** imply
  `alpha_*^frac(C7^2) <= 10`; already `alpha_*^frac` is a relaxation that contains
  the integer alpha* value as a lower bound. A fractional strengthening is exactly
  extra input not in the preview.

> **Conditional C1' (same statement written as a necessary and sufficient condition
> for this route).** The product route through `G=C7`, `H=C7^2` can certify
> `<36` if and only if the new input gives `alpha_*^frac(C7^2) < 72/7`.
> Without such input this route cannot reach `<36`.

**The other ordering cannot work.** With `G=C7^2`, `H=C7`,
`chi_bar_f(C7^2) = |V(C7^2)| / omega(C7^2) = 49/4 = 12.25` (vertex-transitive; max
clique `2^2=4`). Then

```
alpha*(C7^3) <= (49/4) * alpha_*^frac(C7).
```

But `alpha_*^frac(C7) >= alpha(C7) = 3`, so the RHS of this bound is always
`>= (49/4)*3 = 36.75 > 36`. Thus this decomposition can **never** certify
`alpha*(C7^3) < 36`, even if one proves `alpha_*^frac(C7)=3` exactly. This is an
explicit obstruction to one of the two obvious two-coordinate product splits.

### 6.2 A same-shape two-coordinate alternation bound

If a two-coordinate variant proves a bound of the form

```
alpha*(C7^3) <= theta_7^3 - c * 7^{3-2}/2^3,
```

then by §4.3 it certifies `<36` **iff** `c > c* = 0.5911808790671...`; the
published `c = 6/25` is smaller by a factor `2.46325...`. A variant that only
removes the `n >= 6k` restriction while keeping `6/25` still yields
`36.307283... > 36`. In full generality, any route must prove a deficit
`Delta := theta_7^3 - B > delta_3 = 0.51728326918...` (and then integrality gives
`alpha* <= 35`).

This is a pure arithmetic threshold; no claim is made here that a two-coordinate
proof cannot exceed it.

### 6.3 Naive lifting and multiplicative routes are impossible

`alpha*` is not submultiplicative. In fact the known value `alpha(C7^3)=33` gives

```
alpha*(C7^2)^{3/2} = 10^{3/2} = 31.6227766... < 33 <= alpha*(C7^3),
alpha*(C7^2) * alpha(C7) = 10 * 3 = 30 < 33 <= alpha*(C7^3).
```

So:

* no bound of the form `alpha*(C7^3) <= alpha*(C7^2)^{3/2}` can hold;
* no bound of the form `alpha*(C7^3) <= alpha*(C7^2) * alpha(C7)` can hold;
* the only product-type inequality available in the preview is the fractional
  clique-cover bound of Proposition 2, which is strictly different and leads to
  C1 above.

This also calibrates any proposed two-coordinate inequality: it must stay at
`>= 33` (do not over-kill the Lean-certified classical code), and values
`33,34,35` are not excluded by any known information; only `36` is the open
candidate.

### 6.4 Verdict on plausibility

* **Plausible as a conditional route:** the fractional strengthening
  `alpha_*^frac(C7^2) <= 10` (or any `<72/7`) is a clean, finite, two-coordinate
  target whose consequence `alpha*(C7^3) <= 35` would be new and consistent with all
  known values (`33 <= alpha* <= 35 < 36`). If the trace-norm inequality is linear
  in the code weights it might be plausible to prove fractionally; the preview gives
  no evidence either way.
* **Not certified by the available material:** the preview states only
  `alpha*(C7^2)=10` (integer), not any fractional bound. Its own text leaves
  `alpha_*^frac(C_{2k+1})=k` as a conditional target. Therefore no conclusion
  `alpha*(C7^3)<36` follows from the preview.
* **No general no-go:** there is no known counterexample to a sufficiently strong
  two-coordinate trace-norm inequality. The obstructions are:
  (i) the `C7^2 \boxtimes C7` split cannot beat 36;
  (ii) the `C7 \boxtimes C7^2` split needs the unknown strict fractional bound
  `alpha_*^frac(C7^2) < 72/7`;
  (iii) same-shape constants need `c > 0.59118` times the `n^{k-2}/2^k` normalisation;
  (iv) naive power/product lifting contradicts `alpha(C7^3)=33`.

---

## 7. What the preview proves, leaves open, and hidden assumptions

### 7.1 Proof status

* The entire public record is a **4-page preview of 25 pages**; no proof, lemma
  statement, definition or equation is present. The author's claims of "formally
  verified in Lean 4" and "certified by reproducible scripts" cannot be checked:
  no Lean file, script, certificate or full PDF is linked (the public website repo
  contains only the HTML page and the 4-page preview; see
  [`source_status.md`](source_status.md)).
* Therefore every statement attributed to the preview here is a **claimed**
  result. In particular, the `alpha*(C7^2)=10` theorem and the trace-norm criterion
  are conditional on trusting the unavailable manuscript.
* At the time this note was finalized, `notes/proof_reconstruction.md` had not
  appeared, so no reconstructed form of the criterion was available to evaluate at
  `(7,3)`. If it appears, the arithmetic test is exactly §4.3/§6.2: compare its
  implied `alpha*(C7^3)` upper bound against `delta_3 = 0.517283269...`; the
  task-7 operator audit (`results/operator_inequalities.json`) likewise records
  `R_B,d_B,B`, the Lovasz slack and the halved-defect step as unavailable from the
  preview.

### 7.2 Hidden assumptions / common misreadings, numbered

* **H1 (hypothesis):** Theorem 1(c) is quantified over odd `n >= 6k`, `k >= 3`.
  `(n,k)=(7,3)` does not satisfy `n >= 6k`; for fixed `n=7` no `k>=3` is covered.
  It is not a theorem about `C7^k`.
* **H2 (hypotheses are load-bearing):** the formula is false outside `n >= 6k`
  (explicit counterexample `(n,k)=(5,4)`: RHS `24.625 < 25 = alpha(C5^4)`), and the
  square formula fails at `n=5` (`4 < 5 = alpha(C5^2)`). One cannot "just apply the
  formula anyway".
* **H3 (real deficit != integer improvement):** the theorem's deficit is real;
  `alpha*` is an integer. At `(7,3)` the floor is 36 and the deficit is 0.21, so
  the integer bound is still 36. The exact target is `Delta > 0.517283269...`.
* **H4 (the "single-coordinate fails" phrase):** not in the preview or accessible
  literature. Label: unverified observation. The preview's criterion Theorem 1(a)
  is claimed for all `k>=2`, odd `n>=5`; only the reported evaluations fail to cover
  `C7^3`.
* **H5 (wrong inequality direction for `alpha_*^frac`):** `alpha* <= alpha_*^frac`,
  so `alpha*(C7^2)=10` is a lower bound on `alpha_*^frac(C7^2)`, not an upper bound.
  Proposition 2 requires an upper bound on `alpha_*^frac(C7^2)`; the fractional
  value is unknown in the preview.
* **H6 (non-submultiplicativity):** `alpha*` cannot be powered/multiplied as an
  upper bound: `10^{3/2}=31.62 < 33 = alpha(C7^3)`, and `10*3=30<33`. Only the
  fractional clique-cover inequality of Proposition 2 is available.
* **H7 (the other product ordering is useless):** `chi_bar_f(C7^2)=49/4` and
  `alpha_*^frac(C7)>=3` force the RHS of that split `>=36.75`, so it can never
  certify `<36`.
* **H8 (adjacent quantum parameters do not bound `alpha*`):** the preview's
  Proposition 1 chains are
  `alpha_q <= alpha_p <= beta* <= alpha_*^frac <= theta` and
  `alpha_q <= alpha* <= alpha_*^frac <= theta`. They do not compare `alpha*` with
  `alpha_p` or `beta*`. (The preview's exact `beta*` evaluations are on odd-cycle
  **complements**: `beta*(complement of C_{2k+1}) = 2`, as is clear from the
  abstract's wording and from `2 < 1+1/cos(pi/(2k+1)) = theta(complement of
  C_{2k+1})`; the bars are lost in the PDF text extraction. In any case they are
  not alpha* bounds.)
  Hence values such as `NPA-(1+AB) <= 35.243079..35.245592`,
  `Tracial_NC(C7^3)=35.243657`, `alpha_p(C7^3)`, `Las_2` etc. are **not**
  upper bounds on `alpha*(C7^3)`. The only upper bound on `alpha*` in the preview
  is `alpha* <= alpha_*^frac <= theta`.
* **H9 (integer theorem vs fractional strengthening):** Theorem 1(b)'s RHS
  `(n^2-9)/4` is an integer; nothing in the preview says the proof is linear or
  extends to `alpha_*^frac`. Do not assume a fractional `C7^2` bound is proved.
* **H10 (asymptotic scope):** the higher-power theorem is a statement about large
  cycles relative to `k`; it does not give an asymptotic bound on `Theta*(C7)` or
  even on `alpha*(C7^k)` for fixed `n=7`. Even a hypothetical
  `alpha*(C7^3)<=35` would only be a one-shot finite-power improvement:
  `35^{1/3}=3.271066...`, still above the certified `Theta(C7)>=3.258840...` and
  not liftable to `Theta` without a new submultiplicative functional.
* **H11 (calibration):** the square theorem passes the `C7`/`C9` calibration
  (`10 = alpha(C7^2)`, `18 = alpha(C9^2)`); the higher-power formula fails at
  `(5,4)` outside its hypothesis. No over-kill of `C5`/`C7` is hidden inside the
  stated domain.

### 7.3 What the preview leaves open for `C7^3`

* `alpha*(C7^3) in {33,34,35,36}` remains open; the preview does not decide it.
* No strict improvement over the integer Lovász floor 36 is proved.
* The only new `C7`-relevant statement is the square `alpha*(C7^2)=10` (which was
  already numerically certified locally in Stage 13's POVM SDP).
* A fractional strengthening on the square, or an explicit evaluation of the
  (unpublished) criterion at `(7,3)`, is the missing input for a conditional
  `<36` proof.

---

## 8. Reproducible arithmetic

```python
import math
from decimal import Decimal, getcontext

th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print(th, th**2, th**3, th**4)
print(math.floor(th**3), th**3 - 36, (6/25)*7/8, th**3 - (6/25)*7/8)
print(8*(th**3 - 36)/7)                  # c* = 0.591180879067...
print((7/2)*th**2)                       # 38.5242049466...
print((49/4)*3)                          # 36.75
print(10**1.5, 35**(1/3), 36**(1/3))     # 31.6227766..., 3.271066..., 3.301927...

# high precision (60 digits): cos via Taylor with Decimal pi = 3.14159...
# theta_7 = 3.317667207394095392733208298072381371...
# theta_7^3 = 36.517283269183725247229510569721601548...
# rational isolation: f(t)=t^3+7t^2-49t+49; f(3.31766720739409)<0<f(3.31766720739410)
```

The exactness checks can be done with rational interval arithmetic from the cubic
`f(t)=t^3+7t^2-49t+49`; the only floating comparison needed for §3 is
`g(t_7)=0.101476269... < 5/49=0.102040816...`, with
`t_7 = tan^2(pi/14) = 0.0520950836...`.

---

## 9. Source links

* Mergen, *Entanglement-Assisted Zero-Error Capacity of Odd-Cycle Strong Products
  and State-Weighted Orthogonal Packings*, public page:
  <https://www.gokhanmergen.com/agentic-information-theory/papers/entanglement-assisted-zero-error-odd-cycles.html>
  (page says Verified Note Preprint, Dec 17 2026, updated Dec 19 2026, 3 review
  rounds; preview PDF is 5 pages = cover + first 4 of 25 pages).
* Preview copy: [`../sources/paper_preview.txt`](../sources/paper_preview.txt);
  page HTML: [`../sources/paper_page.html`](../sources/paper_page.html);
  source-availability audit: [`source_status.md`](source_status.md).
* Beigi, *Entanglement-assisted zero-error capacity is upper bounded by the
  Lovasz theta function*, arXiv:1002.2488, <https://arxiv.org/abs/1002.2488>
  (used only for `alpha* <= theta`).
* Li-Zuiddam, arXiv:1810.00744, <https://arxiv.org/abs/1810.00744>;
  Meiburg, arXiv:2403.10985, <https://arxiv.org/abs/2403.10985>
  (background context named by the lead; neither contains the trace-norm
  alternation criterion nor a `C7^3` bound).
* Local records: `RESULTS.md` row `d=3` (`alpha_c7_pow3 = 33`, pure-kernel Lean);
  `research/01_spectral_and_upper_atlas/c7_frontier_v2/THEORY_LEDGER.md`
  (`NPA-(1+AB)` `alpha_q(C7^3) in [33,35]`, real bracket `[35.243079,35.245592]`);
  `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md`
  (`Tracial_NC(C7^3)=35.243657`); Stage 13
  `research/02_discovery_stages/stage13/seminar/pos2_e1.md`
  (prior numerical `alpha*(C7^2)=10` certificate).
