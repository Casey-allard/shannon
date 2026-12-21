# Pod L — BLOCKER: the single missing lemma and the exact gap

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-48`.
**Status:** the formalism is proved; **the θ-tight block-system existence lemma
is open**. No finite code presented here is a capacity proof. All six members
delivered (lead + `c7-l-w1` … `c7-l-w5`); see `LEDGER.md`, `POD_REPORT.md`,
and `members/<name>/`.

---

## 1. The one missing lemma

> **Lemma L★ (θ-tight block system).**
> There exist an integer `m ≥ 1` and a width-`m` block system
> `A = (A_1,…,A_s)` of pairwise disjoint independent sets in `C7^m` such that
> ```
> R_m(A) := sup_{N≥1} ( max_{W indep. in H_A^⊠N}
>            Σ_{w∈W} ∏_{j=1}^N |A_{w_j}| )^{1/(mN)}  =  θ(C7).
> ```
> Equivalently (the **sequence form**): there exist `m,A` and independent sets
> `W_N ⊂ [s]^N` (`N→∞`) with
> ```
> ( Σ_{w∈W_N} ∏_j |A_{w_j}| )^{1/(mN)}  ≥  θ − o(1).
> ```

Here `H_A` is the looped conflict graph of `A`: `a ~_A b` iff `A_a` is **not**
separated from `A_b` (some `x∈A_a, y∈A_b` have `x~y`); `W` independent in the
strong product means any two distinct words have a coordinate `j` with
`A_{w_j} ⊥ A_{w'_j}`. `R_m(A) ≤ Θ(C7)` always. The missing direction is
`R_m(A) ≥ θ` for some finite `A` (or a sequence).

**Why this is exactly the missing bit for the equality architecture.**
1. *Universality:* every code in `C7^⊠n` is a singleton block system
   (`m=1, A_a={a}`); conversely every `C_W(A)` is a code in `C7^⊠(mN)`
   (Lemma 1.3). Hence `sup_{m,A} R_m(A) = Θ(C7)`.
2. *Renormalization closure:* iterating versioned substitution / union-of-
   products re-encodings inside a base block system `A_0` yields a new block
   system `B` with `R_{mN}(B) ≤ R_m(A_0)` (Lemma 2.1). So a recursive
   "row-dependent tower" cannot increase the rate beyond its base block
   system; reaching `θ` requires a base that is already θ-tight (or base
   widths growing to infinity with new blocks at each scale).
3. *Finite-size non-attainment:* `θ^d ∉ Q` for all `d` (Lemma 3.4), so
   `R_m(A)=θ` is necessarily an asymptotic statement (no finite `M` works).

**Single-lemma decomposition (what a proof of L★ must supply).**
Find a finite alphabet of disjoint block codes `A_1,…,A_s ⊂ Z7^m` and a
sequence of independent sets `W_N` of the looped strong-product conflict
graph `H_A^⊠N` whose weights `∏|A_{w_j}|` achieve the θ ceiling. The hard part
is **simultaneous separation + large weight**: larger block codes leave less
separation room between them. (Two equivalent analytic reformulations appear
in §5.)

---

## 2. What has been proved that constrains any solution

| fact | statement | evidence |
|---|---|---|
| P1 | `|A_a| ≤ α_m ≤ floor(θ^m) < θ^m`; no `s=1` system is θ-tight | OBJECT Lemma 3.1 |
| P2 | for any two versions with `A_a ⊥ A_b`: `w_a+w_b ≤ α_m < θ^m`; any separated clique in the separation graph has total weight `≤α_m` | OBJECT §3 |
| P3 | if all distinct versions are pairwise separated, `H_A^⊠N` is edgeless and `R_m(A)=(Σw_a)^{1/m}≤α_m^{1/m}<θ` | OBJECT B5 |
| P4 | renormalization monotonicity `R_{mN}(B) ≤ R_m(A)` for `B` built from `A`-rows | OBJECT Lemma 2.1 |
| P5 | `θ` has a Galois conjugate in `(−12,−11)` (`≈−11.591793886`), so `θ` is not a Perron number and not the spectral radius of any nonnegative integer/rational matrix | OBJECT Prop 3.3; w3 `theta_exact.json` |
| P6 | `θ^d∉Q` for all `d`; exact `floor(θ^d)`, `d≤10`: `3,11,36,121,401,1333,4424,14677,48696,161557` | w3 Theorem 1.1; w4 `theta_exact_brackets.*` |
| P7 | weighted-theta screen `R_m(A) ≤ θ_w(H_A)^{1/m}` and unconditionally `R_m(A) ≤ θ` | OBJECT B7 |
| P8 | `R_1(Z5)=√5=θ(C5)` attained at `N=2` by the pentagon code; one-shot gives only 2 | OBJECT B2; w4 `exact_small_powers.*` |
| P9 | row-multiplicity ceiling (Lemma 2.2): with version sizes `≤ρ^m`, `rate ≤ ρ·|W|^{1/(mN)}`; to reach `θ` needs `|W| ≥ (θ/ρ)^{mN}` rows | w1 `rate_ceiling.txt`; w4 `break_even_rate.*` |
| P10 | exact theta defect identity (★): for every independent `S⊂Z7^n`, `(1/7^n)Σ_{a∈B_0\{0}} μ̂_n(a)|1̂_S(a)|² = |S|(θ^n−|S|)`, with `(θ/α)(θ/7)^{n−1}δ_n ≤ φ_n(S) ≤ (θ/β)^n δ_n` | w3 Theorem 3.1 (`dual_structure_theorem.*`) |
| P11 | exact calibration: `α_1=3`, `α_2=10` (two exhaustive bitset algorithms + HiGHS), `α_3≥33` explicit witness (upper `≤33` from prior pure-kernel Lean/Baumert); C5 control exact | w4; lead `lead_analysis.json` |
| P12 | Delsarte LP over signed-permutation orbits equals `θ(C7)^n` for `n≤5` (and by reduction all `n`); strict gap LP>α at tested n; C5 LP tight at `n=2` | w5 `lp_delsarte.json`, `delsarte_support.*` |
| P13 | row-dependent paper numbers: switch prices `18.874600933, 15.878019254, 13.653242003, 11.988526214` (`k=3..6`) match printed 6-dp values; closure/min-cut equivalence 40/40; weight rule (2) validated exhaustively on toys (306,936 row pairs, 0 mismatches) | w1 `mincut_closure.txt`; w4 `break_even_rate.*`, `weight_rule_toys.*` |

---

## 3. What has been tried and where each route is stuck

1. **Iterate the row-dependent substitution (preprint §§2–5).**
   The preprint's switches improve a fixed layout from rate
   `3.2588407955…` to `3.258840854198…` (≈ `10^{−8}`). In our notation this
   changes the version weights in a finite block system at width 700 (or at
   token widths). By P4 its closure rate is `R_m(A_layout)`. **Row-budget
   ceiling (P9):** for the paper layout `L=700`, at most `22001` rows and
   `ρ_side=3.258588288…` the ceiling is `3.305468184792<θ`; with the rigorous
   ordinary-tuple DP bound `ρ=3.261376999895` the ceiling is
   `3.308297016604<θ`; the threshold block rate is
   `ρ_θ=3.270614297688…`. Reaching `θ` needs `N_min=289955` rows
   (`13.18×` actual) from `ρ_side`, or `N_min=338630` from `367^{1/5}`;
   iterated scaled layout (`k=140`) needs `N_min=309192` (or gives ceilings
   `3.305075<θ` from `R_0`, `3.259176<θ` from actual rate). **Stuck at:**
   no base block system with `R_m≈θ`; any positive recursion needs an
   exponential number of pairwise-separated rows per level, which is
   equivalent to a strong-power independent set at rate near θ.
2. **Gao / BPZ / Tandon recursive compositions.**
   Finite block systems at widths `5,6,10,…` with few versions; exact prior
   audits give rates below baseline (`Gao d200 3.258789`, `Tandon d500
   3.2588326`, …). **Stuck at:** same missing base; P3/P7/P9–P13 leave none.
3. **Pure products / one-shot codes / one-version towers.**
   Rate `≤ max_d M_d^{1/d} < 3.2589`; P1.
4. **Arithmetic `F_7`-linear / dissociated codes** — worker `c7-l-w2`.
   `D_7(m)` = max size of a dissociated set in `F_7^m`; `L_n = n − min{m:
   D_7(m)≥n}`; `Θ(C7) ≥ 7^{L_n/n}`. Exact: `D_7(1)=2, D_7(2)=5, D_7(3)=7,
   D_7(4)=10, D_7(6)=15, D_7(8)=20`. Proved all-`m`:
   `floor(5m/2) ≤ D_7(m) ≤ floor(2.606193906…·m)` (lower by direct sums of
   the 5-block; upper by Lovász theta). Hence
   `3.214095849… = 7^{3/5} ≤ 7^{R_lin} ≤ θ`, `R_lin = limsup L_n/n`.
   Explicit `n=5` linear `[5,3]` code size 343 verified; cyclic/power
   subfamily exhaustively fails for `(m,n)=(2,5),(4,10),(5,12),(5,13)`.
   **Conjecture C:** `D_7(m)=floor(5m/2)` ⇒ `R_lin=3/5`, linear route strictly
   below θ. First open case `D_7(5)∈{12,13}`; if 13 exists, `C7^13` gets a
   linear `7^8` code of rate `7^{8/13}=3.311771…`. **Stuck at:** no proof
   of `D_7(m)/m→2.606193906…` or of an upper bound `≤2.5m+o(m)`; theta is
   the only all-`m` cap above 2.5.
5. **Homomorphism / gauge / quotient / Delsarte** — worker `c7-l-w5`.
   Homomorphism monotonicity `G→H ⇒ Θ(G)≤Θ(H)` is **false** (`C5→C3`,
   `K2→C5`); valid laws (subgraph, surjective pullback, strong product)
   only lift codes already inside `C7^{dm}` or evaluate bounds at `C7`.
   Delsarte LP equals `θ^n` at `n≤5` and is strictly above α; complementary
   slackness forces fractional orbit support, no integral design.
   Appendix-A rounding reproduced exactly (362-code, MIS 362); phase
   averaging gives at most `3.225373`. Gauge-invariant codes: max
   translation-invariant 105 at `d=4`; signed-permutation/sign-flip invariant
   optimum `3^d` (rate 3); small quotient lifts ≤ finite α. **Stuck at:** no
   all-`N,d` rounding theorem; Delsarte is exactly θ; gauge sectors below.
6. **Structural equality / theta dual** — worker `c7-l-w3`.
   Exact `θ` algebra; unique optimal primal/dual at `n=1`; explicit optimal
   dual `M_n` for all `n`; defect identity (★) with bounds (★bounds).
   Equality `Θ=θ` requires `δ_n→0` **and** `φ_n→0`; the exact missing
   analytic lemma is a **uniform Fourier-defect / Booleanity gap** on near-
   extremal independent sets (equivalently a uniform `Φ_d≤c<1` on the theta
   face polytope). Per-layout mechanism LP dual: exact finite model; Layout B
   already has `U=17.5>θ^2=11.0069` (plain conflict LP too weak); missing
   uniform all-`n` dual potential `≤(θ−ε)^d` on growing layouts. **Stuck at:**
   no proof of the uniform gap; finite-level defect is strict but vanishes
   potentially as `δ_n→0`.
7. **A finite-state integer tower.** Ruled out by P5 for any transfer-matrix
   encoding with nonnegative integer/rational coefficients. Not ruled out:
   growing-state / nonlinear / real-weight towers (the intended home of L★).
8. **Exact calibration lab** — worker `c7-l-w4`. Verified small powers,
   weight rule/Lemma 2.1 toys, exact price tables, exact row thresholds.
   No counterexample or new record; limits: real ancillary certificate data
   absent repo-wide, `α_3` upper bound cited only.

---

## 4. The exact numeric gap (for any candidate)

- `θ − B = 0.0588264526…`; `θ/B = 1.01805134`.
- At `d=700`, the best known code has `M / θ^{700} ≈ 3.64·10^{−6}`
  (log₂ deficit `≈ 18.1` bits); `θ^{700}/M ≈ 274642.4`.
- At `d=10`: `α_{10} ≥ 134753 < floor(θ^{10}) = 161557` (deficit 26794).
- Record efficiencies `M_d/θ^d` for `d=1..10`:
  `0.90425, 0.90852, 0.90368, 0.89144, 0.91307, 0.83989, 0.83315, 0.82730,
  0.81427, 0.83408`; none exceeds `0.9131`.
- Row-budget gap: threshold block rate for the paper layout is
  `ρ_θ=3.270614297688`; best available block rates are `3.258588288` /
  `3.261376999895`; required row counts `289955` vs actual `22001`.

---

## 5. Equivalent analytic reformulations / next missing sub-lemmas

**(a) Fourier-defect / Booleanity gap (w3).** For `S` independent in `C7^⊠n`
define `δ_n=1−|S|/θ^n`, `φ_n(S)=Σ_{a∈B_0\{0}}|1̂_S(a)|²/(7^n|S|)`. By (★bounds)
`φ_n(S) ≥ (θ/α)(θ/7)^{n−1}δ_n`. Equality `Θ=θ` forces `δ_n→0` hence
`φ_n→0`. A proof of `Θ<θ` would follow from
`inf{φ_n(S): S indep., |S|≥(1−ε)θ^n} ≥ c(ε)>0` with `c` not decaying faster
than `(θ/α)^n` (the open uniform gap). Conversely, constructing independent
sets with `δ_n→0` and `φ_n→0` (fast enough) would prove `Θ=θ`.

**(b) Uniform dual potential (w3).** For all layouts in a growing class with
length `d(L)→∞`, find a feasible LP dual `(y^L, μ^L)` of the row-dependent
0-1 program with objective `≤(θ−ε)^{d(L)}`. Per-layout duals exist by LP
duality; uniformity is the missing all-`n` statement (equivalent to a new
multiplicative upper-bound functional).

**(c) Linear density threshold (w2).** Prove `D_7(m)/m→2.606193906…` from
below (would give `Θ=θ` through linear codes `7^{L_n}`) or prove
`D_7(m)≤(5/2+o(1))m` (would make Conjecture C true and the linear route
strictly below θ). First open finite case: `D_7(5) ∈ {12,13}`.

**(d) Direct sub-lemmas for L★.**
1. Finite screen of small-width block systems (`m=2,3,4`): compute weighted
   theta `θ_w(H_A)` for block systems realized by actual disjoint code
   families; any candidate with `θ_w(H_A)^{1/m}<θ` is ruled out.
2. Characterize which weighted looped graphs `(H_A,w)` are realizable by
   disjoint independent sets in `C7^m` (P2 is only the first inequality).
3. Growing-state / nonlinear tower `A^{(k+1)}` at widths `m_{k+1}` not
   representable as re-encodings of `A^{(k)}` (so Lemma 2.1 does not apply),
   with `R_{m_k}(A^{(k)})→θ`. By P5 the recursion cannot be finite-state
   integer linear.

**Bottom line.** The single missing lemma is **L★ (θ-tight block system)**,
with equivalent forms (a)–(c). Proving any gives `Θ(C7) ≥ θ`, hence
`Θ(C7)=θ` by Lovász. Refuting L★ (for all `m,A`) is not by itself a proof of
`Θ(C7)<θ`; it only kills this architecture.
