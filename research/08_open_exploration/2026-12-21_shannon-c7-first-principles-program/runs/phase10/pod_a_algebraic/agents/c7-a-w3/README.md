# c7-a-w3 Phase 10 — entropy-gap / weak-TRMI independent nonlinear attack

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-98.
**Write scope:** `runs/phase10/pod_a_algebraic/agents/c7-a-w3/`.

**Verdict (one paragraph).** No proof of `H ≥ L_n+c n` (any c>0) or
`H ≥ (17/16)L_n` was obtained; no counterexample found. We derive a new exact
Gibbs-coupling structure and a genuinely nonlinear information-theoretic lower
bound: at any stationary (hence any global) minimizer the coupling
`q_{xy}=p_xp_yM_{xy}/m_n` has **both marginals equal to p**; consequently
\[
H(p)-L_n \;=\; H(Y|X)-n\Lambda_n\ln(1/s)
\;\ge\; \sum_x p_x\, h\!\left(\frac{p_x}{m_n}\right)-n\Lambda_n\ln(1/s),
\tag{CE}
\]
where `h(t)=−t ln t−(1−t)ln(1−t)` and the last term is built from the atom
`q_{x|x}=p_x/m_n` of the conditional law. At the tightest known candidate
(u1 hyperplane, n=3, uniform on a 49-point coset) the RHS equals **+0.11745586 -->
0** (actual gap `0.29403464`). This is a new nonlinear lower bound independent
of the prior linear/LP/PZ relaxations; making its RHS uniformly `≥c n>0` for all
global minimizers is an open sharper lemma. We also prove an obstruction for the
whole Rényi-monotonicity family: all α-Rényi entropy bounds from the marginals
of q are `≤L_n` (no positive gap) and the α→∞ limit only gives the known
max-atom bound `max_x p_x≤m_n`.

---

## 0. Definitions / known state

`W_s=I+sA(C7)`, `s∈[u1,3/5]`, `u1=1/(2cos(π/7))=.5549581320873712`,
`θ=7/(1+2u1)`. `M=W_s^{⊗n}`, `m=m_n(s)=min_{p∈Δ_n}p^T M p`,
`L_n=−ln m`, `H(p)=−Σp ln p`, `q_{xy}=p_xp_yM_{xy}/m`,
`a(x,y)=#{i:x_i~y_i}`, `Λ_n=E_q[a]/n`, `I_q=L_n−nΛ_n ln(1/s)`,
`q_x=||p||²/m`, `H2=−ln||p||²=L_n+ln(1/q_x)`.
Known: `G_p`-/entropy-gap target `H−L_n≥c n`; `H≥(17/16)L_n` implies
`TRMI(1/16)` (conditional `Θ≤3.3141480544<θ`); any c>0 implies some positive
TRMI (`Θ<θ` conditional). Prior linear/LP/PZ/two-moment relaxations are
insufficient (Phase 9/10 reports).

---

## 1. New exact structure: Gibbs coupling marginals and conditional entropy

**Proposition 1 (marginals = p).** Let `p` be a first-order (KKT) minimizer of
`p^T M p` over `Δ_n`, so `(Mp)_x≥m` for all x and equality on `supp(p)`
(holding for every global minimizer). Then the `x`-marginal of `q` is
`Q_x=p_x(Mp)_x/m=p_x`. Symmetry of `M` gives the same for the `y`-marginal.
Hence `q` is a coupling of `p` with itself, `I_q=2H(p)−H(q)`, and
`H(q)=H(p)+H(Y|X)`.

**Proposition 2 (identity).**
\[
H(p)-L_n \;=\; H(Y|X)-n\Lambda_n\ln(1/s).
\tag{1}
\]
*Proof.* `I_q=Σq ln(q/(p⊗p))=E_q ln M−ln m=nΛ_n ln s+L_n`, and
`I_q=2H(p)−H(q)=H(p)−H(Y|X)`. Rearranging gives (1). ∎

**Proposition 3 (conditional-entropy lower bound (CE)).** Since `M_xx=1`, the
conditional law `Y|X=x` (total mass `p_x`) has atom `y=x` of mass `p_x²/m`, i.e.
normalized atom probability `t_x=p_x/m`. A probability distribution with an atom
of mass `t` has entropy `≥h(t)` (minimum attained when all remaining mass is on
one atom). Averaging with weights `p_x`:
\[
H(Y|X)\ge\sum_x p_x h(p_x/m_n).
\tag{2}
\]
Combining (1)-(2) gives (CE). ∎

*(CE) is genuinely nonlinear and uses the off-diagonal/diagonal structure and
the marginals identity; it is not implied by the linear/cap/PZ inequalities.*

---

## 2. Exact check at the tightest known candidate (u1 hyperplane n=3)

`n=3, s=u1`, hyperplane `H={x∈Z7³: x0+2x1+3x2=0 mod 7}` (49 points),
`p_x=1/49` on H. Verified numerically (values algebraic; script below):
`m=0.027384293421517533=θ^{-3}` (deviation 7e−18), `L=3.5977856627401743`,
`H=ln49=3.8918202981106265`, `H−L=0.29403463537045216`,
`c=(H−L)/3=0.09801154512348405` (tightest known).
Coupling check: `max_x|Σ_y q_{xy}−p_x|=6.9e−18`;
`Λ=0.25474932103706677`, `I_q=3.147748615734457`,
`nΛln(1/s)=0.45003704700571734`, `H(Y|X)=0.7440716823761699`, identity (1)
holds to `4.4e−16`. Under q: `P(a=0)=0.745250678962933`,
`P(a=1)=P(a=2)=0`, `P(a=3)=0.2547493210370667`; `max p_x/m=0.74525067896`.

New bound (CE):
`Σ_x p_x h(p_x/m)=0.5674929087497668`,
`(CE) RHS=0.5674929087497668−0.45003704700571734=+0.11745586174404943`.
So the new inequality gives a **strictly positive nonlinear lower bound
`+0.11745586`** on the gap at the tightest candidate (actual gap `0.29403464`).
It does not yet prove a uniform `c>0`: `max_x p_x≤m` (from Rényi-∞ below) alone
allows `p` concentrated at `p_x=m` where `h(p_x/m)=h(1)=0`; one needs a lower
bound on `Σ p_x h(p_x/m)` from the global minimizer structure.

---

## 3. Rényi/Hölder family: rigorous obstruction (no positive gap)

For every `α>1`, monotonicity of Rényi entropy under marginals (`H_α(q)≥H_α(p)`,
since `q` has marginals `p`) gives
\[
\sum_x p_x^\alpha \;\le\; \frac{m_n(s)^\alpha}{m_n(s^\alpha)},
\tag{3}
\]
because `M_{xy}^\alpha=(W_{s^\alpha}^{⊗n})_{xy}` and
`Σp_x^\alpha p_y^\alpha M_{xy}^\alpha = (p^{∘α})^T W_{s^\alpha}^{⊗n}p^{∘α}
\ge (\sum p^\alpha)^2 m_n(s^\alpha)`.
Hence `H(p)≥H_α(p)≥B_α:=[α ln m_n(s)−ln m_n(s^\alpha)]/(1−α)`.
Since `s^\alpha≤s` and `s↦m_n(s)` is nondecreasing (entries nonnegative
polynomials in s), `m_n(s^\alpha)≤m_n(s)`, which gives `B_α≤L_n=−ln m_n(s)`.
For `0<α<1` the same computation gives the reverse inequality
`Σp^\alpha≥m^\alpha/m_n(s^\alpha)` and again `B_α≤L_n`. Thus:
* the entire Rényi-monotonicity family yields only bounds **≤L_n** (no positive
  entropy gap);
* `α=2` gives `||p||²≤m_n(s)^2/m_n(s^2)`, trivial for collision because
  `m_n(s)/m_n(s^2)≥1`;
* `α→∞` gives `max_x p_x≤m_n(s)` (a rigorous max-atom bound; at the hyperplane
  `1/49=0.020408<m=0.027384` matches the prior max-atom LP values at n=2,3).

Thus Hölder/Rényi interpolation alone cannot prove any positive linear gap.
Likewise the PZ/two-moment bounds require an unproved second-moment upper bound.

---

## 4. Other attempted mechanisms (status)

* **KKT/global minimality:** Proposition 1 uses only first-order stationarity
  (true for global minimizers). Global minimality also gives
  `r^TMr≥m` for all `r∈Δ`; choosing product/marginal states did not yield a new
  entropy lower bound (product-state energy `∏p_i^TWp_i≥m`, with
  `p_i^TWp_i≥m_1`, gives no lower bound on H).
* **Second-moment / derivative identity:**
  `Var_q(a)=D_s² ln m_n(s)` (coefficient positivity of fixed-p polynomials) and
  PZ `q_x≤Var/(Var+μ²)`; no new upper bound on `E[a²]`/`Var` beyond trivial
  `E2≤nμ` obtained. The new (CE) identity does not require `Var`.
* **Copositivity / tensor-product / Brascamp–Lieb:** no new valid inequality
  beyond (CE); PZ/two-moment remain unproved; no counterexample.
* **Counterexample search:** all known candidates satisfy the gap; the new (CE)
  RHS is positive at the tightest candidate (hyperplane); no `c≤0` global
  minimizer found (consistent with Phase 9/10 findings).

---

## 5. Missing lemma and verdict

**Missing lemma (new sharp form).** Prove
\[
\sum_x p_x\,h(p_x/m_n(s))\;\ge\; n\Lambda_n\ln(1/s)+c\,n
\qquad (c>0)
\]
for all window global minimizers (equivalently, prove `H(Y|X)≥nΛln(1/s)+cn`).
This would prove the entropy gap via (CE). A weaker sufficient target remains
`H≥(17/16)L_n` or the PZ/two-moment lemma. No counterexample or proof of these
was obtained.

| item | status |
|---|---|
| `q` marginals = p at any stationary minimizer | **proved** (Prop. 1) |
| identity `H−L=H(Y|X)−nΛln(1/s)` | **proved** (Prop. 2) |
| new nonlinear bound `H−L≥Σ p h(p/m)−nΛln(1/s)` | **proved** (Prop. 3) |
| (CE) RHS at u1 hyperplane n=3 | **+0.11745586 >0** (computer-assisted, exact check identity to 4e−16) |
| uniform `c>0` / `H≥(17/16)L_n` | **open**, no proof, no counterexample |
| Rényi-α bounds give positive gap | **false** (proved all `≤L_n`) |
| `max_x p_x≤m_n` from α→∞ | **proved** (also known max-atom bound) |
| PZ/two-moment second-moment lemma | open |

---

## 6. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase10_entropy_attack.py
```

Artifacts: `outputs/phase10_entropy_attack.json` (+ `.run.log`).
Floating-point values are verified to ~1e−15; no finite-level/conjectural value
is claimed as an unconditional Θ bound. Any c>0 in the entropy gap gives only
the conditional TRMI/Θ route as recorded in the program state.
