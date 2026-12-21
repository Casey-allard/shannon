# c7-a-w3 Phase 11 — uniform positivity of the CE bound: obstruction and collision reduction

**Worker:** `c7-a-w3` (Pod A, algebraic); parent `c7-pod-a`; tree-6be26c8968d658d3; task-102.
**Write scope:** `runs/phase11/pod_a_algebraic/agents/c7-a-w3/`.
**Scope:** attack uniform positivity of the Phase-10 conditional-entropy bound
(CE) and/or prove any positive linear entropy gap `H≥L_n+c n`.

**Verdict (one paragraph).** The Phase-10 bound (CE) is **not uniformly positive**:
we give explicit global minimizers where its right-hand side is negative —
the **uniform distribution** at `s=u1` for `n≥2`. At `u1`, `P_n=ker R_n∩Δ`
(Fourier vanish on `B^n\{0}`, `B={0,±1,±2}`) is exactly the set of global
minimizers (all have `M p=m_n·1`, `m_n=θ^{-n}`), and uniform lies in `P_n`; at
`n=2`, CE RHS `=-0.0868324511`, at `n=3` `=-0.5902503553` (both actual gaps
`=1.4932965`, `2.2399448 >0`). The failure is because the binary-atom bound
`h(p_x/m_n)` is weak when `p_x/m_n` is small. We also show the conditional
Rényi-2 row bound reduces to (and is not stronger than) the H2/collision bound,
and that the entropy-gap target reduces to an **exponential collision bound**
`q_x=||p||²/m_n ≤ e^{-c n}` for any `c>0` (since `H≥H2=L_n+ln(1/q_x)`).
No proof of any positive `c`, no proof of `H≥(17/16)L_n`, and no counterexample
to `H≥L_n+c n` was found. The missing lemma is now isolated as: prove
`q_x=||p||²/m_n(s)≤e^{-c n}` for some `c>0` on all window global minimizers
(or prove `H≥L_n+c n` directly by a new mechanism).

---

## 0. Known setup

`W_s=I+sA(C7)`, `M=W_s^{⊗n}`, `m=m_n(s)`, `L_n=−ln m`, `H(p)=−Σp ln p`,
`q_{xy}=p_xp_yM_{xy}/m`, `a=#adjacent coords`, `Λ_n=E_q[a]/n`,
`I_q=L_n−nΛ_n ln(1/s)`, `q_x=||p||²/m`, `H2=−ln||p||²`.
Targets: `H≥L_n+c n` (any c>0), or `H≥(17/16)L_n`; CE from Phase 10:
`H−L_n ≥ Σ_x p_x h(p_x/m_n)−nΛ_n ln(1/s)` with `h` binary entropy
(valid because `q` has marginals `p` and conditional atom `p_x/m_n`), and
`H−L_n=H(Y|X)−nΛ_n ln(1/s)`.

---

## 1. CE is not uniformly positive: explicit global minimizer counterexamples

At `s=u1=1/(2cos(π/7))=.5549581320873712`, `W_{u1}` has kernel frequencies
`±3`; `P_n={p≥0:Σp=1,\hat p(ξ)=0 ∀ξ∈B^n\{0}}` with `B={0,±1,±2}` is the
polytope of minimizers, and every `p∈P_n` satisfies
`M p=m_n 1` with `m_n=θ^{-n}`, `θ=7/(1+2u1)=3.3176672073940954`.
The uniform distribution `p_x=1/7^n` has Fourier support `{0}⊂B^n`, so it lies
in `P_n` and is a **global minimizer** for every n.

Exact/numerical evaluation (`scripts/phase11_ce_obstruction.py`,
`outputs/phase11_obstruction.json`; row-sum check `~1e-17`):

| minimizer | n | m | L | H | gap H−L | Λ | Σp h(p/m) | nΛln(1/s) | **CE RHS** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 1 | .30141661 | 1.1992619 | 1.9459101 | .7466483 | .526048 | .6917896 | .3097697 | **+.3820199** |
| uniform | 2 | .09085197 | 2.3985238 | 3.8918203 | 1.4932965 | .526048 | .5327070 | .6195395 | **−.0868325** |
| uniform | 3 | .02738429 | 3.5977857 | 5.8377304 | 2.2399448 | .526048 | .3390588 | .9293092 | **−.5902504** |
| hyperplane H | 3 | .02738429 | 3.5977857 | 3.8918203 | .2940346 | .254749 | .5674929 | .4500370 | **+.1174559** |

Hyperplane H is `{x∈Z7³: x0+2x1+3x2=0}` uniform (tightest known c=.0980115).
**Conclusion:** CE RHS can be negative at genuine global minimizers (uniform,
n≥2), so uniform positivity of CE is false and CE alone cannot prove any c>0.
The bound is still positive at the hyperplane, but not a universal certificate.

---

## 2. Collision/H2 reduction and a Rényi-2 row bound

**H2 bound.** `H(p)≥H2(p)=−ln||p||²=L_n+ln(1/q_x)` gives
\[
H(p)-L_n \ge \ln(1/q_x).
\tag{H2}
\]
At the uniform minimizer `q_x=(θ/7)^n` (n=2: .2246309, bound ln(1/q_x)
=1.4932965=actual gap; n=3: .1064644, bound 2.2399448=actual gap); at the
hyperplane `q_x=.74525068`, bound `.29403464` = actual gap (uniform
distribution on its support ⇒ H=H2). Hence **any exponential collision decay
`q_x≤e^{-c n}` (c>0) proves the entropy gap `H≥L_n+c n`**, and this bound is
stronger than CE at the uniform minimizers.

**Conditional Rényi-2 row bound (R2), and why it does not improve H2.** Since
`H(Y|X=x)≥−ln Σ_y p_{y|x}²`, averaging and Jensen give
\[
H(Y|X)\ge-\ln\frac{B}{m^2},\qquad
B=\sum_{x,y}p_xp_y^2M_{xy}^2=\sum_y p_y^2(M_{s^2}^{⊗n}p)_y,
\]
because entrywise `M_{xy}^2=(W_{s^2}^{⊗n})_{xy}`. At a minimizer
`(M_s p)_y=m` on `supp(p)` and `M_{s^2}≤M_s` entrywise, so
`B≤m||p||²`; hence `−ln(B/m²)≥ln(1/q_x)`, and the resulting gap bound
`−ln(B/m²)−nΛ_n ln(1/s) ≤ ln(1/q_x)−nΛ_n ln(1/s) ≤ ln(1/q_x)`.
Numerically: uniform n3 R2 gap 2.1108 < H2 gap 2.2399; hyperplane R2 gap .08125
< H2 gap .29403. Thus R2 is dominated by (H2) and gives no new route.

---

## 3. Other mechanisms / status

* **Rényi-α family (Phase 10)** remains only `≤L_n`; `α→∞` gives `max p_x≤m_n`,
  which implies `q_x=||p||²/m≤max p/m≤1` only, no decay.
* **Max-atom support/weights:** at `u1`, `p_x≤m_n` and `Σp=1` alone allow
  `q_x→1` (fill `1/m_n` atoms at max); no uniform c. Need global minimizer
  structure (Fourier/KKT) beyond atom bounds.
* **KKT/product/conditional entropy:** identity `H−L=H(Y|X)−nΛln(1/s)` is
  exact; proving `H(Y|X)≥nΛln(1/s)+c n` is equivalent. CE's binary lower bound
  on `H(Y|X)` fails on uniform; an improved row-entropy bound must use the full
  compatible-y distribution, not just the diagonal atom.
* **Copositivity/global minimality:** no new valid inequality beyond identities
  above; no counterexample to `H≥L_n+c n` found (all known candidates positive).
* No proof of any `c>0` or of `H≥(17/16)L_n`; `q_x≤e^{-c n}` is open.

---

## 4. Missing lemma / verdict

**Sharpened missing lemma (collision form).** Prove there exists `c>0` such that
for all `n≥1`, `s∈[u1,3/5]` and all global minimizers `p`,
\[
q_x=\frac{\|p\|_2^2}{m_n(s)}\le e^{-c n}
\quad\text{(or directly }H(p)\ge L_n+c n\text{).}
\]
Any such c gives TRMI(β=c/lnθ)>0 and the conditional `Θ(C7)<θ` route.
`H≥(17/16)L_n` (q_x≤m_n^{1/16}) is a stronger unproved target.

| item | status |
|---|---|
| CE uniformly positive on all global minimizers | **FALSE** — uniform minimizers at u1 n=2,3 give negative CE RHS (−.0868, −.5903) |
| hyperplane n=3 CE RHS | +.1174559 >0 |
| `H≥H2` ⇒ gap≥ln(1/q_x) | **proved** |
| positive c via any collision decay `q_x≤e^{-c n}` | sufficient; open |
| conditional Rényi-2 row bound R2 | derived; dominated by H2 (no improvement) |
| `H≥L_n+c n` any c>0 / `H≥(17/16)L_n` | **open**; no proof, no counterexample |

---

## 5. Reproduce / artifacts

```
cd scripts
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase11_ce_obstruction.py
```

Artifacts: `outputs/phase11_obstruction.json` (+ `.run.log`).
Floating-point validation to ~1e−16; no finite-level/conjectural value is
claimed as an unconditional Θ bound.
