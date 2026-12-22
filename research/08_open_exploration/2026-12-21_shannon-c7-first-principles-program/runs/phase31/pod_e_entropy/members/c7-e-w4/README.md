# c7-e-w4 — Phase 31: correct X-syndrome-averaged quotient evaluator; partial full-simplex search (no R2/Rφ≤0)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 31; same roster) |
| Target | H-periodic p_q on n9 best-R2 K; full 343-simplex optimization of R2/Rφ; correct X-syndrome averaging; seek ≤0 |
| Status | **No R2≤0 or Rφ≤0. Saved min remains the vertex value R2=.006290758767103943 / Rφ=.5164315747804009 (outer n9 Rφ min .429682791 is another plane).** Full-simplex dense Dirichlet/vertex-perturbation evaluations are all far above baseline: dense Dirichlet R2 3.94–6.09, Rφ 4.39–6.44; perturbations ε=.02–.5 R2 .152–3.378, Rφ .688–3.870. No completed SLSQP due cost; partial coverage only. **Correct evaluator averages over starting syndrome s∼q; the single-trie q(Kd)W/Z formula is only row s=0 and incorrectly makes uniform q equal the vertex baseline.** EOH out of scope; corridor unchanged. |

## 1. Correct quotient evaluator (important correction)

`H=K⊥`, cosets indexed by syndrome `t=Kx∈F7³`, `p_q(x)=q([x])/|H|`.
For x in coset s and compatible y=x+d (`d∈D9={0,±1}^9`), the syndrome is
`s+Kd` and **row weights at s are `q[s+Kd]W_d / Z_s`**, with
`Z_s=Σ_d q[s+Kd]W_d` depending on s. The conditional collision sequence
`C_i^{(s)}` depends on s; `R2/Rφ` average over s with weight `q[s]`:
`R2=Σ_s q[s]Σ_i E_s[−lnC_i]−target`,
`Rφ=Σ_s q[s]Σ_i E_s[φ(C_i)]−target`, `target=E[a]ln1/u`,
`E[a]=Σ_s q[s] (Σ_d q[s+Kd]W_d wt(d)/Z_s)`.
The earlier single-trie formula `q[Kd]W_d/Z` is only the row s=0; it would
predict uniform q has the vertex baseline .00629, whereas uniform p on
F7^9 must give R2=9×.7035994=6.332394697 (our evaluator gives
`R2=6.332394697064742`, `Rφ=6.659396019626041`, `E[a]=4.7344278762`, target
2.787927536). This agrees with lead/w3 correction (`Z0=2.41597735` constant
for this D9? the evaluator computes Z_s directly). `scripts/01_quotient_opt.py`.

## 2. Vertex and known-value verification

For `q=δ_s`, only coset s+H is occupied; row s has d∈H∩D9 (Kd=0), the chain
is the uniform-H chain, independent of s. Evaluated 10 representative
vertices s=0..7,49,342: all give **R2=.006290758767103943,
Rφ=.5164315747804009**, matching the n9 best-R2 uniform-H baseline
(R_J −.020822570, R_full .003175785). Note global n9 Rφ min `.429682791149`
belongs to another plane; at THIS K the vertex Rφ is `.516431575`.

## 3. Partial full-simplex optimization results (all above baseline)

Saved rows `outputs/quotient_results.json` (correct evaluator; total ~31 s):
| q family | R2 | Rφ |
|---|---:|---:|
| vertex δ_s (10 reps) | **.006290758767** | **.516431574780** |
| uniform q (uniform F7^9) | 6.332394697065 | 6.659396019626 |
| Dirichlet α=.1 (2 dense) | 4.04868, 3.93984 | 4.51031, 4.38743 |
| Dirichlet α=.3 (2 dense) | 5.03853, 5.16065 | 5.47103, 5.56840 |
| Dirichlet α=1 (2 dense) | 5.76692, 5.81358 | 6.14127, 6.18673 |
| Dirichlet α=3 (2 dense) | 6.09097, 6.07666 | 6.44445, 6.42568 |
| vertex ε=.02 dense perturbation | .151824509 | .687647208 |
| ε=.05 | .366517613 | .914227379 |
| ε=.1 | .726872519 | 1.262762922 |
| ε=.2 | 1.436583713 | 1.981725117 |
| ε=.5 | 3.378015225 | 3.869622628 |

No random dense or vertex-perturbed q lowered R2/Rφ below the vertex
baseline; all are far above. No R2≤0/Rφ≤0. Full SLSQP/projected-gradient
was not completed (evaluator cost ~2–3 s per dense q; vertices fast); this is
a partial independent full-simplex point evaluation, not an exhaustive proof.

## 4. Pairwise scan (w2; reported) and coverage

Lead/w2 reports all 342 pairwise coset mixtures optimized at vertices:
min R2 `.006290758767`, min Rφ `.516431574789` (at vertex endpoints), no
R2/Rφ≤0; max R2 `1.001204752` at g=(3,5,6), t=.5; max Rφ `1.361423108` at
g=(1,0,0), t=.5. Our w4 focus was dense/full-simplex perturbations; saved
coverage: 10 vertices + uniform + 8 dense Dirichlet +5 dense vertex
perturbations. No R2/Rφ counterexample; vertex baseline remains best sampled.
No unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_quotient_opt.py` → `outputs/quotient_results.json`,
  `outputs/quotient_opt.log`
Read-only inputs: n9 best K rows, prior briefs/values. Only this member dir
written; no pycache; no git.
