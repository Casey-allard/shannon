# R2 seat 7 (`lq-p4u-w07`) — Gap Lemma strip inequality (Round 2)

Pod 4 Upper Round 2 (`pod4_upper_r2`), task `R2-5` / shared `task-32`.
Writes only under `runs/round2/pod4_upper_round2/agents/lq-p4u-w07/`;
Round-1 artifacts read-only.

## Bottom line

- **Strip inequality `Tr V_{P_a} <= 3` / `S_a >= 1` is NOT proved in general
  and NO exact counterexample was found.** The honest status is open.
- **Exact strip reduction confirmed:** `S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}`,
  `D = sum_a S_a = 49 - 4m == 1 (mod 4)`, so `S_a >= 1` for every row-pair
  implies `D >= 7 => D >= 9`. At `m=11` the average strip mass is
  `(1/7) sum_a Tr V_{P_a} = 2m/7 = 22/7 = 3.142857 > 3`, so any `m=11`
  protocol must have at least one row-pair with `Tr V_{P_a} > 3`; equivalently
  proving `Tr V_{P_a} <= 3` for all `a` proves `alpha*(C7^2) <= 10`.
- **Proved conditional theorem (new in R2):** the strip inequality holds for
  every **commuting/diagonal** protocol (including all classical and direct-sum
  protocols). Proof below (R2-A).
- **Concrete sufficient lemma isolated (new in R2):** for uniform
  `H = I_d/d`, let `R_i^b = ran(A_i^{(a,b)} + A_i^{(a+1,b)})` be the message-`i`
  ranges on column `b` of the strip and `V_i = sum_b R_i^b`. Then
  `Tr V_P <= (1/d) sum_i dim V_i`. Hence the **subspace dimension inequality**
  `sum_i dim V_i <= 3d` for every `C7`-cyclic family of pairwise-orthogonal
  across different messages/adjacent columns would prove the strip inequality
  (and hence the Gap Lemma). This dimension inequality is **not proved**;
  Round-1/Round-2 numerical searches found no violation (`>3d`).
- **Refined indefinite-`R_Q` local inequalities** from Round 1 remain:
  L3 reverse Powers–Størmer `psi >= ||R||_1^2/(1+sqrt(t))^2 >= (1-sqrt(1-d))^2`,
  and L4 chain `u <= s <= (rho+u)/2 <= rho <= 1`, `t <= F <= sqrt(t)`,
  `F >= sum_i ||A_i||_2 >= sqrt(u)`, so `F^2 >= u`. No stronger general local
  inequality was proved in the short R2 window; the missing step is inherently
  global/multi-column.
- **Counterexample searches:** Round-2 `subspace_search.py` (d=3, m=4, n=7,
  12 random rank patterns) found no feasible `sum_i dim V_i > 3d`; all tested
  dense patterns were infeasible (loss floor ~14, expected for over-constrained
  random patterns). Round-1 w07/w08/w10 searches also found no strip-local
  `>3`. Only the exact `Tr V_P = 3` attainment is known (d=3).

## R2-A. Proved: strip inequality for commuting/diagonal protocols

Assume `H` and all `A_i^u` commute (simultaneously diagonal in an orthonormal
basis `{e_s}`). Write `H = sum_s lambda_s |e_s><e_s|`, `lambda_s >= 0`,
`sum_s lambda_s = TrH = 1`, and `a_i^u(s) = <e_s|A_i^u|e_s> >= 0`.
Then for each `s`: `sum_u a_i^u(s) = lambda_s`; and for `i != j`,
`a_i^u(s) a_j^v(s) = 0` whenever `u ≃ v`. Fix a row-pair strip `P_a` and a block
`s` with `lambda_s > 0`. For each message `i`, choose a column `b_i` with
`a_i^{(a,b_i)}(s)+a_i^{(a+1,b_i)}(s)>0` if any strip mass exists. Cross
orthogonality says two different messages cannot both have positive mass in the
same or adjacent columns (all rows of the strip have cyclic row distance <=1).
Thus the chosen columns `{b_i}` form an independent set in `C7`, so at most
`alpha(C7)=3` messages have positive strip mass. Each message's strip mass is
at most `lambda_s`. Therefore the block strip mass is `<= 3 lambda_s`. Summing
over `s` (including zero blocks) gives
`Tr V_{P_a} <= 3 sum_s lambda_s = 3 TrH = 3`. ∎

This covers every protocol whose effects are simultaneously diagonal, in
particular classical Hales protocols and direct sums of them. The general
noncommuting case is open.

## R2-B. Concrete sufficient lemma: range-subspace dimension bound

For uniform `H = I_d/d` (trace 1), fix a row-pair `P_a`. Put
`S_i^b := A_i^{(a,b)} + A_i^{(a+1,b)} >= 0` (strip effect of message `i` in
column `b`), `B_i := sum_b S_i^b <= H`, and `R_i^b := ran S_i^b`,
`V_i := sum_b R_i^b` (linear span). Protocol orthogonality gives
`R_i^b ⊥ R_j^{b'}` whenever `i != j` and `|b-b'|_cyc <= 1` (same or adjacent
columns; the two rows of a strip are always within cyclic row distance <=1).
Since `B_i <= H = I_d/d`, `B_i` has all eigenvalues `<= 1/d`, hence
`Tr B_i <= rank(B_i)/d <= dim(V_i)/d`. Therefore
`Tr V_{P_a} = sum_i Tr B_i <= (1/d) sum_i dim V_i`.
Consequently:

> **Sufficient Lemma (open).** If every assignment of subspaces
> `R_i^b <= C^d` (finite message set, `b in Z7`) satisfying
> `R_i^b ⊥ R_j^{b'}` for `i != j`, `|b-b'|_cyc <= 1`, obeys
> `sum_i dim(sum_b R_i^b) <= 3d`, then `Tr V_{P_a} <= 3` for uniform `H`, hence
> `D = sum_a S_a >= 9` and `alpha*(C7^2) <= 10`.

The corresponding statement for non-uniform `H` would need a weighted
subspace/rank inequality (no clean proof found). The isotropic Lemma was not
proved; numerically tested in `subspace_search.py` (see below).

## R2-C. Numerical/exact checks and artefacts

- `gap_strip_r2.py` — deterministic fast script (exact arithmetic, Hales n=7
  strip masses, d=3 exact attainment, commuting-protocol audit). Written for
  reproduction; under the lead's final round-2 freeze it was **not executed**
  after the freeze, so no R2 JSON from it is claimed as captured output. All
  exact values below were checked by hand and/or in Round-1 captured JSON
  (`runs/round1/.../lq-p4u-w07/outputs/gap_operator.json`, read-only).
- Hales `n=7` strip masses per row-pair (rows `{a,a+1}`, verified by direct
  column counts of `HALES7`): `[3, 3, 3, 3, 3, 2, 3]`, sum `=20=2m`.
  Hence `S_a = 7 - 2 Tr V_{P_a} = [1,1,1,1,1,3,1]`, `D = sum S_a = 9`.
- Exact strip-local attainment `Tr V_P = 3` (Round-1 d=3 construction):
  `H=I_3/3`, subspace dims `[2,1,2,1,1,1,1]`,
  `W0=span(e1,e2), W1=span(e3), W2=span(e1,e2), W3=span(e3),
  W4=span(e1), W5=span(e2), W6=span(e3)`, one message per column with effect
  `P_{W_b}/3`. Adjacent columns orthogonal; `Tr V_P = 9/3 = 3`. So any
  strip-local bound is `>=3`.
- `subspace_search.py`, `outputs/subspace_search_d3m4.log` — Round-2
  Riemannian search for multi-column subspace assignments on `C7` with
  `d=3, m=4`, 12 random rank patterns. Result: no feasible pattern,
  `best_ratio 0.0`, `found []`; logs show trials 0/5/10 infeasible with loss
  floor ~14. This is a numerical non-finding and does not prove the subspace
  dimension bound.
- Round-1 read-only support: `strip_search.py` (d=3..6 rank patterns, no
  feasible `sum r_b>3d`), `outputs/strip_search.log`, `strip_opt.py`
  (C5 nonconvex rank-1 search inconclusive, no >2), and `gap_operator.py`
  + `outputs/gap_operator.json` (local lemmas L0–L4, counterexamples, global
  sum rules, exact strip attainment).
- `strip_theta` context (Round-1 w10): `theta(strip)=theta(C7)=3.317667>3`,
  so theta-level arguments cannot give `Tr V_P<=3`; pairwise-trace LP gives
  only `7/2`. A proof must use the noncommutative operator structure beyond
  theta/traces.

## Falsifier / what remains

1. **Falsifier of strip inequality / sufficient lemma:** an explicit strip-local
   operator configuration with `Tr V_P > 3` (or a global protocol with
   `S_a < 1`), or a finite `C7`-cyclic subspace family with
   `sum_i dim V_i > 3d` (for uniform `H`). None found.
2. **Falsifier of Gap W1/W2:** an actual global `m=11` protocol on `C7^2`
   (`D=5`); this would automatically refute W2 since `psi <= d` gives
   `sum psi <= D=5`. No m=11 protocol constructed.
3. **Missing proof:** a global/multi-column operator inequality (or the
   subspace dimension lemma R2-B, or a noncommutative extension of R2-A)
   bounding row-pair strip mass by 3. Only the commuting case R2-A and the
   reduction R2-B are proved here; the general strip inequality remains open.

## Evidence ledger

| claim | status | evidence |
| :--- | :--- | :--- |
| `S_a = 7-2Tr V_{P_a}`, `D=sum_a S_a=49-4m`, `D==1 mod4` | proved/exact | algebra; Hales counts above; Round-1 `gap_operator.json` |
| `Tr V_P <= 3` for commuting/diagonal protocols | **proved here (R2-A)** | short proof in README |
| `Tr V_P <= (1/d) sum_i dim V_i` for uniform `H` | **proved here (R2-B)** | rank argument in README |
| subspace bound `sum_i dim V_i <= 3d` | open | numerical non-finding (`subspace_search.py`) |
| general strip inequality `Tr V_P<=3` | open/unproved | no proof, no counterexample |
| exact strip-local attainment 3 at d=3 | exact | Round-1 JSON / construction |
| Round-1 local lemmas L0–L4 and 8 refuted candidates | proved/refuted | Round-1 `gap_operator.json` (read-only) |

No SCS-only claims; no CLARABEL/SDP certificate claimed; no `alpha*<=10` claim
without a verified receipt. Closed-bucket check: purely Pod-4 quantum Gap
Lemma; no closed classical buckets 1–37 revived; no git; no GPU; env lock.
