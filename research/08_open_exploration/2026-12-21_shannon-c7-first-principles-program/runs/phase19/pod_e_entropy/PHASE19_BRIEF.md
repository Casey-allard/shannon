# Pod E — Phase 19 brief (goal round 18): three-step Bellman contraction test for R_full

**Program:** Shannon C7 first-principles program · **Phase:** 19 (goal round 18)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-126` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase19/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Test the wildcard **three-coordinate Bellman contraction**:
`E[ C_{i+1} C_{i+2} C_{i+3} V(next) | prefix ] <= ρ³ V(prefix)` uniformly,
where `C_j=Σ q_j²` are sequential conditional collisions. Compute **prefix
multipliers at exact minimizers**; seek a constant `ρ`, a potential `V`, or a
positive-probability cycle/path violating `R_full`. Since the lead message did
not specify `V`/`ρ`, record conventions explicitly and test several natural
candidates; ask lead for any exact definition. Deliver PHASE19_RESULTS/
blocker/ledger. No unconditional Theta claim; EOH out of scope.

## Exact definitions / conventions used by Pod E

- `q_i(·)=Pr_q(Y_i=·|X=x,Y_<i=y_<i)` (7-symbol rows, support≤3);
  `C_i(prefix)=Σ_{symbol} q_i(symbol|prefix)² ∈[1/3,1]` random over prefix
  `(x,y_{<i})`; `target=nΛln(1/s)=E[a]ln(1/s)`; `R_full=−ln C_full−target`
  with `C_full=Σ_x p_x C_x`, `C_x=Σ_yK_x(y)²=E_q[∏_i q_i(Y_i)|X=x]`.
- **Prefix state** at step `i`: `π=(x,y_1..y_i)` for `i=0..n` (`i=0` is `x`),
  with probability weight `p_x∏_{j≤i}q_j(y_j|π_{j−1})` under q.
- **Three-step prefix multiplier** at prefix `π_i` (i≤n−3):
  `M_i(π)=E_q[ C_{i+1} C_{i+2} C_{i+3} | π ]` (exact over next 3 symbols;
  each C_j evaluated at the prefix before symbol j). Overall expectation at
  i=0 for n=3 is `E_q[C1C2C3]=E_q[Z]` (actual E Z; not C_full). At H u1
  `M_0=C1=.5878471828` for all x (C2=C3=1), `target=.45003705`,
  `exp(−target)=.637628`, so `M_0<=e^{−target}` (R_rep=+.081251).
- Candidate potentials: (a) `V=1` (uniform multiplier contraction
  `M_i(π)<=ρ³`); (b) `V(π)=conditional full-row collision of remaining
  suffix` `Csuf(π)=Σ_{suffix}K(suffix|π)²`; (c) `V(π)=E[∏_{j>i} C_j|π]`
  (then Bellman with C's is an identity ρ=1, not a contraction); (d) any
  positive `V` found numerically/analytically. Candidate scale:
  `ρ³ = e^{−target block}` using block energy share
  `target_block=E[a_{i+1}+a_{i+2}+a_{i+3}]ln(1/s)` (or `ρ³=s^{3Λ}` uniform).
- **Cycle/path test:** under q the prefix support is a directed acyclic graph
  in i; for product/tensor or periodic constructions (e.g. H has deterministic
  C2=C3=1; H×H repeats blocks; hyperplane cosets) look for positive-probability
  prefix transitions/cycles/periodic blocks whose geometric-mean multiplier
  exceeds the corresponding `ρ³` / `e^{−block target}`, or whose accumulated
  product plus potential yields `R_full<=0`. Any such is a counterexample to
  the proposed contraction/sufficient bound (not automatically to true
  entropy gap/TRMI unless it violates a valid bound directly).

## Known exact minimizers to compute on

H n3 u1 (`EC=[.587847,1,1]`, R_full=.08125121 min; C2=C3=1 deterministic in
sense q rows; M0=.587847); H s=.6/Hdef (`EC=[.533161,1,1]`, R_full=.16662106);
p2 n2 (`R_full=.26091468`; only 2 coords, test 1/2-step analogue or pad);
p1³ n3 (`R_full=.61499971`), p1⊗p2 (`R_full=.46591458`), uniform n3
(`C=.362994` constant, R_full=2.11079823), S62 s=.6 (`R_full=.24157123`),
S65-orig (`R_full=.25948500`), p* (`R_full=.23834819`), S20 (`=.21028498`);
n6 H×H (R_full=.16250242), products p1^k, p2^k, S20²; p1 n1 (R_full=.20499990).

## Phase-19 tasks

1. **w1:** implement exact prefix tree for q on candidates and exact
   `M_i(π)=E[C_{i+1}C_{i+2}C_{i+3}|π]` (enumerate next symbols/prefixes);
   compute distribution (min/max/mean/quantiles) and prefix weights at H,Hdef,
   p1³,p1⊗p2,uniform n3,S62,S65,p*,S20, p2 (2-step analogue), n6 H×H,
   p1⁴/p1⁶ etc. Compare `M_i(π)` to `e^{−target_block}`, `1`, and candidate
   `Csuf(π)` potential; report any `M_i>ρ³`, any ratio>1.
2. **w2:** search for positive-probability paths/cycles/periodic blocks with
   product/geometric-mean of three-step multipliers exceeding candidate
   `exp(−block target)` or yielding `R_full<=0`; dynamic-program max-product
   over prefix DAG and product/tensor periodic constructions (H×H, H⊗p1,...);
   report max accumulated multiplier vs exp(−target) and any violating path.
3. **w3:** analytic: formalize Bellman operator `T_3`; test whether `V=1`,
   `Csuf`, or some explicit `V(π)/ρ` satisfies contraction; try prove uniform
   contraction or find obstruction (H deterministic rows, boundary kink,
   per-coordinate negative drift); relate contraction to `R_full` bound;
   identify exact missing lemma/definition (V,ρ). Correct status of R_full
   (valid lower bound on H−L per Phase-17/18).
4. **w4:** compute prefix multipliers/ratios at s=.6 candidates and products;
   test candidate potentials `Csuf(π)` and `V=E remaining product`; search for
   max ratio/negative cycle; report exact values and any violation.
5. **w5:** PTC audit: independent prefix-tree/M_i evaluator, verify H M0,
   known R_full, exactness/residuals; audit candidate contraction/cycle/V
   claims from w1–w4; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE19_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.

## LEAD CLARIFICATION (received after initial brief)

`V` is an arbitrary nonnegative state potential; start `V≡1`, then fit `V` by
Bellman LP/SOS. Inequality uses `next=prefix length i+3`, `C_j=Σq_j²`
sequential conditional collisions. Target
`ρ³ <= exp(−3Λ ln(1/s)−3c)` with `c=.02708374` (H margin) or any `c>0`.
Write `M(u)=E[∏_{j=1}^3 C_{i+j}|u]/exp(−3Λln(1/s)−3c)`. **If `M(u)<=1`
everywhere, `V=1` suffices.** If some prefixes exceed 1, fit `V` by Bellman
LP; a positive-probability cycle with product ≥ threshold is the
counterexample route. Lead states iterating over disjoint triples gives
`C_full<=ρ^n ⇒ R_full>=c n`. Note: with `C_j=Σq_j²`, tower over triples
bounds `E_q[∏C_j]=E[Z]` (R_rep route); to bound the full-row collision
`C_full=E_q[∏ q_j(Y_j)]`, the analogous Bellman multipliers are
`q_j(Y_j)` (path conditional probabilities). Pod E will test BOTH:
(A) lead's `C_j` collisions, target `exp(−3Λln1/s−3c)`; (B) path-probability
`q_j(Y_j)`, and explicitly record any gap between `E Z` and `C_full` (they
coincide only when C_i deterministic/product cases). `c=.02708374` gives
target block at H exactly `exp(−.450037−.081251)=.587847=M0` (saturates).
