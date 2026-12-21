# Seat 7 (`lq-p4u-w07`) — Gap Lemma operator inequalities for indefinite `R_Q`

Pod 4 Upper, 2026-12-21 campaign. Owner directory:
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w07/`.

## Bottom line

- **Global targets remain open.** We did not prove W1 `sum_Q d(Q) >= 9` or W2
  `sum_Q psi(Q) >= 9`; no global m=11 counterexample was found. The sharpest
  proved global bound remains `D = n^2 - 4m >= 5` at `n=7` from theta, and
  `D == 1 (mod 4)`, so `D=5` is the only remaining value below `9`.
- **New local operator inequalities (proved, valid for indefinite `R_Q`)**:
  - **L3 (reverse Powers–Størmer)**: for PSD `H,B` with `Tr H=1`, `t=Tr B`,
    `psi = ||H^{1/2}-B^{1/2}||_2^2 >= ||H-B||_1^2/(1+sqrt(t))^2`.
    With `t=1-d`, `||R||_1=p+q`, this gives
    `psi >= (p+q)^2/(1+sqrt(1-d))^2 >= d^2/(1+sqrt(1-d))^2 = (1-sqrt(1-d))^2`,
    strictly stronger than the Cauchy–Schwarz lower bound when `R_Q` is
    indefinite (`p+q>d`).
  - **L4 (new chain of local traces)**:
    `0 <= u := Tr(B^2) <= s := Tr(HB) <= (rho+u)/2 <= rho := Tr(H^2) <= 1`,
    and `t <= F := Tr(H^{1/2}B^{1/2}) <= sqrt(t)`,
    `F >= sum_i ||A_i||_2 >= sqrt(u)`, hence **`F^2 >= u`**.
- **Tested false candidates (explicit matrices stored in JSON)**:
  `||R||_1 <= 2d`, `F^2 >= Tr(HB)`, `psi <= 2d-||R||_1`, `p >= 2q`,
  `F <= Tr(HB)`, `Tr(HB) >= (TrB)^2`, `Tr(B^2) >= (TrB)^2`, `psi >= d/2`.
- **Lead's strip-defect reduction** `D = sum_a S_a`, `S_a = 7 - 2 Tr V_{P_a}`,
  `S_a >= 1 <=> Tr V_{P_a} <= 3` is verified. An **exact strip-local
  configuration attains `Tr V_P = 3`** (d=3, subspace dims
  `[2,1,2,1,1,1,1]`), so the strip-local upper bound cannot be below 3. No
  strip-local configuration with `Tr V_P > 3` was found (finite subspace search
  and one nonconvex C5 optimization only; not a proof of the strip inequality).

## Deliverables

| file | content |
| :--- | :--- |
| `gap_operator.py` | runnable self-contained audit: arithmetic, local lemmas, counterexamples, global sum-rule identities, strip exact attainment |
| `outputs/gap_operator.json` | captured result of the final run (clean JSON) |
| `outputs/gap_operator.log` | stdout summary of the final run |
| `strip_search.py`, `outputs/strip_search.log` | subspace rank-pattern search for strip >3 (d=3..6) |
| `strip_opt.py`, `outputs/strip_opt_c5.log` | nonconvex rank-1 strip optimization on C5 (inconclusive, no >2) |
| `explore_local.py`, `explore2.py`, `check_more.py` | exploratory local sampling scripts used to discover/refute candidates |
| `submission.json` | machine-readable claim/evidence ledger |

Final run command (exit 0):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gap_operator.py
```

## 1. Setup and exact arithmetic

Protocol on `C_n^{\boxtimes 2}` (`V = Z_n^2`): finite-dimensional `H >= 0`,
`Tr H = 1`; `A_i^u >= 0` for messages `i=1..m`, sites `u`; `sum_u A_i^u = H`;
and `A_i^u A_j^v = 0` whenever `i != j` and `u ≃ v` (same or adjacent in
`C_n^{\boxtimes 2}`, i.e. cyclic coordinate distance `<=1` in both
coordinates). For every `2x2` maximal clique `Q`:

`A_i(Q) = sum_{u in Q} A_i^u`, `V_Q = sum_i A_i(Q)`, `R_Q = H - V_Q`,
`d(Q) = Tr R_Q = 1 - Tr V_Q`.

Then `d(Q) >= 0`, `sum_Q d(Q) = n^2 - 4m =: D`. Each site is in exactly 4
squares. `n=5`: `alpha(C5^2)=5`, `D=5` is attained; `n=7`: target `D>=9`
(`m<=10`); theta gives only `m <= theta(C7)^2 = 11.006916`, i.e. `D>=5`.
Since `D = n^2 - 4m == 1 (mod 4)` for odd `n`, the entire Gap Lemma is the
exclusion of `D=5` for `n>=7`. `gap_operator.py` rechecks this for `n=5,7,9,11,13`.

Notation for one clique `Q` (suppressed): `B = V_Q = sum_i A_i`, `A_i = A_i(Q)`
pairwise orthogonal PSD with `0 <= A_i <= H`, `R=H-B`, `t=Tr B=1-d`,
`p=Tr R_+`, `q=Tr R_-`, `||R||_1=p+q`,
`psi=||H^{1/2}-B^{1/2}||_2^2`, `F=Tr(H^{1/2}B^{1/2})`,
`rho=Tr(H^2)`, `s=Tr(HB)`, `u=Tr(B^2)`.
`R` may be indefinite; none of the proofs below assumes `R>=0` or `B<=H`.

## 2. Proved local operator lemmas (complete short proofs)

### L0. Trace defect nonnegativity (baseline)
`d=Tr R >= 0`.

Proof. Let `P_i` be the orthogonal projection onto `ran A_i`. Pairwise
orthogonality of the `A_i` gives `P_i P_j = delta_ij P_i`. Since `A_i <= H`,
for `v in ran P_i`, `<v,A_i v> <= <v,H v> = <v,P_i H P_i v>`; as operators on
`ran P_i`, `A_i <= P_i H P_i`. Thus
`Tr A_i <= Tr(P_i H P_i)`. Summation yields
`Tr B <= Tr((sum_i P_i) H) <= Tr H = 1`, so `d = 1 - Tr B >= 0`. ∎

### L1. Root distance bounded by trace defect (baseline, new proof unchanged)
`psi <= d`.

Proof. The ranges of the `A_i` are pairwise orthogonal, hence
`B^{1/2} = sum_i A_i^{1/2}`. Since `0 <= A_i <= H` and `x -> x^{1/2}` is
operator monotone, `A_i^{1/2} <= H^{1/2}`. Then
`Tr(H^{1/2} A_i^{1/2}) - Tr(A_i) = Tr((H^{1/2}-A_i^{1/2}) A_i^{1/2}) >= 0`.
Summing gives `Tr(H^{1/2}B^{1/2}) >= Tr B = t`. Expanding
`psi = Tr H + Tr B - 2 Tr(H^{1/2}B^{1/2}) = 1+t-2F` gives
`psi <= 1 - t = d`. ∎

### L2. Positive/negative parts and trace norm (baseline)
`p = Tr R_+ <= 1`, `q = Tr R_- <= t = 1-d`, `||R||_1 = p+q <= 2-d`.

Proof. `Tr(R_+) = max_{0<=P<=I} Tr(P R) <= Tr(PH) <= Tr H = 1` because
`R <= H`; `Tr(R_-) = max_{0<=P<=I} Tr(-P R) <= Tr(P B) <= Tr B = t`
because `-R = B-H <= B`. Add. ∎

### L3. Reverse Powers–Størmer lower bound (new)
For arbitrary PSD `H,B` with `Tr H=1`, `t=Tr B`:
\[
  \psi = \|H^{1/2}-B^{1/2}\|_2^2 \;\ge\; \frac{\|H-B\|_1^2}{(1+\sqrt t)^2}.
\]
For a clique (`t=1-d`, `||R||_1=p+q`):
\[
  \psi \ge \frac{(p+q)^2}{(1+\sqrt{1-d})^2}
        \ge \frac{d^2}{(1+\sqrt{1-d})^2}
        = (1-\sqrt{1-d})^2 .
\]

Proof. Write
`H-B = H^{1/2}(H^{1/2}-B^{1/2}) + (H^{1/2}-B^{1/2}) B^{1/2}`.
For `X,Y` with `X` Hilbert–Schmidt and `Y` trace class,
`||XY||_1 <= ||X||_2 ||Y||_2`. With `Y=H^{1/2}` or `B^{1/2}`:
`||H-B||_1 <= sqrt(psi)(sqrt(TrH)+sqrt(TrB)) = sqrt(psi)(1+sqrt t)`.
Square. Finally `||R||_1 = p+q >= p-q = d`, and
`d^2/(1+sqrt(1-d))^2 = (1-(1-d))^2/(1+sqrt(1-d))^2 = (1-sqrt(1-d))^2`.
This holds for all PSD `H,B` (no protocol structure), so it is valid for
indefinite `R_Q`. ∎

### L4. New trace/root-overlap chain (new)
With the definitions above:
\[
  0 \le u=\operatorname{Tr}(B^2) \le s=\operatorname{Tr}(HB)
  \le \frac{\rho+u}{2} \le \rho=\operatorname{Tr}(H^2)\le 1,
\]
\[
  t \le F=\operatorname{Tr}(H^{1/2}B^{1/2}) \le \sqrt t,
  \qquad F \ge \sum_i \|A_i\|_2 \ge \sqrt u,
  \qquad F^2 \ge u .
\]

Proof.
1. `u <= s`: `A_i <= H` gives `Tr((H-A_i)A_i) >= 0`, so
   `Tr(HA_i) >= Tr(A_i^2)`. Summing and using `B^2 = sum_i A_i^2`
   (orthogonal ranges) gives `Tr(HB) >= Tr(B^2)`.
2. `s <= rho`: Let `P_i` be the range projection of `A_i` and
   `M_i = P_i H P_i`. As in L0, `A_i <= M_i`. Then
   `Tr(H A_i) = Tr(M_i A_i) <= Tr(M_i^2)` because `M_i - A_i >= 0` and
   `Tr(M_i(M_i-A_i)) >= 0`. Also
   `M_i^2 = P_i H P_i H P_i <= P_i H^2 P_i`, since
   `P_i H^2 P_i - P_i H P_i H P_i = P_i H (I-P_i) H P_i >= 0`.
   Summing: `s = sum_i Tr(H A_i) <= sum_i Tr(P_i H^2 P_i) = Tr((sum_i P_i)H^2) <= Tr H^2 = rho`.
3. `s <= (rho+u)/2`: `Tr(R^2) = Tr(H^2)+Tr(B^2)-2Tr(HB) = rho+u-2s >= 0`.
4. `rho <= 1`: `Tr H=1`, `H>=0`.
5. `t <= F`: from L1's proof `F >= sum_i Tr(A_i) = t`.
6. `F <= sqrt t`: Cauchy–Schwarz for the Hilbert–Schmidt inner product:
   `Tr(H^{1/2}B^{1/2}) <= ||H^{1/2}||_2 ||B^{1/2}||_2 = sqrt(TrH TrB)=sqrt t`.
7. `F >= sum_i ||A_i||_2`: for each `i`,
   `Tr(H^{1/2}A_i^{1/2}) >= Tr(A_i)` (as in L1), and for PSD `A_i`,
   `Tr(A_i) >= sqrt(Tr(A_i^2)) = ||A_i||_2` because eigenvalues are
   nonnegative and `(sum lambda)^2 >= sum lambda^2`.
8. `sum_i ||A_i||_2 >= sqrt(sum_i ||A_i||_2^2) = sqrt(Tr B^2)=sqrt u`
   since `B^2 = sum_i A_i^2`. Square: `F^2 >= u`. ∎

### Consequences / remarks
- `psi = 1+t-2F` and `t <= F <= sqrt t` recover `(1-sqrt t)^2 <= psi <= d`.
  L3 strengthens the lower side when `R` is indefinite.
- `F^2 >= u` is a genuinely new comparison between the root overlap and the
  purity of `V_Q`. `F^2 >= s` is **false** (see counterexamples).
- `s <= rho` is the local form of `Tr(HB)<=Tr(H^2)`; summed over `Q` it
  reproduces only the trivial `m <= n^2/4` via `sum_Q s_Q = 4m rho` and
  `s_Q <= rho`.

## 3. Global sum-rule identities (exact, proved)

Let `Q` run over the `n^2` maximal `2x2` squares (`rho=Tr H^2`).
\[
\begin{aligned}
  &\sum_Q V_Q = 4mH, &&\sum_Q R_Q = D H, &&\sum_Q d(Q)=D=n^2-4m,\\
  &\sum_Q \operatorname{Tr}(H V_Q)=4m\rho, &&
    \sum_Q \operatorname{Tr}(H R_Q)=D\rho,\\
  &\sum_Q \operatorname{Tr}(V_Q^2)=\sum_i\sum_Q \operatorname{Tr}(A_i(Q)^2),\\
  &\sum_Q \operatorname{Tr}(R_Q V_Q)
     =\sum_{Q,i}\operatorname{Tr}\!\big(A_i(Q)(H-A_i(Q))\big)\ge 0,\\
  &\sum_Q \operatorname{Tr}(R_Q^2)
     =D\rho-\sum_Q\operatorname{Tr}(R_Q V_Q)
     =D\rho-\sum_{Q,i}\operatorname{Tr}\!\big(A_i(Q)(H-A_i(Q))\big)
     \le D\rho.
\end{aligned}
\]
Proofs: each site lies in 4 squares and `sum_u A_i^u=H`, giving the first two
identities. `A_i(Q)A_j(Q)=0` for `i != j` (every two vertices of a `2x2`
square are equal or adjacent), hence
`V_Q^2 = sum_i A_i(Q)^2` and
`Tr(V_Q(H-V_Q)) = sum_i Tr(A_i(Q)(H-A_i(Q))) >= 0`. Since
`sum_Q Tr(HV_Q)=Tr(H sum_Q V_Q)=4m rho`, the remaining identities follow from
`Tr(R_Q^2)=Tr(H^2)+Tr(V_Q^2)-2Tr(HV_Q)` and
`Tr(R_Q V_Q)=Tr(HV_Q)-Tr(V_Q^2)`. ∎

## 4. Numerical audit and counterexamples

`gap_operator.py` draws **5000 valid** local configurations (`d=2..5`,
random blocks/Schur-complement parametrization; `max(negative eig of H-A_i)`
and orthogonality residuals below `1e-8`). **3011** have indefinite `R_Q`
(`q>1e-10`). All 14 proved-candidate checks have **0 violations** (max
violations at roundoff, `<= 2.3e-15`).

The stored false candidates (violations out of 5000; explicit `H`, `A_i`
matrices for the worst sample are in `outputs/gap_operator.json`):
- `||R||_1 <= 2 d`: 44 violations, max violation `0.121141`; worst sample
  `d=0.0846127`, `||R||_1=0.290367` (ratio `3.43`; the old campaign's worst
  witness has ratio `16.967`). No constant `C` with `||R_Q||_1<=C d(Q)` holds.
- `F^2 >= Tr(HB)`: 685 violations, max `0.0224732`; worst sample
  `F=0.453012`, `F^2=0.205219 < s=0.227693`, `d=0.670863` (with `q=0`,
  i.e. even for PSD `R`).
- `psi <= 2d - ||R||_1`: 67 violations, max `0.143749`.
- `p >= 2q` (equivalently `||R||_1 <= 2d`? no, `p>=2q` is `d>=q`): 18
  violations, max `0.0409664`; observed min `p/q = 1.37581` in this run
  (exploration found `1.02678` at `d=1.7e-4`, `p=0.00661`, `q=0.00644`).
- `F <= Tr(HB)`: 5000 violations, max `0.654279`.
- `Tr(HB) >= (TrB)^2`: 1310 violations, max `0.641912`.
- `Tr(B^2) >= (TrB)^2`: 4422 violations, max `0.641912`.
- `psi >= d/2`: 1619 violations, max `0.166494`; observed min `psi/d =
  0.0022403` (exploration: `0.0004235`, so no positive constant `c` with
  `psi >= c d`).

## 5. Global protocol audits (`outputs/gap_operator.json`)

All identity residuals are `<= 2.2e-14` (most exactly `0`).

| protocol | n | m | valid | D | sum psi | W1 (D>=9) | W2 (sum psi>=9) |
| :--- | ---: | ---: | :--- | ---: | ---: | :--- | :--- |
| classical Hales | 5 | 5 | yes | 5 | 5 | **false** | **false** |
| classical Hales | 7 | 10 | yes | 9 | 9 | true (equality) | true (equality) |
| classical Hales | 9 | 18 | yes | 9 | 9 | true (equality) | true (equality) |
| fractional rank-1 uniform | 7 | 1 | yes | 45 | 25 | true | true |
| direct sum of two Hales protocols | 7 | 10 | yes | 9 | 9 | true | true |
| noncommuting random POVM (`d=3`) | 7 | 1 | yes | 45 | 25.822108 | true | true |

The `n=5` Hales row shows why the theorem needs `n>=7`: `D=5` is attained and
both W1 and W2 fail. The `n=7` Hales protocol saturates W1 and W2 with
equality (`D=sum psi=9`). The fractional `m=1` and noncommuting `m=1`
protocols show W2 is not an identity: `sum psi < D`.

## 6. Lead's row-pair (strip) reduction and strip-local findings

Definitions from the lead: row-pair `P_a = rows {a,a+1}`; `Q_{a,b}` is the
`2x2` square on rows `{a,a+1}`, columns `{b,b+1}`; each square belongs to
exactly one row-pair. `S_a := sum_b d(Q_{a,b})`. Each vertex in `P_a` belongs
to exactly two `Q_{a,b}`, so
\[
  \sum_b \operatorname{Tr}V_{Q_{a,b}} = 2\operatorname{Tr}V_{P_a},
  \qquad S_a = n - 2\operatorname{Tr}V_{P_a};
  \qquad D=\sum_a S_a=49-4m\equiv1\pmod4 .
\]
Thus `S_a >= 1` for every row-pair `a` implies `D >= 7` hence `D >= 9`; and
`S_a >= 1 <=> Tr V_{P_a} <= 3` for every `a` (**strip inequality**).
`gap_operator.py` verifies `S_a = 7-2Tr V_{P_a}` on all global examples.

**Exact strip-local attainment of 3.** Take `d=3`, `H=I_3/3`, and column
subspace dimensions `[2,1,2,1,1,1,1]` with
`W0=span(e1,e2), W1=span(e3), W2=span(e1,e2), W3=span(e3),
W4=span(e1), W5=span(e2), W6=span(e3)`.
Then `W_b ⊥ W_{b+1}` cyclically and `sum_b dim W_b = 9 = 3d`.
Put one message per column, with effect `S_b = P_{W_b}/3` supported in row
`a` at column `b` (other row zero). Then `B_b=S_b <= H`,
`B_b B_{b'}=0` for adjacent columns `b != b'`, column traces are
`[2/3,1/3,2/3,1/3,1/3,1/3,1/3]`, adjacent-column trace sums `<=1`, and
`Tr V_P = sum_b Tr B_b = 3` exactly. Explicit matrices are stored in JSON.
Therefore **any strip-local upper bound is at least 3**; whether it is exactly
3 (the strip inequality) is open here.

**Numerical search for >3.**
- Subspace rank-pattern relaxation (`strip_search.py`): rank vectors
  `r_b in {0..d}` with `r_b+r_{b+1}<=d` and `sum r_b>3d`; Riemannian gradient
  descent on Stiefel frames minimizing `sum_b ||F_b^T F_{b+1}||_F^2`.
  Counts of candidate patterns: `d=3: 7`, `d=4: 29`, `d=5: 91` (tested top 40),
  `d=6: 239` (tested top 40). **No feasible `sum r_b>3d` pattern was found**
  (all violations remained bounded away from 0). This is a numerical
  non-finding, not a proof; the `d=5,6` lists were not exhausted.
- General multi-column rank-1 nonconvex penalty search (`strip_opt.py`) on
  `C5` (target `>2`): 5 restarts converged to `total_trace ~ 1.0025` with
  frame-penalty residual `1.87e-5` (not an exactly feasible configuration);
  no >2 found. Inconclusive; not used as evidence either way.

## 7. What remains / what a proof would need

1. **W1 `sum_Q d(Q)>=9` at `n=7`** (equivalently excluding `m=11`, `D=5`):
   unproved. It would be enough to prove the **strip inequality**
   `Tr V_{P_a} <= 3` for every row-pair; equivalently `S_a>=1`. We verified
   the reduction and found exact strip-local attainment 3, but no proof of the
   upper bound. The missing ingredient is a global/multi-Q operator inequality
   coupling the seven squares along a strip (or the seven strips) beyond the
   local lemmas L0–L4 and the sum rules.
2. **W2 `sum_Q psi(Q)>=9`**: unproved and strictly stronger than W1 (since
   `psi<=d`). At `m=10`, `D=9`, so W2 would force `psi(Q)=d(Q)` for every
   square; the Hales protocol has this equality, but for e.g. the fractional
   `m=1` protocol `sum psi=25 < D=45`, so W2 is not an identity and its
   plausibility at `m=10` is not established.
3. **Counterexample search**: no global m=11 protocol (nor any `D=5`
   protocol for `n>=7`) was constructed; whether one exists is the open
   question. No strip-local configuration with `Tr V_P>3` was found.
4. **Honest gap**: the only proved global bound here is the theta-floor
   `D>=5`; the gap to `D>=9` is exactly one allowed value `D=5` (`m=11`,
   `n=7`).

## 8. Closed-bucket / scope check

This work is purely the Pod 4 quantum decision (`alpha*(C7^2)`) and its Gap
Lemma; it does not propose or revive any closed classical upper-bound bucket
1–37, `POD1C`, `T4-SHEARER-TC-1118`, or `P3^d` variance floor. No files outside
this agent directory were modified; no git operations; no GPU; Python ran with
the mandated interpreter and environment prefix; no `__pycache__`/`.pyc`.
