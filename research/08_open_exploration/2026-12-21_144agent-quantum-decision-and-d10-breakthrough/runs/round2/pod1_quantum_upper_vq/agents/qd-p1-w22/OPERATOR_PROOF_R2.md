# Operator-algebraic attempt II — corrected trace inequalities, localizer/Fejér obstructions, and the Gap strip bound

**Agent:** `qd-pod1/qd-p1-w22` (Round 2, Pod 1 Gap Lemma strip sub-track)  
**Tree / task:** `tree-a7e8c2de89848c9d` / shared `task-41`  
**Campaign:** `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/`  
**Write scope:** `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w22/` only.  
**Round-2 assignment:** after w19 refuted the subspace-dimension lemma (d>=4) and w20 refuted `sum P_b <= 3I`, search for a corrected trace inequality or a trace-valued matrix Fejér/SOS certificate for `Tr V_{P_a} <= 3`; analyse why naive operator-norm/theta bounds fail (`theta(C7)=3.3177...>3`); examine whether the `V_Q` Gram/localizer PSD or tracial-rank inequalities can yield the strip bound; state precisely which assumption each attempt breaks.

## 0. Bottom line (honest status)

- **The general Gap strip inequality `Tr V_{P_a} <= 3` remains OPEN.** No proof, no counterexample, no trace-SOS/Fejér certificate, and no rational Farkas certificate were produced in this seat.
- **Round-2 correction absorbed:** the uniform-`H` sufficient dimension lemma **SD** (`sum_i dim V_i <= 3d`) is **FALSE** for `d >= 4` (w19). I independently re-verified the w19 `d=4`, 14-ray construction (`sum dim V_i = 13 > 12`, forbidden inner products `<= 1.2e-15` in float64) and solved the exact per-message SDP on its rays: the true strip-local value is **9.316058 < 12 = 3d**. So SD fails as a *bound*, but the same supports are far from a strip counterexample. Our previous Round-1 dimension route is therefore dead and must be replaced.
- **Corrected trace inequality (proved equivalent to Local-S):** for each message `i` and its range family `R_i^b`, replace `dim V_i` by the **tracial-rank-type quantity**
  ```
  f_i(H; R_i) := max { sum_b Tr X_i^b : X_i^b >= 0, ran X_i^b <= R_i^b, sum_b X_i^b <= H }
              = min { Tr(Y_i H) : Y_i >= 0, P_{R_i^b} Y_i P_{R_i^b} >= P_{R_i^b}  for all b }.
  ```
  Then the strip-local inequality (Local-S) is **equivalent** to the corrected trace inequality
  ```
  (CTI):   sum_i f_i(H; R_i) <= 3 Tr(H)
  ```
  over all cyclic cross-orthogonal range families (`R_i^b ⟂ R_j^{b'}` for `i!=j`, `|b-b'|_cyc <= 1`) and all PSD `H`. `f_i` is bounded by both the span projection and the column-projection sums (`f_i <= min{Tr(H P_{V_i}), sum_b Tr(H P_{R_i^b})}`), equals `dim V_i` when the ranges are pairwise orthogonal, and captures the overlap/budget loss that SD missed (`sum f_i = 9.316058` vs `sum dim V_i = 13` on w19). Proving CTI for all `d,m` remains OPEN.
- **New trace inequality (proved):** with `S^b = sum_i X_i^b` the `b`-th column sum,
  ```
  0 <= Tr(S^b S^{b+1}) <= (1/4) Tr(H^2)      for every b in Z7.
  ```
  This is a genuine operator-product trace inequality (proof in §3.1). The linear square-defect bound is only `Tr S^b + Tr S^{b+1} <= Tr H`; summing over the 7-cycle gives `T <= (7/2) Tr H`, not 3.
- **Exact operator-strengthening obstruction (new, rational):** the natural operator inequalities `S^b <= H` and `V_Q = S^b+S^{b+1} <= H` are **FALSE**. Explicit exact rational `d=2` example: `H=[[1,-1/2],[-1/2,1]]`, `X_1=(3/4)|e1><e1|`, `X_2=(3/4)|e2><e2|` (other columns zero). Each `X_i <= H`, `X_1 X_2=0`, budgets hold, traces satisfy `Tr(X_1)+Tr(X_2)=3/2 <= 2=Tr H`, but `S=X_1+X_2=(3/4)I` and `H-S` has negative eigenvalue `-1/4` (`det=-3/16`). Proof status: exact (integer/rational arithmetic, `outputs/r2_operator_counterexample.json`).
- **Why naive operator-norm/theta bounds fail (exact):** already in Round 1 we exhibited a valid `d=3` strip-local projection family from the `C7` orthogonal representation (`u_b = (a cos(6πb/7), a sin(6πb/7), c)`, `a^2=1/(1+cos(π/7))`, `c^2=cos(π/7)/(1+cos(π/7))`, `P_b=|u_b><u_b|`) whose operator sum has top eigenvalue exactly
  ```
  7 c^2 = 7 cos(π/7)/(1+cos(π/7)) = theta(C7) = 3.317667207394095... > 3,
  ```
  while its trace is `7 <= 9`. This also independently explains/refutes w20's `sum P_b <= 3I` target. The trace is only `7/3 = 2.333 < 3` per dimension, so any operator-norm or handle-vector/theta argument is structurally too strong; only a **trace-valued** inequality can prove the strip bound.
- **V_Q Gram/localizer PSD and tracial-rank discussion (§5):** `K_V` is literally the Gram matrix of `{H w, V_Q w}` for any self-adjoint `H,V_Q`, hence PSD is automatic in any operator representation; at the strip square, `V_Q=S^b+S^{b+1}` can fail `V_Q <= H` (exact rational example above) while `K_V` remains PSD. Its scalar `w=1` consequence is only Cauchy–Schwarz `Tr(H^2) Tr(V_Q^2) >= Tr(H V_Q)^2`. Adding `K_V` strengthens the *truncated degree-4 SDP* because those moments were missing there, but it supplies no standalone analytic implication `Tr V_P <= 3`. The only corrected object found that genuinely fixes the w19 dimension loss is the per-message dual `f_i` in CTI, which is a tracial-rank/fractional-packing SDP value rather than a rank inequality.
- **Linear/Fejér/SOS obstructions (§4):** a linear PSD dual using only `X_i^b >= 0` and `H - sum_b X_i^b >= 0` is **impossible for m >= 4** (coefficient matching forces `Z_i >= I` and `sum_i Z_i = 3I`). Any trace-valued matrix Fejér/SOS certificate must use the cross-message zero-product relations/nonlinear moments. We did not construct one.

## 1. Local strip problem and what changed in Round 2

For a fixed row pair `P_a = {a,a+1} × Z7` of a `C7⊠C7` protocol, set
```
X_i^b := A_i^{(a,b)} + A_i^{(a+1,b)} >= 0,   M_i := sum_b X_i^b <= H,   Tr H = 1.
```
The local strip problem is:
```
(Local-S)  For all finite-dimensional C^d, all PSD X_i^b (i in I, b in Z7), PSD H with Tr H=1:
           sum_b X_i^b <= H (all i),  X_i^b X_j^{b'} = 0 (i != j, |b-b'|_cyc <= 1)
           =>  T := sum_{i,b} Tr X_i^b <= 3 Tr H.
```
`Local-S` implies the Gap strip inequality `Tr V_{P_a}<=3` because `T=Tr V_{P_a}`. Exact Gap arithmetic is unchanged: `S_a = 7 - 2 Tr V_{P_a}`, `D = sum_a S_a = 49 - 4m`; `S_a >= 1` for all a gives `D >= 7`, hence `D >= 9`, so `m=11` (`D=5`) is impossible. **No `alpha*(C7⊠2) <= 10` claim is made.**

Round-1 already proved:
- range-projection trace reduction `T <= Tr(H sum_{i,b} Q_i^b)` (weak for general `H`);
- `C7`-covariant symmetrization normal form (column averaging on `C^d⊗C^7`);
- sharpness `T = 3 Tr H` for every `d` (explicit 3-message construction with `U ⊕ U^perp`);
- exact operator-norm obstructions (theta eigenvalue).

**Round-2 new facts used here:**
- w19 produced a float64 `d=4` real line family with `sum_i dim V_i = 13 > 12 = 3d` (SD false); see `agents/qd-p1-w19/outputs/d4_sum13_real_construction.json`.
- w20 (lead report) refuted the operator projection-sum bound `sum_b P_b <= 3I`; our `d=3` `theta(C7)` projection example is an independent exact analytic instance of the same failure.

## 2. Corrected trace inequality: the per-message tracial SDP value `f_i(H)`

Fix PSD `H` and cyclic cross-orthogonal subspaces `R_i^b <= C^d` (`R_i^b ⟂ R_j^{b'}` for `i != j`, `|b-b'|_cyc <= 1`). For message `i` define
```
f_i(H; R_i) := max { sum_b Tr X_i^b : X_i^b >= 0, ran X_i^b <= R_i^b, sum_b X_i^b <= H }.
```
Write `P_i^b` for the orthogonal projection onto `R_i^b`. Standard SDP duality (Slater holds since `H>0` is feasible with `X=0`) gives the dual
```
f_i(H; R_i) = min { Tr(Y_i H) : Y_i >= 0,  P_i^b Y_i P_i^b >= P_i^b  for every b }.        (D_i)
```
### Theorem 1 (corrected trace reformulation; proved)

`Local-S` holds for all finite-dimensional data if and only if
```
(CTI)   sum_i f_i(H; R_i) <= 3 Tr(H)
```
holds for all `H >= 0` and all cyclic cross-orthogonal range families `{R_i^b}`.

**Proof.**
(`=>`) If CTI fails for some `{R_i^b},H`, choose for each `i` a maximizing (or near-maximizing) family `X_i^b` supported in `R_i^b` with `sum_b X_i^b <= H`. For `i != j` and `|b-b'|<=1`, `X_i^b X_j^{b'}=0` because the ranges are orthogonal. Thus `{X_i^b}` is a valid Local-S configuration with `T = sum_i sum_b Tr X_i^b = sum_i f_i > 3 Tr H`, contradicting Local-S.
(`<=`) Conversely, given any Local-S data, let `R_i^b = ran X_i^b`. The `X_i^b` are feasible for the per-message problem, so `sum_b Tr X_i^b <= f_i(H;R_i)`, and summing gives `T <= sum_i f_i(H;R_i) <= 3TrH` by CTI. ∎

### Proposition 2 (elementary bounds on `f_i`; proved)

Let `V_i = sum_b R_i^b` and `P_{V_i}` its projection. Then
```
f_i(H; R_i) <= min { Tr(H P_{V_i}),  sum_b Tr(H P_i^b) },    and    f_i(H) <= Tr(H).
```
For uniform `H=I_d`: `f_i <= min{dim V_i, sum_b rank R_i^b}`. If the ranges `R_i^b` are pairwise orthogonal, then `f_i(H) = Tr(H sum_b P_i^b)` and for `H=I_d`, `f_i = sum_b rank R_i^b = dim V_i`. If all `R_i^b = R`, then `f_i(H) = Tr(H P_R)` (for `H=I_d`, `f_i = rank R`).

**Proof.** `Y_i = P_{V_i}` is feasible in (D_i) because `P_i^b P_{V_i} P_i^b = P_i^b`; so `f_i <= Tr(H P_{V_i})`. Also `Y_i = sum_c P_i^c` is feasible: `P_i^b (sum_c P_i^c) P_i^b = P_i^b + sum_{c != b} P_i^b P_i^c P_i^b >= P_i^b`; its objective is `sum_c Tr(H P_i^c)`. This gives the second bound. When the ranges are pairwise orthogonal, the sum of projections `sum_b P_i^b` is itself a projection; the primal `X_i^b = P_i^b` and dual `Y_i = sum_b P_i^b` have equal trace, so both are optimal. ∎

**Interpretation.** `f_i(H;R_i)` is a **tracial-rank/fractional-packing value**: it is the minimal `H`-trace of a PSD matrix dominating all range projections `P_i^b`. For `H=I_d`, it is the minimal trace of a PSD `Y_i` with `<u|Y_i|u> >= 1` on every unit vector `u ∈ R_i^b`; equivalently the maximum total trace of a PSD decomposition of a contraction supported on the cyclic ranges. It replaces the false `dim V_i` bound of R2-B while remaining *exactly equivalent* to Local-S.

### Example: w19 family (SD false, CTI passes)

w19's `d=4` family has 7 messages, 14 rank-1 slots, column incidence
```
message 0: cols {3,4};  1:{0,4};  2:{6,2};  3:{1,4};  4:{5,6};  5:{0,1};  6:{3,2}.
```
Independent recheck (`outputs/check_w19_and_strip_sdp.json`): max forbidden inner product `1.19e-15` (float64), span dims `[1,2,2,2,2,2,2]`, `sum dim V_i = 13 > 12`. Solving the exact per-message SDP on those rays with `H=I_4` (CLARABEL primal, SCS agreement) gives
```
f_i = [1.000000, 1.274629, 1.130818, 1.885314, 1.184591, 1.051838, 1.788868],
sum_i f_i = 9.316058045410733  < 12 = 3d,   slack = 2.683941954589267.
```
So (i) `sum dim V_i > 3d` is only a failure of the loose dimension bound; (ii) the corrected value is well below `3d`; (iii) no strip-local counterexample is obtained. The per-message dual's explicit primal weights are in `outputs/r2_trace_inequalities.json`; note e.g. message 3 uses two lines with weights `0.942657` each, while message 0 has two parallel lines with weights `0.5,0.5` (effective trace `1`).

## 3. A new trace inequality on adjacent columns

Write `S^b := sum_i X_i^b` (column sums). Note `T = sum_b Tr S^b`.

### Lemma 3 (square-defect trace pair bound; proved)

For every `b`, `Tr S^b + Tr S^{b+1} <= Tr H`. Consequently `T <= (7/2) Tr H`.

**Proof.** Put `Y_i := X_i^b + X_i^{b+1} >= 0` and `V_b := sum_i Y_i = S^b+S^{b+1}`. Then `Y_i <= M_i <= H`, and for `i != j`, `Y_i Y_j = sum_{u,v in {b,b+1}} X_i^u X_j^v = 0` because all columns in `{b,b+1}` are within cyclic distance 1. Let `Q_i` be the projection onto `ran Y_i`; the `Q_i` are pairwise orthogonal, `Y_i <= Q_i H Q_i`, and
```
Tr V_b = sum_i Tr Y_i <= sum_i Tr(Q_i H Q_i) = Tr(H sum_i Q_i) <= Tr H.
```
Summing `Tr S^b + Tr S^{b+1}` over `b=0..6` gives `2T <= 7 Tr H`. ∎

The bound `7/2` is the exact optimum of the scalar LP `t_b >= 0, t_b+t_{b+1} <= Tr H` (take all `t_b=TrH/2`); so no argument using only `d(Q_b)>=0` can reach 3. The odd-cycle/integral/message structure is essential.

### Lemma 4 (adjacent overlap bound; proved, new)

For every `b`,
```
0 <= Tr(S^b S^{b+1}) <= (1/4) Tr(H^2).
```
**Proof.**
1. By cross-message orthogonality in adjacent columns,
   `S^b S^{b+1} = sum_i X_i^b X_i^{b+1}`, so `Tr(S^bS^{b+1}) = sum_i Tr(X_i^bX_i^{b+1}) >= 0` (traces of products of PSD matrices are nonnegative).
2. For PSD `A,B`, `(A-B)^2 >= 0` gives `Tr(A^2)+Tr(B^2) >= 2 Tr(AB)`, hence `4 Tr(AB) <= Tr((A+B)^2)`. Apply with `A=X_i^b`, `B=X_i^{b+1}` and sum:
   `Tr(S^bS^{b+1}) <= (1/4) sum_i Tr(Y_i^2)`, where `Y_i=X_i^b+X_i^{b+1}`.
3. We claim `sum_i Tr(Y_i^2) <= Tr(H^2)`. Since `Y_i Y_j=0` (`i!=j`), their ranges are pairwise orthogonal. Let `Q_i` be the range projections and `Y_i <= Q_i H Q_i`. For PSD `0 <= A <= B`, `Tr(A^2) <= Tr(B^2)`: indeed `Tr(BA) >= Tr(A^2)` from `Tr((B-A)A)>=0`, and Cauchy–Schwarz gives `Tr(BA) <= sqrt(Tr(B^2)Tr(A^2))`, so `Tr(A^2) <= Tr(B^2)`. Therefore
   `Tr(Y_i^2) <= Tr((Q_i H Q_i)^2) = Tr((H^{1/2}Q_iH^{1/2})^2)` (the two nonzero spectra agree).
   Set `A_i := H^{1/2}Q_iH^{1/2} >= 0`. Since the `Q_i` are pairwise orthogonal, `sum_i A_i = H^{1/2}(sum_i Q_i)H^{1/2} <= H`. Hence `Tr((sum_i A_i)^2) <= Tr(H^2)` (again by `0<=A<=B => Tr A^2<=Tr B^2`). Finally `Tr((sum_i A_i)^2) = sum_i Tr(A_i^2) + 2 sum_{i<j} Tr(A_iA_j) >= sum_i Tr(A_i^2)` because `Tr(A_iA_j)>=0` for PSD `A_i,A_j`. Combining gives `sum_i Tr(Y_i^2) <= Tr(H^2)`.
4. Substitute step 3 into step 2. ∎

Lemma 4 was verified numerically on the w19 optimal configuration (`outputs/r2_trace_inequalities.json`): all `Tr(S^bS^{b+1}) >= 0` and below `(1/4)Tr(H^2)=1`.

## 4. Why operator-norm, theta, and linear Fejér/SOS arguments fail

### 4.1 Exact theta(C7) obstruction to operator strengthenings

In Round 1 (`../round1/.../agents/qd-p1-w22/OPERATOR_PROOF_R2`'s predecessor `OPERATOR_PROOF.md`) we gave a valid `d=3` strip-local family: messages `i=b` at column `b` with `X_i^b=P_b=|u_b><u_b|`, where
```
u_b = (a cos(6πb/7), a sin(6πb/7), c),
a^2 = 1/(1+cos(π/7)),   c^2 = cos(π/7)/(1+cos(π/7)).
```
Adjacent `u_b` are exactly orthogonal, each message has budget `P_b<=I_3`, and `T=Tr sum_b P_b=7 <= 9=3TrH`. But
```
sum_b P_b = diag(7a^2/2, 7a^2/2, 7c^2),   7c^2 = 7 cos(π/7)/(1+cos(π/7)) = theta(C7) = 3.317667207394095... > 3.
```
So `S := sum_{i,b} X_i^b <= 3H` is false, and `sum_b P_b <= 3I` is false (independently of w20). The handle vector `e3` sees the theta eigenvalue `3.3177`; only the average/trace `7/3 = 2.333` is below 3. Any operator-norm bound or theta-level (handle-vector) argument is therefore **provably too strong**; the desired statement is genuinely a trace inequality.

### 4.2 Exact rational counterexample to `S^b <= H` and `V_Q <= H`

Even the trace pair bound's natural operator strengthening fails. In `d=2` take
```
H = [[1, -1/2], [-1/2, 1]],   X_1 = (3/4)|e1><e1|,   X_2 = (3/4)|e2><e2|,
```
and all other columns zero. Then `X_1,X_2 >=0`, `X_1X_2=0`, `H>=0` (eigs `1/2, 3/2`), and `H-X_1`, `H-X_2` are PSD with determinant exactly `0` (eigenvalues `0,5/4`), so each `X_i <= H` and each per-message budget holds. Yet
```
S = X_1+X_2 = (3/4) I_2,   H-S = [[1/4,-1/2],[-1/2,1/4]],   det(H-S) = -3/16 < 0,
```
so `S <= H` is false (eigenvalue `-1/4`), and with the adjacent column zero, `V_Q = S <= H` is false too. Meanwhile `Tr S = 3/2 <= 2 = Tr H` and `Tr H^2=5/2`, `(1/4)Tr H^2=5/8`, `Tr(S^bS^{b+1})=0`, so all trace statements hold. Verified exactly in `outputs/r2_operator_counterexample.json`. Thus any proof using an operator-order step `S^b <= H` or `V_Q <= H` must use additional message structure or is invalid.

### 4.3 Linear PSD dual / scalar Fejér relaxation cannot reach 3

The scalar relaxation that keeps only the square-defect trace bound `t_b + t_{b+1} <= Tr H` has optimum `7/2 TrH` (all `t_b = TrH/2`). Equivalently, a linear combination of the constraints `Tr(H - S^b - S^{b+1}) >= 0` with cyclic weights cannot give a coefficient `3` on `Tr H` and `-1` on each `Tr S^b` unless the weights are such that the sum of pair coefficients is `2` and the RHS coefficient is `7/2`; the LP dual optimum is `7/2`. The full Delsarte/theta/Fejér bound on the 7-cycle is `theta(C7)=3.3177>3`, as above; so linear Fourier/Fejér certificates are provably insufficient.

There is also a clean **linear PSD dual impossibility** for the actual message constraints. Suppose one tries to write
```
3 Tr(H) - sum_{i,b} Tr(X_i^b) = sum_i Tr(Z_i H) + sum_{i,b} Tr((Y_i^b - Z_i) X_i^b)
```
with `Z_i>=0` (multiplier of `H - sum_b X_i^b >=0`) and `Y_i^b>=0` (multiplier of `X_i^b>=0`). Matching the coefficient of every free `H` gives `sum_i Z_i = 3I`; matching every `X_i^b` gives `Y_i^b = Z_i - I >= 0`, hence `Z_i >= I` for every `i`. For `m >= 4`, `sum_i Z_i >= mI > 3I`, contradiction. So **any successful certificate must use the cross-message zero-product relations `X_i^bX_j^{b'}=0` and/or nonlinear moments** (a matrix-valued Fejér/SOS identity, not a linear PSD dual). No such certificate was found.

## 5. V_Q Gram/localizer PSD and tracial-rank inequalities

For a square `Q_b` on the strip, let `Y_i^b=X_i^b+X_i^{b+1}`, `V_b=S^b+S^{b+1}=sum_iY_i^b`. The degree-4 `V_Q` Gram localizer of the Round-2 VQ model is
```
K_V = [[ L_{H^2}, L_{H V_Q} ],
       [ L_{V_Q H}, L_{V_Q^2} ]]  >= 0,      L_{XY}[w,w'] = tau(w^† X Y w').
```
Fact: `K_V` is the Gram matrix of the vectors `{Hw}` and `{V_Qw}` in the Hilbert–Schmidt inner product, for **any** self-adjoint `H,V_Q`; hence it is automatically PSD for all actual operator data (and already for arbitrary self-adjoint matrices). Its `w=1` block is
```
[[Tr H^2, Tr(H V_Q)], [Tr(H V_Q), Tr(V_Q^2)]] >= 0,
```
i.e. only Cauchy–Schwarz `Tr(H^2)Tr(V_Q^2) >= Tr(H V_Q)^2`. In the exact rational `d=2` counterexample of §4.2, `V_Q=S=(3/4)I` is **not** dominated by `H`, yet this 2×2 Gram block is PSD (eigenvalues `0.16245`, `3.46255`). Therefore `K_V>=0` cannot imply the operator inequality `V_Q<=H`, nor by itself give the strip bound. Its usefulness is confined to the *truncated* degree-4 SDP where the full moments `L_{HV_Q}`, `L_{V_Q^2}` were absent; analytically, every consequence of `K_V` is already a true Gram/Cauchy–Schwarz inequality.

Other valid localizers (`L_{V_Q^2}`, `L_{(H-V_Q)^2}`) are compressions of `K_V` and add nothing beyond it. The natural **tracial-rank** refinement is not a matrix-rank inequality but the SDP quantity `f_i(H;R_i)` of §2: it is the minimum trace of a PSD matrix dominating the range projections (equivalently a fractional packing value), and it is exactly the corrected replacement for `dim V_i`. We did not prove `sum_i f_i(H) <= 3TrH`; CTI remains open (and is equivalent to Local-S).

## 6. Numerical probes (all light; non-proofs)

All outputs under `outputs/`:

- `check_w19_and_strip_sdp.json` and `r2_trace_inequalities.json`: independent recheck of w19 (`max forbidden inner product 1.19e-15`, `sum dim V_i=13`), exact ray SDP `T=9.316058045410733` at `H=I_4`, per-message `f_i` listed in §2; CLARABEL primal matched by SCS; adjacent diagnostics of Lemma 4 and operator eigen-diagnostics.
- `r2_operator_counterexample.json`: exact rational `d=2` counterexample to `S<=H` / `V_Q<=H`, and PSD Gram block despite non-domination.
- `search_CTI.json` (`scripts/search_CTI.py`): light random search over `C7`-cross-orthogonal rank-1 subspace families for `sum f_i > 3d`. 32 patterns across `(d,m) in {(4,7),(4,8),(5,8),(5,9)}`; only one feasible pattern found (`d=5,m=8`, loss `9.6e-27`, `sum dim V_i=13`, `sum f_i=10.6423 < 15=3d`, ratio `2.1285`). All other random patterns were infeasible at the orthogonality loss threshold. This is a tiny inconclusive non-finding, not evidence of a proof.

## 7. Assumptions broken and proof-status ledger

| Attempt / claim | Status | Assumption it breaks or needs | Evidence |
|---|---|---|---|
| Commuting/diagonal protocol `T<=3` (prior R2-A; w08) | proved | assumes simultaneous diagonalizability of `H` and all effects | prior reports; §0 |
| Uniform-`H` dimension bound SD `sum dim V_i<=3d` | **FALSE for d>=4** | sufficient but not necessary; ignores per-message overlap/budget | w19; rechecked §2, `check_w19_and_strip_sdp.json` |
| Corrected trace inequality CTI `sum f_i<=3TrH` | **equivalent to Local-S; OPEN** | no commutativity, arbitrary `H`; replaces dim by tracial SDP value `f_i` | Theorem 1 |
| `T<=Tr(H sum Q_i^b)` | proved, not sharp | weak for general `H`; d=2 family gives 4 vs 3 (Round 1) | Round-1 notes |
| `S^b <= H` / `V_Q <= H` | **FALSE** | operator-order strengthening invalid | exact rational d=2 counterexample §4.2 |
| `sum X_i^b <= 3H` / `sum P_b <= 3I` | **FALSE** | operator-norm/theta bound too strong; handle eigenvalue is `theta(C7)=3.3177` | exact `d=3` orthogonal representation §4.1; w20 |
| `Tr S^b+Tr S^{b+1} <= TrH`, hence `T<=7/2 TrH` | proved | ignores odd-cycle/message structure | Lemma 3 |
| `0<=Tr(S^bS^{b+1}) <= (1/4)TrH^2` | **proved (new)** | trace-valued operator-product inequality; no operator-order claim | Lemma 4; verified numerically |
| Linear PSD dual from `X>=0, H-M_i>=0` | **impossible m>=4** | must use zero-product relations/nonlinear moments | §4.3 coefficient match |
| Scalar/Fejér/theta column-only argument | cannot reach 3 | LP optimum `7/2`; theta `3.3177` | §4.3 |
| `K_V` Gram/localizer PSD alone | tautological for any `H,V`; no standalone strip bound | truncation artifact; scalar block only Cauchy–Schwarz | §5 |
| Tracial rank `f_i` formulation | corrected, **open** to prove `sum f_i<=3TrH` | uses per-message SDP dual, no dimension overcount | Theorem 1 |
| General strip inequality `Tr V_P<=3` | **OPEN** | no proof, no counterexample | this report |
| `alpha*(C7⊠2)<=10` | **not claimed** | depends on open strip/global certificate | this report |

**Closed-bucket check:** this work remains entirely in the quantum `C7⊠C7` Gap strip sub-track. No closed Bucket 1–37 mechanism, no classical spectral bound, no circulant/skew-circulant/Bragg frame, no unreduced K-lift re-solve, no P3^d/T4/POD1C route is revived. Protected paths untouched; no git; no installs; no GPU.

## 8. Files and reproduction

Agent directory: `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w22/`.

- `OPERATOR_PROOF_R2.md` (this file)
- `README.md`, `submission.json`
- `scripts/check_w19_and_strip_sdp.py` → `outputs/check_w19_and_strip_sdp.json`
- `scripts/r2_trace_inequalities.py` → `outputs/r2_trace_inequalities.json`
- `scripts/r2_operator_counterexample.py` → `outputs/r2_operator_counterexample.json`
- `scripts/search_CTI.py` → `outputs/search_CTI.json`

Environment for every run:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<script>.py
```
No `__pycache__`/`.pyc`/binaries left. w19 inputs read-only from `../qd-p1-w19/`; all writes confined to this agent directory. No SCS-only claims: the w19 ray SDP is a numerical diagnostic (CLARABEL primal, SCS agreement); the only exact certificate-like claims here are algebraic proofs and the exact rational counterexample.
