# Operator-algebraic proof attempt for the Gap strip inequality

**Agent:** `qd-pod1/qd-p1-w22` (Pod 1, Gap Lemma strip sub-track)  
**Tree / task:** `tree-a7e8c2de89848c9d` / shared `task-35`  
**Campaign:** `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/`  
**Assignment:** operator-algebraic proof attempt for the general Gap strip inequality `Tr V_{P_a} <= 3` (general PSD effects, `C7⊠C7` protocol); Naimark/uniform-`H` normal form, matrix-valued Fejér/Hales, SOS in effects, Clifford/Heisenberg–Weyl `d=7`, or dual SDP certificate with exact rational PSD matrices.

## 0. Bottom line (honest status)

- **The general strip inequality `Tr V_{P_a} <= 3` remains OPEN.** This seat did not prove it, did not find a counterexample, and did not produce a rational/SOS dual certificate. No `alpha*(C7⊠2) <= 10` claim is made.
- **Proved / re-verified here:**
  1. Exact local (strip) reformulation: `Tr V_{P_a} = sum_{i,b} Tr X_i^b` with `X_i^b = A_i^{(a,b)}+A_i^{(a+1,b)} >= 0`, `sum_b X_i^b <= H`, and `X_i^b X_j^{b'}=0` for `i != j`, `|b-b'|_cyc <= 1`.
  2. **Range-projection trace reduction:** with `Q_i^b` the orthogonal projection onto `ran X_i^b`, `T <= Tr(H sum_{i,b} Q_i^b)`.
  3. **New C7-covariant normal form (symmetrization lemma):** every strip-local configuration can be column-averaged, at the cost of a 7-fold register, to a shift-covariant configuration on `C^d ⊗ C^7` with the same `T`, same trace of `H`, and all orthogonality constraints preserved. This gives a `Z7`-covariant normal form without assuming commutativity.
  4. **Uniform-`H` reduction (same as prior R2-B, re-derived):** for `H = I_d/d`, `T <= (1/d) sum_i dim V_i`, where `V_i = sum_b ran X_i^b`, so the subspace-dimension inequality (SD) `sum_i dim V_i <= 3d` is sufficient.
  5. **Sharpness at `3` for every `d`:** a new explicit 3-message `C7`-cyclic construction with ranges split across `U ⊕ U^perp` saturating `T = 3 Tr H` for every `d >= 1` (and hence `3` is the exact optimal strip-local constant if the inequality is true).
- **New obstructions (exact, verified):**
  - The natural **operator strengthening `sum_{i,b} X_i^b <= 3H` is FALSE** even for valid strip-local configurations: the `C7` orthogonal representation in `d=3` gives a valid projection family whose sum has top eigenvalue exactly `theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 3.317667... > 3`, while its trace is `7 <= 9`. Any proof must use the trace and cannot go through an operator-norm bound.
  - The **projection-sum operator bound `sum_{i,b} Q_i^b <= 3I` is FALSE** for projection support families satisfying all cross-message orthogonality relations: an explicit `d=2`, 4-message family has `sum Q = 4 I_2`.
  - Consequently the **range-projection trace bound `T <= Tr(H sum Q)` is too weak** for general `H` (for normalized `H=I_2/2` the same family gives only `T <= 4`, not `3`).
  - A single Naimark dilation of the individual POVMs does not preserve cross-message orthogonality; no joint dilation/uniform-`H` normal form was constructed.
- **Subspace probes:** a small new numerical probe (`scripts/probe_subspaces.py`) tested random rank-1 support patterns in `d=3, m=4` (12 patterns) and found no feasible `sum dim V_i > 3d`. Two further settings (`d=3,m=5`, `d=4,m=4`) hit the light time budget before any trial. This is a tiny inconclusive non-finding, not proof; it is consistent with prior w07/w08/w10 searches.

## 1. Gap Lemma reduction (setting)

Let `A_i^{(a,b)} >= 0` (`i=1..m`, `(a,b) ∈ Z7 × Z7`) be a quantum protocol for `C7 ⊠ C7` on a Hilbert space `C^d`, with `Tr H = 1` and
- `sum_{a,b} A_i^{(a,b)} = H` for every message `i`;
- `A_i^{(a,b)} A_j^{(c,d)} = 0` whenever `i != j` and the sites are confusable (`|a-c|_cyc <= 1` and `|b-d|_cyc <= 1`).

For a `2×2` square `Q`, put `V_Q = sum_{i,u ∈ Q} A_i^u`, `R_Q = H - V_Q`, `d(Q) = Tr R_Q = 1 - Tr V_Q`. Then `sum_Q d(Q) = 49 - 4m` (each site lies in four squares).

Fix the row pair `P_a = {a,a+1} × Z7` and set `V_{P_a} = sum_{i,u ∈ P_a} A_i^u`. Each site of `P_a` lies in exactly two squares `Q_{a,b} = {a,a+1} × {b,b+1}`, so
```
sum_b Tr V_{Q_{a,b}} = 2 Tr V_{P_a},
S_a := sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a},
D := sum_a S_a = 49 - 4m == 1 (mod 4).
```
At `m = 11`, `D = 5`. If `S_a >= 1` for every row pair then `D >= 7`, hence `D >= 9` (since `D ≡ 1 mod 4`), contradiction. Therefore:
> **Sufficient target.** `Tr V_{P_a} <= 3` for every row pair and every protocol implies `alpha*(C7⊠2) <= 10`.

This is exactly the prior Gap strip target (ROUPER_REPORT_R2 §4; w07 R2-A/R2-B; w08; w10).

## 2. Strip-local aggregation and the local inequality

For a fixed row pair `P_a`, define the column effects
```
X_i^b := A_i^{(a,b)} + A_i^{(a+1,b)} >= 0,   M_i := sum_b X_i^b <= H.
```
Every pair of rows in `{a,a+1}` has cyclic distance `<= 1`, so for `i != j` and `|b-b'|_cyc <= 1` every `A_i^{(r,b)} A_j^{(r',b')}` vanishes and
```
X_i^b X_j^{b'} = 0  (i != j, |b-b'|_cyc <= 1).                       (L1)
```
Also `Tr V_{P_a} = sum_{i,b} Tr X_i^b`. Hence the following **local strip inequality** implies the Gap strip inequality:
```
(Local-S):  For every Hilbert space, all PSD X_i^b (i in I, b in Z7) and PSD H with Tr H = 1,
            sum_b X_i^b <= H  (all i),  X_i^b X_j^{b'} = 0 (i != j, |b-b'|_cyc <= 1)
            =>  T := sum_{i,b} Tr X_i^b <= 3.
```
`Local-S` is a relaxation of the global protocol (it forgets the rest of the torus), so proving it closes the Gap; disproving it does not by itself refute the Gap Lemma.

### 2.1 Range-projection lemma (proved)

Let `Q_i^b` be the orthogonal projection onto `ran X_i^b`. Then:
1. `Q_i^b Q_j^{b'} = 0` for `i != j`, `|b-b'|_cyc <= 1` (orthogonal ranges from (L1)).
2. `X_i^b <= Q_i^b H Q_i^b`. Indeed `X_i^b = Q_i^b X_i^b Q_i^b <= Q_i^b H Q_i^b`, because for `v ∈ ran Q_i^b` one has `<v|X_i^b|v> <= <v|H|v>`, and on the complement both sides vanish.
3. Therefore `Tr X_i^b <= Tr(Q_i^b H Q_i^b) = Tr(H Q_i^b)`, and
   ```
   T <= Tr(H sum_{i,b} Q_i^b).                                       (RP)
   ```
This is valid for arbitrary `H` (no uniformity or commutativity assumed). It reduces `Local-S` to a weighted projection-sum bound. Unfortunately the unweighted operator bound `sum Q_i^b <= 3I` is **false** (§4.2), and even the trace form (RP) is too weak for general `H` (§4.3).

## 3. Normal forms: what can and cannot be assumed

### 3.1 C7-covariant symmetrization (new, proved)

Let `K = C^d ⊗ C^7` with orthonormal column register `|t>`, `t ∈ Z7`, and let `S|t> = |t+1>`. Define
```
tilde X_i^b := (1/7) sum_{t ∈ Z7} X_i^{b+t} ⊗ |t><t|,
tilde H     := H ⊗ I_7 / 7.
```
Then:
- `tilde X_i^b >= 0`, `Tr tilde H = Tr H = 1`, and `tilde H >= sum_b tilde X_i^b` for each `i` (because `sum_b X_i^{b+t} = M_i <= H` for every `t`).
- `S tilde X_i^b S^{-1} = tilde X_i^{b+1}`: a shift-covariant configuration.
- Cross-message orthogonality is preserved:
  ```
  tilde X_i^b tilde X_j^{b'} = (1/49) sum_t X_i^{b+t} X_j^{b'+t} ⊗ |t><t| = 0
  ```
  for `i != j`, `|b-b'|_cyc <= 1`, since `|(b+t)-(b'+t)| = |b-b'|`.
- Total trace is unchanged: `sum_{i,b} Tr tilde X_i^b = sum_i Tr M_i = T`.

So **without loss of generality the local problem may be assumed `Z7`-covariant under a unitary shift on an enlarged space**, for arbitrary `H`. This is a genuine normal-form reduction that the commuting/diagonal proof (R2-A) does not use. However, it does **not** make the `tilde X_i^b` commute with `S` or with each other; the seed operators `tilde X_i^0` remain general PSD matrices. In Fourier-block language the problem is still a noncommutative operator problem, so this normal form alone does not close `Local-S`. It is the natural starting point for a matrix-valued Fejér/Hales or Clifford/Heisenberg–Weyl argument.

### 3.2 Uniform-`H` reduction to subspace dimensions (re-derived; prior R2-B)

Assume `H = I_d/d`. For each message `i`, let `R_i^b := ran X_i^b ⊆ C^d` and `V_i := sum_b R_i^b`. Then `M_i = sum_b X_i^b <= I_d/d`, so all eigenvalues of `M_i` are `<= 1/d`, and
```
Tr M_i <= rank(M_i)/d <= dim(ran M_i)/d <= dim V_i/d.
```
Summing over `i`:
```
T <= (1/d) sum_i dim V_i.                                          (UH)
```
Here `R_i^b ⊥ R_j^{b'}` for `i != j`, `|b-b'|_cyc <= 1` (ranges of orthogonal effects). Thus the following **Subspace-Dimension inequality** is sufficient for `Local-S` under uniform `H`:
```
(SD):  For subspaces R_i^b <= C^d (i=1..m, b ∈ Z7) with R_i^b ⊥ R_j^{b'}
       for all i != j and |b-b'|_cyc <= 1, putting V_i = sum_b R_i^b,
       one has  sum_i dim V_i <= 3 d.
```
`SD` remains **open** in this generality. Special cases: one projection per column (`R_i^b=0` except one `i` per `b`) with `d <= 3` is proved exactly by the prior saturated-edge closure (w10), and equality `3d` is attained for all `d`; general multi-message spans (`dim V_i` can count a direction in several messages at columns at distance `>= 2`) are not covered by that classification.

### 3.3 Naimark dilation and non-uniform `H`

A standard Naimark dilation applied separately to each message's POVM/rescaled family `{H^{-1/2} X_i^b H^{-1/2}}_b` uses a different isometry for each message; the zero products `X_i^b X_j^{b'} = 0` do not imply that the dilated projections for different messages are orthogonal. We did not find a **joint** Naimark dilation that turns arbitrary `H` into a scalar multiple of the identity while preserving all (L1) relations. Thus we have **no reduction of arbitrary `H` to uniform `H`**. The C7-covariant symmetrization §3.1 is the only general-`H` normal form proved here.

## 4. Sharpness and exact obstructions

### 4.1 Sharpness: exact `Tr V_P = 3 Tr H` for every `d` (new explicit family)

Write `C^d = U ⊕ U^perp` with `dim U = d1`, `dim U^perp = d2`, `d1+d2=d`. Let `P_U, P_W` be the orthogonal projections. Take `H = I_d` (unnormalized; target `T <= 3 Tr H = 3d`) and three messages `A,B,C` with column effects (all zero unless listed):
```
A: X_A^0 = P_U,   X_A^3 = P_W;
B: X_B^1 = P_W,   X_B^2 = P_U;
C: X_C^4 = P_U,   X_C^6 = P_W.
```
Checks:
- Each message sums to `P_U + P_W = I_d = H`: `M_A=M_B=M_C=H`.
- Cross-message orthogonality for same/adjacent columns: all nonzero ranges on adjacent/equal columns of different messages are `U` vs `U^perp`:
  `col0 U` adjacent to `col1 U^perp` and `col6 U^perp`; `col2 U` adjacent to `col3 U^perp`; `col3 U^perp` adjacent to `col4 U`; `col1 U^perp` adjacent to `col2 U` (same message B); `col4 U` and `col5 (zero)`; `col6 U^perp` adjacent to `col0 U`. Same-column supports are single messages.
- `T = Tr(P_U+P_W)+Tr(P_W+P_U)+Tr(P_U+P_W) = 3d = 3 Tr H`.

Column ranks are `[d1, d2, d1, d2, d1, 0, d2]`, sum `3d`. This proves the local constant `3` cannot be replaced by any smaller number, for every `d`. Verified numerically exactly (float64 residual `0.0`) for `d=1..6` in `outputs/obstructions_check.json` (section C). It complements the prior d=4 equality pattern `[1,2,2,2,1,2,2]`.

### 4.2 Obstruction 1: the operator strengthening `sum X <= 3H` fails (exact `theta(C7)`)

Even for valid strip-local data, the strong operator inequality `S := sum_{i,b} X_i^b <= 3H` is **false**. Take `d=3`, `H=I_3` and the seven rank-1 projections `P_b = |u_b><u_b|`, `b ∈ Z7`, where
```
u_b = ( a cos(6 pi b/7), a sin(6 pi b/7), c ),
a^2 = 1/(1 - cos(6pi/7)) = 1/(1 + cos(pi/7)),
c^2 = -cos(6pi/7)/(1 - cos(6pi/7)) = cos(pi/7)/(1 + cos(pi/7)).
```
Then `<u_b, u_{b+1}> = a^2 cos(6pi/7) + c^2 = 0` for every cyclic adjacent pair. Assign message `i=b` to column `b` with `X_i^b = P_b` only. All cross-message confusable products vanish, `sum_b X_i^b = P_b <= I_3`, so this is a valid local configuration with `T = Tr sum_b P_b = 7 <= 9 = 3 Tr H`.

But `S = sum_b P_b = diag(7a^2/2, 7a^2/2, 7c^2)` has top eigenvalue
```
7 c^2 = 7 cos(pi/7)/(1+cos(pi/7)) = theta(C7) = 3.317667207394095... > 3 = lambda_max(3H).
```
So `S <= 3H` fails; only the trace statement survives. This is the exact operator-level face of the prior observation `theta(strip)=theta(C7)>3` (w10). Consequences:
- any proposed proof via an operator inequality `S <= 3H`, or via a dual test matrix with norm bound, must fail;
- the theorem, if true, is genuinely a **trace** inequality exploiting the per-message budgets.

Verified in `outputs/obstructions_check.json` (section B): adjacent dots `<= 5.6e-16`, eigenvalues `[1.8412, 1.8412, 3.3176672]`, trace `7.0`.

### 4.3 Obstruction 2: the projection-sum operator bound `sum_{i,b} Q_i^b <= 3I` fails

The range-projection reduction (RP) would close `Local-S` if `sum_{i,b} Q_i^b <= 3I` held for all projection families satisfying the cross-message zero products. It does not.

Take `d=2`, standard basis `e1,e2`, `P1=|e1><e1|`, `P2=|e2><e2|`, and four messages (nonzero entries only):
```
A: Q_A^0=P1, Q_A^1=P1, Q_A^2=P2;
B: Q_B^0=P2, Q_B^6=P2;
C: Q_C^3=P1, Q_C^4=P2;
D: Q_D^5=P1.
```
All cross-message products for same/adjacent columns vanish:
- column 0: A(P1) ⊥ B(P2); col 1: A only; col 2: A only; col 3: C only; col 4: C only; col 5: D only; col 6: B only.
- adjacent columns: (0,1) B(P2)⊥A(P1); (1,2) same message A; (2,3) A(P2)⊥C(P1); (3,4) same message C; (4,5) C(P2)⊥D(P1); (5,6) D(P1)⊥B(P2); (6,0) B(P2)⊥A(P1).
Yet
```
sum_{i,b} Q_i^b = diag(4,4) = 4 I_2 > 3 I_2.
```
The message spans are `V_A=V_C=C^2`, `V_B=span(e2)`, `V_D=span(e1)`, so `sum_i dim V_i = 2+1+2+1 = 6 = 3d` — the trace/dimension bound is not violated. The gap `sum rank Q_i^b = 8` versus `sum dim V_i = 6` is exactly the repeated-direction effect within a single message (e.g. message A uses `e1` at two adjacent columns), which the per-message budget constrains but the naive projection sum ignores. Verified in `outputs/obstructions_check.json` (section A).

### 4.4 Obstruction 3: the range-projection trace bound is too weak for general `H`

Using the same `d=2` family with the valid normalization `H=I_2/2` (`Tr H=1`), (RP) gives only
```
T <= Tr(H sum Q) = Tr((I_2/2)(4 I_2)) = 4 > 3.
```
So the proved reduction (RP) is not sharp for arbitrary (even scalar) `H`. For uniform `H`, the sharper aggregate-rank argument (UH) avoids counting repeated column projections, but requires the open `SD` inequality. For non-uniform `H` no sharp reduction was found.

### 4.5 Subspace probe (tiny, inconclusive)

`scripts/probe_subspaces.py` optimizes rank-1 Stiefel frames for random binary active-slot patterns in the `SD` problem (minimizing `sum ||F_a^dag F_b||_F^2` over forbidden pairs `i != j`, `|b-b'|<=1`). Captured in `outputs/probe_subspaces.json`:
- `d=3, m=4`: 12 random patterns evaluated; **0 feasible** (loss `<1e-14`); smallest loss `4.64e-9`; a light follow-up re-optimization of that trial (8 restarts x 5000 iters) reached loss `1.39e-18` and is feasible with span dims `[2,2,2,1]`, sum `7 <= 9` (recorded in `outputs/probe_followup.json`).
- `d=3, m=5` and `d=4, m=4`: 0 trials completed before the light time budget.
This is a numerical non-finding only; it does not prove `SD`. Prior w07/w10 searches (d=3 `>3d` patterns, d=4 29 excess patterns) also found none for the one-projection-per-column subfamily.

## 5. What would close the proof; mechanism vs. closed assumptions

### 5.1 Sufficient statements still open

1. **Uniform-`H` route:** prove `SD` (`sum_i dim V_i <= 3d` for cyclic cross-orthogonal range families). This would close the gap for uniform `H`; then a separate reduction of arbitrary `H` (or a proof directly for general `H`) is needed.
2. **General-`H` weighted route:** prove a dimension/trace inequality for arbitrary `H` that does not overcount repeated ranges (unlike (RP)).
3. **C7-covariant / matrix-valued Fejér–Hales certificate:** in the normal form of §3.1, seek a matrix-valued positive-definite (Fejér) kernel over `Z7`, or a noncommutative sum-of-squares identity, whose trace yields `3 Tr H - T >= 0`. The exact `theta(C7)` obstruction (§4.2) rules out certificates that only establish an operator inequality `3H - S >= 0`; the certificate must be trace-valued and use the per-message budget explicitly.
4. **Exact rational/SOS dual certificate:** for a finite `d` one could formulate a noncommutative moment/SOS relaxation of `Local-S` (or of `SD`), solve with CLARABEL to locate a dual, and rationalize/interval-certify it. **None was produced here.** Any such certificate must map to the local inequality or to the Gap SDP; a float `T` value without an exact PSD identity is not a proof.

### 5.2 Closed assumptions and which assumptions the new mechanisms break

- **Commuting/diagonal proof (prior R2-A; w08):** assumes `H` and all effects are simultaneously diagonalizable. The present C7-covariant normal form (§3.1) removes the need for a common eigenbasis and works for arbitrary noncommuting PSD effects and arbitrary `H`. It breaks the **simultaneous-diagonalizability** assumption, but it does not by itself produce the needed trace bound. The residual obstruction is noncommutative operator geometry.
- **Uniform-`H` reduction (prior R2-B):** assumes `H = I_d/d`. No Naimark or other dilation reducing general `H` to this form was proved; the individual-POVM Naimark dilation fails to preserve cross-message orthogonality. So uniform `H` remains an **unclosed assumption**.
- **One-projection-per-column theorem (prior w10/w08):** concerns `P_b P_{b+1}=0` for one projection per column and only proves rank sum `<=3d` for `d<=3`. The message problem has multiple orthogonal projections per column and per-message spans `V_i`; the new `d=2` example (§4.3) shows the natural operator projection-sum generalization is false, so the one-projection theorem cannot be lifted naively.
- **Pool/closed-Bucket 1–37 check:** this work stays entirely inside the quantum `C7⊠C7` Gap Lemma / strip-local operator problem. It revives no closed classical spectral bucket (1–37), no `POD1C`, no `T4` variance floor, no pure/skew‑circulant or Bragg-frame search, and no un-reduced degree-4 K-lift solve. The `theta(C7)` value appearing in §4.2 is the known closed theta barrier, used only as an obstruction to a proposed operator strengthening.

## 6. Evidence ledger and reproduction

All files under `runs/round1/pod1_quantum_upper/agents/qd-p1-w22/` only. No git, no packages installed, no GPU (`CUDA_VISIBLE_DEVICES=""`), Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, no `__pycache__`/`.pyc`.

| Claim | Status | Evidence |
|---|---|---|
| `S_a = 7 - 2 Tr V_{P_a}`, `D = 49-4m`, `m=11 => D=5` | proved (exact algebra) | §1; prior gap_operator.json |
| Local reformulation `X_i^b=A_i^(a,b)+A_i^(a+1,b)`, `X_i^b X_j^b'=0` on edges | proved | §2 |
| `T <= Tr(H sum Q_i^b)` (range-projection reduction) | **proved here** | §2.1 |
| C7-covariant symmetrization normal form | **proved here** | §3.1 |
| Uniform-`H`: `T <= (1/d) sum dim V_i` | **proved (re-derived)** | §3.2, matches prior R2-B |
| `SD`: `sum_i dim V_i <=3d` general | **OPEN** | no proof; probes non-finding |
| Sharp equality `T=3 Tr H` for all `d` | **proved, verified** | §4.1, `outputs/obstructions_check.json` C |
| Operator `sum X <= 3H` | **REFUTED** | §4.2, `obstructions_check.json` B |
| Projection sum `sum Q_i^b <= 3I` | **REFUTED** | §4.3, `obstructions_check.json` A |
| Range-projection trace bound sharpness | **REFUTED for general H** | §4.4 |
| General strip inequality `Tr V_P <= 3` | **OPEN** | no proof, no counterexample |
| `alpha*(C7⊠2) <= 10` | **not claimed** | depends on open strip inequality |

**Reproduce:**
```
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w22
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/obstructions_check.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/probe_subspaces.py outputs/probe_subspaces.json
```
`outputs/obstructions_check.json` is the captured light check; `outputs/probe_subspaces.json` is the captured probe. No independent Pod-6 audit of these notes has occurred before SYNC_01.
