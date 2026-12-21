# GAP_STRIP_VQ — V_Q Gram localizer and the Gap strip inequality

**Agent:** `qd-pod1/qd-p1-w18` (Round 2, task-41; same roster)
**Tree:** `tree-a7e8c2de89848c9d`
**Write scope:** `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w18/` only
**Inputs read:** `VQ_MODEL_INTERFACE.md`; Round-1 `qd-p1-w19`/`qd-p1-w20`
reports and extremal data; Round-2 `qd-p1-w19/outputs/exact_d4_sum13.json`
and `d4_sum13_real_construction.json`; prior Hales definition in the
read-only prior campaign (`lq-p4u-w07/gap_operator.py`).

---

## 0. Bottom line (honest)

**The V_Q Gram localizer `K_V >= 0`, and all scalar trace consequences we
could extract from it, do NOT prove the Gap strip inequality
`Tr V_{P_a} <= 3` / `S_a >= 1` for `d >= 4`.** No counterexample to the
strip inequality was produced either; the general statement remains open.
What is proved and tested here:

1. Exact scalar consequences of `K_V` (Sections 2–3):
   * for `w = 1`, `K_V` compresses to the 2×2 PSD matrix
     `[[a,b],[b,c]]`, giving the Cauchy–Schwarz inequality
     `a c >= b^2`, where `a = tau(H^2)`, `b = tau(H V_Q)`,
     `c = tau(V_Q^2)`; equivalently
     `Tr(H^2) Tr(V_Q^2) >= Tr(H V_Q)^2`;
   * the Schur complement `L_{V_Q^2} >= L_{V_Q H} L_{H^2}^† L_{H V_Q}`;
   * protocol inequalities `c <= b <= a`, i.e.
     `tau(V_Q^2) <= tau(H V_Q) <= tau(H^2)`, so
     `b^2/a <= c <= b <= a`;
   * the strip-sum inequality `Tr(H V_{P_a}) <= (7/2) Tr(H^2)`. For uniform
     `H = I_d/d` this is only the known trivial `Tr V_{P_a} <= 7/2` following
     from `d(Q) >= 0`; it does **not** reach `3`.
2. **Exact obstruction (Section 4).** Scalar `K_V` at `w=1` is saturated by
   any commuting proportional pair `V_Q = lambda H`. The exact m=11 symmetric
   average point `d=4`, `H=I_4/4`, `V_Q=(44/49)H=(11/49)I_4` has
   `a=1/16`, `b=11/196`, `c=121/2401` with `a c = b^2` exactly,
   `c <= b <= a`, and `tau(V_Q)=44/(49·4)`. Replicated on all squares it gives
   `Tr V_{P_a} = 22/7 > 3`. Thus no scalar trace consequence of `K_V` can
   exclude the m=11 symmetric average. Hales **saturates** the determinant on
   occupied squares (`a=b=c=1`, `ac-b^2=0`), so no strict-determinant bound
   can be used either.
3. **Numerical tests on all three requested extremal configurations**
   (Section 5, `outputs/vq_config_tests.json`):
   * **Hales n=7** (`d=1,m=10`): strip masses `[3,3,3,3,3,2,3]`, `S_a` and
     `D=9`; all squares have `V_Q in {0,1}`, scalar `K_V` PSD and saturated;
     strip inequality holds.
   * **w20 d=7 cyclic-projection witness**: `w=(4,15,-5,15,0,5,10)`,
     `P_b=U^b|w><w|U^{-b}/616`, `P_b P_{b+1}=0`, `sum rank=7`,
     `lambda_max(sum P_b)=22/7>3` (operator bound fails). With the strip-local
     normalization `H=I_7/7`, `V_Q=(P_0+P_1)/7`: `a=1/49`, `b=c=2/343`,
     `ac-b^2=10/117649>0`, and strip mass `=1<=3`. The operator-level
     failure is invisible to scalar `K_V`.
   * **w19 d=4 sum13 counterexample** (subspace-dimension lemma refutation):
     dims `[1,2,2,2,2,2,2]`, sum `13>12`. Converting its lines to actual
     strip-local PSD effects with `H=I_4/4` gives maximum
     `sum_i sum_b Tr C_i^b = 2.0136823761422904 < 3` (per-message SDP, exact
     two-line formula `1/(2(1+|cos theta|))`; solver agrees to ~1e-9). So the
     known SDL counterexample is **not** a strip-local counterexample
     (`Tr V_P <= 3` holds there), and scalar `K_V` is satisfied.
4. **Conceptual obstruction:** `K_V` is the Gram matrix of `{H w, V_Q w}` in
   the Hilbert–Schmidt inner product for a tracial state; it is PSD for *any*
   self-adjoint operators `H,V_Q` and any operators `w in W`. Hence no actual
   operator configuration can violate `K_V`; it only restricts moment
   relaxations whose entries are not operator-realizable. Extracting the
   strip inequality requires the full joint degree-4 moment constraints (and
   the multi-message/multi-square geometry); the scalar compressions at `w=1`
   alone are operator Cauchy–Schwarz and cannot see the Gap bound.

No `alpha*(C7⊠2) <= 10` claim is made in this seat.

---

## 1. Setup and notation (from `VQ_MODEL_INTERFACE.md`)

Let `G = C7 ⊠^2` on `Z_7^2`, confusable `u ~ v` iff cyclic coordinate
distances `<= 1`. A protocol has `H >= 0`, `Tr H = 1`, effects
`A_i^u >= 0` (`i=0..m-1`), `sum_u A_i^u = H`, and
`A_i^u A_j^v = 0` for `i != j`, `u ~ v`. Put `tau(X) = Tr(X)/d`
(`tau(1)=1`).

Fix the 2×2 clique `Q0 = {(0,0),(0,1),(1,0),(1,1)}` and define
```
B_i := B_i(Q0) = sum_{u in Q0} A_i^u >= 0,
V_Q := sum_i B_i .
```
Then:

* `0 <= B_i <= H` (the complement `H - B_i = sum_{u not in Q0} A_i^u >= 0`);
* `B_i B_j = 0` for `i != j` (all vertices of `Q0` are mutually confusable),
  hence `V_Q^2 = sum_i B_i^2`;
* `tau(A_i^u) = p = 1/(49d)` after symmetry averaging; hence for
  `m=11`, `tau(V_Q) = 4m p = 44/(49d)`;
* `H = sum_u A_i^u` (for any message `i`) and `V_Q = sum_{i,u in Q0} A_i^u`,
  so **`H, V_Q` both belong to `W = span{1} ∪ {A_{j,x}}`** (dim `540` at
  `m=11`).

For self-adjoint operators `X,Y`, define the Gram matrix on `W` by
```
L_{XY}[w,w'] := tau(w^† X Y w') .
```
Then `K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] >= 0` is the Gram
matrix of the vectors `{H w, V_Q w : w in W}` in the Hilbert–Schmidt inner
product `⟨U,V⟩=tau(U^† V)`.

---

## 2. Scalar consequences of `K_V` (proved)

### Lemma 1 (2×2 compression)
For every `w in W`,
```
[[ tau(w^† H^2 w),         tau(w^† H V_Q w) ],
 [ tau(w^† V_Q H w),       tau(w^† V_Q^2 w) ]] >= 0 ,
```
equivalently
```
tau(w^† H^2 w) tau(w^† V_Q^2 w) >= |tau(w^† H V_Q w)|^2 .        (2.1)
```
In particular at `w=1`:
```
a c >= b^2 ,   a = tau(H^2), b = tau(H V_Q), c = tau(V_Q^2).      (2.2)
```
In unnormalized traces (`tau(X)=Tr X/d`, so the `1/d` factors cancel):
```
Tr(H^2) Tr(V_Q^2) >= Tr(H V_Q)^2 .                               (2.3)
```
**Proof.** `(2.1)` is the 2×2 principal compression of the PSD matrix `K_V`
to the span of the two vectors `(H w, V_Q w)`; the off-diagonal entries are
complex conjugates (`H,V_Q` self-adjoint and `tau` tracial). `(2.2)` is
`w=1`. ∎

### Lemma 2 (Schur complement)
On `ran L_{H^2}` (equivalently where `L_{H^2}` is positive definite),
```
L_{V_Q^2} >= L_{V_Q H} L_{H^2}^† L_{H V_Q} .                      (2.4)
```
**Proof.** Standard Schur complement of the PSD block matrix `K_V`. ∎

### Lemma 3 (protocol trace inequalities; partly independent of `K_V`)
For every square `Q` and every protocol,
```
c = tau(V_Q^2) <= b = tau(H V_Q) <= a = tau(H^2) .                (3.1)
```
Consequently, combining with (2.2),
```
b^2 / a <= c <= b <= a      (for a > 0) .                        (3.2)
```
**Proof.**
*`c <= b`*: Let `P_i` be the orthogonal projection onto `ran B_i`. Since
`B_i B_j = 0` (`i != j`), the `P_i` are mutually orthogonal. Since
`0 <= B_i <= H`, on `ran P_i` we have `B_i <= P_i H P_i`; hence
`Tr(B_i^2) <= Tr(P_i H P_i B_i) = Tr(H B_i)` (difference is the trace of the
product of PSD operators `P_i H P_i - B_i` and `B_i`, hence nonnegative).
Summing over `i` and using `V_Q^2 = sum_i B_i^2` gives
`Tr(V_Q^2) <= Tr(H V_Q)`, i.e. `c <= b`.
*`b <= a`*: As above
`Tr(H B_i) = Tr(P_i H P_i B_i) <= Tr((P_i H P_i)^2)`. Let
`P_0 = I - sum_i P_i >= 0`. Then `{P_i}_{i>=1} ∪ {P_0}` is an orthogonal
pinching `Phi(X) = sum_i P_i X P_i` (a trace-preserving conditional
expectation). It is an orthogonal projection in the Hilbert–Schmidt norm,
hence `Tr(Phi(H)^2) <= Tr(H^2)`. Therefore
```
Tr(H V_Q) = sum_i Tr(H B_i)
          <= sum_i Tr((P_i H P_i)^2)
          <= Tr(Phi(H)^2) <= Tr(H^2),
```
i.e. `b <= a`. ∎

**Remark (what is new from `K_V`).** `c <= b` is a direct consequence of
`B_i <= H` and orthogonality; `b <= a` also follows from the pinching
argument. The genuinely `K_V`-specific scalar inequality is (2.2),
`a c >= b^2`. For uniform `H = I_d/d`, `a=1/d^2`,
`b=tau(V_Q)/d`, `c=tau(V_Q^2)`, and (2.2) becomes
`Tr(V_Q^2) >= (Tr V_Q)^2/d`, which is just the ordinary variance inequality
for the eigenvalues of `V_Q`. So for uniform `H`, the `w=1` scalar
consequence adds no new bound.

### Lemma 4 (strip-sum trace inequality)
For every row-pair strip `P_a`,
```
Tr(H V_{P_a}) <= (7/2) Tr(H^2) .                                  (3.3)
```
**Proof.** By Lemma 3, for each of the seven squares `Q_{a,b}` in the strip
`P_a`, `Tr(H V_{Q_{a,b}}) <= Tr(H^2)`. Summing over `b in Z_7` and using the
operator identity `sum_b V_{Q_{a,b}} = 2 V_{P_a}` (each strip vertex lies in
exactly two strip squares) gives
`2 Tr(H V_{P_a}) <= 7 Tr(H^2)`. ∎

For uniform `H=I_d/d`, (3.3) is
`(1/d)Tr(V_{P_a}) <= (7/2)(1/d)`, i.e. `Tr V_{P_a} <= 7/2`, exactly the
trivial bound obtained by summing `d(Q)>=0` over the strip squares. It does
**not** give the Gap bound `Tr V_{P_a} <= 3`.

### Lemma 5 (strip-sum Cauchy–Schwarz consequence)
Summing (2.2) over the seven squares of a strip and using Cauchy–Schwarz,
```
sum_b c_{Q_{a,b}} >= (1/a) sum_b b_{Q_{a,b}}^2
                   >= (4/(7a)) tau(H V_{P_a})^2 ,
```
and by `c <= b`, `sum_b c_{Q_{a,b}} <= sum_b b_{Q_{a,b}} = 2 tau(H V_{P_a})`.
This again yields only `tau(HV_{P_a}) <= (7/2) a` (Lemma 4). No upper bound
on `tau(V_{P_a})` follows without additional moment input.

---

## 3. Why scalar `K_V` cannot imply the strip bound: exact obstruction

### 3.1 `K_V` is universally PSD
For any finite-dimensional Hilbert space, any self-adjoint operators
`H, V_Q`, any tracial state `tau`, and any operators `w in W`, the block
matrix `K_V` is the Gram matrix of the vectors `H w, V_Q w`. Therefore
`K_V >= 0` holds for every actual operator configuration, protocol or not.
A "test on a configuration" can only confirm PSD (and measure margins); it
can never rule out a genuine operator configuration. `K_V` acts only as a
constraint on SDP moment variables that may not come from operators.

### 3.2 Exact m=11 scalar replica
Take `d=4`, `m=11`, `H=I_4/4` (`Tr H=1`) and `V_Q=(44/49)H=(11/49)I_4`.
Then, with `tau(X)=Tr(X)/4`,
```
a = tau(H^2)   = 1/16,
b = tau(H V_Q) = 11/196,
c = tau(V_Q^2) = 121/2401,
```
and exactly
```
a c = (1/16)(121/2401) = 121/38416 = b^2 ,
c <= b <= a .
```
Also `tau(V_Q)=(44/49)(1/4)=11/49=44/(49·4)` (the m=11 symmetric-average
value), and if every square had `V_Q=(44/49)H`, then
`Tr V_{P_a} = (7/2) Tr V_Q = (7/2)(44/49)=22/7 > 3`.
So the scalar `K_V` constraint `a c >= b^2`, even together with
`c <= b <= a`, is satisfied with equality by an m=11-compatible trace-moment
pattern whose strip mass is `22/7`. **No proof of `Tr V_{P_a}<=3` can follow
from these scalar inequalities alone.** (This is a moment/trace pattern, not
a protocol; its purpose is to prove non-implication of the scalar constraints.)

### 3.3 Hales saturates the determinant
In the Hales n=7 classical protocol, every square has `V_Q in {0,1}`. On an
occupied square `a=b=c=1`, so `a c - b^2 = 0`; on an empty square
`a=1, b=c=0`. Hence any argument requiring a uniform positive lower bound on
the determinant of the 2×2 compression is false already for a genuine
protocol with m=10.

### 3.4 What would be needed
The full `K_V` block (13,552 svec rows, ten D4/S_m blocks) contains
degree-4 moment information beyond its `w=1` compression; the model export
records that the old Round-1 SCS candidate had `K_V` min eigenvalue
`-0.0426`, so the full block genuinely cuts the old relaxation. But
extracting an analytic Gap inequality requires combining the full matrix
constraints for all squares with the message-level moment equations; this
seat found no trace scalar consequence that does so.

---

## 4. Numerical tests on the requested extremal configurations

Full captured data: `outputs/vq_config_tests.json`. Test script:
`scripts/analyze_vq_configs.py`. Equations used:
`a=tau(H^2)`, `b=tau(HV_Q)`, `c=tau(V_Q^2)`.

### 4.1 Hales n=7 classical protocol (`d=1, m=10`)
Independent set
`{(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)}` verified
pairwise non-confusable. All 49 squares tested.

* strip masses `Tr V_{P_a}` = `[3,3,3,3,3,2,3]`;
* `S_a = 7-2 Tr V_{P_a}` = `[1,1,1,1,1,3,1]`, `D=9`;
* occupied square: `a=b=c=1`, `ac-b^2=0`, 2×2 min eig `0`;
* empty square: `a=1`, `b=c=0`, 2×2 min eig `0`;
* full toy `K_V` on `W={1}` min eig `0`.
Gap strip inequality holds (both `Tr V_P=3` and `2` occur). `K_V` has zero
margin on occupied squares.

### 4.2 w20 d=7 cyclic-projection witness
```
U = cyclic shift on Q^7,  w = (4,15,-5,15,0,5,10),
w^T U w = 0, sum w = 44, ||w||^2 = 616,
P_b = U^b |w><w| U^{-b} / 616  (b=0..6).
```
Verified numerically (exact identities also in w20's report):
idempotence error `<1e-15`, `P_b P_{b+1}=0` (`<1e-15`), ranks all `1`,
`sum rank=7`, `lambda_max(sum_b P_b)=3.142857142857143 = 22/7 > 3`.

Strip-local normalization `H=I_7/7`, messages `i=b` with
`C_b^b=P_b/7` (valid `sum_b C_b^b<=H`, `C_b C_{b+1}=0`), square `Q_{0,0}`
has `V_Q=(P_0+P_1)/7`. Then
```
a = 1/49,  b = c = 2/343,
a c - b^2 = 10/117649 = 8.49985975231409e-05 > 0,
b^2/(a c) = 2/7,
c <= b <= a,  strip mass = sum_b Tr(P_b/7) = 1 <= 3.
```
So the witness violates the *operator* bound `sum_b P_b <= 3I` but satisfies
scalar `K_V` with strict margin; scalar `K_V` does not see the operator
failure.

### 4.3 w19 d=4 sum13 subspace counterexample
Exact integer line data (`exact_d4_sum13.json`, 14 active slots, messages
`i=0..6`, columns `b=0..6`). Verified max forbidden inner product
`5.55e-17`; span dimensions `(1,2,2,2,2,2,2)`, sum `13 > 12 = 3d`.

To test actual strip-local operators on these ranges, for each message solve
```
maximize  sum_b Tr C_i^b
subject to C_i^b = lambda_{i,b} P_{u_{i,b}} >= 0,
           sum_b C_i^b <= H = I_4/4 .
```
For two lines with `|cos theta| = |<u,v>|`, the optimum is
`1/(2(1+|cos theta|))` (symmetric weights
`lambda = 1/(4(1+|cos theta|))`); for a repeated single line it is `1/4`.
CLARABEL (with `M << I/4`, PSD) agrees with this formula to `<6e-10`.

Per-message optima:
`[0.25, 0.2639320225, 0.2928932188, 0.3628540574, 0.2752551286,
0.2517606507, 0.3169872981]`.
Total `T = 2.0136823761422904 < 3`, and `min eig(H-M_i) ~ -4.04e-17`.
For the square `Q_{0,0}` (columns 0,1) with the optimal effects,
```
a=1/16=0.0625, b=0.035322105666, c=0.028208473690,
ac-b^2=0.000515378456958 > 0,  b^2/(ac)=0.7076745306,
c<=b<=a.
```
Thus w19 **refutes SDL** `sum_i dim V_i <= 3d` but does **not** refute the
strip inequality; the actual strip-local objective is far below 3. This is
important: the known Gap extremal counterexample is not a strip-local
counterexample, and scalar `K_V` is satisfied.

### 4.4 Random sanity check of Lemma 3
`scripts/verify_kv_lemmas.py` generated 125 random admissible tuples
(`H` random density, `P_i` mutually orthogonal projections,
`B_i=eps P_i` with `eps<=lambda_min(H)`). All satisfied
`0<=B_i<=H`, `B_iB_j=0`, `c<=b<=a`, `ac>=b^2`
(min `ac-b^2 = 6.95e-10`, all ok). Output: `outputs/kv_lemma_checks.json`.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| `K_V >= 0` for every protocol | valid Gram (interface) / re-proved | §2, §3.1 |
| `a c >= b^2`, `Tr(H^2)Tr(V_Q^2)>=Tr(HV_Q)^2` | **proved (new scalar form)** | Lemma 1 |
| Schur complement `L_{V_Q^2} >= L_{V_QH}L_{H^2}^†L_{HV_Q}` | **proved** | Lemma 2 |
| `c <= b <= a` | **proved** | Lemma 3 |
| `Tr(HV_{P_a}) <= (7/2)Tr(H^2)` | **proved** | Lemma 4 |
| uniform `H`: scalar `K_V` at `w=1` reduces to variance inequality | **proved** | §2 remark |
| scalar `K_V` implies Gap `Tr V_{P_a}<=3` | **NO / OPEN**; exact obstruction | §3.2–3.4 |
| Gap strip inequality general `d>=4` | **OPEN** | no proof/counterexample |
| Hales / w20 / w19 tested | **done** | §4; `outputs/vq_config_tests.json` |
| w19 SDL refutation is a strip counterexample | **NO** (actual SL objective 2.0137<3) | §4.3 |
| new bound on `Tr V_P` stronger than trivial `7/2` from scalar `K_V` | **none found** | §2–3 |

### What remains for the Gap track
* Use the **full** `K_V` block (not its scalar `w=1` compression) together
  with all old moment blocks and the message-level equations in the exported
  V_Q SDP; any analytic proof must exhibit a dual Farkas combination whose
  primal consequence is `Tr V_{P_a}>=3` at `m=11`, or a direct operator
  inequality involving all seven squares of a strip.
* A trace inequality involving `V_{P_a}` alone cannot follow from the
  `w=1` scalar compression because of the exact m=11 replica in §3.2; a
  successful argument needs at least one genuinely noncommuting/multi-square
  consequence of the full matrix `K_V`.
* A strip-local counterexample (if it exists) must beat `3` with actual
  PSD effects; w19's SDL counterexample does not (max `2.0137`).

---

## 6. Files and reproduction

All relative to this agent directory
`runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w18/`:

| file | role |
|---|---|
| `GAP_STRIP_VQ.md` | this report |
| `README.md` | quick summary / repro |
| `submission.json` | machine-readable ledger |
| `scripts/analyze_vq_configs.py` | Hales/w20/w19/m11 tests; writes `outputs/vq_config_tests.json` |
| `scripts/verify_kv_lemmas.py` | random sanity checks of `c<=b<=a`, `ac>=b^2`; writes `outputs/kv_lemma_checks.json` |
| `outputs/vq_config_tests.json` | captured results for all configs |
| `outputs/kv_lemma_checks.json` | 125 random admissible tuples, all checks pass |

Reproduce:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/analyze_vq_configs.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/verify_kv_lemmas.py
```

Environment: `CUDA_VISIBLE_DEVICES=""`, pinned Python `-B -W error`,
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`; no git/install/protected paths;
writes confined to this agent directory; no `__pycache__`/`.pyc`/binaries
created. Read-only inputs: Round-2 `VQ_MODEL_INTERFACE.md`, `qd-p1-w19`
outputs, Round-1 `qd-p1-w20` report, prior Hales definition.
