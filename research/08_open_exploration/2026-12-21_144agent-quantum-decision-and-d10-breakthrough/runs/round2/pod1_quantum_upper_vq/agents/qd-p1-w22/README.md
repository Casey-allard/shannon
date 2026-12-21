# qd-p1-w22 — Round 2: corrected trace inequalities for the Gap strip bound

**Pod 1, Gap Lemma strip sub-track** · tree `tree-a7e8c2de89848c9d` · shared `task-41`.

## Status

**General Gap strip inequality `Tr V_{P_a} <= 3` remains OPEN.** No proof, no counterexample, no trace-SOS/Fejér or rational certificate, no `alpha*(C7⊠2) <= 10` claim. Round 2 corrects the dead SD route and isolates the right trace-valued formulation.

## Key Round-2 findings (details in [`OPERATOR_PROOF_R2.md`](OPERATOR_PROOF_R2.md))

1. **Absorbed w19 refutation of SD.** Independently rechecked the `d=4` 14-ray family: `sum dim V_i = 13 > 12` (float64 orthogonality residual `1.2e-15`), so `SD: sum_i dim V_i <= 3d` is FALSE. Exact ray SDP on those supports gives `T = 9.316058 < 12 = 3d`, so this is **not** a strip counterexample.
2. **Corrected trace inequality (proved equivalent to Local-S).** Define per-message
   `f_i(H) = max{sum_b Tr X_i^b : X_i^b>=0, ran X_i^b <= R_i^b, sum_b X_i^b <= H}`
   `= min{Tr(Y_i H) : Y_i>=0, P_{R_i^b} Y_i P_{R_i^b} >= P_{R_i^b} ∀b}`.
   Then Local-S ⇔ `sum_i f_i(H;R_i) <= 3 Tr H` over cyclic cross-orthogonal range families. `f_i` is a tracial-rank/fractional-packing SDP value, `<= min{Tr(H P_{V_i}), sum_b Tr(H P_i^b)}`, equals `dim V_i` when ranges are pairwise orthogonal, and gives `sum f_i=9.316` vs `sum dim V_i=13` on w19. Proving CTI remains open.
3. **New proved trace inequality:** `0 <= Tr(S^b S^{b+1}) <= (1/4) Tr(H^2)` for all b, where `S^b=sum_i X_i^b`; proof uses `(A-B)^2>=0`, range orthogonality of `Y_i^b`, and compression trace-square monotonicity.
4. **Exact rational obstruction:** operator inequalities `S^b<=H` and `V_Q=S^b+S^{b+1}<=H` are FALSE. `d=2`: `H=[[1,-1/2],[-1/2,1]]`, `X1=(3/4)|e1><e1|`, `X2=(3/4)|e2><e2|`: each `Xi<=H`, `X1X2=0`, `Tr(X1)+Tr(X2)=3/2<=2`, but `H-(X1+X2)` has eigenvalue `-1/4`.
5. **Operator-norm/theta obstruction:** the `d=3` C7 orthogonal-representation family has `sum_b P_b` top eigenvalue exactly `theta(C7)=7 cos(pi/7)/(1+cos(pi/7))=3.317667207394095>3` while trace is `7<=9`. Also explains w20 `sum P_b<=3I` failure. Only a trace-valued bound can succeed.
6. **Linear/Fejér/SOS obstructions:** `t_b=TrS^b`, `t_b+t_{b+1}<=TrH` gives only `T<=7/2 TrH`; scalar/theta Fejér gives only `theta(C7)>3`. A linear PSD dual from `X_i^b>=0`, `H-sum_bX_i^b>=0` is impossible for `m>=4` (forces `Z_i>=I`, `sum_i Z_i=3I`). Any certificate must use zero-product/nonlinear moments.
7. **V_Q Gram/localizer:** `K_V` is the Gram matrix of `{H w, V_Q w}` and hence automatically PSD for arbitrary self-adjoint `H,V_Q`; it does not imply `V_Q<=H` (our exact rational example has `V_Q=S` not dominated by `H` yet the scalar `K_V` block PSD). It strengthens the truncated degree-4 SDP only by restoring missing moments. Other localizers are compressions of `K_V`.

## Files

- [`OPERATOR_PROOF_R2.md`](OPERATOR_PROOF_R2.md) — full notes, proofs, obstructions, ledger.
- [`scripts/check_w19_and_strip_sdp.py`](scripts/check_w19_and_strip_sdp.py) → [`outputs/check_w19_and_strip_sdp.json`](outputs/check_w19_and_strip_sdp.json) — w19 recheck + ray SDP.
- [`scripts/r2_trace_inequalities.py`](scripts/r2_trace_inequalities.py) → [`outputs/r2_trace_inequalities.json`](outputs/r2_trace_inequalities.json) — per-message `f_i`, column traces, adjacent overlap diagnostics, candidate inequalities.
- [`scripts/r2_operator_counterexample.py`](scripts/r2_operator_counterexample.py) → [`outputs/r2_operator_counterexample.json`](outputs/r2_operator_counterexample.json) — exact rational `S^b<=H` / `V_Q<=H` counterexample and Gram PSD check.
- [`scripts/search_CTI.py`](scripts/search_CTI.py) → [`outputs/search_CTI.json`](outputs/search_CTI.json) — light search for `sum f_i>3d`; 32 random patterns, one feasible `d=5,m=8` with ratio `2.128<3`, no violation (inconclusive non-finding).
- `submission.json`.

## Reproduce

```
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w22
for s in check_w19_and_strip_sdp.py r2_trace_inequalities.py r2_operator_counterexample.py search_CTI.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/$s
done
```

## Honest gaps / next targets

- Prove CTI (`sum_i f_i(H;R_i)<=3TrH`) for arbitrary `H`, or a trace-valued matrix Fejér/SOS identity using the zero-product relations; no certificate yet.
- Decide whether the new adjacent-overlap inequality `Tr(S^bS^{b+1})<=Tr(H^2)/4` combines with the trace pair bound to sharpen `7/2` toward 3.
- No `alpha*(C7⊠2)<=10` result from this seat; the V_Q-strengthened degree-4 SDP certificate remains with the Pod-1 lead and other seats.
