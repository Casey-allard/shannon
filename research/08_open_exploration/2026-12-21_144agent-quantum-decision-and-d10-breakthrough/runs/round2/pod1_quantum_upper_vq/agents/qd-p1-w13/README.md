# qd-p1-w13 (Round 2) — VQ-strengthened semantics proof note

| Field | Value |
| :--- | :--- |
| Worker | `qd-p1-w13`, Pod 1, Round 2 (`task-41`) |
| Tree | `tree-a7e8c2de89848c9d` |
| Campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| Write scope | only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w13/` |
| Status | mathematical proof note + exact read-only hash/semantics check of the corrected VQ model; **no exact certificate / no solver claim** |

## Deliverable

`VQ_SEMANTICS_PROOF.md` extends the Round-1 `SEMANTICS_PROOF.md` to the
$V_Q$-strengthened degree-4 clique-localizer model. It proves / specifies:

1. **(i) Validity:** $K_V=\begin{pmatrix}L_{H^2}&L_{HV_Q}\\L_{V_QH}&L_{V_Q^2}\end{pmatrix}$
   is the Gram matrix of $\{Hw\}\cup\{V_Qw\}$ ($w\in W$, $\dim W=540$ at
   $m=11$) under $\langle U,V\rangle_\tau=\tau(U^\dagger V)$; hence
   $K_V\succeq0$ for every CLMW protocol, equivalently
   $L_{(cH+dV_Q)^2}\succeq0$ for all real $c,d$. Uses only that $H$ and
   $V_Q=\sum_iB_i(Q_0)$ are self-adjoint (no commutation, no $V_Q\preceq H$,
   no projectivity/uniformity). Also records $B_iB_j=0$ ($i\ne j$),
   $V_Q^2=\sum_iB_i^2$, the 10 reduced block dimensions (13,552 svec rows)
   and the orbit/message-counting formulas.
2. **(ii) Non-implication:** summing the $m$ message blocks gives
   $\begin{pmatrix}mL_{H^2}&L_{HV_Q}\\L_{V_QH}&L_{V_Q^2}\end{pmatrix}\succeq0$,
   whose Schur complement gives only
   $L_{V_Q^2}\succeq\frac1mL_{V_QH}L_{H^2}^{-1}L_{HV_Q}$, while $K_V$
   gives the $m$-fold stronger bound without the $1/m$. Explicit scalar
   $1\times1$ counterexample $L_{H^2}=1$, $L_{HB_i}=1$, $L_{B_i^2}=1$
   satisfies every $K_i\succeq0$ (and aggregation identities) but
   $K_V=\begin{pmatrix}1&m\\m&m\end{pmatrix}$ has determinant
   $m(1-m)<0$. Clarifies that the prior 10 `clique_K` blocks are the
   isotypic blocks of the representative $K_0(Q_0)$ (equivalent to
   $\frac1m\sum_iK_i$ on the $S_m$-invariant slice), not ten message blocks.
3. **(iii) Compressions:** $L_{V_Q^2}=[0,I]K_V[0;I]^T$;
   $L_{(H-V_Q)^2}=[I,-I]K_V[I;-I]^T$; $L_{H^2}=[I,0]K_V[I;0]^T$. They add
   nothing once $K_V$ is imposed; conversely the three scalar compressions do
   not imply $K_V$ (counterexample $A=D=1,C=-2$: all three nonnegative but
   $\det K_V=-3<0$).
4. **(iv) Exclusion theorem:** every genuine m=11 protocol gives a feasible
   point with $p=1/(49d)>0$ of the 32-block exact system $P_{\rm VQ}$
   (variables 4957; 32 PSD blocks = 22 prior + 10 VQ; 33,048 svec rows; 749
   independent equalities / 793 valid; 44 inequalities). Exact rational
   dual data $(y,\lambda,Y_k\succeq0)$ with
   $e_p=E^Ty+G^T\lambda-\sum_k\mathcal A_k^*(Y_k)$ and
   $D=y^Tf+\lambda^Th+\sum_k\operatorname{Tr}(Y_kM_k^0)=0$ prove
   $p(x)\le0$ on $P_{\rm VQ}$, hence no m=11 protocol and
   $\alpha^*(C_7^{\boxtimes2})\le10$ (classical $\ge10$ ⇒ equality 10).
   Unconditional weak-duality implication; no Slater/strong-duality
   assumption needed. Equivalent homogeneous-cone Route B:
   $C_{\rm VQ}=\{(t,x):t\,b-A_{\rm VQ}x\in K_{\rm VQ}\}$,
   $C_{\rm VQ}\cap\{p=1\}=\varnothing$ via Farkas separator (strict
   multiplier), dividing to the same $D=0$ dual. Because $x=0$ is feasible
   on the $t=1$ slice, a bare Farkas certificate $A^Tz=0,b^Tz<0$ cannot exist
   and the Pod-6 system must encode the **homogenized** system with
   $t=\tau(1)$ free and normalization $p=x_0=1$; then the multiplier $\nu$ on
   the normalization row is strictly negative (`obj=ν<0`) and the
   $t$-stationarity equation is exactly $D=0$.
5. **(v) Binding checklist:** full dictionary between Pod-6 `rational_farkas`
   (PSD variables $X_b$, free scalars $z_v$, equations
   $\sum_b\langle C_{b,k},X_b\rangle+\sum_vF_{v,k}z_v=\mathrm{rhs}_k$,
   PSD slacks $S_b=\sum_ky_kC_{b,k}\succeq0$, free-variable stationarity,
   `obj=Σy_k rhs_k<0`) and the full VQ model: 4958 free scalars = $t$ + 4957
   moments; 32 PSD block variables + 44 $1\times1$ inequality slacks;
   $L=33{,}048+749+44+1=33{,}842$ equations; svec row/column-major
   permutation; $\sqrt2$ off-diagonal and realification factor-2 mappings;
   $C$-basis factors; block labels/dims; orbit/variable ordering and the
   $4957\times4208$ reduced map $T$/$N$; exact rational w03 Gaussian-integer
   isotypic basis vs the float $\sqrt2,\sqrt{10}$ basis; and a 12-point
   independent audit checklist. §5.7 also specifies the equivalent
   Pod-6 **Form B** dual-feasibility encoding (`feasibility_primal`:
   32 $Y_k$ PSD blocks + 44 $1\times1$ $\lambda_l$ blocks + 749 free
   $y_{\rm eq}$; $L=4958$ equations = 4957 stationarity rows +
   $t$/$D=0$ row; RHS $e_p$; empty-column reconstruction map allowed by
   v1.1.0).
6. **(vi) Honest numerical status:** all pre-erratum $+R$ runs are
   **WITHDRAWN** (invalid $K_V\preceq0$): old $p\approx1.70\times10^{-4}$
   report, `scs_long1` reduced $p\approx3.888\times10^{-4}$ and
   `scs_longF1` full $p\approx1.846\times10^{-4}$ (the latter two moved to
   `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`). The **only valid
   corrected-sign run** at wrap-up is `scs_corrF1.json` (full 4957+749 eq,
   2001 iters / 944.2 s, status `solved (inaccurate - reached time_limit)`):
   $p\approx0.02040740$ ($\approx1/49$), dual upper bound
   $\approx+0.02040739$, eq residual $1.54\times10^{-8}$, ineq violation
   $5.29\times10^{-9}$, min PSD eig $-6.72\times10^{-5}$ (negative mainly
   in old blocks; VQ blocks near nonnegative/positive). Diagnostic only
   (not converged, nonzero PSD violation); it does **not** demonstrate
   numerical tightening, no exact certificate; whether the valid VQ
   relaxation excludes m=11 is **open**; $\alpha^*(C_7^{\boxtimes2})\in\{10,11\}$
   unchanged.

## Critical conic sign erratum (included in the note)

Valid constraint: $K_V(x)\succeq0$. Exported PSD rows: $A=-R$ with
$Rx=\operatorname{svec}(K_V(x))$, $b_{\rm PSD}=\operatorname{svec}(K_V^0)$,
so slack $s=b-Ax=+\operatorname{svec}(K_V(x))$; for the VQ blocks
$K_V^0=0$, $s_{\rm VQ}=Rx=\operatorname{svec}(K_V(x))$. The initial export
had $A=+R$, which yields slack $-\operatorname{svec}(K_V(x))$ and enforces
the invalid $K_V(x)\preceq0$; it was fixed ≈11:23 ET. Corrected interface
SHA-256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`;
corrected manifest `model/VQ_MODEL_SHA256.json` SHA-256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`; all 22
listed model file hashes verified in
`outputs/vq_model_semantics_check.json`.

## Verification performed (read-only)

`scripts/check_vq_model_semantics.py` → `outputs/vq_model_semantics_check.json`
(PASS):
- all listed model file SHA-256/bytes match `VQ_MODEL_SHA256.json`;
- 32 blocks in `VQ_psd_labels.json` order, dims, 33,048 svec rows
  (19,496 old + 13,552 VQ), shapes of full/reduced arrays OK;
- `b_psd` nonzero only index 3444 (=1, `old:M2_triv` top-left);
  all 13,552 VQ constant rows zero;
- `b_ineq` nonzero only index 1 (=1, `Np<=1`); all ≥0;
- `q_full` nonzero only index 0 (=-1, max $p$);
- hence $x=0$ is feasible on the as-built $t=1$ VQ slice (so no bare Farkas
  infeasibility certificate; need $D=0$ or homogeneous $p=1$ Farkas);
- `Aeq793 @ T == 0` exactly in float64 (max residual 0.0; $T$ entries are
  multiples of 1/8); `Aeq749` (749×4957), `Aeq793` (793×4957), `Aineq`
  (44×4957), `Apsd_red` (33,048×4208), `T` (4957×4208).

`scripts/make_pod6_toy_fixtures.py` → `outputs/pod6_toy_fixture_results.json`:
tiny rational homogeneous infeasible model $M(t,x)=\operatorname{diag}(t+x,t-x)\succeq0$,
$x\le0$, $p=x=1$, encoded in both Pod-6 forms:
- Form A (`infeasibility_farkas`, $L=4$, `reduced_y=[0,0,1,-1]`) →
  `accepted=true, ok=true`;
- Form B (`feasibility_primal`, $L=2$, `Y=0`, `lambda=1`,
  `map=[[],[]]` $2\times0$, `reduced_y=[]`) → `accepted=true, ok=true`.
Both were run against `checks/verify_rational_farkas.py` v1.1.0 (SHA-256
`51f6f137dc1974f7063f11b9d2bbcaa864644b29245717156ae4b99860cd6886`).

## Files

```
qd-p1-w13/
  VQ_SEMANTICS_PROOF.md
  README.md
  submission.json
  scripts/check_vq_model_semantics.py
  scripts/make_pod6_toy_fixtures.py
  outputs/vq_model_semantics_check.json
  outputs/pod6_toy_fixture_results.json
  outputs/pod6_toy_fixture/{toy_formA_manifest.json,toy_formB_manifest.json,
    formA_verifier_report.json,formB_verifier_report.json}
```

Reproduce (pinned Python, CPU only):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w13
"$PY" -B -W error scripts/check_vq_model_semantics.py
"$PY" -B -W error scripts/make_pod6_toy_fixtures.py
```

No git, no installs, no protected paths; writes only under this agent
directory; no `__pycache__`/`.pyc`/binaries left.
