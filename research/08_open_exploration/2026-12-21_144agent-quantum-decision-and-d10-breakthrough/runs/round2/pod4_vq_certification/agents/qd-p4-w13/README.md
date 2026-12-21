# qd-p4-w13 — Round 2: exact verification of operator inequalities and coefficients behind the `V_Q` Gram localizer

**Pod:** `pod4_vq_certification` (task-44) · **Agent:** `qd-p4-w13` · **Write dir:** `runs/round2/pod4_vq_certification/agents/qd-p4-w13/`
**Status:** exact operator-algebra/coefficient verification completed; one critical pre-fix export sign erratum recorded; **no coefficient error found in the corrected model** (one notation hazard flagged); **no new SDP certificate claimed**.

Sources read: `SYNC_01.md` §6; `runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` (including its erratum); prior read-only `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/.../lq-p4u-w06/{clique_localizers.py,notes/DEFINITIONS.md}` and `.../2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py`.

---

## 1. Operator inequalities — re-derived exactly

Definitions (interface convention): `τ(X)=Tr(X)/d`, `τ(1)=1`, `Tr H=1`, `A_i^u⪰0`, `Σ_{u∈Z7²}A_i^u=H` for all messages `i=0..m−1`, and `A_i^u A_j^v=0` for `i≠j` and confusable sites (equal or cyclic `L∞` distance ≤1). `Q0={(0,0),(0,1),(1,0),(1,1)}`.

* `Q0` is a 4-clique of the confusability graph: all `4×4=16` ordered pairs satisfy `max(norm7(Δx),norm7(Δy))≤1` (exact integer check).
* Put `B_i := Σ_{u∈Q0} A_i^u` (interface convention). Then `B_i⪰0`; `B_i⪯H` because `H−B_i=Σ_{u∉Q0}A_i^u⪰0`; and for `i≠j`, `B_iB_j=Σ_{u,v∈Q0}A_i^uA_j^v=0` because every `u,v∈Q0` are confusable and cross-message terms vanish.
* `V_Q:=Σ_iB_i` is self-adjoint PSD and `V_Q²=Σ_iB_i²` (`B_iB_j=0` kills all cross terms).
* **Gram inequality.** For any family of operators `w_a∈W` and coefficients `c,d`,
  `Σ_{a,b} \bar c_a c_b τ(w_a†H²w_b) + \bar c_a d_b τ(w_a†HV_Qw_b) + \bar d_a c_b τ(w_a†V_QHw_b) + \bar d_a d_b τ(w_a†V_Q²w_b)`
  `= τ((H u+V_Q v)†(H u+V_Q v)) ≥ 0`, with `u=Σ c_a w_a`, `v=Σ d_a w_a`. Hence
  `K_V=[[L_{H²},L_{HV_Q}],[L_{V_QH},L_{V_Q²}]] ⪰ 0` for every protocol. All four block signs are `+`; `L_{V_QH}=L_{HV_Q}^*`.
* **Compressions.** `L_{V_Q²}` is the bottom-right principal block; `L_{(H−V_Q)²}=[I,−I]K_V[I;−I]^T` elementwise (H,V_Q self-adjoint). Both are consequences of `K_V⪰0`.
* **Comparison with `Σ_i K_i`.** By linearity and `V_Q²=Σ_iB_i²`,
  `Σ_i K_i = [[m L_{H²}, L_{HV_Q}],[L_{V_QH}, L_{V_Q²}]] ⪰ 0`. `K_V` has `L_{H²}` in place of `m L_{H²}`, so its Schur complement `L_{V_Q²} ⪰ L_{HV_Q}^* L_{H²}^{-1} L_{HV_Q}` is the stronger bound by a factor `m` relative to `L_{V_Q²} ⪰ (1/m)L_{HV_Q}^* L_{H²}^{-1} L_{HV_Q}` from `Σ_i K_i`.
* **Not valid / not imposed.** `V_Q⪯H` and `L_{H−V_Q}⪰0` are false for non-uniform `H`. Exact rational counterexample (prior DEFINITIONS, re-checked with `Fraction` arithmetic): `H=[[1,1/2],[1/2,1]]`, `B_1=diag(3/4,0)`, `B_2=diag(0,3/4)`, `V_Q=diag(3/4,3/4)`; `B_1B_2=0`, `V_Q²=B_1²+B_2²`, but `H−V_Q` has determinant `−3/16<0` (eigenvalue `−1/4`). Scaling by `1/2` gives `Tr H=1` and preserves the violation. `L_{V_Q²}` and `L_{(H−V_Q)²}` are valid because they are squares, even though `H−V_Q` is not PSD.
* **Normalization.** `τ(1)=1`, `τ(H)=1/d≤1`, genuine protocols have `p=τ(A_i^u)=1/(49d)`; no factor/sign/normalization error found in `K_V`. In the exported model `b_psd` is nonzero only at old row 3444 (`M2_triv` constant, value 1), all `V_Q` rows are homogeneous (`b=0`); `q=−e_p` (`q[0]=−1`) and `b_ineq[1]=1` (`49p≤1`).

**Naming hazard flagged:** `w06 notes/DEFINITIONS.md` uses `B_i(Q):=H−A_i(Q)`, whereas `VQ_MODEL_INTERFACE.md` defines `B_i(Q0):=Σ_{u∈Q0}A_i^u`. This audit uses the interface convention. Mixing the two definitions would change `V_Q` and break the formulas above; do not mix.

---

## 2. Coefficient verification

* **Old-part coefficient vectors** (`cH2,cHA,cA2,cH2A,cHA1_rel,cAH1_rel,cAA1_rel`): checked against the legacy `tval_dense` moment parametrization. For `τ(HV_Q A_{j,v})` the naive termwise expansion has additional `i=j` and all-distinct-message contributions, so it is **not termwise equal** to `cHA1_rel[0,v]+(m−1)cHA1_rel[1,v]`; e.g. at `v=10`, coefficient differences have max entry `40` (j=0) and `72` (j=1). However every difference lies in the **exact row span of the 793 augmented equality rows** (least-squares residual `≤8.6e−14`; `v=0,j=0` exactly 0). Hence the formula is correct on the feasible moment subspace if those sum-rule equalities are imposed. (Pod1 states the 749-row independent subset has exact rank 749 from the 793 rows, so it spans them; we verified membership against the 793-row space only.)
* **Message counting for `T_V,E_V`**: re-derived exactly. Writing `val_cat` for the five message categories (`0` both center, `1` (center,other), `2` (other,center), `3` (other,other same), `4` (other,other different)), sums over the localizer message give `val0+(m−1)val3` if `msg(s)=msg(t)` and `val1+val2+(m−2)val4` otherwise; the same formula holds for both `T_V=Σ_iτ(A_sHB_iA_t)` and `E_V=Σ_iτ(A_sB_i²A_t)` (using `H=Σ_pA_k^p` with a relabeled center message). The code's `Same=R0+R3`, `Diff=R1+R2+R4` with factors `1,(m−1)` and `1,1,(m−2)` implements this. `T/E` orbit-param coefficients are Gaussian integers (`T`: `1,1j`; `E`: `1,±1j`); all old coefficient vectors are Gaussian integers (tval entries `0,±1,±i`).
* **Algebraic field.** Non-rational factors in the exported blocks arise only from the symmetry basis `Q` (D4 eigenvectors and Helmert entries `1/√(j(j+1))`, `j=1..9`, whose squarefree parts `{2,6,3,5,30,42,14,2,10}` lie in `Q(√2,√3,√5,√7)`) and the `√2` svec off-diagonal scaling. `Q(ζ7)` does not enter this `V_Q` block definition. The D4 eigenvectors inside repeated-`c` multiplicity spaces are numeric (`eigh`) and not a canonical exact algebraic basis; therefore the correct exact artifact for rational certification is Pod1's **pending** `VQ_exact_rational_*` export in the w03 integer/Gaussian-integer isotypic basis, not a claim that the current float block entries are canonical algebraic numbers.

---

## 3. Export sign erratum (recorded; critical)

* **Pre-fix:** the first export (~11:11 ET) stacked the 10 VQ blocks as `+R` in `Apsd`. With the conic convention `Ax+s=b` and `slack=b−Ax`, this enforced `−K_V(x)⪰0` (invalid) instead of `K_V(x)⪰0`. It was detected independently by qd-pod4/qd-pod2/lead and is recorded in the interface erratum. The Round-1 `scs_vq_probe.py` also stacked `+R`; its `p≈1.70e-4` result is **withdrawn** and is not evidence for the valid strengthened model. Pre-fix hashes superseded (`d31132f7…` rowmajor, `e856cdd3…` colmajor, `ff7e1246…` reduced colmajor).
* **Corrected re-export** (11:23 UTC; `exported_utc=2026-12-21T16:23:35Z`): our independent load of the on-disk files gives `max|A_VQ_rows19496:33048 − Rstack| = 1400.8226318359375` and `max|A_VQ_rows + Rstack| = 0.0`, i.e. the current VQ rows are exactly `−Rstack`; slack `b−Ax` equals `+svec(K_V(x))`. Current `VQ_full_Apsd_rowmajor.npz` sha256 = `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`.
* **Scope of claims:** operator inequality claims remain about `K_V⪰0` (valid for every protocol); **no claim is made from the old sign-bugged export**.

## 4. Files
* `scripts/probe_old_identities.py`, `scripts/probe_old2.py`, `scripts/probe_old3.py` — exact coefficient probes against the read-only legacy moment parametrization (their observed residuals are recorded in `outputs/verification_results.json`).
* `scripts/verify_vq_exact.py` — fast exact integer/Fraction operator checks + corrected-export sign/hash check.
* `outputs/verification_results.json` — machine-readable record of all verified facts/numerics.
* `README.md`, `submission.json`.

## 5. Limitations
* No full independent rebuild of all 10 reduced VQ blocks was executed before the worker freeze; checks target operator identities, coefficient equivalence modulo equalities, message-counting formulas, and export sign/hashes.
* The equality-span check used `VQ_full_Aeq793_all.npz`; the 749-row independent subset's spanning property is taken from the interface (not independently re-ranked here).
* Exact-rational `VQ_exact_rational_*` was pending at audit time; float block entries reflect arbitrary D4 eigenbasis choices.
* No SDP certificate, no corridor move, no `alpha*<=10` claim.
