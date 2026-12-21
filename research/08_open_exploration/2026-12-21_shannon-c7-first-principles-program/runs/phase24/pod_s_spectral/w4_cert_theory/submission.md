# Submission — c7-pod-s/c7-s-w4, Phase 24 (task-140)

**Scope:** `runs/phase24/pod_s_spectral/w4_cert_theory/` only. Prior dirs read-only.

## Results

- **Corrected P2 polynomial built and identity verified.** W=W1⊗W1, u=uniform1/49, B=null_space(W2) (49×24), p=u+Bz. True adjacency-count A_ind (unweighted) replaces old M7−I. Direct identity checked at5 random z errors ≤1.6e-15. Corrected coefficients saved (2925), range `[-59.691066,65.948726]`; corrected SOS identity matrix A saved: shape2925×16250, nnz391950, same50-block×25 ansatz as w2.
- **Exact w2 bug explanation:** old A1=M7−I = u1 * A_ind ⇒ target T_old=u1 T_true ⇒ L_old=L_true+(1−u1)T_true. Reproduces w2 values exactly: uniform L_true=.959181065 vs old1.234902060; p1² .384305579 vs .507012966; p2 .161684456 vs .263384915; w4 support23 vertex .159996678 vs .308676071. True C_full/T/Rfull/L table in JSON.
- **Face correction:** contrary to lead note, u=uniform satisfies W2u=θ^-2 1=.0908519722822 (not θ²/49=.224631); B=null(W2) is valid and w2's affine parametrization was NOT invalid; only A1/Tcoef was wrong.
- **Reconstruction theory:** if corrected SDP feasible, round Gram blocks rational denominator D; verify polynomial identity coefficient-wise with interval/algebraic arithmetic in Q(u1) plus log intervals; exact rational LDL PSD on50 blocks25; residual vs PSD margin gives rigorous certificate. No corrected SDP was solved here; A,L ready for w2. If infeasible, Farkas dual/separation; G2 symmetry order392 (orbit counts [1,1,10,73] deg≤3) can reduce invariant SOS/SDP.
- Lift remains products P2⊗P1/P2⊗P2 only; nonproduct P3/P6 H/p_outer not covered. No counterexample; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_corrected_P2_poly.py`; `outputs/01_corrected_P2_poly.json`, `outputs/Lcoeff_corrected.npy`, `outputs/A_sos_corrected.npz`.
