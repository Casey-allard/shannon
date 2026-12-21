# POD 2 — Quantum alpha*(C7⊠²)=11 lower construction — ROUND-1 REPORT

**Tree:** `tree-a7e8c2de89848c9d` · **Shared task:** `task-36` · **Base commit:** `a5a45703`
**Pod lead:** `qd-pod2` · **Roster headcount:** **24** = lead + 23 direct workers
`qd-p2-w01..qd-p2-w23` (`ROSTER.json`) · **No backups / no extra spawns.**

## Verdict

**No m=11 zero-error entanglement-assisted POVM/projective code was constructed.
No candidate reached residual `<1e-12`. No `povm_code` m=11 manifest was produced
and no exact algebraic/cyclotomic Q(zeta7) lift is applicable (all residuals are
≥ ~1.6e-6, more than six orders above the 1e-12 witness threshold).**

**`10 <= alpha*(C7⊠²) <= 11` is unchanged.**

All near-candidates are labelled numerical non-certificates.  `alpha*` lower
cannot be claimed without a `<1e-12` survivor lifted to an exact Q(zeta7)
certificate and accepted by the shared verifier.

## Headline findings

1. **Corrected GNS `Gc` formula audit.**  The concrete prior site-dependent
   extraction is `Gc(i,u) = D^{-1/2}(E_r[newidx]^T L0 E_r[newidx]) D^{-1/2}` with
   `D=diag(top-r eigenvalues of the 540×540 M2)`, `E_r` top-r eigenvectors.
   Lead re-derivation matches prior W07 exactly (`3.263580081073688e-5`,
   min eig rho `0.0188078046`, min eig beta `+2.5808558e-6`, sum `2.32e-16`).
   The brief's literal `invsqrt(E^T L0 E)(E^T L0 E)invsqrt(E^T L0 E)` is NOT
   this object: `E^T L0 E` is not diagonal (max difference from diag(lam)
   `0.9996`) and the literal conjugation equals the identity to `7.45e-14`.
2. **Prior "best polished" residual is a trivial UNIFORM artifact.**  Prior
   `polished_d4/d5/d6` (best `2.5093447466420672e-6` at r=36) and
   `gns_norm_d{4,5,6}` / `Gu` are exactly `beta_i^u = rho/49` for every message
   and site (max deviation `4.4e-14`/`5.7e-16`/`3.5e-17`); the residual is the
   exact identity `||rho^2||_F/2401`.  Uniform-family floor is
   `1/(r^{3/2}*2401)`: r16 `6.507705e-6`, r25 `3.331945e-6`, r36 `1.928209e-6`,
   r49 `1.214266e-6`.  These ensembles carry no code structure.
3. **Genuine non-uniform leads.**  Corrected Gc is the only genuinely
   non-uniform prior object.  Lead-verified best numerical residuals:

| candidate | r | residual_metric | min eig beta | classification |
|---|---:|---:|---:|---|
| **w02 RLBFGS d=7/r=49** | 49 | **1.638784746e-6** | -8.13e-19 | **best overall**, PSD roundoff, weakly non-uniform (drifting to uniform) |
| w03 L-BFGS `gc_d6_cont` | 36 | 2.124408e-6 | +8.0e-19 | PSD roundoff, weakly non-uniform |
| w02 RLBFGS d=6/r=36 | 36 | 2.277418e-6 | -6.57e-19 | PSD roundoff, weakly non-uniform |
| w01 Gc d=6 PGD2 | 36 | 2.736187e-6 | +1.01e-5 | PSD, genuinely non-uniform |
| w03 L-BFGS `gc_d5_cont` | 25 | 3.732753e-6 | -1.08e-19 | PSD roundoff, weakly non-uniform |
| w02 RLBFGS d=5/r=25 | 25 | 3.933557e-6 | -5.01e-19 | PSD roundoff, weakly non-uniform |
| w01 cluster-complete r=22 PGD2 | 22 | 4.789603e-6 | -1.08e-18 | PSD roundoff, non-uniform |
| w09 d=8 block-frame K=8 | 8 | 2.840272e-5 | +2.048e-6 | PSD positive, non-uniform |
| prior Gc d=4 canonical | 16 | 3.263580e-5 | +2.58e-6 | PSD, only raw canonical PSD Gc |
| raw Gc d=5,d=6,d=7,d=8,d=9,d=10,d=11 | 25..121 | 1.676e-5, 1.174e-5, 7.136e-6, 4.257e-6, 3.711e-6, 2.504e-6, 1.934407e-6 | -2.8e-6..-6.1e-6 | **non-PSD raw**; residual decreases monotonically with d |
| w03 `polished_d6` L-BFGS | 36 | 2.197035e-6 | +5.0e-13 | **uniform artifact** |
| w02 RLBFGS d=4 | 16 | 6.507705e-6 | +1.28e-3 | **uniform artifact** (`rho=I/16, beta=I/784`) |

   w02's uniform-direction analysis shows the weakly non-uniform d5/d6/d7
   bests drift toward the uniform floor along a feasible path with decreasing
   F; they are not distinct code minima.  Every raw Gc extraction at r≥49 is
   non-PSD.  No candidate is close to `<1e-12`.
4. **Exact no-go for full Z7²-covariant d=7 ensembles (general PSD, any rank).**
   w07: `u~u` makes `beta_i^u` pairwise orthogonal for i≠j at every site, so at
   any site ≤7 PSD effects are nonzero; full site-translation covariance is
   transitive on 49 sites, forcing every message nonzero everywhere ⇒ `m≤7<11`.
   For projective Weyl `D_g ⊗ I_k` on `C^{7k}`, twirl+rank gives `m≤7` every k.
   w08: `beta_i^u=D_u B_i D_u^*`, `B_i B_j=0`, twirl forces `rho=I/7`,
   `Tr B_i=1/49`, `sum rank(B_i)≤7` ⇒ `m≤7`.  Exact rank-count proof; the
   rank-1-dropped outer-product Gram SDP relaxation is optimal/loose.
   Message-dependent unitaries/twisted cocycles are covered by the support
   argument; scalar-character twisted PSD covariance is impossible on odd Z7².
5. **Higher local dimension d=7..11 rank-one frames / block frames** did not
   beat the genuine non-uniform floor:
   - w06 d=7 frames (104 runs): best residual `4.1649312786e-4 = 1/2401`
     (complex and real), best Fo `8/49` at `d7c_pad_prior7`; d5 `4.5687e-4`,
     d6 `4.4650e-4`.  Fo minima match `(r+1)/r²` for r=5,6,7 (numerical hint).
   - w14 general PSD block frames d=7,8, s=1..d (176 runs): best d=8,s=8
     `1.967222e-3` (Fo 0.14062546), d=7,s=7 `2.921885e-3` (Fo 0.16326536);
     increasing s reduces residual only 1.24% (d7)/2.23% (d8), same basin.
   - w09 d=8 (K=1..8): best r=8 K=8 complex `2.840272e-5` (PSD, min eig beta
     `+2.048e-6`); best rank-one frame `3.148924e-4`; prior r=5 embedding
     `4.741333e-5`.
   - w10 d=9 (162 candidates): best search residual `1.543219e-5` = depolarised
     uniform floor; exact uniform `1.542567e-5`; best Fo `0.1236817` residual
     `1.5987e-3`.
   - w11 d=10: best saved residual `3.758598e-4` (rank-one partial-Fourier
     seed); best Fo `0.1100000` residual `1.0000e-3`; prior r10 `1.4903e-5` not
     beaten.
   - w12 d=11 (134 runs): best Fo-run residual `9.178597e-4`; best residual
     overall `1.141613e-5` is the maximally-mixed `beta=(1/539)I_11` attractor
     (analytic floor `sqrt(11)/(49·11)^2`), not a code.
   - w19 multi-start screen 35 cells d=7..11 r=3..min(d,12), 709 Adam phases,
     105 arrays audited 0 feasible: best `1.141841e-5` at (d=11,r=11,K=11)
     near-uniform compression; best non-prior family `7.4038e-5`.
6. **SDP / structural / exact arithmetic / second-order.**
   - w15: HS-Gram m=11 optimal (feasible), m=12 infeasible; actual-scale valid
     Gram feasible r=1..100; d=7 Weyl-covariant level-1 Shor LP **infeasible**
     at m=11 (CLARABEL + SCS backup, margin `8.72e-6`), restricted ansatz only;
     nonlinear d=7 Weyl-covariant search best `6.49354e-5`.
   - w16: `w06` polished_d6 abelian span dim 2, rho rank 33, vertex rank sum
     363 vs r=36; Gc r16 full rank noncommuting (commutant dim 1), non-stationary
     (ratio 0.7508 / 0.6917) and violates `R_Q≥0` on 49/49 cliques; W05 r5
     near-abelian (commutator `5.46e-10`); theta `11.006915724698`, rank(X_opt)=25.
   - w17: pure-Python exact Q(zeta7) arithmetic + exact PSD/LDL + Boolean POVM
     verifier; all selftests pass; 56 stabilizer projectors exact; 13 exact
     covariant tests: 6 PASS (m=1,2,3,10 controls), 7 FAIL, no m=11; lifting
     pipeline selftested (exact m=3,r=2 control lifted with entry residual 0.0;
     prior gns_r36 residual 8.6006e-6 fails gate, ready_for_m11_claim=false).
   - w23: projective-frame seeds d=7..10 are Hessian local minima
     (`λ_min≈+1e-7..3e-7`); d=11,12 are saddles (`λ_min=-1.220e-4`, `-5.327e-5`);
     Newton-CG lowers Fo but cross residual worsens (`1.414e-3→1.722e-3`,
     `1.874e-3→2.105e-3`); in direct PSD beta space 13/13 seeds have
     nonnegative Hessian Ritz values (0 negative-curvature escapes).
7. **Independent census (w21).** 608 m=11 ensembles audited (93 prior + 515
   Pod-2 worker arrays from 876 `.npz`): **0 feasible at 1e-12**, all
   `NOT_READY_RESIDUAL_GE_1e-12`.  34 exact uniform + 19 near-uniform artifacts
   flagged; 555 non-uniform; 571/608 PSD within 1e-9; 31/608 rank-inconsistent
   for schema.  `common.verify_ensemble` cross-check 0 failures/0 disagreements.
   Best genuinely non-uniform = w02 r49 `1.638784746e-6` (uniform_max_dev
   `1.2666e-3`, eigen spread `1.2368e-2`, rank-49 consistent).
8. **Controls & verifier (w20, w21).**  Two exact m=10 zero-error POVM controls
   (rank-1 classical and rank-7 commuting projective, `rho=I_7/7`) have
   independent residual 0.0 and shared-verifier status `checked_noncertificate`
   (`accepted=false`).  Synthetic m=11 near-candidates are rejected (exit 1):
   Gc r16 `3.26358e-5` and W05 r5 `4.7421e-5` fail orthogonality; polished_d6
   `2.5093e-6` fails orthogonality and rank check (33 vs 36).  Verifier
   sha256 `da0a578a…a2764d`, selftest 64/64.  Pod-6 caveat reproduced: missing/
   null-`data` `povm_m11_code` manifests can return bare `accepted=true`; Pod-2
   `validate_manifest_data` rejects them and no bare acceptance is relied on.
9. **Prior-art synthesis (w22).**  Prior residual ledger and closed mechanisms
   mapped with citations; own CLARABEL checks confirm HS-Gram m=11 feasible /
   m=12 infeasible, `theta(G[U])=9.7476824644`, Hales strip masses
   `[3,3,3,3,3,2,3]`, defect `D=49-4m` (m=11→5, m=12→1).  Fresh directions:
   high-dim GNS extraction r=49..121 (done by w01), K=r block frames r=9..11,
   symmetry-broken/twisted Weyl reps, structure-first Q(zeta7) constructions.

## Member roster (24) and contributions

| seat | agent | role / assignment | status (honest) | best residual | files |
|---:|---|---|---|---:|---:|
| 1 | `qd-pod2` | lead: audit, consolidation, ROSTER/POD_REPORT | complete; no m=11 claim | 1.638785e-6 (audit) | 10 |
| 2 | `qd-p2-w01` | canonical Gc reconstruction/audit; high-dim d=7..11; cluster controls | numerical; raw r≥49 non-PSD; best PSD 2.736e-6 | 1.934407e-6 raw; 2.736187e-6 PSD | 55 |
| 3 | `qd-p2-w02` | Riemannian L-BFGS on corrected Gc PSD-factor manifold (r=16,25,36,49) | numerical; d4 uniform artifact; d5..d7 weakly non-uniform drifting to uniform | 1.638785e-6 | 64 |
| 4 | `qd-p2-w03` | L-BFGS / trust-constr / IRLS polish of Gc and d6 lead | numerical; uniform artifacts identified; gc_d6_cont 2.124e-6 | 2.124408e-6 | 90 |
| 5 | `qd-p2-w04` | alternating projections / Dykstra / DR | numerical; AP-z small Gc improvements; no survivor | 1.060434e-5 | 72 |
| 6 | `qd-p2-w05` | deep polish/floor diagnosis of d6 lead; uniform artifact discovery | numerical diagnosis; uniform identity + positive second variation | 1.928209e-6 (uniform floor) | 29 |
| 7 | `qd-p2-w06` | d=7 unrestricted rank-one projective frames (104 runs) | numerical search only | 4.164931e-4 | 164 |
| 8 | `qd-p2-w07` | d=7 Z7² Weyl-Heisenberg covariant theory + search | exact covariant no-go m≤7 + numerics | 2.248852e-5 (infeasible target) | 21 |
| 9 | `qd-p2-w08` | d=7 Z7²-covariant general PSD / block-frame | proved structural no-go (any rank) + SDP | 3.059703e-3 (prior r7 re-audit) | 18 |
| 10 | `qd-p2-w09` | d=8 local-dimension search | numerical near-candidate only | 2.840272e-5 | 199 |
| 11 | `qd-p2-w10` | d=9 local-dimension search | numerical; best is uniform floor | 1.542567e-5 (uniform) | 352 |
| 12 | `qd-p2-w11` | d=10 local-dimension search | numerical no witness | 3.758598e-4 | 21 |
| 13 | `qd-p2-w12` | d=11 local-dimension search | numerical; best is depolarised artifact | 1.141613e-5 (uniform) | 434 |
| 14 | `qd-p2-w13` | non-commuting projective reps / twisted covariance d=7,8 | proved structure + numerical near-candidates | 2.248852e-5 | 29 |
| 15 | `qd-p2-w14` | general PSD factor-rank/block-frame search d=7,8 | numerical; s=1→d no floor lowering | 1.967222e-3 | 80 |
| 16 | `qd-p2-w15` | SDP / moment feasibility bounds | numerical relaxations; no global alpha* claim | 6.49354e-5 (restricted nonlinear) | 23 |
| 17 | `qd-p2-w16` | structural/spectral theory | numerical structural diagnostics only | 2.509345e-6 (prior seed audit) | 21 |
| 18 | `qd-p2-w17` | exact Q(zeta7) arithmetic + lifting pipeline | computer-assisted exact; no exact m=11 | 8.600605e-6 (prior gns_r36 ref) | 20 |
| 19 | `qd-p2-w18` | homotopy / continuation / penalty annealing | numerical; homotopy stalls at positive floors | 6.663456e-4 | 76 |
| 20 | `qd-p2-w19` | global multi-start/basin screen d=7..11 | numerical; 105 arrays, 0 feasible | 1.141841e-5 (near-uniform) | 241 |
| 21 | `qd-p2-w20` | m=10 controls + shared-verifier calibration | controls checked_noncertificate; near-candidates rejected | 0.0 (m=10 control) | 61 |
| 22 | `qd-p2-w21` | independent audit harness and candidate census | audit complete; 608 ensembles, 0 feasible | 1.638785e-6 (best non-uniform) | 46 |
| 23 | `qd-p2-w22` | read-only prior-art synthesis | synthesis; no new claim | — | 6 |
| 24 | `qd-p2-w23` | second-order Hessian / saddle escape / Newton-CG | numerical; no residual lowering; beta-space minima | 2.509345e-6 (prior seed) | 37 |

## Deliverable checks

- `roster_headcount_is_24`: **true** (`ROSTER.json`).
- `n_agent_dirs_is_24`: **true**.
- `all_have_submission`: **true** (24/24 `submission.json`).
- `all_have_readme`: **true** (24/24 `README.md`).
- `all_have_script`: **true** (every member has runnable scripts).
- `all_have_outputs`: **true** (every member has captured outputs/arrays/logs).
- Full machine-readable ledger: `POD_REPORT.json` (deliverable checks, per-member
  status/claim/best_residual/file counts).
- Lead independent audit receipts: `agents/qd-pod2/outputs/lead_audit.json`,
  `lead_uniform_check.json`, `lead_candidate_audit.json`, `lead_top_audit.json`,
  `lead_verifier_checks.log`.

## Exactness / honesty

- No m=11 `povm_code` manifest, no accepted certificate, no residual `<1e-12`.
- m=10 controls are `checked_noncertificate`, not claims.
- All near-candidates labelled numerical and far (>6 orders) above threshold.
- Verifier caveat noted; no reliance on bare `accepted=true` without data.
- Protected/old paths untouched; only
  `runs/round1/pod2_quantum_lower/` written; no git, no installs, no
  `__pycache__`/binaries left.
- Harness restart mid-Round-1: all 23 existing workers re-engaged from intact
  saved files via `send_message`; none was respawned; roster remains 24.
