# qd-p2-w13 — Round 2: exact `Q(zeta7)` evaluation of the `V_Q`-strengthened localizers on exact protocols

**Agent:** `qd-p2-w13` · **Pod:** `pod2_vq_model_cert` · **Task:** `task-42`
**Assignment:** keep the small exact `Q(zeta7)` construction cell; evaluate the strengthened constraints `K_V`, `K_0`, `L_{(H−V_Q)²}`, `L_{V_Q²}` on the exact protocols available (ideal m=1 Weyl orbit / m=10 classical / exact projective-stabilizer protocols) and verify PSD exactly (or with certified interval/rational arithmetic).
**Write scope:** `runs/round2/pod2_vq_model_cert/agents/qd-p2-w13/` only. No subagents, no git, no installs, `CUDA_VISIBLE_DEVICES=''`, pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline — exact pass/fail

- **PASS (exact, all 7 protocols):** all four strengthened localizers
  `K_V`, `K_0(Q0)`, `L_{(H−V_Q)²}`, `L_{V_Q²}` are Hermitian and **exactly PSD** on every
  exact `Q(zeta7)` protocol tested (7 protocols, 28 matrices). Every matrix is
  certified over `Q(zeta7)` by an explicit exact Gram factorization (`K=(1/d)C C*`)
  and independently by exact `LDL^H` elimination (`zeta7.psd_check`: `psd=True` on
  all 28 blocks, sizes 2–16). Numeric float embeddings give min eigenvalues only
  at roundoff level (`≥ −1.86e-17`). No sign/scale/convention inconsistency is
  detected in the strengthened localizers on genuine exact protocols.
- **Exact structures compatible with the strengthened constraints exist** at
  m=1,2,3,10 (the m=10 classical independent-set protocol is the exact optimum,
  `alpha(C7⊠2)=10`). **No exact m=11 protocol exists among the round-1 artifacts**
  (all w17 exact m=11 families failed exact cross-zero orthogonality), so this
  exercise is a validity check, **not** an m=11 feasibility or infeasibility claim.
- Honest scope: these exact protocols all have rank-one/structured effects and
  reduced word space dimension `N_red = 8` (or 2 for the classical m=10 code);
  they exercise the localizer definitions on non-uniform `H` and nontrivial
  cyclotomic entries, but do **not** exercise the m=11, 540-word / 1080×1080 `K_V`
  block. The stronger model's m=11 exclusion status is unchanged by this seat.

## 1. Exact protocol inputs (from round-1 `qd-p2-w17`, read-only)

Copied verbatim into `scripts/` (hashes below): `zeta7.py`, `weyl7.py`,
`exact_povm.py`, `covariant_exact.py`. All matrices are over
`Q(zeta7)=Q[z]/(Phi7)` with `Fraction` coefficients; no floating point enters any
exact decision.

| protocol | source (w17 `covariant_exact`/selftests) | d | m | exact POVM check |
|---|---|---:|---:|---|
| `A1_full_orbit_m1_stabilizer` | `full_orbit_ensemble([P_(1,0;0)])`, rho=I_7/7 | 7 | 1 | PASS |
| `B1_line_support_rows_m1` | `line_support_ensemble(v=(1,1,0..), H=<(1,0)>, coset (0,0))` | 7 | 1 | PASS |
| `B2_line_support_rows_m2` | same, cosets rows (0,0),(0,2) | 7 | 2 | PASS |
| `B3_line_support_rows_m3` | same, cosets rows (0,0),(0,2),(0,4) | 7 | 3 | PASS |
| `B4_line_support_diagonal_m1` | `line_support_ensemble(v, H=<(1,1)>, coset (0,0))` | 7 | 1 | PASS |
| `C1_classical_independent_set_m10_r2` | `independent_set_code(independent_set_m10(), r=2)` | 2 | 10 | PASS |
| `SYN_zeta_m3_r2_control` | w17 exact cyclotomic control: `beta^{7x+y}=(1/14)[[1,z^{-x}],[z^x,1]]`, rows y∈{0,2,4}, rho=I_2/2 | 2 | 3 | PASS |

Every protocol was re-verified exactly with `exact_povm.verify_ensemble_exact`
(`stop_on_first_cross=True`): Hermitian rho/all betas, `Tr rho=1`, PSD rho/all betas,
completeness exact, cross-zero exact over all 441 ordered confusable pairs
(`cross_nonzero_count=0`). See `protocol_exact_check` in
`outputs/01_strengthened_exact_report.json`.

## 2. Definitions evaluated

Sites `(i,u)`, `i=0..m−1`, `u∈Z7²` (49 vertices); `tau(X)=Tr(X)/d`, `tau(1)=1`.
`Q0={(0,0),(0,1),(1,0),(1,1)}` (site indices `[0,1,7,8]`),
`B_i(Q0)=Σ_{u∈Q0} A_i^u`, `V_Q=Σ_i B_i(Q0)`, `R_Q=H−V_Q`.
Word list `W=[1] ∪ [A_{j,x}: j=0..m−1, x∈Z7²]` (ordered spanning list, `1+49m`
entries), with exact deduplication of identical nonzero words and removal of zero
words. The Gram matrix on the full ordered list is a repeated/zero-row dilation
`D G_red D^T` (congruence) of the Gram matrix on the reduced list, so PSD is
equivalent.

```
L_{XY}[w,w'] = tau(w^† X Y w') = tau((Xw)^† (Yw')) = (1/d) Σ_ij conj((Xw)_ij) (Yw')_ij
K_V  = [[L_{H²},  L_{H V_Q}],   [L_{V_Q H},  L_{V_Q²}]]
K_0  = [[L_{H²},  L_{H B_0}],   [L_{B_0 H},  L_{B_0²}]]   (B_0 := B_0(Q0))
L_{(H−V_Q)²} = L_{R_Q²},   L_{V_Q²} = L_{V_Q V_Q}
```

Certification method (`01_evaluate_strengthened_exact.py`):
1. **Exact identity / factorization.** For Hermitian `X,Y`, `L_{XY}[a,b]` is
   computed as the exact coordinate inner product `(1/d) Σ_ij conj((Xw_a)_ij)(Yw_b)_ij`
   over `Q(zeta7)`. Hence `K_V=(1/d) C C*` with `C` the stacked coordinates of
   `{H w_a}` and `{V_Q w_a}` in `M_d`; `K_0`, `L_{R_Q²}`, `L_{V_Q²}` are analogous
   Gram matrices (`C_0=[C_H;C_{B_0}]`, `C_R`, `C_V`). Every such matrix is PSD over
   `C` by construction; the exact arithmetic confirms the entries equal the
   defining traces.
2. **Direct trace-formula spot checks.** For each protocol, 12 entries (2 per
   block: HH, HV, VV, HB, BB, RR) are independently recomputed as
   `(1/d) Tr(w_a^† X Y w_b)` (explicit matrix products + trace over `Q(zeta7)`) and
   compared with the stored matrix entries. **84/84 equal exactly.**
3. **Exact `LDL^H` PSD confirmation.** `zeta7.psd_check` (pivoted symmetric
   elimination over `Q(zeta7)` with exact sign oracle) returns `psd=True` for all
   28 blocks; ranks recorded. No block exceeded the LDL limit 30 here (largest
   block size 16).
4. **Exact algebraic identities** verified entrywise: `L_{R_Q²}=L_{H²}−L_{HV_Q}−L_{V_QH}+L_{V_Q²}`,
   `L_{V_Q²}=L_{VV}`, `L_{V_Q²}` is the bottom-right block of `K_V`, and for m=1
   `K_0=K_V` (because `B_0(Q0)=V_Q`); all true.

## 3. Results table (exact verdicts + float diagnostics)

`N_red` = reduced word-space size; block sizes: `K_V`,`K_0` are `2N_red×2N_red`,
`L_R2`,`L_V2` are `N_red×N_red`. `LDL rank` from `zeta7.psd_check`; `min eig` is the
float-embedding diagnostic only (exact verdict is `psd=True`).

| protocol | N_red | exact PSD (KV,K0,R2,V2) | LDL ranks (KV,K0,R2,V2) | min eig KV | min eig K0 | min eig L_R2 | min eig L_V2 |
|---|---:|---|---:|---:|---:|---:|---:|
| A1 m=1 Weyl orbit | 8 | PASS PASS PASS PASS | 7, 7, 7, 2 | −3.79e-20 | −3.79e-20 | −8.47e-22 | −6.19e-23 |
| B1 rows m=1 | 8 | PASS PASS PASS PASS | 4, 4, 3, 3 | −8.17e-19 | −8.17e-19 | −1.83e-18 | −1.21e-19 |
| B2 rows m=2 | 8 | PASS PASS PASS PASS | 4, 4, 3, 3 | −8.17e-19 | −8.17e-19 | −1.83e-18 | −1.21e-19 |
| B3 rows m=3 | 8 | PASS PASS PASS PASS | 4, 4, 3, 3 | −8.17e-19 | −8.17e-19 | −1.83e-18 | −1.21e-19 |
| B4 diagonal m=1 | 8 | PASS PASS PASS PASS | 13, 13, 8, 5 | 0.0 | 0.0 | +8.296e-6 | 0.0 |
| C1 classical m=10, r=2 | 2 | PASS PASS PASS PASS | 1, 1, 0, 1 | −7.21e-18 | −7.21e-18 | 0.0 | 0.0 |
| SYN exact cyclotomic m=3,r=2 | 8 | PASS PASS PASS PASS | 4, 4, 3, 3 | −1.86e-17 | −1.86e-17 | −4.86e-18 | −1.80e-19 |

`N_red` explanation: A1's "full Weyl orbit" of the stabilizer projector
`P_(1,0;0)` has **7 distinct** nonzero effects (each appears 7× among the 49
translations; `Σ_{7 distinct} A = I/49`), so `W` reduces from 50 words to 7
distinct effects + identity = 8. B1–B3 have 7 distinct column effects reused across
messages; B4 has 7 diagonal-orbit effects; SYN has 7 distinct zeta matrices reused
across its 3 messages; C1 reduces from 491 words to `{I, rho}` (N=2) because
`beta_i^{s_i}=rho=I_2/2` and all other effects are zero.

## 4. Protocol diagnostics (`02_protocol_diagnostics.py`, exact)

| protocol | Tr H | Tr V_Q | V_Q PSD | R_Q=H−V_Q PSD* | V_Q²=Σ B_i² | B_iB_j=0 (i≠j) |
|---|---:|---:|---|---|---|---|
| A1 | 1 | 4/49 | yes | yes | exact | exact |
| B1 | 1 | 2/7 | yes | yes | exact | exact |
| B2 | 1 | 2/7 | yes | yes | exact | exact |
| B3 | 1 | 2/7 | yes | yes | exact | exact |
| B4 | 1 | 2/7 | yes | yes | exact | exact |
| C1 | 1 | 1 | yes | yes | exact | exact |
| SYN | 1 | 2/7 | yes | yes | exact | exact |

`*` These particular exact protocols happen to satisfy `R_Q=H−V_Q⪰0`; no general
`R_Q⪰0` assumption is used or claimed (the round-2 context notes `R_Q⪰0` is false
for general non-uniform `H`; the invalid constraint `L_{R_Q}` was **not**
imposed). All `V_Q²=Σ_i B_i(Q0)²` and `B_i(Q0)B_j(Q0)=0 (i≠j)` identities are exact.

## 5. Interpretation / limitations

- **Validity check passed:** on every exact protocol available, the strengthened
  localizers are Hermitian PSD exactly, as they must be for true protocols. This
  supports the algebraic correctness/sign conventions of `K_V`, `K_0`,
  `L_{(H−V_Q)²}`, `L_{V_Q²}` at the level of actual exact `Q(zeta7)` protocols
  (including non-uniform `H` in B1–B4 and genuinely cyclotomic entries in SYN and
  A1). It cannot by itself validate the large m=11 symmetry-reduced block export
  (Pod 1 / Pod 4's task), only the underlying localizer definitions.
- **No exact m=11 protocol was available:** w17's exact m=11 families
  (`A4_full_orbit_m11_mixed_stabilizers`, `A5_full_orbit_m11_generic_rank1`,
  `C2_classical_independent_set_m11_bad`) all fail exact cross-zero; the best
  exact m here is 10 (classical). Therefore this seat does **not** claim any m=11
  feasibility, and does **not** claim the strengthened model is feasible or
  infeasible at m=11. `alpha*(C7⊠2) ∈ {10,11}` is unchanged.
- **Scope of word spaces:** all tested exact protocols reduce to `N_red ≤ 8`
  (`K_V` size 16), far below the m=11 model's 1080×1080; the 13,552-row reduced
  block export and the SCS-based infeasibility diagnostics are untouched here.
- No `<1e-12`/residual/certificate overclaim: this is an **exact arithmetic**
  validity evaluation of named localizer constraints on true protocols; no
  `povm_code` manifest or exclusion certificate is produced.
- Pod-1 sign-corrected VQ export note (VQ tail `A=−R`; `K_V` valid) was received
  at 11:22/11:23 and does not affect this exact `Q(zeta7)` cell.

## 6. Scripts / outputs / hashes

| file | purpose |
|---|---|
| `scripts/01_evaluate_strengthened_exact.py` | builds the 7 exact protocols, reduces word lists, computes exact `K_V,K_0,L_R2,L_V2`, Gram-factorization PSD certificate, trace spot checks, exact LDL checks, numeric diagnostics; writes report + numeric block `.npz` |
| `scripts/02_protocol_diagnostics.py` | exact `Tr V_Q`, PSD/ranks of `V_Q`, `R_Q`, identities `V_Q²=ΣB_i²`, `B_iB_j=0` |
| `scripts/zeta7.py`, `scripts/weyl7.py`, `scripts/exact_povm.py`, `scripts/covariant_exact.py` | verbatim copies of round-1 `qd-p2-w17` exact modules (read-only inputs) |
| `outputs/01_strengthened_exact_report.json` | full exact report: per-protocol protocol check, identities, block sizes/hashes, LDL results, numeric min eigs, spot checks, timings |
| `outputs/02_protocol_diagnostics.json` | exact diagnostics table |
| `outputs/01_evaluate_strengthened_exact.log`, `outputs/02_protocol_diagnostics.log` | captured stdout |
| `outputs/01_blocks_<protocol>.npz` | numeric float embeddings of `KV,K0,L_R2,L_V2,L_H2,L_HV` for inspection only |

SHA-256 of key outputs: `outputs/01_strengthened_exact_report.json` =
`dc221765bc0505a6712931a4ac8a0ebcc47a51f78cd7a2091cb8bf23846a228b`;
`outputs/02_protocol_diagnostics.json` =
`0767e0e250e60126ab2a72ace687e19db562744e7f5fdd64116bcfba12dacbea`.
Copied module hashes: `zeta7.py` `896e8763…790ac`, `weyl7.py` `15c15cec…0f16`,
`exact_povm.py` `8f573e7d…9708`, `covariant_exact.py` `ef5acbdc…aa5`
(full hashes in `submission.json`).

## 7. Reproduction

```bash
cd runs/round2/pod2_vq_model_cert/agents/qd-p2-w13
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_evaluate_strengthened_exact.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_protocol_diagnostics.py
```
Total exact runtime ≈ 6.4 s. No writes outside this directory; no other Pod's
round-2 results read (only Pod 1 `VQ_MODEL_INTERFACE.md`, `SYNC_01.md` §6,
`ROUND2_CONTEXT.md`, and round-1 `qd-p2-w17` exact artifacts + round-1 `c7sq` were
read).
