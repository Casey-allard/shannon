# ROUND 2 — Pod 2: independent V_Q model validation & m11 falsifier/support

**Tree:** `tree-a7e8c2de89848c9d` · **Task:** `task-42` · **Base commit:** `a5a45703`
**Pod lead:** `qd-pod2` · **Round-2 roster headcount:** **24** (lead + existing 23
direct workers `qd-p2-w01..w23`; no new agents, no respawns) · **Write scope:**
`runs/round2/pod2_vq_model_cert/` only.

## Verdict (honest, no loose acceptance)

1. **The intended V_Q Gram localizer `K_V = [[L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]]`
   is valid for every true protocol.** It is the Gram matrix of `{H w}` and
   `{V_Q w}` in the positive `τ`-inner product, with `V_Q=Σ_i B_i(Q0)`,
   `B_i(Q0)=Σ_{u∈Q0} A_i^u`, `Q0={(0,0),(0,1),(1,0),(1,1)}`. Proof uses only
   protocol axioms; no `[H,V_Q]=0` and no invalid `R_Q=H−V_Q⪰0` / `L_{R_Q}⪰0`
   is used. Verified independently by proof + exact rational/Fraction protocols
   + numeric full-space and reduced-block spectra (w01,w02,w03,w08,w10,w13,w15).
   **No validity or misindexing defect in `K_V` itself.**
2. **CRITICAL erratum found and fixed (lead + Pod4 + w23, confirmed w04/w05/w10/w12/w18/w21/w22):**
   Pod 1's first Round-2 export (11:11) stored the last 13,552 PSD rows (10 `VQ:*`
   blocks) as **`+R_k`** with `b=0`, where `R_k x = svec(K_V(x))`. In the conic
   form `A x + s = b`, `s∈K`, this gave slack `s = −svec(K_V(x))`, i.e. it
   enforced **`K_V(x) ⪯ 0`** (invalid), not `K_V(x) ⪰ 0`. The 22 old blocks
   correctly used `A = −R`. Round-1 `scs_vq_probe.py` had the same sign error.
   Pod 1 re-exported the corrected model at 11:22/11:23 with `A_vq = −R`
   (row-major sha256 `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`,
   colmajor `cd68fa43…`, reduced rowmajor `3d1a2a2d…`/`3d1a3a2d…` — see manifest);
   all 21 manifest files/hashes, `svec` row/col permutations, `T_4208`,
   `Aeq749`, `Aineq44`, dims/labels were audited and match (w03,w04,w10,w15,
   w18,w21,w22). **The pre-fix `p≈1.6974e-4` / "~120× suppression" is
   WITHDRAWN and must not be cited as valid-model evidence.**
3. **On the corrected valid model, independent bounded SCS does NOT show
   infeasibility at m=11; it moves to the `p` cap `≈1/49`:**
   - Lead (full 4957 vars, 32 blocks, corrected export as-is): 405 iters/240 s
     status `solved (inaccurate, time_limit)`; **`p = 0.020408282198`**
     (cap `1/49 = 0.0204081633`), objective `−0.020411`; `pres 9.72e-5`,
     `dres 1.07e-3`, eq max `1.65e-7`, ineq viol `5.83e-6`, min PSD eig
     `−1.1839e-4` (`old:E_triv`), VQ worst `−1.0555e-6` (`VQ:E_triv`; other VQ
     blocks positive or ~−2e-10).
   - w11 independent: 501 iters; `p_primal 0.02040984`, `p_dual 0.02040987`,
     res_pri/dual `1.12e-3`, min PSD `−9.24e-5` (`old:E_triv`), VQ worst
     `−2.69e-10`; direct CLARABEL 4 attempts all `NumericalError` at iter 1.
   - w12: exclusion would need exact dual bound `D=0`; corrected SCS gives
     `D=b^T y ≈ +0.020414 > 0` (not dual-feasible, and even if feasible
     `D≈1/49>0` is vacuous). Reduced SCS crude: `p=0.02028`, `D=0.020164`.
   - w23: from lead corrected point, L-BFGS-B min-residual search (80 iters)
     pushes VQ min eig `−1.06e-6 → −2.69e-10` (free p) or `−2.71e-10` (pinned
     `p≈1/49`), old-block min `−1.18e-4 → −8.35e-5`, **`p` stays ≈0.0204**
     (no `p/tau→0` collapse). The K_V cuts that exclude round-1 SCS (top cut
     `−0.0426223`) are all positive (`+0.0152..+0.0343`) at the corrected point.
   - w16 residual audit: no audited point fully feasible on corrected
     749-eq/32-block model; best is w17 `p=1e-3` point (eq `3.4e-20`, ineq
     `3.1e-9`, old22 min `−2.65e-7`, VQ min `−1.0e-14`). Pod 1's Round-2
     `scs_long1_xy`/`scs_longF1_xy` were started before the 11:22 replacement and
     used the pre-errata `+R` model (every reported `VQ:*` min eig equals
     `−max_eig(K_V)` to ≤2e-26): **discard as valid-model evidence.**
   **Conclusion: valid `K_V⪰0` is a genuine new valid cut, strongly violated by
   round-1 SCS (`K_0` PSD ≈−1.6e-17, `K_V` min eig `−0.0426222975`), but it does
   not numerically exclude m=11; the corrected relaxation appears near-feasible
   at the p cap. No primal actual protocol and no exact/dual certificate.**
4. **m=10 control passes** (w17): explicit exact `d=2` protocol
   `H=I2/2`, `A_i^{s_i}=H` on a 10-vertex independent set; exact rational
   `S_10×Aut`-symmetrized moment vector (`p=1/98`); all 32 blocks PSD
   (min eig `−3.77e-17` / VQ `−1.19e-17`), equalities `4.3e-19`, ineq satisfied.
   This confirms the strengthened model does not falsely exclude m=10.
5. **Exact protocols pass `K_V`** (w08: 14/14 exact protocols incl. m=2,3,10,
   noncommuting H,V_Q, indefinite R_Q, Z7² Weyl/Q(zeta7) DFT; worst valid min
   eig `−5.6e-15`; negative control `L_{R_Q}` min `−0.02282` (m=2),
   `−0.02537` (m=3)). w13 exact `Q(zeta7)` pipeline: 28/28 strengthened
   localizers exactly Hermitian & PSD on 7 round-1 exact protocols; exact Gram
   factorizations and LDL^H checks pass.
6. **Current m=11 POVM candidates:** w07 mapped 12 explicit round-1 Pod-2
   candidate arrays (`H=rho`, `A_i^u=beta_i^u`, `τ=Tr/d`) to full 1080×1080
   `K_V`, `K_0`. Every explicit matrix ensemble automatically satisfies
   `K_V⪰0` and `K_0⪰0` (Gram under HS inner product; min eig ≥`−2.8e-18`), yet
   none is a genuine code: `verify_ensemble` residual metric `1.6388e-6..3.2636e-5`,
   zero-product constraints fail. Explicit matrices cannot test the SDP cut;
   only abstract pseudo-moments can violate `K_V`.
   w19 further PSD-projected-polish of the best candidate
   improved w02 d7/r49 `1.638784746e-6 → 1.266689932e-6` (strictly PSD,
   sum `1.73e-17`), still ~6 orders above `1e-12`; w21 census 30 m=11 arrays,
   0 below `1e-12`, 0 loose `accepted=true`.
7. **No certificate, no m=11 code, no corridor move.**
   `10 <= alpha*(C7⊠²) <= 11` unchanged. No exact rational Farkas certificate,
   no exact cyclotomic m=11 code; float SCS/CLARABEL results are diagnostics only.

## Critical sign erratum: hashes

| file | superseded 11:11 (invalid `+R` VQ rows) | corrected 11:22/11:23 (`−R`) |
|---|---|---|
| `VQ_full_Apsd_rowmajor.npz` | `d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91` | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` |
| `VQ_full_Apsd_colmajor.npz` | `e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503` | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` |
| `VQ_red4208_Apsd_rowmajor.npz` | `df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02` | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` |
| `VQ_red4208_Apsd_colmajor.npz` | `ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb` | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` |

`VQ_blocks_rowmajor.npz` (sha `b05bd57f…40dd315`) is unchanged and stores `R`
with `R x = svec(K_V(x))`; the mistake was only stacking `+R` into conic `A`.
Manifest `VQ_MODEL_SHA256.json` (corrected) sha `ab7f1a54…`; updated
`VQ_MODEL_INTERFACE.md` sha `dd87685c…` (later snapshot `6b2f83ff…`). Some files
changed mtime/hash during correction; w18's `INTERFACE_AUDIT.md/json` records
old→new hashes and documentation caveats (stale md timestamp/§5 narrative,
`nreal=4b` convention, float32/float64 not exact rational certificate).

## Pod-1 Round-2 wrap note (recorded for audit; not independently solved by Pod 2)

Pod 1 withdrew `scs_long1_xy`/`scs_longF1_xy` (pre-errata) and reports only
corrected `scs_corrF1`: `p=0.02040740`, dual bound `+0.02040739`, min eig
`−6.72e-5` (2001 iters/944 s) — consistent with Pod 2's corrected-model SCS
`p≈0.020408≈1/49` and near-feasibility. Pod 1 also exported a new valid stronger
localizer `M3 = Gram{Hw, B_0(Q0)w, V_Q w}` (10 blocks, dims
`[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows; `A_M3` sha
`fef0d53f…`; manifest `VQM3_MODEL_SHA256.json` sha `cb0112c1…`); at the corrected
VQ SCS point `K_0/K_V` are PSD but `M3` is violated in 8/10 blocks up to
`−2.48e-4`. No SCS solve on M3 was run in Round 2; Pod 2 has not independently
checked M3 yet (recommended Round-3 item). Corrected VQ model hashes are
unchanged from the table above. `VQ_MODEL_INTERFACE.md` updated sha
`49f5f472…`/`6b2f83ff…` (doc corrections + M3 addendum).

## Independent validation receipts (highlights)

- **w01 validity proof:** `K_V=G†G⪰0` from `H=H†, V_Q=V_Q†`; `B_iB_j=0`,
  `V_Q²=ΣB_i²`; explicit math proof + 4 exact Fraction protocols (m=2 non-uniform
  with `R_Q` indefinite min `−0.125`; m=2 noncommuting `[H,V_Q]≠0`; m=3 all
  `B_i≠0`; m=10 classical); all valid localizers PSD, `L_{R_Q}` negative.
- **w02 / w06 / w14 full-space `K_V`:** at round-1 `scs_probe_x`
  (`p=0.02040544716098619`), full 1080×1080 min eig
  `−0.04262229747729354` (Pod1 full direct `−0.042622297477293514`, diff `2.8e-17`;
  float32 block union `−0.042622297525739636`, diff `4.8e-11`); max eig `2.6737434`,
  trace `76.57725`; 14 negative eigenvalues (`<−1e-6`), negative blocks only
  VQ triv: A1_triv 3, A2_triv 2, B1_triv 1, B2_triv 2, E_triv 3×2 copies; all
  std blocks positive. `K_0` full min eig `−1.22e-17` (PSD). At `scs_vq_x`
  `K_V` range `[−2.1264926e-6, +5.772807e-6]`, `K_0` min `−3.95e-8`; `K_V`
  still violated at that pre-fix point.
- **w03 orbit/representation audit (PASS):** independent rebuild Aut(C7⊠²)=392,
  D4(Q0)=8, mult `(10,3,6,6,12)`; block dims `2b=[42,20,12,6,24,12,24,12,48,24]`,
  copies triv `(1,1,1,1,2)`, std `(9,9,9,9,18)`, weighted total 1080; realified
  `nreal=[84,40,24,12,48,24,48,24,96,48]`; svec rows sum 13,552; all 18 files
  match; no mismatch.
- **w04 svec audit:** `R0..R9` correct `+R` float32; row-major √2 realified svec;
  reconstruction/Hermiticity errors ≤4.55e-13; decoded reduced multiset vs full
  max eig diff `8.63e-9` at SCS x / `7.32e-14` at scs_vq_x; alternative
  conventions fail by 0.59–1.11 (no order/scaling error). Corrected export
  verified (A tail `−R` diff 0; old rows equal prior; Acol=Arow[perm]; red=A@T).
- **w05 formula audit** (see README): `build_vq_blocks.py` per_site/T same-diff
  combos, `m·cA2`, HA/AA factors and Hermitian symmetry verified against
  definitions; no formula error found beyond the export sign.
- **w09 small-m calibration:** m=2,3,4,10 reduction dimension/copy formulas and
  random full-vs-reduced spectrum identity PASS (max eig error `5e-11`).
  (A prototype orbit-averaged m=10 x had negative full K_V `−1.357`; flagged as
  prototype averaged-moment issue, not a reduction mismatch. w17's explicit
  exact m=10 symmetrized moment vector is the authoritative m=10 control and is
  feasible on all 32 blocks.)
- **w10 localizer audit:** all valid localizers proved; `L_{R_Q}` invalid with
  exact rational m=2 nonuniform protocol (`R_Q` eig `−1/8,3/8`,
  `L_{R_Q}` min `−0.0228234933`); `p` column zero in all VQ blocks (no hidden
  invalid inequality); `Σ_iK_i=K_V+diag((m−1)L_{H²},0)`.
- **w11 independent corrected SCS:** see verdict; CLARABEL `NumericalError`.
- **w12 dual/Farkas:** exclusion requires exact `D=0`; corrected `D≈+0.0204`
  vacuous; pre-fix dual `D=8.49e-5` fits wrong-sign model residual 3.19e-5 but
  valid-sign residual 1.876e3 (withdrawn).
- **w14 family projection:** leading negative mode families: old `−4.09e-3`,
  X `+3.98e-2`, E `+3.30e-2`, T `−1.114e-1` (new `L_{H V_Q}` cross moments
  dominate); cut `τ((HU+V_QW)†(HU+V_QW))≥0` value `−0.0426223`; not a trivial
  2×2 C-S artifact (max single-word ratio 0.8985<1; full 42×42 −4.262e-2);
  11 gradient inequalities saved.
- **w15 reduced-vs-full random check:** 29 points, worst relative discrepancy
  `3.21e-8`, full Hermiticity `0`; master blocks Hermiticity ≤7.3e-12.
- **w16 residual audit:** corrected model hashes 21/21; no fully feasible point;
  `scs_aug_x` satisfies old 746 basis (`1.24e-8`) but violates A749 by
  `0.013559` (cross_E); `scs_probe_x` violates A749 by `4.27184`;
  `homog_feas_z` normalized violates A749 by `1.26063`; Pod1 `scs_long1/F1`
  pre-errata discarded.
- **w17 m=10 control:** PASS; explicit exact protocol + exact rational
  symmetrized `x`, all 32 blocks PSD, p=1/98.
- **w18 interface audit:** `ALL_CRITICAL_CHECKS_PASS=true`; 21 hashes/bytes,
  shapes/nnz, E793/E749 rank 749, Aineq rank 21, `T` exact N den {1,2,4,8},
  `E793@(8T)=0`, svec perm exact, reduced identities exact; erratum documented.
- **w19 candidate search/GNS:** PSD polish `1.638784746e-6 → 1.266689932e-6`
  (w02 d7/r49, strictly PSD); Weyl Fourier seeds best `4.32e-4`; GNS from
  pre-fix `scs_vq_x` non-PSD/not code; pre-fix 120× claim withdrawn in addendum.
- **w20 independent compression note** (see README): `K_V` is a compression of
  the full degree-4 moment matrix; no additional invalid constraints.
- **w21 independent audit/census:** corrected-model hashes/structure/sign PASS;
  lead corrected SCS reproduced to 3.7e-17; 30 m=11 Pod-2 arrays audited,
  0 below `1e-12`, best `1.2666899315e-6`; 0 loose `accepted=true`;
  discrepancies final scan empty.
- **w22 prior-art/synthesis:** K_V already recognized valid in prior w06
  README/DEFINITIONS but not assembled; not implied by ten K_i (Schur factor
  m vs 1); old→new hash erratum + pitfall checklist for Pod4/Pod5.
- **w23 cuts/min-residual:** 8 valid cuts from top doubled modes cut round-1
  SCS but all positive at corrected point; min-residual pushes VQ to ~−2.7e-10
  at `p≈0.0204`, old-block floor ~−8.35e-5; no p→0 collapse.

## Roster (24) and round-2 assignments/status

| seat | agent | assignment | status | key result |
|---:|---|---|---|---|
| 1 | `qd-pod2` | lead: sign/hash/full audit; corrected-model SCS; RSTR/POD report | complete | SCS p=0.02040828≈1/49; sign erratum |
| 2 | `qd-p2-w01` | first-principles validity proof of K_V | proof + exact protocols PASS | K_V valid; 4 exact protocols |
| 3 | `qd-p2-w02` | full 1080×1080 K_V rebuild; export audit | diagnostic complete | K_V min eig −0.0426222974773 |
| 4 | `qd-p2-w03` | orbit/representation audit | PASS | dims 1080, rows 13552, no mismatch |
| 5 | `qd-p2-w04` | svec/sign/scale/hash audit | PASS corrected export | R blocks correct; +R bug confirmed |
| 6 | `qd-p2-w05` | formula audit of build_vq_blocks.py | audit complete | no formula error beyond export sign |
| 7 | `qd-p2-w06` | K_V evaluation at SCS points | diagnostic complete | −0.0426222974773; scs_vq_x |
| 8 | `qd-p2-w07` | map Pod2 m11 candidates to moments | diagnostic complete | explicit arrays auto-satisfy K_V; fail zero products |
| 9 | `qd-p2-w08` | exact-protocol falsification | PASS 14/14 exact protocols | no valid localizer violation; L_RQ negative |
| 10 | `qd-p2-w09` | small-m calibration | PASS reduction/spectrum | m=2,3,4,10; prototype x flagged |
| 11 | `qd-p2-w10` | alternative localizers audit | complete | R_Q invalid; no hidden inequality |
| 12 | `qd-p2-w11` | independent corrected SCS/CLARABEL | numeric diagnostic | p≈0.0204098≈1/49; CLARABEL NumericalError |
| 13 | `qd-p2-w12` | dual/Farkas-side analysis | diagnostic only | D≈+0.020414 vacuous; no exclusion |
| 14 | `qd-p2-w13` | exact Q(zeta7) validity cell | exact PASS 28/28 | 7 exact protocols all PSD |
| 15 | `qd-p2-w14` | spectral/cutting analysis | diagnostic complete | T moments dominate cut; no trivial 2×2 |
| 16 | `qd-p2-w15` | reduced-vs-full K_V random check | PASS | 29 pts rel err ≤3.2e-8 |
| 17 | `qd-p2-w16` | residual audit of SCS points | complete | long1/F1 pre-errata; no feasible point |
| 18 | `qd-p2-w17` | m=10 control/non-exclusion | PASS | explicit exact x; all 32 blocks PSD |
| 19 | `qd-p2-w18` | interface/hash/reproducibility audit | PASS corrected export | 21/21 hashes; erratum + caveats |
| 20 | `qd-p2-w19` | compatible code search/GNS | numeric; no code | PSD polish 1.266689932e-6; pre-fix claim withdrawn |
| 21 | `qd-p2-w20` | independent compression/validity note | complete | K_V compression of full degree-4 moment matrix |
| 22 | `qd-p2-w21` | audit harness + final census | PASS audit | 30 arrays, 0 <1e-12, 0 loose accepted |
| 23 | `qd-p2-w22` | prior-art synthesis/pitfall checklist | synthesis | old→new hashes, citations |
| 24 | `qd-p2-w23` | perturbation/cutting/min-residual | numeric diagnostic | cuts positive at corrected point; p≈0.0204 |

## Deliverables

- `ROSTER.json` (headcount 24), `ROUND2_REPORT.md/json` (and `POD_REPORT.md/json`
  equivalent), `agents/<agent>/` for lead + 23 workers with `README.md`,
  `submission.json`, runnable `scripts/`, captured `outputs/`.
- Lead receipts: `agents/qd-pod2/outputs/{lead_scs_corrected.json,
  lead_scs_corrected_x.npz, lead_corrected_scs.log}` and
  `scripts/{lead_corrected_scs.py, assemble_round2.py}`.
- Final Pod-2 output: **no certificate, no m=11 code, no exact lift; intended
  `K_V` valid; corrected-model SCS near-feasible at `p≈1/49`; pre-fix `p≈1.7e-4`
  withdrawn.** `alpha*(C7⊠²) ∈ {10,11}` unchanged.
