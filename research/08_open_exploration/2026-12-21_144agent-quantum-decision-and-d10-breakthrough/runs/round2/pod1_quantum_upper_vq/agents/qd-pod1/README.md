# qd-pod1 — Pod 1 lead, Round 2 (task-41, V_Q-strengthened model)

**Status: complete honest negative + new stronger valid localizer built.** No `alpha*(C7⊠2)<=10`
certificate; `alpha*(C7⊠2) in {10,11}` unchanged.

## What happened in Round 2
- Published `VQ_MODEL_INTERFACE.md` + hashed corrected VQ model under `model/`: 32 PSD blocks
  (22 prior + 10 valid V_Q Gram blocks), 33,048 svec rows, 749 independent equality rows,
  44 inequalities, 4,957 vars, exact rational elimination T (4208 free vars), row-major
  (SCS) and COLUMN-major (CLARABEL) exports.
- **Sign erratum**: first export had VQ rows `+R` (enforcing `K_V<=0`). Caught by Pod2/Pod4;
  fixed: VQ rows `-R`, slack `b-Ax=+svec(K_V(x))` verified exactly. Round-1 `scs_vq_probe`
  p=1.697e-4 and pre-erratum Round-2 runs `scs_long1/scs_longF1` are WITHDRAWN
  (moved to `outputs/WITHDRAWN_prerratum/`).
- Corrected-sign solve: SCS full 4957-var + 749-eq run `outputs/scs_corrF1.*` reaches
  p=0.02040740 (dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig -6.72e-5;
  2001 iters/944 s, time-limited). w07 reduced run stays ~0.0204; Pod2 independent
  p=0.02040828; w17 p=0.001 solved feasible. **Valid V_Q Gram localizer alone does NOT
  exclude m=11.**
- CLARABEL (w08, correct column-major): 33.6 s setup, 58 s/iteration, NumericalError at
  iter 1 — not practical at 33k PSD rows.
- **New stronger valid localizer M3** = `Gram{H w, B_0(Q0) w, V_Q w}`: 10 blocks, dims
  `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows (each row a scaled copy of an
  existing K/VQ row). Files `model/VQM3_*`, manifest `model/VQM3_MODEL_SHA256.json`.
  Probe at corrected VQ SCS point: K0/KV PSD but M3 violated in 8/10 blocks (up to
  -2.48e-4). **No M3-augmented SDP solve was run before wrap-up** — primary Round-3 lead.
- Gap sub-track: w19 proved sharp `f(d)=floor(7d/2)` with exact integer attainments;
  w22 corrected trace inequality/CTI + obstructions; w18 shows K_V does not imply strip;
  general strip inequality remains open.

## Honest certificates
- No exact/rational Farkas dual `Y>=0`, no `npa_degree4` manifest, no `rational_farkas`
  exclusion certificate. Exact rational isotypic basis export still pending per w03.
- All SCS numbers are diagnostics only.

See `ROUND2_REPORT.md/json`, `ROSTER.json`, `VQ_MODEL_INTERFACE.md`, `model/VQ_MODEL_SHA256.json`,
`model/VQM3_MODEL_SHA256.json`.
