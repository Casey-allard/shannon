# qd-p4-w01 — Round-2 interface & hash audit of the V_Q-strengthened degree-4 model

**Agent:** `qd-pod4/qd-p4-w01`
**Pod:** Pod 4 (V_Q certification), Round 2 / task-44
**Campaign root:** `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/`
**Only write directory:** `runs/round2/pod4_vq_certification/agents/qd-p4-w01/`

## Verdict (honest)

**PASS_HASH_INTERFACE_AUDIT_WITH_HEADER_TIMESTAMP_NOTE.**

Post-fix model files verify **21/21** against the current manifest (`model/VQ_MODEL_SHA256.json`, sha256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`, exported_utc
`2026-12-21T16:23:35Z`); the corrected `VQ_MODEL_INTERFACE.md` hash table (sha256
`6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef`, bytes 12201) matches all
21 files and the manifest. 48/49 checks pass; the only failed check is the minor header
timestamp note: the interface header still prints `Generated: 2026-12-21T16:11:21Z` while
the manifest/export is `16:23:35Z`. No hash mismatch, no missing listed file, no unlisted
model file. Full machine-readable audit: `INTERFACE_AUDIT.json` (and rendered
`INTERFACE_AUDIT.md`). Snapshot: 93 files in the Pod1 Round-2 tree, inventory digest
`a4221d23182648aabaca81460f2d5b5fe096e22005cba66fd07f794db86105fd`.

## Pre-fix / post-fix erratum history

1. **Pre-fix snapshot (~16:11:21Z):** first export (`export_vq_model.py` old hash prefix
   `931a3dbd…`, manifest prefix `bcc79eda…`, interface prefix `43a84a35…`) passed an initial
   hash audit but was mathematically sign-inconsistent: the 10 VQ blocks were stacked as `+R`
   into `Apsd` while conic form `A x + s = b` requires `A = -R`, enforcing `-K_V(x) ⪰ 0` (invalid).
2. **Post-fix export (16:23:35Z, current):** `export_vq_model.py` now sets
   `Apsd_vq = -(stack R)`. All four VQ-containing PSD exports changed:
   | file | old sha256 (bytes) | post-fix sha256 (bytes) |
   |---|---|---|
   | `VQ_full_Apsd_rowmajor.npz` | `d31132f7…` (11,227,318) | `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad` (11,227,253) |
   | `VQ_full_Apsd_colmajor.npz` | `e856cdd3…` (11,058,145) | `cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9` (11,058,030) |
   | `VQ_red4208_Apsd_rowmajor.npz` | `df0cd59a…` (17,016,014) | `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457` (17,016,233) |
   | `VQ_red4208_Apsd_colmajor.npz` | `ff7e1246…` (16,967,246) | `5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724` (16,967,298) |
   - `VQ_blocks_rowmajor.npz` remains raw `+R` (unchanged hash `b05bd57f…`); exported `Apsd*` rows are
     `-R` including the 13,552 VQ rows (verified: `Apsd_rowmajor[19496:,:] == -vstack(R0..R9)`, diff 0;
     `+R` diff is all 3,194,867 VQ nnz).
   - `VQ_MODEL_INTERFACE.md` was updated with the corrected hash table and an explicit ERRATUM
     withdrawing the Round-1 `+R` SCS `p≈1.70e-4` result; header `Generated:` timestamp and §5 bullet
     wording still lag (flagged minor below).
3. Any Round-2 run started before ~11:24 ET on the old export must be discarded / re-run on the
   corrected hashes.

## Model/interface extracted and audited

- **Protocol:** `G = C7 ⊠ C7` on `Z7×Z7` (49 vertices, cyclic L∞≤1 adjacency); m=11 messages;
  `H≥0, Tr H=1, A_i^u≥0, Σ_u A_i^u=H, A_i^u A_j^v=0` for `i≠j, u∼=v`; `τ(X)=Tr(X)/d`,
  `τ(1)=1`, `p=1/(49d)`. Basis `W = span{1}∪{A_{j,x}}` (dim 540).
- **Variables:** 4,957 = old degree-3 392 (`p=1`, 10 `a_d`, 10 `b_d`, 371 real T3) + X 20 +
  E 1,463 + T 3,082; order old 0..391, X 392..411, E 412..1874, T 1875..4956.
- **PSD blocks:** 32 = 22 prior old+K blocks + 10 `VQ:*` blocks; dims
  `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`;
  total svec rows 33,048 = 19,496 old/K + 13,552 VQ.
- **Prior K_i localizers:** `K_i(Q0) = [[L_{H²}, L_{H B_i}],[L_{B_i H}, L_{B_i²}]] ⪰ 0`,
  `B_i(Q0)=Σ_{u∈Q0} A_i^u`.
- **New V_Q Gram localizer:** `V_Q = Σ_{i=0}^{m-1} B_i(Q0)`; `L_{XY}[w,w'] := τ(w† X Y w')`;
  **`K_V = [[L_{H²}, L_{H V_Q}],[L_{V_Q H}, L_{V_Q²}]] ⪰ 0`** (valid for every protocol since H,V_Q
  self-adjoint), equivalently `L_{(cH+dV_Q)²} ⪰ 0` for all real c,d. Not implied by ten K_i blocks:
  summing K_i gives multiplier m on `L_{H²}` and Schur complement
  `L_{V_Q²} ⪰ (1/m)L_{H V_Q}^* L_{H²}^{-1} L_{H V_Q}`, whereas `K_V ⪰ 0` gives the m-times stronger
  bound. `L_{V_Q²}`, `L_{(H−V_Q)²}` are compressions of `K_V`.
- **Coefficient formulas:** `HA = L_{H V_Q}` old part `τ(HV_Q)=m·cHA`,
  `τ(HV_Q A_{j,v})=cHA1_rel[0,v]+(m−1)cHA1_rel[1,v]`, `τ(A_{j,v}HV_Q)=cAH1_rel[0,v]+(m−1)cAH1_rel[1,v]`,
  new part `T_V[s,t]=Σ_i τ(A_s H B_i(Q0) A_t)`; `AA = L_{V_Q²}` old part `τ(V_Q²)=m·cA2`,
  `τ(V_Q² A_{j,v})=cAA1_rel[0,v]+(m−1)cAA1_rel[1,v]`, new part
  `E_V[s,t]=Σ_i τ(A_s B_i(Q0)² A_t)`. Message categories 0=both center, 1=(center,other),
  2=(other,center), 3=(other,other same msg), 4=(other,other diff msg); count
  `val0+(m−1)val3` if same msg else `val1+val2+(m−2)val4`; project with
  `Same_vp=Σ_{msg(s)=msg(t),vp} outer(Q_s,Q_t)`, `Diff_vp=Σ_{msg(s)≠msg(t),vp} outer(Q_s,Q_t)`.
- **svec convention:** upper-triangle, off-diagonals ×√2, complex Hermitian blocks realified
  `[[Re,−Im],[Im,Re]]` (nreal=2·nc). **Row-major `i` outer `j≥i`**: SCS 3.4 cone convention.
  **Column-major `j` outer `i≤j`**: CLARABEL `PSDTriangleConeT` convention. Mapping
  `colmajor_row[k] = rowmajor_row[perm[k]]` (`VQ_svec_col_row_perm.npy`, int64 length 33,048,
  blockwise). Sign: conic form `A x + s = b`, PSD rows store `A = -R` (`R x = svec(B(x))`),
  `b_psd` constant; nonneg `A_ineq x + s = b_ineq`.
  Independent probe (`scripts/svec_convention_probe.py`, CLARABEL 0.11.1 / SCS 3.4.0):
  column-major vector of a PSD 3×3 matrix → Clarabel `Solved`, SCS `infeasible`; row-major vector
  → Clarabel `PrimalInfeasible`, SCS `solved`. Confirms conventions.
- **Equalities/inequalities/objective:** `Aeq793_all` 793 valid augmented rows (53 old +552 zero +
  188 sum rules), int64, rank 749 over 3 primes; `Aeq749` = selected 749 independent rows from
  `VQ_eq749_row_indices.npy`; `Aineq44` 44 rows rank 21, row 1 is `49p≤1`; `b_psd` nonzero only at
  row 3444 = 1.0 = first row of `old:M2_triv`; `b_ineq` nonzero only row 1; `q_full = -e_p`.
- **Reduced parameterization:** `T` 4957×4208 float64 sparse (nnz 18,745), equals round1 w04
  `N_num/N_den` exactly, denominators {1,2,4,8}; `Aeq793 @ N_int == 0` exactly,
  `Aeq793 @ T == 0` float roundoff 0.0; reduced matrices equal full @ T; `qred=T^T q`.
- **Intended SDP/Farkas:** `Aeq749 x=0`, `Aineq44 x ≥ b_ineq`, 32 PSD blocks `B_k(x)⪰0`;
  exclude m=11 iff `C_VQ ∩ {p=1} = ∅`; Farkas dual `Y_k⪰0, λ≥0, y_eq free, A^T y=0`,
  `b^T y < 0`. Current status: **no exact/rational certificate yet**; SCS diagnostics only
  (Round-1 +R result withdrawn per erratum).

## Hash/provenance/rank checks (48/49 passed; all substantive checks pass)

- Manifest listed files: 21/21 hash+bytes match; model dir files all listed except manifest itself;
  interface md hash table 21/21 matches files+manifest.
- Array shapes/nnz/finite checks; psd dims/labels/row counts; `b_psd` row3444, `b_ineq` row1,
  `q=-e_p`, full vs reduced b/q consistency; `Aineq` row1 `{0:49.0}` rhs 1.
- Permutation is blockwise rowmajor→colmajor; `Apsd_colmajor == Apsd_rowmajor[perm]` diff 0;
  reduced colmajor = reduced rowmajor[perm] diff 0.
- VQ blocks: stack equals **negative** last 13,552 rows of `Apsd_rowmajor` diff 0
  (`+R` diff 3,194,867 = all VQ nnz); `VQ_blocks_rowmajor` equals Round-1 lead `vq_blocks.npz`
  elementwise; raw +R sign caveat flagged.
- `T` equals round1 exact `N_num/N_den`; denominators; exact integer products zero; reduced
  products diff 0; `qred==T^T q`.
- Equality/inequality ranks over primes [1000003, 998244353, 1000000007]: 749/749/21 all match.
- Provenance to prior w06: first 19,496 `Apsd` rows equal prior export PSD block diff 0;
  `Aineq44` equals prior inequality rows; `qfull==prior q`; bpsd/bineq equal prior.
- Round-1 SCS diagnostic marked `diagnostic_only: true`, status time-limited/inaccurate; per
  erratum the +R `p≈1.70e-4` result is **withdrawn**, not evidence.
- Independent svec probe verified true.

## Flags / ambiguities (all non-hash; reported to lead)

1. **minor — header timestamp stale:** interface says `Generated: 2026-12-21T16:11:21Z`, manifest
   exported_utc `16:23:35Z`.
2. **minor — §5 contradictory withdrawn sentence:** ERRATUM withdraws Round-1 +R SCS p≈1.70e-4 as
   NOT evidence, but §5 first bullet still calls it "strong numerical evidence" without inline
   withdrawal marker. Treat as withdrawn / discard pre-11:24 ET runs.
3. **info — pending exact-rational export:** §6 promises `VQ_exact_rational_*` in exact
   integer/rational isotypic basis; not present at snapshot (assigned to qd-p1-w03). Current arrays
   are float64/float32 images, not exact rationals.
4. **info — unhashed narrative/script/manifest:** `VQ_MODEL_INTERFACE.md`,
   `export_vq_model.py`, and `VQ_MODEL_SHA256.json` itself are not listed inside the manifest;
   their sha256 are recorded in this audit inventory.
5. **info — raw VQ blocks sign:** `VQ_blocks_rowmajor.npz` stores raw +R; do not feed directly as
   A without sign flip (exported Apsd* already store -R).
6. **info — narrative K_V min-eig:** artifact values differ at ~4.84e-11 between two Round-1 probe
   files; diagnostic only, not re-run.
7. **info — worker artifacts:** snapshot includes 72 non-model Pod1 Round-2 worker files (scripts/
   outputs/logs); all enumerated with sha256 in `INTERFACE_AUDIT.json` and
   `outputs/artifact_inventory.json`. They are not in the model hash manifest; no declared hash
   mismatches checked there.

## Evidence files

- `INTERFACE_AUDIT.json` — full machine-readable audit (inventory, hashes, schema, extracted
  definitions/operator inequalities, checks, flags, erratum history, provenance, versions).
- `INTERFACE_AUDIT.md` — rendered human-readable report.
- `scripts/audit_interface.py` — deterministic audit (re-runnable; reads only listed read-only
  sources, writes audit outputs here).
- `scripts/svec_convention_probe.py` — independent tiny CLARABEL/SCS svec ordering probe.
- `scripts/build_audit_md.py` — deterministic MD renderer from JSON.
- `outputs/audit_run.log` — captured stdout of final audit run (verdict/counts/checks).
- `outputs/artifact_inventory.json`, `outputs/hash_verification.json`, `outputs/checks.json`.
- `outputs/svec_convention_probe.json`, `outputs/svec_convention_probe.txt`.

Run:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/svec_convention_probe.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_interface.py > outputs/audit_run.log 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_audit_md.py
```

## Limitations / honesty

- Audit is a timestamped snapshot of the growing Pod1 Round-2 tree (93 files at
  `2026-12-21T16:34:54Z`); files added later are not in the snapshot inventory digest.
- Hashes are of on-disk bytes; model coefficient arrays remain float64/float32 images of exact
  algebraic coefficients, so this is an interface/hash audit, not an exact rational proof of the
  model or a Farkas certificate.
- Round-1/prior sources were read-only; no other Pod Round-2 outputs read; no git/installs/
  protected paths; no `__pycache__`/binaries.
